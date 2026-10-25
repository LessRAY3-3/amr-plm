#!/usr/bin/env python3
"""Task-B fusion step 3: presence ⊕ ESMC-600M embedding ⊕ zero-shot dllr.

Family-split evaluation on the G2-family evaluable set (Escherichia coli x 8
drugs with both classes in train and test). Three single feature families and
all their concatenations are trained with the 16_kmer_baseline kernel
(exact per-cell DictVectorizer presence branch of 21_g2_paired_delta,
20_embed_baseline embedding lookup with zero-fill, fusion_02 dllr stats
[dllr_max, dllr_mean, n_alleles, n_oov]) under the same frozen family split,
3 seeds (42/43/44) and grouped paired bootstrap B=10,000 vs presence.

Quality gates (fail closed):
  1. presence x logreg AUROC must reproduce the existing family-fold presence
     numbers in results/embed_baseline/paired_delta_vs_presence_family.csv
     within 1e-3;
  2. frozen-split verification (labels SHA + arrays checksum) via
     16.verified_split before any training.

Outputs (results/fusion_features/):
  fusion_family.csv   one row per cell x model x feature set
  fusion_family.json  provenance
  summary.md          main table, deltas, flip counts, conclusion

Usage (repo root): .venv/bin/python scripts/fusion_03_family_fusion_eval.py
  win4070: ~/miniforge3/envs/amr/bin/python scripts/fusion_03_family_fusion_eval.py
"""
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd

from amr_contract import sha256_file

REPO = Path(__file__).resolve().parents[1]
DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_SPLITS_DIR = REPO / "data/processed/splits"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_FEATURES = REPO / "results/embeddings/genome_features_esmc600m.npz"
DEFAULT_DLLR = REPO / "results/fusion_features/genome_dllr_features.csv"
DEFAULT_JOBS = REPO / "results/fusion_features/allele_dllr_jobs.csv"
DEFAULT_REF = REPO / "results/embed_baseline/paired_delta_vs_presence_family.csv"
DEFAULT_OUT = REPO / "results/fusion_features/fusion_family.csv"

SPECIES = "Escherichia coli"
MODEL_CHOICES = ("logreg", "rf")
DEFAULT_SEEDS = (42, 43, 44)
N_BOOT = 10_000
GATE_TOL = 1e-3

FEATURE_SETS = {
    "presence": ("p",),
    "embedding": ("e",),
    "dllr": ("d",),
    "presence+embedding": ("p", "e"),
    "presence+dllr": ("p", "d"),
    "embedding+dllr": ("e", "d"),
    "presence+embedding+dllr": ("p", "e", "d"),
}
FULL_SET = "presence+embedding+dllr"
DLLR_COLS = ("dllr_max", "dllr_mean", "n_alleles", "n_oov")


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def build_matrix(parts: dict[str, object], keys: tuple[str, ...]):
    """Concatenate selected feature blocks; single dense block stays dense."""
    from scipy import sparse

    if len(keys) == 1:
        return parts[keys[0]]
    return sparse.hstack([sparse.csr_matrix(parts[k]) for k in keys], format="csr")


def cell_rows(m16, m20, labels, sp, contract, species, drug, records, lookup,
              dllr_lookup, models, seeds, n_boot, label_sha) -> list[dict]:
    """Every feature set x model row for one split x species x drug cell."""
    from sklearn.feature_extraction import DictVectorizer

    cells = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
    tr = sp["train_idx"][np.isin(sp["train_idx"], cells)]
    te = sp["test_idx"][np.isin(sp["test_idx"], cells)]
    y_tr = labels.iloc[tr].sir.eq("R").to_numpy(dtype=int)
    y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
    summary = {
        "split": str(sp.get("split_name", contract.get("split", ""))),
        "species": species,
        "drug": drug,
        "n_train": int(len(tr)),
        "n_test": int(len(te)),
        "n_train_R": int(y_tr.sum()),
        "n_test_R": int(y_te.sum()),
        "n_test_S": int(len(te) - y_te.sum()),
        "bootstrap_unit": str(contract.get("group_key", "")),
        "n_test_groups": len(set(sp["group_ids"][te])),
        "labels_sha256": label_sha,
    }
    if len(tr) == 0 or len(te) == 0 or len(set(y_tr)) < 2:
        return [{**summary, "model": m, "feature_set": fs, "status": "UNAVAILABLE_CLASS_COUNTS"}
                for m in models for fs in FEATURE_SETS]

    tr_genomes = labels.iloc[tr].genome_id.tolist()
    te_genomes = labels.iloc[te].genome_id.tolist()
    # presence side: 21_g2_paired_delta cell_rows verbatim (16 presence branch)
    vectorizer = DictVectorizer(sparse=True)
    x_p_tr = vectorizer.fit_transform([records.get(g, {}) for g in tr_genomes])
    x_p_te = vectorizer.transform([records.get(g, {}) for g in te_genomes])
    if x_p_tr.shape[1] == 0:
        raise ValueError(f"no presence training features in cell {species}/{drug}")
    x_e_tr, miss_tr = m20.feature_matrix(lookup, tr_genomes)
    x_e_te, miss_te = m20.feature_matrix(lookup, te_genomes)
    zero4 = [0.0] * len(DLLR_COLS)
    x_d_tr = np.array([dllr_lookup.get(g, zero4) for g in tr_genomes], dtype=np.float64)
    x_d_te = np.array([dllr_lookup.get(g, zero4) for g in te_genomes], dtype=np.float64)
    parts_tr = {"p": x_p_tr, "e": x_e_tr, "d": x_d_tr}
    parts_te = {"p": x_p_te, "e": x_e_te, "d": x_d_te}
    groups = sp["group_ids"][te]

    scores_by: dict[tuple[str, str], list[np.ndarray]] = {}
    for model in models:
        for fs_name, keys in FEATURE_SETS.items():
            X_tr = build_matrix(parts_tr, keys)
            X_te = build_matrix(parts_te, keys)
            scores_by[(model, fs_name)] = m16._seed_scores(model, X_tr, y_tr, X_te, seeds)

    rows = []
    for model in models:
        mean_p = np.mean(np.stack(scores_by[(model, "presence")]), axis=0)
        auroc_p = float(m16.metric_fn("auroc", y_te, mean_p))
        for fs_name in FEATURE_SETS:
            scores = scores_by[(model, fs_name)]
            per_seed = [float(m16.metric_fn("auroc", y_te, s)) for s in scores]
            mean_score = np.mean(np.stack(scores), axis=0)
            auroc = float(m16.metric_fn("auroc", y_te, mean_score))
            if fs_name == "presence":
                point, lo, hi = auroc - auroc_p, 0.0, 0.0
            else:
                point, lo, hi = m16.paired_bootstrap_delta(
                    y_te, mean_score, mean_p, "auroc", n_boot=n_boot,
                    seed=m16.BOOT_SEED, groups=groups)
            if len(per_seed) != len(seeds):
                raise ValueError(
                    f"per-seed AUROCs ({len(per_seed)}) != seeds {seeds}")
            seed_cols = {f"auroc_seed{s}": v for s, v in zip(seeds, per_seed)}
            rows.append({
                **summary,
                "model": model,
                "feature_set": fs_name,
                "auroc": auroc,
                **seed_cols,
                "auroc_presence": auroc_p,
                "delta_auroc": float(point),
                "delta_ci_lo": float(lo),
                "delta_ci_hi": float(hi),
                "n_missing_embedding": int(miss_tr + miss_te),
                "status": "OK" if len(set(y_te)) == 2 else "SINGLE_CLASS_TEST",
            })
    return rows


def presence_gate(frame: pd.DataFrame, ref_path: Path, tol: float) -> list[dict]:
    """Compare presence x logreg AUROC with the existing family-fold CSV."""
    ref = pd.read_csv(ref_path)
    ref = ref[(ref.species == SPECIES) & (ref.model == "logreg")
              & (ref.status == "OK")].set_index("drug")
    checks = []
    got = frame[(frame.feature_set == "presence") & (frame.model == "logreg")
                & (frame.status == "OK")].set_index("drug")
    for drug, row in got.iterrows():
        if drug not in ref.index:
            checks.append({"drug": drug, "status": "MISSING_IN_REF"})
            continue
        delta = abs(float(row.auroc) - float(ref.loc[drug, "auroc_presence"]))
        checks.append({"drug": drug, "auroc_rerun": float(row.auroc),
                       "auroc_ref": float(ref.loc[drug, "auroc_presence"]),
                       "abs_diff": delta, "pass": bool(delta <= tol)})
    return checks


def write_summary(frame: pd.DataFrame, gate: list[dict], args, out_md: Path) -> None:
    ok = frame[frame.status.eq("OK")]
    models = [m for m in MODEL_CHOICES if m in set(ok.model)]
    drugs = sorted(ok.drug.unique())
    sets = list(FEATURE_SETS)

    flips_full = ok[(ok.feature_set == FULL_SET) & (ok.delta_ci_lo > 0)]
    lines = [
        "# 家族折特征融合主表（presence ⊕ ESMC-600M ⊕ 零样本 dllr）",
        "",
        f"- 切分：family（frozen，labels sha `{args.label_sha[:16]}…`）；物种：{SPECIES}；"
        f"模型：{', '.join(models)}；seeds {args.seeds}；grouped paired bootstrap "
        f"B={args.n_boot}（seed 42，单位 genome_id）。",
        "- dllr：等位级 joint masked-marginal ΔLLR（ESMC-600M，参照=家族库 WT，"
        "identity<0.90 回退家族内最近邻；indel 不计分）；基因组级 = "
        "[dllr_max, dllr_mean, n_alleles, n_oov]。",
        f"- 质量闸（presence×logreg 重跑 vs 既有 family 折）："
        f"{'全部通过 (±%.0e)' % GATE_TOL if all(c.get('pass') for c in gate) else '存在不一致——见 fusion_family.json'}",
        "",
        "## AUROC 主表（3-seed mean-of-scores；ΔCI 为该列 vs presence 的 paired bootstrap）",
        "",
        "| drug | model | " + " | ".join(sets) + " | Δ(full) [95% CI] |",
        "|---|---|" + "---|" * (len(sets) + 1),
    ]
    for drug in drugs:
        for model in models:
            sub = ok[(ok.drug == drug) & (ok.model == model)].set_index("feature_set")
            if FULL_SET not in sub.index:
                continue
            auc = " | ".join(
                f"{sub.loc[fs, 'auroc']:.3f}" if fs in sub.index else "—" for fs in sets)
            full = sub.loc[FULL_SET]
            lines.append(
                f"| {drug} | {model} | {auc} | "
                f"{full.delta_auroc:+.3f} [{full.delta_ci_lo:+.3f}, {full.delta_ci_hi:+.3f}] |")

    # single-family comparisons for the full concatenation
    better_than_all_single = 0
    regressions = []
    total_cells = 0
    for drug in drugs:
        for model in models:
            sub = ok[(ok.drug == drug) & (ok.model == model)].set_index("feature_set")
            if FULL_SET not in sub.index:
                continue
            total_cells += 1
            singles = [sub.loc[fs, "auroc"] for fs in ("presence", "embedding", "dllr")
                       if fs in sub.index]
            if sub.loc[FULL_SET, "auroc"] >= max(singles) - 1e-12:
                better_than_all_single += 1
            else:
                best = max(("presence", "embedding", "dllr"),
                           key=lambda fs: sub.loc[fs, "auroc"] if fs in sub.index else -1)
                regressions.append((drug, model, best,
                                    float(sub.loc[best, "auroc"]),
                                    float(sub.loc[FULL_SET, "auroc"])))

    flips_vs_presence = int(len(flips_full))
    losses = ok[(ok.feature_set == FULL_SET) & (ok.delta_ci_hi < 0)]
    lines += [
        "",
        "## 判定统计",
        "",
        f"- 拼接全量（{FULL_SET}）vs presence：严格翻盘（ΔCI_lo>0）**{flips_vs_presence}/{total_cells}** 格；"
        f"显著更差（ΔCI_hi<0）{len(losses)}/{total_cells} 格。",
        f"- 拼接全量 ≥ 三族单列全部（点估计）：**{better_than_all_single}/{total_cells}** 格。",
    ]
    if regressions:
        lines.append("- 拼接全量低于最佳单族的格（drug, model, best_single, best, full）：")
        for drug, model, best, best_auc, full_auc in regressions:
            lines.append(f"  - {drug} / {model}: {best} {best_auc:.3f} > full {full_auc:.3f}")
    lines += [
        "",
        "## 结论",
        "",
        ("**拼接全面 ≥ 单族**：是（全部格点估计不劣于任何单族，且相对 presence 无显著回退格）。"
         if better_than_all_single == total_cells and len(losses) == 0 else
         f"**拼接全面 ≥ 单族：否**（{total_cells - better_than_all_single}/{total_cells} 格点估计低于最佳单族，"
         f"{len(losses)}/{total_cells} 格相对 presence 显著回退；详见上表与 regressions）。"),
        "",
        "## 异常与口径备注",
        "",
    ]
    if args.jobs_path.exists():
        jobs = pd.read_csv(args.jobs_path)
        n_fb = int((jobs.ref_rule == "family_nearest_fallback").sum())
        n_gap = int((jobs.n_indel.astype(int) > 0).sum())
        lines += [
            f"- 参照回退：{n_fb}/{len(jobs)} 条等位因与家族库 WT 全局一致性 <0.90 回退为"
            "家族内最近邻（主要为 OXA 跨亚家族与 CTX-M group1 vs CTX-M-9）；"
            "annotated OXA-837 不在 allele_seqs.fa，OXA 走 bare-symbol+回退。",
            f"- 含 indel 的等位 {n_gap} 条：indel 列不计分，dllr 为下限意义近似。",
            "- n_oov（presence 词表外携带等位数）在 train 基因组恒 0、family 折 test 恒等于 "
            "n_alleles，属描述性审计列，模型学不到系数，不构成信号来源。",
        ]
    lines += [
        f"- presence 质量闸明细：{json.dumps([{k: c[k] for k in ('drug', 'abs_diff', 'pass') if k in c} for c in gate])}",
        "",
        "产出机器署名见 fusion_family.json；未做 git commit（按任务要求）。",
    ]
    out_md.write_text("\n".join(lines) + "\n")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--split", default="family")
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--features", type=Path, default=DEFAULT_FEATURES)
    ap.add_argument("--dllr", type=Path, default=DEFAULT_DLLR)
    ap.add_argument("--jobs", dest="jobs_path", type=Path, default=DEFAULT_JOBS)
    ap.add_argument("--ref", type=Path, default=DEFAULT_REF)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--models", default=",".join(MODEL_CHOICES))
    ap.add_argument("--seeds", default=",".join(str(s) for s in DEFAULT_SEEDS))
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--gate-tol", type=float, default=GATE_TOL)
    args = ap.parse_args(argv)

    m16 = load_script("amr_16_kmer", REPO / "scripts/16_kmer_baseline.py")
    m20 = load_script("amr_20_embed", REPO / "scripts/20_embed_baseline.py")
    labels, _ = m16.split_module().load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    args.label_sha = label_sha
    models = tuple(args.models.split(","))
    seeds = tuple(int(s) for s in args.seeds.split(","))
    if set(models) - set(MODEL_CHOICES):
        raise SystemExit("unknown model")
    if not args.features.is_file():
        raise SystemExit(f"feature cache not found: {args.features}")
    if not args.dllr.is_file():
        raise SystemExit(f"dllr genome features not found: {args.dllr}")

    sp, contract = m16.verified_split(args.splits_dir / (args.split + ".npz"),
                                      labels, label_sha)

    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    records = m16.feature_records(inventory)
    lookup, feat_prov = m20.load_feature_lookup(args.features)
    dllr_df = pd.read_csv(args.dllr, dtype={"genome_id": str})
    dllr_lookup = {r["genome_id"]: [float(r[c]) for c in DLLR_COLS]
                   for r in dllr_df.to_dict("records")}

    rows: list[dict] = []
    for drug in sorted(labels.drug.unique()):
        rows.extend(cell_rows(
            m16, m20, labels, sp, contract, SPECIES, drug, records, lookup,
            dllr_lookup, models, seeds, args.n_boot, label_sha))
    frame = pd.DataFrame(rows)

    gate = presence_gate(frame, args.ref, args.gate_tol)
    failed = [c for c in gate if not c.get("pass", False)]
    if failed:
        raise SystemExit(f"presence logreg reproduction gate FAILED: {failed}")

    out = args.out
    out.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(out, index=False)
    provenance = {
        "split": args.split,
        "species": SPECIES,
        "labels_sha256": label_sha,
        "features": str(args.features),
        "features_sha256": sha256_file(args.features),
        "features_dim": feat_prov.get("dim"),
        "dllr": str(args.dllr),
        "dllr_sha256": sha256_file(args.dllr),
        "feature_sets": {k: list(v) for k, v in FEATURE_SETS.items()},
        "dllr_columns": list(DLLR_COLS),
        "models": args.models,
        "seeds": args.seeds,
        "n_boot": args.n_boot,
        "bootstrap": "grouped paired (16.paired_bootstrap_delta, seed=42, unit=genome_id)",
        "delta_definition": "auroc_feature_set - auroc_presence (same model, same seeds)",
        "presence_gate": gate,
        "presence_gate_tol": args.gate_tol,
    }
    out.with_suffix(".json").write_text(json.dumps(provenance, indent=2) + "\n")
    out.with_suffix(".sha256").write_text(f"{sha256_file(out)}  {out.name}\n")

    md_path = out.with_name("summary.md")
    write_summary(frame, gate, args, md_path)
    n_ok = int((frame.status == "OK").sum())
    print(f"[fusion] {len(frame)} rows ({n_ok} OK) -> {out}; summary -> {md_path}")
    print(f"[gate] presence x logreg reproduction: {len(gate) - len(failed)}/{len(gate)} passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
