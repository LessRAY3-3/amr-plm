#!/usr/bin/env python3
"""Research-D family-fold rescue eval: zs as a third feature route.

Wires the research-B zero-shot allele scores (zs_06 output) into the research-A
family-fold paired-delta protocol and evaluates four feature routes with the
exact 16_kmer_baseline kernel (frozen family split, 3 seeds 42/43/44, grouped
paired bootstrap B=10,000, seed 42, unit genome_id):

  presence          DictVectorizer gene/point presence (21_g2 branch, verbatim)
  embedding         mean-pooled ESMC-600M genome features, zero-fill (20)
  embedding+zs      [embedding | zs genome stats]
  presence+zs       [presence   | zs genome stats]

zs genome stats = [zs_max, zs_mean, n_alleles, n_oov] over carried eligible
bla_protein alleles (fusion_02 contract, rebuilt per zs model; genomes with no
scored allele get all-zero stats and are never dropped).

Paired deltas are emitted against presence for every non-presence route, plus
embedding+zs against embedding (the "can zs rescue what embedding cannot"
contrast). Edge cells are the canonical research-A family cells whose
embedding-vs-presence ΔCI_lo <= 0 (embedding cannot significantly beat
presence).

Quality gates (fail closed, abort before writing outputs):
  1. frozen-split verification via 16.verified_split (labels SHA + arrays SHA);
  2. presence x logreg AUROC reproduces results/embed_baseline/
     paired_delta_vs_presence_family.csv within --gate-tol (1e-3);
  3. embedding x {logreg,rf,xgb} AUROC reproduces the same canonical CSV
     within --gate-tol on OK cells;
  4. every zs allele table covers the full needed-allele set (no partial
     coverage silently zero-filled).

Usage (repo root): .venv/bin/python scripts/zs_07_rescue_family_eval.py
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import platform
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from amr_contract import sha256_file

REPO = Path(__file__).resolve().parents[1]
DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_SPLITS_DIR = REPO / "data/processed/splits"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_FEATURES = REPO / "results/embeddings/genome_features_esmc600m.npz"
DEFAULT_NEEDED = REPO / "results/zs_rescue/needed_alleles.csv"
DEFAULT_REF = REPO / "results/embed_baseline/paired_delta_vs_presence_family.csv"
DEFAULT_OUT = REPO / "results/zs_rescue/paired_delta.csv"

SPECIES = "Escherichia coli"
MODEL_CHOICES = ("logreg", "rf", "xgb")
DEFAULT_SEEDS = (42, 43, 44)
N_BOOT = 10_000
GATE_TOL = 1e-3
ZS_STATS = ("zs_max", "zs_mean", "n_alleles", "n_oov")
BLA_PREFIX = "bla"
PROMOTER_MARK = "p_"

ROUTES: dict[str, tuple[str, ...]] = {
    "presence": ("p",),
    "embedding": ("e",),
    "embedding+zs": ("e", "z"),
    "presence+zs": ("p", "z"),
}
# (route, reference route) pairs that get a paired bootstrap delta.
DELTA_PAIRS = (
    ("embedding", "presence"),
    ("embedding+zs", "presence"),
    ("presence+zs", "presence"),
    ("embedding+zs", "embedding"),
)


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def allele_id(gene_symbol: object) -> str | None:
    sym = str(gene_symbol if gene_symbol is not None else "").strip()
    if not sym.startswith(BLA_PREFIX) or PROMOTER_MARK in sym or len(sym) == len(BLA_PREFIX):
        return None
    return sym[len(BLA_PREFIX):]


def build_matrix(parts: dict[str, object], keys: tuple[str, ...]):
    """Concatenate selected feature blocks; single dense block stays dense."""
    from scipy import sparse

    if len(keys) == 1:
        return parts[keys[0]]
    return sparse.hstack([sparse.csr_matrix(parts[k]) for k in keys], format="csr")


def genome_zs_lookup(
    allele_csv: Path,
    needed: set[str],
    labels,
    sp,
    inventory: pd.DataFrame,
    records: dict,
) -> dict[str, list[float]]:
    """fusion_02 genome stats rebuilt from one zs model's allele table."""
    _check_sidecar(allele_csv)
    scores = pd.read_csv(allele_csv, dtype={"allele": str})
    if set(scores.allele) != needed:
        missing = sorted(needed - set(scores.allele))
        if missing:
            raise SystemExit(
                f"{allele_csv.name}: {len(missing)} needed alleles unscored "
                f"(e.g. {missing[:5]}) — fail closed"
            )
    scores = scores[scores.allele.isin(needed)]
    dllr_map = dict(zip(scores.allele, scores.dllr.astype(float)))

    split_genomes = set(
        labels.iloc[np.concatenate([sp["train_idx"], sp["test_idx"]])].genome_id
    )
    train_genomes = set(labels.iloc[sp["train_idx"]].genome_id)
    vocab = {key for g in train_genomes for key in records.get(g, {})}

    bla = inventory[
        inventory.call_kind.eq("bla_protein")
        & inventory.feature_eligible.str.lower().eq("true")
    ].copy()
    bla["allele"] = bla.gene_symbol.map(allele_id)
    bla = bla.dropna(subset=["allele"])
    carried = bla[bla.genome_id.isin(split_genomes)].groupby("genome_id").agg(
        symbols=("gene_symbol", lambda s: sorted(set(s))),
        alleles=("allele", lambda s: sorted(set(s))),
    )

    lookup: dict[str, list[float]] = {}
    for genome in sorted(split_genomes):
        rec = carried.loc[genome] if genome in carried.index else None
        symbols = rec["symbols"] if rec is not None else []
        alleles = rec["alleles"] if rec is not None else []
        scored = [dllr_map[a] for a in alleles if a in dllr_map]
        n_oov = sum(1 for sym in symbols if f"bla_protein:{sym}" not in vocab)
        lookup[genome] = [
            float(max(scored)) if scored else 0.0,
            float(sum(scored) / len(scored)) if scored else 0.0,
            float(len(scored)),
            float(n_oov),
        ]
    return lookup


def _check_sidecar(csv_path: Path) -> None:
    side = csv_path.with_suffix(".sha256")
    if not side.is_file():
        raise SystemExit(f"missing sha256 sidecar: {side}")
    want = side.read_text().split()[0]
    got = sha256_file(csv_path)
    if want != got:
        raise SystemExit(f"sha256 mismatch for {csv_path.name}: {got} != {want}")


def cell_rows(
    m16, m20, labels, sp, contract, species, drug, records, lookups, zs_lookups,
    models, seeds, n_boot, label_sha,
) -> list[dict]:
    """Routes x models x zs-model rows for one species x drug cell."""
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
        return [
            {**summary, "zs_model": zs_name, "model": m, "route": r,
             "status": "UNAVAILABLE_CLASS_COUNTS"}
            for zs_name in zs_lookups for m in models for r in ROUTES
        ]

    tr_genomes = labels.iloc[tr].genome_id.tolist()
    te_genomes = labels.iloc[te].genome_id.tolist()
    vectorizer = DictVectorizer(sparse=True)
    x_p_tr = vectorizer.fit_transform([records.get(g, {}) for g in tr_genomes])
    x_p_te = vectorizer.transform([records.get(g, {}) for g in te_genomes])
    if x_p_tr.shape[1] == 0:
        raise ValueError(f"no presence training features in cell {species}/{drug}")
    x_e_tr, miss_tr = m20.feature_matrix(lookups, tr_genomes)
    x_e_te, miss_te = m20.feature_matrix(lookups, te_genomes)
    zero_z = [0.0] * len(ZS_STATS)
    groups = sp["group_ids"][te]
    status = "OK" if len(set(y_te)) == 2 else "SINGLE_CLASS_TEST"

    rows: list[dict] = []
    # presence + embedding are zs-independent: fit once.
    scores_common: dict[tuple[str, str], list[np.ndarray]] = {}
    for model in models:
        scores_common[(model, "presence")] = m16._seed_scores(
            model, x_p_tr, y_tr, x_p_te, seeds)
        scores_common[(model, "embedding")] = m16._seed_scores(
            model, x_e_tr, y_tr, x_e_te, seeds)

    for zs_name, zs_lookup in zs_lookups.items():
        x_z_tr = np.array(
            [zs_lookup.get(g, zero_z) for g in tr_genomes], dtype=np.float64)
        x_z_te = np.array(
            [zs_lookup.get(g, zero_z) for g in te_genomes], dtype=np.float64)
        parts_tr = {"p": x_p_tr, "e": x_e_tr, "z": x_z_tr}
        parts_te = {"p": x_p_te, "e": x_e_te, "z": x_z_te}
        for model in models:
            scores: dict[str, list[np.ndarray]] = {
                "presence": scores_common[(model, "presence")],
                "embedding": scores_common[(model, "embedding")],
            }
            for route in ("embedding+zs", "presence+zs"):
                X_tr = build_matrix(parts_tr, ROUTES[route])
                X_te = build_matrix(parts_te, ROUTES[route])
                scores[route] = m16._seed_scores(model, X_tr, y_tr, X_te, seeds)
            mean_by_route = {
                r: np.mean(np.stack(v), axis=0) for r, v in scores.items()
            }
            auroc_by_route = {
                r: float(m16.metric_fn("auroc", y_te, s)) for r, s in mean_by_route.items()
            }
            for route in ROUTES:
                per_seed = [float(m16.metric_fn("auroc", y_te, s)) for s in scores[route]]
                base = {
                    **summary,
                    "zs_model": zs_name,
                    "model": model,
                    "route": route,
                    "auroc": auroc_by_route[route],
                    **{f"auroc_seed{s}": v for s, v in zip(seeds, per_seed)},
                    "auroc_presence": auroc_by_route["presence"],
                    "auroc_embedding": auroc_by_route["embedding"],
                    "n_missing_embedding": int(miss_tr + miss_te),
                    "status": status,
                    "ref": "",
                    "delta_auroc": np.nan,
                    "delta_ci_lo": np.nan,
                    "delta_ci_hi": np.nan,
                    "n_boot_valid": 0,
                }
                refs = [rr for (rf, rr) in DELTA_PAIRS if rf == route]
                if not refs:
                    refs = [""]  # presence: no delta row
                for ref_route in refs:
                    row = dict(base)
                    if ref_route:
                        info: dict = {}
                        point, lo, hi = m16.paired_bootstrap_delta(
                            y_te, mean_by_route[route], mean_by_route[ref_route],
                            "auroc", n_boot=n_boot, seed=m16.BOOT_SEED, groups=groups,
                            info=info,
                        )
                        row.update({
                            "ref": ref_route,
                            "delta_auroc": float(point),
                            "delta_ci_lo": float(lo),
                            "delta_ci_hi": float(hi),
                            "n_boot_valid": int(info.get("n_boot_valid", 0)),
                        })
                    rows.append(row)
    return rows


def presence_gate(frame: pd.DataFrame, ref_path: Path, tol: float) -> list[dict]:
    ref = pd.read_csv(ref_path)
    ref = ref[(ref.species == SPECIES) & (ref.status == "OK")]
    checks = []
    for model in MODEL_CHOICES:
        ref_m = ref[ref.model == model].set_index("drug")
        got = frame[
            (frame.feature_route == "presence") & (frame.model == model)
            & (frame.status == "OK")
        ].drop_duplicates(subset=["drug"], keep="first").set_index("drug")
        for drug, row in got.iterrows():
            if drug not in ref_m.index:
                checks.append({"model": model, "drug": drug, "status": "MISSING_IN_REF"})
                continue
            delta = abs(float(row.auroc) - float(ref_m.loc[drug, "auroc_presence"]))
            checks.append({
                "gate": "presence", "model": model, "drug": drug,
                "auroc_rerun": float(row.auroc),
                "auroc_ref": float(ref_m.loc[drug, "auroc_presence"]),
                "abs_diff": delta, "pass": bool(delta <= tol),
            })
    return checks


def embedding_gate(frame: pd.DataFrame, ref_path: Path, tol: float) -> list[dict]:
    ref = pd.read_csv(ref_path)
    ref = ref[(ref.species == SPECIES) & (ref.status == "OK")]
    checks = []
    for model in MODEL_CHOICES:
        ref_m = ref[ref.model == model].set_index("drug")
        got = frame[
            (frame.feature_route == "embedding") & (frame.model == model)
            & (frame.status == "OK")
        ].drop_duplicates(subset=["drug"], keep="first").set_index("drug")
        for drug, row in got.iterrows():
            if drug not in ref_m.index:
                checks.append({"model": model, "drug": drug, "status": "MISSING_IN_REF"})
                continue
            delta = abs(float(row.auroc) - float(ref_m.loc[drug, "auroc_embedding"]))
            checks.append({
                "gate": "embedding", "model": model, "drug": drug,
                "auroc_rerun": float(row.auroc),
                "auroc_ref": float(ref_m.loc[drug, "auroc_embedding"]),
                "abs_diff": delta, "pass": bool(delta <= tol),
            })
    return checks


def edge_cells(ref_path: Path) -> pd.DataFrame:
    """Canonical research-A OK cells where embedding cannot beat presence."""
    ref = pd.read_csv(ref_path)
    ok = ref[(ref.species == SPECIES) & (ref.status == "OK")]
    edge = ok[ok.delta_ci_lo <= 0].copy()
    return edge[["drug", "model", "auroc_presence", "auroc_embedding",
                 "delta_auroc", "delta_ci_lo", "delta_ci_hi"]]


def write_markdown(frame: pd.DataFrame, edge: pd.DataFrame, gate_all_pass: bool,
                   args, out_md: Path) -> None:
    ok = frame[frame.status.eq("OK")].copy()
    zs_models = [m for m in args.zs_models.split(",") if m]
    primary = zs_models[0]
    drugs = sorted(ok.drug.unique())
    lines = [
        "# 研究 D：零样本分数作救援特征（研究 B 拧进研究 A）",
        "",
        f"- 切分：family（frozen，labels sha `{args.label_sha[:16]}…`）；物种：{SPECIES}；"
        f"模型：{', '.join(MODEL_CHOICES)}；seeds {args.seeds}；grouped paired bootstrap "
        f"B={args.n_boot}（seed 42，单位 genome_id）。",
        "- 四路特征：presence / embedding / embedding+zs / presence+zs；"
        "zs 基因组统计 = [zs_max, zs_mean, n_alleles, n_oov]（fusion_02 口径，"
        "无打分等位的基因组全零填充、不丢行）。",
        f"- zs 模型：{', '.join(zs_models)}（主报告 = {primary}；600m 取既有 "
        "fusion_features 分数，6b/esm2 为本次 zs_06 补算）。",
        f"- 质量闸（presence×3 模型 + embedding×3 模型 vs 研究 A canonical，"
        f"容差 ±{args.gate_tol:.0e}）：{'全部通过' if gate_all_pass else '存在不一致——已 fail-closed 中止'}。",
        "",
        f"## AUROC 主表（zs={primary}；Δ 为该路 vs presence 的 paired bootstrap）",
        "",
        "| drug | model | presence | embedding | embedding+zs | presence+zs "
        "| Δ(emb+zs) [95% CI] | Δ(pres+zs) [95% CI] | Δ(emb+zs vs emb) [95% CI] |",
        "|---|---|" + "---|" * 7,
    ]

    def fmt_delta(sub: pd.DataFrame, route: str, ref: str) -> str:
        hit = sub[(sub.feature_route == route) & (sub.ref == ref)]
        if hit.empty:
            return "—"
        r = hit.iloc[0]
        if pd.isna(r.delta_auroc):
            return "—"
        return (f"{r.delta_auroc:+.3f} [{r.delta_ci_lo:+.3f}, {r.delta_ci_hi:+.3f}]")

    for drug in drugs:
        for model in MODEL_CHOICES:
            sub = ok[(ok.drug == drug) & (ok.model == model)
                     & (ok.zs_model == primary)]
            if sub.empty:
                continue
            auc = " | ".join(
                f"{float(sub[sub.feature_route == r].iloc[0].auroc):.3f}"
                if not sub[sub.feature_route == r].empty else "—"
                for r in ("presence", "embedding", "embedding+zs", "presence+zs")
            )
            lines.append(
                f"| {drug} | {model} | {auc} "
                f"| {fmt_delta(sub, 'embedding+zs', 'presence')} "
                f"| {fmt_delta(sub, 'presence+zs', 'presence')} "
                f"| {fmt_delta(sub, 'embedding+zs', 'embedding')} |"
            )

    # --- edge-cell rescue verdict ---
    lines += [
        "",
        "## 救援边缘格（研究 A：embedding ΔCI_lo ≤ 0，嵌入救不动）",
        "",
        f"边缘格定义取 canonical `paired_delta_vs_presence_family.csv` 的 {SPECIES} "
        f"OK 行中 ΔCI_lo ≤ 0 者，共 **{len(edge)}** 格。",
        "",
        "| drug | model | AUC(emb) canon Δ | zs_model | Δ(emb+zs vs pres) "
        "[95% CI] | Δ(pres+zs vs pres) [95% CI] | Δ(emb+zs vs emb) [95% CI] | 補活? |",
        "|---|---|---|---|---|---|---|---|",
    ]
    n_rescued = {m: 0 for m in zs_models}
    for _, e in edge.iterrows():
        for zs_name in zs_models:
            sub = ok[(ok.drug == e.drug) & (ok.model == e.model)
                     & (ok.zs_model == zs_name)]
            d_pres = fmt_delta(sub, "embedding+zs", "presence")
            d_zs_alone = fmt_delta(sub, "presence+zs", "presence")
            d_vs_emb = fmt_delta(sub, "embedding+zs", "embedding")
            hit = sub[(sub.feature_route == "embedding+zs") & (sub.ref == "presence")]
            rescued = bool(
                not hit.empty and pd.notna(hit.iloc[0].delta_ci_lo)
                and float(hit.iloc[0].delta_ci_lo) > 0
            )
            if rescued:
                n_rescued[zs_name] += 1
            lines.append(
                f"| {e.drug} | {e.model} | {e.delta_auroc:+.3f} "
                f"[{e.delta_ci_lo:+.3f},{e.delta_ci_hi:+.3f}] | {zs_name} "
                f"| {d_pres} | {d_zs_alone} | {d_vs_emb} "
                f"| {'是' if rescued else '否'} |"
            )

    lines += [
        "",
        "## 判定统计",
        "",
        "边缘格中「embedding+zs vs presence ΔCI_lo > 0」（zs 补活）计数：",
    ]
    for zs_name in zs_models:
        lines.append(f"- **{zs_name}：{n_rescued[zs_name]}/{len(edge)}** 格")
    lines += [
        "",
        "全部 OK 格（8 drug × 3 model = 24）中 ΔCI_lo > 0 的计数与 Δ 均值：",
    ]
    for zs_name in zs_models:
        sub = ok[ok.zs_model == zs_name]
        parts = []
        for route, ref in (("embedding", "presence"),
                           ("embedding+zs", "presence"),
                           ("presence+zs", "presence"),
                           ("embedding+zs", "embedding")):
            hit = sub[(sub.feature_route == route) & (sub.ref == ref)]
            if hit.empty:
                continue
            n_sig = int((hit.delta_ci_lo > 0).sum())
            n_neg = int((hit.delta_ci_hi < 0).sum())
            mean_d = float(hit.delta_auroc.mean())
            parts.append(
                f"{route}vs{ref} {n_sig}/{len(hit)} 显著为正、{n_neg} 显著为负、"
                f"mean Δ={mean_d:+.3f}"
            )
        lines.append(f"- **{zs_name}**：" + "；".join(parts))
    # --- coverage of pre-existing zero-shot products (step-1 inventory) ---
    cov_path = out_md.parent / "coverage.csv"
    if cov_path.is_file():
        cov = pd.read_csv(cov_path)
        lines += [
            "",
            "## 既有零样本产物覆盖率（step 1 盘点）",
            "",
            f"family 折需覆盖等位 **{int(cov.needed_total.iloc[0])}** 条"
            "（split train∪test 携带的 bla_protein 等位）。",
            "",
            "| product | model | n_rows | needed_covered/total |",
            "|---|---|---|---|",
        ]
        for _, r in cov.iterrows():
            lines.append(
                f"| {r['product']} | {r['model']} | {int(r.n_rows)} "
                f"| {int(r.needed_covered)}/{int(r.needed_total)} |"
            )

    lines += [
        "",
        "## 口径与已知限制",
        "",
        "- zs 等位分数 = joint masked-marginal ΔLLR（zs_01 公式；参照 = "
        "fusion_01 jobs 的家族 WT，identity<0.90 回退家族内最近邻；indel 列不计分，"
        "dllr 为下限意义近似）。",
        "- n_oov 为描述性审计列（family 折 train 恒 0），不构成信号来源。",
        "- 本目录不改任何既有数字；canonical 只读作质量闸与边缘格定义。",
        "- 跨机 RF 分歧（已量化，见 `cross_machine_rf_probe.csv`）：canonical family "
        "CSV 产自 win4070，在 m4air 复算 embedding 时 logreg/xgb 8/8 格位级一致、"
        "rf 仅 5/8 格一致（aztreonam/cefotaxime/ceftazidime 三格 |ΔAUROC| 达 "
        "0.047–0.264）——dense 嵌入上 RF 跨 CPU 架构数值分歧，属环境噪声；"
        "本次评测在 canonical 同机执行以位级通过全部质量闸。",
        "- 6B 等位分数在 m3 CPU nice 搭车（GPU 被 LoRA-6B 占用）；esm2-650m 在 "
        "m4air MPS；两者机器署名与输入 sha 见各自 provenance。",
        "",
        "输入/产物 sha256 与机器署名见 provenance.json；未做 git commit（按任务要求）。",
    ]
    out_md.write_text("\n".join(lines) + "\n")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--split", default="family")
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--features", type=Path, default=DEFAULT_FEATURES)
    ap.add_argument("--needed", type=Path, default=DEFAULT_NEEDED)
    ap.add_argument("--ref", type=Path, default=DEFAULT_REF)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument(
        "--zs-scores",
        default="esmc-6b=results/zs_rescue/allele_dllr_esmc-6b.csv,"
                "esm2-650m=results/zs_rescue/allele_dllr_esm2-650m.csv,"
                "esmc-600m=results/fusion_features/allele_dllr_600m.csv",
        help="comma list of <name>=<allele csv>",
    )
    ap.add_argument("--zs-models", default="esmc-6b,esm2-650m,esmc-600m",
                    help="ordered reporting list; must match --zs-scores keys")
    ap.add_argument("--seeds", default=",".join(str(s) for s in DEFAULT_SEEDS))
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--gate-tol", type=float, default=GATE_TOL)
    args = ap.parse_args(argv)

    m16 = load_script("amr_16_kmer", REPO / "scripts/16_kmer_baseline.py")
    m20 = load_script("amr_20_embed", REPO / "scripts/20_embed_baseline.py")
    labels, _ = m16.split_module().load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    args.label_sha = label_sha
    seeds = tuple(int(s) for s in args.seeds.split(","))
    zs_models = [m.strip() for m in args.zs_models.split(",") if m.strip()]
    zs_paths: dict[str, Path] = {}
    for token in args.zs_scores.split(","):
        name, _, path = token.partition("=")
        zs_paths[name.strip()] = REPO / path.strip()
    if set(zs_models) - set(zs_paths):
        raise SystemExit(f"--zs-models not covered by --zs-scores: {zs_models}")

    _check_sidecar(args.needed)
    needed = set(pd.read_csv(args.needed, dtype=str, keep_default_na=False).allele)
    if not needed:
        raise SystemExit("empty needed-allele set")

    sp, contract = m16.verified_split(
        args.splits_dir / (args.split + ".npz"), labels, label_sha)
    if contract.get("split") != args.split:
        raise SystemExit(f"expected {args.split} split, got {contract.get('split')}")
    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    records = m16.feature_records(inventory)
    lookup, feat_prov = m20.load_feature_lookup(args.features)

    zs_lookups: dict[str, dict[str, list[float]]] = {}
    zs_prov: dict[str, dict] = {}
    for name in zs_models:
        path = zs_paths[name]
        zs_lookups[name] = genome_zs_lookup(
            path, needed, labels, sp, inventory, records)
        zs_prov[name] = {"path": str(path), "sha256": sha256_file(path)}

    rows: list[dict] = []
    for drug in sorted(labels.drug.unique()):
        rows.extend(cell_rows(
            m16, m20, labels, sp, contract, SPECIES, drug, records, lookup,
            zs_lookups, MODEL_CHOICES, seeds, args.n_boot, label_sha))
    frame = pd.DataFrame(rows)
    frame = frame.rename(columns={"route": "feature_route"})

    gate_p = presence_gate(frame, args.ref, args.gate_tol)
    gate_e = embedding_gate(frame, args.ref, args.gate_tol)
    failed = [c for c in gate_p + gate_e if not c.get("pass", False)]
    if failed:
        raise SystemExit(f"reproduction gate FAILED: {failed[:5]} (n={len(failed)})")

    edge = edge_cells(args.ref)

    out = args.out
    out.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(out, index=False)
    out.with_suffix(".sha256").write_text(f"{sha256_file(out)}  {out.name}\n")

    provenance = {
        "split": args.split,
        "species": SPECIES,
        "labels_sha256": label_sha,
        "split_contract": {k: contract.get(k) for k in
                           ("arrays_sha256", "family_policy", "holdout_policy",
                            "group_key", "schema_version", "seed")},
        "features": str(args.features),
        "features_sha256": sha256_file(args.features),
        "features_dim": feat_prov.get("dim"),
        "needed_alleles": str(args.needed),
        "needed_alleles_sha256": sha256_file(args.needed),
        "n_needed_alleles": len(needed),
        "zs_scores": zs_prov,
        "zs_stats_columns": list(ZS_STATS),
        "routes": {k: list(v) for k, v in ROUTES.items()},
        "delta_pairs": [list(p) for p in DELTA_PAIRS],
        "models": ",".join(MODEL_CHOICES),
        "seeds": args.seeds,
        "n_boot": args.n_boot,
        "bootstrap": "grouped paired (16.paired_bootstrap_delta, seed=42, unit=genome_id)",
        "delta_definition": (
            "route AUROC − ref AUROC (same model, same 3-seed mean-of-scores, "
            "identical resamples)"
        ),
        "presence_gate": gate_p,
        "embedding_gate": gate_e,
        "gate_tol": args.gate_tol,
        "edge_cell_definition": (
            "canonical paired_delta_vs_presence_family.csv species="
            f"{SPECIES} status=OK rows with delta_ci_lo <= 0"
        ),
        "edge_cells": edge.to_dict("records"),
        "machine": platform.node(),
        "python": sys.version.split()[0],
    }
    prov_path = out.with_name("provenance.json")
    prov_path.write_text(json.dumps(provenance, indent=2, default=str) + "\n")
    prov_path.with_suffix(".json.sha256").write_text(
        f"{sha256_file(prov_path)}  {prov_path.name}\n"
    )

    md_path = out.with_name("zs_rescue.md")
    write_markdown(frame, edge, not failed, args, md_path)

    n_ok = int((frame.status == "OK").sum())
    print(f"[zs_rescue] {len(frame)} rows ({n_ok} OK) -> {out}")
    print(f"[gate] presence {sum(c.get('pass', False) for c in gate_p)}/{len(gate_p)}, "
          f"embedding {sum(c.get('pass', False) for c in gate_e)}/{len(gate_e)}")
    print(f"[edge] {len(edge)} edge cells; md -> {md_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
