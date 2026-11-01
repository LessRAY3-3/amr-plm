#!/usr/bin/env python3
"""Task-A fusion v2: presence ⊕ frozen ESMC-600M embedding, all four splits.

Two-family concatenation (allele-presence one-hot from audit_v3 gene_inventory
via the exact 16/21 per-cell DictVectorizer branch, plus the mean-pooled
ESMC-600M genome embedding from results/embeddings/genome_features_esmc600m.npz
with 20_embed_baseline zero-fill accounting) evaluated on the frozen audit_v3
splits (random / genome_clonal / family / time) with the 16 kernel protocol:
logreg/rf/xgb, seeds 42/43/44, grouped paired bootstrap B=10,000 (seed 42,
unit = split contract group_key). Arms per cell: presence, embedding, fusion;
paired deltas fusion−presence, fusion−embedding, embedding−presence are all
computed in-run on the identical test rows so the three-way table is internally
consistent (same convention as 21_g2_paired_delta: presence/embedding sides
re-fit in-run; metrics.csv stores no scores).

Quality gates (fail-closed; any failure aborts before writing outputs):
  1. frozen-split verification (labels SHA + arrays checksum) for all four
     splits via 16.verified_split before any training;
  2. embedding cache labels_sha256 must equal the current labels SHA;
  3. presence × logreg AUROC reproduction within 1e-3 against the existing
     artifacts: random/genome_clonal vs results/kmer_baseline/metrics.csv
     (auroc_mean), family vs embed_baseline/paired_delta_vs_presence_family.csv,
     time vs embed_baseline/paired_delta_vs_presence_time.csv;
  4. embedding × logreg AUROC reproduction within 1e-3 for family and time
     against the same paired-delta CSVs (no prior artifact exists for
     random/genome_clonal embedding on the frozen audit_v3 splits).

Outputs (results/fusion_v2/):
  fusion_metrics.csv   long format: split x species x drug x model x feature_set
  paired_delta.csv     one row per split x species x drug x model, three arms
                       + the three paired bootstrap deltas with 95% CIs
  fusion_summary.md    three-way table + family-rescue / random-time criteria
  (csv/json get .sha256 sidecars; provenance in fusion_v2_provenance.json)

Usage (repo root): .venv/bin/python scripts/fusion_04_v2_presence_embedding.py
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import platform
import time
from pathlib import Path

import numpy as np
import pandas as pd

from amr_contract import sha256_file

REPO = Path(__file__).resolve().parents[1]
DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_SPLITS_DIR = REPO / "data/processed/splits"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_FEATURES = REPO / "results/embeddings/genome_features_esmc600m.npz"
DEFAULT_G1 = REPO / "data/processed/audit_v3/g1_counts_with_clones.csv"
DEFAULT_GATE_KMER = REPO / "results/kmer_baseline/metrics.csv"
DEFAULT_GATE_FAMILY = REPO / "results/embed_baseline/paired_delta_vs_presence_family.csv"
DEFAULT_GATE_TIME = REPO / "results/embed_baseline/paired_delta_vs_presence_time.csv"
DEFAULT_OUT_DIR = REPO / "results/fusion_v2"

ALL_SPLITS = ("random", "genome_clonal", "family", "time")
MODEL_CHOICES = ("logreg", "rf", "xgb")
DEFAULT_SEEDS = (42, 43, 44)
N_BOOT = 10_000
GATE_TOL = 1e-3

FEATURE_SETS = {
    "presence": ("p",),
    "embedding": ("e",),
    "presence+embedding": ("p", "e"),
}
FUSION_SET = "presence+embedding"
ARMS = ("presence", "embedding", FUSION_SET)
DELTA_COMPARISONS = (
    (FUSION_SET, "presence", "fusion_vs_presence"),
    (FUSION_SET, "embedding", "fusion_vs_embedding"),
    ("embedding", "presence", "embedding_vs_presence"),
)
G1_PASS_VERDICTS = ("PASS", "PASS+CLONE_WARNING")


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
    return sparse.hstack(
        [parts[k] if sparse.issparse(parts[k]) else sparse.csr_matrix(parts[k])
         for k in keys], format="csr")


def cell_rows(m16, m20, labels, sp, contract, species, drug, records, lookup,
              models, seeds, label_sha) -> list[dict]:
    """Three arms x every model for one split x species x drug cell."""
    from sklearn.feature_extraction import DictVectorizer

    cells = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
    tr = sp["train_idx"][np.isin(sp["train_idx"], cells)]
    te = sp["test_idx"][np.isin(sp["test_idx"], cells)]
    y_tr = labels.iloc[tr].sir.eq("R").to_numpy(dtype=int)
    y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
    summary = {
        "split": str(sp.get("split_name", contract.get("split", contract.get("name", "")))),
        "species": species,
        "drug": drug,
        "n_train": int(len(tr)),
        "n_test": int(len(te)),
        "n_train_R": int(y_tr.sum()),
        "n_test_R": int(y_te.sum()),
        "n_test_S": int(len(te) - y_te.sum()),
        "bootstrap_unit": str(contract.get("group_key", "")),
        "n_test_groups": len(set(sp["group_ids"][te])) if len(te) else 0,
        "labels_sha256": label_sha,
    }
    if len(tr) == 0 or len(te) == 0 or len(set(y_tr)) < 2:
        return [{**summary, "model": m, "feature_set": fs, "status": "UNAVAILABLE_CLASS_COUNTS"}
                for m in models for fs in ARMS]

    tr_genomes = labels.iloc[tr].genome_id.tolist()
    te_genomes = labels.iloc[te].genome_id.tolist()
    # presence side: 16/21 per-cell DictVectorizer branch, verbatim
    vectorizer = DictVectorizer(sparse=True)
    x_p_tr = vectorizer.fit_transform([records.get(g, {}) for g in tr_genomes])
    x_p_te = vectorizer.transform([records.get(g, {}) for g in te_genomes])
    if x_p_tr.shape[1] == 0:
        raise ValueError(f"no presence training features in cell {species}/{drug}")
    # embedding side: 20_embed_baseline lookup with zero-fill accounting
    x_e_tr, miss_tr = m20.feature_matrix(lookup, tr_genomes)
    x_e_te, miss_te = m20.feature_matrix(lookup, te_genomes)
    parts_tr = {"p": x_p_tr, "e": x_e_tr}
    parts_te = {"p": x_p_te, "e": x_e_te}
    groups = sp["group_ids"][te]
    test_two_class = len(set(y_te)) == 2

    scores_by: dict[tuple[str, str], list[np.ndarray]] = {}
    for model in models:
        for fs_name, keys in FEATURE_SETS.items():
            X_tr = build_matrix(parts_tr, keys)
            X_te = build_matrix(parts_te, keys)
            scores_by[(model, fs_name)] = m16._seed_scores(model, X_tr, y_tr, X_te, seeds)

    arm_auroc = {
        (model, fs): float(m16.metric_fn(
            "auroc", y_te, np.mean(np.stack(scores_by[(model, fs)]), axis=0)))
        for model in models for fs in ARMS
    }
    deltas: dict[tuple[str, str], tuple[float, float, float]] = {}
    for model in models:
        means = {fs: np.mean(np.stack(scores_by[(model, fs)]), axis=0) for fs in ARMS}
        for a, b, _tag in DELTA_COMPARISONS:
            deltas[(model, _tag)] = tuple(
                float(v) for v in m16.paired_bootstrap_delta(
                    y_te, means[a], means[b], "auroc", n_boot=m16.N_BOOT,
                    seed=m16.BOOT_SEED, groups=groups))

    rows = []
    for model in models:
        for fs in ARMS:
            per_seed = [float(m16.metric_fn("auroc", y_te, s))
                        for s in scores_by[(model, fs)]]
            if len(per_seed) != len(seeds):
                raise ValueError(f"per-seed AUROCs ({len(per_seed)}) != seeds {seeds}")
            rows.append({
                **summary,
                "model": model,
                "feature_set": fs,
                "auroc": arm_auroc[(model, fs)],
                **{f"auroc_seed{s}": v for s, v in zip(seeds, per_seed)},
                "auroc_presence": arm_auroc[(model, "presence")],
                "auroc_embedding": arm_auroc[(model, "embedding")],
                "auroc_fusion": arm_auroc[(model, FUSION_SET)],
                "n_missing_embedding": int(miss_tr + miss_te),
                "status": "OK" if test_two_class else "SINGLE_CLASS_TEST",
                **{f"delta_{tag}_{suffix}": deltas[(model, tag)][i]
                   for _a, _b, tag in DELTA_COMPARISONS
                   for i, suffix in enumerate(("point", "ci_lo", "ci_hi"))},
            })
    return rows


def g1_pass_set(g1_path: Path) -> set[tuple[str, str]]:
    g1 = pd.read_csv(g1_path)
    ok = g1[g1.verdict.isin(G1_PASS_VERDICTS)]
    return set(zip(ok.species, ok.drug))


def presence_gate_kmer(frame: pd.DataFrame, ref_path: Path, tol: float) -> list[dict]:
    """random/genome_clonal: logreg presence mean-of-scores vs kmer metrics.csv."""
    ref = pd.read_csv(ref_path)
    ref = ref[(ref.model == "logreg") & (ref.status == "OK")
              & (ref.feature_mode == "presence")]
    ref = ref.set_index(["split", "species", "drug"])
    checks = []
    got = frame[(frame.feature_set == "presence") & (frame.model == "logreg")
                & (frame.status == "OK")]
    for _, row in got.iterrows():
        if row.split not in ("random", "genome_clonal"):
            continue
        key = (row.split, row.species, row.drug)
        if key not in ref.index:
            checks.append({"split": row.split, "species": row.species, "drug": row.drug,
                           "status": "MISSING_IN_REF"})
            continue
        delta = abs(float(row.auroc) - float(ref.loc[key, "auroc_mean"]))
        checks.append({"split": row.split, "species": row.species, "drug": row.drug,
                       "auroc_rerun": float(row.auroc),
                       "auroc_ref": float(ref.loc[key, "auroc_mean"]),
                       "abs_diff": delta, "pass": bool(delta <= tol)})
    return checks


def presence_embedding_gate_paired(frame: pd.DataFrame, ref_path: Path,
                                   split: str, tol: float) -> list[dict]:
    """family/time: logreg presence+embedding AUROC vs the existing paired CSV."""
    ref = pd.read_csv(ref_path)
    ref = ref[(ref.model == "logreg") & (ref.split == split)]
    ref = ref.set_index(["species", "drug"])
    checks = []
    got = frame[(frame.model == "logreg") & (frame.split == split)
                & (frame.status == "OK")]
    for _, row in got.iterrows():
        if row.feature_set not in ("presence", "embedding"):
            continue
        key = (row.species, row.drug)
        if key not in ref.index:
            checks.append({"split": split, "species": row.species, "drug": row.drug,
                           "status": "MISSING_IN_REF"})
            continue
        ref_presence = float(ref.loc[key, "auroc_presence"])
        ref_embedding = float(ref.loc[key, "auroc_embedding"])
        d_p = abs(float(row.auroc) - ref_presence) if row.feature_set == "presence" else None
        d_e = abs(float(row.auroc) - ref_embedding) if row.feature_set == "embedding" else None
        check = {"split": split, "species": row.species, "drug": row.drug,
                 "feature_set": row.feature_set,
                 "auroc_rerun": float(row.auroc),
                 "auroc_ref": ref_presence if row.feature_set == "presence" else ref_embedding,
                 "abs_diff": d_p if d_p is not None else d_e,
                 "pass": bool((d_p if d_p is not None else d_e) <= tol)}
        checks.append(check)
    return checks


def write_summary(paired: pd.DataFrame, g1: set[tuple[str, str]], out_md: Path,
                  args) -> None:
    ok = paired[paired.status.eq("OK")]

    def cells_for(split: str, restrict_g1: bool = False) -> pd.DataFrame:
        sub = ok[ok.split.eq(split)]
        if restrict_g1 and len(sub):
            mask = sub.apply(lambda r: (r.species, r.drug) in g1, axis=1)
            sub = sub[mask]
        return sub

    def verdict_line(name: str, sub: pd.DataFrame) -> dict:
        n = len(sub)
        if n == 0:
            return {"name": name, "n": 0}
        d_fp = sub.delta_fusion_vs_presence_point
        sig_win = int((sub.delta_fusion_vs_presence_ci_lo > 0).sum())
        sig_loss = int((sub.delta_fusion_vs_presence_ci_hi < 0).sum())
        return {
            "name": name, "n": n,
            "median_presence": float(sub.auroc_presence.median()),
            "median_embedding": float(sub.auroc_embedding.median()),
            "median_fusion": float(sub.auroc_fusion.median()),
            "median_d_fp": float(d_fp.median()),
            "sig_win_fp": sig_win, "sig_loss_fp": sig_loss,
            "neg_point_fp": int((d_fp < 0).sum()),
        }

    lines = [
        "# 融合 v2 主表：presence ⊕ ESMC-600M 嵌入（四折）",
        "",
        f"- 切分：frozen audit_v3 四折（random / genome_clonal / family / time，"
        f"labels sha `{args.label_sha[:16]}…`）；模型：logreg / rf / xgb；"
        f"seeds {args.seeds}；grouped paired bootstrap B={args.n_boot}"
        f"（seed 42，单位 = 合同 group_key：random/family/time=genome_id，"
        f"genome_clonal=cluster_id）。",
        "- 特征：presence = gene_inventory 等位/基因 one-hot（16/21 同源 per-cell "
        "DictVectorizer）；embedding = 冻结 ESMC-600M 均值池化基因组向量（1152 维，"
        "缺失基因组零填充并计数）；fusion = 两者拼接。presence/embedding 两侧 "
        "in-run 重拟合（21 口径），三方 AUROC 与 Δ 同一测试行内部一致。",
        f"- 质量闸：{'全部通过 (±%.0e)' % GATE_TOL if args.gate_all_pass else '存在不一致——见 provenance'}；"
        f"四折 verified_split + 嵌入缓存 labels_sha 验签通过。",
        "",
        "## 三方对比（AUROC 3-seed mean-of-scores；ΔCI 为 in-run paired bootstrap）",
        "",
    ]

    group_specs = [
        ("random 17 G1 PASS 格", "random", True),
        ("random 全部可评格", "random", False),
        ("genome_clonal 17 G1 PASS 格", "genome_clonal", True),
        ("genome_clonal 全部可评格", "genome_clonal", False),
        ("family 可评格（8 药 × 3 模型 = 24 格）", "family", False),
        ("time 可评格（13 药格 × 3 模型 = 39 格）", "time", False),
    ]
    lines += ["| 评测组 | 格数 | presence 中位 | embedding 中位 | fusion 中位 | "
              "Δ(fusion−presence) 中位 | 显著胜 | 显著负 | 点估计负 |",
              "|---|---|---|---|---|---|---|---|---|"]
    stats = []
    for name, split, restrict in group_specs:
        st = verdict_line(name, cells_for(split, restrict))
        stats.append(st)
        if st["n"] == 0:
            lines.append(f"| {name} | 0 | — | — | — | — | — | — | — |")
            continue
        lines.append(
            f"| {name} | {st['n']} | {st['median_presence']:.3f} "
            f"| {st['median_embedding']:.3f} | {st['median_fusion']:.3f} "
            f"| {st['median_d_fp']:+.3f} | {st['sig_win_fp']} "
            f"| {st['sig_loss_fp']} | {st['neg_point_fp']} |")

    # ---------------------------------------------------------- criterion 1
    fam = ok[ok.split.eq("family")]
    rescue = fam[fam.delta_embedding_vs_presence_ci_lo > 0]
    rescue_cells = set(zip(rescue.species, rescue.drug, rescue.model))
    held_cells = {
        (r.species, r.drug, r.model)
        for _, r in rescue.iterrows() if r.delta_fusion_vs_presence_ci_lo > 0}
    fam_losses = fam[fam.delta_fusion_vs_presence_ci_hi < 0]
    if len(fam) and len(rescue_cells):
        new_win_mask = ~fam.apply(
            lambda r: (r.species, r.drug, r.model) in rescue_cells, axis=1)
        fam_new_wins = fam[(fam.delta_fusion_vs_presence_ci_lo > 0) & new_win_mask]
    else:
        fam_new_wins = fam.iloc[0:0]
    fusion_below_single = fam[
        (fam.auroc_fusion < fam[['auroc_presence', 'auroc_embedding']].max(axis=1) - 1e-12)]

    c1_held = len(held_cells)
    c1_total = len(rescue_cells)
    c1_losses = len(fam_losses)
    c1_pass = c1_held == c1_total and c1_losses == 0 and c1_total > 0

    lines += [
        "",
        "## 判据 1：family 救援保持（24 格）",
        "",
        f"- 定义：R = embedding 对 presence 显著翻盘格（ΔCI_lo>0，in-run 计数 "
        f"**{c1_total}/24**；与既有 family paired-delta 的 10/24 对照）。"
        f"救援保持 ⇔ R 内 fusion 对 presence 仍显著翻盘（fusion ΔCI_lo>0）"
        f"**全部保持** 且 24 格内 fusion 对 presence 无显著回退（ΔCI_hi<0 计 0）。",
        f"- R 内保持：**{c1_held}/{c1_total}**；fusion 额外新增显著翻盘格：{len(fam_new_wins)}；"
        f"fusion 对 presence 显著回退格：{c1_losses}；fusion 点估计低于 max(presence, "
        f"embedding) 的格：{len(fusion_below_single)}/{len(fam)}。",
        f"- **判据 1 结论：{'成立' if c1_pass else '不成立'}**"
        + ("" if c1_pass else
           f"（保持 {c1_held}/{c1_total}"
           + (f"，且有 {c1_losses} 格显著回退" if c1_losses else "")
           + "）"),
        "",
    ]
    if rescue_cells:
        lines.append("R 格明细（species / drug / model：presence / embedding / fusion，"
                     "fusion ΔCI）：")
        for s, d, m in sorted(rescue_cells):
            row = fam[(fam.species == s) & (fam.drug == d) & (fam.model == m)].iloc[0]
            mark = "保持" if (s, d, m) in held_cells else "丢失"
            lines.append(
                f"- {s} / {d} / {m}: {row.auroc_presence:.3f} / {row.auroc_embedding:.3f}"
                f" / {row.auroc_fusion:.3f}；fusion Δ={row.delta_fusion_vs_presence_point:+.3f} "
                f"[{row.delta_fusion_vs_presence_ci_lo:+.3f}, "
                f"{row.delta_fusion_vs_presence_ci_hi:+.3f}] — {mark}")
    if len(fusion_below_single):
        lines.append("")
        lines.append("fusion 点估计低于最佳单族的格：")
        for _, r in fusion_below_single.iterrows():
            best = "embedding" if r.auroc_embedding >= r.auroc_presence else "presence"
            lines.append(f"- {r.species} / {r.drug} / {r.model}: {best} "
                         f"{max(r.auroc_presence, r.auroc_embedding):.3f} > fusion "
                         f"{r.auroc_fusion:.3f}")

    # ---------------------------------------------------------- criterion 2
    rand17 = cells_for("random", True)
    time_ok = cells_for("time", False)
    rand_loss = rand17[rand17.delta_fusion_vs_presence_ci_hi < 0]
    time_loss = time_ok[time_ok.delta_fusion_vs_presence_ci_hi < 0]
    rand_neg = int((rand17.delta_fusion_vs_presence_point < 0).sum())
    time_neg = int((time_ok.delta_fusion_vs_presence_point < 0).sum())
    c2_pass = len(rand_loss) == 0 and len(time_loss) == 0 and len(rand17) > 0 and len(time_ok) > 0
    lines += [
        "",
        "## 判据 2：random / time 不掉于 presence（random 17 G1 PASS 格 + time 可评格）",
        "",
        "- 定义：不掉点 ⇔ fusion 对 presence 无显著回退格（ΔCI_hi<0 计 0）"
        "同时覆盖 random 17 G1 PASS 格与 time 全部可评格；点估计负格数与 "
        "Δ 中位作为上下文一并报告（不单独作为否决项）。",
        f"- random 17 格（{len(rand17)} 模型格）：显著回退 **{len(rand_loss)}**，"
        f"点估计负 {rand_neg}/{len(rand17)}，"
        f"Δ 中位 {float(rand17.delta_fusion_vs_presence_point.median()):+.3f}；"
        f"fusion 中位 {float(rand17.auroc_fusion.median()):.3f} vs presence 中位 "
        f"{float(rand17.auroc_presence.median()):.3f}。",
        f"- time 可评格（{len(time_ok)} 格）：显著回退 **{len(time_loss)}**，"
        f"点估计负 {time_neg}/{len(time_ok)}，Δ 中位 "
        f"{float(time_ok.delta_fusion_vs_presence_point.median()):+.3f}；"
        f"fusion 中位 {float(time_ok.auroc_fusion.median()):.3f} vs presence 中位 "
        f"{float(time_ok.auroc_presence.median()):.3f}。",
        f"- **判据 2 结论：{'成立' if c2_pass else '不成立'}**",
    ]
    for tag_name, loss_frame in (("random", rand_loss), ("time", time_loss)):
        if len(loss_frame):
            lines.append(f"- {tag_name} 显著回退明细：")
            for _, r in loss_frame.iterrows():
                lines.append(
                    f"  - {r.species} / {r.drug} / {r.model}: fusion "
                    f"{r.auroc_fusion:.3f} vs presence {r.auroc_presence:.3f}，"
                    f"Δ={r.delta_fusion_vs_presence_point:+.3f} "
                    f"[{r.delta_fusion_vs_presence_ci_lo:+.3f}, "
                    f"{r.delta_fusion_vs_presence_ci_hi:+.3f}]")

    # ---------------------------------------------------------- fusion vs emb
    lines += [
        "",
        "## 融合 vs 嵌入单族（上下文，非判据）",
        "",
    ]
    for name, split, restrict in group_specs:
        sub = cells_for(split, restrict)
        if len(sub) == 0:
            continue
        d = sub.delta_fusion_vs_embedding_point
        lines.append(
            f"- {name}：Δ(fusion−embedding) 中位 {float(d.median()):+.3f}，"
            f"显著胜 {int((sub.delta_fusion_vs_embedding_ci_lo > 0).sum())}，"
            f"显著负 {int((sub.delta_fusion_vs_embedding_ci_hi < 0).sum())}，"
            f"点估计负 {int((d < 0).sum())}/{len(sub)}")

    lines += [
        "",
        "## 异常与口径备注",
        "",
        "- 嵌入缓存缺失基因组零填充（每格计数见 fusion_metrics.csv 的 "
        "n_missing_embedding 列）；presence 词表外基因组自然零向量。",
        "- genome_clonal 的 bootstrap 单位为 cluster_id（合同 group_key），"
        "其余三折为 genome_id——与 16/21 一致。",
        "- random/genome_clonal 的 embedding−presence 对照在本机此前无 "
        "frozen-audit_v3 口径产物（仅有 dedup95_balanced / ANI99 grouped 敏感性版），"
        "由本脚本 in-run 重算补齐；family/time 与既有 paired-delta CSV 过闸对照。",
        "- 判据 1/2 的完整格级数字见 paired_delta.csv；机器署名与 sha 见 "
        "fusion_v2_provenance.json。未做 git commit（按任务要求）；"
        "experiments/LOG.md 未写（按任务要求）。",
        "",
    ]
    out_md.write_text("\n".join(lines) + "\n")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--features", type=Path, default=DEFAULT_FEATURES)
    ap.add_argument("--g1", type=Path, default=DEFAULT_G1)
    ap.add_argument("--gate-kmer", type=Path, default=DEFAULT_GATE_KMER)
    ap.add_argument("--gate-family", type=Path, default=DEFAULT_GATE_FAMILY)
    ap.add_argument("--gate-time", type=Path, default=DEFAULT_GATE_TIME)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--splits", default=",".join(ALL_SPLITS))
    ap.add_argument("--drugs")
    ap.add_argument("--models", default=",".join(MODEL_CHOICES))
    ap.add_argument("--seeds", default=",".join(str(s) for s in DEFAULT_SEEDS))
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--gate-tol", type=float, default=GATE_TOL)
    args = ap.parse_args(argv)
    if args.n_boot != N_BOOT:
        raise SystemExit(f"n_boot must stay {N_BOOT} (pre-registered contract)")
    if tuple(int(s) for s in args.seeds.split(",")) != DEFAULT_SEEDS:
        raise SystemExit(f"seeds must stay {DEFAULT_SEEDS} (pre-registered contract)")

    t0 = time.time()
    m16 = load_script("amr_16_kmer", REPO / "scripts/16_kmer_baseline.py")
    m20 = load_script("amr_20_embed", REPO / "scripts/20_embed_baseline.py")
    labels, _ = m16.split_module().load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    args.label_sha = label_sha
    models = tuple(args.models.split(","))
    seeds = tuple(int(s) for s in args.seeds.split(","))
    splits = tuple(args.splits.split(","))
    if set(models) - set(MODEL_CHOICES):
        raise SystemExit("unknown model")
    if set(splits) - set(ALL_SPLITS):
        raise SystemExit("unknown split")
    if not args.features.is_file():
        raise SystemExit(f"feature cache not found: {args.features}")

    # fail-closed: verify every requested split before any training
    for name in splits:
        m16.verified_split(args.splits_dir / (name + ".npz"), labels, label_sha)

    lookup, feat_prov = m20.load_feature_lookup(args.features)
    cached_label_sha = feat_prov.get("labels_sha256")
    if cached_label_sha != label_sha:
        raise SystemExit(
            f"stale feature cache: labels_sha256 {cached_label_sha!r} != current {label_sha!r}")

    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    records = m16.feature_records(inventory)
    drugs = args.drugs.split(",") if args.drugs else sorted(labels.drug.unique())

    rows: list[dict] = []
    for split in splits:
        sp, contract = m16.verified_split(
            args.splits_dir / (split + ".npz"), labels, label_sha)
        sp = dict(sp)
        sp["split_name"] = split
        for species in sorted(labels.species.unique()):
            for drug in drugs:
                rows.extend(cell_rows(
                    m16, m20, labels, sp, contract, species, drug, records,
                    lookup, models, seeds, label_sha))
        print(f"[fusion-v2] split={split} done at {time.time() - t0:.0f}s", flush=True)

    frame = pd.DataFrame(rows)

    # quality gates (fail-closed)
    gate: dict[str, list[dict]] = {}
    gate["presence_kmer_random_clonal"] = presence_gate_kmer(
        frame, args.gate_kmer, args.gate_tol)
    gate["presence_family"] = [
        c for c in presence_embedding_gate_paired(
            frame, args.gate_family, "family", args.gate_tol)
        if c.get("feature_set") == "presence"]
    gate["embedding_family"] = [
        c for c in presence_embedding_gate_paired(
            frame, args.gate_family, "family", args.gate_tol)
        if c.get("feature_set") == "embedding"]
    gate["presence_time"] = [
        c for c in presence_embedding_gate_paired(
            frame, args.gate_time, "time", args.gate_tol)
        if c.get("feature_set") == "presence"]
    gate["embedding_time"] = [
        c for c in presence_embedding_gate_paired(
            frame, args.gate_time, "time", args.gate_tol)
        if c.get("feature_set") == "embedding"]
    failed = {k: [c for c in v if not c.get("pass", False)]
              for k, v in gate.items()}
    failed = {k: v for k, v in failed.items() if v}
    args.gate_all_pass = not failed
    if failed:
        raise SystemExit(f"reproduction gates FAILED: {json.dumps(failed, default=str)[:2000]}")

    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    metrics_cols = [
        "split", "species", "drug", "n_train", "n_test", "n_train_R", "n_test_R",
        "n_test_S", "bootstrap_unit", "n_test_groups", "labels_sha256",
        "model", "feature_set", "auroc",
        *[f"auroc_seed{s}" for s in seeds],
        "n_missing_embedding", "status",
    ]
    frame[metrics_cols].to_csv(out_dir / "fusion_metrics.csv", index=False)

    paired_cols = [
        "split", "species", "drug", "n_train", "n_test", "n_train_R", "n_test_R",
        "n_test_S", "bootstrap_unit", "n_test_groups", "labels_sha256",
        "model", "status",
        "auroc_presence", "auroc_embedding", "auroc_fusion",
        *[f"delta_{tag}_{suffix}"
          for _a, _b, tag in DELTA_COMPARISONS
          for suffix in ("point", "ci_lo", "ci_hi")],
    ]
    paired = frame[frame.feature_set.eq(FUSION_SET)][paired_cols].copy()
    paired.to_csv(out_dir / "paired_delta.csv", index=False)

    g1_set = g1_pass_set(args.g1)
    write_summary(paired, g1_set, out_dir / "fusion_summary.md", args)

    provenance = {
        "labels_sha256": label_sha,
        "labels": str(args.labels),
        "splits_dir": str(args.splits_dir),
        "splits_npz_sha256": {s: sha256_file(args.splits_dir / (s + ".npz")) for s in splits},
        "inventory": str(args.inventory),
        "inventory_sha256": sha256_file(args.inventory),
        "features": str(args.features),
        "features_sha256": sha256_file(args.features),
        "features_cache_sha256": feat_prov.get("sha256", ""),
        "features_dim": feat_prov.get("dim"),
        "feature_sets": {k: list(v) for k, v in FEATURE_SETS.items()},
        "models": args.models,
        "seeds": args.seeds,
        "n_boot": N_BOOT,
        "bootstrap": ("grouped paired (16.paired_bootstrap_delta, seed=42, "
                      "unit=contract group_key: genome_id except genome_clonal=cluster_id)"),
        "delta_definition": ("AUROC_arm_a - AUROC_arm_b on the in-run 3-seed "
                             "mean-of-scores of the same test rows"),
        "sample_unit": "genome_id x drug",
        "gates": gate,
        "gate_tol": args.gate_tol,
        "g1_pass_cells": sorted([list(c) for c in g1_set]),
        "embedding_random_clonal_note": (
            "embedding-vs-presence on frozen audit_v3 random/genome_clonal had no "
            "prior artifact on this machine; recomputed in-run under the 21 contract"),
        "host": platform.node(),
        "python": platform.python_version(),
        "elapsed_s": round(time.time() - t0, 1),
        "script": str(Path(__file__).resolve()),
        "script_sha256": sha256_file(Path(__file__).resolve()),
    }
    (out_dir / "fusion_v2_provenance.json").write_text(
        json.dumps(provenance, indent=2) + "\n")

    for name in ("fusion_metrics.csv", "paired_delta.csv",
                 "fusion_v2_provenance.json", "fusion_summary.md"):
        p = out_dir / name
        p.with_suffix(p.suffix + ".sha256").write_text(f"{sha256_file(p)}  {p.name}\n")

    n_ok = int((frame.status == "OK").sum())
    print(f"[fusion-v2] {len(frame)} rows ({n_ok} OK) -> {out_dir}; "
          f"elapsed {time.time() - t0:.0f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
