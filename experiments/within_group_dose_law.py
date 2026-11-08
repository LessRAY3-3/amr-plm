"""Cross-family within-group presence-margin dose law (post-hoc descriptive).

Input: results/ctxm_axis_semantics/per_genome_annotated.csv (one row per genome,
carrying the frozen descriptive `cell` / `lineage_stratum` assignment).

Three analyses
1. family_group_fe.csv -- per family, two-level fixed-effect (cell, then
   `lineage_stratum`) slope of `rescue_contrib` on `presence_margin` (model
   `group_fe_raw`) and of `rescue_z_cell` on `margin_z_cell` (model
   `group_fe_z`); cluster bootstrap by `cell`.
2. lineage_slopes.csv -- per `lineage_stratum` with >= MIN_STRATUM_GENOMES
   genomes, cell fixed-effect slope of `rescue_contrib` on `presence_margin`.
3. pooled_stats.json -- pooled two-level fixed effects (family::cell first, then
   family::lineage_stratum), cluster bootstrap by family::genome_id, plus
   leave-one-family-out estimates under the same protocol.

B=2000 post-hoc; this is not the B=10,000 main-result protocol.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
FAMILIES = ("ctxm", "shv", "tem")
MIN_STRATUM_GENOMES = 10
DEFAULT_INPUT = REPO / "results" / "ctxm_axis_semantics" / "per_genome_annotated.csv"
DEFAULT_OUT = "results/within_group_cluster_repair_20261109/v1"
REQUIRED_COLS = (
    "family",
    "cell",
    "genome_id",
    "rescue_contrib",
    "presence_margin",
    "margin_z_cell",
    "rescue_z_cell",
    "lineage_stratum",
)
PRODUCTS = (
    "family_group_fe.csv",
    "lineage_slopes.csv",
    "pooled_stats.json",
    "report.md",
    "provenance.json",
)
BASE_COMMIT = "8a4f1f2"
DATE = "2026-11-09"
PREREG_EXPECTED_ROWS = {
    "shv_ctxm_newaxis_per_genome.csv": 1711,
    "tem_newaxis_per_genome.csv": 5198,
}
TIER_RULE = (
    "tier1_consistent_negative: 三族 group_fe_raw 均 beta<0 且 95% CI 上界<0，"
    "且 pooled beta 的 CI 上界<0；"
    "tier3_positive_in_at_least_one_family: 任一族 group_fe_raw beta>0"
    "（与剂量律方向相反）；"
    "tier2_partial: 其余情形（仅部分族为负，或 pooled CI 覆盖 0），"
    "逐族符号在 CSV 与报告中列出。"
)


# ---------------------------------------------------------------- utilities


def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def write_sidecars(paths):
    written = []
    for path in paths:
        path = Path(path)
        sidecar = path.with_name(path.name + ".sha256")
        sidecar.write_text(f"{sha256_file(path)}  {path.name}\n", encoding="utf-8")
        written.append(sidecar)
    return written


def _codes(labels):
    codes, uniques = pd.factorize(pd.Series(labels).astype(str).to_numpy(), sort=True)
    return codes.astype(np.int64), int(len(uniques))


def _group_indices(codes, n_groups):
    return [np.flatnonzero(codes == g) for g in range(n_groups)]


def _demean_codes(values, codes, n_groups):
    """Within-group demeaning on integer group codes (NaN groups stay NaN)."""
    v = np.asarray(values, dtype=float)
    finite = np.isfinite(v)
    counts = np.bincount(codes[finite], minlength=n_groups).astype(float)
    totals = np.bincount(codes[finite], weights=v[finite], minlength=n_groups)
    means = np.full(n_groups, np.nan, dtype=float)
    present = counts > 0
    means[present] = totals[present] / counts[present]
    return v - means[codes]


def _slope(x, y):
    mask = np.isfinite(x) & np.isfinite(y)
    if int(mask.sum()) < 3:
        return float("nan")
    xv, yv = x[mask], y[mask]
    if np.ptp(xv) == 0:
        return float("nan")
    return float(np.polyfit(xv, yv, 1)[0])


def _chain_slope(x, y, cell_codes, n_cells, lin_codes=None, n_lins=0):
    xd = _demean_codes(x, cell_codes, n_cells)
    yd = _demean_codes(y, cell_codes, n_cells)
    if lin_codes is not None:
        xd = _demean_codes(xd, lin_codes, n_lins)
        yd = _demean_codes(yd, lin_codes, n_lins)
    return _slope(xd, yd)


def _resample(groups, rng):
    nonempty = [g for g in groups if g.size]
    parts = [nonempty[i] for i in rng.integers(0, len(nonempty), size=len(nonempty))] if nonempty else []
    if not parts:
        return np.zeros(0, dtype=np.int64)
    return np.concatenate(parts)


def fe_slope(
    x, y, cell_codes, n_cells, n_boot, seed, lin_codes=None, n_lins=0,
    cluster_codes=None, n_clusters=None,
):
    """Fixed-effect slope with cluster bootstrap over the requested grouping level."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    cell_codes = np.asarray(cell_codes, dtype=np.int64)
    n = int(x.size)
    n_fit = int((np.isfinite(x) & np.isfinite(y)).sum())
    beta = _chain_slope(x, y, cell_codes, n_cells, lin_codes, n_lins)
    out = {
        "beta": beta,
        "ci_lo": float("nan"),
        "ci_hi": float("nan"),
        "n": n,
        "n_fit": n_fit,
        "n_boot_valid": 0,
    }
    if not np.isfinite(beta) or n_fit < 5:
        return out

    cl = cell_codes if cluster_codes is None else np.asarray(cluster_codes, dtype=np.int64)
    nc = int(n_cells if n_clusters is None else n_clusters)
    groups = _group_indices(cl, nc)
    if sum(bool(g.size) for g in groups) < 2:
        out["bootstrap_status"] = "INSUFFICIENT_RESAMPLING_UNITS"
        return out
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(int(n_boot)):
        idx = _resample(groups, rng)
        if idx.size == 0:
            continue
        lin_b = None if lin_codes is None else np.asarray(lin_codes)[idx]
        b = _chain_slope(x[idx], y[idx], cell_codes[idx], n_cells, lin_b, n_lins)
        if np.isfinite(b):
            draws.append(b)
    if draws:
        array = np.asarray(draws, dtype=float)
        out["ci_lo"] = float(np.quantile(array, 0.025))
        out["ci_hi"] = float(np.quantile(array, 0.975))
        out["n_boot_valid"] = int(array.size)
    return out


# ---------------------------------------------------------------- analyses


def family_group_fe(frame, n_boot, seed):
    rows = []
    for family in FAMILIES:
        sub = frame[frame["family"] == family]
        if sub.empty:
            continue
        cell_codes, n_cells = _codes(sub["cell"])
        lin_codes, n_lins = _codes(sub["lineage_stratum"])
        specs = (
            ("group_fe_raw", "presence_margin", "rescue_contrib"),
            ("group_fe_z", "margin_z_cell", "rescue_z_cell"),
        )
        for model, xcol, ycol in specs:
            fit = fe_slope(
                sub[xcol], sub[ycol], cell_codes, n_cells, n_boot, seed,
                lin_codes, n_lins,
            )
            rows.append(
                {
                    "family": family,
                    "model": model,
                    "beta": fit["beta"],
                    "ci_lo": fit["ci_lo"],
                    "ci_hi": fit["ci_hi"],
                    "n_rows": int(len(sub)),
                    "n_genomes": int(sub["genome_id"].nunique()),
                    "n_groups": n_cells,
                    "n_lineages": n_lins,
                    "n_fit": fit["n_fit"],
                }
            )
    return rows


def lineage_slopes(frame, n_boot, seed):
    rows = []
    for family in FAMILIES:
        sub = frame[frame["family"] == family]
        if sub.empty:
            continue
        sub = sub[sub["lineage_stratum"].astype(str) != "none"]
        counts = sub.groupby("lineage_stratum")["genome_id"].nunique().sort_index()
        for lineage, n_genomes in counts.items():
            if int(n_genomes) < MIN_STRATUM_GENOMES:
                continue
            part = sub[sub["lineage_stratum"] == lineage]
            cell_codes, n_cells = _codes(part["cell"])
            fit = fe_slope(
                part["presence_margin"], part["rescue_contrib"],
                cell_codes, n_cells, n_boot, seed,
            )
            rows.append(
                {
                    "family": family,
                    "lineage": lineage,
                    "n_genomes": int(n_genomes),
                    "beta": fit["beta"],
                    "ci_lo": fit["ci_lo"],
                    "ci_hi": fit["ci_hi"],
                    "degenerate": bool(
                        not np.isfinite(fit["beta"]) or int(n_genomes) < 5
                    ),
                }
            )
    return rows


def pooled_slope(frame, n_boot, seed):
    cell_labels = frame["family"].astype(str) + "::" + frame["cell"].astype(str)
    lin_labels = frame["family"].astype(str) + "::" + frame["lineage_stratum"].astype(str)
    genome_labels = frame["family"].astype(str) + "::" + frame["genome_id"].astype(str)
    cell_codes, n_cells = _codes(cell_labels)
    lin_codes, n_lins = _codes(lin_labels)
    g_codes, n_g = _codes(genome_labels)
    return fe_slope(
        frame["presence_margin"], frame["rescue_contrib"],
        cell_codes, n_cells, n_boot, seed, lin_codes, n_lins,
        cluster_codes=g_codes, n_clusters=n_g,
    )


def leave_one_family_out(frame, n_boot, seed):
    out = {}
    for family in FAMILIES:
        sub = frame[frame["family"] != family]
        fit = pooled_slope(sub, n_boot, seed)
        out[family] = {
            "beta": fit["beta"],
            "ci_lo": fit["ci_lo"],
            "ci_hi": fit["ci_hi"],
            "n_genomes": int(sub["genome_id"].nunique()),
        }
    return out


def tier_of(fam_rows, pooled):
    raw = {r["family"]: r for r in fam_rows if r["model"] == "group_fe_raw"}
    betas = [raw[f]["beta"] for f in FAMILIES] if all(f in raw for f in FAMILIES) else []
    cis = [raw[f]["ci_hi"] for f in FAMILIES] if len(betas) == len(FAMILIES) else []
    all_negative = bool(
        betas
        and all(np.isfinite(b) and b < 0 for b in betas)
        and all(np.isfinite(c) and c < 0 for c in cis)
        and np.isfinite(pooled["ci_hi"])
        and pooled["ci_hi"] < 0
    )
    if all_negative:
        return "tier1_consistent_negative"
    if betas and any(np.isfinite(b) and b > 0 for b in betas):
        return "tier3_positive_in_at_least_one_family"
    return "tier2_partial"


# ---------------------------------------------------------------- reporting


def _fmt(value):
    if value is None or not np.isfinite(value):
        return "nan"
    return f"{value:+.4f}"


def _ci(row):
    return f"[{_fmt(row['ci_lo'])}, {_fmt(row['ci_hi'])}]"


def build_report(fam_rows, lin_rows, pooled, loo, tier, meta):
    lines = []
    add = lines.append
    add("# 群内 / 谱系内 presence_margin 剂量律：跨家族检验")
    add("")
    add(f"日期 {DATE} · base commit `{BASE_COMMIT}` · post-hoc 探索性分析")
    add("")
    add("## 问题")
    add("")
    add(
        "在 `rescue_contrib` 上，`presence_margin` 的**群内（cell 固定效应）**斜率"
        "是否在 ctxm、shv、tem 三家族同向为负？若为负，其量级与不确定性如何，"
        "并在吸收谱系构成后是否仍成立？"
    )
    add("")
    add("## 数据")
    add("")
    add(f"- 输入：`{meta['input_rel']}`（{meta['input_rows']} 行，"
        f"sha256 `{meta['input_sha']}`）")
    add(f"- 家族行数：ctxm {meta['family_rows']['ctxm']} / shv "
        f"{meta['family_rows']['shv']} / tem {meta['family_rows']['tem']}")
    add("- `cell` 与 `lineage_stratum` 为冻结的 descriptive 原型指派"
        "（frozen B4b.2c descriptive prototype assignment），非重新聚类结果")
    add(f"- 谱系纳入阈值：n_genomes >= {MIN_STRATUM_GENOMES}")
    if meta["prereg"]:
        for item in meta["prereg"]:
            add(f"- `--prereg` 行数校验：`{item['name']}` {item['rows']} 行"
                f"（预期 {item['expected']}）")
    else:
        add("- `--prereg` 未提供，未做行数交叉校验")
    add("")
    add("## 方法")
    add("")
    add("**2026-11-09纠错重放**：旧实现实际为组内行重采样；本版才按所述整组抽样。"
        "保留历史输入和描述性点估计，不据CI修复认证训练数据或因果解释。")
    add("")
    add("**1. 逐家族组内 FE。** 对每个家族取子集，先按 `cell` 对 `presence_margin`"
        " 与 `rescue_contrib` 去均值，再按 `lineage_stratum` 对已去均值变量二次去均值，"
        "对二次去均值后的点做 OLS 取斜率；`group_fe_z` 为同一流程作用于 "
        "`margin_z_cell` / `rescue_z_cell`。置信区间由**按 `cell` 整块重采样**的"
        "分层 bootstrap 给出（重采样内重跑完整两次去均值链），百分位 2.5/97.5。")
    add("")
    add("**2. 逐谱系斜率。** 对 `family × lineage_stratum` 中 `lineage_stratum != none`"
        f" 且 n_genomes >= {MIN_STRATUM_GENOMES} 的层，做单层 cell FE 斜率与"
        " cell 聚类 bootstrap；层内 genome 数不足者跳过。")
    add("")
    add("**3. pooled 两层 FE。** 三族拼接后构造 `family::cell` 与 "
        "`family::lineage_stratum`；先按 `family::cell` 去均值，再按 "
        "`family::lineage_stratum` 对已去均值变量二次去均值，OLS 取斜率；"
        "bootstrap 按 `family::genome_id` 整块重采样。另做 3 个 leave-one-family-out "
        "点估计 + 同口径 CI。")
    add("")
    add(f"**重采样设置。** B = {meta['n_boot']}，seed = {meta['seed']}"
        "（post-hoc 口径，非主结果 B=10,000 协议）。")
    add("")
    add("**判定规则（本轮沿用历史脚本常量 `TIER_RULE`；事后分析，不是独立预注册验证）。**")
    add("")
    add(f"> {TIER_RULE}")
    add("")
    add("## 结果 1：逐家族组内 FE")
    add("")
    add("| family | model | beta | 95% CI | n_rows | n_genomes | n_groups | n_fit |")
    add("|---|---|---|---|---|---|---|---|")
    for row in fam_rows:
        add(f"| {row['family']} | {row['model']} | {_fmt(row['beta'])} | {_ci(row)} | "
            f"{row['n_rows']} | {row['n_genomes']} | {row['n_groups']} | {row['n_fit']} |")
    add("")
    add("## 结果 2：逐谱系斜率（cell FE，原始口径）")
    add("")
    add("| family | lineage | n_genomes | beta | 95% CI | degenerate |")
    add("|---|---|---|---|---|---|")
    for row in lin_rows:
        add(f"| {row['family']} | {row['lineage']} | {row['n_genomes']} | "
            f"{_fmt(row['beta'])} | {_ci(row)} | {row['degenerate']} |")
    betas = [r["beta"] for r in lin_rows if np.isfinite(r["beta"])]
    if betas:
        n_neg = sum(1 for b in betas if b < 0)
        add("")
        add(f"- {len(lin_rows)} 个谱系层中 beta 有限者 {len(betas)} 个，为负 {n_neg} 个；"
            f"beta 中位数 {np.median(betas):+.4f}。")
    add("")
    add("## 结果 3：pooled 两层 FE 与 leave-one-family-out")
    add("")
    add("| 口径 | beta | 95% CI | n / n_genomes |")
    add("|---|---|---|---|")
    add(f"| pooled（三族） | {_fmt(pooled['beta'])} | {_ci(pooled)} | n={pooled['n']} |")
    for fam, row in loo.items():
        add(f"| 去掉 {fam} | {_fmt(row['beta'])} | {_ci(row)} | n_genomes={row['n_genomes']} |")
    add("")
    add("## 档位判定")
    add("")
    add(f"**{tier}**")
    add("")
    raw = {r["family"]: r for r in fam_rows if r["model"] == "group_fe_raw"}
    for family in FAMILIES:
        if family in raw:
            row = raw[family]
            add(f"- {family}: group_fe_raw beta {_fmt(row['beta'])}，"
                f"CI {_ci(row)} → 显著为负 = "
                f"{bool(np.isfinite(row['beta']) and row['beta'] < 0 and np.isfinite(row['ci_hi']) and row['ci_hi'] < 0)}")
    add(f"- pooled: beta {_fmt(pooled['beta'])}，CI {_ci(pooled)} → "
        f"零被排除 = {bool(np.isfinite(pooled['ci_lo']) and np.isfinite(pooled['ci_hi']) and (pooled['ci_lo'] > 0 or pooled['ci_hi'] < 0))}")
    add("")
    add("## 与既有 ctxm 口径对照（引用，未重算）")
    add("")
    add("- `results/ctxm_axis_semantics/` 已报告：CTX-M `group_fe_raw` = "
        "−0.0070 [−0.6128, +0.5994]，`group_fe_z` = −0.0170 [−0.0855, +0.0485]，"
        "`raw_cell_demeaned`（cell 层塌缩口径）= +0.8599 [+0.1930, +1.4840]。")
    add("- 本脚本 `group_fe_raw` / `group_fe_z` 的点估计与上述两列同口径；"
        "本版CI改为整组抽样，与旧cell内行重采样区间不能混用。"
        "`raw_cell_demeaned` 属于 cell 层塌缩，不在本脚本输出中，不可直接比较。")
    add("")
    add("## 局限")
    add("")
    add("1. **post-hoc 探索性**：本分析在既有基准判定之后发起，B=2000、单 seed；"
        "不满足主结果 B=10,000 + 3-seed 协议，不得当作确认性证据。")
    add("2. **cell / lineage 标签是冻结的 descriptive 原型指派**，非独立重新聚类；"
        "标签误差会以群内方差形式进入斜率。")
    add("3. **物种构成混杂**：家族内物种分布不均，cell 固定效应只吸收被定义的 cell "
        "层，未控制物种或样本年限。")
    add("4. **两阶段顺序去均值**（cell 后 lineage）不严格等价于双维 within 变换；"
        "本分析将其作为描述性近似，未迭代至收敛。")
    add("5. **CTX-M 仅 2 条谱系**达到 n >= "
        f"{MIN_STRATUM_GENOMES}，谱系结论主要由 shv / tem 提供。")
    add("6. NaN 以 `nan` 显示；`n_fit` 为斜率实际参与拟合的行数。")
    add("7. 家族级cell只有7–9组；同一genome可能跨cell出现，"
        "修正抽样实现不自动消除交叉相关性。pooled的family::genome分组"
        "也不自动吸收同一genome跨family的相关性。")
    add("")
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------- main


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--per-genome-annotated",
        default=str(DEFAULT_INPUT),
        help="per-genome annotated CSV (default: results/ctxm_axis_semantics/...)",
    )
    parser.add_argument(
        "--prereg",
        nargs=2,
        default=None,
        metavar=("SHV_CTXM", "TEM"),
        help="optional prereg per-genome CSVs; missing files are skipped",
    )
    parser.add_argument("--B", type=int, default=2000, help="bootstrap resamples")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--out", default=DEFAULT_OUT, help="output directory")
    args = parser.parse_args(argv)

    input_path = Path(args.per_genome_annotated).resolve()
    frame = pd.read_csv(input_path)
    missing = [c for c in REQUIRED_COLS if c not in frame.columns]
    if missing:
        raise SystemExit(f"missing required columns: {missing}")
    frame = frame[frame["family"].astype(str).isin(FAMILIES)].copy()
    frame["family"] = frame["family"].astype(str)

    prereg_meta = []
    for raw_path in args.prereg or []:
        path = Path(raw_path)
        if not path.exists():
            continue
        rows = max(0, sum(1 for _ in path.open("rb")) - 1)
        expected = PREREG_EXPECTED_ROWS.get(path.name)
        prereg_meta.append({"name": path.name, "rows": rows, "expected": expected})
        if expected is not None and rows != expected:
            raise SystemExit(f"prereg row count mismatch: {path.name} {rows} != {expected}")

    out_dir = Path(args.out)
    if any((out_dir / name).exists() for name in PRODUCTS):
        raise SystemExit(f"refusing to overwrite existing products: {out_dir}")
    out_dir.mkdir(parents=True, exist_ok=True)

    fam_rows = family_group_fe(frame, args.B, args.seed)
    lin_rows = lineage_slopes(frame, args.B, args.seed)
    pooled = pooled_slope(frame, args.B, args.seed)
    loo = leave_one_family_out(frame, args.B, args.seed)
    tier = tier_of(fam_rows, pooled)

    meta = {
        "n_boot": int(args.B),
        "seed": int(args.seed),
        "input_rel": str(input_path.relative_to(REPO)) if input_path.is_relative_to(REPO) else str(input_path),
        "input_rows": int(len(frame)),
        "input_sha": sha256_file(input_path),
        "family_rows": {
            fam: int((frame["family"] == fam).sum()) for fam in FAMILIES
        },
        "prereg": prereg_meta,
        "n_genomes": int(frame["genome_id"].nunique()),
        "n_cells": int(frame["cell"].nunique()),
        "n_lineages": int(frame["lineage_stratum"].nunique()),
    }

    family_path = out_dir / "family_group_fe.csv"
    pd.DataFrame(fam_rows, columns=[
        "family", "model", "beta", "ci_lo", "ci_hi",
        "n_rows", "n_genomes", "n_groups", "n_fit",
    ]).to_csv(family_path, index=False, float_format="%.6f")

    lineage_path = out_dir / "lineage_slopes.csv"
    pd.DataFrame(lin_rows, columns=[
        "family", "lineage", "n_genomes", "beta", "ci_lo", "ci_hi", "degenerate",
    ]).to_csv(lineage_path, index=False, float_format="%.6f")

    pooled_path = out_dir / "pooled_stats.json"
    pooled_stats = {
        "pooled": {
            "beta": pooled["beta"],
            "ci_lo": pooled["ci_lo"],
            "ci_hi": pooled["ci_hi"],
            "n": pooled["n"],
            "n_fit": pooled["n_fit"],
            "n_boot_valid": pooled["n_boot_valid"],
        },
        "loo": loo,
        "verdict": tier,
        "verdict_rule": TIER_RULE,
        "protocol": {
            "n_boot": int(args.B),
            "seed": int(args.seed),
            "bootstrap_unit_family": "cell",
            "bootstrap_unit_pooled": "family::genome_id",
            "demean": "cell_then_lineage_stratum",
            "note": (
                "post-hoc descriptive：单 seed、B=2000，非主口径"
                "（3-seed mean±std + paired B=10000）"
            ),
        },
        "cohort_check": {
            "input_rel": meta["input_rel"],
            "input_rows": meta["input_rows"],
            "family_rows": meta["family_rows"],
            "prereg": meta["prereg"],
        },
        "controls": {
            "slope_fit": "raw_cell_demeaned",
            "slope_fit_z": "z_within_cell",
            "note": "对照口径命名映射；本脚本统计量自写，未调用 ctxm_axis_semantics 的拟合函数",
        },
        "note": (
            "post-hoc 描述性分析：B=2000、单 seed，非主结果 B=10,000 + 3-seed 协议；"
            "两阶段顺序去均值是双维 within 变换的近似"
        ),
    }
    pooled_path.write_text(
        json.dumps(pooled_stats, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    report_path = out_dir / "report.md"
    report_path.write_text(
        build_report(fam_rows, lin_rows, pooled, loo, tier, meta), encoding="utf-8"
    )

    modules = [
        REPO / "experiments" / "rescue_dose_response_eval.py",
        REPO / "experiments" / "ctxm_axis_semantics.py",
        REPO / "scripts" / "amr_contract.py",
    ]
    provenance = {
        "n_boot": int(args.B),
        "boot_seed": int(args.seed),
        "min_stratum_genomes": MIN_STRATUM_GENOMES,
        "inputs": [
            {
                "path": meta["input_rel"],
                "sha256": meta["input_sha"],
                "rows": meta["input_rows"],
            }
        ],
        "modules": [
            {"path": str(p.relative_to(REPO)), "sha256": sha256_file(p)}
            for p in modules
            if p.exists()
        ],
        "base_commit": BASE_COMMIT,
        "date": DATE,
    }
    provenance_path = out_dir / "provenance.json"
    provenance_path.write_text(
        json.dumps(provenance, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    write_sidecars(
        [family_path, lineage_path, pooled_path, report_path, provenance_path]
    )

    print(f"OK verdict={tier} products={len(PRODUCTS)} out={out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
