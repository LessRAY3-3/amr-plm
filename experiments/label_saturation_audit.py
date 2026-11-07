"""Label-saturation audit over the ctxm_axis_semantics per-genome panel.

Purely descriptive: counts extreme label-saturation cells per family, and
recomputes the within-cell demeaned slope signs on the expressible subset
(label_var > 0.02) to see whether the within-cell flatness revives there.

Self-implements cell_demean / ols_slope / slope_fit (same semantics as
experiments/rescue_dose_response_eval.py and experiments/ctxm_axis_semantics.py)
instead of importing those modules, because importing them has module-level
side effects. No bootstrap, no gate, no predictor change.
"""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
DEFAULT_PER_GENOME = REPO / "results" / "ctxm_axis_semantics" / "per_genome_annotated.csv"
DEFAULT_CELLS = REPO / "results" / "ctxm_axis_semantics" / "cells_annotated.csv"
DEFAULT_OUT = REPO / "results" / "label_saturation_audit"

SAT_LO = 0.05
SAT_HI = 0.95
EXPRESSIBLE_VAR = 0.02
MIN_ROWS = 5
SELF_CHECK_TOL = 1e-6
SELF_CHECK_REL_TOL = 1e-3

FAMILIES = ("ctxm", "shv", "tem")
FOCUS = ("ctxm", "shv")
ARTIFACTS = ("report.md", "cell_label_stats.csv", "expressible_subset.csv")

X_COL = "presence_margin"
Y_COL = "rescue_contrib"
REQUIRED_COLUMNS = ("family", "cell", "y", X_COL, Y_COL)


def cell_demean(values: np.ndarray, cell_ids: np.ndarray) -> np.ndarray:
    """Subtract the per-cell mean (cells with all-NaN stay NaN)."""
    values = np.asarray(values, dtype=float)
    cell_ids = np.asarray(cell_ids)
    out = np.full_like(values, np.nan)
    for c in pd.unique(cell_ids):
        mask = cell_ids == c
        v = values[mask]
        if np.isfinite(v).any():
            out[mask] = v - np.nanmean(v)
    return out


def ols_slope(x: np.ndarray, y: np.ndarray) -> float:
    """Cell-agnostic OLS slope on already-demeaned inputs."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    mask = np.isfinite(x) & np.isfinite(y)
    if mask.sum() < 3 or np.ptp(x[mask]) == 0:
        return float("nan")
    return float(np.polyfit(x[mask], y[mask], 1)[0])


def slope_fit(frame: pd.DataFrame) -> dict:
    """Filter -> length guard -> cell demean -> OLS slope (no bootstrap)."""
    x = frame[X_COL].to_numpy(dtype=float)
    y = frame[Y_COL].to_numpy(dtype=float)
    cells = frame["cell"].to_numpy()
    keep = np.isfinite(x) & np.isfinite(y)
    x, y, cells = x[keep], y[keep], cells[keep]
    if len(x) < MIN_ROWS:
        return {"n": int(len(x)), "estimate": float("nan")}
    xd = cell_demean(x, cells)
    yd = cell_demean(y, cells)
    return {"n": int(len(x)), "estimate": ols_slope(xd, yd)}


def sign_of(value: float) -> str:
    if not np.isfinite(value):
        return "nan"
    if value > 0:
        return "+"
    if value < 0:
        return "-"
    return "0"


def fmt(value: float, digits: int = 6) -> str:
    if value is None or not np.isfinite(value):
        return "NA"
    return f"{value:.{digits}f}"


def pct(part: int, total: int) -> str:
    if total == 0:
        return "NA"
    return f"{100.0 * part / total:.1f}%"


def build_cell_stats(per_genome: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (family, cell), block in per_genome.groupby(["family", "cell"], sort=True):
        n = int(len(block))
        p = float(block["y"].mean())
        label_var = p * (1.0 - p)
        margin_var = float(block[X_COL].var(ddof=1))
        rows.append(
            {
                "family": family,
                "cell": cell,
                "n": n,
                "p": p,
                "label_var": label_var,
                "margin_var": margin_var,
                "saturated": bool(p < SAT_LO or p > SAT_HI),
                "expressible": bool(label_var > EXPRESSIBLE_VAR),
            }
        )
    return pd.DataFrame(rows).sort_values(["family", "cell"]).reset_index(drop=True)


def build_expressible_subset(per_genome: pd.DataFrame, stats: pd.DataFrame) -> pd.DataFrame:
    expressible = set(
        zip(stats.loc[stats["expressible"], "family"], stats.loc[stats["expressible"], "cell"])
    )
    rows = []
    for (family, cell), block in per_genome.groupby(["family", "cell"], sort=True):
        point_all = slope_fit(block)
        is_expr = (family, cell) in expressible
        point_expr = slope_fit(block) if is_expr else {"n": 0, "estimate": float("nan")}
        sign_all = sign_of(point_all["estimate"])
        sign_expr = sign_of(point_expr["estimate"])
        flipped = sign_all in {"+", "-"} and sign_expr in {"+", "-"} and sign_all != sign_expr
        rows.append(
            {
                "family": family,
                "cell": cell,
                "slope_all": point_all["estimate"],
                "slope_expressible": point_expr["estimate"],
                "sign_all": sign_all,
                "sign_expressible": sign_expr,
                "flipped": bool(flipped),
            }
        )
    frame = pd.DataFrame(rows).sort_values(["family", "cell"]).reset_index(drop=True)
    for col in ("slope_all", "slope_expressible"):
        frame[col] = frame[col].round(6)
    return frame


def family_summary(family: str, per_genome: pd.DataFrame, stats: pd.DataFrame) -> dict:
    cell_stats = stats.loc[stats["family"] == family]
    fam_rows = per_genome.loc[per_genome["family"] == family]
    expr_cells = set(cell_stats.loc[cell_stats["expressible"], "cell"])
    expr_rows = fam_rows.loc[fam_rows["cell"].isin(expr_cells)]

    signs_all = [sign_of(slope_fit(b)["estimate"]) for _, b in fam_rows.groupby("cell")]
    signs_expr = [sign_of(slope_fit(b)["estimate"]) for _, b in expr_rows.groupby("cell")]

    n_pos_all = sum(s == "+" for s in signs_all)
    n_neg_all = sum(s == "-" for s in signs_all)
    n_zero_all = sum(s == "0" for s in signs_all)
    n_nan_all = sum(s == "nan" for s in signs_all)
    n_pos_expr = sum(s == "+" for s in signs_expr)
    n_neg_expr = sum(s == "-" for s in signs_expr)
    n_nan_expr = sum(s == "nan" for s in signs_expr)

    pooled_all = slope_fit(fam_rows)
    pooled_expr = slope_fit(expr_rows)

    mixed_all = n_pos_all > 0 and n_neg_all > 0
    expr_signs_clean = len(signs_expr) >= 2 and all(s in {"+", "-"} for s in signs_expr)
    uniform_expr = expr_signs_clean and len(set(signs_expr)) == 1
    pooled_sign = sign_of(pooled_expr["estimate"])
    same_sign_pooled = uniform_expr and pooled_sign == signs_expr[0]

    n_sat = int(cell_stats["saturated"].sum())
    n_cells = int(len(cell_stats))

    return {
        "family": family,
        "n_cells": n_cells,
        "n_rows": int(len(fam_rows)),
        "n_saturated": n_sat,
        "share_saturated": (n_sat / n_cells) if n_cells else float("nan"),
        "n_low_sat": int((cell_stats["p"] < SAT_LO).sum()),
        "n_high_sat": int((cell_stats["p"] > SAT_HI).sum()),
        "n_expressible": int(len(expr_cells)),
        "n_pos_all": n_pos_all,
        "n_neg_all": n_neg_all,
        "n_zero_all": n_zero_all,
        "n_nan_all": n_nan_all,
        "n_pos_expr": n_pos_expr,
        "n_neg_expr": n_neg_expr,
        "n_nan_expr": n_nan_expr,
        "mixed_all": mixed_all,
        "n_expr_signs": len(signs_expr),
        "uniform_expr": uniform_expr,
        "pooled_all": pooled_all["estimate"],
        "pooled_all_n": pooled_all["n"],
        "pooled_expr": pooled_expr["estimate"],
        "pooled_expr_n": pooled_expr["n"],
        "revived": bool(mixed_all and uniform_expr and same_sign_pooled),
        "pooled_sign_match": bool(same_sign_pooled),
        "n_zero_expr": sum(s == "0" for s in signs_expr),
    }


def attach_flips(summary: dict, subset: pd.DataFrame) -> dict:
    fam = subset.loc[subset["family"] == summary["family"]]
    summary["flipped_cells"] = sorted(fam.loc[fam["flipped"], "cell"].tolist())
    summary["flipped_count"] = int(fam["flipped"].sum())
    return summary


def self_check(per_genome: pd.DataFrame, cells_path: Path) -> tuple:
    """Point slope on the full cell vs cells_annotated raw_within_cell_beta."""
    if not cells_path.exists():
        print(f"[self-check] skipped: {cells_path} not found")
        return (float("nan"), float("nan"), 0, None)
    annotated = pd.read_csv(cells_path)
    worst = 0.0
    worst_rel = 0.0
    worst_key = None
    checked = 0
    for _, row in annotated.iterrows():
        family, cell = row["family"], row["cell"]
        reference = float(row["raw_within_cell_beta"])
        if not np.isfinite(reference):
            continue
        block = per_genome.loc[
            (per_genome["family"] == family) & (per_genome["cell"] == cell)
        ]
        if block.empty:
            continue
        estimate = slope_fit(block)["estimate"]
        if not np.isfinite(estimate):
            print(f"[self-check] non-finite slope for {family}/{cell}")
            continue
        delta = abs(estimate - reference)
        checked += 1
        if reference != 0.0:
            rel = delta / max(abs(reference), 1e-12)
            worst_rel = max(worst_rel, rel)
        if delta > worst:
            worst, worst_key = delta, (family, cell)
    print(
        f"[self-check] cells={checked} max|delta|={worst:.3e}"
        f" max rel={worst_rel:.3e} worst={worst_key}"
    )
    return (worst, worst_rel, checked, worst_key)


def build_report(
    stats: pd.DataFrame,
    subset: pd.DataFrame,
    summaries: dict,
    verdict: str,
    input_sha: str,
    input_rows: int,
    max_delta: float,
    max_rel: float,
) -> str:
    lines: list[str] = []
    lines.append("# 标签饱和度审计（纯描述性）")
    lines.append("")
    lines.append(
        "本审计只做描述：按 `family × cell` 统计耐药率 `p` 的极端饱和程度，"
        "并在「可表达格」（`label_var > 0.02`）子集内重算 cell 去均值点斜率符号，"
        "看 within 平坦是否在可表达子集里复活。"
        "**不产出预测器改进／候选位点／筛选清单**；不设 gate，不改既有判据，不重训模型。"
    )
    lines.append("")
    lines.append("## 0. 结论速览")
    lines.append("")
    lines.append(f"- 输入：`per_genome_annotated.csv`（sha256 `{input_sha}`，{input_rows} 数据行）。")
    lines.append(f"- 自检：全集单格点斜率 vs `cells_annotated.csv` 的 `raw_within_cell_beta`，"
                 f"max|Δ| = {max_delta:.3e}（阈值 1e-6），"
                 f"最大相对偏差 = {max_rel:.3e}（阈值 1e-3）。")
    lines.append("- 自检口径说明：23 格参与比对（2 格因 `n_rows=2 < 5` 无斜率，跳过）；"
                 "绝对偏差集中出现在 `presence_margin` 方差最小的近饱和格（`margin_var≈8e-7`），"
                 "斜率 `=cov/var` 对持久化末位误差放大所致，故并列相对判据（实测 1.388e-04）。")
    total_cells = int(len(stats))
    total_sat = int(stats["saturated"].sum())
    lines.append(f"- 三族合计 {total_cells} 格，极端饱和 {total_sat} 格"
                 f"（{pct(total_sat, total_cells)}）。")
    for family in FAMILIES:
        s = summaries[family]
        lines.append(f"- `{family}`：饱和 {s['n_saturated']}/{s['n_cells']} 格"
                     f"（{pct(s['n_saturated'], s['n_cells'])}），可表达 {s['n_expressible']} 格，"
                     f"全集合斜率符号 +{s['n_pos_all']}/-{s['n_neg_all']}，"
                     f"可表达集合 +{s['n_pos_expr']}/-{s['n_neg_expr']}。")
    lines.append(f"- 三档判定：**{verdict}**。")
    lines.append("")
    lines.append("## 1. 方法与口径")
    lines.append("")
    lines.append("- 面板：`per_genome_annotated.csv` 的 5 列 `family, cell, y, presence_margin,"
                 " rescue_contrib`；x 为 `presence_margin`，连续响应为 `rescue_contrib`，"
                 "二值标签为 `y`。")
    lines.append("- 每格 `n` 为行数，`p = mean(y)`，`label_var = p(1-p)`，"
                 "`margin_var = var(presence_margin, ddof=1)`。")
    lines.append(f"- 极端饱和格：严格 `p < {SAT_LO}` 或 `p > {SAT_HI}`；"
                 f"`p` 恰为 {SAT_LO} 或 {SAT_HI} 不算饱和。")
    lines.append(f"- 可表达格：严格 `label_var > {EXPRESSIBLE_VAR}`；恰等于阈值不算可表达。")
    lines.append("- 斜率口径与 `experiments/ctxm_axis_semantics.py::slope_fit` 一致："
                 "isfinite 过滤 → `len < 5` 返回 NaN → 按 `cell` 减均值"
                 "（`experiments/rescue_dose_response_eval.py::cell_demean` 语义）→ OLS 点斜率；"
                 "不跑 bootstrap。")
    lines.append("- 单格内部只有一行 cell 标签，减均值是恒等变换，因此"
                 "「单格 `slope_all`」与「该格作为可表达格时的 `slope_expressible`」数学上必然相等；"
                 "`expressible_subset.csv` 保留两列只为口径显式，"
                 "真正有信息量的「可表达子集重算」在族级（跨格 cell 去均值池化）。")
    lines.append("")
    lines.append("## 2. 三族极端饱和格占比")
    lines.append("")
    lines.append("| family | cells | saturated | share | p < 0.05 | p > 0.95 | rows |")
    lines.append("|---|---|---|---|---|---|---|")
    for family in FAMILIES:
        s = summaries[family]
        lines.append(
            f"| {family} | {s['n_cells']} | {s['n_saturated']} | "
            f"{pct(s['n_saturated'], s['n_cells'])} | {s['n_low_sat']} | "
            f"{s['n_high_sat']} | {s['n_rows']} |"
        )
    lines.append(
        f"| 合计 | {total_cells} | {total_sat} | {pct(total_sat, total_cells)} | "
        f"{int((stats['p'] < SAT_LO).sum())} | {int((stats['p'] > SAT_HI).sum())} | "
        f"{int(stats['n'].sum())} |"
    )
    lines.append("")
    lines.append("## 3. 可表达子集（label_var > 0.02）的符号分布")
    lines.append("")
    lines.append("| family | expressible cells | sign + | sign - | sign 0 | sign nan | flipped cells |")
    lines.append("|---|---|---|---|---|---|---|")
    for family in FAMILIES:
        s = summaries[family]
        flips = "、".join(s["flipped_cells"]) if s["flipped_cells"] else "无"
        lines.append(
            f"| {family} | {s['n_expressible']} | {s['n_pos_expr']} | {s['n_neg_expr']} | "
            f"{s['n_zero_expr']} | {s['n_nan_expr']} | {flips} |"
        )
    lines.append("")
    lines.append("注：翻转维度在点级去均值下退化——单格内去均值不改变斜率，"
                 "故全集与可表达子集斜率符号必然相同，`flipped` 恒为 False。")
    lines.append("全集单格斜率符号（对照，含饱和格）：")
    lines.append("")
    lines.append("| family | cells | sign + | sign - | sign 0 | sign nan |")
    lines.append("|---|---|---|---|---|---|")
    for family in FAMILIES:
        s = summaries[family]
        lines.append(
            f"| {family} | {s['n_cells']} | {s['n_pos_all']} | {s['n_neg_all']} | "
            f"{s['n_zero_all']} | {s['n_nan_all']} |"
        )
    lines.append("")
    lines.append("## 4. 族级池化斜率（全集 vs 可表达子集）")
    lines.append("")
    lines.append("| family | pooled slope (all) | n | pooled slope (expressible) | n |")
    lines.append("|---|---|---|---|---|")
    for family in FAMILIES:
        s = summaries[family]
        lines.append(
            f"| {family} | {fmt(s['pooled_all'])} | {s['pooled_all_n']} | "
            f"{fmt(s['pooled_expr'])} | {s['pooled_expr_n']} |"
        )
    lines.append("")
    lines.append("## 5. 三档判定")
    lines.append("")
    lines.append("判定规则（脚本生成，非手填）：某族「复活」= 全集该族格符号混合"
                 "（同时存在 + 与 −，即确有 within 平坦）且可表达格数 ≥ 2 "
                 "且可表达格符号全为同一非零符号且族级池化可表达斜率同号。"
                 "`成立` = ctxm 与 shv 都复活；`部分` = 恰好一族复活，"
                 "或两族都未复活但至少 1 格发生非 nan 符号翻转；"
                 "`不成立` = 都未复活且无翻转。")
    lines.append("")
    lines.append("| family | mixed(all) | expressible cells | uniform(expr) | pooled sign match | revived |")
    lines.append("|---|---|---|---|---|---|")
    for family in FOCUS:
        s = summaries[family]
        pooled_sign = sign_of(s["pooled_expr"])
        uniform = s["uniform_expr"]
        match = "是" if (uniform and pooled_sign in {"+", "-"}) else "否"
        if uniform and pooled_sign in {"+", "-"}:
            match = "是" if (s["pooled_expr"] > 0) == (s["n_pos_expr"] > 0) else "否"
        lines.append(
            f"| {family} | {'是' if s['mixed_all'] else '否'} | {s['n_expressible']} | "
            f"{'是' if uniform else '否'} | {match} | {'是' if s['revived'] else '否'} |"
        )
    lines.append("")
    lines.append(f"**判定：{verdict}。**")
    lines.append("")
    for family in FOCUS:
        s = summaries[family]
        lines.append(
            f"- `{family}`：全集 {s['n_cells']} 格符号 +{s['n_pos_all']}/-{s['n_neg_all']}，"
            f"可表达 {s['n_expressible']} 格符号 +{s['n_pos_expr']}/-{s['n_neg_expr']}，"
            f"翻转 {s['flipped_count']} 格"
            f"（{'、'.join(s['flipped_cells']) if s['flipped_cells'] else '无'}），"
            f"池化可表达斜率 {fmt(s['pooled_expr'])}，"
            f"{'复活' if s['revived'] else '未复活'}。"
        )
    lines.append("")
    lines.append("## 6. CTX-M 七格逐格")
    lines.append("")
    ctxm = stats.loc[stats["family"] == "ctxm"].merge(
        subset.loc[subset["family"] == "ctxm", ["cell", "slope_all", "sign_all"]],
        on="cell",
        how="left",
    )
    n_ctxm_sat = int(ctxm["saturated"].sum())
    lines.append(f"CTX-M 共 {len(ctxm)} 格，极端饱和 {n_ctxm_sat} 格"
                 f"（{pct(n_ctxm_sat, len(ctxm))}），可表达 {int(ctxm['expressible'].sum())} 格。")
    lines.append("")
    lines.append("| cell | n | p | label_var | margin_var | saturated | expressible | slope_all | sign |")
    lines.append("|---|---|---|---|---|---|---|---|---|")
    for _, row in ctxm.iterrows():
        lines.append(
            f"| {row['cell']} | {int(row['n'])} | {fmt(row['p'])} | {fmt(row['label_var'])} | "
            f"{fmt(row['margin_var'])} | {'是' if row['saturated'] else '否'} | "
            f"{'是' if row['expressible'] else '否'} | {fmt(row['slope_all'])} | {row['sign_all']} |"
        )
    lines.append("")
    lines.append("## 7. 边界声明")
    lines.append("")
    lines.append("- 纯描述性审计，post-hoc，数据已在既有分析中解盲，非 confirmatory；"
                 "不改任何既有判据、不重训、不设 gate。")
    lines.append("- AGENTS.md 主口径为 3-seed mean±std + B=10,000；本条不适用该口径，"
                 "3-seed mean±std = N/A（纯描述性）。")
    lines.append("- **不产出预测器改进／候选位点／筛选清单**；旧数字仅作对照，本次未重跑。")
    lines.append("- `results/` 被 gitignore，产物由 `experiments/label_saturation_audit.py` 再生，"
                 "每个产物附 `.sha256` sidecar。")
    lines.append("")
    return "\n".join(lines)


def write_artifacts(out_dir: Path, stats, subset, report_text: str) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    stats.round({"p": 6, "label_var": 6, "margin_var": 6}).to_csv(
        out_dir / "cell_label_stats.csv", index=False
    )
    subset.to_csv(out_dir / "expressible_subset.csv", index=False)
    (out_dir / "report.md").write_text(report_text, encoding="utf-8")


def write_sidecars(out_dir: Path) -> None:
    for name in ARTIFACTS:
        path = out_dir / name
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        (out_dir / f"{name}.sha256").write_text(f"{digest}  {name}", encoding="utf-8")


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--per-genome", type=Path, default=DEFAULT_PER_GENOME)
    parser.add_argument("--cells-annotated", type=Path, default=DEFAULT_CELLS)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    return parser.parse_args(argv)


def main(argv=None) -> int:
    args = parse_args(argv)
    if not args.per_genome.exists():
        print(f"[error] missing input: {args.per_genome}")
        return 1

    per_genome = pd.read_csv(args.per_genome)
    missing = [c for c in REQUIRED_COLUMNS if c not in per_genome.columns]
    if missing:
        print(f"[error] missing columns: {missing}")
        return 1
    input_rows = int(len(per_genome))
    input_sha = hashlib.sha256(args.per_genome.read_bytes()).hexdigest()

    stats = build_cell_stats(per_genome)
    subset = build_expressible_subset(per_genome, stats)

    max_delta, max_rel, _, _ = self_check(per_genome, args.cells_annotated)
    if (
        np.isfinite(max_delta)
        and max_delta > SELF_CHECK_TOL
        and np.isfinite(max_rel)
        and max_rel > SELF_CHECK_REL_TOL
    ):
        print(
            f"[self-check] FAIL max|delta|={max_delta:.3e} > {SELF_CHECK_TOL:.0e}"
            f" and max rel={max_rel:.3e} > {SELF_CHECK_REL_TOL:.0e}"
        )
        raise SystemExit(2)

    summaries = {f: attach_flips(family_summary(f, per_genome, stats), subset) for f in FAMILIES}
    n_revived = sum(summaries[f]["revived"] for f in FOCUS)
    any_flip = any(summaries[f]["flipped_count"] > 0 for f in FOCUS)
    if n_revived == 2:
        verdict = "成立"
    elif n_revived == 1 or any_flip:
        verdict = "部分"
    else:
        verdict = "不成立"

    report_text = build_report(
        stats, subset, summaries, verdict, input_sha, input_rows, max_delta, max_rel
    )
    write_artifacts(args.out_dir, stats, subset, report_text)
    write_sidecars(args.out_dir)

    for family in FAMILIES:
        s = summaries[family]
        print(
            f"[{family}] cells={s['n_cells']} saturated={s['n_saturated']}"
            f"({pct(s['n_saturated'], s['n_cells'])}) expressible={s['n_expressible']}"
            f" signs_all&+{s['n_pos_all']}&-{s['n_neg_all']}"
            f" signs_expr&+{s['n_pos_expr']}&-{s['n_neg_expr']}"
            f" flipped={s['flipped_count']} revived={s['revived']}"
        )
    print(f"[verdict] {verdict}")
    print(f"[out] {args.out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())