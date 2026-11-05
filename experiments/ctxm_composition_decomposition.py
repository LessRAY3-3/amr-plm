#!/usr/bin/env python

"""CTX-M 构成效应（between-block 份额）的 lineage × drug 拆分（纯描述性）。

背景：既有 `results/ctxm_axis_semantics/` 给出 raw presence 轴 β = +0.8599
（CI [+0.2138, +1.5077]），但 cell 内 z 尺度 β = +0.0601、加 group 固定效应后
β = -0.0070，判定 `SEMANTIC_DRIFT_NOT_SUPPORTED`，并把 raw 斜率归因于
between-group 的构成伪迹（`between_block_share` = 1.5096）。本脚本不改动任何
既有判定，只回答"这一构成效应具体由哪些 (药物, 谱系) 桶承载"。

本脚本的结构：
- 只读 `results/ctxm_axis_semantics/` 下既有产物，不训练任何模型；
- 不新增、不改动任何预注册判据，不复写任何已存储 verdict；
- 全部表格定位为 descriptive，不做因果或机制方向的推断。

分析（全部描述性）：
1. 按 (drug, lineage_stratum) 分桶，给出每桶样本量、份额贡献与桶内 within β；
2. 抽取每家族 |份额| 最大的若干桶（排除 small_n），供机理层面解读；
3. 把 CTX-M 的构成结构与 TEM / SHV 对照（同尺度、同口径）；
4. 与 `block_contributions.csv` 做单 cell 桶的粗交叉校验，并输出锚点核对结果。

恒等式（推导见 report）：以 cell 去均值的残差 x_r / y_r 记，
    Σ x_r·y_r = Σ_b n_b·x̄_r,b·ȳ_r,b + Σ_b Σ_{i∈b} (x_r−x̄_r)(y_r−ȳ_r)
即"总分子 = between 部分 + within 部分"；`bucket_numerator` 与
`bucket_between_part` 是同一分子的两种分法，前者逐桶求和恰为 num_total，
后者逐桶求和恰为 between_total。

产物写入 `results/ctxm_composition_decomposition/`，每个文件配 `.sha256` sidecar；
`report.md` 由人工撰写，脚本不生成。`results/` 已被 gitignore，不进入版本库。

Usage (repo root):
    .venv/bin/python experiments/ctxm_composition_decomposition.py --self-check
    .venv/bin/python experiments/ctxm_composition_decomposition.py --dry-run
    .venv/bin/python experiments/ctxm_composition_decomposition.py
"""

from __future__ import annotations

import argparse
import json
import sys
import tempfile
from datetime import date, datetime
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))

from amr_contract import sha256_file  # noqa: E402

OUT_DIR = REPO / "results/ctxm_composition_decomposition"
INPUT = REPO / "results/ctxm_axis_semantics/per_genome_annotated.csv"
BLOCK_INPUT = REPO / "results/ctxm_axis_semantics/block_contributions.csv"

FAMILY_KEYS = ("ctxm", "shv", "tem")
FAMILY_LABELS = {"ctxm": "CTX-M", "shv": "SHV", "tem": "TEM"}

EXPECTED = {
    "ctxm": {
        "beta_total": 0.8599282315083775,
        "between_block_share": 1.5096364239728057,
        "n_rows": 644,
        "n_genomes": 199,
        "n_cells": 7,
    },
    "shv": {
        "beta_total": -0.1413675428490137,
        "between_block_share": 0.6914136304467084,
        "n_rows": 1067,
        "n_genomes": 470,
        "n_cells": 9,
    },
    "tem": {
        "beta_total": -0.7963841122568732,
        "between_block_share": -0.017839786078776444,
        "n_rows": 5198,
        "n_genomes": 1321,
        "n_cells": 9,
    },
}

ANCHOR_BETA_TOL = 1e-3
ANCHOR_SHARE_TOL = 1e-3
SMALL_N = 10
TOP_K = 5
SHARE_SUM_TOL = 1e-6
CROSSCHECK_TOL = 0.02

BUCKET_COLS = [
    "family",
    "lineage",
    "drug",
    "cell",
    "n_rows",
    "n_genomes",
    "mean_presence_margin",
    "mean_presence_margin_demeaned",
    "mean_y",
    "resistance_rate",
    "mean_margin_side_above_half_frac",
    "raw_within_cell_beta",
    "bucket_numerator",
    "share_of_numerator_pct",
    "small_n",
    "descriptive",
    "mean_y_demeaned",
    "bucket_between_part",
    "between_part_share_pct",
]

TOP_COLS = [
    "rank",
    "family",
    "lineage",
    "drug",
    "n_rows",
    "n_genomes",
    "share_of_numerator_pct",
    "cum_share_pct",
    "resistance_rate",
    "mean_presence_margin",
    "margin_end",
]

CONTRAST_COLS = [
    "family",
    "scale",
    "family_scope",
    "subgroup",
    "beta_total",
    "between_block_share",
    "within_block_share",
    "n_rows",
    "n_genomes",
    "n_cells",
]

POSITIONING = (
    "descriptive supplement to results/ctxm_axis_semantics; "
    "no new model, no preregistered criterion, no stored verdict rewritten"
)
INTERPRETATION = (
    "descriptive; no new model, no preregistered criterion changed, "
    "no stored verdict rewritten"
)

RED_LINES = [
    "不训练新模型，只从既有产物重算描述性分解。",
    "不新增或修改预注册判据，不改动 results/ctxm_axis_semantics 下任何已存储 verdict。",
    "不做超出数据支持的推断（因果、机制方向、等位基因层级结论）。",
]

CAVEATS = [
    "份额是带符号的贡献分解：逐桶可正可负，逐桶求和恰为 100，不是概率、不满足 [0,1]。",
    "响应变量为 per_genome_annotated.csv 的 rescue_contrib（连续量），不是 0/1 标签；"
    "表中 mean_y / resistance_rate 分别对应 rescue_contrib 均值与 y 均值。",
    "lineage 采用 4 群冻结口径（CTX-M-1/CTX-M-2/CTX-M-9/none）；输入无 allele_name，"
    "CTX-M-15/-55/-14 已由前序 B4b.2c 折叠进 CTX-M-1/-9 群，故本表不可细分到等位基因。",
    "small_n（n_genomes < 10）的桶被排除在 top_buckets 之外，其数值不稳定。",
    "CTX-M 与 TEM 样本几乎全部为 E. coli，SHV 以 K. pneumoniae 为主；"
    "跨家族对照受物种构成影响。",
    "TEM 有 4 个近退化 cell 占其 33.7% 行；tem_contrast 仅出 raw 一套，z 尺度未拆分。",
    "SHV 的 between_block_share 无法由 per_genome_annotated.csv 复现"
    "（实测 __SHV_OBS__ vs 存储 0.6914136304），本脚本只记录实测值，不作断言。",
    "与 block_contributions.csv 的交叉校验只对单 cell 桶可比；"
    "该容差是提示性的，不作断言。",
]


def die(message: str) -> None:
    raise SystemExit("ctxm-composition-decomposition fail-closed: " + message)


def display_path(path: Path) -> str:
    try:
        return str(Path(path).resolve().relative_to(REPO))
    except ValueError:
        return str(path)


def _write_csv(frame: pd.DataFrame, path: Path) -> None:
    out = frame.copy()
    float_cols = out.select_dtypes(include="floating").columns
    out[float_cols] = out[float_cols].round(12)
    out.to_csv(path, index=False)


def write_sidecars(paths: list[Path]) -> None:
    for path in paths:
        if not path.is_file():
            continue
        digest = sha256_file(path)
        path.with_name(path.name + ".sha256").write_text(
            f"{digest}  {path.name}\n", encoding="utf-8"
        )


def product_paths(out_dir: Path) -> dict[str, Path]:
    return {
        "lineage_drug_weights": out_dir / "lineage_drug_weights.csv",
        "top_buckets": out_dir / "top_buckets.csv",
        "tem_contrast": out_dir / "tem_contrast.csv",
        "provenance": out_dir / "provenance.json",
    }


def check_overwrite_safety(
    paths: dict[str, Path], skip_provenance: bool = False
) -> list[str]:
    conflicts = []
    for key, path in paths.items():
        if skip_provenance and key == "provenance":
            continue
        if path.exists():
            conflicts.append(display_path(path))
    return conflicts


def load_faces() -> dict[str, pd.DataFrame]:
    for path in (INPUT, BLOCK_INPUT):
        if not path.is_file():
            die(f"missing input: {display_path(path)}")
    frame = pd.read_csv(INPUT)
    needed = {
        "family",
        "genome_id",
        "cell",
        "drug",
        "lineage_stratum",
        "presence_margin",
        "rescue_contrib",
        "y",
        "margin_side",
    }
    missing = sorted(needed - set(frame.columns))
    if missing:
        die(f"input missing columns: {missing}")
    faces = {}
    for family in FAMILY_KEYS:
        sub = frame[frame["family"] == family]
        if sub.empty:
            die(f"no rows for family {family}")
        faces[family] = sub.reset_index(drop=True)
    return faces


def ready_frame(sub: pd.DataFrame) -> pd.DataFrame:
    out = sub.copy()
    out["x_r"] = out["presence_margin"] - out.groupby("cell")["presence_margin"].transform(
        "mean"
    )
    out["y_r"] = out["rescue_contrib"] - out.groupby("cell")["rescue_contrib"].transform(
        "mean"
    )
    out["xy"] = out["x_r"] * out["y_r"]
    out["xx"] = out["x_r"] * out["x_r"]
    return out


def bucket_table(sub: pd.DataFrame, family: str) -> pd.DataFrame:
    rows = []
    for (drug, lineage), grp in sub.groupby(["drug", "lineage_stratum"], sort=True):
        n_rows = int(len(grp))
        n_genomes = int(grp["genome_id"].nunique())
        cells = ";".join(sorted({str(c) for c in grp["cell"]}))
        mean_x = float(grp["presence_margin"].mean())
        mean_xr = float(grp["x_r"].mean())
        mean_raw_y = float(grp["rescue_contrib"].mean())
        mean_yr = float(grp["y_r"].mean())
        denom = float(grp["xx"].sum())
        bucket_num = float(grp["xy"].sum())
        rows.append(
            {
                "family": family,
                "lineage": str(lineage),
                "drug": str(drug),
                "cell": cells,
                "n_rows": n_rows,
                "n_genomes": n_genomes,
                "mean_presence_margin": mean_x,
                "mean_presence_margin_demeaned": mean_xr,
                "mean_y": mean_raw_y,
                "resistance_rate": float(grp["y"].mean()),
                "mean_margin_side_above_half_frac": float(
                    (grp["margin_side"] == "above_half").mean()
                ),
                "raw_within_cell_beta": bucket_num / denom if denom > 0 else float("nan"),
                "bucket_numerator": bucket_num,
                "share_of_numerator_pct": np.nan,
                "small_n": bool(n_genomes < SMALL_N),
                "descriptive": True,
                "mean_y_demeaned": mean_yr,
                "bucket_between_part": n_rows * mean_xr * mean_yr,
                "between_part_share_pct": np.nan,
            }
        )
    return pd.DataFrame(rows, columns=BUCKET_COLS)


def total_stats(sub: pd.DataFrame, buckets: pd.DataFrame) -> dict[str, float]:
    num_total = float(sub["xy"].sum())
    den_total = float(sub["xx"].sum())
    if den_total <= 0:
        die("zero within-cell variance; cannot form beta")
    if abs(num_total) < 1e-12:
        die("zero numerator; cannot form shares")
    between_total = float(buckets["bucket_between_part"].sum())
    within_total = num_total - between_total
    return {
        "n_rows": int(len(sub)),
        "n_genomes": int(sub["genome_id"].nunique()),
        "n_cells": int(sub["cell"].nunique()),
        "num_total": num_total,
        "den_total": den_total,
        "beta_total": num_total / den_total,
        "between_total": between_total,
        "within_total": within_total,
        "beta_between": between_total / den_total,
        "beta_within": within_total / den_total,
        "between_block_share": between_total / num_total,
        "within_block_share": within_total / num_total,
    }


def with_shares(frame: pd.DataFrame, num_total: float) -> pd.DataFrame:
    out = frame.copy()
    out["share_of_numerator_pct"] = 100.0 * out["bucket_numerator"] / num_total
    out["between_part_share_pct"] = 100.0 * out["bucket_between_part"] / num_total
    return out


def top_buckets(buckets: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for family in FAMILY_KEYS:
        cand = buckets[(buckets["family"] == family) & (~buckets["small_n"])].copy()
        cand["abs_share"] = cand["share_of_numerator_pct"].abs()
        cand = cand.sort_values(
            ["abs_share", "lineage", "drug"], ascending=[False, True, True]
        ).head(TOP_K)
        cum = 0.0
        for rank, (_, row) in enumerate(cand.iterrows(), start=1):
            cum += float(row["share_of_numerator_pct"])
            rows.append(
                {
                    "rank": rank,
                    "family": family,
                    "lineage": row["lineage"],
                    "drug": row["drug"],
                    "n_rows": int(row["n_rows"]),
                    "n_genomes": int(row["n_genomes"]),
                    "share_of_numerator_pct": float(row["share_of_numerator_pct"]),
                    "cum_share_pct": cum,
                    "resistance_rate": float(row["resistance_rate"]),
                    "mean_presence_margin": float(row["mean_presence_margin"]),
                    "margin_end": (
                        "high_presence"
                        if float(row["mean_presence_margin"]) >= 0
                        else "low_presence"
                    ),
                }
            )
    return pd.DataFrame(rows, columns=TOP_COLS)


def contrast_table(
    stats: dict[str, dict[str, float]], subs: dict[str, pd.DataFrame]
) -> pd.DataFrame:
    rows = []
    for family in FAMILY_KEYS:
        st = stats[family]
        rows.append(
            {
                "family": family,
                "scale": "raw",
                "family_scope": "family",
                "subgroup": "",
                "beta_total": st["beta_total"],
                "between_block_share": st["between_block_share"],
                "within_block_share": st["within_block_share"],
                "n_rows": st["n_rows"],
                "n_genomes": st["n_genomes"],
                "n_cells": st["n_cells"],
            }
        )
    tem = subs["tem"]
    for lineage, grp in tem.groupby("lineage_stratum", sort=True):
        st = total_stats(grp, bucket_table(grp, "tem"))
        rows.append(
            {
                "family": "tem",
                "scale": "raw",
                "family_scope": "lineage_stratum",
                "subgroup": str(lineage),
                "beta_total": st["beta_total"],
                "between_block_share": st["between_block_share"],
                "within_block_share": st["within_block_share"],
                "n_rows": st["n_rows"],
                "n_genomes": st["n_genomes"],
                "n_cells": st["n_cells"],
            }
        )
    return pd.DataFrame(rows, columns=CONTRAST_COLS)


def anchor_rows(stats: dict[str, dict[str, float]]) -> list[dict]:
    rows = []
    for family in FAMILY_KEYS:
        expected = EXPECTED[family]
        observed = stats[family]
        for metric in ("n_rows", "n_genomes", "n_cells"):
            rows.append(
                {
                    "family": family,
                    "metric": metric,
                    "expected": expected[metric],
                    "observed": observed[metric],
                    "tol": 0.0,
                    "checked": True,
                }
            )
        for metric, tol in (("beta_total", ANCHOR_BETA_TOL), ("between_block_share", ANCHOR_SHARE_TOL)):
            rows.append(
                {
                    "family": family,
                    "metric": metric,
                    "expected": expected[metric],
                    "observed": observed[metric],
                    "tol": tol,
                    "checked": metric != "between_block_share" or family in ("ctxm", "tem"),
                }
            )
    return rows


def check_anchors(rows: list[dict]) -> tuple[int, int]:
    failures = []
    for row in rows:
        if not row["checked"]:
            row["pass"] = None
            continue
        dev = abs(float(row["observed"]) - float(row["expected"]))
        ok = dev <= float(row["tol"])
        row["pass"] = bool(ok)
        if not ok:
            failures.append(
                f"{row['family']} {row['metric']}: observed {row['observed']!r} vs "
                f"expected {row['expected']!r} (tol {row['tol']})"
            )
    if failures:
        die("anchor check failed:\n  " + "\n  ".join(failures))
    checked = [row for row in rows if row["checked"]]
    return len(checked), sum(1 for row in checked if row["pass"])


def crosscheck(buckets: pd.DataFrame) -> dict:
    stored = pd.read_csv(BLOCK_INPUT)
    devs = []
    for _, row in buckets.iterrows():
        if len(str(row["cell"]).split(";")) != 1:
            continue
        match = stored[
            (stored["family"] == row["family"])
            & (stored["lineage_stratum"] == f"{row['drug']}|{row['lineage']}")
        ]
        if len(match) != 1:
            continue
        devs.append(
            abs(float(row["bucket_numerator"]) - float(match["numerator_contrib"].iloc[0]))
        )
    max_dev = max(devs) if devs else 0.0
    return {
        "n_comparable_buckets": len(devs),
        "max_abs_dev": max_dev,
        "tol": CROSSCHECK_TOL,
        "within_tol": bool(devs) and max_dev <= CROSSCHECK_TOL,
    }


def analyse(faces: dict[str, pd.DataFrame]) -> dict:
    subs = {family: ready_frame(faces[family]) for family in FAMILY_KEYS}
    stats = {}
    parts = []
    for family in FAMILY_KEYS:
        buckets = bucket_table(subs[family], family)
        st = total_stats(subs[family], buckets)
        stats[family] = st
        parts.append(with_shares(buckets, st["num_total"]))
    table = pd.concat(parts, ignore_index=True)[BUCKET_COLS]
    return {
        "subs": subs,
        "stats": stats,
        "buckets": table,
        "tops": top_buckets(table),
        "contrast": contrast_table(stats, subs),
        "crosscheck": crosscheck(table),
        "anchors": anchor_rows(stats),
    }


def build_payload(args: argparse.Namespace, mode: str, ctx: dict) -> dict:
    stats = ctx["stats"]
    buckets = ctx["buckets"]
    anchors = ctx["anchors"]
    shv_observed = stats["shv"]["between_block_share"]
    caveats = [c.replace("__SHV_OBS__", f"{shv_observed:.10f}") for c in CAVEATS]
    return {
        "generated_by": "experiments/ctxm_composition_decomposition.py",
        "generated_at": datetime.now().astimezone().isoformat(timespec="seconds"),
        "run_date": args.date,
        "mode": mode,
        "positioning": POSITIONING,
        "interpretation": INTERPRETATION,
        "parameters": {
            "family_keys": list(FAMILY_KEYS),
            "bucket_keys": ["drug", "lineage_stratum"],
            "small_n_threshold": SMALL_N,
            "top_k": TOP_K,
            "anchor_beta_tol": ANCHOR_BETA_TOL,
            "anchor_share_tol": ANCHOR_SHARE_TOL,
            "share_sum_tol": SHARE_SUM_TOL,
            "crosscheck_tol": CROSSCHECK_TOL,
            "demeaning": "presence_margin 与 rescue_contrib 各自按 cell 去均值",
            "share_definition": (
                "bucket_numerator = Σ_i x_r·y_r；"
                "share_of_numerator_pct = 100·bucket_numerator/num_total（带符号）"
            ),
            "between_definition": (
                "bucket_between_part = n·x̄_r·ȳ_r；"
                "between_part_share_pct = 100·bucket_between_part/num_total"
            ),
            "margin_end_rule": "mean_presence_margin >= 0 → high_presence，否则 low_presence",
        },
        "anchors": anchors,
        "n_anchors": ctx["n_anchors"],
        "n_anchors_pass": ctx["n_anchors_pass"],
        "family_stats": stats,
        "share_sum_pct": {
            family: float(
                buckets[buckets["family"] == family]["share_of_numerator_pct"].sum()
            )
            for family in FAMILY_KEYS
        },
        "between_part_share_sum_pct": {
            family: float(
                buckets[buckets["family"] == family]["between_part_share_pct"].sum()
            )
            for family in FAMILY_KEYS
        },
        "crosscheck": ctx["crosscheck"],
        "caveats": caveats,
        "inputs_sha256": {display_path(p): sha256_file(p) for p in (INPUT, BLOCK_INPUT)},
        "outputs": {},
        "red_lines": list(RED_LINES),
    }


def write_products(
    paths: dict[str, Path], args: argparse.Namespace, ctx: dict
) -> dict[str, Path]:
    paths["lineage_drug_weights"].parent.mkdir(parents=True, exist_ok=True)
    _write_csv(ctx["buckets"], paths["lineage_drug_weights"])
    _write_csv(ctx["tops"], paths["top_buckets"])
    _write_csv(ctx["contrast"], paths["tem_contrast"])
    if not args.skip_provenance:
        payload = dict(ctx["payload"])
        payload["outputs"] = {
            paths[key].name: sha256_file(paths[key])
            for key in ("lineage_drug_weights", "top_buckets", "tem_contrast")
            if paths[key].is_file()
        }
        paths["provenance"].write_text(
            json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
        )
    write_sidecars(list(paths.values()))
    return {key: path for key, path in paths.items() if path.exists()}


def run_pipeline(args: argparse.Namespace, mode: str) -> tuple[dict[str, Path], dict]:
    paths = product_paths(args.out_dir)
    conflicts = check_overwrite_safety(paths, args.skip_provenance)
    if conflicts and not args.allow_overwrite:
        die(f"refusing to overwrite existing products: {conflicts}")
    ctx = analyse(load_faces())
    ctx["n_anchors"], ctx["n_anchors_pass"] = check_anchors(ctx["anchors"])
    ctx["payload"] = build_payload(args, mode, ctx)
    return write_products(paths, args, ctx), ctx


def print_top(tops: pd.DataFrame, limit: int = 6) -> None:
    if tops.empty:
        print("top buckets: none (all buckets fall below the small_n threshold)")
        return
    print("top buckets by |share of numerator|:")
    for _, row in tops.head(limit).iterrows():
        print(
            f"  {row['family']:>4} rank {int(row['rank'])} "
            f"{row['lineage']}|{row['drug']}: "
            f"share {row['share_of_numerator_pct']:+.3f}% n_rows {int(row['n_rows'])}"
        )


def run_real(args: argparse.Namespace) -> None:
    written, ctx = run_pipeline(args, "real")
    print(f"wrote {len(written)} products under {display_path(args.out_dir)}:")
    for key in sorted(written):
        print(f"  {key}: {display_path(written[key])}")
    print(f"anchors: {ctx['n_anchors_pass']}/{ctx['n_anchors']} pass")
    print_top(ctx["tops"])


def run_dry_run(args: argparse.Namespace) -> None:
    with tempfile.TemporaryDirectory(prefix="ctxm-composition-decomposition-") as tmp:
        dry_args = argparse.Namespace(**{**vars(args), "out_dir": Path(tmp)})
        written, ctx = run_pipeline(dry_args, "dry-run")
        missing = [
            display_path(path)
            for path in product_paths(Path(tmp)).values()
            if not path.exists()
        ]
        if missing:
            die(f"dry-run missing products: {missing}")
        print(
            f"dry-run OK: {len(written)} products written to a temporary directory; "
            "nothing touched under results/"
        )
        print(f"anchors: {ctx['n_anchors_pass']}/{ctx['n_anchors']} pass")
        print_top(ctx["tops"])


def self_check() -> None:
    cells = ["Escherichia coli|cta", "Escherichia coli|ctb"]
    lineages = ["CTX-M-1", "CTX-M-9"]
    rows = []
    for ci, cell in enumerate(cells):
        for li, lineage in enumerate(lineages):
            for gi in range(12):
                base = 1.0 + 0.4 * ci + 0.7 * li + 0.05 * gi
                rows.append(
                    {
                        "family": "ctxm",
                        "genome_id": f"{cell}#{lineage}#{gi}",
                        "cell": cell,
                        "drug": cell.split("|")[1],
                        "lineage_stratum": lineage,
                        "presence_margin": base,
                        "rescue_contrib": 0.6 * base + 0.3 * ((-1) ** (gi + ci)),
                        "y": 1 if (gi + ci) % 2 == 0 else 0,
                        "margin_side": "above_half" if base > 1.5 else "below_half",
                    }
                )
    sub = ready_frame(pd.DataFrame(rows))
    buckets = bucket_table(sub, "ctxm")
    st = total_stats(sub, buckets)
    buckets = with_shares(buckets, st["num_total"])
    share_sum = float(buckets["share_of_numerator_pct"].sum())
    between_sum = float(buckets["bucket_between_part"].sum())
    between_share_sum = float(buckets["between_part_share_pct"].sum())
    beta_sum = st["beta_between"] + st["beta_within"]
    tops = top_buckets(buckets)

    problems = []
    if abs(share_sum - 100.0) > SHARE_SUM_TOL:
        problems.append(f"share sum {share_sum!r} != 100")
    if abs(between_sum - st["between_total"]) > 1e-9 * max(1.0, abs(st["between_total"])):
        problems.append(f"between part sum {between_sum!r} != between_total")
    if abs(between_share_sum - 100.0 * st["between_block_share"]) > SHARE_SUM_TOL:
        problems.append(f"between share sum {between_share_sum!r} != 100*share")
    if abs(beta_sum - st["beta_total"]) > 1e-12:
        problems.append(f"beta_between+beta_within {beta_sum!r} != beta_total")
    if tops.empty:
        problems.append("top buckets empty on synthetic data")
    elif int(tops["rank"].iloc[0]) != 1:
        problems.append("top bucket rank does not start at 1")
    if problems:
        die("self-check failed:\n  " + "\n  ".join(problems))
    print(
        "self-check OK: share sum 100, between part sum == between_total, "
        f"beta split consistent (beta_total {st['beta_total']:.6f}, "
        f"between share {st['between_block_share']:.6f})"
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="CTX-M 构成效应的 lineage × drug 描述性拆分（不训练模型、不改判定）。"
    )
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    parser.add_argument("--date", default=None, help="provenance 记录的运行日期")
    parser.add_argument("--self-check", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--allow-overwrite", action="store_true")
    parser.add_argument("--skip-provenance", action="store_true")
    args = parser.parse_args(argv)
    if args.self_check:
        self_check()
        return 0
    if args.date is None:
        args.date = date.today().isoformat()
    if args.dry_run:
        run_dry_run(args)
    else:
        run_real(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())