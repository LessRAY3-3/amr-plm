#!/usr/bin/env python3
"""Risk-coverage curve + operating-point menu for the A4.1 early-warning replay.

Descriptive companion to ``results/router_deployment/deploy_report.md`` (H3 / A4.1
deployment replay, m4 local stand-in).  It answers one reader-facing question the
replay left open: *if the embedding arm could be switched on or off per drug cell,
what does the benefit/risk trade-off look like as coverage grows, and where is the
knee?*  No gate, no criterion is changed, nothing is re-fit: every number is read
from the frozen replay artifacts listed in ``_input_files``.

Definitions (fixed here, documented in the emitted ``provenance.json``):

    unit          (species, drug, model) "model-cell" of the early_warning replay
    score         per-cell routing evidence strength; three variants are emitted
                    route_delta_replay  Δ(route - presence) on the replay  (post-hoc)
                    emb_delta_replay    Δ(embedding - presence) on the replay (post-hoc)
                    oof_lead_exante     OOF Δ(embedding - presence) on train (deployable)
    threshold τ   cells with score >= τ keep the embedding arm, the rest fall back
                  to presence; the sweep advances by distinct-score groups, so every
                  step is a real τ and never splits a tie
    coverage      labelled rows (genome x drug rows that carry AST truth), plus the
                  routed-row and genome-union counts as secondary axes
    benefit       realised Δ(route - presence) AUROC over the cells that are ON
    risk          cells whose paired bootstrap CI lies entirely below 0
    row benefit   net TP gain at the replay's matched 10%-budget alert set

CLI
    --self-check   pure-logic checks on synthetic cells, prints ``SELF-CHECK OK``
    --dry-run      synthetic end-to-end run into a temp dir (reads no repo artifact)
    --out DIR      output directory (default ``results/risk_coverage``)
    --no-figures   skip PNGs (CI has no matplotlib)
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DEFAULT_REPLAY_DIR = Path("results") / "router_deployment"
DEFAULT_OUT = Path("results") / "risk_coverage"

SPLIT = "early_warning"
BENEFIT_KEY = "d_route"
MODEL_ORDER = ("logreg", "rf", "xgb")
STRATA = ("pooled", "logreg", "rf", "xgb")

SCORE_SPECS = (
    {
        "name": "route_delta_replay",
        "key": "d_route",
        "family": "hindsight",
        "description": "Δ(route − presence) measured on the replay itself (post-hoc selector)",
    },
    {
        "name": "emb_delta_replay",
        "key": "d_emb",
        "family": "hindsight",
        "description": "Δ(embedding − presence) measured on the replay itself "
        "(post-hoc selector)",
    },
    {
        "name": "oof_lead_exante",
        "key": "oof_lead",
        "family": "deployable",
        "description": "OOF Δ(embedding − presence) on the train side; the router's own "
        "pre-deployment criterion (DEFAULT_NO_OOF cells are unselectable)",
    },
)

PRIMARY_SCORE = "route_delta_replay"
DEPLOYABLE_SCORE = "oof_lead_exante"

TIER_TARGETS = (
    ("T1", "严格 strict", 0.20),
    ("T2", "保守 conservative", 0.40),
    ("T3", "中 balanced", 0.60),
    ("T4", "激进 aggressive", 1.00),
)

CURVE_COLUMNS = (
    "score_name", "score_family", "stratum", "rank", "threshold",
    "n_cells_on", "n_cells_available", "n_cells_in_stratum",
    "coverage_frac_cells", "n_cells_unselectable",
    "n_labelled_rows", "coverage_frac_labelled_rows",
    "n_routed_rows", "n_rows_on_embedding_arm", "n_genomes_routed",
    "n_sig_improved", "n_sig_regressed", "n_point_positive", "n_point_negative",
    "median_delta_route_vs_presence", "mean_delta_route_vs_presence",
    "net_tp_gain_q10", "n_default_no_oof", "cells_on",
)

OP_COLUMNS = (
    "tier", "tier_label", "coverage_target", "selection", "score_name", "role",
    "rank", "threshold", "n_cells_on", "n_cells_available", "n_cells_in_stratum",
    "n_cells_unselectable", "coverage_frac_cells", "n_labelled_rows",
    "coverage_frac_labelled_rows", "n_routed_rows", "n_rows_on_embedding_arm",
    "n_genomes_routed", "n_sig_improved", "n_sig_regressed",
    "n_point_positive", "n_point_negative",
    "median_delta_route_vs_presence", "mean_delta_route_vs_presence",
    "min_delta_route_vs_presence", "max_delta_route_vs_presence",
    "net_tp_gain_q10", "n_default_no_oof", "cells_on",
)

COLUMN_DICTIONARY = {
    "curve_data.csv": {
        "score_name": "which per-cell evidence score the threshold was swept on",
        "score_family": "hindsight (score uses replay outcomes) | deployable (train-side OOF)",
        "stratum": "pooled | one model (logreg/rf/xgb)",
        "rank": "number of cells switched ON at this threshold (0 = origin, nothing ON)",
        "threshold": "τ; ON = cells whose score is >= τ",
        "n_cells_on": "cells in the ON set",
        "n_cells_available": "cells in the stratum that carry this score",
        "n_cells_in_stratum": "cells in the stratum (scored cells, any score)",
        "coverage_frac_cells": "n_cells_on / n_cells_in_stratum",
        "n_cells_unselectable": "cells in the stratum without this score (DEFAULT_NO_OOF)",
        "n_labelled_rows": "sum of n_test over ON cells (rows that carry AST truth)",
        "coverage_frac_labelled_rows": "n_labelled_rows / labelled rows of the whole stratum",
        "n_routed_rows": "sum of processed rows over ON cells (392 per model-cell)",
        "n_rows_on_embedding_arm": "sum over ON cells of rows the router actually sent to the "
        "embedding arm (n_novel_routed_rows)",
        "n_genomes_routed": "union of genomes with >= 1 row on the embedding arm in ON cells",
        "n_sig_improved": "ON cells with paired-bootstrap CI_lo > 0",
        "n_sig_regressed": "ON cells with paired-bootstrap CI_hi < 0",
        "n_point_positive": "ON cells with point Δ > 0",
        "n_point_negative": "ON cells with point Δ < 0",
        "median_delta_route_vs_presence": "median realised Δ(route − presence) over ON cells",
        "mean_delta_route_vs_presence": "mean realised Δ(route − presence) over ON cells",
        "net_tp_gain_q10": "sum over ON cells of (route_q_TP − presence_q_TP) at the replay's "
        "matched 10% alert budget; capacity is equal across arms per cell, so this equals "
        "minus the net FP change",
        "n_default_no_oof": "ON cells with cell_status DEFAULT_NO_OOF",
        "cells_on": "ON cells as 'drug|model', sorted",
    },
    "operating_points.csv": {
        "tier": "T1..T4",
        "tier_label": "strict / conservative / balanced / aggressive",
        "coverage_target": "share of the stratum's labelled rows the tier aims to cover",
        "selection": "hindsight (primary curve) | ex_ante (deployable curve)",
        "role": "knee | coverage_target | ceiling",
        "the rest": "same semantics as curve_data.csv at the row's rank",
    },
}


# ---------------------------------------------------------------------------
# small numeric helpers (stdlib only, so --self-check stays cheap)
# ---------------------------------------------------------------------------


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _median(values):
    ordered = sorted(values)
    n = len(ordered)
    if n == 0:
        return None
    mid = n // 2
    if n % 2:
        return float(ordered[mid])
    return 0.5 * (float(ordered[mid - 1]) + float(ordered[mid]))


def _mean(values):
    return float(sum(values)) / len(values) if values else None


def _ranks(values):
    """Average ranks (1-based), ties shared — Spearman without scipy."""
    order = sorted(range(len(values)), key=lambda i: values[i])
    ranks = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        shared = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = shared
        i = j + 1
    return ranks


def _spearman(xs, ys):
    if len(xs) != len(ys) or len(xs) < 3:
        return None
    rx, ry = _ranks(xs), _ranks(ys)
    mx, my = _mean(rx), _mean(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return None if den == 0 else num / den


def _spearman_p(rho, n: int):
    """Two-sided p, normal approximation to the t distribution (descriptive only)."""
    if rho is None or n < 3:
        return float("nan")
    if abs(rho) >= 1.0:
        return 0.0
    t = rho * math.sqrt((n - 2) / (1 - rho * rho))
    return math.erfc(abs(t) / math.sqrt(2.0))


def _ceil10(n: int) -> int:
    return int(math.ceil(0.10 * n))


def _fmt(x, nd: int = 6) -> str:
    if x is None:
        return ""
    if isinstance(x, bool):
        return str(x)
    if isinstance(x, int):
        return str(x)
    if isinstance(x, str):
        return x
    return f"{float(x):.{nd}f}"


def _pct(x, nd: int = 1) -> str:
    return "n/a" if x is None else f"{100.0 * x:.{nd}f}%"


def _s(x, nd: int = 3) -> str:
    return "n/a" if x is None else f"{float(x):+.{nd}f}"


def _cell_key(cell: dict) -> str:
    return f"{cell['drug']}|{cell['model']}"


# ---------------------------------------------------------------------------
# curve construction
# ---------------------------------------------------------------------------


def _metrics(on, score_key, stratum, threshold, rank, denom_lab, pool_n, avail_n):
    deltas = [float(c[BENEFIT_KEY]) for c in on]
    genomes = set()
    for c in on:
        genomes.update(c.get("genomes_routed") or ())
    labelled = sum(int(c["n_test"]) for c in on)
    return {
        "score_name": score_key,
        "score_family": None,  # filled by the caller
        "stratum": stratum,
        "rank": rank,
        "threshold": threshold,
        "n_cells_on": len(on),
        "n_cells_available": avail_n,
        "n_cells_in_stratum": pool_n,
        "coverage_frac_cells": (len(on) / pool_n) if pool_n else None,
        "n_cells_unselectable": pool_n - avail_n,
        "n_labelled_rows": labelled,
        "coverage_frac_labelled_rows": (labelled / denom_lab) if denom_lab else None,
        "n_routed_rows": sum(int(c["n_routed_rows"]) for c in on),
        "n_rows_on_embedding_arm": sum(int(c.get("n_novel_routed_rows") or 0) for c in on),
        "n_genomes_routed": len(genomes),
        "n_sig_improved": sum(1 for c in on if c["ci_lo"] > 0),
        "n_sig_regressed": sum(1 for c in on if c["ci_hi"] < 0),
        "n_point_positive": sum(1 for d in deltas if d > 0),
        "n_point_negative": sum(1 for d in deltas if d < 0),
        "median_delta_route_vs_presence": _median(deltas),
        "mean_delta_route_vs_presence": _mean(deltas),
        "min_delta_route_vs_presence": min(deltas) if deltas else None,
        "max_delta_route_vs_presence": max(deltas) if deltas else None,
        "net_tp_gain_q10": sum(int(c["net_tp_gain_q10"]) for c in on),
        "n_default_no_oof": sum(1 for c in on if c.get("cell_status") == "DEFAULT_NO_OOF"),
        "cells_on": ";".join(_cell_key(c) for c in sorted(on, key=_cell_key)),
    }


def build_curve(cells, score_key: str, stratum: str = "pooled", family: str = "hindsight"):
    """Threshold sweep for one (score, stratum).

    Rows start at rank 0 (nothing ON).  Every step adds a whole group of equal
    scores, so ``threshold`` always reproduces the ON set exactly.
    """
    pool = [c for c in cells if stratum == "pooled" or c["model"] == stratum]
    usable = sorted(
        [c for c in pool if c.get(score_key) is not None],
        key=lambda c: (-float(c[score_key]), c["drug"], c["model"]),
    )
    denom_lab = sum(int(c["n_test"]) for c in pool)
    origin = _metrics([], score_key, stratum, None, 0, denom_lab, len(pool), len(usable))
    origin["score_family"] = family
    rows = [origin]
    on, rank, i = [], 0, 0
    while i < len(usable):
        value = float(usable[i][score_key])
        group = [c for c in usable if abs(float(c[score_key]) - value) < 1e-12]
        on.extend(group)
        rank += len(group)
        i += len(group)
        row = _metrics(on, score_key, stratum, value, rank, denom_lab, len(pool), len(usable))
        row["score_family"] = family
        rows.append(row)
    return rows


def by_rank(curve, rank: int):
    """Row at ``rank``; falls back to the closest lower rank (ties can skip ranks)."""
    candidates = [r for r in curve if r["rank"] <= rank]
    return candidates[-1]


def tier_row(curve, target: float):
    """Smallest rank whose labelled-row coverage reaches ``target`` (else the max rank)."""
    for row in curve[1:]:
        frac = row["coverage_frac_labelled_rows"]
        if frac is not None and frac >= target - 1e-9:
            return row
    return curve[-1]


def knee_row(curve):
    """Largest ON set in which every cell is CI-positive and none regresses."""
    best = None
    for row in curve[1:]:
        if row["n_sig_regressed"] == 0 and row["n_sig_improved"] == row["n_cells_on"]:
            best = row
    return best


# ---------------------------------------------------------------------------
# synthetic data (--self-check / --dry-run; never reads a repo artifact)
# ---------------------------------------------------------------------------


def synthetic_cells():
    """18 scored model-cells shaped like the replay (2 DEFAULT_NO_OOF, no OOF lead)."""
    deltas = [
        0.56, 0.47, 0.42, 0.27, 0.26, 0.22, 0.18, 0.10,
        -0.04, -0.04, -0.09, -0.16, -0.19, -0.27, -0.27, -0.27, -0.52, -0.65,
    ]
    drugs = (
        "ampicillin", "aztreonam", "cefotaxime", "ceftazidime",
        "meropenem", "piperacillin/tazobactam",
    )
    cells = []
    for idx, delta in enumerate(deltas):
        n_test = 40 + 10 * (idx % 6)
        capacity = _ceil10(n_test)
        route_tp = max(0, capacity // 2 + idx % 5)
        presence_tp = max(0, route_tp - (idx % 4))
        routed_genomes = 238 if idx % 5 == 0 else 392
        cells.append(
            {
                "species": "Escherichia coli",
                "drug": drugs[idx // 3],
                "model": MODEL_ORDER[idx % 3],
                "cell_status": "DEFAULT_NO_OOF" if idx in (4, 13) else "OK",
                "n_test": n_test,
                "n_routed_rows": 392,
                "n_novel_routed_rows": routed_genomes,
                "n_unlabelled_rows": 392 - n_test,
                "auroc_presence": 0.5 - delta / 2,
                "auroc_route": 0.5 + delta / 2,
                "d_route": delta,
                "d_emb": delta - 0.02,
                "ci_lo": delta - 0.05,
                "ci_hi": delta + 0.05,
                "net_tp_gain_q10": route_tp - presence_tp,
                "genomes_routed": frozenset(f"g{idx:02d}-{k}" for k in range(routed_genomes)),
                "oof_lead": None if idx in (4, 13) else round(0.20 - 0.03 * idx, 6),
            }
        )
    return cells


# ---------------------------------------------------------------------------
# real replay loader
# ---------------------------------------------------------------------------


def _input_files(replay_dir: Path):
    return {
        "paired_delta_replay.csv": replay_dir / "paired_delta_replay.csv",
        "hit_rates.csv": replay_dir / "hit_rates.csv",
        "routing_params_replay.csv": replay_dir / "routing_params_replay.csv",
        "alert_list.csv.gz": replay_dir / "alert_list.csv.gz",
        "provenance.json": replay_dir / "provenance.json",
        "a41_canonical_criteria.csv": replay_dir / "a41_canonical_criteria.csv",
    }


def _require(path: Path):
    if not path.is_file():
        raise SystemExit(
            f"missing input: {path} (regenerate via experiments/router_deployment_replay.py)"
        )


def load_real_cells(replay_dir: Path):
    import pandas as pd

    paired = pd.read_csv(replay_dir / "paired_delta_replay.csv")
    hits = pd.read_csv(replay_dir / "hit_rates.csv")
    params = pd.read_csv(replay_dir / "routing_params_replay.csv")
    alerts = pd.read_csv(replay_dir / "alert_list.csv.gz", dtype={"genome_id": str})

    paired = paired[paired["split"] == SPLIT].copy()
    hits = hits[~hits["auroc_route"].isna()].copy()
    alerts = alerts[alerts["model"].isin(MODEL_ORDER)].copy()

    routed = (
        alerts[alerts["n_embed_routed"] > 0]
        .groupby(["species", "drug", "model"])["genome_id"]
        .agg(frozenset)
    )
    oof = (
        params.groupby(["species", "drug", "model"])["oof_lead_e_minus_p"]
        .median()
        .rename("oof_lead")
    )

    scored = paired[~paired["auroc_route"].isna()].copy()
    merged = scored.merge(
        hits[
            [
                "species", "drug", "model", "n_routed_rows", "n_novel_routed_rows",
                "n_unlabelled_rows", "route_q_TP", "presence_q_TP",
                "route_q_trigger_rate", "presence_q_trigger_rate",
            ]
        ],
        on=["species", "drug", "model"],
        how="left",
        validate="one_to_one",
    )
    merged = merged.merge(oof.reset_index(), on=["species", "drug", "model"], how="left")

    cells = []
    for rec in merged.to_dict("records"):
        key = (rec["species"], rec["drug"], rec["model"])
        cells.append(
            {
                "species": rec["species"],
                "drug": rec["drug"],
                "model": rec["model"],
                "cell_status": rec["status"],
                "n_test": int(rec["n_test"]),
                "n_routed_rows": int(rec["n_routed_rows"]),
                "n_novel_routed_rows": int(rec["n_novel_routed_rows"]),
                "n_unlabelled_rows": int(rec["n_unlabelled_rows"]),
                "auroc_presence": float(rec["auroc_presence"]),
                "auroc_route": float(rec["auroc_route"]),
                "d_route": float(rec["delta_route_vs_presence_point"]),
                "d_emb": float(rec["delta_embedding_vs_presence_point"]),
                "ci_lo": float(rec["delta_route_vs_presence_ci_lo"]),
                "ci_hi": float(rec["delta_route_vs_presence_ci_hi"]),
                "net_tp_gain_q10": int(rec["route_q_TP"] - rec["presence_q_TP"]),
                "genomes_routed": routed.get(key, frozenset()),
                "oof_lead": None if pd.isna(rec["oof_lead"]) else float(rec["oof_lead"]),
                "route_q_trigger_rate": float(rec["route_q_trigger_rate"]),
                "presence_q_trigger_rate": float(rec["presence_q_trigger_rate"]),
            }
        )
    return cells


def validate_cells(cells):
    """Fail-closed contract checks against the frozen replay (no silent drift)."""
    problems = []
    if len(cells) != 18:
        problems.append(f"expected 18 scored model-cells, found {len(cells)}")
    labelled = sum(c["n_test"] for c in cells)
    if labelled != 4146:
        problems.append(f"expected 4146 labelled rows over scored cells, found {labelled}")
    for c in cells:
        if abs(c["auroc_route"] - (c["auroc_presence"] + c["d_route"])) > 1e-9:
            problems.append(f"AUROC identity broken for {_cell_key(c)}")
        if not (c["ci_lo"] <= c["d_route"] <= c["ci_hi"] + 1e-12):
            problems.append(f"CI does not bracket point estimate for {_cell_key(c)}")
        capacity = _ceil10(c["n_test"])
        route_alert = int(round(c["route_q_trigger_rate"] * c["n_test"]))
        pres_alert = int(round(c["presence_q_trigger_rate"] * c["n_test"]))
        if not (route_alert == pres_alert == capacity):
            problems.append(
                f"matched budget broken for {_cell_key(c)}: route={route_alert} "
                f"presence={pres_alert} cap={capacity}"
            )
        if c["n_routed_rows"] <= 0:
            problems.append(f"no routed rows for {_cell_key(c)}")
    if problems:
        raise SystemExit("validation failed:\n  " + "\n  ".join(problems))


# ---------------------------------------------------------------------------
# writers
# ---------------------------------------------------------------------------


def write_sha_sidecar(path: Path):
    digest = _sha256(path)
    path.with_suffix(path.suffix + ".sha256").write_text(
        f"{digest}  {path.name}\n", encoding="utf-8"
    )


def write_csv(path: Path, columns, rows):
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(columns)
        for row in rows:
            writer.writerow([_fmt(row.get(col)) for col in columns])
    write_sha_sidecar(path)


def write_json(path: Path, payload):
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    write_sha_sidecar(path)


# ---------------------------------------------------------------------------
# report
# ---------------------------------------------------------------------------


def build_report(ctx):
    curves = ctx["curves"]
    primary = curves[(PRIMARY_SCORE, "pooled")]
    full = primary[-1]
    knee = ctx["knee"]
    tiers = ctx["tiers"]
    rho = ctx["spearman"]
    t1h = tiers[("hindsight", "T1")]
    t2h = tiers[("hindsight", "T2")]
    t3h = tiers[("hindsight", "T3")]
    t4h = tiers[("hindsight", "T4")]
    t2e = tiers[("ex_ante", "T2")]
    t4e = tiers[("ex_ante", "T4")]
    n_lab = ctx["n_labelled_rows"]
    worst = ctx["worst_three"]

    def menu_lines(selection: str):
        rows = []
        for tier_id, label, _ in TIER_TARGETS:
            row = tiers[(selection, tier_id)]
            rows.append(
                f"| {tier_id} {label} | {row['n_cells_on']}/{row['n_cells_in_stratum']} | "
                f"{row['n_labelled_rows']} ({_pct(row['coverage_frac_labelled_rows'])}) | "
                f"{_s(row['median_delta_route_vs_presence'])} | "
                f"{row['n_sig_improved']} / {row['n_sig_regressed']} | "
                f"{row['net_tp_gain_q10']:+d} |"
            )
        return "\n".join(rows)

    curve_lines = "\n".join(
        f"| {r['n_labelled_rows']} ({_pct(r['coverage_frac_labelled_rows'])}) | "
        f"{r['n_cells_on']} | {_s(r['median_delta_route_vs_presence'])} | "
        f"{_s(r['mean_delta_route_vs_presence'])} | "
        f"{r['n_sig_improved']} / {r['n_sig_regressed']} | {r['net_tp_gain_q10']:+d} |"
        for r in primary[1:]
        if r["rank"] in (1, 2, 3, 4, 6, 7, 9, 11, 13, 15, 16, 18)
    )

    model_lines = "\n".join(
        f"| {row['stratum']} | {row['n_cells_on']} | {row['n_labelled_rows']} | "
        f"{_s(row['median_delta_route_vs_presence'])} | "
        f"{_s(row['mean_delta_route_vs_presence'])} | "
        f"{row['n_sig_improved']} | {row['n_sig_regressed']} | "
        f"{row['net_tp_gain_q10']:+d} |"
        for row in (curves[(PRIMARY_SCORE, m)][-1] for m in MODEL_ORDER)
    )

    banner = ctx.get("banner", "")
    r6 = by_rank(primary, 6)
    r7 = by_rank(primary, 7)
    r2 = by_rank(primary, 2)
    r15 = by_rank(primary, 15)
    r13 = by_rank(primary, 13)

    return f"""# risk-coverage 曲线 + A4.1 路由 operating point 菜单（early_warning 回放）

{banner}> **定位**：descriptive。本产物**不是**决策门、**不改**任何判据、**不重训**任何模型。
> 全部数字来自 `results/router_deployment/` 的冻结回放（m4 本地代跑），逐行引用见
> `provenance.json`。方法 of record 仍是 **A4.1（fusion_08，zs 否决路由）**，
> canonical 终值按 **fail-closed 口径 family 救援 7/10**（CI 过零口径 10/10 并列披露），
> random 51 格、time 39 格的显著回退均为 **0**（`results/rf_canonical_v20261102/`
> `RECONCILE_REPORT.md` §5）。本目录不产生、也不改写那三个读数。

## 0. 一句话结论

把 A4.1 路由从「逐行 novelty 门」升级成「逐 (药 × 模型) 格的开关」后，回放上存在一个
**清晰的保守 operating point**：覆盖 **{_pct(t2h['coverage_frac_labelled_rows'])} 有真值行
（{t2h['n_labelled_rows']:,}/{n_lab:,} 行、{t2h['n_cells_on']}/18 格）**时，
**{t2h['n_sig_improved']}/{t2h['n_cells_on']} 格 CI 全正、0 格显著回退**，
中位 Δ(route−presence) **{_s(t2h['median_delta_route_vs_presence'])}**、同预算净多捞回
**{t2h['net_tp_gain_q10']:+d}** 个 R 行；而「全开」（现状）中位
**{_s(full['median_delta_route_vs_presence'])}**、**{full['n_sig_regressed']} 格显著回退**。
**但这个菜单只能用「目标域 pilot 的单臂对比」来选格**：用训练侧 OOF 证据做同样覆盖的选择，
中位 Δ 是 **{_s(t2e['median_delta_route_vs_presence'])}**、
**{t2e['n_sig_regressed']} 格显著回退**——可部署证据在这 18 格上**没有排序力**
（Spearman ρ = {_s(rho['value'])}, p = {rho['p']:.2f}），这是本产物最重要的一条诚实读数。

## 1. 单位、数据与引用口径

- **单位 = model-cell**（物种 × 药 × 模型）。early_warning 回放共
  **{ctx['n_cells_total']} 个 model-cell**（1 物种 × 11 药格 × 3 模型），其中
  **{ctx['n_cells_scored']} 个有路由 AUROC**（6 药格 × 3 模型；15 格 `OK` + 3 格
  `DEFAULT_NO_OOF`），其余 15 个是 `UNAVAILABLE_CLASS_COUNTS`（无分数、不进曲线；
  它们本来也不产生可评决策）。每条曲线的覆盖分母固定为该层的全部 18 格，所以
  `coverage_frac_*` 在三条 score 之间可比。
- **行 = 有 AST 真值的行**：{n_lab:,} 行（6 药格 × 3 模型，逐格
  {ctx['labelled_rows_min']}–{ctx['labelled_rows_max']} 行）。路由处理的总行数
  {ctx['n_rows_total']:,}（18 × 392），其中被 novelty 门真正推给嵌入臂的
  {ctx['n_rows_embed_arm']:,} 行。
- **基因组 = {ctx['n_genomes_total']}**（train/test 拆分与嵌入覆盖见回放 provenance：
  train 1,223 / test 392，嵌入覆盖 392/392、零填充 0）。
- **`DEFAULT_NO_OOF` 3 格**（meropenem × 3 模型）属结构性单类 train 缺口；它与
  canonical 侧的覆盖缺口同一来源（time 3 格、family 6 格、全表 12 格，
  `RECONCILE_REPORT` §5），本产物只披露、不作「无回退」的正面证据。
- **回放版本**：`results/router_deployment/provenance.json`
  （run 2026-11-03，回放脚本 sha256 `37cd0863…`）。**rf 对 canonical B4a 含
  5.97e-3 跨机漂移**（标 `pending_canonical_win4070`）——引用本目录数字必须带
  「m4 本地代跑」与这条漂移注记。

## 2. 曲线定义（固定在本脚本里，不被回放反推）

| 量 | 定义 |
|---|---|
| score（证据强度） | 逐格一个实数；三条并列曲线：`{PRIMARY_SCORE}`（事后）、`emb_delta_replay`（事后）、`{DEPLOYABLE_SCORE}`（可部署，训练侧 OOF） |
| τ | 按 score 降序，`score ≥ τ` 的格开路由（走嵌入臂），其余格回落 presence |
| coverage | ON 集覆盖的**有真值行数**（主轴）；副轴：处理行数、真正上嵌入臂的行数、基因组并集 |
| benefit | ON 集上的**实测** Δ(route − presence) AUROC（中位 / 均值） |
| risk | ON 集里 paired-bootstrap 95% CI 完全在 0 以下的格数（`n_sig_regressed`），对照 `n_sig_improved` |
| row benefit | 回放**同容量** 10% 预算下的 `Σ(route_q_TP − presence_q_TP)`；两臂逐格容量相等（脚本 fail-closed 校验），故该值恒等于净少报的 FP 数 |

- 事后 score 用回放结果排序，属 **oracle-like 上界**：它回答「如果选格选对了，收益-覆盖长什么样」。
- 可部署 score 是 A4.1 自己的训练侧 OOF 判据（`oof_lead_e_minus_p`），**不用任何 test 信息**；
  `DEFAULT_NO_OOF` 3 格无此分数 → 任何 τ 都选不到（`n_cells_unselectable` 列），
  这是 A4.1 fail-closed 语义的直接体现。
- 阈值只按**不同 score 值的整组**前进（同分格同时进），所以每个 τ 都精确复现 ON 集，
  不存在「同分切一半」。

## 3. 主曲线形状：均值口径「早陡后平」，中位口径「平台 + 尾部塌陷」

逐格加入（事后排序，pooled 18 格）的累计读数：

| 覆盖（有真值行） | 格数 | 中位 Δ | 均值 Δ | CI 正 / 显著回退 | 净 TP |
|---|---|---|---|---|---|
{curve_lines}

- **均值口径「早陡后平」**：累计均值从 {_s(primary[1]['mean_delta_route_vs_presence'])}
  掉到 {_s(r7['mean_delta_route_vs_presence'])} 只用了
  {_pct(r7['coverage_frac_labelled_rows'])} 的覆盖；剩下
  {_pct(1 - r7['coverage_frac_labelled_rows'])} 的覆盖只把均值再拉到
  {_s(full['mean_delta_route_vs_presence'])}。**前 7 格吃掉全部正收益**。
- **中位口径不是平的**：k=3–7 是一个 **{_s(r7['median_delta_route_vs_presence'])}~{_s(by_rank(primary, 3)['median_delta_route_vs_presence'])} 的平台**（覆盖
  {_pct(by_rank(primary, 3)['coverage_frac_labelled_rows'])}–{_pct(r7['coverage_frac_labelled_rows'])}），
  k=7 起逐格线性衰减，k=15 触 0（{_s(r15['median_delta_route_vs_presence'])}），
  k=16–18 **尾部塌陷**——最后三格是全场最差的三格：cefotaxime/logreg
  {_s(worst[0][1])}、ceftazidime/logreg {_s(worst[1][1])}、aztreonam/logreg
  {_s(worst[2][1])}；它们把均值从 k=16 的 {_s(by_rank(primary, 16)['mean_delta_route_vs_presence'])}
  拉到 {_s(full['mean_delta_route_vs_presence'])}。
- **行级收益不是同一条曲线**：净 TP 在 k=5 只有 {by_rank(primary, 5)['net_tp_gain_q10']:+d}，
  k=6 跳 {r6['net_tp_gain_q10']:+d}、k=7 到 **{r7['net_tp_gain_q10']:+d}** 并保持到 k=11；
  k=13–15 微降到 {r13['net_tp_gain_q10']:+d}，k=16 为
  {by_rank(primary, 16)['net_tp_gain_q10']:+d}、k=18 回到 {full['net_tp_gain_q10']:+d}。
  增益集中在 ceftazidime 两格（rf +14 / xgb +8；同格的 logreg 反而 −13），
  所以「中位 AUROC 最高的档」与「行级收益最大的档」不是同一档。
- **基因组覆盖不是约束**：多数格的 novelty 门对 {ctx['n_genomes_total']} 个 test 基因组全开，
  基因组并集在 k=2 就饱和到 {r2['n_genomes_routed']}（k=1 时
  {primary[1]['n_genomes_routed']}）。有判别力的是「哪些药格可信」，不是「覆盖多少基因组」。

**逐模型终值（k=18，事后）**——logreg 是 A4.1 的回放主力，也是唯一大幅为负的模型
（xgb 中位 −0.022，属零效应）：

| model | 格数 | 有真值行 | 中位 Δ | 均值 Δ | CI 正 | 显著回退 | 净 TP |
|---|---|---|---|---|---|---|---|
{model_lines}

这张表复现了 deploy_report §三 的「logreg 4 回退 / 2 改进 / 中位 −0.2736」
（本表 6 格逐格算：中位 {_s(ctx['logreg_median_full'])}、4 回退），以及 rf 3 改进 /
xgb 2 改进——**说明本脚本的 Δ 取数与回放报告同源、未改口径**。

## 4. Operating point 菜单

覆盖目标按**有真值行**的 20% / 40% / 60% / 100% 定义（T1–T4），取「最小的达到该覆盖的 rank」。
同一张表给两套选格规则：**事后**（oracle-like 上界）与**可部署**（A4.1 的 OOF 判据）。
两套的覆盖目标相同，因此可以直接对比「同样的覆盖预算，换选格规则会拿到什么」。

**事后选格（上界）**

| 档 | 格数 | 覆盖行（占 {n_lab}） | 中位 Δ | CI 正 / 显著回退 | 净 TP |
|---|---|---|---|---|---|
{menu_lines('hindsight')}

**可部署选格（训练侧 OOF lead）**

| 档 | 格数 | 覆盖行（占 {n_lab}） | 中位 Δ | CI 正 / 显著回退 | 净 TP |
|---|---|---|---|---|---|
{menu_lines('ex_ante')}

- 两套规则覆盖同一批行的程度不同（OOF 排序先吃到小格），所以 T4「可部署」只到
  {_pct(t4e['coverage_frac_labelled_rows'])}：
  剩下 3 个 `DEFAULT_NO_OOF` 格在 OOF 证据下**不可选**。
- **事后 top-7 与可部署 top-7 只重合 {ctx['top_overlap']['n_overlap']}/7 格**；ρ(OOF lead, 实测 Δ)
  = {_s(rho['value'])}（n={rho['n']}, p={rho['p']:.2f}），**方向还略偏负**。

## 5. 推荐 operating point：T2（保守，40% 覆盖目标，事后选格 k={t2h['n_cells_on']}）

推荐 T2 而不是 T1，也不是 T3/T4，理由按可核查的顺序：

1. **唯一「全正且零回退」的最大覆盖点**。k={knee['n_cells_on']} 时
   `n_sig_improved == n_cells_on == {knee['n_cells_on']}`、`n_sig_regressed == 0`
   （k={ctx['first_not_all_positive']} 起出现非全正格，k={ctx['first_regression']}
   起出现显著回退格）。这是回放上**可定义、可复核**的拐点，不是手挑的档位。
2. **行级收益在同一档达到最大值**：净 TP {t2h['net_tp_gain_q10']:+d}（T3 同档为
   {t3h['net_tp_gain_q10']:+d}），但 T3 多背 {t3h['n_sig_regressed']} 格显著回退、中位 Δ 还低
   {_s(abs(t3h['median_delta_route_vs_presence'] - t2h['median_delta_route_vs_presence']))}。
3. **对 T1 的取舍是明确的**：T1（{t1h['n_cells_on']} 格、{_pct(t1h['coverage_frac_labelled_rows'])}
   覆盖、中位 {_s(t1h['median_delta_route_vs_presence'])}）中位更高，但行级净收益只有
   {t1h['net_tp_gain_q10']:+d}——它覆盖不到 ceftazidime 两格，收益停在 AUROC 层面，
   换不成「多捞回 R 行」。**T1 = 纯度优先，T2 = 行级收益优先**，是菜单的真实分岔。
4. **对 T4 的取舍是「不推荐」**：全开 {t4h['n_cells_on']} 格、{_pct(t4h['coverage_frac_labelled_rows'])}
   覆盖，中位 {_s(t4h['median_delta_route_vs_presence'])}、{t4h['n_sig_regressed']} 格显著回退，
   净 TP {t4h['net_tp_gain_q10']:+d}——**覆盖翻倍没有换来任何行级收益，只买来回退风险**。

**这个推荐的可操作前提（必须一起引用）**：T2 的选格用的是**回放结果**。同一覆盖目标下，
用可部署的 OOF 证据选格得到中位 {_s(t2e['median_delta_route_vs_presence'])}、
{t2e['n_sig_improved']} 正 / {t2e['n_sig_regressed']} 回退、净 TP {t2e['net_tp_gain_q10']:+d}。
因此本菜单**不是**一个可以照着阈值执行的门，而是一份**上限清单 + 选格成本**：

- 想吃到 T2 的收益，部署流程必须先跑一次**目标域 pilot 的逐格单臂对比**
  （B4a 型：embedding arm vs presence arm，paired grouped bootstrap），取 CI 全正的格开路由
  ——这正是 `results/router_deployment/USAGE.md` §「适用于什么域」已经写明的先决条件；
  本产物把它的**价目表**补上了。
- 没有 pilot 证据时，A4.1 的 fail-closed 语义（novelty 门 + zs 否决）仍是唯一有依据的行为；
  但**「全开」不应被读成零成本**：本回放里它是中位 {_s(full['median_delta_route_vs_presence'])}、
  {full['n_sig_regressed']} 格回退。

## 6. 诚实边界（必读）

1. **18 格、单家族、单方向**：early_warning 只检验「CTX-M 取代 TEM/SHV」一次转移；
   曲线步长 = 1 格，T1–T4 之间的差距只有 1–2 格，**不做跨域外推**。
2. **事后 score 是 oracle-like 上界**，不是可部署证据；可部署 score 已实测**无排序力**
   （ρ={_s(rho['value'])}, n={rho['n']}）。两条曲线必须成对引用，单独引用事后曲线
   会高估可操作性。
3. **覆盖的「行」是有 AST 真值的行**，不是全部输出行；预警器对未测药也出分
   （8,163 行无真值），那些行不计入 coverage，也不计入净 TP。行级净 TP 用回放的
   **排名预算（10%）口径**，并列处按行序截断（`*_tie_frac_at_cut` 已在
   deploy_report §四 披露）——它衡量同一格、同一容量下的两臂对照，不是绝对性能。
4. **`DEFAULT_NO_OOF` 3 格照旧披露**：分数照给、不进可信度档，任何「无回退」的正面读法
   都不能把它们算进去（与 RECONCILE 的覆盖缺口纪律一致）。
5. **跨机**：全部数字是 **m4 本地代跑**；rf 对 win4070 canonical 的已知漂移
   （最大 5.97e-3，`pending_canonical_win4070`）不改写，也不作为任何判据。
6. **不设 gate、不改判据**：本目录不产生 PASS/FAIL，不进 G0'–G5，不改 A4.1 的
   7/10（fail-closed）/ 10/10（CI 口径）/ random 0 / time 0。

## 7. 复现与产物

```bash
.venv/bin/python experiments/risk_coverage_menu.py            # 真跑，写本目录
.venv/bin/python experiments/risk_coverage_menu.py --self-check
.venv/bin/python experiments/risk_coverage_menu.py --dry-run  # 合成数据，不读仓库产物
.venv-ci/bin/pytest -q tests/test_risk_coverage.py
```

| 文件 | 内容 |
|---|---|
| `report.md` | 本报告 |
| `curve_data.csv` | 3 条 score × 4 个层（pooled/logreg/rf/xgb）的完整 τ 扫描（含 rank 0 原点） |
| `operating_points.csv` | 4 档 × 2 选格规则 = 8 个 operating point，含 `role`（knee / coverage_target / ceiling） |
| `fig_risk_coverage.png` | 曲线三联：中位 Δ / 显著回退计数 / 行级净 TP，均对覆盖率 |
| `fig_operating_menu.png` | 逐格 Δ + 95% CI（按 Δ 排序），T1–T4 档位带标注 |
| `*.sidecar.json` + `*.sha256` | 图的数据面与列字典、以及全部产物的 sha256 |

全部列定义在 `provenance.json` 的 `column_dictionary` 里（`curve_data.csv` /
`operating_points.csv` 逐列说明），图 sidecar 另外记录绘图所用列、点数量与数据文件 sha256。
"""


# ---------------------------------------------------------------------------
# figures
# ---------------------------------------------------------------------------


def _mpl():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    return plt


def plot_curves(curves, tiers, path: Path):
    plt = _mpl()
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2), sharex=True)
    primary = curves[(PRIMARY_SCORE, "pooled")]
    deployable = curves[(DEPLOYABLE_SCORE, "pooled")]

    def xy(rows, key):
        return (
            [100.0 * r["coverage_frac_labelled_rows"] for r in rows],
            [r[key] for r in rows],
        )

    for ax, key, title in zip(
        axes,
        ("median_delta_route_vs_presence", "n_sig_regressed", "net_tp_gain_q10"),
        ("median Δ(route−presence)", "# cells with CI entirely < 0", "net TP at 10% budget"),
    ):
        ax.axhline(0, color="0.6", lw=0.8, zorder=0)
        xs, ys = xy(primary, key)
        ax.plot(xs, ys, "-o", color="#1f4e79", ms=3.2, lw=1.6, label="post-hoc score")
        xs2, ys2 = xy(deployable, key)
        ax.plot(xs2, ys2, "--s", color="#c0504d", ms=3.0, lw=1.3, label="OOF (deployable)")
        ax.set_title(title, fontsize=9.5)
        ax.set_xlabel("labelled-row coverage (%)", fontsize=8.5)
        ax.tick_params(labelsize=8)
        ax.grid(alpha=0.25, lw=0.6)
    axes[0].set_ylabel("Δ AUROC", fontsize=8.5)
    axes[1].set_ylabel("count", fontsize=8.5)
    axes[0].legend(fontsize=7.6, loc="upper right")

    for tier_id, _, _ in TIER_TARGETS:
        row = tiers[("hindsight", tier_id)]
        x = 100.0 * row["coverage_frac_labelled_rows"]
        axes[0].annotate(
            tier_id,
            xy=(x, row["median_delta_route_vs_presence"]),
            xytext=(4, 6),
            textcoords="offset points",
            fontsize=8,
            color="#1f4e79",
        )
        for ax in axes:
            ax.axvline(x, color="#1f4e79", ls=":", lw=0.7, alpha=0.55)

    axes[1].annotate(
        f"knee k={tiers[('hindsight', 'T2')]['n_cells_on']}",
        xy=(100.0 * tiers[("hindsight", "T2")]["coverage_frac_labelled_rows"], 0),
        xytext=(-58, 18),
        textcoords="offset points",
        fontsize=8,
        color="#c0504d",
        arrowprops={"arrowstyle": "->", "color": "#c0504d", "lw": 0.8},
    )
    fig.suptitle(
        "A4.1 early-warning routing: benefit-risk vs coverage (m4 local replay, descriptive)",
        fontsize=10,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(path, dpi=170)
    plt.close(fig)


def plot_menu(cells, tiers, path: Path):
    plt = _mpl()
    ordered = sorted(cells, key=lambda c: (-c["d_route"], c["drug"], c["model"]))
    fig, ax = plt.subplots(figsize=(9.5, 5.6))
    ys = list(range(len(ordered)))[::-1]
    for y, c in zip(ys, ordered):
        if c["ci_lo"] > 0:
            color = "#2e7d32"
        elif c["ci_hi"] < 0:
            color = "#c62828"
        else:
            color = "#757575"
        ax.plot([c["ci_lo"], c["ci_hi"]], [y, y], color=color, lw=1.6, alpha=0.75)
        marker = "D" if c["cell_status"] == "DEFAULT_NO_OOF" else "o"
        ax.plot([c["d_route"]], [y], marker=marker, color=color, ms=6.5)
    ax.axvline(0, color="0.5", lw=0.8, ls="--")

    labels = [
        f"{c['drug']} / {c['model']}" + ("*" if c["cell_status"] == "DEFAULT_NO_OOF" else "")
        for c in ordered
    ]
    ax.set_yticks(ys)
    ax.set_yticklabels(labels, fontsize=7.6)
    ax.set_xlabel("Δ AUROC (route − presence), point + 95% paired bootstrap CI", fontsize=8.5)

    bounds = [0] + [tiers[("hindsight", t)]["n_cells_on"] for t, _, _ in TIER_TARGETS]
    shades = ("#e8f1fb", "#f4f8fc", "#fdf6ec", "#fbeaea")
    x0 = ax.get_xlim()[0]
    for idx, tier_id in enumerate(t for t, _, _ in TIER_TARGETS):
        top = len(ordered) - bounds[idx] - 1e-3
        bottom = len(ordered) - bounds[idx + 1] - 1e-3
        if top > bottom:
            ax.axhspan(bottom - 0.5, top + 0.5, color=shades[idx], zorder=0)
            ax.text(x0, (top + bottom) / 2, f" {tier_id}", fontsize=7.6,
                    color="#444444", va="center", zorder=1)
    ax.grid(axis="x", alpha=0.25, lw=0.6)
    ax.set_title(
        "Per-cell routing effect, sorted by realised Δ (bands = operating-point tiers);  "
        "* = DEFAULT_NO_OOF",
        fontsize=9,
    )
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)


def write_figure_sidecar(path: Path, payload: dict):
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    write_sha_sidecar(path)


# ---------------------------------------------------------------------------
# pipeline
# ---------------------------------------------------------------------------


def _citation_anchor(replay_dir: Path):
    anchor = {}
    criteria = replay_dir / "a41_canonical_criteria.csv"
    if criteria.is_file():
        anchor["a41_canonical_criteria.csv"] = {
            "path": str(criteria),
            "sha256": _sha256(criteria),
        }
        with criteria.open(newline="", encoding="utf-8") as fh:
            anchor["values"] = dict(next(csv.DictReader(fh)))
    reconcile = REPO / "results" / "rf_canonical_v20261102" / "RECONCILE_REPORT.md"
    if reconcile.is_file():
        anchor["reconcile_report"] = {"path": str(reconcile), "sha256": _sha256(reconcile)}
    return anchor


def assemble(cells, replay_dir: Path, out_dir: Path, emit_figures: bool, dry_run: bool):
    if not dry_run:
        validate_cells(cells)

    curves = {}
    for spec in SCORE_SPECS:
        for stratum in STRATA:
            rows = build_curve(cells, spec["key"], stratum, spec["family"])
            for row in rows:
                row["score_name"] = spec["name"]
            curves[(spec["name"], stratum)] = rows
    primary = curves[(PRIMARY_SCORE, "pooled")]
    deployable = curves[(DEPLOYABLE_SCORE, "pooled")]

    knee = knee_row(primary) or primary[-1]

    tiers = {}
    for tier_id, label, target in TIER_TARGETS:
        for selection, curve in (("hindsight", primary), ("ex_ante", deployable)):
            row = dict(tier_row(curve, target))
            if selection == "hindsight" and row["rank"] == knee["rank"]:
                role = "knee"
            elif target >= 1.0:
                role = "ceiling"
            else:
                role = "coverage_target"
            row.update(
                tier=tier_id, tier_label=label, coverage_target=target,
                selection=selection, role=role,
            )
            tiers[(selection, tier_id)] = row

    scored = [c for c in cells if c["d_route"] is not None]
    xs = [c["oof_lead"] for c in scored if c["oof_lead"] is not None]
    ys = [c["d_route"] for c in scored if c["oof_lead"] is not None]
    rho = _spearman(xs, ys)
    top_h = {_cell_key(c) for c in sorted(scored, key=lambda c: -c["d_route"])[:7]}
    top_e = {
        _cell_key(c)
        for c in sorted(
            [c for c in scored if c["oof_lead"] is not None], key=lambda c: -c["oof_lead"]
        )[:7]
    }

    ctx = {
        "curves": curves,
        "tiers": tiers,
        "knee": knee,
        "spearman": {"value": rho, "p": _spearman_p(rho, len(xs)), "n": len(xs)},
        "top_overlap": {"n_overlap": len(top_h & top_e)},
        "worst_three": sorted(
            [(_cell_key(c), c["d_route"]) for c in scored], key=lambda kv: kv[1]
        )[:3],
        "logreg_median_full": curves[(PRIMARY_SCORE, "logreg")][-1][
            "median_delta_route_vs_presence"
        ],
        "n_cells_total": 33,
        "n_cells_scored": len(scored),
        "n_labelled_rows": sum(c["n_test"] for c in scored),
        "labelled_rows_min": min(c["n_test"] for c in scored),
        "labelled_rows_max": max(c["n_test"] for c in scored),
        "n_rows_total": sum(c["n_routed_rows"] for c in scored),
        "n_rows_embed_arm": primary[-1]["n_rows_on_embedding_arm"],
        "n_genomes_total": primary[-1]["n_genomes_routed"],
        "first_not_all_positive": next(
            (r["rank"] for r in primary[1:] if r["n_sig_improved"] < r["n_cells_on"]),
            primary[-1]["rank"],
        ),
        "first_regression": next(
            (r["rank"] for r in primary[1:] if r["n_sig_regressed"] > 0),
            primary[-1]["rank"],
        ),
        "banner": (
            "> **DRY-RUN / 合成数据**：本文件由 `--dry-run` 生成，数字不可引用；"
            "仅用于验证管道与侧车。\n\n"
            if dry_run
            else ""
        ),
    }

    curve_rows = [
        row
        for spec in SCORE_SPECS
        for stratum in STRATA
        for row in curves[(spec["name"], stratum)]
    ]
    op_rows = [
        tiers[(selection, tier_id)]
        for selection in ("hindsight", "ex_ante")
        for tier_id, _, _ in TIER_TARGETS
    ]

    out_dir.mkdir(parents=True, exist_ok=True)
    write_csv(out_dir / "curve_data.csv", CURVE_COLUMNS, curve_rows)
    write_csv(out_dir / "operating_points.csv", OP_COLUMNS, op_rows)
    (out_dir / "report.md").write_text(build_report(ctx), encoding="utf-8")
    write_sha_sidecar(out_dir / "report.md")

    figures = []
    if emit_figures:
        try:
            _mpl()
        except ModuleNotFoundError:
            print("figures skipped: matplotlib not installed")
        else:
            specs = (
                (
                    "fig_risk_coverage.png",
                    "Three-panel risk-coverage: median Δ, count of significant regressions, "
                    "and net TP at matched 10% budget, against labelled-row coverage; "
                    "solid = post-hoc score, dashed = train-side OOF.",
                    [
                        "coverage_frac_labelled_rows", "median_delta_route_vs_presence",
                        "n_sig_regressed", "net_tp_gain_q10",
                    ],
                ),
                (
                    "fig_operating_menu.png",
                    "Per-cell realised Δ(route−presence) with 95% paired-bootstrap CI, "
                    "sorted; shaded bands mark the T1–T4 operating points.",
                    ["d_route", "ci_lo", "ci_hi", "cell_status", "drug", "model"],
                ),
            )
            for name, caption, cols in specs:
                target = out_dir / name
                if name.startswith("fig_risk"):
                    plot_curves(curves, tiers, target)
                else:
                    plot_menu(scored, tiers, target)
                write_figure_sidecar(
                    out_dir / (name + ".sidecar.json"),
                    {
                        "figure": name,
                        "caption": caption,
                        "generated_at": datetime.now(timezone.utc).isoformat(),
                        "generated_by": "experiments/risk_coverage_menu.py",
                        "code_sha256": _sha256(Path(__file__)),
                        "plotted_columns": cols,
                        "source_tables": {
                            "curve_data.csv": _sha256(out_dir / "curve_data.csv"),
                            "operating_points.csv": _sha256(out_dir / "operating_points.csv"),
                        },
                        "n_curve_points": len(primary),
                        "n_cells": len(scored),
                        "note": "descriptive only; the post-hoc score is an oracle-like upper "
                        "bound, the OOF curve is the deployable counterpart",
                    },
                )
                write_sha_sidecar(target)
                figures.append(name)

    provenance = {
        "schema_version": 1,
        "generated_by": "experiments/risk_coverage_menu.py",
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "run_host": platform.node(),
        "platform": platform.platform(),
        "dry_run": dry_run,
        "mode": "synthetic" if dry_run else "frozen early_warning replay",
        "replay_dir": str(replay_dir),
        "inputs": {} if dry_run else {
            name: {"path": str(path), "sha256": _sha256(path)}
            for name, path in _input_files(replay_dir).items()
        },
        "dataset": {
            "split": SPLIT,
            "n_model_cells_total": 33,
            "n_model_cells_scored": ctx["n_cells_scored"],
            "n_labelled_rows": ctx["n_labelled_rows"],
            "n_routed_rows": ctx["n_rows_total"],
            "n_test_genomes": ctx["n_genomes_total"],
            "models": list(MODEL_ORDER),
            "seeds": [42, 43, 44],
        },
        "scores": [
            {"name": s["name"], "family": s["family"], "description": s["description"]}
            for s in SCORE_SPECS
        ],
        "tier_targets": [
            {"tier": t, "label": label, "coverage_target": c} for t, label, c in TIER_TARGETS
        ],
        "definitions": {
            "unit": "model-cell = (species, drug, model) of the early_warning replay",
            "coverage": "labelled (genome x drug) rows carrying AST truth, summed over ON cells",
            "benefit": "realised Δ(route − presence) AUROC over ON cells",
            "risk": "ON cells whose paired-bootstrap 95% CI lies entirely below 0",
            "row_benefit": "net TP gain at the replay's matched 10% alert budget",
            "tier_rule": "smallest rank whose labelled-row coverage reaches the target",
            "knee_rule": "largest ON set where every cell is CI-positive and none regresses",
        },
        "citation_anchor": {} if dry_run else _citation_anchor(replay_dir),
        "column_dictionary": COLUMN_DICTIONARY,
        "figures": figures,
        "caveats": [
            "descriptive only: no gate, no criterion change, no refit",
            "18 scored model-cells, single transfer direction (TEM/SHV -> CTX-M)",
            "post-hoc score is an oracle-like upper bound; the OOF score is the deployable one",
            "all numbers are the m4 local replay stand-in; rf carries a 5.97e-3 cross-machine "
            "drift vs win4070 canonical",
            "DEFAULT_NO_OOF coverage gaps (time 3 / family 6 / table 12) remain disclosed",
        ],
    }
    write_json(out_dir / "provenance.json", provenance)
    return ctx


# ---------------------------------------------------------------------------
# self-check
# ---------------------------------------------------------------------------


def self_check() -> str:
    cells = synthetic_cells()
    curve = build_curve(cells, "d_route", "pooled", "hindsight")
    assert curve[0]["n_cells_on"] == 0
    assert curve[0]["coverage_frac_labelled_rows"] == 0.0
    assert curve[-1]["n_cells_on"] == 18
    assert curve[-1]["n_sig_improved"] == 8
    assert curve[-1]["n_sig_regressed"] == 8

    prev = -1.0
    for row in curve[1:]:
        assert row["coverage_frac_labelled_rows"] >= prev - 1e-12
        prev = row["coverage_frac_labelled_rows"]
        assert row["n_cells_on"] == row["rank"]
    assert curve[1]["n_cells_on"] == 1
    assert abs(curve[1]["median_delta_route_vs_presence"] - 0.56) < 1e-9

    # repeated -0.27 scores must enter as one group (no tie split)
    assert curve[-1]["rank"] == 18
    last_gap = curve[-2]["rank"]
    assert last_gap < 18

    t20 = tier_row(curve, 0.20)
    assert t20["coverage_frac_labelled_rows"] >= 0.20 - 1e-9
    assert by_rank(curve, t20["rank"] - 1)["coverage_frac_labelled_rows"] < 0.20
    assert tier_row(curve, 1.0)["rank"] == 18

    knee = knee_row(curve)
    assert knee is not None and knee["n_sig_regressed"] == 0
    assert knee["n_sig_improved"] == knee["n_cells_on"]

    ex = build_curve(cells, "oof_lead", "pooled", "deployable")
    assert ex[-1]["n_cells_available"] == 16
    assert ex[-1]["n_cells_unselectable"] == 2

    assert abs(_spearman([1, 2, 3, 4], [10, 20, 30, 40]) - 1.0) < 1e-12
    assert abs(_spearman([1, 2, 3, 4], [40, 30, 20, 10]) + 1.0) < 1e-12
    assert _median([3, 1, 2]) == 2.0
    assert _median([4, 1, 3, 2]) == 2.5

    assert (
        hashlib.sha256(b"abc").hexdigest()
        == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
    )
    assert set(CURVE_COLUMNS) - {"score_family", "stratum"} <= set(OP_COLUMNS)
    assert {"tier", "selection", "role", "cells_on"} <= set(OP_COLUMNS)
    return "SELF-CHECK OK"


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="risk-coverage curve + operating-point menu")
    parser.add_argument("--out", type=Path, default=None)
    parser.add_argument("--replay-dir", type=Path, default=None)
    parser.add_argument("--self-check", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--no-figures", action="store_true")
    args = parser.parse_args(argv)

    if args.self_check:
        print(self_check())
        return 0

    replay_dir = args.replay_dir or (REPO / DEFAULT_REPLAY_DIR)
    if args.dry_run:
        cells = synthetic_cells()
        out_dir = Path(tempfile.mkdtemp(prefix="risk_coverage_dryrun_")) / "out"
    else:
        for path in _input_files(replay_dir).values():
            _require(path)
        cells = load_real_cells(replay_dir)
        out_dir = args.out or (REPO / DEFAULT_OUT)

    assemble(
        cells,
        replay_dir,
        out_dir,
        emit_figures=not args.no_figures,
        dry_run=args.dry_run,
    )
    print(f"DRY-RUN OK out={out_dir}" if args.dry_run else f"WROTE {out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())