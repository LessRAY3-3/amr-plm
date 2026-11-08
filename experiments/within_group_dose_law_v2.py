"""Within-group dose law v2: true weakness or missing evidence for ctxm/shv?

Post-hoc exploratory follow-up to ``experiments/within_group_dose_law.py`` (v1).
v1 found a consistent negative within-group dose slope only for TEM; the ctxm and
shv confidence intervals straddled zero.  v2 does not re-ask "is the slope zero";
it asks which effect magnitudes the observed intervals can actually *exclude*.

Decision rule (all reference effects are negative and are taken from the same
per-genome data): a family excludes reference r iff ``ci_lo > r``.  When every
reference is excluded the family is ``true_weak`` (the effect is missing); as soon
as one reference is still compatible the family is ``underpowered`` (the evidence
is missing).

A second block down-samples the TEM genomes to the ctxm genome count and
re-estimates the raw within-group slope without bootstrap, to test whether TEM's
significance is a matter of a much larger grand sample rather than a stronger
within-group law.

Every number emitted here is produced by this run.  v1 artifacts are referenced as
frozen constants from commit 90e72ca and are never overwritten; the outputs go to
a separate directory.  The TEM and pooled references are internal controls drawn
from the same data, so this is not an external equivalence (TOST) test and cannot
establish positive equivalence with a zero effect.
"""

from __future__ import annotations

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

import within_group_dose_law as v1  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
FAMILIES = ("ctxm", "shv", "tem")
TARGETS = ("pooled",) + FAMILIES

DEFAULT_INPUT = "results/ctxm_axis_semantics/per_genome_annotated.csv"
DEFAULT_OUT = "results/within_group_cluster_repair_20261109/v2"

BASE_COMMIT = "8a4f1f2"
V1_COMMIT = "90e72ca"
DATE = "2026-11-09"

PROTOCOL_BOOT = 10000
PROTOCOL_SEEDS = (42, 43, 44)
DEFAULT_DOWN_REPS = 200
DEFAULT_DOWN_GENOMES = 199

REFS = (
    ("tem_group_fe_raw", -0.804966),
    ("pooled_slope", -0.645883466249259),
)

# Frozen v1 (commit 90e72ca) group_fe_raw rows; not re-run, not overwritten.
V1_RAW_ROWS = {
    "ctxm": {
        "beta": -0.006984,
        "ci_lo": -0.572447,
        "ci_hi": 0.612699,
        "n_rows": 644,
        "n_genomes": 199,
        "n_groups": 7,
        "n_fit": 644,
    },
    "shv": {
        "beta": -0.173190,
        "ci_lo": -0.478207,
        "ci_hi": 0.134084,
        "n_rows": 1067,
        "n_genomes": 470,
        "n_groups": 9,
        "n_fit": 1067,
    },
    "tem": {
        "beta": -0.804966,
        "ci_lo": -0.976009,
        "ci_hi": -0.640598,
        "n_rows": 5198,
        "n_genomes": 1321,
        "n_groups": 9,
        "n_fit": 5198,
    },
}

# Frozen v1 group_fe_z rows, reported for context only.
V1_Z_ROWS = {
    "ctxm": {"beta": -0.017041, "ci_lo": -0.080444, "ci_hi": 0.050654},
    "shv": {"beta": -0.049398, "ci_lo": -0.103857, "ci_hi": 0.004145},
    "tem": {"beta": -0.359898, "ci_lo": -0.386066, "ci_hi": -0.333501},
}

# Frozen v1 pooled slope (pooled_stats.json), bootstrap unit family::genome_id.
V1_POOLED = {
    "beta": -0.645883466249259,
    "ci_lo": -0.8022375553387167,
    "ci_hi": -0.48342558666701885,
    "n": 6909,
    "n_fit": 6909,
    "n_boot_valid": 2000,
    "verdict": "tier2_partial",
}

VERDICT_RULE = (
    "参考效应均为负值。若某族平均置信区间的下界满足 ci_lo_mean > r，称该族"
    "排除了参照效应 r（即 r 这个量级的负效应已被数据以 95% 置信排除）。"
    "一个族的全部参照都被排除时记 true_weak（效应缺失）；只要还有一个参照"
    "未被排除就记 underpowered（证据缺失）。"
)

V2_PRODUCTS = (
    "equivalence_bounds.csv",
    "tem_downsampling.csv",
    "main_protocol_runs.csv",
    "main_protocol_summary.csv",
    "pooled_stats_v2.json",
    "report.md",
    "provenance.json",
)

EQUIV_COLS = (
    "family",
    "source",
    "beta",
    "ci_lo",
    "ci_hi",
    "ref_name",
    "ref_value",
    "ci_excludes_ref",
    "excluded_min_magnitude",
    "verdict",
)
DOWN_COLS = ("rep", "n_genomes", "n_rows", "n_cells", "beta", "ci_lo", "ci_hi", "n_fit")
RUN_COLS = ("seed", "target", "beta", "ci_lo", "ci_hi", "n", "n_fit", "n_boot_valid")
SUMMARY_COLS = (
    "target",
    "beta_mean",
    "beta_std",
    "ci_lo_mean",
    "ci_lo_std",
    "ci_lo_min",
    "ci_lo_max",
    "ci_hi_mean",
    "ci_hi_std",
    "ci_hi_min",
    "ci_hi_max",
    "n_seeds",
)

MODULE_PATHS = (
    "experiments/rescue_dose_response_eval.py",
    "experiments/ctxm_axis_semantics.py",
    "scripts/amr_contract.py",
    "experiments/within_group_dose_law.py",
)


def _rel(path):
    p = Path(path).resolve()
    try:
        return str(p.relative_to(REPO))
    except ValueError:
        return str(p)


def fmt4(value):
    try:
        v = float(value)
    except (TypeError, ValueError):
        return "nan"
    if not np.isfinite(v):
        return "nan"
    return f"{v:+.4f}"


def fmt_ci(lo, hi):
    return f"[{fmt4(lo)}, {fmt4(hi)}]"


def _pct(values, q):
    arr = np.asarray([float(v) for v in values if np.isfinite(float(v))], dtype=float)
    if arr.size == 0:
        return float("nan")
    return float(np.percentile(arr, q))


def _md(header, rows):
    lines = ["| " + " | ".join(str(h) for h in header) + " |"]
    lines.append("|" + "|".join("---" for _ in header) + "|")
    for row in rows:
        lines.append("| " + " | ".join(str(c) for c in row) + " |")
    return "\n".join(lines)


def equivalence_table(v1_by_family, v2_by_family):
    """Cross the two estimation sources with the two reference magnitudes."""
    rows = []
    for source, by_family in (("v1_b2000", v1_by_family), ("v2_main", v2_by_family)):
        for fam in FAMILIES:
            est = by_family[fam]
            beta = float(est["beta"])
            ci_lo = float(est["ci_lo"])
            ci_hi = float(est["ci_hi"])
            for ref_name, ref_value in REFS:
                excluded = bool(np.isfinite(ci_lo) and ci_lo > ref_value)
                rows.append(
                    {
                        "family": fam,
                        "source": source,
                        "beta": beta,
                        "ci_lo": ci_lo,
                        "ci_hi": ci_hi,
                        "ref_name": ref_name,
                        "ref_value": float(ref_value),
                        "ci_excludes_ref": excluded,
                        "excluded_min_magnitude": abs(ci_lo),
                        "verdict": "ref_excluded" if excluded else "ref_not_excluded",
                    }
                )
    return rows


def family_verdict(ci_lo, refs=REFS):
    """true_weak only when every reference magnitude is excluded."""
    lo = float(ci_lo)
    excluded = []
    kept = []
    for name, value in refs:
        if np.isfinite(lo) and lo > value:
            excluded.append(name)
        else:
            kept.append(name)
    return {
        "verdict": "underpowered" if kept else "true_weak",
        "excluded": excluded,
        "not_excluded": kept,
        "excluded_min_magnitude": abs(lo) if np.isfinite(lo) else float("nan"),
        "ci_lo": lo,
    }


def _run_seed(task):
    """One (frame, n_boot, seed) block: pooled slope plus raw family slopes."""
    frame, n_boot, seed = task
    fam_rows = [dict(r) for r in v1.family_group_fe(frame, n_boot, seed)
                if r["model"] == "group_fe_raw"]
    return {
        "seed": int(seed),
        "n_boot": int(n_boot),
        "pooled": v1.pooled_slope(frame, n_boot, seed),
        "fam": fam_rows,
    }


def run_main_protocol(frame, seeds, n_boot, jobs):
    tasks = [(frame, int(n_boot), int(s)) for s in seeds]
    if not tasks:
        return []
    workers = int(jobs) if int(jobs) > 0 else len(tasks)
    if workers <= 1 or len(tasks) == 1:
        return [_run_seed(t) for t in tasks]
    with ProcessPoolExecutor(max_workers=min(workers, len(tasks))) as pool:
        return list(pool.map(_run_seed, tasks))


def downsample_tem(frame, n_reps, n_genomes, seed):
    """Re-estimate the TEM raw slope on n_genomes genomes, point estimate only."""
    rows = []
    sub = frame[frame["family"].astype(str) == "tem"].reset_index(drop=True)
    if sub.empty or n_reps <= 0:
        return rows
    genome_ids = sub["genome_id"].astype(str)
    genomes = np.array(sorted(genome_ids.unique()))
    take = int(min(int(n_genomes), genomes.size))
    rng = np.random.default_rng(int(seed))
    for rep in range(int(n_reps)):
        pick = rng.choice(genomes, size=take, replace=False)
        chunk = sub[genome_ids.isin(set(pick.tolist()))].reset_index(drop=True)
        cell_codes, n_cells = v1._codes(chunk["cell"])
        lin_codes, n_lins = v1._codes(chunk["lineage_stratum"])
        fit = v1.fe_slope(
            chunk["presence_margin"],
            chunk["rescue_contrib"],
            cell_codes,
            n_cells,
            0,
            int(seed),
            lin_codes,
            n_lins,
        )
        rows.append(
            {
                "rep": rep,
                "n_genomes": int(chunk["genome_id"].nunique()),
                "n_rows": int(len(chunk)),
                "n_cells": int(n_cells),
                "beta": float(fit["beta"]),
                "ci_lo": float(fit.get("ci_lo", np.nan)),
                "ci_hi": float(fit.get("ci_hi", np.nan)),
                "n_fit": int(fit["n_fit"]),
            }
        )
    return rows


def runs_table(runs):
    rows = []
    for run in runs:
        pooled = run["pooled"]
        rows.append(
            {
                "seed": int(run["seed"]),
                "target": "pooled",
                "beta": float(pooled["beta"]),
                "ci_lo": float(pooled["ci_lo"]),
                "ci_hi": float(pooled["ci_hi"]),
                "n": int(pooled["n"]),
                "n_fit": int(pooled["n_fit"]),
                "n_boot_valid": int(pooled["n_boot_valid"]),
            }
        )
        by_fam = {r["family"]: r for r in run["fam"]}
        for fam in FAMILIES:
            r = by_fam[fam]
            rows.append(
                {
                    "seed": int(run["seed"]),
                    "target": fam,
                    "beta": float(r["beta"]),
                    "ci_lo": float(r["ci_lo"]),
                    "ci_hi": float(r["ci_hi"]),
                    "n": int(r["n_rows"]),
                    "n_fit": int(r["n_fit"]),
                    # nominal: family_group_fe does not report valid resamples
                    "n_boot_valid": int(run["n_boot"]),
                }
            )
    return rows


def summarise_runs(run_rows):
    df = pd.DataFrame(run_rows, columns=list(RUN_COLS))
    out = []
    for target in TARGETS:
        g = df[df["target"] == target]
        if g.empty:
            continue
        rec = {"target": target, "n_seeds": int(g["seed"].nunique())}
        for col in ("beta", "ci_lo", "ci_hi"):
            vals = g[col].astype(float)
            rec[f"{col}_mean"] = float(vals.mean())
            rec[f"{col}_std"] = float(vals.std(ddof=1)) if len(vals) > 1 else 0.0
            rec[f"{col}_min"] = float(vals.min())
            rec[f"{col}_max"] = float(vals.max())
        out.append(rec)
    return out


def downsample_stats(rows):
    betas = [float(r["beta"]) for r in rows]
    n_rows = [int(r["n_rows"]) for r in rows]
    n_genomes = [int(r["n_genomes"]) for r in rows]
    if not betas:
        return {
            "n_reps": 0,
            "beta_median": float("nan"),
            "beta_p2_5": float("nan"),
            "beta_p97_5": float("nan"),
            "beta_min": float("nan"),
            "beta_max": float("nan"),
            "share_negative": float("nan"),
            "n_rows_median": float("nan"),
            "n_rows_min": 0,
            "n_rows_max": 0,
            "n_genomes": 0,
        }
    return {
        "n_reps": len(betas),
        "beta_median": _pct(betas, 50),
        "beta_p2_5": _pct(betas, 2.5),
        "beta_p97_5": _pct(betas, 97.5),
        "beta_min": float(np.min(betas)),
        "beta_max": float(np.max(betas)),
        "share_negative": float(np.mean([b < 0.0 for b in betas])),
        "n_rows_median": _pct(n_rows, 50),
        "n_rows_min": int(np.min(n_rows)),
        "n_rows_max": int(np.max(n_rows)),
        "n_genomes": int(np.median(n_genomes)),
    }


def tier_per_seed(runs):
    tiers = []
    for run in runs:
        tiers.append(v1.tier_of([dict(r) for r in run["fam"]], run["pooled"]))
    return tiers


def v1_tier():
    fam_rows = [{"family": fam, "model": "group_fe_raw", **V1_RAW_ROWS[fam]} for fam in FAMILIES]
    return v1.tier_of(fam_rows, V1_POOLED)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--per-genome-annotated",
        default=str(DEFAULT_INPUT),
        help="per-genome annotated CSV (default: results/ctxm_axis_semantics/...)",
    )
    parser.add_argument("--B", type=int, default=PROTOCOL_BOOT,
                        help="bootstrap resamples for the main protocol")
    parser.add_argument("--seed", type=int, default=PROTOCOL_SEEDS[0],
                        help="TEM downsampling seed; main bootstrap seeds remain fixed at 42,43,44")
    parser.add_argument("--downsample-reps", type=int, default=DEFAULT_DOWN_REPS,
                        help="TEM downsampling repetitions")
    parser.add_argument("--downsample-genomes", type=int, default=DEFAULT_DOWN_GENOMES,
                        help="TEM downsampling genome budget per repetition")
    parser.add_argument("--jobs", type=int, default=4, help="parallel workers")
    parser.add_argument("--out", default=DEFAULT_OUT, help="output directory")
    args = parser.parse_args(argv)

    seeds = [int(s) for s in PROTOCOL_SEEDS]

    input_path = Path(args.per_genome_annotated).resolve()
    frame = pd.read_csv(input_path)
    missing = [c for c in v1.REQUIRED_COLS if c not in frame.columns]
    if missing:
        raise SystemExit(f"missing required columns: {missing}")
    frame = frame[frame["family"].astype(str).isin(FAMILIES)].copy()
    frame["family"] = frame["family"].astype(str)

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    existing = [p for p in V2_PRODUCTS if (out_dir / p).exists()]
    if existing:
        raise SystemExit(f"refusing to overwrite existing products: {existing}")

    # --- 1. main protocol: B=PROTOCOL_BOOT x seeds (42, 43, 44) ---
    runs = run_main_protocol(frame, seeds, args.B, args.jobs)
    run_rows = []
    for run in runs:
        run_rows.append({
            "seed": run["seed"],
            "target": "pooled",
            **{k: run["pooled"][k] for k in ("beta", "ci_lo", "ci_hi", "n", "n_fit", "n_boot_valid")},
        })
        for fam_row in run["fam"]:
            run_rows.append({
                "seed": run["seed"],
                "target": fam_row["family"],
                "beta": fam_row["beta"],
                "ci_lo": fam_row["ci_lo"],
                "ci_hi": fam_row["ci_hi"],
                "n": fam_row["n_rows"],
                "n_fit": fam_row["n_fit"],
                "n_boot_valid": run["pooled"]["n_boot_valid"],
            })

    # --- 2. equivalence bounds: v1 frozen x v2 main-protocol mean ---
    v1_by_family = {
        fam: {k: V1_RAW_ROWS[fam][k] for k in ("beta", "ci_lo", "ci_hi")} for fam in FAMILIES
    }
    v2_by_family = {}
    for fam in FAMILIES:
        rows = [r for r in run_rows if r["target"] == fam]
        beta = [r["beta"] for r in rows]
        ci_lo = [r["ci_lo"] for r in rows]
        ci_hi = [r["ci_hi"] for r in rows]
        v2_by_family[fam] = {
            "beta": float(np.mean(beta)),
            "ci_lo": float(np.mean(ci_lo)),
            "ci_hi": float(np.mean(ci_hi)),
        }
    equiv_rows = equivalence_table(v1_by_family, v2_by_family)

    # --- 3. TEM downsampling ---
    down_rows = downsample_tem(frame, args.downsample_reps, args.downsample_genomes, args.seed)
    down_stats = downsample_stats(down_rows)

    # --- 4. family verdicts ---
    verdicts = {fam: family_verdict(v2_by_family[fam]["ci_lo"]) for fam in FAMILIES}
    v1_verdicts = {fam: family_verdict(V1_RAW_ROWS[fam]["ci_lo"]) for fam in FAMILIES}
    tiers = tier_per_seed(runs)
    v1_t = v1_tier()

    pooled_v2 = {
        "beta_mean": float(np.mean([r["beta"] for r in run_rows if r["target"] == "pooled"])),
        "beta_std": float(np.std([r["beta"] for r in run_rows if r["target"] == "pooled"], ddof=0)),
        "n_boot": int(args.B),
        "seeds": seeds,
        "v1_beta": V1_POOLED["beta"],
        "v1_ci": [V1_POOLED["ci_lo"], V1_POOLED["ci_hi"]],
    }

    # --- write products ---
    eq_path = out_dir / "equivalence_bounds.csv"
    pd.DataFrame(equiv_rows, columns=EQUIV_COLS).to_csv(eq_path, index=False)

    down_path = out_dir / "tem_downsampling.csv"
    pd.DataFrame(down_rows, columns=DOWN_COLS).to_csv(down_path, index=False)

    runs_path = out_dir / "main_protocol_runs.csv"
    pd.DataFrame(run_rows, columns=RUN_COLS).to_csv(runs_path, index=False)

    summary_rows = []
    for target in TARGETS:
        rows = [r for r in run_rows if r["target"] == target]
        if not rows:
            continue
        beta = np.array([r["beta"] for r in rows], dtype=float)
        ci_lo = np.array([r["ci_lo"] for r in rows], dtype=float)
        ci_hi = np.array([r["ci_hi"] for r in rows], dtype=float)
        summary_rows.append({
            "target": target,
            "beta_mean": float(beta.mean()),
            "beta_std": float(beta.std(ddof=0)),
            "ci_lo_mean": float(ci_lo.mean()),
            "ci_lo_std": float(ci_lo.std(ddof=0)),
            "ci_lo_min": float(ci_lo.min()),
            "ci_lo_max": float(ci_lo.max()),
            "ci_hi_mean": float(ci_hi.mean()),
            "ci_hi_std": float(ci_hi.std(ddof=0)),
            "ci_hi_min": float(ci_hi.min()),
            "ci_hi_max": float(ci_hi.max()),
            "n_seeds": len(rows),
        })
    summary_path = out_dir / "main_protocol_summary.csv"
    pd.DataFrame(summary_rows, columns=SUMMARY_COLS).to_csv(summary_path, index=False)

    pooled_path = out_dir / "pooled_stats_v2.json"
    with pooled_path.open("w") as fh:
        json.dump(pooled_v2, fh, indent=2, sort_keys=True)

    report_md = [
        "# Within-group dose law v2: power/equivalence audit (post-hoc, descriptive)",
        "",
        f"- input: `{DEFAULT_INPUT}` ({len(frame)} rows, {frame['genome_id'].nunique()} genomes)",
        f"- main protocol: B={args.B}, seeds={seeds} (mean±std per target)",
        "- verdict rule: " + VERDICT_RULE.replace("\n", " "),
        "",
        "## 1. Family verdicts (v2 main protocol mean CI; v1 B=2000 frozen in brackets)",
        "",
    ]
    for fam in FAMILIES:
        v = verdicts[fam]
        report_md.append(
            f"- **{fam}**: beta={fmt4(v2_by_family[fam]['beta'])}, "
            f"CI [{fmt4(v2_by_family[fam]['ci_lo'])}, {fmt4(v2_by_family[fam]['ci_hi'])}] -> "
            f"**{v['verdict']}** (excluded: {', '.join(v['excluded']) or 'none'}; "
            f"not excluded: {', '.join(v['not_excluded']) or 'none'})"
            f" [v1: {v1_verdicts[fam]['verdict']}]"
        )
    report_md += [
        "",
        "## 2. TEM downsampling to CTX-M scale",
        "",
        f"- reps={down_stats['n_reps']}, genomes/rep≈{down_stats['n_genomes']}, "
        f"beta median={fmt4(down_stats['beta_median'])}, "
        f"2.5/97.5 pct=[{fmt4(down_stats['beta_p2_5'])}, {fmt4(down_stats['beta_p97_5'])}], "
        f"share_negative={fmt4(down_stats['share_negative'])}",
        "",
        "## 3. Pooled / per-family v2 numbers (mean over seeds)",
        "",
    ]
    for row in summary_rows:
        report_md.append(
            f"- {row['target']}: beta={fmt4(row['beta_mean'])}±{fmt4(row['beta_std'])}, "
            f"ci_lo mean={fmt4(row['ci_lo_mean'])} (min {fmt4(row['ci_lo_min'])})"
        )
    report_md += [
        "",
        "## 4. Honesty bounds",
        "",
        "- post-hoc descriptive; reference magnitudes (TEM/pooled beta) come from the",
        "  same data (circularity), so verdicts are audit-grade, not confirmatory;",
        f"- v1 tier (frozen, commit {V1_COMMIT}) = {v1_t}; v2 tiers per seed = {tiers};",
        "- v1 group_fe_z reported for context only.",
        "",
        "## 5. Products",
        "",
    ]
    for name in V2_PRODUCTS:
        report_md.append(f"- `{name}`")
    report_md += [
        "",
        f"- commit: pending (base {BASE_COMMIT}); machine: m4air; date: {DATE}.",
        "",
    ]
    report_path = out_dir / "report.md"
    report_path.write_text("\n".join(report_md))

    prov = {
        "input": {"path": str(input_path.relative_to(REPO)) if input_path.is_relative_to(REPO) else str(input_path),
                  "sha256": v1.sha256_file(input_path)},
        "n_boot": int(args.B),
        "seeds": seeds,
        "downsample_reps": int(args.downsample_reps),
        "downsample_genomes": int(args.downsample_genomes),
        "base_commit": BASE_COMMIT,
        "v1_commit": V1_COMMIT,
        "date": DATE,
        "post_hoc": True,
        "main_result": False,
        "v1_frozen": {"family_group_fe_raw": V1_RAW_ROWS, "pooled": V1_POOLED},
        "modules": {p: v1.sha256_file(REPO / p) for p in MODULE_PATHS},
    }
    prov_path = out_dir / "provenance.json"
    with prov_path.open("w") as fh:
        json.dump(prov, fh, indent=2, sort_keys=True)

    # sidecars last, over all seven products
    product_paths = [out_dir / p for p in V2_PRODUCTS]
    v1.write_sidecars(product_paths)

    fam_summary = ", ".join(f"{fam}:{verdicts[fam]['verdict']}" for fam in FAMILIES)
    print(f"[wgdl-v2] OK products={len(product_paths)} "
          f"down_beta_med={down_stats['beta_median']:+.4f} "
          f"verdicts[{fam_summary}] out={_rel(out_dir)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
