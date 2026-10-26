#!/usr/bin/env python
"""G3a/G3b statistics for stage-5 zero-shot calibration (v4).

G3a: per-assay Spearman (3 models) + paired bootstrap Δ(ESMC−ESM2) 95% CI (B=10000).
G3b: KPC-2 beneficial-vs-rest AUROC + bootstrap CI; baselines = site one-hot + random.
"""
from __future__ import annotations

import argparse
import hashlib
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score

# Default REPO = repo root derived from this file; AMR_PLM_ROOT overrides it
# (cwd-independent — the old Path.home()/"amr-plm" default broke any checkout
# not sitting at ~/amr-plm).
REPO = Path(os.environ.get("AMR_PLM_ROOT", Path(__file__).resolve().parents[1]))
OUT_TEM1 = REPO / "results" / "zero_shot_tem1_calibration"
OUT_KPC = REPO / "results" / "g3b_kpc2"
DATA_KPC = REPO / "data" / "raw" / "kpc2"

CONTAMINATION = {
    "esmc-600m": "ESMC pretrained data cutoff ~2024-12 (biohub model card); may include TEM-1/KPC homologs — treat Spearman as upper bound",
    "esmc-6b": "ESMC pretrained data cutoff ~2024-12 (biohub model card); may include TEM-1/KPC homologs — treat Spearman as upper bound",
    "esm2-650m": "ESM2 trained on UniRef50 2021_04; TEM-1 clinical variants predate cutoff but assay variants may appear",
}

# Official ProteinGym leaderboard position markers (ESM-2 650M mean ~0.414 across DMS;
# exact per-assay values not re-downloaded here — leaderboard numbers are POSITION ONLY).
LEADERBOARD_MARKS = {
    "esm2-650m_mean_all_dms": 0.414,
    "esmc-600m_mean_all_dms": 0.405,
    "note": "Global means from proposal.md literature audit; used for position report only, not G3a pass/fail.",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_tem1_scores() -> pd.DataFrame:
    files = sorted(OUT_TEM1.glob("*__BLAT_ECOLX_*.csv"))
    if not files:
        raise SystemExit(f"no TEM-1 score CSVs under {OUT_TEM1}")
    dfs = [pd.read_csv(f) for f in files]
    return pd.concat(dfs, ignore_index=True)


def g3a_per_assay(df: pd.DataFrame, n_boot: int = 10_000, seed: int = 20261015) -> pd.DataFrame:
    assays = sorted(df["assay"].unique())
    models = sorted(df["model"].unique())
    rows = []
    rng = np.random.default_rng(seed)

    for assay in assays:
        sub = df[df["assay"] == assay]
        # dms_score identical across models; take from first model
        dms = sub.drop_duplicates("mutant").set_index("mutant")["dms_score"]
        scores = {
            m: sub[sub["model"] == m].set_index("mutant")["dllr"].reindex(dms.index)
            for m in models
        }
        for m in models:
            a = scores[m].to_numpy(dtype=float)
            y = dms.to_numpy(dtype=float)
            # finite-value mask: rho/p and n are computed on the pairs that
            # actually exist, never on NaN-padded arrays
            ok = np.isfinite(a) & np.isfinite(y)
            n = int(ok.sum())
            if n >= 2:
                rho, pval = spearmanr(a[ok], y[ok])
            else:
                rho, pval = float("nan"), float("nan")
            rows.append(
                {
                    "assay": assay,
                    "model": m,
                    "n": n,
                    "n_total": int(len(dms)),
                    "spearman_rho": float(rho),
                    "spearman_p": float(pval),
                    "contamination_note": CONTAMINATION.get(m, ""),
                }
            )

        # paired bootstrap Δ(ESMC−ESM2) on mutants shared by both models
        for esmc_model in ("esmc-600m", "esmc-6b"):
            if esmc_model not in scores or "esm2-650m" not in scores:
                continue
            a = scores[esmc_model].to_numpy()
            b = scores["esm2-650m"].to_numpy()
            y = dms.to_numpy()
            ok = np.isfinite(a) & np.isfinite(b) & np.isfinite(y)
            a, b, y = a[ok], b[ok], y[ok]
            n = len(y)
            if n < 10:
                continue
            rho_a, _ = spearmanr(a, y)
            rho_b, _ = spearmanr(b, y)
            delta_hat = rho_a - rho_b
            boots = np.full(n_boot, np.nan)
            n_degenerate = 0
            for i in range(n_boot):
                idx = rng.integers(0, n, n)
                ra, _ = spearmanr(a[idx], y[idx])
                rb, _ = spearmanr(b[idx], y[idx])
                if not (np.isfinite(ra) and np.isfinite(rb)):
                    # degenerate resample (constant slice -> undefined rho):
                    # recorded and skipped, never silently averaged in
                    n_degenerate += 1
                    continue
                boots[i] = ra - rb
            finite = boots[np.isfinite(boots)]
            n_valid = int(finite.size)
            if n_valid:
                lo, hi = (float(v) for v in np.percentile(finite, [2.5, 97.5]))
            else:  # all replicates degenerate -> CI stays NaN, not fake [0, 0]
                lo, hi = float("nan"), float("nan")
            rows.append(
                {
                    "assay": assay,
                    "model": f"delta__{esmc_model}__minus__esm2-650m",
                    "n": n,
                    "n_total": int(len(dms)),
                    "spearman_rho": float(delta_hat),
                    "spearman_p": np.nan,
                    "ci95_lo": lo,
                    "ci95_hi": hi,
                    "pass_delta_gt_m0.02": bool(np.isfinite(lo) and lo > -0.02),
                    "n_boot": n_boot,
                    "n_boot_valid": n_valid,
                    "n_boot_degenerate": n_degenerate,
                    "contamination_note": "paired bootstrap on shared mutants",
                }
            )
    return pd.DataFrame(rows)


def g3a_verdict(summary: pd.DataFrame) -> str:
    deltas = summary[summary["model"].str.startswith("delta__")]
    if deltas.empty:
        return "INCOMPLETE: no delta rows"
    parts = []
    all_pass = True
    for _, r in deltas.iterrows():
        ok = bool(r.get("pass_delta_gt_m0.02", False))
        all_pass = all_pass and ok
        parts.append(
            f"{r['assay']} Δ({r['model'].split('__')[1]}−ESM2)={r['spearman_rho']:+.4f} "
            f"CI[{r['ci95_lo']:+.4f},{r['ci95_hi']:+.4f}] "
            f"{'PASS' if ok else 'FAIL'}(lo>−0.02)"
        )
    verdict = "G3a_usability_PASS" if all_pass else "G3a_usability_FAIL_or_MIXED"
    return verdict + " | " + "; ".join(parts)


def g3b_auroc(out_dir: Path, n_boot: int = 10_000, seed: int = 20261015) -> pd.DataFrame:
    gold_path = DATA_KPC / "kpc2_directed_evolution.csv"
    site_path = DATA_KPC / "kpc2_site_annotations.csv"
    if not gold_path.exists() or not site_path.exists():
        raise SystemExit(f"missing gold/site files under {DATA_KPC}")
    gold = pd.read_csv(gold_path)
    sites = pd.read_csv(site_path)
    beneficial = set(gold["mutant"])

    score_files = sorted(OUT_KPC.glob("*__kpc2_full_scan.csv"))
    if not score_files:
        raise SystemExit(f"no KPC-2 score CSVs under {OUT_KPC}")

    rng = np.random.default_rng(seed)
    rows = []

    for f in score_files:
        df = pd.read_csv(f)
        model = df["model"].iloc[0]
        df["label"] = df["mutant"].isin(beneficial).astype(int)
        y = df["label"].to_numpy()
        s = df["dllr"].to_numpy()
        if y.sum() < 2:
            print(f"[warn] {model}: only {y.sum()} beneficial hits in scan", flush=True)
        auc = roc_auc_score(y, s)
        # stratified-ish bootstrap on all mutants (resample indices);
        # degenerate replicates (single-class resample) are counted and
        # skipped, not averaged in as NaN
        boots = np.full(n_boot, np.nan)
        n = len(y)
        n_degenerate = 0
        for i in range(n_boot):
            idx = rng.integers(0, n, n)
            if y[idx].sum() == 0 or y[idx].sum() == len(idx):
                n_degenerate += 1
                continue
            boots[i] = roc_auc_score(y[idx], s[idx])
        finite = boots[np.isfinite(boots)]
        n_valid = int(finite.size)
        if n_valid:
            lo, hi = (float(v) for v in np.percentile(finite, [2.5, 97.5]))
        else:
            lo, hi = float("nan"), float("nan")

        # baselines: one-hot on omega-loop / known decision sites
        site_score = df.merge(sites, on="sequential_pos", how="left")
        for bl_name, bl_col in [
            ("onehot_omega_loop", "in_omega_loop"),
            ("onehot_known_decision", "in_known_decision_region"),
        ]:
            bl = site_score[bl_col].fillna(0).to_numpy().astype(float)
            bl_auc = roc_auc_score(y, bl)
            rows.append(
                {
                    "model": model,
                    "baseline": bl_name,
                    "auroc": float(bl_auc),
                    "ci95_lo": np.nan,
                    "ci95_hi": np.nan,
                    "n_total": int(n),
                    "n_beneficial": int(y.sum()),
                    "n_beneficial_scored": int(
                        df.loc[df["label"] == 1, "mutant"].isin(beneficial).sum()
                    ),
                }
            )

        # random expectation = 0.5
        rows.append(
            {
                "model": model,
                "baseline": "random_expectation",
                "auroc": 0.5,
                "ci95_lo": np.nan,
                "ci95_hi": np.nan,
                "n_total": int(n),
                "n_beneficial": int(y.sum()),
                "n_beneficial_scored": int(y.sum()),
            }
        )
        rows.append(
            {
                "model": model,
                "baseline": "masked_marginal_dllr",
                "auroc": float(auc),
                "ci95_lo": lo,
                "ci95_hi": hi,
                "n_total": int(n),
                "n_beneficial": int(y.sum()),
                "n_beneficial_scored": int(y.sum()),
                "n_boot": n_boot,
                "n_boot_valid": n_valid,
                "n_boot_degenerate": n_degenerate,
            }
        )

        # top-k enrichment report (position only)
        topk = df.nlargest(40, "dllr")["mutant"].tolist()
        hit40 = len(set(topk) & beneficial)
        rows.append(
            {
                "model": model,
                "baseline": "top40_by_dllr_enrichment",
                "auroc": float(hit40 / 40),
                "ci95_lo": np.nan,
                "ci95_hi": np.nan,
                "n_total": int(n),
                "n_beneficial": int(y.sum()),
                "n_beneficial_scored": int(hit40),
            }
        )

        # save per-model detail
        detail = out_dir / f"{model}__kpc2_eval_detail.csv"
        site_score.to_csv(detail, index=False)

    return pd.DataFrame(rows)


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--task", default="all", choices=["g3a", "g3b", "all"])
    p.add_argument("--n-boot", type=int, default=10_000)
    args = p.parse_args()

    OUT_TEM1.mkdir(parents=True, exist_ok=True)
    OUT_KPC.mkdir(parents=True, exist_ok=True)

    if args.task in ("g3a", "all"):
        df = load_tem1_scores()
        summary = g3a_per_assay(df, n_boot=args.n_boot)
        out = OUT_TEM1 / "g3a_spearman_summary.csv"
        summary.to_csv(out, index=False)
        digest = sha256_file(out)
        (OUT_TEM1 / "g3a_spearman_summary.sha256").write_text(f"{digest}  {out.name}\n")
        verdict = g3a_verdict(summary)
        (OUT_TEM1 / "g3a_verdict.txt").write_text(
            verdict
            + "\n\nleaderboard_position_only="
            + str(LEADERBOARD_MARKS)
            + "\n"
        )
        print("=== G3a summary ===", flush=True)
        print(summary.to_string(index=False), flush=True)
        print("=== G3a verdict ===", flush=True)
        print(verdict, flush=True)

    if args.task in ("g3b", "all"):
        res = g3b_auroc(OUT_KPC, n_boot=args.n_boot)
        out = OUT_KPC / "g3b_auroc_summary.csv"
        res.to_csv(out, index=False)
        digest = sha256_file(out)
        (OUT_KPC / "g3b_auroc_summary.sha256").write_text(f"{digest}  {out.name}\n")
        print("=== G3b AUROC ===", flush=True)
        print(res.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
