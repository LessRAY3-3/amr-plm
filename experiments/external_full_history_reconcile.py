#!/usr/bin/env python3
"""Reconcile expanded historical exclusions against fixed Liverpool predictions."""
import argparse
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

from external_overlap_screen import sha

REPO = Path(__file__).resolve().parents[1]


def validate_expansion(old, new, expected=762):
    for frame in (old, new):
        if len(frame) != expected or frame.genome_id.duplicated().any():
            raise ValueError("incomplete or duplicate screening ledger")
    if set(old.genome_id) != set(new.genome_id):
        raise ValueError("screen identity mismatch")
    joined = old.merge(new, on="genome_id", suffixes=("_old", "_new"), validate="one_to_one")
    for col in ("near_historical_count", "nearest_mash_distance"):
        for suffix in ("_old", "_new"):
            values = pd.to_numeric(joined[col + suffix], errors="raise")
            if not np.isfinite(values).all() or (values < 0).any():
                raise ValueError("invalid screening numeric value")
            joined[col + suffix] = values
    if (joined.near_historical_count_new < joined.near_historical_count_old).any():
        raise ValueError("expanded panel lost near matches")
    if (joined.nearest_mash_distance_new > joined.nearest_mash_distance_old + 1e-12).any():
        raise ValueError("expanded panel increased nearest distance")
    for row in joined.itertuples():
        old_matches = set(filter(None, row.exact_historical_matches_old.split(";")))
        new_matches = set(filter(None, row.exact_historical_matches_new.split(";")))
        if not old_matches <= new_matches:
            raise ValueError("expanded panel lost exact matches")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--screen", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    old_path = REPO / "results/external_sequence_recovery_20261108/sequence_reports/overlap_screen/sample_screen.csv"
    predictions = REPO / "results/external_samecaller_20261108/pilot/predictions.csv"
    components = REPO / "results/external_followup_20261109/liverpool_components_20261109/components.csv"
    summary_path = args.screen.parent / "summary.json"
    receipt = json.loads(summary_path.read_text())
    if (receipt["n_historical"] != 22866 or receipt["n_external"] != 762
            or receipt["n_pairs"] != 17423892 or receipt["screen_sha256"] != sha(args.screen)
            or receipt["near_distance_max"] != .01 or receipt["near_pvalue_max"] != 1e-5):
        raise ValueError("full historical screening receipt differs")
    old, screen, pred, groups = (pd.read_csv(p, keep_default_na=False)
                                for p in (old_path, args.screen, predictions, components))
    validate_expansion(old, screen)
    for frame in (pred, groups):
        if (len(frame) != 762 or frame.genome_id.duplicated().any()
                or set(frame.genome_id) != set(screen.genome_id)):
            raise ValueError("prediction/component inventory mismatch")
    if not pred.prediction_usable.astype(str).str.lower().isin(["true", "false"]).all():
        raise ValueError("invalid prediction usability flag")
    pred["prediction_usable"] = pred.prediction_usable.astype(str).str.lower().eq("true")
    cols = ["risk_score", "presence_score", "embedding_score"]
    for col in ["y"] + cols:
        pred[col] = pd.to_numeric(pred[col].replace("", np.nan), errors="raise")
    if not pred.y.dropna().isin([0, 1]).all():
        raise ValueError("nonbinary outcome")
    joined = pred.merge(screen, on="genome_id", validate="one_to_one").merge(groups, validate="one_to_one")
    joined["strict_sequence_eligible"] = joined.near_historical_count.eq(0) & joined.exact_historical_matches.eq("")
    joined["common_score_eligible"] = joined.prediction_usable & np.isfinite(joined[["y"] + cols]).all(axis=1)
    selected = joined[joined.strict_sequence_eligible & joined.common_score_eligible].sort_values("genome_id")
    source = REPO / "scripts/16_kmer_baseline.py"
    sys.path.insert(0, str(source.parent))
    spec = importlib.util.spec_from_file_location("full_history_metrics", source)
    metrics = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(metrics)
    comparisons = []
    for arm in ("risk_score", "embedding_score"):
        for unit in ("genome_id", "component_id"):
            y = selected.y.to_numpy(dtype=int)
            result = dict(arm=arm, reference="presence_score", unit=unit, n=len(y),
                          n_R=int(y.sum()), n_S=int((y == 0).sum()), n_groups=selected[unit].nunique())
            if len(set(y)) < 2:
                result.update(status="UNAVAILABLE_CLASS_COUNTS")
            else:
                a, b = selected[arm].to_numpy(), selected.presence_score.to_numpy()
                info = {}
                delta, lo, hi = metrics.paired_bootstrap_delta(
                    y, a, b, groups=selected[unit].to_numpy(), n_boot=10000, seed=42, info=info)
                result.update(auroc_arm=float(roc_auc_score(y, a)), auroc_presence=float(roc_auc_score(y, b)),
                              delta=float(delta), ci95=[float(x) if np.isfinite(x) else None for x in (lo, hi)],
                              **info)
                result["status"] = "OK" if np.isfinite(lo) and np.isfinite(hi) else "UNAVAILABLE_CI"
            comparisons.append(result)
    args.out.mkdir(parents=True, exist_ok=False)
    joined.to_csv(args.out / "all_input_ledger.csv", index=False)
    selected.to_csv(args.out / "strict_predictions.csv", index=False)
    seq = joined[joined.strict_sequence_eligible]
    summary = dict(n_inputs=762, n_historical=22866, n_pairs=receipt["n_pairs"],
                   n_exact=int(joined.exact_historical_matches.ne("").sum()),
                   n_near=int(joined.near_historical_count.gt(0).sum()),
                   n_strict_sequence_eligible=len(seq), n_strict_RS=int(seq.y.notna().sum()),
                   n_strict_RS_refused=int((seq.y.notna() & ~seq.prediction_usable).sum()),
                   n_strict_scored=len(selected), comparisons=comparisons,
                   independent_validation_passed=False, all_historical_versions_covered=False,
                   interpretation="Post-hoc fixed-prediction sensitivity; not independent validation",
                   input_sha256={str(p): sha(p) for p in (old_path, args.screen, summary_path,
                       predictions, components, source, Path(__file__),
                       REPO / "docs/liverpool_full_history_reconciliation_protocol_2026-11-09.md")})
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    print(json.dumps(summary, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
