#!/usr/bin/env python3
"""Independently reconcile complete refit cells; never infer missing results."""

import argparse
import json

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

import exact_sequence_repair as repair


def verdict(delta):
    lo, hi = delta["ci95"]
    if lo is None or hi is None:
        return "not_evaluable"
    return "positive" if lo > 0 else "negative" if hi < 0 else "uncertain"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--phase", choices=["baseline", "route"], default="baseline")
    args = ap.parse_args()
    root = repair.ROOT
    rows = []
    repeat_checks = []
    for model, host in [("logreg", "m3"), ("xgb", "m3"), ("rf", "win4070")]:
        folder = root / ("remote_" + host) / "refits" / model / args.phase
        summaries = sorted(folder.glob("*/summary.json"))
        if len(summaries) != 45:
            raise ValueError(f"{model}/{args.phase} incomplete: {len(summaries)}/45")
        contract = json.loads((folder / "run_contract.json").read_text())
        for path, digest in contract["inputs"].items():
            p = repair.REPO / path
            if path.startswith(("scripts/", "experiments/", "docs/")):
                p = root / "executed_sources" / path
            if repair.sha256_file(p) != digest:
                raise ValueError(f"Executed input hash differs: {path}")
        seen = set()
        for summary in summaries:
            d = json.loads(summary.read_text())
            cell = d["cell"]
            key = tuple(cell[k] for k in ("split", "species", "drug"))
            if key in seen:
                raise ValueError("duplicate cell")
            seen.add(key)
            record = dict(**cell, model=model, host=host, phase=args.phase)
            loaded = {}
            for lane, value in d["lanes"].items():
                record[lane + "_status"] = value["status"]
                record[lane + "_n_train"] = value["n_train"]
                record[lane + "_n_test"] = value["n_test"]
                for arm, metrics in value.get("metrics", {}).items():
                    record[f"{lane}_{arm}_mean"] = metrics["mean"]
                    record[f"{lane}_{arm}_std"] = metrics["std"]
                if args.phase == "baseline":
                    delta = value.get("embedding_vs_presence")
                else:
                    route = next(
                        (r for r in value.get("routing_rows", []) if r["feature_set"] == "route"),
                        None,
                    )
                    delta = (
                        None
                        if route is None or route["status"] != "OK"
                        else dict(
                            delta=route["delta_route_vs_presence_point"],
                            ci95=[
                                route["delta_route_vs_presence_ci_lo"],
                                route["delta_route_vs_presence_ci_hi"],
                            ],
                        )
                    )
                if delta:
                    record[lane + "_delta"] = delta["delta"]
                    record[lane + "_ci_lo"], record[lane + "_ci_hi"] = delta["ci95"]
                    record[lane + "_verdict"] = verdict(delta)
                p = summary.parent / (lane + "_predictions.npz")
                if p.exists():
                    with np.load(p, allow_pickle=False) as z:
                        data = {k: z[k].copy() for k in z.files}
                    if len(set(data["genome_ids"])) != len(data["y"]):
                        raise ValueError("prediction IDs duplicated")
                    for arm, metrics in value["metrics"].items():
                        scores = data[arm]
                        if scores.shape != (3, len(data["y"])) or not np.isfinite(scores).all():
                            raise ValueError("invalid predictions/seeds")
                        if len(set(data["y"])) == 2:
                            aurocs = [roc_auc_score(data["y"], s) for s in scores]
                            record[f"{lane}_{arm}_ensemble_auroc"] = float(
                                roc_auc_score(data["y"], scores.mean(0))
                            )
                            if not np.allclose(aurocs, metrics["per_seed"], atol=1e-12, rtol=0):
                                raise ValueError("independent AUROC check failed")
                    loaded[lane] = data
                    if args.phase == "route":
                        baseline = (
                            folder.parent
                            / "baseline"
                            / summary.parent.name
                            / (lane + "_predictions.npz")
                        )
                        with np.load(baseline, allow_pickle=False) as reference:
                            if not np.array_equal(data["genome_ids"], reference["genome_ids"]):
                                raise ValueError("base-refit repeat IDs differ")
                            for arm in ("presence", "embedding"):
                                score_diff = float(np.max(np.abs(data[arm] - reference[arm])))
                                auc_diff = 0.0
                                if len(set(data["y"])) == 2:
                                    auc_diff = float(
                                        roc_auc_score(data["y"], data[arm].mean(0))
                                        - roc_auc_score(reference["y"], reference[arm].mean(0))
                                    )
                                if score_diff > 1e-12 or abs(auc_diff) > 1e-12:
                                    raise ValueError(
                                        "same-input base refit drift requires investigation"
                                    )
                                repeat_checks.append(
                                    dict(
                                        model=model,
                                        cell=key,
                                        lane=lane,
                                        arm=arm,
                                        max_score_difference=score_diff,
                                        ensemble_auroc_difference=auc_diff,
                                    )
                                )
            if set(loaded) == {"original", "repaired"}:
                a, b = loaded["original"], loaded["repaired"]
                ix = {g: i for i, g in enumerate(a["genome_ids"])}
                pos = np.array([ix[g] for g in b["genome_ids"]])
                if not np.array_equal(a["y"][pos], b["y"]):
                    raise ValueError("common test label mismatch")
                for arm, change in d["paired_repaired_minus_original_common_test"].items():
                    if change["delta"] is not None:
                        check = roc_auc_score(b["y"], b[arm].mean(0)) - roc_auc_score(
                            b["y"], a[arm][:, pos].mean(0)
                        )
                        if not np.isclose(check, change["delta"], atol=1e-12, rtol=0):
                            raise ValueError("paired delta mismatch")
                    record[arm + "_change_common_test"] = change["delta"]
                    record[arm + "_change_ci_lo"], record[arm + "_change_ci_hi"] = change["ci95"]
            rows.append(record)
    frame = pd.DataFrame(rows)
    frame.to_csv(root / (args.phase + "_comparison.csv"), index=False)
    summaries = []
    for (model, split), f in frame.groupby(["model", "split"]):
        valid = f[f.original_status.eq("OK") & f.repaired_status.eq("OK")]
        common_cols = [c for c in f if c.endswith("_change_common_test")]
        summaries.append(
            dict(
                model=model,
                split=split,
                n_cells=len(f),
                n_both_OK=len(valid),
                original_verdicts=f.get("original_verdict", pd.Series(dtype=str))
                .fillna("not_evaluable")
                .value_counts()
                .to_dict(),
                repaired_verdicts=f.get("repaired_verdict", pd.Series(dtype=str))
                .fillna("not_evaluable")
                .value_counts()
                .to_dict(),
                max_abs_auroc_change_common_test={c: float(f[c].abs().max()) for c in common_cols},
                delta_sign_flips=int(((valid.original_delta * valid.repaired_delta) < 0).sum())
                if len(valid)
                else 0,
            )
        )
    result = dict(
        phase=args.phase,
        n_cells=len(frame),
        n_per_model=45,
        all_executed_input_hashes_verified=True,
        independent_auroc_verified=True,
        same_machine_paired_comparison=True,
        source_snapshot="executed_sources",
        groups=summaries,
    )
    result["estimand_note"] = (
        "Seed AUROC mean/std are descriptive; delta and paired CI use AUROC of the three-seed mean-probability ensemble, matching the executed historical kernel. These are not interchangeable for stochastic models."
    )
    if args.phase == "route":
        result["same_input_repeat_checks"] = dict(
            n=len(repeat_checks),
            max_score_difference=max(r["max_score_difference"] for r in repeat_checks),
            max_abs_auroc_difference=max(
                abs(r["ensemble_auroc_difference"]) for r in repeat_checks
            ),
        )
        (root / "base_refit_repeat_audit.json").write_text(
            json.dumps(repeat_checks, indent=2) + "\n"
        )
    (root / (args.phase + "_reconciliation.json")).write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
