"""Local-only evidence inventory and descriptive metrics on frozen LoRA predictions.

No fitting, threshold selection, inference on remote machines or changes to old artifacts.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import platform

REPO = Path(__file__).resolve().parents[1]
INDEX = REPO / "docs/current_claim_artifact_index_2026-11-09.json"
ROOTS = {
    "random": "results/g4_repaired_statistics_20261112_v3",
    "family": "results/g4_family_statistics_20261113",
    "time": "results/g4_time_statistics_20261113",
}
SUPPORT_ROOTS = {
    "HAI_seq_sequence_screen_20261115": "results/haiseq_sequence_screen_20261115",
    "CUH_BSAC_residual65_screen_20261115": "results/cuh_bsac_sequence_screen_20261115",
}


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def dump(path, value):
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n")


def index_audit(index):
    records, cache = [], {}
    for entry in index["entries"]:
        bindings = [("primary", entry["artifact"], entry["artifact_sha256"])]
        bindings += [("supporting", p, s) for p, s in entry.get("supporting_artifacts", {}).items()]
        for kind, name, expected in bindings:
            declared_name = name
            if kind == "supporting" and Path(name).parts[0] not in (
                    "results", "scripts", "experiments", "tests", "docs", "figures", "data"):
                base = Path(SUPPORT_ROOTS.get(entry["id"], str(Path(entry["artifact"]).parent)))
                name = str(base / name)
            path = REPO / name
            if name not in cache:
                cache[name] = sha(path) if path.is_file() else None
            actual = cache[name]
            records.append({"claim": entry["id"], "state": entry["state"], "kind": kind,
                            "path": name, "declared_path": declared_name,
                            "expected_sha256": expected, "actual_sha256": actual,
                            "status": "MISSING" if actual is None else
                            "MATCH" if actual == expected else "CHANGED"})
    return records


def point_metrics(y, probability):
    import numpy as np
    from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score
    y, probability = np.asarray(y), np.asarray(probability, dtype=float)
    if not len(y) or not np.isin(y, [0, 1]).all():
        raise ValueError("empty or non-binary labels")
    if not np.isfinite(probability).all() or ((probability < 0) | (probability > 1)).any():
        raise ValueError("invalid probabilities")
    # Fixed ten equal-width bins, [0,.1), ... [.9,1]. Never fitted on test labels.
    bins = np.minimum((probability * 10).astype(int), 9)
    ece = sum(float(np.mean(bins == b)) *
              abs(float(probability[bins == b].mean()) - float(y[bins == b].mean()))
              for b in range(10) if (bins == b).any())
    both = len(np.unique(y)) == 2
    return {"n": len(y), "n_R": int(y.sum()), "n_S": int(len(y) - y.sum()),
            "prevalence": float(y.mean()), "two_classes": both,
            "auroc": float(roc_auc_score(y, probability)) if both else None,
            "average_precision": float(average_precision_score(y, probability)) if both else None,
            "brier": float(brier_score_loss(y, probability)), "ece10": float(ece)}


def lora_metrics():
    import pandas as pd
    rows, cells, inputs, comparisons = [], [], {}, 0
    for fold, root in ROOTS.items():
        root = REPO / root
        receipt_path = root / "receipt.json"
        receipt = json.loads(receipt_path.read_text())
        inputs[str(receipt_path.relative_to(REPO))] = sha(receipt_path)
        for name, expected in receipt["files_sha256"].items():
            path = root / name
            if not path.is_file() or sha(path) != expected:
                raise ValueError(f"receipt member changed: {path}")
        table_path = root / "paired_delta_all_models.csv"
        table = pd.read_csv(table_path, float_precision="round_trip")
        for row in table.to_dict("records"):
            cells.append({"fold": fold, "species": row["species"], "drug": row["drug"],
                          "model": row["model"], "status": row.get("status", "OK"),
                          "n_test": int(row["n_test"])})
        for path in sorted(root.glob("*_paired_predictions.csv")):
            f = pd.read_csv(path, dtype={"genome_id": str, "group_id": str},
                            float_precision="round_trip")
            if f["genome_id"].isna().any() or f["genome_id"].duplicated().any():
                raise ValueError(f"missing/duplicate identity: {path}")
            stem = path.name.removesuffix("_paired_predictions.csv")
            match = table[table.apply(lambda r:
                f"{r['species'].lower().replace(' ', '-')}_{r['drug'].replace('/', '-')}_"
                f"{r['model']}" == stem, axis=1)]
            if len(match) != 1:
                raise ValueError(f"cannot bind prediction to canonical comparison: {path}")
            source = match.iloc[0]
            if len(f) != int(source["n_test"]):
                raise ValueError(f"population size changed: {path}")
            comparisons += 1
            inputs[str(path.relative_to(REPO))] = sha(path)
            for arm, prefix, ensemble in [("ft01_lora", "ft", "s_ft"),
                                           ("presence", "presence", "s_presence")]:
                for seed, column in [("ensemble", ensemble)] + [
                        (str(s), f"{prefix}_s{s}") for s in (42, 43, 44)]:
                    metrics = point_metrics(f.y_true, f[column])
                    if seed == "ensemble" and metrics["two_classes"]:
                        target = float(source["auroc_ft" if arm == "ft01_lora"
                                              else "auroc_presence"])
                        if abs(metrics["auroc"] - target) > 1e-12:
                            raise ValueError(f"AUROC does not reproduce: {path} {arm}")
                    rows.append({"fold": fold, "species": source["species"],
                                 "drug": source["drug"], "comparator": source["model"],
                                 "arm": arm, "seed": seed, **metrics,
                                 "prediction_file": str(path.relative_to(REPO))})
    return rows, cells, inputs, comparisons


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    index = json.loads(INDEX.read_text())
    audit = index_audit(index)
    dump(args.out / "claim_bindings.json", audit)
    mismatches = [r for r in audit if r["status"] != "MATCH"]
    # Do not hide old source drift or re-sign the index. Metric receipts are checked independently.
    rows, cells, inputs, comparisons = lora_metrics()
    with (args.out / "lora_descriptive_metrics.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    dump(args.out / "lora_comparison_inventory.json", cells)
    import pandas
    import sklearn
    summary = {"scope": "LOCAL_INDEX_BINDINGS_AND_FROZEN_LORA_POINT_METRICS",
               "index_entries": len(index["entries"]), "binding_checks": len(audit),
               "unique_bound_paths": len({r["path"] for r in audit}),
               "primary_matches": sum(r["kind"] == "primary" and r["status"] == "MATCH"
                                      for r in audit),
               "binding_mismatches": mismatches, "paired_prediction_files": comparisons,
               "metric_rows": len(rows), "ensemble_auroc_verified_atol": 1e-12,
               "semantic_review_complete": False, "all_g4_complete": False,
               "independent_validation_passed": False,
               "limits": ["Point estimates only; no new CI, TOST or significance claims",
                          "Average precision is non-interpolated AP, not trapezoidal PR area",
                          "ECE uses ten fixed equal-width bins; no calibration was fitted",
                          "Single-class AUROC and AP withheld; Brier/ECE descriptive only",
                          "Each pLM score appears for multiple matched comparators; not new runs",
                          "No new MCC/clinical threshold or top-k rule was selected",
                          "Coverage restricted to stored predictions, not all intake genomes",
                          "Receipt hashes bind bytes, not clinical validity or full provenance"]}
    dump(args.out / "summary.json", summary)
    dump(args.out / "provenance.json", {
        "script_sha256": sha(__file__), "index_sha256": sha(INDEX), "inputs": inputs,
        "python": platform.python_version(), "pandas": pandas.__version__,
        "sklearn": sklearn.__version__,
        "outputs": {p.name: sha(p) for p in args.out.iterdir() if p.is_file()}})
    print(json.dumps({k: v for k, v in summary.items() if k not in ("limits", "binding_mismatches")}))
    print("binding mismatches:", len(mismatches))


if __name__ == "__main__":
    main()
