#!/usr/bin/env python3
"""Bind returned predictions to frozen test identities, labels and resampling groups."""
import argparse
import json
from pathlib import Path

import numpy as np

import exact_sequence_repair as repair


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--phase", choices=("baseline", "route"), required=True)
    args = ap.parse_args()
    root = repair.REPO / "results/date_sequence_repair_20261109_v2"
    m16 = repair.load_script("16_kmer_baseline.py")
    m15 = m16.split_module()
    label_paths = dict(original=repair.LABELS, repaired=root / "labels_genome_drug.csv")
    labels = {k: m15.load_labels(p)[0] for k, p in label_paths.items()}
    splits, rows = {}, []
    for model in ("logreg", "rf", "xgb"):
        files = sorted((root / "remote_m3/refits" / model / args.phase).glob("*/summary.json"))
        if len(files) != 55:
            raise ValueError(f"incomplete {model}: {len(files)}")
        for path in files:
            result = json.loads(path.read_text())
            cell = result["cell"]
            for lane in ("original", "repaired"):
                sp_path = repair.REPO / cell["base" if lane == "original" else "repaired"]
                key = (lane, str(sp_path))
                if key not in splits:
                    splits[key] = m16.verified_split(sp_path, labels[lane],
                        repair.sha256_file(label_paths[lane]), allow_legacy_date=lane == "original")[0]
                sp, lab = splits[key], labels[lane]
                mask = (lab.species.eq(cell["species"]) & lab.drug.eq(cell["drug"])).to_numpy()
                train, test = [sp[k][mask[sp[k]]] for k in ("train_idx", "test_idx")]
                observed = result["lanes"][lane]
                expected = dict(n_train=len(train), n_test=len(test),
                                n_train_R=int(lab.iloc[train].sir.eq("R").sum()),
                                n_test_R=int(lab.iloc[test].sir.eq("R").sum()),
                                n_test_S=int(lab.iloc[test].sir.eq("S").sum()))
                if any(observed[k] != v for k, v in expected.items()):
                    raise ValueError("counts differ from frozen split")
                pred = path.parent / (lane + "_predictions.npz")
                if not pred.exists():
                    if observed["status"] != "UNAVAILABLE_CLASS_COUNTS":
                        raise ValueError("unexpected missing predictions")
                    continue
                with np.load(pred, allow_pickle=False) as z:
                    expected_arrays = dict(genome_ids=lab.iloc[test].genome_id.to_numpy(),
                                           y=lab.iloc[test].sir.eq("R").to_numpy(dtype=int),
                                           group_ids=sp["group_ids"][test])
                    for k, v in expected_arrays.items():
                        if not np.array_equal(z[k], v):
                            raise ValueError(f"frozen test {k} differs")
                rows.append(dict(model=model, lane=lane, split=cell["split"],
                                 species=cell["species"], drug=cell["drug"], n_test=len(test),
                                 predictions_sha256=repair.sha256_file(pred),
                                 split_sha256=repair.sha256_file(sp_path)))
    out = root / (args.phase + "_test_identity_audit.json")
    out.write_text(json.dumps(dict(phase=args.phase, n_model_cells=165,
                   n_prediction_files_checked=len(rows),
                   all_test_ids_labels_groups_and_counts_match=True, rows=rows,
                   auditor_sha256=repair.sha256_file(Path(__file__))), indent=2) + "\n")
    print(f"{args.phase}: 165 cells, {len(rows)} prediction files match frozen test identities")


if __name__ == "__main__":
    main()
