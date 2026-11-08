#!/usr/bin/env python3
"""Post-hoc common-cohort and fixed-threshold relatedness sensitivity, no fitting."""

import argparse
from collections import Counter
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys

REPO = Path(__file__).resolve().parents[1]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def cluster(args):
    args.out.mkdir(parents=True, exist_ok=False)
    if sha(args.sketch) != "7c538d4febe719e4343da8cc812840cd5cd1ee79f48c215232fe906bfd6a4953":
        raise ValueError("external sketch differs")
    with args.screen.open() as f:
        records = list(csv.DictReader(f))
    ids = {r["sample_alias"]: r["genome_id"] for r in records}
    if len(ids) != 762:
        raise ValueError("external inventory incomplete")
    parents = {k: k for k in ids}
    def root(k):
        while parents[k] != k:
            parents[k] = parents[parents[k]]
            k = parents[k]
        return k
    cmd = [str(args.mash), "dist", "-p", "4", str(args.sketch), str(args.sketch)]
    seen, count, edges = set(), 0, 0
    with (args.out / "mash.log").open("w") as log, (args.out / "near_edges.tsv").open("w") as output:
        output.write("a\tb\tdistance\tpvalue\tshared\n")
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=log, text=True)
        for line in proc.stdout:
            a, b, distance, pvalue, shared = line.rstrip().split("\t")
            a, b = Path(a).stem, Path(b).stem
            if a not in ids or b not in ids or (a, b) in seen:
                proc.kill()
                raise ValueError("unknown/duplicate comparison")
            seen.add((a, b))
            count += 1
            if a < b and float(distance) <= .01 and float(pvalue) <= 1e-5:
                pa, pb = root(a), root(b)
                parents[max(pa, pb)] = min(pa, pb)
                output.write(f"{ids[a]}\t{ids[b]}\t{distance}\t{pvalue}\t{shared}\n")
                edges += 1
        if proc.wait() or count != 762 * 762:
            raise ValueError("incomplete all-pairs")
    with (args.out / "components.csv").open("w") as f:
        w = csv.writer(f)
        w.writerow(["genome_id", "component_id"])
        w.writerows((ids[k], ids[root(k)]) for k in sorted(ids))
    sizes = Counter(root(k) for k in ids)
    result = dict(n_inputs=762, n_pairs=count, n_undirected_edges=edges,
                  n_components=len(sizes), component_sizes=sorted(sizes.values(), reverse=True),
                  command=cmd, sketch_sha256=sha(args.sketch), screen_sha256=sha(args.screen),
                  components_sha256=sha(args.out / "components.csv"),
                  mash_version=subprocess.check_output([str(args.mash), "--version"], text=True).strip(),
                  interpretation="fixed Mash near-relative connected components, not patient IDs or ANI")
    (args.out / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result))


def analyze(args):
    import numpy as np
    import pandas as pd
    from sklearn.metrics import roc_auc_score

    args.out.mkdir(parents=True, exist_ok=False)
    source = REPO / "scripts/16_kmer_baseline.py"
    sys.path.insert(0, str(source.parent))
    spec = importlib.util.spec_from_file_location("sensitivity_metrics", source)
    metrics = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(metrics)
    old_path = REPO / "results/external_search_20261108/pilot/predictions.csv"
    new_path = REPO / "results/external_samecaller_20261108/pilot/predictions.csv"
    old, new = (pd.read_csv(p) for p in (old_path, new_path))
    groups = pd.read_csv(args.components)
    if groups.genome_id.duplicated().any() or set(groups.genome_id) != set(new.genome_id):
        raise ValueError("component/input mismatch")
    cols = ["risk_score", "presence_score", "embedding_score"]
    old = old.merge(groups, validate="one_to_one")
    new = new.merge(groups, validate="one_to_one")
    for frame in (old, new):
        if len(frame) != 762 or frame.genome_id.duplicated().any():
            raise ValueError("prediction ledger incomplete")
    all_join = old.merge(new, on="genome_id", suffixes=("_old", "_new"), validate="one_to_one")
    if not (all_join.y_old.fillna(-1) == all_join.y_new.fillna(-1)).all():
        raise ValueError("labels changed")
    valid_old = set(old.loc[old.prediction_usable & old[["y"] + cols].notna().all(axis=1), "genome_id"])
    valid_new = set(new.loc[new.prediction_usable & new[["y"] + cols].notna().all(axis=1), "genome_id"])
    common = all_join[all_join.genome_id.isin(valid_old & valid_new)].sort_values("genome_id")
    common.to_csv(args.out / "common_predictions.csv", index=False)
    selected = new[new.genome_id.isin(valid_new)].sort_values("genome_id")
    results = []
    def compare(name, frame, ycol, ac, bc, groupcol):
        y = frame[ycol].to_numpy(dtype=int)
        a, b = frame[ac].to_numpy(), frame[bc].to_numpy()
        gs = frame[groupcol].to_numpy()
        record = dict(comparison=name, unit=groupcol, n=len(y), n_R=int(y.sum()),
                      n_S=int((y == 0).sum()), n_groups=len(set(gs)),
                      auroc_a=roc_auc_score(y, a), auroc_b=roc_auc_score(y, b))
        if len(set(gs)) < 2:
            record.update(status="INSUFFICIENT_GROUPS", delta=record["auroc_a"]-record["auroc_b"])
        else:
            info = {}
            delta, lo, hi = metrics.paired_bootstrap_delta(y, a, b, n_boot=10000, seed=42, groups=gs, info=info)
            record.update(status="OK" if np.isfinite(lo) and np.isfinite(hi) else "UNAVAILABLE_CI",
                          delta=delta, ci95=[lo, hi], **info)
        results.append(record)
    for unit in ("genome_id", "component_id"):
        compare("samecaller_route_vs_presence", selected, "y", "risk_score", "presence_score", unit)
        compare("samecaller_embedding_vs_presence", selected, "y", "embedding_score", "presence_score", unit)
    for unit in ("genome_id", "component_id_old"):
        for version in ("old", "new"):
            compare("common_" + version + "_route_vs_presence", common, "y_old",
                    "risk_score_" + version, "presence_score_" + version, unit)
        for arm in cols:
            compare("common_new_minus_old_" + arm, common, "y_old", arm + "_new", arm + "_old", unit)
    summary = dict(n_old_usable=len(valid_old), n_new_usable=len(valid_new),
                   n_common=len(common), n_old_only=len(valid_old-valid_new), n_new_only=len(valid_new-valid_old),
                   comparisons=results, independent_validation_passed=False,
                   note="Known-cohort post-hoc sensitivity; fixed predictions, no causal separation of caller/database effects.",
                   inputs={str(p.resolve()): sha(p) for p in (source, old_path, new_path, args.components,
                       Path(__file__), REPO / "docs/external_completion_protocol_2026-11-09.md")})
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("command", choices=("cluster", "analyze"))
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--sketch", type=Path)
    ap.add_argument("--screen", type=Path)
    ap.add_argument("--mash", type=Path)
    ap.add_argument("--components", type=Path)
    args = ap.parse_args()
    (cluster if args.command == "cluster" else analyze)(args)


if __name__ == "__main__":
    main()
