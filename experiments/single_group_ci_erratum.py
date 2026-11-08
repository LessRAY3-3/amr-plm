#!/usr/bin/env python3
"""Withdraw non-estimable one-cluster intervals without changing fits or point estimates."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

import exact_sequence_repair as repair


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=repair.REPO /
                    "results/single_group_ci_erratum_20261109_v2")
    root = ap.parse_args().out
    root.mkdir(exist_ok=False)
    labels = pd.read_csv(repair.LABELS, dtype=str, keep_default_na=False)
    pairs = [
        ("results/genome_ani99_grouped_time/paired_delta_vs_presence.csv",
         "data/processed/splits_genome_ani99_grouped_time/genome_ani99_grouped.npz"),
        ("results/dedup95_time/purged_paired_delta_vs_presence.csv",
         "data/processed/splits_dedup95_purged_time/dedup95_purged.npz"),
        ("results/dedup95_time/purged_presence_metrics.csv",
         "data/processed/splits_dedup95_purged_time/dedup95_purged.npz"),
        ("results/dedup95_time/purged_embedding_metrics.csv",
         "data/processed/splits_dedup95_purged_time/dedup95_purged.npz"),
    ]
    m16 = repair.load_script("16_kmer_baseline.py")
    report = []
    for source, split_path in pairs:
        path = repair.REPO / source
        sp, _ = m16.verified_split(repair.REPO / split_path, labels,
                                  repair.sha256_file(repair.LABELS),
                                  allow_legacy_exact=True, allow_legacy_date=True)
        frame = labels.iloc[sp["test_idx"]].copy()
        frame["group"] = sp["group_ids"][sp["test_idx"]]
        counts = frame.groupby(["species", "drug"]).group.nunique()
        old = pd.read_csv(path)
        new = old.copy()
        new["verified_test_group_count"] = [int(counts.get((r.species, r.drug), 0))
                                            for r in old.itertuples()]
        affected = new.verified_test_group_count.lt(2)
        cis = [c for c in old if c.endswith(("ci_lo", "ci_hi"))]
        changed = affected & old[cis].notna().any(axis=1)
        new.loc[affected, cis] = np.nan
        new["inference_status"] = np.where(affected, "INSUFFICIENT_RESAMPLING_UNITS",
                                           "SOURCE_INTERVAL_UNCHANGED")
        new["ci_effective_replicates_override"] = np.where(affected, "0", "unchanged")
        untouched = [c for c in old if c not in cis]
        if not old[untouched].equals(new[untouched]):
            raise ValueError("point estimates or fitting status changed")
        output = root / (path.parent.name + "__" + path.name)
        new.to_csv(output, index=False)
        item = dict(source=source, source_sha256=repair.sha256_file(path), split=split_path,
                    split_sha256=repair.sha256_file(repair.REPO / split_path),
                    output=str(output.relative_to(repair.REPO)), output_sha256=repair.sha256_file(output),
                    n_rows=len(old), n_rows_with_finite_intervals_withdrawn=int(changed.sum()),
                    withdrawn=old.loc[changed].replace({np.nan: None}).to_dict("records"))
        if "delta_auroc" in old:
            def tabulate(f):
                return {m: dict(positive=int((g.delta_ci_lo > 0).sum()),
                                negative=int((g.delta_ci_hi < 0).sum()),
                                uncertain=int(((g.delta_ci_lo <= 0) & (g.delta_ci_hi >= 0)).sum()),
                                unestimable=int(g.delta_ci_lo.isna().sum()))
                        for m, g in f[f.status.eq("OK")].groupby("model")}
            item.update(before=tabulate(old), after=tabulate(new))
        report.append(item)
    reference = repair.REPO / "results/embed_baseline/paired_delta_vs_presence_time.csv"
    grouped = pd.read_csv(root / "genome_ani99_grouped_time__paired_delta_vs_presence.csv")
    genome = pd.read_csv(reference)
    keys = ["species", "drug", "model"]
    compared = genome[genome.status.eq("OK")].merge(
        grouped[grouped.status.eq("OK")], on=keys, suffixes=("_genome", "_cluster"),
        validate="one_to_one")
    ci_columns = [f"delta_ci_{bound}_{unit}" for bound in ("lo", "hi")
                  for unit in ("genome", "cluster")]
    compared = compared[np.isfinite(compared[ci_columns]).all(axis=1)].copy()
    def verdict(lo, hi):
        return np.where(lo > 0, "positive", np.where(hi < 0, "negative", "uncertain"))
    for unit in ("genome", "cluster"):
        compared[f"{unit}_verdict"] = verdict(compared[f"delta_ci_lo_{unit}"],
                                             compared[f"delta_ci_hi_{unit}"])
    changed = compared[compared.genome_verdict.ne(compared.cluster_verdict)]
    comparison = dict(reference=str(reference.relative_to(repair.REPO)),
                      reference_sha256=repair.sha256_file(reference),
                      n_eligible_comparisons=len(compared),
                      n_changed_interval_classes=len(changed),
                      rows=changed[keys + ["genome_verdict", "cluster_verdict"]].to_dict("records"),
                      six_single_group_rows_excluded_from_interval_comparison=True)
    comparison_path = root / "remaining_interval_comparison.json"
    comparison_path.write_text(json.dumps(comparison, indent=2) + "\n")
    (root / "summary.json").write_text(json.dumps(dict(
        correction="one resampling group cannot identify a population bootstrap interval",
        refitted=False, point_estimates_unchanged=True,
        labels_sha256=repair.sha256_file(repair.LABELS),
        code_sha256=repair.sha256_file(Path(__file__)), sources=report,
        interval_comparison_sha256=repair.sha256_file(comparison_path)), indent=2) + "\n")
    print(json.dumps([{k: v for k, v in r.items() if k != "withdrawn"} for r in report], indent=2))


if __name__ == "__main__":
    main()
