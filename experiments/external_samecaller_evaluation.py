#!/usr/bin/env python3
"""Same-caller sensitivity with the already frozen Liverpool pilot model.

No retraining or threshold selection; requires complete calling and sequence
screen receipts. This previously evaluated cohort is not a fresh blind test.
"""
import argparse
import json
from pathlib import Path
import shutil

import numpy as np
import pandas as pd

import external_annotation_pilot as pilot


def prepare(args):
    out = args.root / "pilot"
    if out.exists():
        raise ValueError("refuse to overwrite same-caller preparation")
    completion = json.loads((args.calling / "complete.json").read_text())
    if completion["n_crc_verified"] != 762 or completion["n_call_finished"] != 762:
        raise ValueError("calling incomplete")
    records = json.loads((args.calling / "calling_results.json").read_text())
    if len(records) != 762 or len({r["genome_id"] for r in records}) != 762:
        raise ValueError("calling reconciliation failed")
    provenance = json.loads((args.calling / "calling_provenance.json").read_text())
    if provenance["amrfinder_version"] != "4.2.7" or "2026-08-07.1" not in provenance["database_version_output"]:
        raise ValueError("calling versions differ")
    old = args.original / "pilot"
    frozen = json.loads((old / "model_freeze.json").read_text())
    if pilot.sha(old / "bundle/manifest.json") != frozen["manifest_sha256"]:
        raise ValueError("frozen pilot model changed")
    screen = pd.read_csv(args.screen, keep_default_na=False)
    if len(screen) != 762 or screen.genome_id.duplicated().any():
        raise ValueError("sequence screen incomplete")
    converter = pilot.load("05_amrfinder_call.py")
    variants, failed = [], []
    input_files = [args.calling / "complete.json", args.calling / "calling_provenance.json",
                   args.calling / "calling_results.json", args.screen,
                   old / "model_freeze.json", old / "bundle/manifest.json", Path(__file__),
                   pilot.REPO / "docs/external_sequence_followup_protocol_2026-11-08.md"]
    resume = args.calling / "calling_provenance_resume.json"
    if resume.exists():
        resumed = json.loads(resume.read_text())
        for key in ("manifest_sha256", "archive_identity", "amrfinder_sha256", "database_files"):
            if resumed[key] != provenance[key]:
                raise ValueError("calling resume changed inputs/tool/database")
        input_files.append(resume)
    for row in records:
        if row["status"] != "OK":
            failed.append(row["genome_id"])
            continue
        report = args.calling / "amrfinder" / (row["sample_alias"] + ".tsv")
        if pilot.sha(report) != row["report_sha256"]:
            raise ValueError("calling report hash differs")
        input_files.append(report)
        variants.extend(converter.load_variant_rows(report, row["genome_id"], pilot.SPECIES))
    out.mkdir(parents=True)
    v = pd.DataFrame(variants).astype(str)
    inv = pilot.load("14_build_labels.py").gene_inventory(v)
    inv.to_csv(out / "inventory.csv", index=False)
    v.to_csv(out / "variants.csv", index=False)
    for name in ("manifest.csv", "outcomes.csv", "base_contract.npz", "model_freeze.json"):
        shutil.copyfile(old / name, out / name)
    shutil.copytree(old / "bundle", out / "bundle")
    with np.load(out / "base_contract.npz", allow_pickle=False) as z:
        contract = z["embedding_contract"]
    with np.load(args.original / "compute/esmc600m_verified_rebuild.npz", allow_pickle=False) as z:
        lookup = dict(zip(z["ids"].astype(str), z["embedding"], strict=True))
    input_files.append(args.original / "compute/esmc600m_verified_rebuild.npz")
    pairs = pilot.load("17b_embed_alleles.py").protein_allele_rows(v)
    groups = pairs.groupby("genome_id").allele_id.agg(list).to_dict()
    manifest = pd.read_csv(out / "manifest.csv", keep_default_na=False)
    if set(manifest.genome_id) != set(screen.genome_id):
        raise ValueError("sequence screen/manifest IDs differ")
    dim = len(next(iter(lookup.values())))
    gids, vectors, gaps = [], [], []
    for g in manifest.genome_id:
        vec, missing = pilot.full_pool(groups.get(g, []), lookup, dim)
        if g in failed:
            vec = None
        gaps.append(dict(genome_id=g, missing_alleles=";".join(missing),
                         calling_failed=g in failed, embedding_available=vec is not None))
        if vec is not None:
            gids.append(g)
            vectors.append(vec)
    np.savez(out / "external_contract.npz", genome_ids=np.array(gids, dtype=str),
             features=np.stack(vectors), embedding_contract=contract)
    pd.DataFrame(gaps).to_csv(out / "embedding_coverage.csv", index=False)
    old_inv = pd.read_csv(old / "inventory.csv", dtype=str, keep_default_na=False)
    def calls(frame):
        eligible = frame[frame.feature_eligible.astype(str).str.lower().eq("true")]
        return {g: set(zip(x.call_kind, x.gene_symbol, strict=True)) for g,x in eligible.groupby("genome_id")}
    before, after = calls(old_inv), calls(inv)
    changes = [dict(genome_id=g, added=";".join(":".join(x) for x in sorted(after.get(g,set())-before.get(g,set()))),
                    removed=";".join(":".join(x) for x in sorted(before.get(g,set())-after.get(g,set())))) for g in manifest.genome_id]
    pd.DataFrame(changes).to_csv(out / "calling_changes.csv", index=False)
    pilot.write_json(out / "pre_fit_freeze.json", dict(
        note="Compatibility filename only; no fitting is performed, original model SHA is pinned.",
        independent_validation_passed=False,
        inputs={str(p.resolve()):pilot.sha(p) for p in input_files},
        prepared={str(p.resolve()):pilot.sha(p) for p in out.iterdir() if p.is_file()},
        n_inputs=762, n_call_failed=len(failed), n_embedding_available=len(gids),
        n_genomes_changed_calls=sum(bool(r["added"] or r["removed"]) for r in changes)))
    print("PREPARED", len(gids), "embeddings; calling failures", len(failed))


def evaluate(args):
    pilot.evaluate(args.root)
    from sklearn.metrics import roc_auc_score
    out = args.root / "pilot"
    s = pd.read_csv(out / "predictions.csv", keep_default_na=False)
    for c in ("y", "risk_score", "presence_score", "embedding_score"):
        s[c] = pd.to_numeric(s[c], errors="coerce")
    screen = pd.read_csv(args.screen, keep_default_na=False)
    s = s.merge(screen[["genome_id", "near_historical_count", "exact_historical_matches"]], validate="one_to_one")
    t = pd.read_csv(out / "trace.csv")
    m16 = pilot.load("16_kmer_baseline.py")
    comparisons = {}
    # Conservative near-relative removal is a sensitivity result, not a new primary endpoint.
    for name, col in (("route_vs_presence", "risk_score"), ("embedding_vs_presence", "embedding_score")):
        selected = s[(s.near_historical_count.eq(0)) & s.exact_historical_matches.eq("")
                     & s.prediction_usable & s.y.notna() & s[col].notna() & s.presence_score.notna()].sort_values("genome_id")
        selected.to_csv(out / ("near_excluded_"+name+".csv"), index=False)
        y = selected.y.to_numpy(dtype=int)
        result = dict(n=len(y), n_R=int(y.sum()), n_S=int((y==0).sum()))
        if len(set(y)) < 2:
            result["status"] = "UNAVAILABLE_CLASS_COUNTS"
        else:
            per_seed = []
            for seed in pilot.SEEDS:
                trace = t[t.seed.eq(seed)].set_index("genome_id").loc[selected.genome_id]
                per_seed.append(dict(seed=seed, arm_auroc=roc_auc_score(y,trace[col]),
                                     presence_auroc=roc_auc_score(y,trace.presence_score)))
            info = {}
            d,lo,hi = m16.paired_bootstrap_delta(y,selected[col].to_numpy(),selected.presence_score.to_numpy(),
                                                n_boot=10000,seed=42,groups=selected.genome_id.to_numpy(),info=info)
            result.update(status="OK", per_seed=per_seed,
                          auroc_mean=float(np.mean([r["arm_auroc"] for r in per_seed])),
                          auroc_std=float(np.std([r["arm_auroc"] for r in per_seed])),
                          presence_auroc_mean=float(np.mean([r["presence_auroc"] for r in per_seed])),
                          presence_auroc_std=float(np.std([r["presence_auroc"] for r in per_seed])),
                          delta=float(d),ci95=[float(lo),float(hi)],**info)
        comparisons[name] = result
    pilot.write_json(out / "near_excluded_evaluation.json", dict(
        scope="conservative_similarity_sensitivity_after_prior_outcomes_seen",
        independent_validation_passed=False, n_inputs=762,
        n_near_candidates=int(s.near_historical_count.gt(0).sum()), comparisons=comparisons,
        historical_panel_size=13555, unsequenced_historical_exposure=9311,
        bootstrap_unit="genome_id", n_boot=10000, bootstrap_seed=42))
    print(json.dumps(comparisons, indent=2))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("command", choices=["prepare", "evaluate"])
    ap.add_argument("--calling", type=Path, required=True)
    ap.add_argument("--screen", type=Path, required=True)
    ap.add_argument("--original", type=Path, default=pilot.ROOT)
    ap.add_argument("--root", type=Path, default=pilot.REPO / "results/external_samecaller_20261108")
    args = ap.parse_args()
    {"prepare":prepare,"evaluate":evaluate}[args.command](args)


if __name__ == "__main__":
    main()
