#!/usr/bin/env python3
"""Liverpool published-annotation stress test, NOT independent validation.

Commands: prepare, fit, evaluate, --self-check. Read protocol before running.
Original labels, splits, caches and bundles are never overwritten.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import io
import json
import os
from pathlib import Path
import pickle
import sys
import zipfile

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
ROOT = REPO / "results/external_search_20261108"
SPECIES = "Escherichia coli"
DRUG = "piperacillin/tazobactam"
KEY = SPECIES + "|" + DRUG
SEEDS = (42, 43, 44)
PROTOCOL = REPO / "docs/external_annotation_pilot_protocol_2026-11-08.md"


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def load(name):
    spec = importlib.util.spec_from_file_location("pilot_" + name, REPO / "scripts" / name)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def write_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False) + "\n")


def full_pool(alleles, lookup, dim):
    """No silent partial pooling; zero is reserved for genuinely no bla alleles."""
    alleles = sorted(set(alleles))
    missing = sorted(set(alleles) - set(lookup))
    if missing:
        return None, missing
    vec = (np.mean(np.stack([lookup[a] for a in alleles]), axis=0).astype(np.float32)
           if alleles else np.zeros(dim, dtype=np.float32))
    if not np.isfinite(vec).all():
        raise ValueError("non-finite embedding")
    return vec, []


def convert_annotation(frame, genome):
    rows = []
    for r in frame.to_dict("records"):
        symbol, subtype, method = r["Gene symbol"], r["Element subtype"], r["Method"]
        point = "POINT" in subtype.upper() or method.upper().startswith("POINT")
        if not symbol.startswith("bla") and not point:
            continue
        rows.append(dict(genome_id=genome, species=SPECIES, contig=r["Contig id"],
                         start=r["Start"], stop=r["Stop"], gene_symbol=symbol,
                         allele_name=r["Sequence name"], element_type=r["Element type"],
                         element_subtype=subtype, method=method,
                         coverage=r["% Coverage of reference sequence"],
                         identity=r["% Identity to reference sequence"],
                         point_mutation="1" if point else "0"))
    return rows


def prepare(root):
    out, raw, compute = root / "pilot", root / "raw/liverpool", root / "compute"
    out.mkdir(parents=True, exist_ok=False)
    inputs = json.loads((compute / "embedding_rebuild_inputs.json").read_text())
    contract = dict(schema_version=1, model="biohub/ESMC-600M",
                    revision=inputs["revision"], layer="final_hidden_states",
                    residue_pooling="mean_residues_excluding_cls_eos_pad",
                    genome_pooling="mean_unique_named_bla_reference_alleles",
                    normalization="none", weights_sha256=inputs["weights_sha256"],
                    extraction_script_sha256=inputs["script_sha256"],
                    model_sources=inputs["model_sources"], device=inputs["device"],
                    dtype=inputs["dtype"], batch_size=inputs["batch_size"])
    contract_json = np.str_(json.dumps(contract, sort_keys=True))
    with np.load(compute / "genome_features_verified_rebuild.npz", allow_pickle=False) as z:
        base = {k: z[k] for k in z.files}
    np.savez(out / "base_contract.npz", **base, embedding_contract=contract_json)
    with np.load(compute / "esmc600m_verified_rebuild.npz", allow_pickle=False) as z:
        alleles = dict(zip(z["ids"].astype(str), z["embedding"], strict=True))
    dim = next(iter(alleles.values())).shape[0]
    ena = pd.read_csv(raw / "PRJNA1297298.tsv", sep="\t", dtype=str, keep_default_na=False)
    if ena.sample_alias.str.casefold().duplicated().any() or ena.sample_accession.duplicated().any():
        raise ValueError("ambiguous ENA identities")
    variants, manifests = [], []
    with zipfile.ZipFile(raw / "annots.zip") as z:
        for name in sorted(z.namelist()):
            if not name.endswith(".tsv") or name.startswith("__MACOSX/"):
                continue
            alias = Path(name).stem
            match = ena[ena.sample_alias.str.casefold().eq(alias.casefold())]
            if len(match) != 1 or match.iloc[0].scientific_name != SPECIES:
                raise ValueError("annotation identity/species mismatch")
            genome = "Liverpool:" + alias
            manifests.append(dict(genome_id=genome, species=SPECIES, sample_alias=alias,
                                  ena_sample_alias=match.iloc[0].sample_alias,
                                  alias_case_normalized=alias != match.iloc[0].sample_alias,
                                  sample_accession=match.iloc[0].sample_accession,
                                  run_accession=match.iloc[0].run_accession))
            frame = pd.read_csv(io.BytesIO(z.read(name)), sep="\t", dtype=str,
                                keep_default_na=False)
            variants.extend(convert_annotation(frame, genome))
    manifest = pd.DataFrame(manifests)
    if len(manifest) != 762 or manifest.genome_id.duplicated().any():
        raise ValueError("input reconciliation failed")
    v = pd.DataFrame(variants)
    inv = load("14_build_labels.py").gene_inventory(v)
    pairs = load("17b_embed_alleles.py").protein_allele_rows(v)
    groups = pairs.groupby("genome_id").allele_id.agg(list).to_dict()
    gids, vectors, gaps = [], [], []
    for genome in manifest.genome_id:
        vec, missing = full_pool(groups.get(genome, []), alleles, dim)
        gaps.append(dict(genome_id=genome, missing_alleles=";".join(missing),
                         embedding_available=vec is not None))
        if vec is not None:
            gids.append(genome)
            vectors.append(vec)
    np.savez(out / "external_contract.npz", genome_ids=np.array(gids, dtype=str),
             features=np.stack(vectors), embedding_contract=contract_json)
    manifest.to_csv(out / "manifest.csv", index=False)
    v.to_csv(out / "variants.csv", index=False)
    inv.to_csv(out / "inventory.csv", index=False)
    pd.DataFrame(gaps).to_csv(out / "embedding_coverage.csv", index=False)
    # Outcome file is not read by fit or used in any feature construction.
    meta = pd.read_csv(raw / "meta_data_tidy.txt", sep="\t", dtype=str,
                       keep_default_na=False).rename(columns={"genome_id": "sample_alias"})
    outcomes = manifest.merge(meta[["sample_alias", "disk_TZP"]], how="left",
                              on="sample_alias", validate="one_to_one")
    outcomes["sir"] = outcomes.disk_TZP.fillna("NO_METADATA")
    outcomes["y"] = outcomes.sir.map({"R": 1, "S": 0})
    outcomes.to_csv(out / "outcomes.csv", index=False)
    inputs_paths = [PROTOCOL, Path(__file__), raw / "annots.zip", raw / "meta_data_tidy.txt",
                   raw / "PRJNA1297298.tsv", compute / "embedding_rebuild_inputs.json",
                   compute / "esmc600m_verified_rebuild.npz",
                   compute / "genome_features_verified_rebuild.npz"]
    write_json(out / "pre_fit_freeze.json", dict(
        independent_validation_passed=False, inputs={str(p): sha(p) for p in inputs_paths},
        prepared={str(p): sha(p) for p in sorted(out.iterdir()) if p.is_file()},
        n_inputs=len(manifest), label_counts=outcomes.sir.value_counts().to_dict(),
        embedding_available=len(gids)))
    print("PREPARED", len(manifest), "inputs;", len(gids), "embeddings", flush=True)


def check_freeze(out):
    frozen = json.loads((out / "pre_fit_freeze.json").read_text())
    for group in ("inputs", "prepared"):
        for p, expected in frozen[group].items():
            if sha(p) != expected:
                raise ValueError("frozen input changed: " + p)


def fit(root):
    out = root / "pilot"
    check_freeze(out)
    bundle = out / "bundle"
    if bundle.exists():
        raise ValueError("refuse to overwrite bundle")
    os.environ["AMR_LOGREG_SOLVER"] = "lbfgs"
    r = load("36_rescue_router_predict.py")
    r.fit_bundle(r.DEFAULT_LABELS, "early_warning", REPO / "data/processed/splits_early_warning",
                 r.DEFAULT_INVENTORY, out / "base_contract.npz", r.DEFAULT_ZS_SCORES,
                 bundle, models=("logreg",), seeds=SEEDS)
    write_json(out / "model_freeze.json", dict(manifest_sha256=sha(bundle / "manifest.json"),
                                              external_outcomes_used_in_fit=False))


def evaluate(root):
    from sklearn.metrics import roc_auc_score
    out = root / "pilot"
    check_freeze(out)
    if (out / "evaluation.json").exists():
        raise ValueError("refuse to overwrite evaluation")
    frozen = json.loads((out / "model_freeze.json").read_text())
    if sha(out / "bundle/manifest.json") != frozen["manifest_sha256"]:
        raise ValueError("model changed after freeze")
    os.environ["AMR_LOGREG_SOLVER"] = "lbfgs"
    r = load("36_rescue_router_predict.py")
    b = r.RouterBundle(out / "bundle", out / "base_contract.npz", out / "external_contract.npz")
    calls = pd.read_csv(out / "inventory.csv", dtype=str, keep_default_na=False)
    summary, trace = b.predict(calls, models=("logreg",),
                              genome_manifest=pd.read_csv(out / "manifest.csv", dtype=str))
    summary = summary[summary.drug.eq(DRUG)].copy()
    trace = trace[trace.drug.eq(DRUG)].copy()
    if len(summary) != 762 or summary.genome_id.duplicated().any():
        raise ValueError("primary cell reconciliation failed")
    # No new zs inference. Never score an externally unresolved zs route.
    zs_ids = set(trace.loc[trace.arm.eq("embedding_zs"), "genome_id"])
    if zs_ids:
        summary.loc[summary.genome_id.isin(zs_ids), "prediction_usable"] = False
        summary.loc[summary.genome_id.isin(zs_ids), "risk_score"] = np.nan
        summary.loc[summary.genome_id.isin(zs_ids), "gap_reason"] = "EXTERNAL_ZS_UNVERIFIED"
    summary.loc[summary.embedding_missing.eq(True), "embedding_score"] = np.nan
    outcomes = pd.read_csv(out / "outcomes.csv", keep_default_na=False)
    outcomes["y"] = pd.to_numeric(outcomes.y, errors="coerce")
    summary = summary.merge(outcomes[["genome_id", "sir", "y"]], validate="one_to_one")
    usable_ids = set(summary.loc[summary.prediction_usable, "genome_id"])
    embedding_ids = set(summary.loc[summary.embedding_missing.eq(False), "genome_id"])
    trace["risk_score"] = [row[row["arm"] + "_score"] for row in trace.to_dict("records")]
    trace.loc[~trace.genome_id.isin(usable_ids), "risk_score"] = np.nan
    trace.loc[~trace.genome_id.isin(embedding_ids), "embedding_score"] = np.nan
    summary.to_csv(out / "predictions.csv", index=False)
    trace.to_csv(out / "trace.csv", index=False)
    m16 = b.d["m16"]
    comparisons = {}
    for name, score in (("route_vs_presence", "risk_score"),
                        ("embedding_vs_presence", "embedding_score")):
        mask = (summary.prediction_usable & summary.y.notna()
                & np.isfinite(summary[score]) & np.isfinite(summary.presence_score))
        selected = summary[mask].sort_values("genome_id")
        selected[["genome_id", "y", score, "presence_score"]].to_csv(out / (name + ".csv"), index=False)
        y = selected.y.to_numpy(dtype=int)
        if len(set(y)) != 2:
            comparisons[name] = dict(status="UNAVAILABLE_CLASS_COUNTS", n=len(y))
            continue
        per_seed = []
        for seed in SEEDS:
            t = trace[trace.seed.eq(seed)].set_index("genome_id").loc[selected.genome_id]
            per_seed.append(dict(seed=seed, arm_auroc=roc_auc_score(y, t[score]),
                                 presence_auroc=roc_auc_score(y, t.presence_score)))
        info = {}
        delta = m16.paired_bootstrap_delta(y, selected[score].to_numpy(),
                                          selected.presence_score.to_numpy(), n_boot=10000,
                                          seed=42, groups=selected.genome_id.to_numpy(), info=info)
        comparisons[name] = dict(status="OK", n=len(y), n_R=int(y.sum()), n_S=int((y == 0).sum()),
            per_seed=per_seed, auroc_mean=float(np.mean([s["arm_auroc"] for s in per_seed])),
            auroc_std=float(np.std([s["arm_auroc"] for s in per_seed])),
            presence_auroc_mean=float(np.mean([s["presence_auroc"] for s in per_seed])),
            presence_auroc_std=float(np.std([s["presence_auroc"] for s in per_seed])),
            mean_prediction_auroc=roc_auc_score(y, selected[score]),
            mean_prediction_presence_auroc=roc_auc_score(y, selected.presence_score),
            delta=float(delta[0]), ci95=[float(delta[1]), float(delta[2])], **info)
    report = dict(independent_validation_passed=False, scope="published_annotation_stress_test",
                  n_inputs=len(summary), n_RS=int(summary.y.notna().sum()),
                  n_route_usable=int(summary.prediction_usable.sum()),
                  n_RS_route_usable=int((summary.prediction_usable & summary.y.notna()).sum()),
                  n_embedding_available=len(embedding_ids),
                  route_counts=trace.groupby(["seed", "arm"]).size().to_dict(),
                  gap_counts=summary.loc[~summary.prediction_usable, "gap_reason"].value_counts().to_dict(),
                  external_zs_unverified=len(zs_ids), comparisons=comparisons,
                  bootstrap_unit="genome_id", n_boot=10000, bootstrap_seed=42)
    report["route_counts"] = {str(k): int(v) for k, v in report["route_counts"].items()}
    write_json(out / "evaluation.json", report)
    print(json.dumps(report, indent=2), flush=True)


def historical_sensitivity(root):
    from sklearn.metrics import roc_auc_score
    out = root / "pilot"
    r = load("36_rescue_router_predict.py")
    m16, m20 = r.deps()["m16"], r.deps()["m20"]
    old_dir = REPO / "models/rescue_router_early_warning"
    meta = json.loads((old_dir / "bundle_meta.json").read_text())
    old = REPO / "results/embeddings/genome_features_esmc600m.npz"
    if sha(old) != meta["features_sha256"]:
        raise ValueError("old feature hash mismatch")
    labels, _ = m16.split_module().load_labels(r.DEFAULT_LABELS)
    split, _ = m16.verified_split(REPO / "data/processed/splits_early_warning/early_warning.npz",
                                 labels, sha(r.DEFAULT_LABELS))
    selected = labels.iloc[split["test_idx"]]
    selected = selected[selected.species.eq(SPECIES) & selected.drug.eq(DRUG)]
    xo = m20.feature_matrix(m20.load_feature_lookup(old)[0], selected.genome_id)[0]
    xn = m20.feature_matrix(m20.load_feature_lookup(out / "base_contract.npz")[0], selected.genome_id)[0]
    rows = []
    y = selected.sir.eq("R").to_numpy(dtype=int)
    for seed in SEEDS:
        path = old_dir / "cells" / KEY / "models" / f"logreg_embedding_{seed}.pkl"
        with open(path, "rb") as f:
            clf = pickle.load(f)
        po, pn = r.proba(clf, xo), r.proba(clf, xn)
        rows.append(dict(seed=seed, n=len(y), n_R=int(y.sum()),
                         max_abs_score_change=float(np.max(np.abs(po-pn))),
                         mean_abs_score_change=float(np.mean(np.abs(po-pn))),
                         threshold_05_flips=int(((po >= .5) != (pn >= .5)).sum()),
                         old_auroc=roc_auc_score(y, po), rebuilt_input_auroc=roc_auc_score(y, pn),
                         model_sha256=sha(path)))
    write_json(out / "historical_sensitivity.json", dict(scope="fixed_old_model_input_diagnostic",
                                                         per_seed=rows))
    print(json.dumps(rows, indent=2))


def self_check():
    lookup = {"A": np.ones(2), "B": np.zeros(2)}
    assert full_pool(["A", "missing"], lookup, 2)[0] is None
    assert full_pool([], lookup, 2)[0].tolist() == [0., 0.]
    assert full_pool(["A", "A", "B"], lookup, 2)[0].tolist() == [.5, .5]
    assert pd.Series(["R", "S", "I", "NA", "NO_METADATA"]).map({"R": 1, "S": 0}).notna().sum() == 2
    bad = {"A": np.array([np.nan, 0])}
    try:
        full_pool(["A"], bad, 2)
    except ValueError:
        pass
    else:
        raise AssertionError("accepted nonfinite")
    print("SELF-CHECK OK")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("command", nargs="?", choices=["prepare", "fit", "evaluate", "historical"])
    ap.add_argument("--root", type=Path, default=ROOT)
    ap.add_argument("--self-check", action="store_true")
    args = ap.parse_args()
    if args.self_check:
        self_check()
    elif args.command:
        {"prepare": prepare, "fit": fit, "evaluate": evaluate,
         "historical": historical_sensitivity}[args.command](args.root)
    else:
        ap.error("command required")


if __name__ == "__main__":
    main()
