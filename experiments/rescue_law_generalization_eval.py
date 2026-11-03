#!/usr/bin/env python3
"""H2 generalization: does the family-novelty rescue law hold OUTSIDE the bla space?

Phase B of the rescue-law generalization test. The bla-space evidence (B2/B3 and
the dose-response study) says: hold out a whole gene family, press the era axis
down, and the presence baseline collapses on that novel family while the frozen
ESMC-600M genome embedding still ranks S vs R. This script reruns the same
21_g2_paired_delta protocol (cell_rows imported verbatim, seeds 42/43/44,
presence DictVectorizer, ESMC-600M mean-residue genome features, grouped paired
bootstrap B=10,000) on five non-bla era-matched family holdouts built by
scripts/40_nonbla_holdout_splits.py:

  sul_dfr_era_matched_sul2 / _sul1 / _dfra14   (sulfonamide + trimethoprim space)
  amg_era_matched_aac-3-iie                    (aminoglycoside space)
  fq_era_matched_qnrs1                         (quinolone space)

"Family" in the non-bla space is the AMRFinder element symbol (sul1, sul2,
dfrA14, aac(3)-IIe, qnrS1), the closest structural analogue of a bla family
(TEM/SHV/CTX-M). Train genomes never carry the held symbol inside the space
(pure-only holdout), test genomes carry exactly it, collection-year marginals
are TVD-pressed, and the label universe is restricted to genomes with at least
one usable observed in-space protein in the embedding cache (extractable
universe; see the scripts/40 availability sidecars).

Presence vocabulary (declared in the report): features come from
results/rescue_law_generalization/gene_inventory_nonbla.csv, i.e. every AMRFinder
call except bla (acquired proteins + chromosomal point mutations). Presence
therefore also sees co-carried out-of-space resistance genes and gyrA/parC-type
points, which is a STRONGER presence baseline than the bla arms faced; a rescue
observed here is the more conservative read.

Fail-closed, checked BEFORE any training:
  * bla-side control anchors via era_matched_eval.check_headlines (family 24 OK
    rows / 10 flips, pip-tazo 0.145 -> 0.959, time 39 OK / 6 flips, G4 time TOST
    0/6/1) and multi_family_holdout_eval.check_b2_new_anchors (CTX-M era-matched
    logreg 7 OK / 2 flips, ertapenem delta 0.397 CI_lo 0.199, pip-tazo delta
    0.544 CI_lo 0.169, year-TVD 0.089);
  * scripts/38 cross_check.json: ok == true, and its stored audit_v3 row counts
    match a fresh recount of data/processed/audit_v3/gene_inventory.csv;
  * per space: frozen-split verification (labels SHA + arrays checksum + leakage
    asserts) through 16.verified_split, and feature-cache labels_sha256 == the
    extractable label table the splits were frozen on;
  * per arm: the held symbol key must be ABSENT from the train presence
    vocabulary, otherwise the arm is not a family holdout at all.
Any mismatch aborts without writing. Nothing under results/era_matched/,
results/multi_family_holdout/, results/embed_baseline/, results/ft_paired_delta/,
data/processed/audit_v3/ or the bla embedding caches is modified; all outputs
land in results/rescue_law_generalization/.

Replication rules (identical to B2/B3, not re-tuned here):
  flip           = status OK and delta_ci_lo > 0 (logreg is the primary model)
  reportable     = min(n_test_R, n_test_S) >= 2 and n_test >= 10
  train_fragile  = n_train < 10 or min(n_train_R, n_train_S) < 2
  credible_flip  = flip and reportable and not train_fragile
  arm replicates = at least one credible_flip
The annotation/verdict kernels are imported from multi_family_holdout_eval, so
these rules keep a single implementation. rf/xgb numbers computed locally are
pending_canonical_win4070 and never drive an aggregate verdict.

Pure-logic helpers (novelty census, fail-closed guards) are exercised by
tests/test_nonbla_holdout.py through the ``--self-check`` subprocess; that
self-check reads no gitignored artifact.

Usage (repo root):
  .venv/bin/python experiments/rescue_law_generalization_eval.py
  .venv/bin/python experiments/rescue_law_generalization_eval.py --models logreg,rf,xgb
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
if str(REPO / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO / "scripts"))

from amr_contract import sha256_file  # noqa: E402

BASE = REPO / "results/rescue_law_generalization"
OUT_DIR = BASE
OUT_DELTA = OUT_DIR / "paired_delta_nonbla.csv"
OUT_DELTA_JSON = OUT_DIR / "paired_delta_nonbla.json"
OUT_REPLICATION = OUT_DIR / "cross_domain_replication.csv"
OUT_ERA_Q = OUT_DIR / "era_matching_quality_nonbla.csv"
OUT_CENSUS = OUT_DIR / "novelty_census_nonbla.json"
OUT_PROV = OUT_DIR / "provenance_generalization.json"

DEFAULT_INVENTORY = BASE / "gene_inventory_nonbla.csv"
DEFAULT_CROSS_CHECK = BASE / "cross_check.json"
DEFAULT_FEASIBILITY = BASE / "feasibility_matrix.csv"
DEFAULT_AUDIT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_SPLITS_DIR = BASE / "splits"
DEFAULT_MULTI_FAMILY_REPL = REPO / "results/multi_family_holdout/cross_family_replication.csv"
DEFAULT_CITED_DELTA = REPO / "results/era_matched/paired_delta_era_matched.csv"
DEFAULT_CITED_ERA_Q = REPO / "results/era_matched/era_matching_quality.csv"
DEFAULT_FAMILY_DELTA = REPO / "results/embed_baseline/paired_delta_vs_presence_family.csv"
DEFAULT_TIME_DELTA = REPO / "results/embed_baseline/paired_delta_vs_presence_time.csv"
DEFAULT_G4_TIME = REPO / "results/ft_paired_delta/g4_tost_summary_time.csv"

ACQUIRED_KIND = "acquired_amr_protein"
POINT_KIND = "chromosomal_point"
SPACES = {
    "sul_dfr": {
        "labels": BASE / "labels_sul_dfr_extractable_genome_drug.csv",
        "features": BASE / "embeddings/genome_features_nonbla_sul_dfr_esmc600m.npz",
        "splits": ["sul_dfr_era_matched_sul2", "sul_dfr_era_matched_sul1",
                   "sul_dfr_era_matched_dfra14"],
    },
    "amg": {
        "labels": BASE / "labels_amg_extractable_genome_drug.csv",
        "features": BASE / "embeddings/genome_features_nonbla_amg_esmc600m.npz",
        "splits": ["amg_era_matched_aac-3-iie"],
    },
    "fq": {
        "labels": BASE / "labels_fq_extractable_genome_drug.csv",
        "features": BASE / "embeddings/genome_features_nonbla_fq_esmc600m.npz",
        "splits": ["fq_era_matched_qnrs1"],
    },
}
ALL_ARMS = [s for cfg in SPACES.values() for s in cfg["splits"]]
BLA_ARMS = ("family_era_matched", "family_era_matched_shv", "family_era_matched_tem")

SEEDS = (42, 43, 44)
N_BOOT = 10_000
MODELS = ("logreg",)
MODEL_CHOICES = ("logreg", "rf", "xgb")
PRIMARY_MODEL = "logreg"


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# ---------------------------------------------------------------------------
# Fail-closed guards (pure logic; exercised by --self-check)
# ---------------------------------------------------------------------------


def check_cross_check(cross: dict, audit_counts: dict) -> dict:
    """Re-verify the scripts/38 re-parse against the frozen audit_v3 counts."""
    results: dict = {}

    def record(name, expected, actual, ok):
        results[name] = dict(expected=expected, actual=actual, ok=bool(ok))
        if not ok:
            raise SystemExit(
                "headline check FAILED: " + name + ": expected " + repr(expected)
                + ", got " + repr(actual)
                + " - scripts/38 cross-check artifacts drifted; aborting without writing")

    record("cross_check_ok", True, bool(cross.get("ok")), bool(cross.get("ok")))
    stored = cross.get("checks", {}).get("audit_row_counts", {})
    for call_kind, n in sorted(audit_counts.items()):
        record("audit_rows_" + call_kind, stored.get(call_kind), n,
               stored.get(call_kind) == n)
    return results


def held_key_of(holdout_symbol: str) -> str:
    """Presence feature key of the held-out family (16/21 key convention)."""
    return ACQUIRED_KIND + ":" + holdout_symbol


def novelty_census_nonbla(labels: pd.DataFrame, sp: dict, records: dict,
                          space_symbols, holdout_symbol: str) -> dict:
    """Family-novelty structure of one non-bla holdout, counted at genome level.

    rescue_decomposition.key_to_family parses bla* symbol grammar and does not
    apply to sul1 / dfrA14 / aac(3)-IIe / qnrS1 keys, so novelty is measured
    directly: the train presence vocabulary against each test genome's keys,
    split into the in-space part (where the held gene is the only one) and the
    out-of-space part (co-carried genes that presence has already seen).
    """
    train_genomes = list(dict.fromkeys(labels.iloc[sp["train_idx"]].genome_id.tolist()))
    test_genomes = list(dict.fromkeys(labels.iloc[sp["test_idx"]].genome_id.tolist()))
    train_vocab: set = set()
    for genome in train_genomes:
        train_vocab |= set(records.get(genome, {}))
    held = held_key_of(holdout_symbol)
    if held in train_vocab:
        raise SystemExit(
            "not a family holdout: held key " + repr(held) + " appears in the train "
            "presence vocabulary (train genomes must exclude it entirely)")

    in_space = {ACQUIRED_KIND + ":" + s for s in space_symbols}
    n_test = len(test_genomes)
    n_no_features = 0
    n_held = 0
    n_any_oov = 0
    n_space_only_held = 0
    oov_counts: dict = {}
    out_space_acq: list = []
    point_counts: list = []
    known_share: list = []
    for genome in test_genomes:
        keys = set(records.get(genome, {}))
        if not keys:
            n_no_features += 1
        if held in keys:
            n_held += 1
        oov = keys - train_vocab
        if oov:
            n_any_oov += 1
        for key in sorted(oov):
            oov_counts[key] = oov_counts.get(key, 0) + 1
        space_keys = keys & in_space
        if space_keys == {held}:
            n_space_only_held += 1
        out_space_acq.append(len([k for k in keys
                                  if k.startswith(ACQUIRED_KIND + ":")
                                  and k not in space_keys]))
        point_counts.append(len([k for k in keys if k.startswith(POINT_KIND + ":")]))
        known_share.append(len(keys & train_vocab) / len(keys) if keys else float("nan"))
    return {
        "holdout_family": holdout_symbol,
        "held_key": held,
        "held_key_in_train_vocab": False,
        "n_train_genomes": len(train_genomes),
        "n_test_genomes": n_test,
        "train_vocab_keys": len(train_vocab),
        "n_space_symbol_keys": len(in_space),
        "test_frac_carries_held": n_held / n_test if n_test else float("nan"),
        "test_frac_any_oov": n_any_oov / n_test if n_test else float("nan"),
        "test_frac_held_is_only_in_space_gene": (n_space_only_held / n_test
                                                 if n_test else float("nan")),
        "test_frac_no_features": n_no_features / n_test if n_test else float("nan"),
        "test_median_known_key_share": float(np.nanmedian(known_share)),
        "test_median_out_of_space_acquired_genes": float(np.median(out_space_acq)),
        "test_median_chromosomal_point_keys": float(np.median(point_counts)),
        "oov_key_counts_top15": dict(sorted(oov_counts.items(),
                                            key=lambda kv: (-kv[1], kv[0]))[:15]),
    }


# ---------------------------------------------------------------------------
# Evaluation
# ---------------------------------------------------------------------------


def run(args: argparse.Namespace) -> int:
    m16 = load_script("amr_16_kmer", REPO / "scripts/16_kmer_baseline.py")
    m20 = load_script("amr_20_embed", REPO / "scripts/20_embed_baseline.py")
    m21 = load_script("amr_21_delta", REPO / "scripts/21_g2_paired_delta.py")
    m38 = load_script("amr_38_space", REPO / "scripts/38_nonbla_space.py")
    eme = load_script("amr_era_matched_eval", REPO / "experiments/era_matched_eval.py")
    mfe = load_script("amr_multi_family_eval",
                      REPO / "experiments/multi_family_holdout_eval.py")

    arms = [a.strip() for a in args.arms.split(",") if a.strip()]
    unknown = [a for a in arms if a not in ALL_ARMS]
    if unknown:
        raise SystemExit("unknown arm(s): " + str(unknown))
    models = tuple(args.models.split(","))
    if set(models) - set(MODEL_CHOICES):
        raise SystemExit("unknown model(s): " + str(models))
    seeds = tuple(int(s) for s in args.seeds.split(","))
    if args.n_boot < 1:
        raise SystemExit("invalid bootstrap count")
    for path in (args.inventory, args.cross_check, args.audit_inventory,
                 args.cited_delta, args.cited_era_q, args.family_delta,
                 args.time_delta, args.multi_family_repl):
        if not path.is_file():
            raise SystemExit("required input missing: " + str(path))

    # ---- fail-closed anchors, before any training --------------------------
    headline = eme.check_headlines(
        pd.read_csv(args.family_delta, dtype=dict(drug=str)),
        pd.read_csv(args.time_delta, dtype=dict(drug=str)),
        pd.read_csv(args.g4_time) if args.g4_time.is_file() else None)
    cited_delta = pd.read_csv(args.cited_delta, dtype=dict(drug=str))
    cited_era_q = pd.read_csv(args.cited_era_q)
    headline.update(mfe.check_b2_new_anchors(cited_delta, cited_era_q))
    audit_counts = pd.read_csv(args.audit_inventory, usecols=["call_kind"],
                               dtype=str)["call_kind"].value_counts()
    headline.update(check_cross_check(
        json.loads(args.cross_check.read_text()),
        dict((k, int(v)) for k, v in audit_counts.items())))

    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    records = m16.feature_records(inventory)
    ctx = _cells(args, m16, m20, m21, m38, eme, mfe, arms, models, seeds,
                 headline, cited_delta, cited_era_q, inventory, records)
    return _write(args, ctx)


def _cells(args, m16, m20, m21, m38, eme, mfe, arms, models, seeds, headline,
           cited_delta, cited_era_q, inventory, records):
    rows: list = []
    split_summaries: dict = {}
    era_rows: list = []
    census: dict = {}
    space_context: dict = {}
    for space, cfg in SPACES.items():
        use_arms = [a for a in arms if a in cfg["splits"]]
        if not use_arms:
            continue
        labels_path = Path(cfg["labels"])
        features_path = Path(cfg["features"])
        labels, _genomes = m16.split_module().load_labels(labels_path)
        label_sha = sha256_file(labels_path)
        if not features_path.is_file():
            raise SystemExit("feature cache not found: " + str(features_path))
        lookup, feat_prov = m20.load_feature_lookup(features_path)
        if feat_prov.get("labels_sha256") != label_sha:
            raise SystemExit(
                "stale feature cache " + features_path.name + ": labels_sha256 "
                + repr(feat_prov.get("labels_sha256"))
                + " != extractable labels " + repr(label_sha))
        drugs = [d for d in m38.SPACE_DRUGS[space] if d in set(labels.drug)]
        symbols = set(m38.space_symbols(inventory, space).gene_symbol.astype(str))
        avail_path = args.splits_dir / ("availability_" + space + ".json")
        availability = (json.loads(avail_path.read_text()) if avail_path.is_file()
                        else {})
        space_context[space] = dict(
            labels=str(labels_path), labels_sha256=label_sha,
            features=str(features_path), features_sha256=sha256_file(features_path),
            feature_cache_sha256=feat_prov.get("sha256", ""),
            feature_dim=feat_prov.get("dim"), drugs=drugs,
            n_space_symbols=len(symbols), space_symbols=sorted(symbols),
            species=sorted(labels.species.unique()), n_label_rows=int(len(labels)),
            availability_pool_npz_sha256=availability.get("pool_npz_sha256"),
            availability_label_filter=availability.get("label_filter"))
        for split in use_arms:
            sp, contract = m16.verified_split(args.splits_dir / (split + ".npz"),
                                              labels, label_sha)
            held = str(contract["holdout_family"])
            tvd = contract.get("year_tvd") or {}
            split_summaries[split] = dict(
                space=space, holdout_family=held,
                era_window=contract.get("era_window"),
                year_tvd_final=tvd.get("train_final_vs_test"),
                n_train_rows=int(len(sp["train_idx"])),
                n_test_rows=int(len(sp["test_idx"])),
                n_excluded_rows=int(len(sp["excluded_idx"])),
                holdout_pure_genomes=contract.get("holdout_pure_genomes"),
                train_family_count=contract.get("train_family_count"),
                labels_sha256=label_sha,
                npz_sha256=sha256_file(args.splits_dir / (split + ".npz")),
                json_sha256=sha256_file(args.splits_dir / (split + ".json")))
            census[split] = novelty_census_nonbla(labels, sp, records, symbols, held)
            tr_y, te_y = eme.split_genome_years(labels, sp)
            row = dict(split=split, space=space, holdout_family=held,
                       n_train_rows=int(len(sp["train_idx"])),
                       n_test_rows=int(len(sp["test_idx"])))
            row.update(eme.era_quality_from_years(tr_y, te_y))
            era_rows.append(row)
            for species in sorted(labels.species.unique()):
                for drug in drugs:
                    rows.extend(m21.cell_rows(
                        m16, m20, labels, sp, contract, species, drug, records,
                        lookup, models, seeds, args.n_boot, label_sha))
    return dict(rows=rows, split_summaries=split_summaries, era_rows=era_rows,
                census=census, space_context=space_context, headline=headline,
                cited_delta=cited_delta, cited_era_q=cited_era_q,
                inventory=inventory, models=models, seeds=seeds)


def _write(args, ctx) -> int:
    mfe = load_script("amr_multi_family_write",
                      REPO / "experiments/multi_family_holdout_eval.py")
    eme = load_script("amr_era_matched_write",
                      REPO / "experiments/era_matched_eval.py")
    arms = [a.strip() for a in args.arms.split(",") if a.strip()]
    models = ctx["models"]
    delta = pd.DataFrame(ctx["rows"])

    # ---- cross-domain table: cited bla arms beside the new non-bla arms ----
    cited_repl = pd.read_csv(args.multi_family_repl, dtype=dict(drug=str))
    cited_bla = cited_repl[cited_repl.arm.isin(BLA_ARMS)].copy()
    cited_bla["domain"] = "bla"
    new = delta.copy()
    new["domain"] = "nonbla"
    combined = pd.concat([cited_bla, new], ignore_index=True)
    combined["arm"] = combined["split"]
    combined["arm_provenance"] = np.where(combined["domain"].eq("bla"),
                                          "cited", "this_run")
    fam_map = dict((s, ctx["split_summaries"][s]["holdout_family"])
                   for s in ctx["split_summaries"])
    fam_map.update({"family_era_matched": "CTX-M", "family_era_matched_shv": "SHV",
                    "family_era_matched_tem": "TEM"})
    space_map = dict((s, ctx["split_summaries"][s]["space"])
                     for s in ctx["split_summaries"])
    space_map.update({a: "bla" for a in BLA_ARMS})
    combined["holdout_family"] = combined["arm"].map(fam_map)
    combined["drug_space"] = combined["arm"].map(space_map)
    combined = mfe.annotate_rows(combined, eme.reportable_cell)
    verdict_arms = list(BLA_ARMS + tuple(arms)) if PRIMARY_MODEL in models else list(arms)
    verdicts = [mfe.arm_verdict(combined, arm) for arm in verdict_arms]
    verdicts_all = [mfe.arm_verdict(combined, arm, model=m)
                    for m in models for arm in arms]

    args.out_dir.mkdir(parents=True, exist_ok=True)
    out_delta = args.out_dir / OUT_DELTA.name
    out_delta_json = args.out_dir / OUT_DELTA_JSON.name
    out_repl = args.out_dir / OUT_REPLICATION.name
    out_era_q = args.out_dir / OUT_ERA_Q.name
    out_census = args.out_dir / OUT_CENSUS.name
    out_prov = args.out_dir / OUT_PROV.name
    delta.to_csv(out_delta, index=False)
    combined.to_csv(out_repl, index=False)
    pd.DataFrame(ctx["era_rows"]).to_csv(out_era_q, index=False)
    out_census.write_text(json.dumps(ctx["census"], indent=2) + "\n")

    delta_prov = dict(
        protocol="21_g2_paired_delta (cell_rows reused verbatim)",
        delta_definition="auroc_embedding - auroc_presence, paired grouped bootstrap",
        n_boot=args.n_boot, seeds=list(args.seeds.split(",")),
        models=args.models, primary_model=PRIMARY_MODEL,
        secondary_model_status=("pending_canonical_win4070"
                                if set(models) - {PRIMARY_MODEL} else "none"),
        bootstrap_unit="group_ids from frozen split (paired, BOOT_SEED 42)",
        presence=("per-cell DictVectorizer on 16.feature_records of "
                  "gene_inventory_nonbla.csv (every AMRFinder call except bla)"),
        embedding=("scripts/39 genome-level mean of ESMC-600M embeddings of each "
                   "genome's distinct observed in-space proteins; zero-fill only "
                   "for genomes outside the cache (none in the extractable universe)"),
        spaces=ctx["space_context"],
        replication_rules=dict(
            flip="status OK and delta_ci_lo > 0",
            reportable="min(n_test_R, n_test_S) >= 2 and n_test >= 10",
            train_fragile="n_train < 10 or min(n_train_R, n_train_S) < 2",
            credible_flip="flip and reportable and not train_fragile",
            arm_replicates="at least one credible_flip (logreg primary)"))
    out_delta_json.write_text(json.dumps(delta_prov, indent=2) + "\n")

    protein_cache = BASE / "embeddings/esmc600m_nonbla_protein.npz"
    provenance = dict(
        generated_by="experiments/rescue_law_generalization_eval.py",
        generated_at=datetime.now(timezone.utc).isoformat(),
        preregistered=False,
        controlled_experiment=(
            "phase B of the rescue-law generalization: era-matched family holdouts "
            "outside bla (sul1/sul2/dfrA14, aac(3)-IIe, qnrS1) under the frozen "
            "B2/B3 protocol, beside the cited CTX-M/SHV/TEM arms"),
        red_lines=dict(
            git_commit_push="not performed",
            experiments_log_md="not written",
            existing_split_or_result_dirs=(
                "untouched; all outputs land in results/rescue_law_generalization/"),
            audit_v3="read-only",
            d179y_omega_loop_rule=(
                "not triggered: it constrains bla allele-level training data; these "
                "arms hold out whole non-bla genes and carry no bla alleles")),
        inputs=dict(
            inventory_nonbla=dict(path=str(args.inventory),
                                  sha256=sha256_file(args.inventory)),
            cross_check=dict(path=str(args.cross_check),
                             sha256=sha256_file(args.cross_check)),
            audit_inventory=dict(path=str(args.audit_inventory),
                                 sha256=sha256_file(args.audit_inventory)),
            feasibility_matrix=(dict(path=str(args.feasibility),
                                     sha256=sha256_file(args.feasibility))
                                if args.feasibility.is_file() else None),
            multi_family_replication=dict(path=str(args.multi_family_repl),
                                          sha256=sha256_file(args.multi_family_repl)),
            cited_delta=dict(path=str(args.cited_delta),
                             sha256=sha256_file(args.cited_delta)),
            cited_era_q=dict(path=str(args.cited_era_q),
                             sha256=sha256_file(args.cited_era_q)),
            splits_dir=str(args.splits_dir),
            splits=dict((s, dict(npz=str(args.splits_dir / (s + ".npz")),
                                 npz_sha256=sha256_file(args.splits_dir / (s + ".npz")),
                                 json_sha256=sha256_file(args.splits_dir / (s + ".json"))))
                        for s in arms),
            protein_embedding_cache=(dict(path=str(protein_cache),
                                         sha256=sha256_file(protein_cache))
                                     if protein_cache.is_file() else None)),
        protocol=delta_prov,
        headline_checks=ctx["headline"],
        split_summaries=ctx["split_summaries"],
        verdicts_primary_model=verdicts,
        verdicts_all_models=verdicts_all,
        era_quality=ctx["era_rows"],
        novelty_census=ctx["census"],
        outputs=dict(paired_delta_csv=str(out_delta), replication_csv=str(out_repl),
                     era_quality_csv=str(out_era_q), census_json=str(out_census)))
    out_prov.write_text(json.dumps(provenance, indent=2) + "\n")

    for path in (out_delta, out_delta_json, out_repl, out_era_q, out_census, out_prov):
        digest = sha256_file(path)
        path.with_suffix(path.suffix + ".sha256").write_text(
            digest + "  " + path.name + "\n")

    print("wrote " + str(len(delta)) + " paired-delta rows to " + str(out_delta))
    for v in verdicts:
        print("arm " + str(v["arm"]) + ": " + str(v["n_ok"]) + " OK / "
              + str(v["n_flips"]) + " flips / " + str(v["n_credible_flips"])
              + " credible -> " + str(v["verdict"]))
    return 0


# ---------------------------------------------------------------------------
# Pure-logic self-check (synthetic data only; reads no repository artifact)
# ---------------------------------------------------------------------------


def self_check() -> int:
    labels = pd.DataFrame(dict(
        genome_id=["t1", "t1", "e1", "e1", "e2"],
        species=["Escherichia coli"] * 5,
        drug=["trimethoprim/sulfamethoxazole", "trimethoprim",
              "trimethoprim/sulfamethoxazole", "trimethoprim",
              "trimethoprim/sulfamethoxazole"],
        sir=["R", "S", "R", "S", "S"],
        collection_year=["2010", "2010", "2011", "2011", "2012"],
        families=["sul1", "sul1", "sul2", "sul2", "sul2"],
        holdout_reason=["", "", "", "", ""]))
    sp = dict(train_idx=np.array([0, 1]), test_idx=np.array([2, 4]),
              group_ids=np.array(["t1", "t1", "e1", "e1", "e2"], dtype="<U10"),
              excluded_idx=np.array([3]))
    sul1, sul2 = held_key_of("sul1"), held_key_of("sul2")
    records = dict()
    records["t1"] = {sul1: 1., held_key_of("aac(3)-IIe"): 1.0}
    records["e1"] = {sul2: 1.0, POINT_KIND + ":folP_F28I": 1.0}
    records["e2"] = {sul2: 1.0}

    cen = novelty_census_nonbla(labels, sp, records, {"sul1", "sul2", "dfrA14"}, "sul2")
    assert cen["held_key"] == sul2, cen
    assert cen["n_train_genomes"] == 1 and cen["n_test_genomes"] == 2, cen
    assert cen["train_vocab_keys"] == 2, cen
    assert abs(cen["test_frac_carries_held"] - 1.0) < 1e-12, cen
    assert abs(cen["test_frac_any_oov"] - 1.0) < 1e-12, cen
    assert abs(cen["test_frac_held_is_only_in_space_gene"] - 1.0) < 1e-12, cen
    assert cen["test_median_out_of_space_acquired_genes"] == 0.0, cen
    assert cen["oov_key_counts_top15"][sul2] == 2, cen

    # a held symbol leaking into train must abort: that is not a family holdout
    leak = dict()
    leak["t1"] = {sul2: 1.0}
    leak["e1"] = {sul2: 1.0}
    try:
        novelty_census_nonbla(labels, sp, leak, {"sul1", "sul2"}, "sul2")
    except SystemExit as exc:
        assert "not a family holdout" in str(exc), str(exc)
    else:
        raise AssertionError("train-vocabulary leak did not abort")

    # cross-check guard: drift in the stored audit counts must abort
    counts = dict(acquired_amr_protein=144756, bla_protein=43256,
                  chromosomal_point=58688, bla_promoter_point=681)
    stored = dict(ok=True, checks=dict(audit_row_counts=counts))
    res = check_cross_check(stored, counts)
    assert all(v["ok"] for v in res.values()), res
    try:
        check_cross_check(stored, dict(counts, bla_protein=43257))
    except SystemExit as exc:
        assert "audit_rows_bla_protein" in str(exc), str(exc)
    else:
        raise AssertionError("cross-check drift did not abort")
    try:
        check_cross_check(dict(ok=False, checks=dict(audit_row_counts=counts)), counts)
    except SystemExit as exc:
        assert "cross_check_ok" in str(exc), str(exc)
    else:
        raise AssertionError("cross_check.ok=false did not abort")

    # annotation/verdict kernels come from multi_family_holdout_eval (B2/B3 rules)
    multi = load_script("amr_multi_family_selfcheck",
                        REPO / "experiments/multi_family_holdout_eval.py")
    era = load_script("amr_era_selfcheck", REPO / "experiments/era_matched_eval.py")
    arm = "amg_era_matched_aac-3-iie"
    frame = pd.DataFrame(dict(
        arm=[arm] * 3, model=[PRIMARY_MODEL] * 3,
        species=["Escherichia coli"] * 3,
        drug=["gentamicin", "amikacin", "tobramycin"],
        status=["OK", "OK", "SINGLE_CLASS_TEST"],
        n_train=[800, 800, 800], n_train_R=[400, 400, 400],
        n_test_R=[30, 30, 1], n_test_S=[30, 1, 9],
        auroc_presence=[0.45, 0.9, np.nan], auroc_embedding=[0.8, 0.92, np.nan],
        delta_auroc=[0.35, 0.02, np.nan], delta_ci_lo=[0.1, 0.005, np.nan]))
    ann = multi.annotate_rows(frame, era.reportable_cell)
    assert bool(ann.loc[0, "flip"]) and bool(ann.loc[0, "reportable"]), ann
    assert not bool(ann.loc[0, "train_fragile"]) and bool(ann.loc[0, "credible_flip"])
    assert bool(ann.loc[1, "flip"]) and not bool(ann.loc[1, "reportable"])
    assert not bool(ann.loc[1, "credible_flip"])
    assert not bool(ann.loc[2, "flip"])
    v = multi.arm_verdict(ann, arm)
    assert v["n_ok"] == 2 and v["n_flips"] == 2 and v["n_credible_flips"] == 1, v
    assert v["verdict"] == "replicated", v
    empty = multi.arm_verdict(ann.iloc[:0], arm)
    assert empty["verdict"] == "not_replicated", empty
    print("SELF-CHECK OK")
    return 0


def main(argv: list | None = None) -> int:
    ap = argparse.ArgumentParser(
        description="non-bla era-matched family-holdout rescue eval (21 protocol)")
    ap.add_argument("--arms", default=",".join(ALL_ARMS))
    ap.add_argument("--models", default=",".join(MODELS))
    ap.add_argument("--seeds", default=",".join(str(s) for s in SEEDS))
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    ap.add_argument("--multi-family-repl", type=Path, default=DEFAULT_MULTI_FAMILY_REPL)
    ap.add_argument("--cited-delta", type=Path, default=DEFAULT_CITED_DELTA)
    ap.add_argument("--cited-era-q", type=Path, default=DEFAULT_CITED_ERA_Q)
    ap.add_argument("--family-delta", type=Path, default=DEFAULT_FAMILY_DELTA)
    ap.add_argument("--time-delta", type=Path, default=DEFAULT_TIME_DELTA)
    ap.add_argument("--g4-time", type=Path, default=DEFAULT_G4_TIME)
    ap.add_argument("--cross-check", type=Path, default=DEFAULT_CROSS_CHECK)
    ap.add_argument("--audit-inventory", type=Path, default=DEFAULT_AUDIT_INVENTORY)
    ap.add_argument("--feasibility", type=Path, default=DEFAULT_FEASIBILITY)
    ap.add_argument("--self-check", action="store_true",
                    help="pure-logic self-test; reads no repository artifact")
    args = ap.parse_args(argv)
    if args.self_check:
        return self_check()
    return run(args)


if __name__ == "__main__":
    raise SystemExit(main())
