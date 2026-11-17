"""Pure-logic tests for the ft03 multitask three-seed statistics script.

The presence refit and the bootstrap need numpy/pandas/scikit-learn and the frozen
splits, so they run on the analysis host with real artifacts; everything testable
without them (acceptance gate, RQ5 four-denominator audit, cost records, pinned
constants) is covered here and runs in the light CI environment.
"""
import json
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "experiments"))
import ft03_acceptance as acceptance  # noqa: E402
import ft03_statistics as mod  # noqa: E402

KW = mod.KW
EC = mod.EC


def kw_rows(seed=42):
    """10 Kp genomes: 4 carriers, 6 both-labelled, 2 in the intersection."""
    rows = []
    for i in range(10):
        carrier = i < 4
        both = i in (0, 1, 4, 5, 6, 7)
        rows.append({
            "genome_id": f"kp{i:02d}", "species": KW,
            "carries_excluded_allele": carrier,
            "p_cazavi": 0.9 if i in (0, 4) else 0.1,
            "p_meropenem": 0.1 if i in (0, 4) else 0.9,
            "y_cazavi": (1.0 if i in (1, 5) else 0.0) if both else None,
            "y_meropenem": 0.0 if both else None,
        })
    return rows


def ec_rows(seed=42):
    rows = []
    for i in range(4):
        both = i < 2
        rows.append({
            "genome_id": f"ec{i:02d}", "species": EC,
            "carries_excluded_allele": False,
            "p_cazavi": 0.2, "p_meropenem": 0.8,
            "y_cazavi": 0.0 if both else None,
            "y_meropenem": 1.0 if both else None,
        })
    return rows


def digest(path):
    return acceptance.sha(path)


def write_bundle(root: Path, fold="random", model="esmc-300m", status=None,
                 max_abs=0.0, rtol=0.0) -> Path:
    """Synthetic acceptance bundle with the files verify_acceptance() reads."""
    bundle = root / "acceptance"
    bundle.mkdir(parents=True)
    (bundle / "summary.json").write_text(json.dumps(
        {"status": status or acceptance.ACCEPTED}))
    (bundle / "contract.json").write_text(json.dumps(
        {"fold": fold, "model": model, "seeds": list(mod.SEEDS)}))
    for seed in mod.SEEDS:
        folder = bundle / f"s{seed}" / "repeat_a"
        folder.mkdir(parents=True)
        preds = folder / "predictions.csv"
        preds.write_text("genome_id,y_prob\nG1,0.5\n")
        (bundle / f"s{seed}" / "acceptance.json").write_text(json.dumps({
            "seed": seed, "repeat_passed": True,
            "repeat_comparison": {"passed": True, "max_abs": max_abs, "rtol": rtol},
            "drift_vs_original": {"repeat_a": {"max_abs": 1.0e-4},
                                  "repeat_b": {"max_abs": 1.0e-4}},
            "predictions_sha256": {"repeat_a": digest(preds), "repeat_b": digest(preds)},
        }))
    return bundle


# ---------------------------------------------------------------------------
# pinned constants and small helpers
# ---------------------------------------------------------------------------


def test_statistics_constants_stay_pinned():
    assert mod.SEEDS == (42, 43, 44)
    assert mod.MODELS == ("logreg", "rf", "xgb")
    assert mod.N_BOOT == 10_000 and mod.BOOT_SEED == 42 and mod.MARGIN == 0.01
    assert mod.PANELS == ("all_test", "exclusion_carriers", "both_labelled",
                          "both_labelled_carriers")
    assert mod.HISTORICAL_RQ5[KW]["n_common"] == 21
    assert mod.HISTORICAL_RQ5[KW]["n_carriers"] == 334
    assert mod.HISTORICAL_RQ5[KW]["n_both_labelled"] == 46


def test_cell_of_accepts_both_drug_spellings():
    assert mod.cell_of("Klebsiella pneumoniae|meropenem") == (KW, "meropenem")
    assert mod.cell_of("Klebsiella pneumoniae|piperacillin-tazobactam") == (
        KW, "piperacillin/tazobactam")
    with pytest.raises(ValueError, match="species\\|drug"):
        mod.cell_of("meropenem")


def test_seed_mean_std_uses_sample_std():
    np = pytest.importorskip("numpy")
    mean, std = mod.seed_mean_std([0.9, 0.8, 0.7])
    assert mean == pytest.approx(0.8)
    assert std == pytest.approx(0.1)
    assert np.isfinite(std)
    with pytest.raises(ValueError, match="non-finite"):
        mod.seed_mean_std([float("nan"), 0.5, 0.6])


def test_prepare_out_refuses_a_non_empty_directory(tmp_path):
    out = tmp_path / "stats"
    assert mod.prepare_out(out) == out
    (out / "receipt.json").write_text("{}")
    with pytest.raises(ValueError, match="non-empty"):
        mod.prepare_out(out)


def test_load_ani99_mapping_rechecks_its_provenance(tmp_path):
    tsv = tmp_path / "genome99_cluster.tsv"
    tsv.write_text("clusterA\tg1\nclusterA\tg2\nclusterB\tg3\n")
    prov = tmp_path / "genome99_cluster.provenance.json"
    prov.write_text(json.dumps({"outputs": {"cluster": {"sha256": digest(tsv)}}}))
    assert mod.load_ani99_mapping(tsv) == {"g1": "clusterA", "g2": "clusterA",
                                           "g3": "clusterB"}
    prov.write_text(json.dumps({"outputs": {"cluster": {"sha256": "0" * 64}}}))
    with pytest.raises(ValueError, match="changed"):
        mod.load_ani99_mapping(tsv)
    tsv.write_text("clusterA\tg1\nclusterA\tg1\n")
    prov.write_text(json.dumps({"outputs": {"cluster": {"sha256": digest(tsv)}}}))
    with pytest.raises(ValueError, match="duplicate ANI99"):
        mod.load_ani99_mapping(tsv)


# ---------------------------------------------------------------------------
# RQ5 four-denominator audit
# ---------------------------------------------------------------------------


def test_rq5_panels_keeps_the_four_denominators_separate():
    rows = kw_rows() + ec_rows()
    panels = mod.rq5_panels(rows, KW, 42)
    assert panels["all_test"]["n"] == 10
    assert panels["exclusion_carriers"]["n"] == 4
    assert panels["both_labelled"]["n"] == 6
    assert panels["both_labelled_carriers"]["n"] == 2
    # predicted CAZ-AVI R / meropenem S: kp00 (carrier) and kp04 (non-carrier)
    assert panels["all_test"]["n_pred_RS"] == 2
    assert panels["exclusion_carriers"]["n_pred_RS"] == 1
    assert panels["both_labelled"]["n_pred_RS"] == 2
    assert panels["both_labelled_carriers"]["n_pred_RS"] == 1
    # observed R/S: kp01 (carrier) and kp05 (non-carrier)
    assert panels["all_test"]["n_obs_true_RS"] == 2
    assert panels["exclusion_carriers"]["n_obs_true_RS"] == 1
    assert panels["both_labelled_carriers"]["n_obs_true_RS"] == 1
    # the carrier denominator is never replaced by the both-labelled one
    assert panels["exclusion_carriers"]["n"] != panels["both_labelled"]["n"]


def test_rq5_panels_ec_has_no_carriers():
    panels = mod.rq5_panels(ec_rows(), EC, 42)
    assert panels["all_test"]["n"] == 4
    assert panels["exclusion_carriers"]["n"] == 0
    assert panels["both_labelled"]["n"] == 2
    assert panels["both_labelled_carriers"]["n"] == 0
    assert math_is_nan(panels["exclusion_carriers"]["prop_pred_RS"])


@pytest.mark.parametrize("species,expected", [
    (KW, {"all_test": 6, "exclusion_carriers": 2,
          "both_labelled": 6, "both_labelled_carriers": 2}),
    (EC, {"all_test": 2, "exclusion_carriers": 0,
          "both_labelled": 2, "both_labelled_carriers": 0}),
])
@pytest.mark.parametrize("mode", ["seed", "ensemble"])
def test_rq5_observed_count_belongs_to_each_panel_and_ensemble(species, expected, mode):
    rows = kw_rows() + ec_rows()
    panels = mod.rq5_panels(rows, species, 42)
    ensemble = mod.rq5_ensemble({seed: rows for seed in mod.SEEDS})
    for name, count in expected.items():
        panel = panels[name] if mode == "seed" else ensemble[(species, name)]
        assert panel["n_obs_both_labels"] == count
        assert 0 <= panel["n_obs_true_RS"] <= count <= panel["n"]


def math_is_nan(value):
    import math
    return isinstance(value, float) and math.isnan(value)


def test_rq5_ensemble_uses_mean_probability_across_seeds():
    rows_by_seed = {}
    for offset, seed in enumerate(mod.SEEDS):
        rows = []
        for i in range(4):
            # kp00 crosses 0.5 only after averaging the three seeds
            p = [0.9, 0.6, 0.3][offset] if i == 0 else 0.1
            rows.append({"genome_id": f"kp{i:02d}", "species": KW,
                         "carries_excluded_allele": i < 2,
                         "p_cazavi": p, "p_meropenem": 0.1,
                         "y_cazavi": 1.0, "y_meropenem": 0.0})
        rows_by_seed[seed] = rows
    ensemble = mod.rq5_ensemble(rows_by_seed)
    assert ensemble[(KW, "all_test")]["n"] == 4
    assert ensemble[(KW, "all_test")]["n_pred_RS"] == 1
    assert ensemble[(KW, "exclusion_carriers")]["n"] == 2
    assert ensemble[(KW, "exclusion_carriers")]["n_pred_RS"] == 1
    assert ensemble[(KW, "all_test")]["seed"] == "ensemble"


def test_rq5_ensemble_requires_every_seed():
    rows = kw_rows()
    with pytest.raises(ValueError, match="every seed"):
        mod.rq5_ensemble({42: rows, 43: rows})


def test_load_joint_reconciles_species_and_rejects_bad_rows(tmp_path):
    path = tmp_path / "joint_cazavi_meropenem_random.csv"
    header = ("outer_fold,seed,species,genome_id,group_id,carries_excluded_allele,"
              "p_cazavi,p_meropenem,y_cazavi,y_meropenem\n")
    path.write_text(header
                    + "random,42,Klebsiella pneumoniae,kp1,G,True,0.9,0.1,1.0,0.0\n"
                    + "random,42,Escherichia coli,kp1,G,True,0.9,0.1,1.0,0.0\n")
    kept, dropped = mod.load_joint(path, "random", 42, {"kp1": KW})
    assert len(kept) == 1 and dropped == ["kp1"]
    assert kept[0]["carries_excluded_allele"] is True
    assert kept[0]["y_cazavi"] == 1.0
    path.write_text(header
                    + "random,43,Klebsiella pneumoniae,kp1,G,True,0.9,0.1,1.0,0.0\n")
    with pytest.raises(ValueError, match="outer_fold/seed mismatch"):
        mod.load_joint(path, "random", 42, {"kp1": KW})


# ---------------------------------------------------------------------------
# cost
# ---------------------------------------------------------------------------


def test_parse_cost_records_reads_tsv_and_driver_logs(tmp_path):
    tsv = tmp_path / "seed_runs.tsv"
    tsv.write_text("random\tmeropenem\t42\t0\t1200\n"
                   "random\tmeropenem\t43\t0\t1300\n")
    log = tmp_path / "driver.log"
    log.write_text("noise\n==== END ft03_s44 rc=0 wall=1400s 2026-11-15T10:00:00+0800\n"
                   "==== END ft03_s42 rc=1 wall=30s 2026-11-15T11:00:00+0800\n")
    records = mod.parse_cost_records(tsv, "random") + mod.parse_cost_records(log, "random")
    assert sorted((r["seed"], r["rc"], r["wall_seconds"]) for r in records) == [
        (42, 0, 1200), (42, 1, 30), (43, 0, 1300), (44, 0, 1400)]
    rows, summary = mod.cost_rows(records)
    fitted = {r["seed"]: r for r in rows if r["status"] == "FITTED"}
    assert sorted(fitted) == [42, 43, 44]
    assert summary["n_fitted"] == 3 and summary["n_failed_retained"] == 1
    assert summary["total_wall_seconds"] == 1200 + 1300 + 1400
    assert summary["n_slots"] == 3
    assert any(r["status"] == "FAILED_RETAINED" and r["seed"] == 42 for r in rows)


def test_cost_rows_keeps_missing_seeds_as_unavailable():
    rows, summary = mod.cost_rows([], seeds=(42, 43, 44))
    assert all(r["status"] == "UNAVAILABLE" for r in rows)
    assert summary["n_fitted"] == 0 and summary["total_wall_hours"] is None
    assert summary["n_unavailable"] == 3


def test_cost_rows_rejects_an_ambiguous_fitted_wall_clock():
    records = [{"seed": 42, "rc": 0, "wall_seconds": 100, "source": "a", "record": "a"},
               {"seed": 42, "rc": 0, "wall_seconds": 200, "source": "b", "record": "b"}]
    with pytest.raises(ValueError, match="ambiguous fitted wall clock"):
        mod.cost_rows(records)


def test_parse_cost_records_ignores_unrelated_files(tmp_path):
    missing = tmp_path / "absent.tsv"
    assert mod.parse_cost_records(missing, "random") == []
    other = tmp_path / "other.log"
    other.write_text("nothing to see\n")
    assert mod.parse_cost_records(other, "random") == []


# ---------------------------------------------------------------------------
# acceptance gate
# ---------------------------------------------------------------------------


def test_verify_acceptance_reads_a_passing_bundle(tmp_path):
    bundle = write_bundle(tmp_path)
    audit = mod.verify_acceptance(bundle, "random", "esmc-300m")
    assert audit["status"] == acceptance.ACCEPTED
    assert sorted(audit["seeds"]) == list(mod.SEEDS)
    assert audit["seeds"][42]["repeat_max_abs"] == 0.0
    assert audit["seeds"][42]["repeat_a_path"].endswith("predictions.csv")


def test_verify_acceptance_fails_closed(tmp_path):
    failing = write_bundle(tmp_path / "a", status="FT03_REPEAT_FAILED_RETAINED")
    with pytest.raises(ValueError, match="not accepted|acceptance status"):
        mod.verify_acceptance(failing, "random", "esmc-300m")
    other_fold = write_bundle(tmp_path / "b", fold="time")
    with pytest.raises(ValueError, match="another fold"):
        mod.verify_acceptance(other_fold, "random", "esmc-300m")
    coarse = write_bundle(tmp_path / "c", max_abs=2e-6)
    with pytest.raises(ValueError, match="max_abs"):
        mod.verify_acceptance(coarse, "random", "esmc-300m")
    nonzero_rtol = write_bundle(tmp_path / "d", rtol=1e-3)
    with pytest.raises(ValueError, match="rtol"):
        mod.verify_acceptance(nonzero_rtol, "random", "esmc-300m")


def test_verify_acceptance_detects_a_rewritten_repeat(tmp_path):
    bundle = write_bundle(tmp_path)
    preds = bundle / "s43" / "repeat_a" / "predictions.csv"
    preds.write_text("genome_id,y_prob\nG1,0.6\n")
    with pytest.raises(ValueError, match="changed after acceptance"):
        mod.verify_acceptance(bundle, "random", "esmc-300m")


def test_verify_acceptance_requires_the_per_seed_files(tmp_path):
    bundle = write_bundle(tmp_path)
    (bundle / "s44" / "acceptance.json").unlink()
    with pytest.raises(ValueError, match="per-seed acceptance"):
        mod.verify_acceptance(bundle, "random", "esmc-300m")
    empty = tmp_path / "empty"
    empty.mkdir()
    with pytest.raises(ValueError, match="bundle incomplete"):
        mod.verify_acceptance(empty, "random", "esmc-300m")


def test_unevaluable_statuses_stay_in_the_denominator():
    assert set(mod.UNEVALUABLE_STATUSES) == {
        "SINGLE_CLASS_TEST", "NO_DATA", "UNAVAILABLE_TRAIN", "NO_ALLELES"}
    assert "OK" not in mod.UNEVALUABLE_STATUSES


def test_cost_legacy_and_new_tsv_filter_other_folds(tmp_path):
    path = tmp_path / "cost.tsv"
    path.write_text("random\t42\t0\t14810\nfamily\t42\t0\t200\n"
                    "time\tall19\t42\t0\t300\nrandom\tall19\t43\t7\t20\n")
    rows = mod.parse_cost_records(path, "random")
    assert [(r["seed"], r["rc"], r["wall_seconds"]) for r in rows] == [
        (42, 0, 14810), (43, 7, 20)]
    assert mod.cost_rows(rows)[1]["total_wall_seconds"] == 14810


def test_cost_mixed_driver_log_filters_other_folds(tmp_path):
    path = tmp_path / "driver.log"
    path.write_text("==== END TRAIN random seed42 rc=0 wall=100s now\n"
                    "==== END TRAIN family seed42 rc=0 wall=200s now\n"
                    "==== END train_time_s42 rc=0 wall=300s now\n")
    assert [r["wall_seconds"] for r in mod.parse_cost_records(path, "family")] == [200]


@pytest.mark.parametrize('fold', ['random', 'family', 'time', 'genome_clonal'])
def test_primary_bootstrap_keeps_the_frozen_split_groups(fold):
    unit = 'cluster_id' if fold == 'genome_clonal' else 'genome_id'
    # Four observations in two clones remain two primary units, not four genomes.
    groups = ['clone_a', 'clone_a', 'clone_b', 'clone_b'] if unit == 'cluster_id' else ['a', 'b', 'c', 'd']
    ani = ['near_a', 'near_a', 'near_a', 'near_b']
    specs = mod.bootstrap_group_specs(fold, unit, groups, ani)
    assert specs[0][0] == unit and specs[0][1] is groups
    assert specs[1][0] == 'ani99' and specs[1][1] is ani
    assert len(set(specs[0][1])) == (2 if unit == 'cluster_id' else 4)
    wrong = 'genome_id' if unit == 'cluster_id' else 'cluster_id'
    with pytest.raises(ValueError, match='primary bootstrap unit must stay'):
        mod.bootstrap_group_specs(fold, wrong, groups, ani)


def test_bootstrap_group_contract_rejects_unknown_or_unaligned_populations():
    with pytest.raises(ValueError, match='unknown bootstrap fold'):
        mod.primary_bootstrap_unit('other', 'genome_id')
    for groups, ani in [([], []), (['a'], []), (['a'], ['a', 'b'])]:
        with pytest.raises(ValueError, match='same nonempty population'):
            mod.bootstrap_group_specs('genome_clonal', 'cluster_id', groups, ani)


def test_clonal_statistics_cli_and_costs_keep_separate_fold(tmp_path):
    args = mod.build_parser().parse_args([
        '--fold', 'genome_clonal', '--acceptance', str(tmp_path / 'accepted'),
        '--out', str(tmp_path / 'stats')])
    assert args.fold == 'genome_clonal'
    path = tmp_path / 'seed_runs.tsv'
    path.write_text('genome_clonal\tall19\t42\t0\t200\nrandom\tall19\t42\t0\t300\n')
    records = mod.parse_cost_records(path, args.fold)
    assert len(records) == 1 and records[0]['wall_seconds'] == 200
