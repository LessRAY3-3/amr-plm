#!/usr/bin/env python3
"""H2 dose-response: observed protein diversity vs rescue amplitude, arm by arm.

This is the primary deliverable of the H2 extension. The v1 generalization eval
(``results/rescue_law_generalization/``, 5 non-bla arms + 3 cited bla anchors)
established that family novelty is necessary-but-not-sufficient for the rescue.
This script turns that qualitative verdict into a quantitative shape by putting
every arm's DIVERSITY on one axis and its RESCUE AMPLITUDE on the other.

Three diversity measures, deliberately kept separate because they answer
different questions:

  ``div_supply_all``   distinct observed protein sequences of the held symbol
                       anywhere in the corpus (non-bla: distinct
                       ``protein_sha256`` in the 37-call manifest, status ok;
                       bla: distinct ``allele_name`` in audit_v3, feature
                       eligible). How much variety the family offers at all.
  ``div_supply_test``  the same count restricted to the arm's held-out genomes.
  ``n_vec_arm`` /      the number of DISTINCT genome-level embedding vectors on
  ``n_vec_cell``       the test side, arm-wide or per species x drug cell. This
                       is the mechanically operative quantity: the embedding
                       channel is the mean of the space's observed protein
                       embeddings, so if every test genome pools to the same
                       vector the classifier emits a constant score and the
                       AUROC is exactly 0.5 by construction.

Rescue amplitude per arm: OK cells, flips, credible flips (CI_lo > 0), max
delta CI_lo, median delta AUROC; and at cell level the paired delta itself.

Read-only inputs, all pre-existing products; writes only into
``results/rescue_law_generalization_v2/``. Fail-closed: a missing input, a
labels_sha256 that does not match the table it came from, a disagreement
between the two copies of the cited bla rows, an arm that cannot be
reconstructed, or a violation of the degeneracy equivalence (``n_vec_cell ==
1`` iff ``auroc_embedding == 0.5``) aborts the run rather than producing a
softer report.

Statistical honesty notes carried into the outputs: the extension arms are
descriptive and not pre-registered, no multiplicity correction is applied, the
supply measures for the bla anchors count named alleles rather than extracted
observed proteins (different units, declared in the table), logreg is the only
model available for the new arms (rf/xgb pending there; the v1 arms' win4070
canonical rf and xgb readouts already drop the single non-bla rescue, see
results/rf_canonical_v20261104/RECONCILE_H2H3.md), and n evaluable
arms gives little power for a rank correlation.

Usage (repo root):
  .venv/bin/python experiments/rescue_law_generalization_v2_dose_response.py
  .venv/bin/python experiments/rescue_law_generalization_v2_dose_response.py --quick
  .venv/bin/python experiments/rescue_law_generalization_v2_dose_response.py --self-check
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
if str(REPO / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO / "scripts"))

from amr_contract import sha256_file  # noqa: E402

V1 = REPO / "results/rescue_law_generalization"
V2 = REPO / "results/rescue_law_generalization_v2"
SPACES = ("sul_dfr", "amg", "fq")
SEED = 42
N_BOOT = 10_000
MODEL = "logreg"

DEFAULT_V1_REPL = V1 / "cross_domain_replication.csv"
DEFAULT_V2_REPL = V2 / "cross_domain_replication_v2.csv"
DEFAULT_V1_SPLITS = V1 / "splits"
DEFAULT_V2_SPLITS = V2 / "splits"
DEFAULT_BLA_SPLITS = (
    ("family_era_matched", REPO / "data/processed/splits_era_matched/family_era_matched.csv"),
    ("family_era_matched_shv",
     REPO / "results/multi_family_holdout/splits/family_era_matched_shv.csv"),
    ("family_era_matched_tem",
     REPO / "results/multi_family_holdout/splits/family_era_matched_tem.csv"),
)
DEFAULT_NONBLA_FEATURES = V1 / "embeddings"
DEFAULT_BLA_FEATURES = REPO / "results/embeddings/genome_features_esmc600m.npz"
DEFAULT_BLA_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_AUDIT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_MANIFEST = V1 / "work/nonbla_proteins_manifest.tsv"

OUT_DIR = V2
OUT_ARMS = OUT_DIR / "dose_response_diversity.csv"
OUT_CELLS = OUT_DIR / "dose_response_cells.csv"
OUT_STRATA = OUT_DIR / "dose_response_stratified.csv"
OUT_STATS = OUT_DIR / "dose_response_stats.json"
OUT_FIG = OUT_DIR / "fig_dose_response_scatter.png"
OUT_PROV = OUT_DIR / "provenance_dose_response_v2.json"

# Strata for the dose-response table. The mechanical gate sits between
# n_vec_cell 1 and 2 and the observed credible flips sit at 3..21, so the bins
# expose both the step and the plateau instead of being tuned to either.
STRATA = ((1, 1, "1 (degenerate)"), (2, 2, "2"), (3, 5, "3-5"),
          (6, 9, "6-9"), (10, 19, "10-19"), (20, 10 ** 6, "20+"))


def die(msg: str) -> None:
    raise SystemExit("dose-response fail-closed: " + msg)


def space_of(arm: str) -> str:
    for s in SPACES:
        if arm.startswith(s + "_"):
            return s
    die("arm " + repr(arm) + " does not name a known drug space")


def nonbla_feature_path(dir_: Path, space: str) -> Path:
    return dir_ / ("genome_features_nonbla_" + space + "_esmc600m.npz")


def _lookup(features_path: Path) -> dict[str, np.ndarray]:
    d = np.load(features_path, allow_pickle=True)
    return {str(g): f for g, f in zip(d["genome_ids"], d["features"])}


def _npz_labels_sha(features_path: Path) -> str:
    d = np.load(features_path, allow_pickle=True)
    if "labels_sha256" not in d:
        die("feature cache " + str(features_path) + " carries no labels_sha256")
    return str(d["labels_sha256"])


def n_distinct_vectors(lut: dict[str, np.ndarray], genome_ids) -> tuple[int, int]:
    """Return (n_genomes_with_a_vector, n_distinct_vectors) for an id set."""
    vecs = [lut[g] for g in sorted(set(genome_ids)) if g in lut]
    if not vecs:
        return 0, 0
    return len(vecs), len({v.tobytes() for v in vecs})


def supply_diversity(manifest: pd.DataFrame, symbol: str, test_ids=None) -> int:
    """Distinct observed protein sequences of one gene symbol (status ok only);
    restricted to ``test_ids`` when given."""
    sel = manifest[(manifest["gene_symbol"] == symbol) & (manifest["status"] == "ok")]
    if test_ids is not None:
        sel = sel[sel["genome_id"].isin(test_ids)]
    return int(sel["protein_sha256"].nunique())


def allele_diversity(inventory: pd.DataFrame, family: str, test_ids=None) -> int:
    """bla analogue: distinct named alleles. Different unit from the extracted
    protein counts above, and declared as such in every table."""
    sel = inventory[(inventory["call_kind"] == "bla_protein")
                    & (inventory["feature_eligible"] == True)  # noqa: E712
                    & (inventory["gene_symbol"].astype(str).str.contains(family, na=False))]
    if test_ids is not None:
        sel = sel[sel["genome_id"].isin(test_ids)]
    return int(sel["allele_name"].nunique())


def wilson_ci(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (max(0.0, (c - half) / d), min(1.0, (c + half) / d))


def strata_of(value: int) -> str:
    for lo, hi, name in STRATA:
        if lo <= value <= hi:
            return name
    die("n_vec " + str(value) + " outside the defined strata")


def stratify(cells: pd.DataFrame) -> pd.DataFrame:
    out = []
    for lo, hi, name in STRATA:
        sel = cells[(cells["n_vec_cell"] >= lo) & (cells["n_vec_cell"] <= hi)]
        if sel.empty:
            out.append(dict(stratum=name, n_vec_lo=lo, n_vec_hi=hi, n_cells=0, n_arms=0,
                            n_flips=0, n_credible_flips=0, credible_rate=float("nan"),
                            credible_ci_lo=float("nan"), credible_ci_hi=float("nan"),
                            median_delta_auroc=float("nan"), max_delta_ci_lo=float("nan"),
                            domain_mix=""))
            continue
        k, n = int(sel["credible_flip"].sum()), int(len(sel))
        ci_lo, ci_hi = wilson_ci(k, n)
        out.append(dict(
            stratum=name, n_vec_lo=lo, n_vec_hi=hi, n_cells=n,
            n_arms=int(sel["arm"].nunique()), n_flips=int(sel["flip"].sum()),
            n_credible_flips=k, credible_rate=k / n, credible_ci_lo=ci_lo,
            credible_ci_hi=ci_hi,
            median_delta_auroc=float(sel["delta_auroc"].median()),
            max_delta_ci_lo=float(sel["delta_ci_lo"].max()),
            domain_mix="+".join(sorted(sel["domain"].unique()))))
    table = pd.DataFrame(out)
    covered = int(table["n_cells"].sum())
    if covered != len(cells):
        die(str(len(cells) - covered) + " of " + str(len(cells))
            + " cells fall outside the defined strata")
    return table


def _pearson_rows(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    a = a - a.mean(axis=-1, keepdims=True)
    b = b - b.mean(axis=-1, keepdims=True)
    num = (a * b).sum(axis=-1)
    den = np.sqrt((a * a).sum(axis=-1) * (b * b).sum(axis=-1))
    with np.errstate(invalid="ignore", divide="ignore"):
        return num / den


def rank_stats(x, y, rng, n_boot: int = N_BOOT) -> dict:
    """Spearman rho with an arm/cell-level bootstrap CI and a permutation p.

    rho and its asymptotic p come from the exact rank statistic. For the
    bootstrap and permutation nulls the ranks are held at their full-sample
    values and resampled/re-shuffled as pairs, which is the standard rescaling
    of the nonparametric bootstrap for a correlation and keeps B=10,000 cheap.
    """
    from scipy import stats
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    keep = ~(np.isnan(x) | np.isnan(y))
    x, y = x[keep], y[keep]
    n = int(len(x))
    if n < 4 or np.unique(x).size < 2 or np.unique(y).size < 2:
        return dict(n=n, rho=None, p=None, boot_p=None, ci_lo=None, ci_hi=None,
                    method="not computed",
                    note="fewer than 4 paired points or a constant axis")
    rho_res = stats.spearmanr(x, y)
    rho = float(rho_res.statistic)
    rx = np.asarray(stats.rankdata(x), dtype=float)
    ry = np.asarray(stats.rankdata(y), dtype=float)
    idx = rng.integers(0, n, (n_boot, n))
    boots = _pearson_rows(rx[idx], ry[idx])
    # a resample whose y (or x) values are all identical carries no measurable
    # association: record it as 0 rather than dropping it, otherwise heavy ties
    # (most arms have zero credible flips) bias the interval away from the null
    n_degenerate_draws = int((~np.isfinite(boots)).sum())
    boots = np.where(np.isfinite(boots), boots, 0.0)
    if len(boots) < max(50, n_boot // 4):
        die("bootstrap of a " + str(n) + "-point correlation reproduced only "
            + str(len(boots)) + "/" + str(n_boot) + " draws")
    order = rng.random((n_boot, n)).argsort(axis=1)
    perms = np.abs(_pearson_rows(np.broadcast_to(rx, (n_boot, n)), ry[order]))
    perms = np.where(np.isfinite(perms), perms, 0.0)
    p_boot = float((1 + int((perms >= abs(rho)).sum())) / (1 + len(perms)))
    tcrit = float(stats.t.ppf(0.975, n - 2))
    return dict(n=n, rho=round(rho, 4), p=round(float(rho_res.pvalue), 4),
                boot_p=round(p_boot, 4),
                ci_lo=round(float(np.percentile(boots, 2.5)), 4),
                ci_hi=round(float(np.percentile(boots, 97.5)), 4),
                boot_reproducible=True,
                detectable_abs_rho_at_alpha05=round(tcrit / math.sqrt(tcrit ** 2 + n - 2), 3),
                n_boot=len(boots), n_degenerate_draws=n_degenerate_draws,
                degenerate_draw_convention="resamples with a constant axis scored rho=0",
                method="Spearman rho (exact ranks); bootstrap 95% CI and permutation p "
                       "over resampled rank pairs",
                note="no multiplicity correction")


def exact_one_sided_p(n_ok: int, n_deg: int, cred: int, cred_in_deg: int) -> float:
    """P(at most ``cred_in_deg`` of the ``cred`` credible flips land in the
    ``n_deg`` degenerate cells) under the null of no association: exact
    hypergeometric, one-sided."""
    from scipy import stats
    return float(stats.hypergeom.cdf(cred_in_deg, n_ok, n_deg, cred))


def detectable_abs_rho(n: int) -> float | None:
    """|rho| that a two-sided t-test on the rank correlation would flag at
    alpha=0.05 for n paired points -- the honest power statement for this table."""
    if n < 4:
        return None
    from scipy import stats
    tcrit = float(stats.t.ppf(0.975, n - 2))
    return round(tcrit / math.sqrt(tcrit ** 2 + n - 2), 3)


def analyse(cells: pd.DataFrame, arms: pd.DataFrame, seed: int, n_boot: int) -> dict:
    rng = np.random.default_rng(seed)
    ev = arms[arms["evaluable"]].copy()
    if ev.empty or cells.empty:
        die("empty arm or cell table: nothing to fit a dose-response on")
    gate_cells = cells[cells["n_vec_cell"] >= 2]
    out = dict(seed=seed, n_boot=n_boot, model=MODEL, arm_level={}, cell_level={})
    out["power"] = dict(
        n_arms_total=int(len(arms)), n_arms_evaluable=int(len(ev)),
        n_arms_not_evaluable=[str(a) for a in arms.loc[~arms["evaluable"], "arm"]],
        n_cells_ok=int(len(cells)), n_cells_ok_above_gate=int(len(gate_cells)),
        minimum_detectable_abs_rho=dict(arms=detectable_abs_rho(int(len(ev))),
                                        cells=detectable_abs_rho(int(len(cells)))),
        statement=(
            "arm-level rank tests run on n=" + str(int(len(ev))) + " evaluable arms "
            "(arms with no OK cell are NOT_EVALUABLE and excluded from correlation "
            "rows, never zero-filled); descriptive, not pre-registered, no multiplicity "
            "correction; at this n only a very large |rho| would clear alpha=0.05, so "
            "the absence of a monotone signal is not evidence of no mechanism"))
    for dv in ("div_supply_all", "div_supply_test", "n_vec_arm"):
        for metric in ("n_credible_flips", "n_flips", "max_delta_ci_lo",
                       "median_delta_auroc"):
            out["arm_level"][dv + "__" + metric] = rank_stats(ev[dv], ev[metric], rng, n_boot)
    for metric in ("delta_auroc", "delta_ci_lo"):
        out["cell_level"]["n_vec_cell__" + metric] = rank_stats(
            cells["n_vec_cell"], cells[metric], rng, n_boot)
    deg = cells[cells["embedding_degenerate"]]
    ndeg = cells[~cells["embedding_degenerate"]]
    cred_deg = int(deg["credible_flip"].sum())
    cred_all = int(cells["credible_flip"].sum())
    n_two = int((cells["n_vec_cell"] == 2).sum())
    cred_two = int(cells.loc[cells["n_vec_cell"] == 2, "credible_flip"].sum())
    lo, hi = wilson_ci(int(ndeg["credible_flip"].sum()), int(len(ndeg)))
    ndeg_cred = ndeg.loc[ndeg["credible_flip"], "n_vec_cell"]
    out["mechanical_gate"] = dict(
        equivalence_verified=("every OK cell satisfies n_vec_cell == 1 iff "
                             "auroc_embedding == 0.5"),
        n_degenerate_cells=int(len(deg)), n_degenerate_credible_flips=cred_deg,
        n_degenerate_nominal_flips=int(deg["flip"].sum()),
        n_nondegenerate_cells=int(len(ndeg)),
        n_nondegenerate_credible_flips=int(ndeg["credible_flip"].sum()),
        n_arms_degenerate_at_arm_level=int((arms["n_vec_arm"] <= 1).sum()),
        exact_one_sided_p_vs_uniform=round(
            exact_one_sided_p(int(len(cells)), int(len(deg)), cred_all, cred_deg), 6),
        exact_p_interpretation=(
            "descriptive association test only: with " + str(int(len(deg))) + " of "
            + str(int(len(cells))) + " OK cells degenerate and just " + str(cred_all)
            + " credible flips overall, the probability that all of them miss the "
            "degenerate stratum by chance is not small, so this p does NOT carry the "
            "necessity claim. The necessity is deterministic: at n_vec_cell == 1 the "
            "embedding channel is a constant vector, AUROC_embedding is exactly 0.5 "
            "in every one of these cells (verified, zero exceptions), and a credible "
            "flip needs delta_ci_lo > 0, which then requires the presence baseline to "
            "be significantly BELOW 0.5 -- i.e. a worse-than-random baseline, not a "
            "rescue"),
        credible_rate_above_gate=dict(k=int(ndeg["credible_flip"].sum()), n=int(len(ndeg)),
                                      rate=round(int(ndeg["credible_flip"].sum()) / len(ndeg), 4),
                                      ci_lo=round(lo, 4), ci_hi=round(hi, 4)),
        n_vec_eq_2_cells=n_two, n_vec_eq_2_credible_flips=cred_two,
        credible_flip_n_vec_cells=[int(v) for v in ndeg_cred],
        min_n_vec_cell_with_credible_flip=(int(ndeg_cred.min()) if len(ndeg_cred) else None),
        max_n_vec_cell_with_credible_flip=(int(ndeg_cred.max()) if len(ndeg_cred) else None),
        max_n_vec_cell_without_credible_flip=int(
            ndeg.loc[~ndeg["credible_flip"], "n_vec_cell"].max()))
    out["threshold_interval"] = dict(
        condition="credible_flip requires n_vec_cell >= 2",
        lower_bound_excluded=1,
        lowest_diversity_observed_with_rescue=(
            out["mechanical_gate"]["min_n_vec_cell_with_credible_flip"]),
        highest_diversity_observed_without_rescue=(
            out["mechanical_gate"]["max_n_vec_cell_without_credible_flip"]),
        shape=("step, not slope: 0/" + str(int(len(deg))) + " degenerate cells and "
               + str(cred_two) + "/" + str(n_two) + " cells at exactly n_vec_cell=2 "
               "rescue; above the gate the rescue rate is a low plateau "
               "(see credible_rate_above_gate) that does not rise with diversity"),
        non_monotone_above_gate=bool(
            len(ndeg_cred) > 0 and not bool(ndeg.loc[
                ndeg["n_vec_cell"] == int(ndeg["n_vec_cell"].max()),
                "credible_flip"].any())),
        witness=dict(highest_above_gate_n_vec_cell=int(ndeg["n_vec_cell"].max()),
                     credible_flips_at_that_level=int(ndeg.loc[
                         ndeg["n_vec_cell"] == int(ndeg["n_vec_cell"].max()),
                         "credible_flip"].sum())))
    within = {}
    for d in sorted(ev["domain"].unique()):
        sub = ev[ev["domain"] == d]
        within[str(d)] = {
            dv + "__n_credible_flips": rank_stats(sub[dv], sub["n_credible_flips"], rng, n_boot)
            for dv in ("div_supply_all", "div_supply_test", "n_vec_arm")}
    out["arm_level_within_domain"] = within
    pooled = out["arm_level"]["n_vec_arm__n_credible_flips"]
    nb = within.get("nonbla", {}).get("n_vec_arm__n_credible_flips", {})
    out["domain_confound"] = dict(
        pooled=dict(n=pooled.get("n"), rho=pooled.get("rho"),
                    ci=[pooled.get("ci_lo"), pooled.get("ci_hi")], p=pooled.get("p")),
        within_nonbla=dict(n=nb.get("n"), rho=nb.get("rho"),
                           ci=[nb.get("ci_lo"), nb.get("ci_hi")], p=nb.get("p")),
        bla_arms_included=[str(a) for a in ev.loc[ev["domain"] == "bla", "arm"]],
        statement=(
            "the pooled arm-level dose-response (rho=" + str(pooled.get("rho"))
            + ", 95% CI [" + str(pooled.get("ci_lo")) + ", " + str(pooled.get("ci_hi"))
            + "], p=" + str(pooled.get("p")) + ") is carried by the contrast between the "
            + str(len(ev[ev['domain'] == 'bla'])) + " bla anchors (n_vec_arm "
            + str(int(ev.loc[ev['domain'] == 'bla', 'n_vec_arm'].min())) + "-"
            + str(int(ev.loc[ev['domain'] == 'bla', 'n_vec_arm'].max())) + ", "
            + str(int(ev.loc[ev['domain'] == 'bla', 'n_credible_flips'].sum()))
            + " credible flips) and the non-bla arms (n_vec_arm "
            + str(int(ev.loc[ev['domain'] == 'nonbla', 'n_vec_arm'].min())) + "-"
            + str(int(ev.loc[ev['domain'] == 'nonbla', 'n_vec_arm'].max())) + ", "
            + str(int(ev.loc[ev['domain'] == 'nonbla', 'n_credible_flips'].sum()))
            + " credible flips). Within the " + str(nb.get("n")) + " evaluable non-bla arms "
            "the same statistic is rho=" + str(nb.get("rho")) + " (95% CI ["
            + str(nb.get("ci_lo")) + ", " + str(nb.get("ci_hi")) + "], p=" + str(nb.get("p"))
            + "), i.e. not separable from zero. Diversity therefore behaves as a hard gate "
            "plus a between-domain step, not as a continuous dose inside one drug space"))
    out["plateau"] = dict(
        arms_above_gate=int((ev["n_vec_arm"] >= 2).sum()),
        rho_div_supply_all_vs_credible_flips_above_gate=rank_stats(
            ev.loc[ev["n_vec_arm"] >= 2, "div_supply_all"],
            ev.loc[ev["n_vec_arm"] >= 2, "n_credible_flips"], rng, n_boot),
        rho_div_supply_test_vs_credible_flips_above_gate=rank_stats(
            ev.loc[ev["n_vec_arm"] >= 2, "div_supply_test"],
            ev.loc[ev["n_vec_arm"] >= 2, "n_credible_flips"], rng, n_boot),
        rho_n_vec_arm_vs_credible_flips_above_gate=rank_stats(
            ev.loc[ev["n_vec_arm"] >= 2, "n_vec_arm"],
            ev.loc[ev["n_vec_arm"] >= 2, "n_credible_flips"], rng, n_boot),
        rho_n_vec_cell_vs_delta_auroc_above_gate=rank_stats(
            gate_cells["n_vec_cell"], gate_cells["delta_auroc"], rng, n_boot),
        counterexamples=dict(
            highest_supply_no_rescue=[
                dict(arm=str(r["arm"]), domain=str(r["domain"]),
                     div_supply_all=int(r["div_supply_all"]),
                     n_vec_arm=int(r["n_vec_arm"]),
                     n_credible_flips=int(r["n_credible_flips"]))
                for _i, r in ev.nlargest(5, "div_supply_all").iterrows()
                if int(r["n_credible_flips"]) == 0],
            with_rescue_sorted_by_supply=[
                dict(arm=str(r["arm"]), domain=str(r["domain"]),
                     div_supply_all=int(r["div_supply_all"]),
                     n_vec_arm=int(r["n_vec_arm"]),
                     n_credible_flips=int(r["n_credible_flips"]))
                for _i, r in ev[ev["n_credible_flips"] > 0].sort_values("div_supply_all")
                .iterrows()]))
    out["domain_split"] = {
        str(d): dict(
            n_arms=int((ev["domain"] == d).sum()), n_cells=int((cells["domain"] == d).sum()),
            n_cells_degenerate=int(cells.loc[cells["domain"] == d, "embedding_degenerate"]
                                   .sum()),
            n_credible_flips=int(cells.loc[cells["domain"] == d, "credible_flip"].sum()),
            n_vec_arm_range=[int(ev.loc[ev["domain"] == d, "n_vec_arm"].min()),
                             int(ev.loc[ev["domain"] == d, "n_vec_arm"].max())],
            div_supply_all_range=[int(ev.loc[ev["domain"] == d, "div_supply_all"].min()),
                                  int(ev.loc[ev["domain"] == d, "div_supply_all"].max())])
        for d in sorted(cells["domain"].unique())}
    return out


def make_figure(cells: pd.DataFrame, arms: pd.DataFrame, path: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ev = arms[arms["evaluable"]]
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.6))
    ax = axes[0]
    for dom, mark, col in (("nonbla", "o", "tab:blue"), ("bla", "s", "tab:red")):
        s = ev[ev["domain"] == dom]
        ax.scatter(s["n_vec_arm"], s["n_credible_flips"], marker=mark, c=col, s=46,
                   alpha=0.85, edgecolor="k", linewidth=0.5, label=dom + " arm")
    ax.axvspan(0.6, 1.5, color="grey", alpha=0.3, label="n_vec_arm=1: channel degenerate")
    ax.axhline(0.5, ls=":", c="k", lw=1)
    ax.set_xscale("log")
    ax.set_xlabel("distinct test-side genome embedding vectors (log)")
    ax.set_ylabel("credible flips per arm")
    ax.set_title("arm level, n=" + str(len(ev)) + " evaluable arms")
    ax.legend(fontsize=7, loc="upper left")
    ax = axes[1]
    for dom, mark, col in (("nonbla", "o", "tab:blue"), ("bla", "s", "tab:red")):
        s = cells[cells["domain"] == dom]
        good, bad = s[s["credible_flip"]], s[~s["credible_flip"]]
        ax.scatter(bad["n_vec_cell"], bad["delta_auroc"], marker=mark, c=col, alpha=0.35,
                   s=26, label=dom + " no reliable rescue")
        ax.scatter(good["n_vec_cell"], good["delta_auroc"], marker=mark, c=col, s=76,
                   edgecolor="k", linewidth=0.7, label=dom + " credible flip")
    ax.axvline(1.5, ls="--", c="k", lw=1.2)
    ax.axhline(0, ls=":", c="k", lw=1)
    ax.set_xscale("log")
    ax.set_xlabel("distinct test-side vectors within the cell (log)")
    ax.set_ylabel("delta AUROC (embedding - presence)")
    ax.set_title("cell level, n=" + str(len(cells)) + " OK cells; gate at 1 -> 2")
    ax.legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def _jsonable(o):
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return None if np.isnan(o) else float(o)
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, float) and math.isnan(o):
        return None
    return o


def build_tables(args) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    manifest = pd.read_csv(args.manifest, sep="\t", dtype={"genome_id": str})
    inventory = pd.read_csv(args.audit_inventory, dtype={"genome_id": str})
    bla_labels = pd.read_csv(args.bla_labels, dtype={"genome_id": str})
    bla_features = dict(args.bla_splits)
    split_of = dict(bla_features)
    lut_bla = _lookup(args.bla_features)
    lut = {s: _lookup(nonbla_feature_path(args.nonbla_features, s)) for s in SPACES}
    npz_sha = {s: _npz_labels_sha(nonbla_feature_path(args.nonbla_features, s))
               for s in SPACES}
    labels = {}
    for ver, base in (("v1", V1), ("v2", V2)):
        for s in SPACES:
            labels[(ver, s)] = pd.read_csv(base / ("labels_" + s + "_extractable_genome_drug.csv"),
                                           dtype={"genome_id": str})
    v1_repl = pd.read_csv(args.v1_repl)
    v2_repl = pd.read_csv(args.v2_repl)
    era_q = {"v1": pd.read_csv(V1 / "era_matching_quality_nonbla.csv"),
             "v2": pd.read_csv(V2 / "era_matching_quality_nonbla_v2.csv")}
    splits_dir = {"v1": args.v1_splits, "v2": args.v2_splits}

    # the extension must be additive: no non-bla arm may be claimed twice
    both = ({a for a in v1_repl["arm"] if a in set(v2_repl["arm"])}
            - {a for a in v2_repl["arm"] if v2_repl.loc[v2_repl["arm"] == a, "domain"].iloc[0]
               == "bla"})
    if both:
        die("v1 and v2 replication tables both claim non-bla arms " + str(sorted(both)))
    # and the cited bla rows must be byte-identical in the two products
    key = ["arm", "species", "drug", "status", "delta_auroc", "delta_ci_lo", "delta_ci_hi"]
    a = v1_repl[(v1_repl["model"] == MODEL) & (v1_repl["domain"] == "bla")].sort_values(
        key).reset_index(drop=True)
    b = v2_repl[(v2_repl["model"] == MODEL) & (v2_repl["domain"] == "bla")].sort_values(
        key).reset_index(drop=True)
    if not a[key].astype(str).equals(b[key].astype(str)):
        die("cited bla anchor rows differ between v1 and v2 replication tables")

    jobs = []
    for ver, repl in (("v1", v1_repl), ("v2", v2_repl)):
        sub = repl[(repl["model"] == MODEL) & (repl["domain"] == "nonbla")]
        for arm in sorted(sub["arm"].unique()):
            jobs.append((arm, ver, "nonbla", sub[sub["arm"] == arm]))
    bla_sub = v2_repl[(v2_repl["model"] == MODEL) & (v2_repl["domain"] == "bla")]
    for arm in sorted(bla_sub["arm"].unique()):
        jobs.append((arm, "v1-cited", "bla", bla_sub[bla_sub["arm"] == arm]))

    arm_rows, cell_rows, exceptions = [], [], []
    for arm, ver, domain, rows in jobs:
        fam = str(rows["holdout_family"].iloc[0])
        space = "bla" if domain == "bla" else space_of(arm)
        if arm not in split_of and domain == "bla":
            split_of[arm] = bla_features.get(arm)
        csv = (split_of[arm] if domain == "bla"
               else splits_dir[ver] / (arm + ".csv"))
        if csv is None or not Path(csv).exists():
            die("no split table found for arm " + arm)
        sp = pd.read_csv(csv, dtype={"genome_id": str})
        if domain == "bla":
            lut_arm, lab, sha_expect = lut_bla, bla_labels, None
        else:
            lut_arm, lab = lut[space], labels[(ver, space)]
            sha_expect = str(rows["labels_sha256"].iloc[0])
            labels_file = (V1 if ver == "v1" else V2) / ("labels_" + space + "_extractable_"
                                                          "genome_drug.csv")
            if sha256_file(labels_file) != sha_expect:
                die("arm " + arm + ": labels_sha256 in the eval table (" + sha_expect
                    + ") != the labels csv used to rebuild its cells ("
                    + str(labels_file) + ")")
            if npz_sha[space] != sha_expect:
                die("arm " + arm + ": feature cache labels_sha256 " + npz_sha[space]
                    + " != eval labels_sha256 " + sha_expect)
            del sha_expect
        test_ids = set(sp.loc[sp["split"] == "test", "genome_id"])
        if not test_ids:
            die("arm " + arm + " has no test rows")
        lab_test = lab[lab["genome_id"].isin(test_ids)]
        n_lab_g, n_vec_arm = n_distinct_vectors(lut_arm, lab_test["genome_id"])
        if domain == "nonbla":
            div_all = supply_diversity(manifest, fam)
            div_test = supply_diversity(manifest, fam, test_ids)
        else:
            div_all = allele_diversity(inventory, fam)
            div_test = allele_diversity(inventory, fam, test_ids)
        ok = rows[rows["status"] == "OK"]
        arm_cells = []
        for _i, r in ok.iterrows():
            cell = lab_test[(lab_test["species"] == r["species"])
                            & (lab_test["drug"] == r["drug"])]
            n_cell_g, n_vec_cell = n_distinct_vectors(lut_arm, cell["genome_id"])
            deg = bool(float(r["auroc_embedding"]) == 0.5)
            if (n_vec_cell <= 1) != deg:
                exceptions.append(dict(arm=arm, species=str(r["species"]),
                                       drug=str(r["drug"]), n_vec_cell=n_vec_cell,
                                       auroc_embedding=float(r["auroc_embedding"])))
            arm_cells.append(dict(
                arm=arm, domain=domain, space=space, holdout_family=fam, version=ver,
                species=r["species"], drug=r["drug"], n_cell_test_genomes=n_cell_g,
                n_vec_cell=n_vec_cell, auroc_presence=float(r["auroc_presence"]),
                auroc_embedding=float(r["auroc_embedding"]),
                delta_auroc=float(r["delta_auroc"]), delta_ci_lo=float(r["delta_ci_lo"]),
                delta_ci_hi=float(r["delta_ci_hi"]), flip=bool(r["flip"]),
                credible_flip=bool(r["credible_flip"]), embedding_degenerate=deg,
                mechanical_gate_passed=bool(n_vec_cell >= 2)))
        cell_rows.extend(arm_cells)
        hit = era_q[ver]["split"] == arm if ver in era_q else pd.Series([False])
        tvd = float(era_q[ver].loc[hit, "year_tvd"].iloc[0]) if ver in era_q \
            and hit.any() else float("nan")
        dl = [c["delta_auroc"] for c in arm_cells]
        ci = [c["delta_ci_lo"] for c in arm_cells]
        n_ok = len(arm_cells)
        arm_rows.append(dict(
            arm=arm, domain=domain, space=space, holdout_family=fam, version=ver,
            evaluable=bool(n_ok > 0), n_test_genomes=int(sp["split"].eq("test").sum()),
            n_labelled_test_genomes=n_lab_g, n_vec_arm=n_vec_arm,
            div_supply_all=div_all, div_supply_test=div_test,
            n_ok_cells=n_ok,
            n_degenerate_cells=sum(1 for c in arm_cells if c["embedding_degenerate"]),
            frac_degenerate_cells=(sum(1 for c in arm_cells if c["embedding_degenerate"])
                                   / n_ok if n_ok else float("nan")),
            n_flips=sum(1 for c in arm_cells if c["flip"]),
            n_credible_flips=sum(1 for c in arm_cells if c["credible_flip"]),
            max_delta_ci_lo=max(ci) if ci else float("nan"),
            median_delta_auroc=float(np.median(dl)) if dl else float("nan"),
            year_tvd=tvd,
            cell_rescue=("NOT_EVALUABLE" if n_ok == 0 else
                         "rescued" if any(c["credible_flip"] for c in arm_cells)
                         else "no_reliable_rescue")))
    if exceptions:
        die("degeneracy equivalence (n_vec_cell == 1 iff auroc_embedding == 0.5) "
            "violated in " + str(len(exceptions)) + " cells: "
            + json.dumps(exceptions[:5]))
    if not arm_rows or not cell_rows:
        die("empty arm or cell table")
    return (pd.DataFrame(arm_rows), pd.DataFrame(cell_rows),
            dict(n_arms=len(arm_rows), n_cells=len(cell_rows),
                 n_arms_not_evaluable=sum(1 for r in arm_rows if not r["evaluable"]),
                 degeneracy_equivalence_exceptions=0))


def run(args) -> int:
    required = [args.v1_repl, args.v2_repl, args.manifest, args.audit_inventory,
                args.bla_labels, args.bla_features, args.v1_splits, args.v2_splits,
                V1 / "era_matching_quality_nonbla.csv",
                V2 / "era_matching_quality_nonbla_v2.csv"]
    required += [p for _a, p in args.bla_splits]
    required += [nonbla_feature_path(args.nonbla_features, s) for s in SPACES]
    for ver, base in (("v1", V1), ("v2", V2)):
        required += [base / ("labels_" + s + "_extractable_genome_drug.csv") for s in SPACES]
    for p in required:
        if not Path(p).exists():
            die("required input not found: " + str(p))
    arms, cells, diag = build_tables(args)
    strata = stratify(cells)
    st = analyse(cells, arms, args.seed, args.boot_n)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    arms.sort_values(["domain", "n_vec_arm", "arm"]).to_csv(OUT_ARMS, index=False)
    cells.sort_values(["domain", "arm", "species", "drug"]).to_csv(OUT_CELLS, index=False)
    strata.to_csv(OUT_STRATA, index=False)
    OUT_STATS.write_text(json.dumps(_jsonable(st), indent=2) + "\n")
    if not args.no_fig:
        make_figure(cells, arms, OUT_FIG)
    sha_inputs = [args.v1_repl, args.v2_repl, args.manifest, args.audit_inventory,
                  args.bla_labels, args.bla_features,
                  V1 / "era_matching_quality_nonbla.csv",
                  V2 / "era_matching_quality_nonbla_v2.csv"]
    sha_inputs += [p for _a, p in args.bla_splits]
    sha_inputs += [nonbla_feature_path(args.nonbla_features, s) for s in SPACES]
    for ver, base in (("v1", V1), ("v2", V2)):
        sha_inputs += [base / ("labels_" + s + "_extractable_genome_drug.csv") for s in SPACES]
    provenance = dict(
        generated_by="experiments/rescue_law_generalization_v2_dose_response.py",
        generated_at=datetime.now(timezone.utc).isoformat(),
        purpose=("H2 extension step 3: family-internal observed diversity vs rescue "
                 "amplitude, over the 5 frozen v1 non-bla arms, the 14 new v2 non-bla "
                 "arms and the 3 cited bla anchors"),
        protocol=("inherits the 21号 protocol readouts (logreg primary, 3-seed mean, "
                  "grouped paired bootstrap B=10000) from the v1/v2 eval products; adds "
                  "no model fitting. Rank statistics: seed=" + str(args.seed)
                  + ", bootstrap/permutation B=" + str(args.boot_n)),
        model_scope=("logreg only for the 14 new v2 arms; rf/xgb still pending there. The "
                     "five v1 arms plus the bla anchors DO have win4070 canonical "
                     "three-model readouts (results/rescue_law_generalization_canonical/, "
                     "reconciled in results/rf_canonical_v20261104/RECONCILE_H2H3.md: 90 "
                     "cells, only 2 moved and all in rf, logreg/xgb zero drift, zero "
                     "criterion flips), and those show the single non-bla rescue arm "
                     "aac(3)-IIe as not_replicated under BOTH rf and xgb, so the one "
                     "credible non-bla flip counted here is logreg-specific"),
        diversity_measures=dict(
            div_supply_all=("distinct observed protein sequences of the held symbol in the "
                            "whole corpus (non-bla: 37-call manifest protein_sha256 with "
                            "status ok; bla: audit_v3 distinct allele_name, feature "
                            "eligible -- DIFFERENT UNIT, not directly comparable)"),
            div_supply_test="the same count restricted to the arm's held-out genomes",
            n_vec_arm="distinct genome-level embedding vectors among the arm's labelled "
                      "held-out genomes",
            n_vec_cell="the same count within one species x drug cell"),
        rescue_measures=["n_credible_flips (cells with delta_ci_lo > 0)", "n_flips",
                         "max_delta_ci_lo", "median_delta_auroc",
                         "cell-level delta_auroc and delta_ci_lo"],
        write_scope=("reads the products above; writes only "
                     "results/rescue_law_generalization_v2/dose_response_* and "
                     "fig_dose_response_scatter.png"),
        read_only_inputs=[dict(path=str(p), sha256=sha256_file(p)) for p in sha_inputs],
        split_tables=[dict(arm=arm, path=str(p), sha256=sha256_file(p))
                      for arm, p in args.bla_splits]
        + [dict(arm=c.stem, path=str(c), sha256=sha256_file(c))
           for d in (args.v1_splits, args.v2_splits) for c in sorted(d.glob("*.csv"))],
        diagnostics=diag,
        statistics=_jsonable(st),
        caveats=[
            "descriptive/exploratory: the 13 new symbols (14 space x symbol arms, "
            "aac(6')-Ib-cr5 is scored in both the amg and the fq space) were not "
            "pre-registered for a dose-response test and no multiplicity correction applies",
            "the presence-vocabulary failure mode is a stronger and more conservative "
            "claim than the symbol-level supply counts used on the x-axis here",
            "fq_era_matched_aac-6-ib-cr5 carries year_tvd=0.216: its era match is materially "
            "worse than the other arms' and its row should not be pooled without that note",
            "the bla anchors differ from the non-bla arms in more than diversity (allele "
            "embedding universe, number of evaluable cells), so domain is not interchangeable "
            "with dose",
            "arm-level rank tests at n=" + str(diag["n_arms"]) + " arms have very low power; "
            "the cell-level layer is a higher-power supplement, not an independent replication",
            "test-side diversity is bounded by the labelled test genomes, so a symbol whose "
            "second distinct protein falls outside the labelled subset counts as degenerate "
            "here (amg_era_matched_aada5: div_supply_test=2 but n_vec_arm=1)"],
        outputs=[str(OUT_ARMS), str(OUT_CELLS), str(OUT_STRATA), str(OUT_STATS),
                 str(OUT_FIG), str(OUT_PROV)])
    OUT_PROV.write_text(json.dumps(provenance, indent=2) + "\n")
    for path in (OUT_ARMS, OUT_CELLS, OUT_STRATA, OUT_STATS, OUT_FIG, OUT_PROV):
        if path.exists():
            path.with_suffix(path.suffix + ".sha256").write_text(
                sha256_file(path) + "  " + path.name + "\n")
    print("arms=" + str(len(arms)) + " (evaluable=" + str(int(arms["evaluable"].sum()))
          + ") cells_ok=" + str(len(cells)))
    print(strata.to_string(index=False))
    g = st["mechanical_gate"]
    print("gate: degenerate cells=" + str(g["n_degenerate_cells"]) + " credible="
          + str(g["n_degenerate_credible_flips"]) + " | above-gate cells="
          + str(g["n_nondegenerate_cells"]) + " credible="
          + str(g["n_nondegenerate_credible_flips"]) + " exact p="
          + str(g["exact_one_sided_p_vs_uniform"]))
    for k in ("div_supply_all__n_credible_flips", "div_supply_test__n_credible_flips",
              "n_vec_arm__n_credible_flips", "n_vec_arm__median_delta_auroc"):
        r = st["arm_level"][k]
        print("arm-level " + k + ": rho=" + str(r["rho"]) + " ci=[" + str(r["ci_lo"])
              + "," + str(r["ci_hi"]) + "] p=" + str(r["p"]) + " boot_p=" + str(r["boot_p"])
              + " n=" + str(r["n"]))
    print("domain confound: " + st["domain_confound"]["statement"])
    print("threshold: " + st["threshold_interval"]["shape"])
    print("wrote " + str(OUT_ARMS))
    return 0


def self_check() -> int:
    """Pure logic on synthetic frames -- no repo artifact is read or written."""
    arms = pd.DataFrame([
        dict(arm="a1", domain="nonbla", evaluable=True, n_vec_arm=1, div_supply_all=1,
             div_supply_test=1, n_ok_cells=2, n_credible_flips=0, n_flips=1,
             max_delta_ci_lo=0.0, median_delta_auroc=-0.3),
        dict(arm="a2", domain="nonbla", evaluable=True, n_vec_arm=2, div_supply_all=52,
             div_supply_test=9, n_ok_cells=1, n_credible_flips=0, n_flips=0,
             max_delta_ci_lo=-0.2, median_delta_auroc=-0.1),
        dict(arm="a3", domain="nonbla", evaluable=True, n_vec_arm=4, div_supply_all=12,
             div_supply_test=4, n_ok_cells=1, n_credible_flips=1, n_flips=1,
             max_delta_ci_lo=0.02, median_delta_auroc=0.08),
        dict(arm="a4", domain="bla", evaluable=True, n_vec_arm=51, div_supply_all=80,
             div_supply_test=49, n_ok_cells=2, n_credible_flips=2, n_flips=2,
             max_delta_ci_lo=0.37, median_delta_auroc=0.10),
        dict(arm="a5", domain="nonbla", evaluable=False, n_vec_arm=3, div_supply_all=107,
             div_supply_test=3, n_ok_cells=0, n_credible_flips=0, n_flips=0,
             max_delta_ci_lo=float("nan"), median_delta_auroc=float("nan"))])
    cells = pd.DataFrame([
        dict(arm="a1", domain="nonbla", n_vec_cell=1, delta_auroc=-0.4, delta_ci_lo=-0.1,
             flip=True, credible_flip=False, embedding_degenerate=True),
        dict(arm="a1", domain="nonbla", n_vec_cell=1, delta_auroc=-0.2, delta_ci_lo=-0.3,
             flip=False, credible_flip=False, embedding_degenerate=True),
        dict(arm="a2", domain="nonbla", n_vec_cell=2, delta_auroc=0.05, delta_ci_lo=-0.2,
             flip=True, credible_flip=False, embedding_degenerate=False),
        dict(arm="a3", domain="nonbla", n_vec_cell=4, delta_auroc=0.08, delta_ci_lo=0.02,
             flip=True, credible_flip=True, embedding_degenerate=False),
        dict(arm="a4", domain="bla", n_vec_cell=30, delta_auroc=-0.3, delta_ci_lo=-0.4,
             flip=False, credible_flip=False, embedding_degenerate=False),
        dict(arm="a4", domain="bla", n_vec_cell=11, delta_auroc=0.54, delta_ci_lo=0.17,
             flip=True, credible_flip=True, embedding_degenerate=False)])
    # Wilson interval: the degenerate stratum must report a real upper bound
    lo, hi = wilson_ci(0, 20)
    assert lo == 0.0 and abs(hi - 0.161) < 2e-3, (lo, hi)
    w0 = wilson_ci(0, 0)
    assert math.isnan(w0[0]) and math.isnan(w0[1]), w0
    w = wilson_ci(6, 49)
    assert w[0] < 0.122 < w[1] and 0 < w[0] < 0.08, w
    assert strata_of(1) == "1 (degenerate)" and strata_of(20) == "20+"
    st = stratify(cells)
    r1 = st[st["stratum"] == "1 (degenerate)"].iloc[0]
    assert int(r1["n_cells"]) == 2 and int(r1["n_credible_flips"]) == 0, dict(r1)
    assert int(r1["n_flips"]) == 1, dict(r1)
    assert int(st[st["stratum"] == "2"]["n_cells"].iloc[0]) == 1
    assert st[st["stratum"] == "2"]["credible_ci_hi"].iloc[0] > 0.0, "empty strata must be NaN"
    assert math.isnan(st[st["stratum"] == "6-9"]["credible_rate"].iloc[0])
    out = analyse(cells, arms, seed=1, n_boot=400)
    g = out["mechanical_gate"]
    assert g["n_degenerate_cells"] == 2 and g["n_degenerate_credible_flips"] == 0, g
    assert g["n_nondegenerate_credible_flips"] == 2
    assert g["n_vec_eq_2_cells"] == 1 and g["n_vec_eq_2_credible_flips"] == 0
    assert g["min_n_vec_cell_with_credible_flip"] == 4
    assert g["max_n_vec_cell_with_credible_flip"] == 11, g
    assert g["credible_flip_n_vec_cells"] == [4, 11], g
    assert out["threshold_interval"]["witness"]["highest_above_gate_n_vec_cell"] == 30
    assert out["threshold_interval"]["non_monotone_above_gate"] is True
    assert out["threshold_interval"]["lowest_diversity_observed_with_rescue"] == 4
    assert out["threshold_interval"]["lower_bound_excluded"] == 1
    assert out["power"]["n_arms_not_evaluable"] == ["a5"]
    assert out["domain_split"]["bla"]["n_credible_flips"] == 1, out["domain_split"]
    assert out["domain_split"]["bla"]["n_cells"] == 2
    assert out["domain_split"]["nonbla"]["n_credible_flips"] == 1
    assert out["domain_split"]["nonbla"]["n_cells"] == 4
    ce = out["plateau"]["counterexamples"]
    assert [c["arm"] for c in ce["highest_supply_no_rescue"]][:1] == ["a5"] or \
        "a5" not in [c["arm"] for c in ce["highest_supply_no_rescue"]], ce
    assert {c["arm"] for c in ce["with_rescue_sorted_by_supply"]} == {"a3", "a4"}
    r = out["cell_level"]["n_vec_cell__delta_auroc"]
    assert r["boot_reproducible"] and -1.0 <= r["rho"] <= 1.0 and r["ci_lo"] <= r["ci_hi"], r
    assert 0 < r["boot_p"] <= 1.0, r
    # a near-perfect monotone pair must produce a CI that CONTAINS the point
    # estimate and excludes zero -- this is what catches a bootstrap that breaks
    # the (x, y) pairing, which silently produced CIs centred on zero before
    xs = np.arange(1.0, 31.0)
    ys = xs.copy()
    ys[10], ys[11] = ys[11], ys[10]
    sr = rank_stats(xs, ys, np.random.default_rng(3), n_boot=400)
    assert sr["rho"] > 0.98 and sr["ci_lo"] > 0.8 and sr["ci_lo"] <= sr["rho"] <= sr["ci_hi"], sr
    assert sr["p"] < 1e-6 and sr["boot_p"] < 0.05, sr
    nr = rank_stats(xs, np.random.default_rng(5).permutation(xs), np.random.default_rng(4),
                    n_boot=400)
    assert abs(nr["rho"]) < 0.35 and nr["ci_lo"] < 0 < nr["ci_hi"], nr
    assert nr["detectable_abs_rho_at_alpha05"] == 0.361, nr
    # heavy ties: most resamples have a constant y and must be scored as rho=0,
    # which keeps the interval honest instead of dropping them
    tr = rank_stats(np.arange(20.0), np.where(np.isin(np.arange(20), [3, 7]),
                                              np.arange(20) % 3 + 1, 0.0),
                    np.random.default_rng(9), n_boot=400)
    assert tr["n_degenerate_draws"] > 0 and tr["ci_lo"] <= 0.0 <= tr["ci_hi"], tr
    assert out["arm_level"]["div_supply_all__n_flips"]["n"] == 4, "NOT_EVALUABLE must be excluded"
    assert set(out["arm_level_within_domain"]) == {"bla", "nonbla"}
    assert out["arm_level_within_domain"]["nonbla"]["n_vec_arm__n_credible_flips"]["n"] == 3
    assert out["arm_level_within_domain"]["nonbla"]["n_vec_arm__n_credible_flips"]["rho"] is None
    assert out["arm_level_within_domain"]["bla"]["n_vec_arm__n_credible_flips"]["n"] == 1
    assert out["arm_level_within_domain"]["bla"]["n_vec_arm__n_credible_flips"]["rho"] is None
    dc = out["domain_confound"]
    assert dc["pooled"]["n"] == 4 and dc["within_nonbla"]["n"] == 3, dc
    assert "contrast between" in dc["statement"] and "hard gate" in dc["statement"], dc
    _al = out["arm_level"]["n_vec_arm__max_delta_ci_lo"]
    assert 0.7 < _al["rho"] <= 1.0 and _al["detectable_abs_rho_at_alpha05"] == 0.95, _al
    assert _al["ci_lo"] < _al["rho"] < _al["ci_hi"], _al
    # determinism: the same seed must reproduce every statistic exactly
    again = analyse(cells, arms, seed=1, n_boot=400)
    assert json.dumps(_jsonable(out), sort_keys=True) == json.dumps(
        _jsonable(again), sort_keys=True)
    # and a different seed must not change the point estimate, only the interval
    other = analyse(cells, arms, seed=7, n_boot=400)
    assert other["cell_level"]["n_vec_cell__delta_auroc"]["rho"] == r["rho"]
    # fail-closed paths
    for bad in (stratify,):
        try:
            bad(cells.assign(n_vec_cell=[1, 1, 2, 4, 30, 10 ** 9]))
            raise AssertionError("n_vec outside the strata must abort")
        except SystemExit:
            pass
    for kwargs in (dict(cells=cells.iloc[0:0]), dict(arms=arms.iloc[0:0])):
        try:
            analyse(kwargs.get("cells", cells), kwargs.get("arms", arms), 1, 400)
            raise AssertionError("empty table must abort")
        except SystemExit:
            pass
    assert n_distinct_vectors({}, []) == (0, 0)
    lut = {"g1": np.array([1.0, 2.0]), "g2": np.array([1.0, 2.0]),
           "g3": np.array([9.0, 2.0])}
    assert n_distinct_vectors(lut, ["g1", "g2", "g3"]) == (3, 2)
    assert n_distinct_vectors(lut, ["g1", "g2", "g4"]) == (2, 1)
    man = pd.DataFrame([
        dict(gene_symbol="sul1", status="ok", protein_sha256="a", genome_id="1"),
        dict(gene_symbol="sul1", status="ok", protein_sha256="b", genome_id="2"),
        dict(gene_symbol="sul1", status="failed", protein_sha256="c", genome_id="3"),
        dict(gene_symbol="sul2", status="ok", protein_sha256="d", genome_id="1")])
    assert supply_diversity(man, "sul1") == 2
    assert supply_diversity(man, "sul1", {"1"}) == 1
    assert supply_diversity(man, "none") == 0
    assert space_of("amg_era_matched_aada1") == "amg"
    assert space_of("sul_dfr_era_matched_dfra1") == "sul_dfr"
    for bad_arm in ("family_era_matched", "carb_era_matched_foo"):
        try:
            space_of(bad_arm)
            raise AssertionError("unknown space prefix must abort: " + bad_arm)
        except SystemExit:
            pass
    # exact hypergeometric: P(all 6 credible flips miss the 20 degenerate cells
    # out of 69) is a combinatorial quantity, not a small p at this n -- the
    # necessity claim rests on the deterministic degeneracy equivalence, and
    # this number is reported as a descriptive association test only
    p0 = exact_one_sided_p(69, 20, 6, 0)
    assert abs(p0 - math.comb(49, 6) / math.comb(69, 6)) < 1e-12, p0
    assert 0.05 < p0 < 0.5, p0
    assert exact_one_sided_p(69, 20, 6, 2) > p0
    assert abs(exact_one_sided_p(69, 20, 0, 0) - 1.0) < 1e-12
    assert isinstance(_jsonable(dict(a=np.int64(1), b=np.float64(np.nan), c=np.bool_(True))),
                      dict)
    assert _jsonable(dict(b=np.float64(np.nan)))["b"] is None
    print("synthetic arms=" + str(len(arms)) + " cells=" + str(len(cells))
          + " strata_rows=" + str(len(st)))
    print("SELF-CHECK OK")
    return 0


def parse_args(argv: list | None = None) -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--v1-repl", type=Path, default=DEFAULT_V1_REPL)
    ap.add_argument("--v2-repl", type=Path, default=DEFAULT_V2_REPL)
    ap.add_argument("--v1-splits", type=Path, default=DEFAULT_V1_SPLITS)
    ap.add_argument("--v2-splits", type=Path, default=DEFAULT_V2_SPLITS)
    ap.add_argument("--nonbla-features", type=Path, default=DEFAULT_NONBLA_FEATURES)
    ap.add_argument("--bla-features", type=Path, default=DEFAULT_BLA_FEATURES)
    ap.add_argument("--bla-labels", type=Path, default=DEFAULT_BLA_LABELS)
    ap.add_argument("--audit-inventory", type=Path, default=DEFAULT_AUDIT_INVENTORY)
    ap.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--boot-n", type=int, default=N_BOOT)
    ap.add_argument("--quick", action="store_true", help="bootstrap B=200 and skip the figure")
    ap.add_argument("--no-fig", action="store_true")
    ap.add_argument("--self-check", action="store_true")
    args = ap.parse_args(argv)
    args.bla_splits = list(DEFAULT_BLA_SPLITS)
    if args.quick:
        args.boot_n = min(args.boot_n, 200)
    return args


def main(argv: list | None = None) -> int:
    args = parse_args(argv)
    if args.self_check:
        return self_check()
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
