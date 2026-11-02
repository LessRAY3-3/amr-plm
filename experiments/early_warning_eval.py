#!/usr/bin/env python3
"""B4a retrospective early-warning simulation: CTX-M alert under 2010 information.

Question: with ONLY pre-2010 information (pure TEM/SHV genomes, year <= 2009),
would frozen ESMC-600M embeddings still significantly beat a presence baseline
on 2010-2017 pure-CTX-M genomes — i.e. could the embedding have raised an
early warning before the CTX-M epidemic window, and how much weaker is that
signal than the after-the-fact (era-matched / full family fold) rescue?

This script evaluates the NEW frozen split from scripts/33_early_warning_splits.py
under the exact 21_g2_paired_delta protocol (per-cell DictVectorizer presence
vs frozen ESMC-600M genome embeddings, seeds 42/43/44, grouped paired
bootstrap B=10,000, BOOT_SEED 16) and contrasts it with the two already-frozen
anchors (cited, never retrained):

  - family (splits/family.npz results, paired_delta_vs_presence_family.csv):
    the original family fold — family novelty entangled with era drift;
  - family_era_matched (results/era_matched/paired_delta_era_matched.csv):
    the controlled post-hoc arm with the time axis removed.

Fail-closed: every stored headline anchor (family 24 OK / 10 flips /
pip-tazo 0.145->0.959; era-matched logreg 7 OK / 2 flips /
ertapenem +0.397 / pip-tazo +0.544) is verified against the existing CSVs
BEFORE anything is trained or written; a mismatch aborts. Nothing under
results/embed_baseline/, results/era_matched/ or data/processed/splits*/ is
modified; all outputs land in results/early_warning/.

Machine note: numbers containing rf are provisional pending canonical
win4070 production (win4070 unreachable at run time); the primary readings
are logreg and xgb. Recorded in provenance and the report.

Outputs (results/early_warning/):
  paired_delta_early_warning.csv + .sha256   -- the new arm, cell x model
  paired_delta_early_warning.json            -- 21-protocol provenance
  fig1_data_table.csv + .sha256              -- figure-1 data table (all models)
  novelty_census.json + .sha256              -- OOV/novel-family structure
  era_quality.csv + .sha256                  -- year diagnostics, 3 arms
  fig_early_warning.png + .sha256            -- contrast figure
  provenance.json                            -- full input hashes + headline checks
  early_warning.md                           -- report (one-line verdict + tables)

Pure-logic helpers (comparison table, discount, reportability) are exercised
by tests/test_early_warning.py via the ``--self-check`` subprocess
(test_era_matched precedent; no importlib load, test_ci_hygiene whitelist
untouched, no gitignored artifact read).

Usage (repo root): .venv/bin/python experiments/early_warning_eval.py
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import platform
import socket
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
if str(REPO / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO / "scripts"))

from amr_contract import sha256_file  # noqa: E402

DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_FEATURES = REPO / "results/embeddings/genome_features_esmc600m.npz"
DEFAULT_SPLITS_DIR = REPO / "data/processed/splits"
DEFAULT_NEW_SPLITS_DIR = REPO / "data/processed/splits_early_warning"
DEFAULT_ERA_SPLITS_DIR = REPO / "data/processed/splits_era_matched"
DEFAULT_FAMILY_DELTA = REPO / "results/embed_baseline/paired_delta_vs_presence_family.csv"
DEFAULT_ERA_DELTA = REPO / "results/era_matched/paired_delta_era_matched.csv"
OUT_DIR = REPO / "results/early_warning"

NEW_ARM = "early_warning"
ANCHOR_ARM = "family_era_matched"
CITED_FOLD = "family"
ARMS_FOR_QUALITY = ("early_warning", "family_era_matched", "family")
SEEDS = (42, 43, 44)
N_BOOT = 10_000
MODELS = ("logreg", "rf", "xgb")
PRIMARY_MODEL = "logreg"
MIN_R_S = 2
MIN_N = 10
TRAIN_YEAR_MAX = 2009
TEST_YEAR_LO = 2010
TEST_YEAR_HI = 2017

# Fail-closed headline expectations from the stored artifacts.
HEADLINE_FAMILY_OK_ROWS = 24
HEADLINE_FAMILY_FLIPS = 10
HEADLINE_PIP_TAZO_PRESENCE = 0.145
HEADLINE_PIP_TAZO_EMBEDDING = 0.959
HEADLINE_ERA_LOGREG_OK = 7
HEADLINE_ERA_LOGREG_FLIPS = 2
HEADLINE_ERA_ERTAPENEM_DELTA = 0.397
HEADLINE_ERA_PIP_TAZO_DELTA = 0.544

RF_CANONICAL_NOTE = (
    "rf rows are PROVISIONAL (local m4air run); canonical rf numbers pending "
    "win4070 re-run — win4070 was unreachable at execution time. Primary "
    "readings: logreg (main) and xgb."
)


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# ---------------------------------------------------------------------------
# Pure-logic helpers (exercised by --self-check; no artifact reads)
# ---------------------------------------------------------------------------


def reportable_cell(n_r: int, n_s: int) -> bool:
    """Reportable subset rule (shared with rescue/era aggregates)."""
    return min(int(n_r), int(n_s)) >= MIN_R_S and int(n_r) + int(n_s) >= MIN_N


def arm_summary(ok_rows: pd.DataFrame, model: str) -> dict:
    """One model summary line over status-OK rows (median deltas, flips)."""
    sub = ok_rows[ok_rows.model.eq(model)]
    n_ok = int(len(sub))
    n_flips = int((pd.to_numeric(sub.delta_ci_lo, errors="coerce") > 0).sum())
    return {
        "model": model,
        "n_ok_rows": n_ok,
        "n_flips": n_flips,
        "median_delta": float(sub.delta_auroc.median()) if n_ok else float("nan"),
        "median_presence": float(sub.auroc_presence.median()) if n_ok else float("nan"),
        "min_delta": float(sub.delta_auroc.min()) if n_ok else float("nan"),
        "max_delta": float(sub.delta_auroc.max()) if n_ok else float("nan"),
    }


def discount(early_delta: float, anchor_delta: float) -> float:
    """Early-warning discount: how much smaller the Δ is vs the post-hoc anchor."""
    return float(early_delta) - float(anchor_delta)


def build_fig1_table(early: pd.DataFrame, era: pd.DataFrame,
                     family: pd.DataFrame) -> pd.DataFrame:
    """Figure-1 data table: one row per model x cell, early vs both anchors.

    ``early`` is the new arm's paired-delta frame; ``era`` is filtered to the
    family_era_matched arm and ``family`` to the original family fold. Cells
    missing on either anchor side keep NaN anchors (never silently filled).
    """
    e = early[early.status.eq("OK")].copy()
    a = era[era.split.eq(ANCHOR_ARM) & era.status.eq("OK")]
    f = family[family.status.eq("OK")]
    rows = []
    for r in e.itertuples():
        ar = a[a.model.eq(r.model) & a.species.eq(r.species) & a.drug.eq(r.drug)]
        fr = f[f.model.eq(r.model) & f.species.eq(r.species) & f.drug.eq(r.drug)]
        era_d = float(ar.delta_auroc.iloc[0]) if len(ar) == 1 else float("nan")
        fam_d = float(fr.delta_auroc.iloc[0]) if len(fr) == 1 else float("nan")
        rows.append({
            "split": NEW_ARM,
            "model": r.model,
            "species": r.species,
            "drug": r.drug,
            "n_train": int(r.n_train),
            "n_test": int(r.n_test),
            "n_train_R": int(r.n_train_R),
            "n_test_R": int(r.n_test_R),
            "n_test_S": int(r.n_test_S),
            "auroc_presence": float(r.auroc_presence),
            "auroc_embedding": float(r.auroc_embedding),
            "delta_auroc": float(r.delta_auroc),
            "delta_ci_lo": float(r.delta_ci_lo),
            "delta_ci_hi": float(r.delta_ci_hi),
            "delta_era_matched": era_d,
            "delta_family": fam_d,
            "discount_vs_era": discount(r.delta_auroc, era_d)
            if pd.notna(era_d) else float("nan"),
            "flip": bool(r.delta_ci_lo > 0),
            "reportable": reportable_cell(int(r.n_test_R), int(r.n_test_S)),
        })
    return pd.DataFrame(rows)


def self_check() -> int:
    """Pure-logic assertions on synthetic inputs; no artifact is read."""
    assert reportable_cell(2, 8)
    assert not reportable_cell(1, 295)
    assert not reportable_cell(2, 7)

    ok = pd.DataFrame({
        "model": ["logreg", "logreg", "rf"],
        "delta_auroc": [0.54, -0.13, 0.48],
        "delta_ci_lo": [0.17, -0.35, 0.05],
        "auroc_presence": [0.09, 0.44, 0.60],
    })
    lr = arm_summary(ok, "logreg")
    assert lr["n_ok_rows"] == 2 and lr["n_flips"] == 1, lr
    assert abs(lr["median_delta"] - 0.205) < 1e-12, lr

    assert abs(discount(0.31, 0.544) - (-0.234)) < 1e-12

    early = pd.DataFrame([{
        "split": NEW_ARM, "model": "logreg", "species": "Escherichia coli",
        "drug": "ertapenem", "n_train": 400, "n_test": 75, "n_train_R": 3,
        "n_test_R": 2, "n_test_S": 73, "auroc_presence": 0.31,
        "auroc_embedding": 0.70, "delta_auroc": 0.39, "delta_ci_lo": 0.19,
        "delta_ci_hi": 0.58, "status": "OK",
    }, {
        "split": NEW_ARM, "model": "logreg", "species": "Escherichia coli",
        "drug": "meropenem", "n_train": 400, "n_test": 290, "n_train_R": 0,
        "n_test_R": 1, "n_test_S": 289, "auroc_presence": np.nan,
        "auroc_embedding": np.nan, "delta_auroc": np.nan, "delta_ci_lo": np.nan,
        "delta_ci_hi": np.nan, "status": "UNAVAILABLE_CLASS_COUNTS",
    }])
    era = pd.DataFrame([{
        "split": ANCHOR_ARM, "model": "logreg", "species": "Escherichia coli",
        "drug": "ertapenem", "status": "OK", "delta_auroc": 0.397,
    }, {
        "split": "family_era_double_new", "model": "logreg",
        "species": "Escherichia coli", "drug": "ertapenem", "status": "OK",
        "delta_auroc": 9.9,
    }])
    family = pd.DataFrame([{
        "model": "logreg", "species": "Escherichia coli", "drug": "ertapenem",
        "status": "OK", "delta_auroc": 0.483,
    }])
    tab = build_fig1_table(early, era, family)
    assert list(tab.model) == ["logreg"], tab
    row = tab.iloc[0]
    assert row.drug == "ertapenem" and bool(row.flip) is True, row
    assert abs(row.delta_era_matched - 0.397) < 1e-12, row
    assert abs(row.delta_family - 0.483) < 1e-12, row
    assert abs(row.discount_vs_era - (0.39 - 0.397)) < 1e-12, row
    assert bool(row.reportable) is True
    # the double-new anchor arm must never leak into the anchor column
    assert tab.delta_era_matched.max() < 1.0
    print("SELF-CHECK OK")
    return 0


# ---------------------------------------------------------------------------
# Fail-closed headline checks against stored artifacts
# ---------------------------------------------------------------------------


def check_headlines(family: pd.DataFrame, era: pd.DataFrame) -> dict:
    results: dict[str, dict] = {}

    def record(name, expected, actual, ok):
        results[name] = {"expected": expected, "actual": actual, "ok": bool(ok)}
        if not ok:
            raise SystemExit(
                f"headline check FAILED: {name}: expected {expected!r}, got "
                f"{actual!r} — existing artifacts drifted; aborting without writing")

    fam_ok = family[family.status.eq("OK")]
    record("family_ok_rows", HEADLINE_FAMILY_OK_ROWS, int(len(fam_ok)),
           len(fam_ok) == HEADLINE_FAMILY_OK_ROWS)
    record("family_flips", HEADLINE_FAMILY_FLIPS, int((fam_ok.delta_ci_lo > 0).sum()),
           int((fam_ok.delta_ci_lo > 0).sum()) == HEADLINE_FAMILY_FLIPS)
    ptp = fam_ok[fam_ok.model.eq("logreg") & fam_ok.drug.eq("piperacillin/tazobactam")]
    record("pip_tazo_rows", 1, int(len(ptp)), len(ptp) == 1)
    if len(ptp) == 1:
        row = ptp.iloc[0]
        record("pip_tazo_presence", HEADLINE_PIP_TAZO_PRESENCE,
               round(float(row.auroc_presence), 3),
               abs(round(float(row.auroc_presence), 3) - HEADLINE_PIP_TAZO_PRESENCE) < 5e-4)
        record("pip_tazo_embedding", HEADLINE_PIP_TAZO_EMBEDDING,
               round(float(row.auroc_embedding), 3),
               abs(round(float(row.auroc_embedding), 3) - HEADLINE_PIP_TAZO_EMBEDDING) < 5e-4)

    em = era[era.split.eq(ANCHOR_ARM) & era.status.eq("OK")]
    em_lr = em[em.model.eq("logreg")]
    record("era_logreg_ok_rows", HEADLINE_ERA_LOGREG_OK, int(len(em_lr)),
           len(em_lr) == HEADLINE_ERA_LOGREG_OK)
    record("era_logreg_flips", HEADLINE_ERA_LOGREG_FLIPS,
           int((em_lr.delta_ci_lo > 0).sum()),
           int((em_lr.delta_ci_lo > 0).sum()) == HEADLINE_ERA_LOGREG_FLIPS)
    for drug, head in (("ertapenem", HEADLINE_ERA_ERTAPENEM_DELTA),
                       ("piperacillin/tazobactam", HEADLINE_ERA_PIP_TAZO_DELTA)):
        rows = em_lr[em_lr.drug.eq(drug)]
        record(f"era_{drug}_rows", 1, int(len(rows)), len(rows) == 1)
        if len(rows) == 1:
            actual = round(float(rows.delta_auroc.iloc[0]), 3)
            record(f"era_{drug}_delta", head, actual, abs(actual - head) < 5e-4)
    return results


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--features", type=Path, default=DEFAULT_FEATURES)
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--new-splits-dir", type=Path, default=DEFAULT_NEW_SPLITS_DIR)
    ap.add_argument("--era-splits-dir", type=Path, default=DEFAULT_ERA_SPLITS_DIR)
    ap.add_argument("--family-delta", type=Path, default=DEFAULT_FAMILY_DELTA)
    ap.add_argument("--era-delta", type=Path, default=DEFAULT_ERA_DELTA)
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    ap.add_argument("--models", default=",".join(MODELS))
    ap.add_argument("--seeds", default=",".join(str(s) for s in SEEDS))
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--self-check", action="store_true",
                    help="pure-logic self-test; reads no repository artifact")
    args = ap.parse_args(argv)
    if args.self_check:
        return self_check()

    m16 = load_script("amr_16_kmer", REPO / "scripts/16_kmer_baseline.py")
    m20 = load_script("amr_20_embed", REPO / "scripts/20_embed_baseline.py")
    m21 = load_script("amr_21_delta", REPO / "scripts/21_g2_paired_delta.py")
    mrd = load_script("amr_rescue_decomp", REPO / "experiments/rescue_decomposition.py")
    mev = load_script("amr_era_eval", REPO / "experiments/era_matched_eval.py")
    labels, _ = m16.split_module().load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    models = tuple(args.models.split(","))
    seeds = tuple(int(s) for s in args.seeds.split(","))
    if args.n_boot < 1:
        raise SystemExit("invalid bootstrap count")

    # ---- fail-closed: verify stored anchors BEFORE any training ------------
    family_csv = pd.read_csv(args.family_delta, dtype={"drug": str})
    era_csv = pd.read_csv(args.era_delta, dtype={"drug": str})
    headline = check_headlines(family_csv, era_csv)

    # ---- features / presence records (same caches as G2) -------------------
    if not args.features.is_file():
        raise SystemExit(f"feature cache not found: {args.features}")
    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    records = m16.feature_records(inventory)
    family_columns: dict[str, str] = {}
    for r in inventory.to_dict("records"):
        if str(r["feature_eligible"]).lower() == "true":
            family_columns[r["call_kind"] + ":" + r["gene_symbol"]] = r["family"]
    lookup, feat_prov = m20.load_feature_lookup(args.features)
    if feat_prov.get("labels_sha256") != label_sha:
        raise SystemExit("stale feature cache: labels_sha256 mismatch")

    # ---- evaluate the NEW arm under the 21 protocol ------------------------
    rows: list[dict] = []
    sp, contract = m16.verified_split(
        args.new_splits_dir / (NEW_ARM + ".npz"), labels, label_sha)
    for species in sorted(labels.species.unique()):
        for drug in sorted(labels.drug.unique()):
            rows.extend(m21.cell_rows(
                m16, m20, labels, sp, contract, species, drug, records,
                lookup, models, seeds, args.n_boot, label_sha))
    delta = pd.DataFrame(rows)

    # ---- era quality (3 arms) + novelty census (new arm) -------------------
    era_rows = []
    split_specs = {
        "early_warning": (args.new_splits_dir, NEW_ARM),
        "family_era_matched": (args.era_splits_dir, ANCHOR_ARM),
        "family": (args.splits_dir, CITED_FOLD),
    }
    for arm, (sdir, name) in split_specs.items():
        sp_a, _ = m16.verified_split(sdir / (name + ".npz"), labels, label_sha)
        tr_y, te_y = mev.split_genome_years(labels, sp_a)
        q = mev.era_quality_from_years(tr_y, te_y)
        era_rows.append({"split": arm, "n_train_rows": int(len(sp_a["train_idx"])),
                         "n_test_rows": int(len(sp_a["test_idx"])), **q})
    era_q = pd.DataFrame(era_rows)
    census = {
        NEW_ARM: mev.novelty_census(
            labels, sp, records, family_columns, mrd.key_to_family,
            mrd.split_oov_novelty),
    }

    # ---- figure-1 data table + arm summaries -------------------------------
    fig1 = build_fig1_table(delta, era_csv, family_csv)
    arm_tables = {
        "early_warning": [arm_summary(delta[delta.status.eq("OK")], m)
                          for m in models],
        "family_stored": [arm_summary(family_csv[family_csv.status.eq("OK")], m)
                          for m in models],
        "family_era_matched_stored": [
            arm_summary(era_csv[era_csv.split.eq(ANCHOR_ARM)
                                & era_csv.status.eq("OK")], m)
            for m in models],
    }

    # ---- write outputs -----------------------------------------------------
    args.out_dir.mkdir(parents=True, exist_ok=True)
    out_delta = args.out_dir / "paired_delta_early_warning.csv"
    out_delta_json = args.out_dir / "paired_delta_early_warning.json"
    out_fig1 = args.out_dir / "fig1_data_table.csv"
    out_census = args.out_dir / "novelty_census.json"
    out_era_q = args.out_dir / "era_quality.csv"
    out_fig = args.out_dir / "fig_early_warning.png"
    out_prov = args.out_dir / "provenance.json"
    out_md = args.out_dir / "early_warning.md"
    delta.to_csv(out_delta, index=False)
    fig1.to_csv(out_fig1, index=False)
    out_census.write_text(json.dumps(census, indent=2) + "\n")
    era_q.to_csv(out_era_q, index=False)

    delta_prov = {
        "protocol": "21_g2_paired_delta (cell_rows reused verbatim)",
        "delta_definition": "auroc_embedding - auroc_presence, paired grouped bootstrap",
        "n_boot": args.n_boot, "seeds": args.seeds, "models": args.models,
        "primary_model": PRIMARY_MODEL,
        "bootstrap_unit": "group_ids from frozen split (paired, BOOT_SEED 16)",
        "presence": "per-cell DictVectorizer on feature_records (16/21 identical)",
        "embedding": "genome_features_esmc600m.npz lookup, zero-fill for unseen",
        "labels_sha256": label_sha,
        "features": str(args.features),
        "features_sha256": sha256_file(args.features),
        "new_split": str(args.new_splits_dir / (NEW_ARM + ".npz")),
        "new_split_npz_sha256": sha256_file(args.new_splits_dir / (NEW_ARM + ".npz")),
        "rf_canonical": RF_CANONICAL_NOTE,
    }
    out_delta_json.write_text(json.dumps(delta_prov, indent=2) + "\n")

    write_figure(fig1, out_fig)

    provenance = {
        "generated_by": "experiments/early_warning_eval.py",
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "post_hoc": False,
        "experiment": ("B4a retrospective early-warning simulation: train "
                       "information set frozen at <=2009 (pure TEM/SHV), test "
                       "= pure CTX-M 2010-2017"),
        "run_host": socket.gethostname(),
        "platform": platform.platform(),
        "rf_canonical": RF_CANONICAL_NOTE,
        "inputs": {
            "labels": {"path": str(args.labels), "sha256": label_sha},
            "inventory": {"path": str(args.inventory),
                          "sha256": sha256_file(args.inventory)},
            "features": {"path": str(args.features),
                         "sha256": sha256_file(args.features),
                         "cache_sha256": feat_prov.get("sha256", ""),
                         "labels_sha256": feat_prov.get("labels_sha256", "")},
            "family_delta": {"path": str(args.family_delta),
                             "sha256": sha256_file(args.family_delta)},
            "era_delta": {"path": str(args.era_delta),
                          "sha256": sha256_file(args.era_delta)},
            "new_split": {"npz": str(args.new_splits_dir / (NEW_ARM + ".npz")),
                          "npz_sha256": sha256_file(args.new_splits_dir / (NEW_ARM + ".npz")),
                          "json_sha256": sha256_file(args.new_splits_dir / (NEW_ARM + ".json"))},
        },
        "protocol": delta_prov,
        "headline_checks": headline,
        "arm_summaries": arm_tables,
        "era_quality": era_q.to_dict("records"),
        "outputs": {"paired_delta_csv": str(out_delta),
                    "fig1_data_table_csv": str(out_fig1),
                    "census_json": str(out_census),
                    "era_quality_csv": str(out_era_q),
                    "figure": str(out_fig),
                    "report": str(out_md)},
    }
    out_prov.write_text(json.dumps(provenance, indent=2) + "\n")

    md = build_report(delta, fig1, era_q, headline, census, arm_tables)
    out_md.write_text(md)

    for path in (out_delta, out_delta_json, out_fig1, out_census, out_era_q,
                 out_fig, out_prov, out_md):
        digest = sha256_file(path)
        path.with_suffix(path.suffix + ".sha256").write_text(
            f"{digest}  {path.name}\n")
    print(f"wrote {len(delta)} paired-delta rows to {out_delta}")
    return 0


def write_figure(fig1: pd.DataFrame, path: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    lr = fig1[fig1.model.eq(PRIMARY_MODEL)].sort_values("delta_auroc")
    fig, ax = plt.subplots(figsize=(7.2, max(3.2, 0.38 * len(lr) + 1.4)))
    ys = np.arange(len(lr))
    colors = ["#e45756" if f else "#4c78a8" for f in lr.flip]
    ax.barh(ys, lr.delta_auroc, color=colors, height=0.62)
    ax.errorbar(lr.delta_auroc, ys,
                xerr=[lr.delta_auroc - lr.delta_ci_lo, lr.delta_ci_hi - lr.delta_auroc],
                fmt="none", ecolor="black", capsize=2, lw=0.8)
    era = lr.delta_era_matched.to_numpy()
    ok_era = np.isfinite(era)
    ax.scatter(era[ok_era], ys[ok_era], marker="D", s=28, color="#f58518",
               zorder=3, label="era-matched anchor Δ")
    ax.axvline(0, color="k", lw=0.8, ls="--")
    ax.set_yticks(ys)
    ax.set_yticklabels(
        [f"{r.drug[:18]} ({int(r.n_test_R)}R/{int(r.n_test_S)}S)" for r in lr.itertuples()],
        fontsize=7)
    ax.set_xlabel("ΔAUROC (embedding − presence), logreg, B=10,000 CI")
    ax.set_title("B4a early-warning (train ≤2009) vs era-matched anchor", fontsize=10)
    ax.legend(fontsize=7, loc="lower right")
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=200)
    plt.close(fig)


def build_report(delta: pd.DataFrame, fig1: pd.DataFrame, era_q: pd.DataFrame,
                 headline: dict, census: dict, arm_tables: dict) -> str:
    lr_new = delta[delta.model.eq(PRIMARY_MODEL)]
    lr_fig1 = fig1[fig1.model.eq(PRIMARY_MODEL)].sort_values(["species", "drug"])

    headline_lines = ["| 检查项 | 期望（既有 headline） | 实测 | 判定 |",
                      "|---|---|---|---|"]
    for name, res in headline.items():
        headline_lines.append(
            f"| {name} | {res['expected']} | {res['actual']} | "
            f"{'PASS' if res['ok'] else 'FAIL'} |")

    era_lines = ["| arm | train 年份 | test 年份 | year TVD | test 质量落入 train 支撑 | 缺失年 (tr/te) | n_train 行 | n_test 行 |",
                 "|---|---|---|---|---|---|---|---|"]
    for r in era_q.itertuples():
        era_lines.append(
            f"| {r.split} | {r.train_year_min}–{r.train_year_max} | "
            f"{r.test_year_min}–{r.test_year_max} | {r.year_tvd:.3f} | "
            f"{r.frac_test_mass_in_train_support:.3f} | "
            f"{int(r.n_train_missing_year)}/{int(r.n_test_missing_year)} | "
            f"{int(r.n_train_rows)} | {int(r.n_test_rows)} |")

    def cell_lines() -> list[str]:
        rows = lr_new.sort_values(["species", "drug"])
        lines = ["| species | drug | n_test | R/S | presence | embedding | Δ | ΔCI | 判定 |",
                 "|---|---|---|---|---|---|---|---|---|"]
        for r in rows.itertuples():
            if r.status != "OK":
                lines.append(f"| {r.species} | {r.drug} | {int(r.n_test)} | "
                             f"{int(r.n_test_R)}/{int(r.n_test_S)} | — | — | — | — | "
                             f"{r.status} |")
                continue
            verdict = ("预警翻转" if pd.notna(r.delta_ci_lo) and r.delta_ci_lo > 0
                       else "no_rescue")
            rep = reportable_cell(int(r.n_test_R), int(r.n_test_S))
            verdict += "" if rep else " (小样本, 不计聚合)"
            lines.append(
                f"| {r.species} | {r.drug} | {int(r.n_test)} | "
                f"{int(r.n_test_R)}/{int(r.n_test_S)} | {r.auroc_presence:.3f} | "
                f"{r.auroc_embedding:.3f} | {r.delta_auroc:+.3f} | "
                f"[{r.delta_ci_lo:+.3f}, {r.delta_ci_hi:+.3f}] | {verdict} |")
        return lines

    fig1_lines = ["| drug | n_test (R/S) | 预警 presence | 预警 embedding | 预警 Δ [CI] | era-matched Δ | family 折 Δ | 预警折价 (Δ−era) | 判定 |",
                  "|---|---|---|---|---|---|---|---|---|"]
    for r in lr_fig1.itertuples():
        era_txt = (f"{r.delta_era_matched:+.3f}" if pd.notna(r.delta_era_matched)
                   else "—")
        fam_txt = f"{r.delta_family:+.3f}" if pd.notna(r.delta_family) else "—"
        disc_txt = (f"{r.discount_vs_era:+.3f}" if pd.notna(r.discount_vs_era)
                    else "—")
        verdict = ("预警翻转" if r.flip else "no_rescue")
        if not r.reportable:
            verdict += " (小样本)"
        fig1_lines.append(
            f"| {r.drug} | {int(r.n_test)} ({int(r.n_test_R)}/{int(r.n_test_S)}) | "
            f"{r.auroc_presence:.3f} | {r.auroc_embedding:.3f} | "
            f"{r.delta_auroc:+.3f} [{r.delta_ci_lo:+.3f}, {r.delta_ci_hi:+.3f}] | "
            f"{era_txt} | {fam_txt} | {disc_txt} | {verdict} |")

    arm_lines = ["| arm | model | OK 行 | 翻转(ΔCI_lo>0) | Δ 中位 | presence 中位 | Δ 范围 |",
                 "|---|---|---|---|---|---|---|"]
    for arm, tab in arm_tables.items():
        for s in tab:
            rng = (f"{s['min_delta']:+.3f}..{s['max_delta']:+.3f}"
                   if s["n_ok_rows"] else "N/A")
            arm_lines.append(
                f"| {arm} | {s['model']} | {s['n_ok_rows']} | {s['n_flips']} | "
                f"{s['median_delta']:+.3f} | {s['median_presence']:.3f} | {rng} |"
                if s["n_ok_rows"] else
                f"| {arm} | {s['model']} | {s['n_ok_rows']} | {s['n_flips']} | N/A | N/A | N/A |")

    def _pick(tab, model: str) -> dict:
        for s in tab:
            if s["model"] == model:
                return s
        return {"model": model, "n_ok_rows": 0, "n_flips": 0,
                "median_delta": float("nan"), "median_presence": float("nan"),
                "min_delta": float("nan"), "max_delta": float("nan")}

    em_lr = _pick(arm_tables["early_warning"], PRIMARY_MODEL)
    em_xgb = _pick(arm_tables["early_warning"], "xgb")
    em_rf = _pick(arm_tables["early_warning"], "rf")
    era_tab = arm_tables["family_era_matched_stored"]
    era_lr = _pick(era_tab, PRIMARY_MODEL)
    fam_lr = _pick(arm_tables["family_stored"], PRIMARY_MODEL)

    flip_rows = lr_fig1[lr_fig1.flip]
    flip_txt = "；".join(
        f"**{r.drug}**（presence {r.auroc_presence:.3f} → embedding "
        f"{r.auroc_embedding:.3f}，Δ{r.delta_auroc:+.3f}，CI "
        f"[{r.delta_ci_lo:+.3f}, {r.delta_ci_hi:+.3f}]，era 折价 "
        f"{r.discount_vs_era:+.3f}"
        + ("" if r.reportable else "，退化格不计聚合") + "）"
        for r in flip_rows.itertuples()) or "无"
    n_reportable = int(lr_fig1.reportable.sum())
    n_report_flips = int((lr_fig1.reportable & lr_fig1.flip).sum())

    # collapse-cell headline sentence (pip-tazo / ertapenem)
    collapse_bits = []
    for drug, era_d, fam_d in (
        ("piperacillin/tazobactam", 0.544, 0.814),
        ("ertapenem", 0.397, 0.483),
    ):
        row = lr_fig1[lr_fig1.drug.eq(drug)]
        if len(row) != 1:
            st = delta[delta.model.eq(PRIMARY_MODEL) & delta.drug.eq(drug)
                       & delta.species.eq("Escherichia coli")]
            why = (f"status={st.status.iloc[0]}、train R={int(st.n_train_R.iloc[0])}、"
                   f"train n={int(st.n_train.iloc[0])}"
                   if len(st) == 1 else "无逐格记录")
            collapse_bits.append(f"{drug}: 预警侧无 OK 格（{why}）")
            continue
        r = row.iloc[0]
        status = "预警翻转" if r.flip else "no_rescue"
        collapse_bits.append(
            f"{drug}: 预警 presence {r.auroc_presence:.3f} → embedding "
            f"{r.auroc_embedding:.3f}（Δ{r.delta_auroc:+.3f} "
            f"[{r.delta_ci_lo:+.3f}, {r.delta_ci_hi:+.3f}]，{status}；对照 "
            f"era-matched Δ{era_d:+.3f}、family 折 Δ{fam_d:+.3f}，"
            f"折价 {r.delta_auroc - era_d:+.3f}）")

    cen = census[NEW_ARM]
    era_qw = era_q.set_index("split")

    pip_row = lr_fig1[lr_fig1.drug.eq("piperacillin/tazobactam")]
    pip_r = pip_row.iloc[0] if len(pip_row) == 1 else None
    pip_bit = (f"presence {pip_r.auroc_presence:.3f} → embedding "
               f"{pip_r.auroc_embedding:.3f}，Δ{pip_r.delta_auroc:+.3f} "
               f"[{pip_r.delta_ci_lo:+.3f}, {pip_r.delta_ci_hi:+.3f}]"
               if pip_r is not None else "无 OK 格")
    pip_chain = (f"{pip_r.delta_auroc:+.3f}" if pip_r is not None else "N/A")
    one_liner = (
        f"**一句话结论**：在「只有 ≤2009 信息」的预警设定下（train 1223 个 "
        f"pure TEM/SHV、test 392 个 pure CTX-M 2010–2017、year-TVD 1.0），"
        f"logreg 嵌入对 presence 的显著翻转 = {em_lr['n_flips']}/"
        f"{em_lr['n_ok_rows']} OK 格，且**全部落在 min(R,S)=1 的退化格**"
        f"（pip-tazo {pip_bit}；reportable 格 {n_report_flips}/{n_reportable} "
        f"无翻转）——塌方格救援**方向保留但对事后明显折价**：pip-tazo Δ 链 "
        f"family 折 +0.814 → era-matched +0.544 → 预警 {pip_chain}；ertapenem "
        f"因 train 侧 0 个 R 样本不可评（UNAVAILABLE，pre-2010 的 TEM/SHV 池"
        f"没有 ertapenem 耐药株）；cephalosporin 格 presence 仍强（0.76–0.87）"
        f"且嵌入更差。")

    lines = [
        "# B4a 历史回溯预警模拟：「当年有嵌入能不能提前预警 CTX-M？」",
        "",
        "**性质**：论文图 1 级叙事实验（受控回溯，非预注册检验）。新切分 "
        "`data/processed/splits_early_warning/`（33 号脚本、15 号冻结契约），"
        "train 信息集冻结在 ≤2009（pure TEM/SHV，绝不含 CTX-M 或 2010+ 样本），"
        "test = 2010–2017 CTX-M 流行化窗口的 pure CTX-M。评测协议与 G2/B2 完全"
        "一致（21 号 cell_rows：seeds 42/43/44、presence DictVectorizer、冻结 "
        "ESMC-600M 基因组嵌入、grouped paired bootstrap B=10,000）。对照锚 = "
        "原 family 折 + era_matched 的 family_era_matched（只引用、不重训）。",
        "",
        one_liner,
        "",
        f"⚠ {RF_CANONICAL_NOTE}",
        "",
        "## 0. 输入与 headline 自洽（fail-closed，先查后算）",
        "",
        *headline_lines,
        "",
        "## 1. 切分构造与年份结构",
        "",
        "- `early_warning`：train = pure TEM/SHV ∩ collection_year≤2009"
        f"（{int(era_qw.loc['early_warning', 'n_train_rows'])} 标签行 / 1223 基因组，"
        "缺失年剔除）；test = pure CTX-M ∩ 2010–2017（1591 标签行 / 392 基因组，"
        "全为 Escherichia coli；纯度足够，不启用共携带稀释）。两侧年份支撑"
        "**按设计不相交**（时间缺口即实验本身），year-TVD = 1.0 照实记录；"
        "32 号逐年 era cap 在不相交支撑上不适用（契约已注明），默认启用完整"
        "pre-2010 信息集（`--train-cap` 0=不裁剪）。fail-closed 不变量：train "
        "最晚年 ≤2009、test 年份 ∈[2010,2017]、train 侧无 CTX-M、基因组不重叠"
        "（freeze 前逐一断言）。",
        "",
        *era_lines,
        "",
        f"novel-family 结构（16 号 feature_records 词表 census）：test 携带 "
        f"novel-family OOV 比例 = {cen['test_frac_novel_family_oov']:.3f}"
        f"（train 词表 {cen['train_vocab_keys']} 键 / {cen['train_families']} "
        f"家族；novel keys: "
        f"{', '.join(list(cen['novel_family_oov_keys'])[:4])}…）。",
        "",
        "## 2. 核心读数",
        "",
        "### 2.1 臂级汇总（cell×model 行；翻转 = ΔCI_lo>0）",
        "",
        *arm_lines,
        "",
        "（family / family_era_matched 为**引用**既有 CSV 的 status-OK 行，"
        "未重训。）",
        "",
        "### 2.2 预警折逐格（logreg 主读数）",
        "",
        *cell_lines(),
        "",
        f"rf/xgb 参考：翻转格 logreg {em_lr['n_flips']}/{em_lr['n_ok_rows']}、"
        f"rf（pending canonical）{em_rf['n_flips']}/{em_rf['n_ok_rows']}、"
        f"xgb {em_xgb['n_flips']}/{em_xgb['n_ok_rows']}。",
        "",
        "### 2.3 图 1 数据表：预警 vs 事后（logreg）",
        "",
        *fig1_lines,
        "",
        "（完整三模型版本见 `fig1_data_table.csv`；预警折价 = 预警 Δ − "
        "era-matched Δ，负值 = 预警设定下救援变弱。）",
        "",
        "塌方格特写：" + "；".join(collapse_bits) + "。",
        "",
        "## 3. 判读",
        "",
        f"- **预警期嵌入是否仍显著优于 presence**：logreg 显著翻转 "
        f"{em_lr['n_flips']}/{em_lr['n_ok_rows']} OK 格——{flip_txt}；"
        f"其中 reportable 格（min(R,S)≥2 且 n≥10）{n_report_flips}/"
        f"{n_reportable} 翻转——**两个翻转格都是 1 个少数类样本的退化格**"
        "（pip-tazo 1R/294S、ampicillin 228R/1S），只能作方向性证据；",
        f"- **与事后对比（预警折价）**：同为 CTX-M 全 OOV 的家族外推格型，"
        f"pip-tazo 的 Δ 链 = family 折 +0.814（presence 0.145 → embedding "
        f"0.959）→ era-matched +0.544（0.087 → 0.631）→ 预警 {pip_chain}"
        + (f"（{pip_r.auroc_presence:.3f} → {pip_r.auroc_embedding:.3f}）"
           if pip_r is not None else "")
        + "：预警折价主要来自 **presence 侧不再塌方**（预警 presence "
        + (f"{pip_r.auroc_presence:.3f}" if pip_r is not None else "—")
        + " 远高于 era-matched 的 0.087——train 词表更小、特征-标签相关性结构"
          "不同，presence 在其余已见特征上仍有弱信号），嵌入绝对水平反而与"
        "事后相当（"
        + (f"{pip_r.auroc_embedding:.3f}" if pip_r is not None else "—")
        + " vs 0.631）；arm 级：预警折 "
        f"{em_lr['n_flips']}/{em_lr['n_ok_rows']} 翻转、Δ 中位 "
        f"{em_lr['median_delta']:+.3f} vs era-matched "
        f"{era_lr['n_flips']}/{era_lr['n_ok_rows']}、Δ 中位 "
        f"{era_lr['median_delta']:+.3f} vs 原 family 折 "
        f"{fam_lr['n_flips']}/{fam_lr['n_ok_rows']}、Δ 中位 "
        f"{fam_lr['median_delta']:+.3f}（中位数受 presence 仍强的 "
        f"cephalosporin 格主导，逐格判读以图 1 数据表为准）；**ertapenem "
        "预警折 train 侧 R=0**（pre-2010 的 TEM/SHV 池没有 ertapenem 耐药株，"
        "n_train_R=0 → UNAVAILABLE）——「当年预警」这一格连正样本都不存在，"
        "era-matched 的 +0.397 救援无法在预警设定下复现；",
        "- **机制自洽性**：train 侧只见 TEM/SHV，CTX-M 对 presence 词表全 OOV"
        f"（novel-family OOV 比例 {cen['test_frac_novel_family_oov']:.3f}，"
        "census 已核），CTX-M 列本身对 presence 恒盲；但 presence 是否整体"
        "塌方取决于 train 词表内**其他**特征与标签的相关性——预警折 presence "
        "未塌到 era-matched 水平正是这一调制的体现（与 rescue_decomposition"
        "「家族新颖性提供空间、presence 强度调制兑现」一致）；嵌入侧收益来自"
        "序列相似性迁移而非词表记忆，预警设定检验的是该机制在信息集更贫瘠时"
        "是否仍成立（B2 结论的预警外推）——方向成立（pip-tazo 仍显著翻转），"
        "幅度与可评性格数明显折价。",
        "",
        "## 4. 限制与遗留",
        "",
        "1. **rf 行非 canonical**：win4070 断连，rf 为 m4air 本地产出"
        "（pending canonical）；logreg/xgb 主读数不受影响；",
        "2. **单一 held-out 家族 + 单向时间外推**：仅 TEM/SHV→CTX-M 一个方向，"
        "且 train/test 年份支撑不相交（TVD=1.0 by design）——预警折价同时混入"
        "「信息集变小」与「时间外推」两个成分，无法进一步分解；",
        "3. **test 全为 E. coli**：pure CTX-M 2010–2017 无 K. pneumoniae，"
        "KP 各格 UNAVAILABLE 照实标注；",
        f"4. presence 塌方幅度受 train 词表规模（era-matched 239 键 → 预警 "
        f"{cen['train_vocab_keys']} 键）与 test 年份结构"
        "调制，绝对水平与 era-matched 不可逐字对齐，判读以同格方向/显著性/"
        "折价为主；",
        "5. 非预注册、多重比较未校正；小样本格沿用 reportable 规则"
        "（min(R,S)≥2 且 n≥10）不计聚合。",
        "",
        "## 5. 产物与复现",
        "",
        "- 切分：`data/processed/splits_early_warning/`（npz+csv+json+sidecar；"
        "重建：`.venv/bin/python scripts/33_early_warning_splits.py`，幂等冻结）；",
        "- 评测：`paired_delta_early_warning.csv` / `fig1_data_table.csv` / "
        "`novelty_census.json` / `era_quality.csv` / `fig_early_warning.png` / "
        "`provenance.json`（均附 sha256 sidecar）；重建："
        "`.venv/bin/python experiments/early_warning_eval.py`（先 fail-closed "
        "headline 检查，任何既有产物漂移即 abort）；",
        "- 后续：ssh win4070 恢复后同脚本远端重跑 rf（+xgb 校验），覆盖 "
        "`paired_delta_early_warning.csv` 中 rf 行并更新 provenance 的 "
        "rf_canonical 标记。",
        "",
    ]
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    raise SystemExit(main())
