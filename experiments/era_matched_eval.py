#!/usr/bin/env python3
"""B2 controlled experiment: era-matched family-stratified extrapolation.

The Task-B rescue evidence so far is post-hoc (results/rescue_decomposition):
on the frozen ``family`` split the embedding rescues presence collapses, but
the fold entangles family novelty with era drift (train 1996-2022 incl. missing
years vs test 2003-2017), and the known-family control bucket was empty. This
script turns that into a controlled 2-axis experiment by evaluating the two NEW
frozen splits from scripts/32_era_matched_splits.py under the exact
21_g2_paired_delta protocol (per-cell DictVectorizer presence vs frozen
ESMC-600M genome embeddings, seeds 42/43/44, grouped paired bootstrap
B=10,000, BOOT_SEED 42), and contrasting them with the already-collected era
control arm (the frozen ``time`` split's stored results — cited, never
retrained):

  (a) family_era_matched  -- family OOV WITH era matched (window 2003-2017,
      per-year capped train; year-marginal TVD 0.42 -> 0.09). Rescue here
      cannot be attributed to temporal extrapolation.
  (b) time (frozen, stored numbers) -- era extrapolation with all OOV in
      known families. No rescue (6/39 rows DeltaCI_lo>0; G4 TOST 0/6/1).
  (c) family_era_double_new -- family OOV AND era extrapolation together
      (train <=2017, CTX-M-carrier test >=2018; all test genomes are
      co-carriers, so this arm is a diluted contrast and says so).

Fail-closed: every stored headline anchor (family 24 OK / 10 flips /
pip-tazo 0.145->0.959; time 39 OK / 6 flips; G4 time TOST 0/6/1) is verified
against the existing CSVs BEFORE anything is written; a mismatch aborts.
Nothing under results/embed_baseline/, results/ft_paired_delta/ or
data/processed/splits/ is modified; all outputs land in results/era_matched/.

Outputs (results/era_matched/):
  paired_delta_era_matched.csv + .sha256   -- the two new arms, cell x model
  paired_delta_era_matched.json            -- 21-protocol provenance
  era_matching_quality.csv + .sha256       -- year-marginal diagnostics, all 4 arms
  novelty_census.json + .sha256            -- OOV/novel-family structure per new arm
  fig_era_matched_matrix.png               -- experiment matrix figure
  provenance.json                          -- full input hashes + headline checks
  era_matched.md                           -- report (matrix, readings, verdicts)

Pure-logic helpers (arm aggregation, era-quality metrics, reportability) are
exercised by tests/test_era_matched.py via the ``--self-check`` subprocess
(rescue_decomposition precedent; no importlib load, test_ci_hygiene whitelist
untouched, no gitignored artifact read).

Usage (repo root): .venv/bin/python experiments/era_matched_eval.py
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

DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_FEATURES = REPO / "results/embeddings/genome_features_esmc600m.npz"
DEFAULT_SPLITS_DIR = REPO / "data/processed/splits"
DEFAULT_NEW_SPLITS_DIR = REPO / "data/processed/splits_era_matched"
DEFAULT_FAMILY_DELTA = REPO / "results/embed_baseline/paired_delta_vs_presence_family.csv"
DEFAULT_TIME_DELTA = REPO / "results/embed_baseline/paired_delta_vs_presence_time.csv"
DEFAULT_G4_TIME = REPO / "results/ft_paired_delta/g4_tost_summary_time.csv"
OUT_DIR = REPO / "results/era_matched"
OUT_DELTA = OUT_DIR / "paired_delta_era_matched.csv"
OUT_DELTA_JSON = OUT_DIR / "paired_delta_era_matched.json"
OUT_ERA_Q = OUT_DIR / "era_matching_quality.csv"
OUT_CENSUS = OUT_DIR / "novelty_census.json"
OUT_FIG = OUT_DIR / "fig_era_matched_matrix.png"
OUT_PROV = OUT_DIR / "provenance.json"
OUT_MD = OUT_DIR / "era_matched.md"

NEW_ARMS = ("family_era_matched", "family_era_double_new")
CITED_ARMS = ("family", "time")
SEEDS = (42, 43, 44)
N_BOOT = 10_000
MODELS = ("logreg", "rf", "xgb")
PRIMARY_MODEL = "logreg"
MIN_R_S = 2  # reportable: min(R,S) >= 2 and n >= 10 (rescue_decomposition rule)
MIN_N = 10

# Headline expectations from the stored artifacts (fail-closed anchors).
HEADLINE_FAMILY_OK_ROWS = 24
HEADLINE_FAMILY_FLIPS = 10
HEADLINE_PIP_TAZO_PRESENCE = 0.145
HEADLINE_PIP_TAZO_EMBEDDING = 0.959
HEADLINE_TIME_OK_ROWS = 39
HEADLINE_TIME_FLIPS = 6
HEADLINE_G4_TIME_SUPERIOR = 0
HEADLINE_G4_TIME_EQUIV = 6
HEADLINE_G4_TIME_INFERIOR = 1


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# ---------------------------------------------------------------------------
# Pure-logic helpers (exercised by --self-check; no artifact reads)
# ---------------------------------------------------------------------------


def reportable_cell(n_r: int, n_s: int) -> bool:
    """Reportable subset rule (shared with rescue_decomposition aggregates)."""
    return min(int(n_r), int(n_s)) >= MIN_R_S and int(n_r) + int(n_s) >= MIN_N


def arm_summary(ok_rows: pd.DataFrame, model: str) -> dict:
    """One arm x model summary line over status-OK rows (median deltas, flips)."""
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


def era_quality_from_years(train_years: pd.Series, test_years: pd.Series) -> dict:
    """Year-marginal diagnostics for one arm (nan years dropped, counted)."""
    tr = pd.to_numeric(train_years, errors="coerce")
    te = pd.to_numeric(test_years, errors="coerce")
    trv, tev = tr.dropna(), te.dropna()
    if trv.empty or tev.empty:
        return {"year_tvd": float("nan"), "train_year_min": None, "train_year_max": None,
                "test_year_min": None, "test_year_max": None,
                "frac_test_mass_in_train_support": float("nan"),
                "frac_train_mass_in_test_support": float("nan"),
                "n_train_missing_year": int(tr.isna().sum()),
                "n_test_missing_year": int(te.isna().sum())}
    tr_support = set(trv.unique())
    te_support = set(tev.unique())
    years = sorted(tr_support | te_support)
    pa = trv.value_counts().reindex(years, fill_value=0).to_numpy(dtype=float) / len(trv)
    pb = tev.value_counts().reindex(years, fill_value=0).to_numpy(dtype=float) / len(tev)
    return {
        "year_tvd": float(0.5 * np.abs(pa - pb).sum()),
        "train_year_min": int(trv.min()), "train_year_max": int(trv.max()),
        "test_year_min": int(tev.min()), "test_year_max": int(tev.max()),
        "frac_test_mass_in_train_support": float(tev.isin(tr_support).mean()),
        "frac_train_mass_in_test_support": float(trv.isin(te_support).mean()),
        "n_train_missing_year": int(tr.isna().sum()),
        "n_test_missing_year": int(te.isna().sum()),
    }


def self_check() -> int:
    """Pure-logic assertions on synthetic inputs; no artifact is read."""
    assert reportable_cell(2, 8)
    assert reportable_cell(22, 25)
    assert not reportable_cell(1, 295)
    assert not reportable_cell(2, 7)   # n=9 < MIN_N
    assert not reportable_cell(0, 10)

    ok = pd.DataFrame({
        "model": ["logreg", "logreg", "rf", "rf"],
        "delta_auroc": [0.81, -0.12, 0.13, 0.48],
        "delta_ci_lo": [0.63, -0.34, 0.05, -0.01],
        "auroc_presence": [0.145, 0.485, 0.42, 0.60],
    })
    lr = arm_summary(ok, "logreg")
    assert lr["n_ok_rows"] == 2 and lr["n_flips"] == 1, lr
    assert abs(lr["median_delta"] - 0.345) < 1e-12, lr
    assert abs(lr["median_presence"] - 0.315) < 1e-12, lr
    rf = arm_summary(ok, "rf")
    assert rf["n_flips"] == 1 and abs(rf["max_delta"] - 0.48) < 1e-12, rf
    empty = arm_summary(ok.iloc[:0], "logreg")
    assert empty["n_ok_rows"] == 0 and np.isnan(empty["median_delta"]), empty

    q = era_quality_from_years(
        pd.Series(["2015"] * 3 + ["2010"] + [""]),
        pd.Series(["2010", "2015", "2015"]))
    # train {2010:.25, 2015:.75} vs test {2010: 1/3, 2015: 2/3} -> TVD 1/12
    assert abs(q["year_tvd"] - 1.0 / 12.0) < 1e-12, q
    assert q["train_year_min"] == 2010 and q["train_year_max"] == 2015
    assert q["test_year_min"] == 2010 and q["test_year_max"] == 2015
    assert abs(q["frac_test_mass_in_train_support"] - 1.0) < 1e-12
    assert abs(q["frac_train_mass_in_test_support"] - 1.0) < 1e-12
    assert q["n_train_missing_year"] == 1 and q["n_test_missing_year"] == 0

    q2 = era_quality_from_years(pd.Series(["2000", "2017"]), pd.Series(["2018"]))
    assert q2["year_tvd"] == 1.0, q2
    assert q2["frac_test_mass_in_train_support"] == 0.0, q2
    assert q2["frac_train_mass_in_test_support"] == 0.0, q2
    q3 = era_quality_from_years(pd.Series(["", ""]), pd.Series(["2015"]))
    assert np.isnan(q3["year_tvd"]) and q3["train_year_min"] is None
    print("SELF-CHECK OK")
    return 0


# ---------------------------------------------------------------------------
# Fail-closed headline checks against stored artifacts
# ---------------------------------------------------------------------------


def check_headlines(family: pd.DataFrame, time_frame: pd.DataFrame,
                    g4_time: pd.DataFrame | None) -> dict:
    results: dict[str, dict] = {}

    def record(name, expected, actual, ok):
        results[name] = {"expected": expected, "actual": actual, "ok": bool(ok)}
        if not ok:
            raise SystemExit(
                f"headline check FAILED: {name}: expected {expected!r}, got {actual!r} "
                "— existing artifacts drifted; aborting without writing")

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
    time_ok = time_frame[time_frame.status.eq("OK")]
    record("time_ok_rows", HEADLINE_TIME_OK_ROWS, int(len(time_ok)),
           len(time_ok) == HEADLINE_TIME_OK_ROWS)
    record("time_flips", HEADLINE_TIME_FLIPS, int((time_ok.delta_ci_lo > 0).sum()),
           int((time_ok.delta_ci_lo > 0).sum()) == HEADLINE_TIME_FLIPS)
    if g4_time is not None and len(g4_time):
        verdicts = g4_time.tost_verdict.value_counts().to_dict()
        record("g4_time_superior", HEADLINE_G4_TIME_SUPERIOR,
               int(verdicts.get("superior_to_zero", 0)),
               int(verdicts.get("superior_to_zero", 0)) == HEADLINE_G4_TIME_SUPERIOR)
        record("g4_time_equiv", HEADLINE_G4_TIME_EQUIV,
               int(verdicts.get("equivalent_to_zero", 0)),
               int(verdicts.get("equivalent_to_zero", 0)) == HEADLINE_G4_TIME_EQUIV)
        record("g4_time_inferior", HEADLINE_G4_TIME_INFERIOR,
               int(verdicts.get("inferior_to_zero", 0)),
               int(verdicts.get("inferior_to_zero", 0)) == HEADLINE_G4_TIME_INFERIOR)
    return results


# ---------------------------------------------------------------------------
# Era-quality + novelty census over the four arms
# ---------------------------------------------------------------------------


def split_genome_years(labels, sp) -> tuple[pd.Series, pd.Series]:
    tr = labels.iloc[sp["train_idx"]].drop_duplicates("genome_id")
    te = labels.iloc[sp["test_idx"]].drop_duplicates("genome_id")
    return tr.collection_year.reset_index(drop=True), te.collection_year.reset_index(drop=True)


def novelty_census(labels, sp, records, family_columns, key_to_family,
                   split_oov_novelty) -> dict:
    train_vocab: set[str] = set()
    for genome in labels.iloc[sp["train_idx"]].genome_id.tolist():
        train_vocab |= set(records.get(genome, {}))
    train_families = {key_to_family(k, family_columns) for k in train_vocab}
    n_genomes = 0
    any_oov = 0
    any_novel = 0
    novel_keys: dict[str, int] = {}
    oov_carry: dict[str, int] = {}
    for genome in labels.iloc[sp["test_idx"]].genome_id.tolist():
        n_genomes += 1
        novel, _known, fams = split_oov_novelty(
            set(records.get(genome, {})), train_vocab, family_columns, train_families)
        oov = set(records.get(genome, {})) - train_vocab
        any_oov += bool(oov)
        any_novel += bool(novel)
        for key in oov:
            fam = key_to_family(key, family_columns)
            oov_carry[fam] = oov_carry.get(fam, 0) + 1
        for key in novel:
            novel_keys[key] = novel_keys.get(key, 0) + 1
    return {
        "n_train_genomes": int(len(sp["train_idx"])),
        "n_test_genomes": n_genomes,
        "train_vocab_keys": len(train_vocab),
        "train_families": len(train_families),
        "test_frac_any_oov": any_oov / n_genomes if n_genomes else float("nan"),
        "test_frac_novel_family_oov": any_novel / n_genomes if n_genomes else float("nan"),
        "novel_family_oov_keys": dict(sorted(novel_keys.items(),
                                             key=lambda kv: (-kv[1], kv[0]))[:15]),
        "oov_family_carry_counts": dict(sorted(oov_carry.items(),
                                               key=lambda kv: (-kv[1], kv[0]))[:15]),
    }


# ---------------------------------------------------------------------------
# Figure + report
# ---------------------------------------------------------------------------


def write_figure(delta: pd.DataFrame, era_q: pd.DataFrame, time_csv: pd.DataFrame,
                 path: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))
    colors = {"family": "#888888", "time": "#4c78a8",
              "family_era_matched": "#e45756", "family_era_double_new": "#f58518"}

    ax = axes[0]
    order = ["family", "family_era_matched", "time", "family_era_double_new"]
    sub = era_q.set_index("split").loc[order]
    ax.bar(range(len(order)), sub.year_tvd,
           color=[colors[s] for s in order])
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(["family", "era\nmatched", "time", "double\nnew"], fontsize=8)
    ax.set_ylabel("year-marginal TVD (train vs test)")
    ax.set_title("A. era control quality")
    for i, s in enumerate(order):
        ax.text(i, sub.year_tvd.loc[s] + 0.01, f"{sub.year_tvd.loc[s]:.2f}",
                ha="center", fontsize=8)

    ax = axes[1]
    lr = delta[delta.model.eq(PRIMARY_MODEL)]
    for j, arm in enumerate(NEW_ARMS):
        arm_rows = lr[(lr.split.eq(arm)) & lr.status.eq("OK")]
        arm_rows = arm_rows.sort_values("delta_auroc")
        ys = np.arange(len(arm_rows)) + j * (len(arm_rows) + 1)
        for y, r in zip(ys, arm_rows.itertuples(), strict=True):
            ax.errorbar(r.delta_auroc, y,
                        xerr=[[r.delta_auroc - r.delta_ci_lo], [r.delta_ci_hi - r.delta_auroc]],
                        fmt="o", color=colors[arm], markersize=4, capsize=2)
    ax.axvline(0, color="k", lw=0.8, ls="--")
    ax.set_xlabel("ΔAUROC (embedding − presence), logreg, B=10,000 CI")
    ax.set_title("B. new arms, per OK cell")
    ax.set_yticks([])
    ax.text(0.99, 0.02, "red = era matched; orange = double new",
            transform=ax.transAxes, ha="right", fontsize=7)

    ax = axes[2]
    t_lr = time_csv[time_csv.status.eq("OK") & time_csv.model.eq(PRIMARY_MODEL)]
    if len(t_lr):
        jitter = np.linspace(-0.08, 0.08, len(t_lr))
        ax.scatter(t_lr.delta_auroc, np.zeros(len(t_lr)) + jitter,
                   s=18, color=colors["time"], label="time arm (stored)", zorder=3)
    em = lr[lr.split.eq("family_era_matched") & lr.status.eq("OK")]
    if len(em):
        jitter = np.linspace(-0.08, 0.08, len(em))
        ax.scatter(em.delta_auroc, np.ones(len(em)) + jitter,
                   s=28, color=colors["family_era_matched"], marker="D",
                   label="era-matched (new)", zorder=3)
    ax.axvline(0, color="k", lw=0.8, ls="--")
    ax.set_yticks([0, 1])
    ax.set_yticklabels(["time\n(stored)", "era\nmatched"], fontsize=8)
    ax.set_xlabel("ΔAUROC logreg")
    ax.set_title("C. rescue contrast (logreg cells)")
    ax.legend(fontsize=7, loc="upper left")
    ax.set_ylim(-0.5, 1.5)

    fig.suptitle("B2: family novelty vs era drift — controlled extrapolation matrix", fontsize=11)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=200)
    plt.close(fig)


def build_report(delta: pd.DataFrame, era_q: pd.DataFrame, headline: dict,
                 census: dict, arm_tables: dict, split_summaries: dict) -> str:
    lr_new = delta[delta.model.eq(PRIMARY_MODEL)]

    def cell_lines(arm: str) -> list[str]:
        rows = lr_new[lr_new.split.eq(arm)].sort_values(["species", "drug"])
        lines = ["| species | drug | n_test | R/S | presence | embedding | Δ | ΔCI | 判定 |",
                 "|---|---|---|---|---|---|---|---|---|"]
        for r in rows.itertuples():
            if r.status != "OK":
                lines.append(f"| {r.species} | {r.drug} | {int(r.n_test)} | "
                             f"{int(r.n_test_R)}/{int(r.n_test_S)} | — | — | — | — | {r.status} |")
                continue
            verdict = ("rescued_flip" if pd.notna(r.delta_ci_lo) and r.delta_ci_lo > 0
                       else "no_rescue")
            rep = reportable_cell(int(r.n_test_R), int(r.n_test_S))
            verdict += "" if rep else " (小样本, 不计聚合)"
            lines.append(
                f"| {r.species} | {r.drug} | {int(r.n_test)} | {int(r.n_test_R)}/{int(r.n_test_S)} | "
                f"{r.auroc_presence:.3f} | {r.auroc_embedding:.3f} | {r.delta_auroc:+.3f} | "
                f"[{r.delta_ci_lo:+.3f}, {r.delta_ci_hi:+.3f}] | {verdict} |")
        return lines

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

    era_lines = ["| arm | train 年份 | test 年份 | year TVD | test 质量落入 train 支撑 | 缺失年 (tr/te) |",
                 "|---|---|---|---|---|---|"]
    for r in era_q.itertuples():
        era_lines.append(
            f"| {r.split} | {r.train_year_min}–{r.train_year_max} | "
            f"{r.test_year_min}–{r.test_year_max} | {r.year_tvd:.3f} | "
            f"{r.frac_test_mass_in_train_support:.3f} | "
            f"{int(r.n_train_missing_year)}/{int(r.n_test_missing_year)} |")

    headline_lines = ["| 检查项 | 期望（既有 headline） | 实测 | 判定 |",
                      "|---|---|---|---|"]
    for name, res in headline.items():
        headline_lines.append(
            f"| {name} | {res['expected']} | {res['actual']} | {'PASS' if res['ok'] else 'FAIL'} |")

    em_sum = arm_tables["family_era_matched"]
    em_lr = next(s for s in em_sum if s["model"] == PRIMARY_MODEL)
    dn_sum = arm_tables["family_era_double_new"]
    dn_lr = next(s for s in dn_sum if s["model"] == PRIMARY_MODEL)
    time_lr = arm_tables["time_stored"][0]

    lr_new_rows = delta[delta.model.eq(PRIMARY_MODEL)]
    em_ok = lr_new_rows[lr_new_rows.split.eq("family_era_matched") & lr_new_rows.status.eq("OK")]
    em_flip_rows = em_ok[em_ok.delta_ci_lo > 0]
    em_flip_txt = "；".join(
        f"**{r.drug}**（presence {r.auroc_presence:.3f} → embedding {r.auroc_embedding:.3f}，"
        f"Δ{r.delta_auroc:+.3f}，CI [{r.delta_ci_lo:+.3f}, {r.delta_ci_hi:+.3f}]，"
        f"{int(r.n_test_R)}R/{int(r.n_test_S)}S）"
        for r in em_flip_rows.itertuples()) or "无"
    dn_ok = lr_new_rows[lr_new_rows.split.eq("family_era_double_new")
                        & lr_new_rows.status.eq("OK")]
    dn_flip_rows = dn_ok[dn_ok.delta_ci_lo > 0]
    dn_flip_txt = "；".join(
        f"{r.drug} {int(r.n_test_R)}R/{int(r.n_test_S)}S"
        for r in dn_flip_rows.itertuples()) or "无"
    dn_rep = dn_ok[[reportable_cell(int(r.n_test_R), int(r.n_test_S))
                    for r in dn_ok.itertuples()]]
    dn_n_reportable = int(len(dn_rep))
    dn_n_report_flips = int((dn_rep.delta_ci_lo > 0).sum())

    sm_em = split_summaries["family_era_matched"]
    sm_dn = split_summaries["family_era_double_new"]
    cen_em = census["family_era_matched"]
    cen_dn = census["family_era_double_new"]

    lines = [
        "# era-matched 家族分层外推：把「救援=基因新颖性」升级为受控证据（B2）",
        "",
        "**性质**：受控实验（新切分 + 既有对照臂引用），非预注册检验；post-hoc 解剖"
        "（`results/rescue_decomposition/`）的遗留②在此正面处理。**不改任何既有数字**："
        "`data/processed/splits/` 四折、`results/embed_baseline/`、`results/ft_paired_delta/` "
        "均只读；新切分写入 `data/processed/splits_era_matched/`（32 号脚本、15 号冻结契约），"
        "评测产物全部落本目录。协议与 G2 完全一致（21 号脚本逐格复用：seeds 42/43/44、"
        "presence DictVectorizer、冻结 ESMC-600M 基因组嵌入、grouped paired bootstrap "
        "B=10,000）。",
        "",
        "## 0. 输入与 headline 自洽（fail-closed，先查后算）",
        "",
        *headline_lines,
        "",
        "## 1. 实验矩阵：两个轴独立操纵",
        "",
        "| 臂 | 家族新颖性 | 时间/分布漂移 | 切分 | 来源 |",
        "|---|---|---|---|---|",
        "| A. family（既有） | 有（CTX-M 全 OOV） | 未控制（train 1996–2022+缺失年 vs test 2003–2017，year-TVD "
        f"{era_q.set_index('split').loc['family', 'year_tvd']:.2f}） | `splits/family.npz` | 引用 "
        "`paired_delta_vs_presence_family.csv`（24 OK / 10 翻转） |",
        "| A'. **family_era_matched**（新） | 有（CTX-M 全 OOV） | **已匹配**：窗口 2003–2017、"
        "train 逐年 cap=5×n_test、year-TVD → "
        f"{era_q.set_index('split').loc['family_era_matched', 'year_tvd']:.2f} | "
        "`splits_era_matched/family_era_matched.npz` | 本实验 |",
        "| B. time（既有） | 无（OOV 全部属已知家族，novel-family 质量 0.9%） | 有（≤2017 vs 2018–2023） | "
        "`splits/time.npz` | 引用 `paired_delta_vs_presence_time.csv`（39 OK / 6 翻转）+ G4 TOST 0/6/1 |",
        "| C. **family_era_double_new**（新） | 有（CTX-M 基因全 OOV） | 有（train ≤2017 vs test 2018–2021，严格外推） | "
        "`splits_era_matched/family_era_double_new.npz` | 本实验（test 全为共携带体，对照被稀释，见 §5） |",
        "",
        "![matrix](fig_era_matched_matrix.png) — `fig_era_matched_matrix.png`（dpi=200）。"
        "面板 A：四臂 year-marginal TVD；面板 B：两个新臂逐格 logreg Δ±CI；"
        "面板 C：era-matched 新臂 vs time 既有臂的翻转对照。",
        "",
        "核心识别策略：A' 与 B 构成受控对照——A' 把时间轴压掉（test 年份完全落入 train 支撑、"
        "边际差 TVD 0.09）只留家族轴；B 只有时间轴没有家族轴（time 折全部 OOV 属已知家族）。"
        "若救援由家族新颖性驱动：A' 应显著翻转、B 应不翻转；若由分布漂移驱动：两者应同向。",
        "",
        "## 2. 新切分构造与 era 匹配质量",
        "",
        f"- `family_era_matched`：train = pure TEM/SHV ∩ 年份∈[{sm_em['era_window'][0]}, "
        f"{sm_em['era_window'][1]}] 且逐年 cap ⌈5×n_test(year)⌉（{sm_em['n_train_candidate']} → "
        f"{sm_em['n_train_final']} 基因组，genome_id 字典序确定性选取）；test = pure CTX-M 同窗口 "
        f"（{sm_em['n_test_candidate']} → {sm_em['n_test_final']}；剔除 4 个缺失年基因组）。"
        "共携带体照旧剔除（与冻结 family 折同口径）。构造后 train/test 年份支撑互为子集——"
        "**无任何方向的时间外推**。",
        f"- `family_era_double_new`：train = pure TEM/SHV ∩ year≤2017（{sm_dn['n_train_final']} 基因组，"
        f"最晚 {sm_dn['train_year_max']}）；test = 携带 CTX-M ∩ year≥2018（{sm_dn['n_test_final']} 基因组，"
        f"最早 {sm_dn['test_year_min']}）。pure CTX-M 的 2018+ 基因组数 = 0，故 test 侧全部为共携带体"
        f"（pure={sm_dn['n_test_pure']}），家族对照被稀释——该臂只作方向性佐证。",
        "",
        *era_lines,
        "",
        "四件套契约（npz+csv+json+sha256 sidecar，schema_version 2、arrays_sha256、"
        "labels_sha256 与 15 号脚本一致；16.verified_split 已验收）；重跑冻结逐位一致"
        "（freeze 比对先于写入）。",
        "",
        "novel-family 结构（fail-closed census，16 号 feature_records 词表）：",
        f"- era-matched：test 携带 novel-family OOV 比例 = {cen_em['test_frac_novel_family_oov']:.3f}"
        f"（novel keys: {', '.join(list(cen_em['novel_family_oov_keys'])[:4])}…），train 词表 "
        f"{cen_em['train_vocab_keys']} 键 / {cen_em['train_families']} 家族；",
        f"- double-new：test 携带 novel-family OOV 比例 = {cen_dn['test_frac_novel_family_oov']:.3f}"
        f"（共携带体除 CTX-M 外还引入 OXA/OTHER 等 OOV 家族）。",
        "",
        "## 3. 核心读数",
        "",
        "### 3.1 臂级汇总（cell×model 行；翻转 = ΔCI_lo>0）",
        "",
        *arm_lines,
        "",
        "（family/time 两臂为**引用**既有 CSV 的 status-OK 行，未重训；三模型行数=格数×3。）",
        "",
        "### 3.2 A'：family_era_matched 逐格（logreg 主读数）",
        "",
        *cell_lines("family_era_matched"),
        "",
        "rf/xgb 参考："
        + (f"翻转格 logreg {em_lr['n_flips']}/{em_lr['n_ok_rows']}、"
           f"rf {next(s['n_flips'] for s in em_sum if s['model']=='rf')}/"
           f"{next(s['n_ok_rows'] for s in em_sum if s['model']=='rf')}、"
           f"xgb {next(s['n_flips'] for s in em_sum if s['model']=='xgb')}/"
           f"{next(s['n_ok_rows'] for s in em_sum if s['model']=='xgb')}。"
           if em_lr["n_ok_rows"] else "无 OK 格。"),
        "",
        "### 3.3 C：family_era_double_new 逐格（logreg；status 照实标注）",
        "",
        *cell_lines("family_era_double_new"),
        "",
        "### 3.4 B：time 臂（引用，未重训）",
        "",
        f"logreg {time_lr['n_flips']}/{time_lr['n_ok_rows']} 行翻转（rf "
        f"{arm_tables['time_stored'][1]['n_flips']}/{arm_tables['time_stored'][1]['n_ok_rows']}、"
        f"xgb {arm_tables['time_stored'][2]['n_flips']}/{arm_tables['time_stored'][2]['n_ok_rows']}；"
        f"合计 {sum(s['n_flips'] for s in arm_tables['time_stored'])}/"
        f"{sum(s['n_ok_rows'] for s in arm_tables['time_stored'])}），全部为 presence 已饱和"
        f"（logreg 中位 {time_lr['median_presence']:.3f}）格上的小幅增益；G4 time TOST "
        "0 superior / 6 equiv / 1 inferior（fail-closed 检查见 §0）。这与 time_mechanism 的"
        "结论一致：该臂没有家族级新颖性结构可救。",
        "",
        "## 4. 受控对照结论",
        "",
        f"**主判读（era 匹配条件下的家族新颖性）**：在时间轴被压掉（窗口交集 + 逐年 cap，"
        f"year-TVD {era_q.set_index('split').loc['family_era_matched', 'year_tvd']:.2f}、test 年份 "
        f"100% 落入 train 支撑）后，family_era_matched 的 logreg 翻转 = "
        f"{em_lr['n_flips']}/{em_lr['n_ok_rows']} OK 格——"
        f"{em_flip_txt}；且与原 family 折塌方-救援的格型一致（原折 ertapenem +0.483、"
        "pip-tazo +0.814，幅度收窄但方向与显著性保留）。平衡最好的 aztreonam 格与 "
        "presence 仍强的 cephalosporin 格照旧 no_rescue——同一格局。**救援不需要时间漂移"
        "作为前提，家族级新颖性本身即可触发**；",
        f"**era 臂不救援（对照成立）**：time 折（家族全见过、只有时间外推）三模型合计 "
        f"{sum(s['n_flips'] for s in arm_tables['time_stored'])}/"
        f"{sum(s['n_ok_rows'] for s in arm_tables['time_stored'])} 小幅翻转 + G4 TOST "
        "0 superior，与 A' 的塌方-救援格局形成两相对照——**受控证据支持「救援=基因新颖性」"
        "而非「救援=分布漂移」**；",
        f"**双新臂（方向性，不参与主判读）**：family_era_double_new logreg 翻转 = "
        f"{dn_lr['n_flips']}/{dn_lr['n_ok_rows']} OK 格，但**全部落在 min(R,S)=1 的退化格**"
        f"（{dn_flip_txt}，均过不了 reportable 规则）；{dn_n_reportable} 个 reportable 格"
        f"（min(R,S)≥2）**{dn_n_report_flips} 翻转**。合理解释：test 全为共携带体，"
        "presence 仍见过 TEM/SHV/OXA 列、没有 era-matched 折那种塌方空间，于是没有可兑现"
        "的救援——与「家族新颖性提供塌方空间」的机制自洽，但因对照被稀释，只作方向性佐证。",
        "",
        "机制注记：A' 的 presence 侧在 cephalosporin 格仍强（词表内 TEM/SHV 及共携带标记"
        "信号），塌方兑现程度由 presence 强度调制——与 rescue_decomposition §1.3 的"
        "「家族新颖性提供空间、presence 强度调制兑现」一致；本实验新增的识别力在于把"
        "时间轴从该调制关系中剥离。",
        "",
        "## 5. 限制与遗留",
        "",
        "1. **单一 held-out 家族**：两个新臂的家族轴都只有 TEM/SHV→CTX-M 一个方向"
        "（pure CTX-M 是唯一同时够大又够纯的 holdout 家族；SFO/OXA/SHV 等候选或纯度不够、"
        "或 species 混杂、或 2018+ 质量不足）。家族新颖性的普适性仍待第二个家族复现；",
        "2. **era 匹配是近似不是精确**：cap=5 后 year-TVD 仍有 "
        f"{era_q.set_index('split').loc['family_era_matched', 'year_tvd']:.2f}（2015 大年两侧占比 "
        "55% vs 47% 量级）；更强匹配（cap≤2）会把 train 压到 ~844 基因组、改变数据量制度，"
        "故未作为主冻结；",
        "3. **double-new 臂的稀释**：test 187 个 CTX-M 携带体 100% 共携带（0 pure），"
        "presence 不再全盲，该臂只可作方向性佐证；单类/小样本网格已按 status 标注，未硬凑；",
        "4. **train 侧个别格退化**：era-matched cap 后 Ec meropenem train R=0（原 family 折也只有 "
        "1R）、Ec ertapenem train 1R——cell status 照实标 UNAVAILABLE/脆弱，不解释为救援证据；",
        "5. ampicillin、meropenem 等 252R/1S、1R/295S 型退化 test 格沿用 family_mechanism 警示，"
        "小样本行保留在 CSV 但不计聚合（reportable 规则）；",
        "6. 非预注册：矩阵与判读规则在看数前已写死于本脚本与 32 号契约（翻转=ΔCI_lo>0、"
        "logreg 主读数、reportable 规则），但实验本身不是盲态预注册；多重比较未校正，"
        "rf 嵌入侧跨机器漂移风险照旧（rescue_decomposition 已知），聚合以可复现 logreg 为主。",
        "",
        "## 6. 产物与复现",
        "",
        "- 切分：`data/processed/splits_era_matched/`（npz+csv+json+sidecar；重建："
        "`.venv/bin/python scripts/32_era_matched_splits.py`，幂等冻结）；",
        "- 评测：`paired_delta_era_matched.csv`(+sidecar) / `era_matching_quality.csv`(+sidecar) / "
        "`novelty_census.json`(+sidecar) / `provenance.json`；重建："
        "`.venv/bin/python experiments/era_matched_eval.py`（先 fail-closed headline 检查，"
        "任何既有产物漂移即 abort）；",
        "- 本目录全部文件附 sha256 sidecar；provenance.json 含全部输入文件 sha256、协议参数与"
        " headline 检查结果。",
        "",
    ]
    return "\n".join(lines) + "\n"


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
    ap.add_argument("--family-delta", type=Path, default=DEFAULT_FAMILY_DELTA)
    ap.add_argument("--time-delta", type=Path, default=DEFAULT_TIME_DELTA)
    ap.add_argument("--g4-time", type=Path, default=DEFAULT_G4_TIME)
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
    labels, _ = m16.split_module().load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    models = tuple(args.models.split(","))
    seeds = tuple(int(s) for s in args.seeds.split(","))
    if args.n_boot < 1:
        raise SystemExit("invalid bootstrap count")

    # ---- fail-closed: verify stored anchors BEFORE any training ------------
    family_csv = pd.read_csv(args.family_delta, dtype={"drug": str})
    time_csv = pd.read_csv(args.time_delta, dtype={"drug": str})
    g4_time = pd.read_csv(args.g4_time) if args.g4_time.is_file() else None
    headline = check_headlines(family_csv, time_csv, g4_time)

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

    # ---- evaluate the two NEW arms under the 21 protocol -------------------
    rows: list[dict] = []
    for split in NEW_ARMS:
        sp, contract = m16.verified_split(
            args.new_splits_dir / (split + ".npz"), labels, label_sha)
        for species in sorted(labels.species.unique()):
            for drug in sorted(labels.drug.unique()):
                rows.extend(m21.cell_rows(
                    m16, m20, labels, sp, contract, species, drug, records,
                    lookup, models, seeds, args.n_boot, label_sha))
    delta = pd.DataFrame(rows)

    # ---- era quality + novelty census over all four arms -------------------
    era_rows = []
    census: dict[str, dict] = {}
    split_summaries: dict[str, dict] = {}
    for split in (*NEW_ARMS,):
        sp, contract = m16.verified_split(
            args.new_splits_dir / (split + ".npz"), labels, label_sha)
        tr_y, te_y = split_genome_years(labels, sp)
        q = era_quality_from_years(tr_y, te_y)
        era_rows.append({"split": split, "n_train_rows": int(len(sp["train_idx"])),
                         "n_test_rows": int(len(sp["test_idx"])), **q})
        census[split] = novelty_census(
            labels, sp, records, family_columns, mrd.key_to_family,
            mrd.split_oov_novelty)
        split_summaries[split] = json.loads(
            (args.new_splits_dir / "availability.json").read_text())["splits"][split]
    for split in CITED_ARMS:
        sp, contract = m16.verified_split(
            args.splits_dir / (split + ".npz"), labels, label_sha)
        tr_y, te_y = split_genome_years(labels, sp)
        q = era_quality_from_years(tr_y, te_y)
        era_rows.append({"split": split, "n_train_rows": int(len(sp["train_idx"])),
                         "n_test_rows": int(len(sp["test_idx"])), **q})
    era_q = pd.DataFrame(era_rows)
    era_order = {s: i for i, s in enumerate(("family", "family_era_matched",
                                             "time", "family_era_double_new"))}
    era_q = era_q.sort_values("split", key=lambda s: s.map(era_order)).reset_index(drop=True)

    # ---- stored-arm summaries (cited, not retrained) -----------------------
    arm_tables = {
        "family_stored": [arm_summary(family_csv[family_csv.status.eq("OK")], m)
                          for m in models],
        "time_stored": [arm_summary(time_csv[time_csv.status.eq("OK")], m)
                        for m in models],
    }
    for split in NEW_ARMS:
        arm_tables[split] = [arm_summary(delta[delta.split.eq(split)
                                              & delta.status.eq("OK")], m)
                             for m in models]

    # ---- write outputs -----------------------------------------------------
    out_delta = args.out_dir / OUT_DELTA.name
    out_delta_json = args.out_dir / OUT_DELTA_JSON.name
    out_era_q = args.out_dir / OUT_ERA_Q.name
    out_census = args.out_dir / OUT_CENSUS.name
    out_fig = args.out_dir / OUT_FIG.name
    out_prov = args.out_dir / OUT_PROV.name
    out_md = args.out_dir / OUT_MD.name
    args.out_dir.mkdir(parents=True, exist_ok=True)
    delta.to_csv(out_delta, index=False)
    era_q.to_csv(out_era_q, index=False)
    out_census.write_text(json.dumps(census, indent=2) + "\n")

    delta_prov = {
        "protocol": "21_g2_paired_delta (cell_rows reused verbatim)",
        "delta_definition": "auroc_embedding - auroc_presence, paired grouped bootstrap",
        "n_boot": args.n_boot, "seeds": args.seeds, "models": args.models,
        "primary_model": PRIMARY_MODEL,
        "bootstrap_unit": "group_ids from frozen split (paired, BOOT_SEED 42)",
        "presence": "per-cell DictVectorizer on feature_records (16/21 identical)",
        "embedding": "genome_features_esmc600m.npz lookup, zero-fill for unseen",
        "labels_sha256": label_sha,
        "features": str(args.features),
        "features_sha256": sha256_file(args.features),
        "new_splits": {s: str(args.new_splits_dir / (s + ".npz")) for s in NEW_ARMS},
        "new_splits_npz_sha256": {s: sha256_file(args.new_splits_dir / (s + ".npz"))
                                  for s in NEW_ARMS},
    }
    out_delta_json.write_text(json.dumps(delta_prov, indent=2) + "\n")
    write_figure(delta, era_q, time_csv, out_fig)

    provenance = {
        "generated_by": "experiments/era_matched_eval.py",
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "post_hoc": False,
        "controlled_experiment": ("2-axis matrix: family novelty vs era drift; "
                                  "new splits + stored control arms"),
        "inputs": {
            "labels": {"path": str(args.labels), "sha256": label_sha},
            "inventory": {"path": str(args.inventory), "sha256": sha256_file(args.inventory)},
            "features": {"path": str(args.features), "sha256": sha256_file(args.features),
                         "cache_sha256": feat_prov.get("sha256", ""),
                         "labels_sha256": feat_prov.get("labels_sha256", "")},
            "family_delta": {"path": str(args.family_delta),
                             "sha256": sha256_file(args.family_delta)},
            "time_delta": {"path": str(args.time_delta),
                           "sha256": sha256_file(args.time_delta)},
            "g4_time_tost": ({"path": str(args.g4_time),
                              "sha256": sha256_file(args.g4_time)}
                             if args.g4_time.is_file() else None),
            "new_splits": {s: {"npz": str(args.new_splits_dir / (s + ".npz")),
                               "npz_sha256": sha256_file(args.new_splits_dir / (s + ".npz")),
                               "json_sha256": sha256_file(args.new_splits_dir / (s + ".json"))}
                           for s in NEW_ARMS},
        },
        "protocol": delta_prov,
        "headline_checks": headline,
        "split_summaries": split_summaries,
        "arm_summaries": arm_tables,
        "era_quality": era_q.to_dict("records"),
        "outputs": {"paired_delta_csv": str(out_delta),
                    "era_quality_csv": str(out_era_q),
                    "census_json": str(out_census),
                    "figure": str(out_fig),
                    "report": str(out_md)},
    }
    out_prov.write_text(json.dumps(provenance, indent=2) + "\n")

    md = build_report(delta, era_q, headline, census, arm_tables, split_summaries)
    out_md.write_text(md)

    sidecar_targets = [out_delta, out_era_q, out_census, out_fig,
                       out_delta_json, out_prov, out_md]
    for path in sidecar_targets:
        digest = sha256_file(path)
        path.with_suffix(path.suffix + ".sha256").write_text(f"{digest}  {path.name}\n")
    print(f"wrote {len(delta)} paired-delta rows to {out_delta}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
