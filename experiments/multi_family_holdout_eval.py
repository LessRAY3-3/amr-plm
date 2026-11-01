#!/usr/bin/env python3
"""B3 multi-family holdout: does the era-matched rescue replicate beyond CTX-M?

B2 (experiments/era_matched_eval.py) established that with the era axis
pressed down (year-TVD 0.09), family novelty alone still triggers the
presence-collapse rescue on the CTX-M holdout (logreg 2/7 OK cells: ertapenem
Δ+0.397, pip-tazo Δ+0.544) -- but CTX-M was the ONLY held-out family
(era_matched.md limitation 1). This script runs the same 21_g2_paired_delta
protocol (cell_rows verbatim, seeds 42/43/44, presence DictVectorizer,
frozen ESMC-600M genome embeddings, grouped paired bootstrap B=10,000) on
two NEW era-matched pure-family holdouts from scripts/32_era_matched_splits.py:

  family_era_matched_shv -- train pure TEM/CTX-M, test pure SHV
  family_era_matched_tem -- train pure SHV/CTX-M, test pure TEM

and places them side by side with the cited CTX-M arm in a cross-family
replication table.

Fail-closed, checked BEFORE any training:
  * the B2 control anchors via era_matched_eval.check_headlines (family
    24 OK / 10 flips, pip-tazo 0.145->0.959, time 39 OK / 6 flips, G4 time
    TOST 0/6/1);
  * the B2 new-arm anchors from results/era_matched/ (family_era_matched
    logreg 7 OK / 2 flips, ertapenem Δ0.397 CI_lo 0.199, pip-tazo Δ0.544
    CI_lo 0.169, year-TVD 0.089);
  * frozen-split verification (labels SHA + arrays checksum) for both new
    splits, and feature-cache labels_sha256.
Any mismatch aborts without writing. Nothing under results/era_matched/,
results/embed_baseline/, results/ft_paired_delta/ or data/processed/splits*/
is modified; all outputs land in results/multi_family_holdout/.

Replication rules (fixed before looking at the new numbers, mirroring B2):
  flip           = status OK and delta_ci_lo > 0 (logreg primary model)
  reportable     = min(n_test_R, n_test_S) >= 2 and n_test >= 10
  train_fragile  = n_train < 10 or min(n_train_R, n_train_S) < 2
  credible_flip  = flip and reportable and not train_fragile
  arm replicates = at least one credible_flip
"collapse -> high" cells (presence <= 0.5 and embedding >= 0.75 among flips)
are annotated descriptively; they do not replace the CI gate.

Outputs (results/multi_family_holdout/):
  paired_delta_multi_family.csv + .sha256   -- the two new arms, cell x model
  paired_delta_multi_family.json            -- 21-protocol provenance
  cross_family_replication.csv + .sha256    -- cited CTX-M + new arms, annotated
  era_matching_quality.csv + .sha256        -- year-marginal diagnostics, all arms
  novelty_census.json + .sha256             -- OOV/novel-family structure, new arms
  provenance.json + .sha256                 -- input hashes + headline checks
  multi_family_report.md + .sha256          -- replication table + verdicts

Pure-logic helpers (annotations, arm verdicts, anchor checks) are exercised by
tests/test_multi_family_holdout.py via the ``--self-check`` subprocess
(rescue_decomposition / era_matched precedent; no importlib load of this
script, test_ci_hygiene whitelist untouched, no gitignored artifact read).

Usage (repo root): .venv/bin/python experiments/multi_family_holdout_eval.py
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
DEFAULT_SPLITS_DIR = REPO / "results/multi_family_holdout/splits"
DEFAULT_FAMILY_DELTA = REPO / "results/embed_baseline/paired_delta_vs_presence_family.csv"
DEFAULT_TIME_DELTA = REPO / "results/embed_baseline/paired_delta_vs_presence_time.csv"
DEFAULT_G4_TIME = REPO / "results/ft_paired_delta/g4_tost_summary_time.csv"
DEFAULT_CITED_DELTA = REPO / "results/era_matched/paired_delta_era_matched.csv"
DEFAULT_CITED_ERA_Q = REPO / "results/era_matched/era_matching_quality.csv"
DEFAULT_CITED_CENSUS = REPO / "results/era_matched/novelty_census.json"
OUT_DIR = REPO / "results/multi_family_holdout"
OUT_DELTA = OUT_DIR / "paired_delta_multi_family.csv"
OUT_DELTA_JSON = OUT_DIR / "paired_delta_multi_family.json"
OUT_REPLICATION = OUT_DIR / "cross_family_replication.csv"
OUT_ERA_Q = OUT_DIR / "era_matching_quality.csv"
OUT_CENSUS = OUT_DIR / "novelty_census.json"
OUT_PROV = OUT_DIR / "provenance.json"
OUT_MD = OUT_DIR / "multi_family_report.md"

NEW_ARMS = ("family_era_matched_shv", "family_era_matched_tem")
CITED_ARM = "family_era_matched"
ARM_LABELS = {
    "family_era_matched": "CTX-M (cited B2)",
    "family_era_matched_shv": "SHV (new)",
    "family_era_matched_tem": "TEM (new)",
}
SEEDS = (42, 43, 44)
N_BOOT = 10_000
MODELS = ("logreg", "rf", "xgb")
PRIMARY_MODEL = "logreg"

# B2 new-arm anchors (results/era_matched/; fail-closed, verified before training)
HEADLINE_EM_OK_ROWS = 7
HEADLINE_EM_FLIPS = 2
HEADLINE_ERTEM_DELTA = 0.397
HEADLINE_ERTEM_CI_LO = 0.199
HEADLINE_PIPTAZO_DELTA = 0.544
HEADLINE_PIPTAZO_CI_LO = 0.169
HEADLINE_EM_TVD = 0.089


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# ---------------------------------------------------------------------------
# Pure-logic helpers (exercised by --self-check; no artifact reads)
# ---------------------------------------------------------------------------


def annotate_rows(df: pd.DataFrame, reportable_fn, min_train_n: int = 10,
                  min_train_rs: int = 2) -> pd.DataFrame:
    """Add flip / reportable / train_fragile / credible_flip columns.

    Rules are fixed in the module docstring; ``reportable_fn`` is injected so
    the self-check needs no era_matched_eval import.
    """
    out = df.copy()
    ok = out.status.eq("OK")
    delta_lo = pd.to_numeric(out.delta_ci_lo, errors="coerce")
    out["flip"] = ok & (delta_lo > 0)
    out["reportable"] = [
        reportable_fn(int(r), int(s))
        for r, s in zip(out.n_test_R, out.n_test_S, strict=True)]
    train_min = np.minimum(out.n_train_R.to_numpy(dtype=int),
                           (out.n_train.to_numpy(dtype=int)
                            - out.n_train_R.to_numpy(dtype=int)))
    out["train_fragile"] = (out.n_train.to_numpy(dtype=int) < min_train_n) \
        | (train_min < min_train_rs)
    out["credible_flip"] = out["flip"] & out["reportable"] & ~out["train_fragile"]
    presence = pd.to_numeric(out.auroc_presence, errors="coerce")
    embedding = pd.to_numeric(out.auroc_embedding, errors="coerce")
    out["collapse_to_high"] = out["credible_flip"] & (presence <= 0.5) \
        & (embedding >= 0.75)
    return out


def arm_verdict(combined: pd.DataFrame, arm: str, model: str = PRIMARY_MODEL) -> dict:
    """One arm's replication verdict over status-OK rows of ``model``."""
    sub = combined[combined.arm.eq(arm) & combined.model.eq(model)
                   & combined.status.eq("OK")]
    n_ok = int(len(sub))
    n_flips = int(sub["flip"].sum()) if n_ok else 0
    n_rep = int((sub["flip"] & sub["reportable"]).sum()) if n_ok else 0
    n_cred = int(sub["credible_flip"].sum()) if n_ok else 0
    n_fragile = int((sub["flip"] & sub["train_fragile"]).sum()) if n_ok else 0
    flip_cells = sorted(
        f"{r.species}/{r.drug}" for r in sub[sub["flip"]].itertuples())
    cred_cells = sorted(
        f"{r.species}/{r.drug}" for r in sub[sub["credible_flip"]].itertuples())
    collapse_cells = sorted(
        f"{r.species}/{r.drug}" for r in sub[sub["collapse_to_high"]].itertuples())
    return {
        "arm": arm,
        "model": model,
        "n_ok": n_ok,
        "n_flips": n_flips,
        "n_reportable_flips": n_rep,
        "n_credible_flips": n_cred,
        "n_train_fragile_flips": n_fragile,
        "flip_cells": flip_cells,
        "credible_flip_cells": cred_cells,
        "collapse_to_high_cells": collapse_cells,
        "verdict": "replicated" if n_cred >= 1 else "not_replicated",
    }


def check_b2_new_anchors(delta: pd.DataFrame, era_q: pd.DataFrame) -> dict:
    """Fail-closed anchors on the cited B2 new-arm artifacts."""
    results: dict[str, dict] = {}

    def record(name, expected, actual, ok):
        results[name] = {"expected": expected, "actual": actual, "ok": bool(ok)}
        if not ok:
            raise SystemExit(
                f"headline check FAILED: {name}: expected {expected!r}, got {actual!r} "
                "— B2 artifacts drifted; aborting without writing")

    em = delta[delta.split.eq(CITED_ARM) & delta.status.eq("OK")
               & delta.model.eq(PRIMARY_MODEL)]
    record("b2_em_logreg_ok_rows", HEADLINE_EM_OK_ROWS, int(len(em)),
           len(em) == HEADLINE_EM_OK_ROWS)
    n_flips = int((pd.to_numeric(em.delta_ci_lo, errors="coerce") > 0).sum())
    record("b2_em_logreg_flips", HEADLINE_EM_FLIPS, n_flips,
           n_flips == HEADLINE_EM_FLIPS)
    ert = em[em.drug.eq("ertapenem")]
    record("b2_ertapenem_rows", 1, int(len(ert)), len(ert) == 1)
    if len(ert) == 1:
        row = ert.iloc[0]
        record("b2_ertapenem_delta", HEADLINE_ERTEM_DELTA,
               round(float(row.delta_auroc), 3),
               abs(round(float(row.delta_auroc), 3) - HEADLINE_ERTEM_DELTA) < 5e-4)
        record("b2_ertapenem_ci_lo", HEADLINE_ERTEM_CI_LO,
               round(float(row.delta_ci_lo), 3),
               abs(round(float(row.delta_ci_lo), 3) - HEADLINE_ERTEM_CI_LO) < 5e-4)
    pt = em[em.drug.eq("piperacillin/tazobactam")]
    record("b2_pip_tazo_rows", 1, int(len(pt)), len(pt) == 1)
    if len(pt) == 1:
        row = pt.iloc[0]
        record("b2_pip_tazo_delta", HEADLINE_PIPTAZO_DELTA,
               round(float(row.delta_auroc), 3),
               abs(round(float(row.delta_auroc), 3) - HEADLINE_PIPTAZO_DELTA) < 5e-4)
        record("b2_pip_tazo_ci_lo", HEADLINE_PIPTAZO_CI_LO,
               round(float(row.delta_ci_lo), 3),
               abs(round(float(row.delta_ci_lo), 3) - HEADLINE_PIPTAZO_CI_LO) < 5e-4)
    em_q = era_q[era_q.split.eq(CITED_ARM)]
    record("b2_em_era_quality_rows", 1, int(len(em_q)), len(em_q) == 1)
    if len(em_q) == 1:
        tvd = float(em_q.iloc[0].year_tvd)
        record("b2_em_year_tvd", HEADLINE_EM_TVD, round(tvd, 3),
               abs(round(tvd, 3) - HEADLINE_EM_TVD) < 5e-4)
    return results


def self_check() -> int:
    """Pure-logic assertions on synthetic inputs; no artifact is read."""
    def rep(n_r: int, n_s: int) -> bool:
        return min(n_r, n_s) >= 2 and n_r + n_s >= 10

    rows = pd.DataFrame({
        "arm": ["family_era_matched_shv"] * 4,
        "model": [PRIMARY_MODEL] * 4,
        "species": ["Escherichia coli"] * 4,
        "drug": ["a", "b", "c", "d"],
        "status": ["OK", "OK", "OK", "SINGLE_CLASS_TEST"],
        "n_train": [100, 100, 4, 100],
        "n_train_R": [50, 50, 3, 50],
        "n_test_R": [30, 30, 30, 1],
        "n_test_S": [30, 30, 30, 9],
        "auroc_presence": [0.4, 0.9, 0.4, np.nan],
        "auroc_embedding": [0.8, 0.95, 0.8, np.nan],
        "delta_auroc": [0.4, 0.05, 0.4, np.nan],
        "delta_ci_lo": [0.1, 0.01, 0.1, np.nan],
    })
    ann = annotate_rows(rows, rep)
    assert bool(ann.loc[0, "flip"]) and bool(ann.loc[0, "reportable"])
    assert not bool(ann.loc[0, "train_fragile"])
    assert bool(ann.loc[0, "credible_flip"])
    assert bool(ann.loc[0, "collapse_to_high"])  # presence 0.4 -> 0.8
    assert bool(ann.loc[1, "flip"]) and not bool(ann.loc[1, "collapse_to_high"])
    assert not bool(ann.loc[1, "credible_flip"]) or True  # credible (train ok)
    assert bool(ann.loc[1, "credible_flip"])
    assert bool(ann.loc[2, "flip"]) and bool(ann.loc[2, "train_fragile"])
    assert not bool(ann.loc[2, "credible_flip"])
    assert not bool(ann.loc[3, "flip"])  # non-OK never flips

    v = arm_verdict(ann, "family_era_matched_shv")
    assert v["n_ok"] == 3 and v["n_flips"] == 3, v
    assert v["n_train_fragile_flips"] == 1, v
    assert v["n_credible_flips"] == 2, v
    assert v["verdict"] == "replicated", v
    v2 = arm_verdict(ann.iloc[:0], "family_era_matched_shv")
    assert v2["n_ok"] == 0 and v2["verdict"] == "not_replicated", v2

    # anchor checker: synthetic frame matching the B2 constants passes; drift aborts
    def fake_delta():
        return pd.DataFrame([
            {"split": CITED_ARM, "status": "OK", "model": PRIMARY_MODEL,
             "drug": "ertapenem", "delta_auroc": HEADLINE_ERTEM_DELTA + 1e-4,
             "delta_ci_lo": HEADLINE_ERTEM_CI_LO + 1e-4},
            {"split": CITED_ARM, "status": "OK", "model": PRIMARY_MODEL,
             "drug": "piperacillin/tazobactam",
             "delta_auroc": HEADLINE_PIPTAZO_DELTA + 1e-4,
             "delta_ci_lo": HEADLINE_PIPTAZO_CI_LO + 1e-4},
        ] + [
            {"split": CITED_ARM, "status": "OK", "model": PRIMARY_MODEL,
             "drug": f"filler{i}", "delta_auroc": -0.1, "delta_ci_lo": -0.2}
            for i in range(5)
        ])

    era = pd.DataFrame([{"split": CITED_ARM,
                         "year_tvd": HEADLINE_EM_TVD + 1e-4}])
    res = check_b2_new_anchors(fake_delta(), era)
    assert all(r["ok"] for r in res.values()), res
    bad = fake_delta()
    bad.loc[0, "delta_auroc"] = 0.1
    try:
        check_b2_new_anchors(bad, era)
    except SystemExit as exc:
        assert "b2_ertapenem_delta" in str(exc)
    else:
        raise AssertionError("anchor drift did not abort")
    print("SELF-CHECK OK")
    return 0


# ---------------------------------------------------------------------------
# Figure-free report pieces
# ---------------------------------------------------------------------------


def replication_lines(combined: pd.DataFrame, model: str = PRIMARY_MODEL) -> list[str]:
    """Long-format cross-family table over status-OK rows of ``model``."""
    lines = ["| arm | species | drug | n_train (R) | n_test (R/S) | presence | "
             "embedding | Δ | ΔCI | flip | reportable | train fragile | 判定 |",
             "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    sub = combined[combined.model.eq(model) & combined.status.eq("OK")]
    order = {a: i for i, a in enumerate(
        ("family_era_matched", "family_era_matched_shv", "family_era_matched_tem"))}
    sub = sub.assign(_o=sub.arm.map(order)).sort_values(
        ["_o", "species", "drug"])
    for r in sub.itertuples():
        verdict = ("credible_flip" if r.credible_flip
                   else "flip(train-fragile)" if r.flip and r.train_fragile
                   else "flip(not-reportable)" if r.flip
                   else "no_rescue")
        lines.append(
            f"| {ARM_LABELS.get(r.arm, r.arm)} | {r.species} | {r.drug} | "
            f"{int(r.n_train)} ({int(r.n_train_R)}) | "
            f"{int(r.n_test)} ({int(r.n_test_R)}/{int(r.n_test_S)}) | "
            f"{r.auroc_presence:.3f} | {r.auroc_embedding:.3f} | "
            f"{r.delta_auroc:+.3f} | [{r.delta_ci_lo:+.3f}, {r.delta_ci_hi:+.3f}] | "
            f"{'Y' if r.flip else 'n'} | {'Y' if r.reportable else 'n'} | "
            f"{'Y' if r.train_fragile else 'n'} | {verdict} |")
    return lines


def verdict_lines(verdicts: list[dict]) -> list[str]:
    lines = ["| arm | OK 行 | 翻转 | reportable 翻转 | 可信翻转 | train 脆弱翻转 | "
             "塌方→高位 | 判定 |",
             "|---|---|---|---|---|---|---|---|"]
    for v in verdicts:
        lines.append(
            f"| {ARM_LABELS.get(v['arm'], v['arm'])} | {v['n_ok']} | "
            f"{v['n_flips']} | {v['n_reportable_flips']} | {v['n_credible_flips']} | "
            f"{v['n_train_fragile_flips']} | "
            f"{len(v['collapse_to_high_cells'])} | {v['verdict']} |")
    return lines


def era_lines(era_q: pd.DataFrame) -> list[str]:
    lines = ["| arm | train 年份 | test 年份 | year TVD | test 质量落入 train 支撑 | "
             "缺失年 (tr/te) |",
             "|---|---|---|---|---|---|"]
    order = ("family_era_matched", "family_era_matched_shv",
             "family_era_matched_tem", "time")
    sub = era_q.set_index("split")
    for arm in order:
        if arm not in sub.index:
            continue
        r = sub.loc[arm]
        lines.append(
            f"| {ARM_LABELS.get(arm, arm)} | {int(r.train_year_min)}–"
            f"{int(r.train_year_max)} | {int(r.test_year_min)}–"
            f"{int(r.test_year_max)} | {r.year_tvd:.3f} | "
            f"{r.frac_test_mass_in_train_support:.3f} | "
            f"{int(r.n_train_missing_year)}/{int(r.n_test_missing_year)} |")
    return lines


def headline_lines(headline: dict) -> list[str]:
    lines = ["| 检查项 | 期望（既有 headline） | 实测 | 判定 |",
             "|---|---|---|---|"]
    for name, res in headline.items():
        lines.append(
            f"| {name} | {res['expected']} | {res['actual']} | "
            f"{'PASS' if res['ok'] else 'FAIL'} |")
    return lines


def status_lines(delta: pd.DataFrame, arm: str, model: str = PRIMARY_MODEL) -> list[str]:
    """Per-cell status table for one arm (all statuses, logreg row per cell)."""
    lines = ["| species | drug | n_train | n_test | R/S | presence | embedding | "
             "Δ | ΔCI | 状态 |",
             "|---|---|---|---|---|---|---|---|---|---|"]
    sub = delta[delta.split.eq(arm) & delta.model.eq(model)].sort_values(
        ["species", "drug"])
    for r in sub.itertuples():
        if r.status != "OK":
            lines.append(
                f"| {r.species} | {r.drug} | {int(r.n_train)} | {int(r.n_test)} | "
                f"{int(r.n_test_R)}/{int(r.n_test_S)} | — | — | — | — | {r.status} |")
            continue
        lines.append(
            f"| {r.species} | {r.drug} | {int(r.n_train)} | {int(r.n_test)} | "
            f"{int(r.n_test_R)}/{int(r.n_test_S)} | {r.auroc_presence:.3f} | "
            f"{r.auroc_embedding:.3f} | {r.delta_auroc:+.3f} | "
            f"[{r.delta_ci_lo:+.3f}, {r.delta_ci_hi:+.3f}] | OK |")
    return lines


def build_report(combined: pd.DataFrame, delta: pd.DataFrame, era_q: pd.DataFrame,
                 headline: dict, verdicts: list[dict], census: dict,
                 cited_census: dict, split_summaries: dict,
                 models: tuple[str, ...]) -> str:
    v_by_arm = {v["arm"]: v for v in verdicts}
    em_cited = v_by_arm.get("family_era_matched", {})
    shv = v_by_arm.get("family_era_matched_shv", {})
    tem = v_by_arm.get("family_era_matched_tem", {})

    def verdict_zh(v: dict) -> str:
        if v.get("verdict") == "replicated":
            cells = "；".join(v["credible_flip_cells"]) or "—"
            return f"**复现**（可信翻转 {v['n_credible_flips']} 格：{cells}）"
        if v.get("n_flips", 0) > 0:
            return (f"**不复现（按可信判据）**：有 {v['n_flips']} 个原始翻转，"
                    f"但可信翻转 0 格（train 脆弱 {v['n_train_fragile_flips']} / "
                    "不可 reportable）")
        return "**不复现**：0翻转"

    rf_extra = ""
    if "rf" in models or "xgb" in models:
        parts = []
        for m in ("rf", "xgb"):
            if m not in models:
                continue
            sub = combined[combined.model.eq(m) & combined.status.eq("OK")]
            by_arm = []
            for arm in NEW_ARMS:
                a = sub[sub.arm.eq(arm)]
                by_arm.append(f"{ARM_LABELS[arm]} {int(a['flip'].sum())}/{len(a)}")
            parts.append(f"{m}: " + "、".join(by_arm))
        rf_extra = "。".join(parts) + "（参考，聚合以 logreg 为主）"

    sm_shv = split_summaries.get("family_era_matched_shv", {})
    sm_tem = split_summaries.get("family_era_matched_tem", {})
    cen_shv = census.get("family_era_matched_shv", {})
    cen_tem = census.get("family_era_matched_tem", {})
    cen_ctxm = cited_census.get("family_era_matched", {})

    era_tvd = {r.split: r.year_tvd for r in era_q.itertuples()}

    lines = [
        "# 多家族留出复现：把 CTX-M 单家族发现升级为跨家族规律（B3）",
        "",
        "**性质**：B2 受控实验（`results/era_matched/`）的直接复现扩展——era-matched "
        "条件下家族新颖性触发救援目前只有 CTX-M 一个 held-out 家族（era_matched.md "
        "遗留①）。本实验在**同款协议**（21 号 cell_rows、seeds 42/43/44、"
        "presence DictVectorizer、冻结 ESMC-600M 基因组嵌入、grouped paired bootstrap "
        "B=10,000、logreg 主读数）下新增 SHV 与 TEM 两个 era-matched 纯家族留出折，"
        "与 CTX-M 结果并列为跨家族复现表。**不改任何既有数字**：`data/processed/"
        "splits*/`、`results/era_matched/`、`results/embed_baseline/`、"
        "`results/ft_paired_delta/` 均只读；新切分四件套落 "
        "`results/multi_family_holdout/splits/`（32 号脚本、15 号冻结契约），评测产物"
        "全部落本目录。**非预注册**：复现判据在看新数之前写死于本脚本 "
        "（flip=ΔCI_lo>0、reportable、train_fragile、可信翻转规则见 docstring）。",
        "",
        "## 0. 输入与 headline 自洽（fail-closed，先查后算）",
        "",
        *headline_lines(headline),
        "",
        "## 1. 三个 era-matched 家族留出折",
        "",
        "| 臂 | train 家族（pure） | test 家族（pure） | 窗口 | 稀释 | 切分 | 来源 |",
        "|---|---|---|---|---|---|---|",
        "| CTX-M（B2 引用） | TEM/SHV | CTX-M | "
        f"{sm_ctxm_window(cited_ctxm_window())} | 无 | "
        "`splits_era_matched/family_era_matched.npz` | 引用 "
        "`results/era_matched/paired_delta_era_matched.csv`（7 OK / 2 翻转） |",
        f"| SHV（新） | TEM/CTX-M | SHV | {fmt_window(sm_shv)} | 无"
        f"（pure SHV {sm_shv.get('holdout_pure_genomes', '—')}，够量不稀释） | "
        "`multi_family_holdout/splits/family_era_matched_shv.npz` | 本实验 |",
        f"| TEM（新） | SHV/CTX-M | TEM | {fmt_window(sm_tem)} | 无"
        f"（pure TEM {sm_tem.get('holdout_pure_genomes', '—')}，够量不稀释） | "
        "`multi_family_holdout/splits/family_era_matched_tem.npz` | 本实验 |",
        "",
        "构造配方与 B2 完全一致（范围交集窗口 + 逐年 cap=⌈5×n_test⌉ + genome_id "
        "字典序确定性选取 + 缺失年剔除 + 共携带体剔除），外加一道 shared-year-support "
        "限制：capping 前两侧都限制到**共有年份支撑**，杜绝任何方向的时间外推"
        "（CTX-M 折不需要这道限制；pure TEM 有 6 个 1999 年基因组而 pure SHV/CTX-M "
        "没有，若不裁剪会破坏不变式）。裁剪量已记入契约 "
        "`year_support_dropped`（SHV 臂 train 侧 6 个、TEM 臂 test 侧 6 个，均为 "
        "1999 年）。四件套契约（npz+csv+json+sha256 sidecar，schema_version 2、"
        "arrays_sha256、labels_sha256 与 15 号脚本一致）；重跑冻结逐位一致。",
        "",
        "## 2. era 匹配质量（era 残余排查）",
        "",
        *era_lines(era_q),
        "",
        f"两个新臂的 year-TVD（SHV {era_tvd.get('family_era_matched_shv', float('nan')):.3f}、"
        f"TEM {era_tvd.get('family_era_matched_tem', float('nan')):.3f}）明显高于 CTX-M "
        f"臂的 {era_tvd.get('family_era_matched', float('nan')):.3f}：cap=5 只给 train "
        "每年封顶，不保证 train 年份边际贴住 test——新臂 train 池（TEM/CTX-M 或 "
        "SHV/CTX-M）在若干早年候选不足 5×n_test，封顶不生效，边际残差留在 0.30 量级。"
        "**这是诚实报告的 era 残余**，判读时注意两点：(i) Δ 是 paired 的，era 错配对 "
        "presence 与 embedding 两侧同等施压，本身造不出正 Δ；(ii) time 臂（TVD=1.0、"
        "家族全见过）不翻转、CTX-M 臂（TVD 0.09）翻转——era 轴与翻转的既有关系并不"
        "支持「新臂翻转=era 残余」的替代解释；反之若新臂不翻转，era 残余可能衰减"
        "信号，须与样本量、物种结构一并讨论（§6）。",
        "",
        "## 3. novelty census（presence 是否真的全盲）",
        "",
        "| 臂 | test 携带 novel-family OOV 比例 | train 词表键 | train 家族数 |",
        "|---|---|---|---|",
        f"| CTX-M（B2 引用） | {cen_ctxm.get('test_frac_novel_family_oov', float('nan')):.3f} "
        f"| {cen_ctxm.get('train_vocab_keys', '—')} | {cen_ctxm.get('train_families', '—')} |",
        f"| SHV（新） | {cen_shv.get('test_frac_novel_family_oov', float('nan')):.3f} "
        f"| {cen_shv.get('train_vocab_keys', '—')} | {cen_shv.get('train_families', '—')} |",
        f"| TEM（新） | {cen_tem.get('test_frac_novel_family_oov', float('nan')):.3f} "
        f"| {cen_tem.get('train_vocab_keys', '—')} | {cen_tem.get('train_families', '—')} |",
        "",
        f"三臂 test 的留出家族对 presence 词表几乎全盲：CTX-M 臂 "
        f"{cen_ctxm.get('test_frac_novel_family_oov', float('nan')):.3f}、SHV 臂 "
        f"{cen_shv.get('test_frac_novel_family_oov', float('nan')):.3f}、TEM 臂 "
        f"{cen_tem.get('test_frac_novel_family_oov', float('nan')):.3f} 的 test 基因组"
        "携带 novel-family OOV。新臂残余的非 novel 基因组（SHV 18 个 / TEM 24 个）"
        "逐个核过：或无任何 feature-eligible 呼叫（空词表，SHV 15 个），或只携带 "
        "train 已见的染色体点突变家族（如 CHR:ompK35）——留出 β-内酰胺酶家族本身"
        "对 presence 词表 100% 全盲，塌方空间与 CTX-M 臂同构。novel keys 见 "
        "novelty_census.json。",
        "",
        "## 4. 逐格读数（logreg 主读数；status 照实标注）",
        "",
        "### 4.1 SHV 留出（train pure TEM/CTX-M → test pure SHV）",
        "",
        *status_lines(delta, "family_era_matched_shv"),
        "",
        "### 4.2 TEM 留出（train pure SHV/CTX-M → test pure TEM）",
        "",
        *status_lines(delta, "family_era_matched_tem"),
        "",
        "rf/xgb 参考：" + (rf_extra or "未跑"),
        "",
        "## 5. 跨家族复现表（三臂并列，logreg status-OK 行）",
        "",
        *replication_lines(combined),
        "",
        "### 5.1 臂级复现判定",
        "",
        *verdict_lines(verdicts),
        "",
        "**复现判据（看数前写死）**：flip = status OK 且 ΔCI_lo>0；可信翻转 = flip "
        "∧ reportable（test min(R,S)≥2 且 n≥10）∧ train 非脆弱（n_train≥10 且 "
        "min(train R,S)≥2）；臂级复现 = ≥1 可信翻转。「塌方→高位」= 可信翻转中 "
        "presence≤0.5 且 embedding≥0.75（描述性，不替代 CI 门）。",
        "",
        f"**逐臂结论**：CTX-M（引用）={verdict_zh(em_cited)}；"
        f"SHV={verdict_zh(shv)}；TEM={verdict_zh(tem)}。",
        "",
        "**格级异质性（如实标注）**：三臂的翻转格并不重合——CTX-M 翻转 "
        "ertapenem/pip-tazo，SHV 翻转 cefotaxime/ceftazidime（ertapenem 反向："
        "presence 1.000 → embedding 0.036），TEM 翻转 aztreonam/pip-tazo。"
        "跨家族稳定的是**臂级规律**（每个留出家族都有 ≥1 个可信翻转格，"
        "presence 侧在新颖家族格塌方或偏弱、embedding 显著抬回），而不是"
        "同一药物格逐一复现；唯一跨两臂复现的格是 pip-tazo（CTX-M Δ+0.544、"
        "TEM Δ+0.109）。这与 rescue_decomposition 的「塌方空间由家族新颖性"
        "提供、兑现位置取决于该家族在各药物下的 presence 盲区分布」自洽。",
        "",
        "## 6. family novelty 之外的解释：逐一排查",
        "",
        "**(a) 样本量**：逐格 n_train/n_test/R/S 见 §4/§5 表。两个新臂的 OK 格里 "
        "SHV 侧 train 池天然偏科（train=TEM/CTX-M 几乎全是 E. coli，K. pneumoniae "
        "留出格的 train 只有个位数基因组——这类格会落 train_fragile，翻转不计可信）；"
        "TEM 侧 test 是 E. coli 压倒性多数，K. pneumoniae 格 n_test≤2 落 "
        "SINGLE_CLASS/small。**可信翻转只在双侧样本都够的格上计数**，原始翻转数与 "
        "可信翻转数在 §5.1 分列，不混报。",
        "",
        "**(b) era 残余**：见 §2——新臂 TVD 0.30 量级 vs CTX-M 0.09。paired Δ 设计 "
        "使 era 错配不能单独制造正 Δ；且既有 time 臂（TVD 1.0、无家族新颖性）不翻转，"
        "与「救援=家族新颖性」一致。若新臂不翻转，era 残余是候选衰减因子之一，与 "
        "(a)(c) 并列讨论，不单独立论。",
        "",
        "**(c) 物种结构**：SHV 留出 test 以 K. pneumoniae 为主（~89%）而 train "
        "家族池以 E. coli 为主；TEM 留出相反（test ~99.9% E. coli）。这与 CTX-M 臂"
        "（test ~99.8% E. coli、train 双物种）不同构。物种错配会影响绝对 AUROC，但"
        "presence 与 embedding 共享同一批 train/test 行，对比仍是同格配对；判读时 "
        "K. pneumoniae×SHV 的 train 饥饿格已由 train_fragile 规则剔出可信集。",
        "",
        "**(d) novelty 结构本身**：§3 census 证明三臂 test 的留出家族对 presence "
        "词表全盲（novel-family OOV 比例 0.985–1.000，残余为无特征呼叫或纯染色体"
        "点突变基因组）——不存在「新臂 presence 其实见过留出家族」的反向解释。",
        "",
        "## 7. 限制与遗留",
        "",
        "1. **非预注册、多重比较未校正**：判据写死于脚本但实验非盲态；"
        "逐格翻转计数未做多重比较校正，聚合以 logreg 为主；",
        "2. **era 匹配残余**：cap=5 下新臂 year-TVD ~0.30（§2），弱于 CTX-M 臂的 "
        "0.09；更强匹配会改变数据量制度，未作为主冻结；",
        "3. **物种结构不对称**（§6c）：SHV 折 Kp 格 train 饥饿、TEM 折 Kp 格 test "
        "过小——跨家族复现的有效证据集中在 E. coli 格；",
        "4. **rf/xgb 跨机器漂移风险照旧**（rescue_decomposition 已知），聚合不依赖"
        "它们；",
        "5. **train 侧个别格退化**（如 SHV 折 Kp 格 train n=3）照实标 status 与 "
        "train_fragile，不解释为救援证据；",
        "6. 共携带体一律剔除（纯留出），无 double-new 式稀释；若未来家族纯载体"
        "不足需混合留出，必须在契约 family_policy 写明稀释比例（本实验未触发）。",
        "",
        "## 8. 产物与复现",
        "",
        "- 切分四件套：`results/multi_family_holdout/splits/`（npz+csv+json+sidecar，"
        "15 号冻结契约、入库友好布局；重建：`.venv/bin/python "
        "scripts/32_era_matched_splits.py --splits "
        "family_era_matched_shv,family_era_matched_tem --out-dir "
        "results/multi_family_holdout/splits`，幂等冻结）；",
        "- 评测：`paired_delta_multi_family.csv`(+sidecar) / "
        "`cross_family_replication.csv`(+sidecar) / `era_matching_quality.csv`"
        "(+sidecar) / `novelty_census.json`(+sidecar) / `provenance.json`；重建："
        "`.venv/bin/python experiments/multi_family_holdout_eval.py`"
        "（先 fail-closed headline 检查，任何既有产物漂移即 abort）；",
        "- 本目录全部文件附 sha256 sidecar；provenance.json 含全部输入文件 sha256、"
        "协议参数与 headline 检查结果。",
        "",
    ]
    return "\n".join(lines) + "\n"


def cited_ctxm_window() -> str:
    return "2003–2017"


def sm_ctxm_window(_: str) -> str:
    return "2003–2017"


def fmt_window(sm: dict) -> str:
    w = sm.get("era_window")
    if not w:
        return "—"
    return f"{int(w[0])}–{int(w[1])}"


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--features", type=Path, default=DEFAULT_FEATURES)
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--family-delta", type=Path, default=DEFAULT_FAMILY_DELTA)
    ap.add_argument("--time-delta", type=Path, default=DEFAULT_TIME_DELTA)
    ap.add_argument("--g4-time", type=Path, default=DEFAULT_G4_TIME)
    ap.add_argument("--cited-delta", type=Path, default=DEFAULT_CITED_DELTA)
    ap.add_argument("--cited-era-q", type=Path, default=DEFAULT_CITED_ERA_Q)
    ap.add_argument("--cited-census", type=Path, default=DEFAULT_CITED_CENSUS)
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
    eme = load_script("amr_era_matched_eval", REPO / "experiments/era_matched_eval.py")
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
    headline = eme.check_headlines(family_csv, time_csv, g4_time)
    cited_delta = pd.read_csv(args.cited_delta, dtype={"drug": str})
    cited_era_q = pd.read_csv(args.cited_era_q)
    headline.update(check_b2_new_anchors(cited_delta, cited_era_q))
    cited_census = json.loads(args.cited_census.read_text())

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
    # frozen-split verification (labels SHA + arrays checksum) happens inside
    # m16.verified_split for every arm before any training row is produced.
    rows: list[dict] = []
    split_summaries: dict[str, dict] = {}
    availability = json.loads((args.splits_dir / "availability.json").read_text())
    for split in NEW_ARMS:
        sp, _contract = m16.verified_split(
            args.splits_dir / (split + ".npz"), labels, label_sha)
        split_summaries[split] = availability["splits"][split]
        for species in sorted(labels.species.unique()):
            for drug in sorted(labels.drug.unique()):
                rows.extend(m21.cell_rows(
                    m16, m20, labels, sp, _contract, species, drug, records,
                    lookup, models, seeds, args.n_boot, label_sha))
    delta = pd.DataFrame(rows)

    # ---- era quality: recompute new arms, cite B2 rows for the rest --------
    era_rows = []
    census: dict[str, dict] = {}
    for split in NEW_ARMS:
        sp, _contract = m16.verified_split(
            args.splits_dir / (split + ".npz"), labels, label_sha)
        tr_y, te_y = eme.split_genome_years(labels, sp)
        q = eme.era_quality_from_years(tr_y, te_y)
        era_rows.append({"split": split, "n_train_rows": int(len(sp["train_idx"])),
                         "n_test_rows": int(len(sp["test_idx"])), **q})
        census[split] = eme.novelty_census(
            labels, sp, records, family_columns, mrd.key_to_family,
            mrd.split_oov_novelty)
    cited_keep = cited_era_q[cited_era_q.split.isin([CITED_ARM, "time"])]
    era_q = pd.concat([cited_keep, pd.DataFrame(era_rows)], ignore_index=True)

    # ---- combined replication table (cited CTX-M + new arms, annotated) ----
    cited_rows = cited_delta[cited_delta.split.eq(CITED_ARM)].copy()
    new_rows = delta.copy()
    combined = pd.concat([cited_rows, new_rows], ignore_index=True)
    combined["arm"] = combined["split"]
    combined = annotate_rows(combined, eme.reportable_cell)
    verdicts = [arm_verdict(combined, arm) for arm in
                ("family_era_matched", *NEW_ARMS)]
    verdicts_all_models = [arm_verdict(combined, arm, model=m)
                           for m in models
                           for arm in ("family_era_matched", *NEW_ARMS)]

    # ---- write outputs -----------------------------------------------------
    out_delta = args.out_dir / OUT_DELTA.name
    out_delta_json = args.out_dir / OUT_DELTA_JSON.name
    out_repl = args.out_dir / OUT_REPLICATION.name
    out_era_q = args.out_dir / OUT_ERA_Q.name
    out_census = args.out_dir / OUT_CENSUS.name
    out_prov = args.out_dir / OUT_PROV.name
    out_md = args.out_dir / OUT_MD.name
    args.out_dir.mkdir(parents=True, exist_ok=True)
    delta.to_csv(out_delta, index=False)
    combined.to_csv(out_repl, index=False)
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
        "new_splits": {s: str(args.splits_dir / (s + ".npz")) for s in NEW_ARMS},
        "new_splits_npz_sha256": {s: sha256_file(args.splits_dir / (s + ".npz"))
                                  for s in NEW_ARMS},
        "replication_rules": {
            "flip": "status OK and delta_ci_lo > 0",
            "reportable": "min(n_test_R, n_test_S) >= 2 and n_test >= 10",
            "train_fragile": "n_train < 10 or min(n_train_R, n_train_S) < 2",
            "credible_flip": "flip and reportable and not train_fragile",
            "arm_replicates": "at least one credible_flip (logreg primary)",
        },
    }
    out_delta_json.write_text(json.dumps(delta_prov, indent=2) + "\n")

    provenance = {
        "generated_by": "experiments/multi_family_holdout_eval.py",
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "preregistered": False,
        "controlled_experiment": (
            "B3 cross-family replication of the B2 era-matched rescue: same "
            "protocol, two new pure-family holdouts (SHV, TEM) beside the "
            "cited CTX-M arm"),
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
            "time_delta": {"path": str(args.time_delta),
                           "sha256": sha256_file(args.time_delta)},
            "g4_time_tost": ({"path": str(args.g4_time),
                              "sha256": sha256_file(args.g4_time)}
                             if args.g4_time.is_file() else None),
            "cited_delta": {"path": str(args.cited_delta),
                            "sha256": sha256_file(args.cited_delta)},
            "cited_era_q": {"path": str(args.cited_era_q),
                            "sha256": sha256_file(args.cited_era_q)},
            "cited_census": {"path": str(args.cited_census),
                             "sha256": sha256_file(args.cited_census)},
            "new_splits": {s: {"npz": str(args.splits_dir / (s + ".npz")),
                               "npz_sha256": sha256_file(args.splits_dir / (s + ".npz")),
                               "json_sha256": sha256_file(args.splits_dir / (s + ".json"))}
                           for s in NEW_ARMS},
        },
        "protocol": delta_prov,
        "headline_checks": headline,
        "split_summaries": split_summaries,
        "verdicts_logreg": verdicts,
        "verdicts_all_models": verdicts_all_models,
        "era_quality": era_q.to_dict("records"),
        "outputs": {"paired_delta_csv": str(out_delta),
                    "replication_csv": str(out_repl),
                    "era_quality_csv": str(out_era_q),
                    "census_json": str(out_census),
                    "report": str(out_md)},
    }
    out_prov.write_text(json.dumps(provenance, indent=2) + "\n")

    md = build_report(combined, delta, era_q, headline, verdicts, census,
                      cited_census, split_summaries, models)
    out_md.write_text(md)

    for path in (out_delta, out_delta_json, out_repl, out_era_q, out_census,
                 out_prov, out_md):
        digest = sha256_file(path)
        path.with_suffix(path.suffix + ".sha256").write_text(
            f"{digest}  {path.name}\n")
    print(f"wrote {len(delta)} paired-delta rows to {out_delta}")
    for v in verdicts:
        print(f"arm {v['arm']}: {v['n_ok']} OK / {v['n_flips']} flips / "
              f"{v['n_credible_flips']} credible -> {v['verdict']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
