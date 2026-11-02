#!/usr/bin/env python3
"""B4b.2a: rescue lineage catalog — which held-out allelic lineages carry rescue.

Anatomizes the three era-matched holdout arms (CTX-M / SHV / TEM) at the
per-allele level on the existing B4-1 per-genome scores (logreg, status OK).
For every arm x allele that appears in the OK test genomes we attribute the
per-genome rescue_contrib (equal split across labeled carried alleles) and
rank alleles by the sum of positive attributed contribution. Each allele is
annotated with n_mut (bla_variant_labels vs family WT), a functional class
parsed from the AMRFinder allele_name string (ESBL / IRT / broad_spectrum /
AmpC / …), and the collection-year range of carrying genomes.

Boundary evidence only: descriptive anatomy of already-computed numbers.
No existing artifact under results/rescue_dose_response/ or elsewhere is
overwritten; all outputs are new files under results/rescue_lineage/ with
sha256 sidecars. Fail-closed headline gate re-verifies the stored B4 anchors
before any write. rf/xgb are never re-fit here (catalog uses the stored
logreg rows only).

Pure-logic helpers (functional-class parse, equal-split attribution, positive
share ranking) are exercised by tests/test_rescue_lineage_catalog.py via
``--self-check`` subprocess (test_ci_hygiene whitelist untouched).

Usage (repo root):
  .venv/bin/python experiments/rescue_lineage_catalog.py
  .venv/bin/python experiments/rescue_lineage_catalog.py --self-check
"""
from __future__ import annotations

import argparse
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

DEFAULT_PER_GENOME = REPO / "results/rescue_dose_response/per_genome_scores.csv"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_ALLELE_LABELS = REPO / "data/processed/bla_variant_labels.csv"
DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
OUT_DIR = REPO / "results/rescue_lineage"
OUT_CATALOG = OUT_DIR / "rescue_lineage_catalog.csv"
OUT_REPORT = OUT_DIR / "rescue_lineage_report.md"
OUT_PROV = OUT_DIR / "provenance.json"

PRIMARY_MODEL = "logreg"
# Three era-matched holdout arms only (family fold is era-unmatched control).
ARMS: dict[str, str] = {
    "family_era_matched": "CTX-M",
    "family_era_matched_shv": "SHV",
    "family_era_matched_tem": "TEM",
}

# Fail-closed anchors from stored B4-1 / B3 headlines (checked, never recomputed).
HEADLINES = [
    ("family_ok_rows", 24),
    ("family_flips", 10),
    ("era_ok_rows", 7),
    ("era_flips", 2),
    ("shv_ok_rows", 9),
    ("tem_ok_rows", 9),
    ("pip_tazo_presence", 0.145),
    ("pip_tazo_embedding", 0.959),
]

NO_ALLELE = "(no_labeled_bla)"


# ---------------------------------------------------------------------------
# Pure-logic helpers (self-check only; no artifact reads)
# ---------------------------------------------------------------------------


def strip_bla(symbol: str) -> str:
    s = str(symbol)
    return s[3:] if s.startswith("bla") else s


def classify_functional(allele_name: str) -> str:
    """Parse AMRFinder ``allele_name`` into a coarse functional class.

    Order matters: inhibitor-resistant and carbapenemase phrases win over the
    generic extended-/broad-spectrum wording. Unparsed names -> ``other``.
    """
    n = str(allele_name or "").lower()
    if not n or n == "nan":
        return "unclassified"
    if "inhibitor-resistant" in n:
        return "IRT"
    if "carbapenem" in n and "hydrolyz" in n:
        return "carbapenemase"
    if "metallobeta" in n or "subclass b" in n:
        return "MBL"
    if "extended-spectrum class c" in n or (
        "class c" in n and "extended-spectrum" in n
    ):
        return "AmpC_ESBL_like"
    if "class c" in n or "cephalosporin-hydrolyzing" in n or "ampc" in n:
        return "AmpC"
    if "extended-spectrum" in n:
        return "ESBL"
    if "broad-spectrum" in n:
        return "broad_spectrum"
    return "other"


def attribute_genome_rescue(
    rescue: float, alleles: list[str], labeled: set[str]
) -> list[tuple[str, float]]:
    """Equal-split ``rescue`` across labeled carried alleles.

    Genomes with no labeled allele yield a single ``(NO_ALLELE, rescue)``
    row so the arm-level total still matches ``sum(rescue_contrib)``.
    """
    kept = [a for a in alleles if a in labeled]
    if not kept:
        return [(NO_ALLELE, float(rescue))]
    share = float(rescue) / len(kept)
    return [(a, share) for a in kept]


def rank_by_positive_share(
    rows: pd.DataFrame, min_genomes: int = 1
) -> pd.DataFrame:
    """Aggregate attributed rows -> allele ranking by positive rescue mass.

    ``rows`` columns: allele, attributed_rc, genome_id, n_mut,
    functional_class, year_min, year_max. Ranking key = sum of attributed
    rescue over rows with attributed_rc > 0.
    """
    pos = rows[rows["attributed_rc"] > 0]
    grouped = []
    for allele, sub in rows.groupby("allele", sort=True):
        p = pos[pos["allele"] == allele]
        grouped.append({
            "allele": allele,
            "n_genomes": int(sub["genome_id"].nunique()),
            "n_genomes_pos": int(p["genome_id"].nunique()) if len(p) else 0,
            "sum_rc_positive": float(p["attributed_rc"].sum()) if len(p) else 0.0,
            "sum_rc_total": float(sub["attributed_rc"].sum()),
            "mean_rc_all": float(sub["attributed_rc"].mean()),
            "n_mut": (float(sub["n_mut"].iloc[0])
                      if pd.notna(sub["n_mut"].iloc[0]) else np.nan),
            "functional_class": str(sub["functional_class"].iloc[0]),
            "year_min": (float(sub["year_min"].min())
                         if sub["year_min"].notna().any() else np.nan),
            "year_max": (float(sub["year_max"].max())
                         if sub["year_max"].notna().any() else np.nan),
        })
    out = pd.DataFrame(grouped)
    out = out[out["n_genomes"] >= min_genomes]
    out = out.sort_values(
        ["sum_rc_positive", "n_genomes", "allele"],
        ascending=[False, False, True],
    ).reset_index(drop=True)
    total_pos = out["sum_rc_positive"].sum()
    out["share_positive"] = (
        out["sum_rc_positive"] / total_pos if total_pos > 0 else np.nan
    )
    out["rank_positive"] = np.arange(1, len(out) + 1)
    return out


# Stored cell-level delta CSVs (read-only anchors; same ARMS layout as B4-1).
DELTA_CSVS: dict[str, tuple[Path, str]] = {
    "family": (
        REPO / "results/embed_baseline/paired_delta_vs_presence_family.csv",
        "family",
    ),
    "family_era_matched": (
        REPO / "results/era_matched/paired_delta_era_matched.csv",
        "family_era_matched",
    ),
    "family_era_matched_shv": (
        REPO / "results/multi_family_holdout/paired_delta_multi_family.csv",
        "family_era_matched_shv",
    ),
    "family_era_matched_tem": (
        REPO / "results/multi_family_holdout/paired_delta_multi_family.csv",
        "family_era_matched_tem",
    ),
}

HEADLINES_ALL_MODELS = [
    ("family_ok_rows", 24, "family"),
    ("family_flips", 10, "family"),
]
HEADLINES_LOGREG = [
    ("era_ok_rows", 7, "family_era_matched"),
    ("era_flips", 2, "family_era_matched", "flips"),
    ("shv_ok_rows", 9, "family_era_matched_shv"),
    ("tem_ok_rows", 9, "family_era_matched_tem"),
]


def load_stored_deltas() -> dict[str, pd.DataFrame]:
    """Stored cell-level delta CSVs keyed by arm (read-only)."""
    out: dict[str, pd.DataFrame] = {}
    for arm, (csv, split_name) in DELTA_CSVS.items():
        if not csv.is_file():
            raise FileNotFoundError(f"missing stored delta CSV for {arm}: {csv}")
        df = pd.read_csv(csv)
        out[arm] = df[df["split"] == split_name].copy()
    return out


def check_headlines(stored: dict[str, pd.DataFrame]) -> list[dict]:
    """Fail-closed anchor checks against existing stored CSVs (B4-1 recipe)."""
    results: list[dict] = []

    def record(name, expected, actual, ok):
        results.append({"check": name, "expected": expected,
                        "actual": actual, "pass": bool(ok)})

    for name, expected, arm in HEADLINES_ALL_MODELS:
        df = stored.get(arm)
        if df is None:
            record(name, expected, None, False)
            continue
        sub = df[df.status == "OK"]
        if name.endswith("_flips"):
            actual = int((sub.delta_ci_lo > 0).sum())
        else:
            actual = int(len(sub))
        record(name, expected, actual, actual == expected)

    for entry in HEADLINES_LOGREG:
        name, expected, arm = entry[0], entry[1], entry[2]
        kind = entry[3] if len(entry) > 3 else None
        df = stored.get(arm)
        if df is None:
            record(name, expected, None, False)
            continue
        sub = df[(df.model == PRIMARY_MODEL) & (df.status == "OK")]
        if kind == "flips":
            actual = int((sub.delta_ci_lo > 0).sum())
        else:
            actual = int(len(sub))
        record(name, expected, actual, actual == expected)

    fam = stored.get("family")
    if fam is not None:
        row = fam[(fam.drug == "piperacillin/tazobactam")
                  & (fam.model == PRIMARY_MODEL) & (fam.status == "OK")]
        if len(row) == 1:
            p = float(row.iloc[0].auroc_presence)
            e = float(row.iloc[0].auroc_embedding)
            record("pip_tazo_presence", 0.145, round(p, 3),
                   abs(round(p, 3) - 0.145) < 5e-4)
            record("pip_tazo_embedding", 0.959, round(e, 3),
                   abs(round(e, 3) - 0.959) < 5e-4)
        else:
            record("pip_tazo_rows", 1, len(row), False)
    return results


def run_headline_gate() -> list[dict]:
    stored = load_stored_deltas()
    checks = check_headlines(stored)
    failed = [c for c in checks if not c["pass"]]
    if failed:
        raise SystemExit(f"headline gate FAILED: {failed}")
    return checks


def build_catalog(per_genome: pd.DataFrame, inventory: pd.DataFrame,
                  allele_labels: pd.DataFrame,
                  labels: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Return (long attributed frame, summary stats)."""
    inv = inventory[(inventory["call_kind"] == "bla_protein")
                    & (inventory["feature_eligible"].str.lower() == "true")]
    allele_by_genome: dict[str, list[str]] = {}
    name_by_allele: dict[str, str] = {}
    for r in inv.itertuples():
        a = strip_bla(r.gene_symbol)
        allele_by_genome.setdefault(str(r.genome_id), [])
        if a not in allele_by_genome[str(r.genome_id)]:
            allele_by_genome[str(r.genome_id)].append(a)
        name_by_allele.setdefault(a, str(r.allele_name))

    n_mut = dict(zip(allele_labels["allele"].astype(str),
                     allele_labels["n_variants"].astype(float)))
    labeled = set(n_mut)

    year = labels[["genome_id", "collection_year"]].copy()
    year["genome_id"] = year["genome_id"].astype(str)
    year_min = year.groupby("genome_id")["collection_year"].min()
    year_max = year.groupby("genome_id")["collection_year"].max()

    ok = per_genome[(per_genome["model"] == PRIMARY_MODEL)
                    & (per_genome["status"] == "OK")
                    & (per_genome["arm"].isin(ARMS))].copy()

    rows: list[dict] = []
    for r in ok.itertuples():
        gid = str(r.genome_id)
        alleles = allele_by_genome.get(gid, [])
        attributed = attribute_genome_rescue(
            float(r.rescue_contrib), alleles, labeled)
        for allele, share in attributed:
            nm = name_by_allele.get(allele, "")
            rows.append({
                "arm": r.arm,
                "arm_label": ARMS[r.arm],
                "species": r.species,
                "drug": r.drug,
                "genome_id": gid,
                "half": int(r.half),
                "y": int(r.y),
                "rescue_contrib": float(r.rescue_contrib),
                "attributed_rc": share,
                "allele": allele,
                "allele_name": nm if allele != NO_ALLELE else "",
                "n_mut": n_mut.get(allele, np.nan),
                "functional_class": (
                    "none" if allele == NO_ALLELE
                    else classify_functional(nm)),
                "year_min": float(year_min.get(gid, np.nan)),
                "year_max": float(year_max.get(gid, np.nan)),
                "mean_n_mut_genome": float(r.mean_n_mut)
                if pd.notna(r.mean_n_mut) else np.nan,
            })
    long = pd.DataFrame(rows)

    # arm totals must match (fail-closed invariant)
    totals = {}
    for arm in ARMS:
        src = float(ok.loc[ok["arm"] == arm, "rescue_contrib"].sum())
        got = float(long.loc[long["arm"] == arm, "attributed_rc"].sum())
        totals[arm] = {"stored_sum": src, "attributed_sum": got,
                       "match": abs(src - got) < 1e-6}
    return long, totals


def aggregate_catalog(long: pd.DataFrame) -> pd.DataFrame:
    parts = []
    for arm in ARMS:
        sub = long[long["arm"] == arm]
        # rank on all-half rows (descriptive anatomy of OK cells)
        ranked = rank_by_positive_share(sub)
        ranked.insert(0, "arm_label", ARMS[arm])
        ranked.insert(0, "arm", arm)
        # half0 positive share for stability note
        pos0 = sub[(sub["half"] == 0) & (sub["attributed_rc"] > 0)]
        by0 = pos0.groupby("allele")["attributed_rc"].sum()
        ranked["sum_rc_positive_half0"] = ranked["allele"].map(by0).fillna(0.0)
        parts.append(ranked)
    out = pd.concat(parts, ignore_index=True)
    return out


def self_check() -> int:
    """Pure-logic checks on synthetic inputs only (no artifact reads)."""
    # functional class parse
    cases = {
        "extended-spectrum class A beta-lactamase CTX-M-14": "ESBL",
        "inhibitor-resistant broad-spectrum class A beta-lactamase TEM-30": "IRT",
        "broad-spectrum class A beta-lactamase TEM-1": "broad_spectrum",
        "extended-spectrum class C beta-lactamase CMY-2": "AmpC_ESBL_like",
        "carbapenem-hydrolyzing class A beta-lactamase KPC-2": "carbapenemase",
        "": "unclassified",
        "class A beta-lactamase SHV-211": "other",
    }
    for name, want in cases.items():
        got = classify_functional(name)
        assert got == want, f"classify({name!r})={got} want {want}"

    # equal split
    labeled = {"A", "B"}
    got = attribute_genome_rescue(0.6, ["A", "B"], labeled)
    assert got == [("A", 0.3), ("B", 0.3)], got
    got = attribute_genome_rescue(0.5, ["A"], labeled)
    assert got == [("A", 0.5)], got
    got = attribute_genome_rescue(0.25, [], labeled)
    assert got == [(NO_ALLELE, 0.25)], got
    got = attribute_genome_rescue(0.4, ["Z"], labeled)  # unlabeled only
    assert got == [(NO_ALLELE, 0.4)], got

    # ranking: positive mass dominates
    df = pd.DataFrame([
        {"allele": "X", "attributed_rc": 0.5, "genome_id": "g1", "n_mut": 2.0,
         "functional_class": "ESBL", "year_min": 2010.0, "year_max": 2010.0},
        {"allele": "X", "attributed_rc": -0.1, "genome_id": "g2", "n_mut": 2.0,
         "functional_class": "ESBL", "year_min": 2011.0, "year_max": 2011.0},
        {"allele": "Y", "attributed_rc": 0.2, "genome_id": "g3", "n_mut": 0.0,
         "functional_class": "broad_spectrum", "year_min": 2012.0,
         "year_max": 2012.0},
        {"allele": "Y", "attributed_rc": 0.1, "genome_id": "g4", "n_mut": 0.0,
         "functional_class": "broad_spectrum", "year_min": 2013.0,
         "year_max": 2013.0},
    ])
    ranked = rank_by_positive_share(df)
    assert ranked.iloc[0]["allele"] == "X", ranked
    assert abs(ranked.iloc[0]["sum_rc_positive"] - 0.5) < 1e-12
    assert ranked.iloc[1]["allele"] == "Y"
    assert abs(ranked.iloc[0]["share_positive"] - 0.5 / 0.8) < 1e-12

    # strip
    assert strip_bla("blaCTX-M-15") == "CTX-M-15"
    assert strip_bla("TEM-1") == "TEM-1"
    print("SELF-CHECK OK")
    return 0


def write_sidecars(paths: list[Path]) -> None:
    for path in paths:
        digest = sha256_file(path)
        path.with_suffix(path.suffix + ".sha256").write_text(
            f"{digest}  {path.name}\n")


def build_report(catalog: pd.DataFrame, totals: dict,
                 headline: list[dict]) -> str:
    lines = [
        "# 救援谱系目录：held-out 家族的等位承载（B4b.2a，2026-11-02，m4air 本地）",
        "",
        "> 性质：**边界证据 / 描述性解剖**——对既有 B4-1 per-genome "
        "`rescue_contrib`（logreg × status OK × 三个 era-matched 臂）做等位级"
        "归因排名。不改任何既有数字；不构成新的确认性检验。"
        "rf/xgb 不进入本目录（canonical 聚合以 logreg 为准，"
        "`pending_canonical_win4070` 照旧）。",
        "",
        "## 0. fail-closed 输入自洽",
        "",
        "| check | expected | actual | pass |",
        "|---|---|---|---|",
    ]
    for c in headline:
        lines.append(
            f"| {c['check']} | {c['expected']} | {c['actual']} | "
            f"{'PASS' if c['pass'] else 'FAIL'} |")
    lines += [
        "",
        "归因守恒（attributed 合计 == stored rescue_contrib 合计，tol 1e-6）：",
        "",
        "| arm | stored_sum | attributed_sum | match |",
        "|---|---|---|---|",
    ]
    for arm, t in totals.items():
        lines.append(
            f"| {arm} | {t['stored_sum']:.6f} | {t['attributed_sum']:.6f} | "
            f"{'PASS' if t['match'] else 'FAIL'} |")

    lines += [
        "",
        "## 1. 口径",
        "",
        "- 行：`arm × allele`（三个 era-matched 留出臂；test OK 格内基因组）。",
        "- **rescue 贡献归因**：基因组 `rescue_contrib` 在其携带的**有标签**"
        " bla 等位间**均分**（多等位基因组 ~0.3%）；无标签 bla 的基因组进 "
        "`(no_labeled_bla)` 桶，保证臂级守恒。",
        "- **排名键** `sum_rc_positive` = 归因值 > 0 的合计（「承载救援」= "
        "正贡献质量）；`share_positive` = 臂内正质量占比。负贡献不进排名键、"
        "但计入 `sum_rc_total`。",
        "- **n_mut** = `bla_variant_labels.n_variants`（对家族 WT："
        "CTX-M-9 / SHV-1 / TEM-1）。",
        "- **functional_class** = 解析 AMRFinder `allele_name`"
        "（IRT / ESBL / broad_spectrum / AmpC* / carbapenemase / other）；"
        "来源为 NCBI AMRFinder 注释文本，不另引文献改写。",
        "- **year_min/year_max** = 携带该等位的 OK 测试基因组的 "
        "`collection_year` 范围（labels_genome_drug）。",
        "- 半分：`half0/half1` 仅作稳定性附注（`sum_rc_positive_half0`），"
        "排名用全 OK 面（描述性解剖，非盲态确认）。",
        "",
        "## 2. 臂级正救援质量与 Top 承载等位",
        "",
    ]
    for arm in ARMS:
        sub = catalog[catalog["arm"] == arm]
        total_pos = float(sub["sum_rc_positive"].sum())
        n_alleles = int((sub["sum_rc_positive"] > 0).sum())
        top = sub[sub["sum_rc_positive"] > 0].head(8)
        lines += [
            f"### {ARMS[arm]}（`{arm}`）",
            "",
            f"- 正救援质量合计 **{total_pos:.3f}**；正贡献等位数 **{n_alleles}**。",
            "",
            "| rank | allele | class | n_mut | n_genomes | sum_rc+ | share | years |",
            "|---|---|---|---|---|---|---|---|",
        ]
        for r in top.itertuples():
            y = (f"{int(r.year_min)}–{int(r.year_max)}"
                 if np.isfinite(r.year_min) and np.isfinite(r.year_max)
                 else "NA")
            nm = ("" if not np.isfinite(r.n_mut) else str(int(r.n_mut))
                  if float(r.n_mut) == int(r.n_mut) else f"{r.n_mut:g}")
            lines.append(
                f"| {r.rank_positive} | {r.allele} | {r.functional_class} | "
                f"{nm} | {r.n_genomes} | {r.sum_rc_positive:.3f} | "
                f"{r.share_positive:.3f} | {y} |")
        lines.append("")

    # cross-arm summary table of top carriers
    lines += [
        "## 3. 跨臂共性（承载谱系）",
        "",
        "| arm | top1 | class | n_mut | share | top2 | class | n_mut | share |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for arm in ARMS:
        sub = catalog[(catalog["arm"] == arm)
                      & (catalog["sum_rc_positive"] > 0)].head(2)
        cells = []
        for i in range(2):
            if i < len(sub):
                r = sub.iloc[i]
                nm = ("NA" if not np.isfinite(r["n_mut"])
                      else str(int(r["n_mut"])))
                cells += [r["allele"], r["functional_class"], nm,
                          f"{r['share_positive']:.2f}"]
            else:
                cells += ["—", "—", "—", "—"]
        lines.append(f"| {ARMS[arm]} | " + " | ".join(map(str, cells)) + " |")

    lines += [
        "",
        "## 4. 生物学解读（描述性，与文献用词一致）",
        "",
        "先分清两个统计量（避免把丰度读成功能）：",
        "",
        "- **质量** `sum_rc_positive` / `share_positive`：臂内正救援的"
        "等位份额——受 test 携带基因组数强烈影响；",
        "- **强度**（两口径）：`mean_rc_all` = 该等位全部携带基因组的"
        "平均归因贡献；正贡献子集均值 = 仅 `attributed_rc>0` 基因组的"
        "平均（见下文各臂注）。",
        "",
        "救援落在**功能改变类谱系**的读法（克制表述）：",
        "",
        "1. **CTX-M 臂**：正救援质量集中在 **ESBL 类 CTX-M**"
        "（AMRFinder 注释均为 extended-spectrum class A）。"
        "其中 **CTX-M-27（n_mut=2，质量份额 0.43，mean_rc_all +0.34）** "
        "与 **CTX-M-14（n_mut=1，份额 0.11；正贡献子集均值约 +0.65，"
        "全体均值为负）** 对家族 WT（CTX-M-9）只有 1–2 个替换，"
        "属 group 9 内的低新颖度 ESBL 谱系，与 B4b 观察"
        "「n_mut≈2 的 ESBL 谱系承载救援」一致；"
        "**CTX-M-15**（group 1，对 CTX-M-9 的 n_mut≈60，份额 0.29）"
        "也占可观份额——该 n_mut 是**跨 group 的序列分歧度**，"
        "不宜与 group 9 内的 1–2 个功能位点替换直接同轴比较；"
        "且 CTX-M-15 的 `mean_rc_all` 为负（负贡献基因组拖低全体均值），"
        "高份额来自大量正贡献基因组的加总。",
        "2. **SHV 臂**：质量榜首是 **SHV-1（broad-spectrum，n_mut=0，"
        "份额 0.41，mean_rc_all ≈ +0.05）**——高份额主要反映 test 中"
        "携带量大；**SHV-12（ESBL，n_mut=3，份额 0.19）** 紧随其后，"
        "其**正贡献子集均值约 +0.28 > SHV-1 的 +0.19**"
        "（但 SHV-12 全体 `mean_rc_all` 为负——大量零/负贡献基因组），"
        "与 SHV-2/5/12 等经典 ESBL 谱系的文献分类一致。"
        "另有少量 IRT（如 SHV-52，inhibitor-resistant 注释）。",
        "3. **TEM 臂**：质量由 **TEM-1（broad-spectrum，n_mut=0，"
        "份额 0.79）** 主导（携带基因组最多；`mean_rc_all` ≈ −0.10）；"
        "**IRT 谱系（TEM-30/33/40 等，n_mut=1）** 的 `mean_rc_all` "
        "为正（如 TEM-30 ≈ +0.33、TEM-33 ≈ +0.49）且**正贡献子集均值"
        "（≈ +0.59）明显高于 TEM-1 的 ≈ +0.31**；"
        "**ESBL（TEM-12 等）** 同向。"
        "即在 TEM 上，功能改变类等位在单基因组尺度更吃救援，"
        "尽管绝对质量仍被 TEM-1 丰度主导。"
        "TEM 的 n_mut 轴在 OK 面上近退化（约 94% 为 0），"
        "这正是 B4b.2b 预注册改用 presence-margin / 谱系轴的动机。",
        "",
        "**跨臂规律（三家族承载谱系的共性）**：",
        "",
        "- **质量 ≠ 强度**：绝对正质量常落在**高频 WT 型等位**"
        "（TEM-1、SHV-1），因 test 携带量压倒性大；"
        "**功能改变类**（ESBL / IRT，以及 CTX-M 的低 n_mut group-9 ESBL）"
        "在**正贡献子集的平均贡献**上系统性更高"
        "（TEM 的 IRT 还在全体均值上为正，见 §4.3）。",
        "- **中等新颖度 + 功能改变**：CTX-M-14/27（n_mut 1–2，ESBL）、"
        "SHV-12（n_mut 3，ESBL）、TEM-30/33/40（n_mut 1，IRT）"
        "共同指向——承载正救援的谱系更多落在**相对家族 WT 只差少数位点、"
        "但已改变底物/抑制剂谱**的等位上，而不是差 60+ 位点的远缘等位"
        "（CTX-M-15 有份额但强度口径分化），也不是「零差 WT 本身更需要"
        "救援」——WT 的质量份额由丰度解释。",
        "- **出现年份**：三臂承载等位的携带基因组年份多落在 "
        "**2000s–2010s** 临床分离窗内，与 era-matched 切分窗口一致；"
        "不作独立时间外推结论。",
        "",
        "措辞约束：以上为**既有 OK 格上的等位解剖**，"
        "与「presence one-hot 对 novel-family 等位失明 → 嵌入排序补位」"
        "的机制叙述相容；**不**声称等位功能本身导致表型耐药翻转，"
        "也**不**把描述性排名升级为因果或预注册检验。",
        "",
        "## 5. 限制",
        "",
        "1. 非预注册、多重比较未校正；排名是描述性的。",
        "2. 多等位基因组均分归因；`(no_labeled_bla)` 含无标签/家族级裸调用。",
        "3. functional_class 来自 AMRFinder 文本解析，"
        "个别等位的实验室表型可能更细（IRT vs ESBL 边界）——"
        "以注释原文为准，不改写。",
        "4. n_mut 对 CTX-M 跨 group 不可比（见 §4.1）。",
        "5. 只用 logreg × OK；rf/xgb pending canonical。",
        "",
        "产物 sha256 sidecar 与 provenance 见本目录；未做 git commit。",
        "",
    ]
    return "\n".join(lines)


def run_catalog(args) -> int:
    per_genome = pd.read_csv(DEFAULT_PER_GENOME)
    inventory = pd.read_csv(DEFAULT_INVENTORY, dtype=str,
                            keep_default_na=False)
    allele_labels = pd.read_csv(DEFAULT_ALLELE_LABELS)
    labels = pd.read_csv(DEFAULT_LABELS,
                         usecols=["genome_id", "collection_year"])

    headline = run_headline_gate()
    print(f"[gate] headlines OK ({len(headline)} checks)", flush=True)

    long, totals = build_catalog(per_genome, inventory, allele_labels, labels)
    for arm, t in totals.items():
        if not t["match"]:
            raise SystemExit(
                f"fail-closed: attribution total mismatch on {arm}: {t}")
    print(f"[attr] {len(long)} attributed rows, totals match", flush=True)

    catalog = aggregate_catalog(long)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    catalog.to_csv(OUT_CATALOG, index=False)

    prov = {
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "script": str(Path(__file__).resolve().relative_to(REPO)),
        "script_sha256": sha256_file(Path(__file__).resolve()),
        "mode": "catalog",
        "primary_model": PRIMARY_MODEL,
        "arms": ARMS,
        "attribution": "equal split of rescue_contrib across labeled "
                       "carried alleles; NO_ALLELE bucket preserves totals",
        "ranking_key": "sum of attributed rescue > 0",
        "inputs_sha256": {
            "per_genome_scores": sha256_file(DEFAULT_PER_GENOME),
            "gene_inventory": sha256_file(DEFAULT_INVENTORY),
            "bla_variant_labels": sha256_file(DEFAULT_ALLELE_LABELS),
            "labels_genome_drug": sha256_file(DEFAULT_LABELS),
        },
        "headline_checks": headline,
        "attribution_totals": totals,
        "n_catalog_rows": int(len(catalog)),
        "canonical_status_rf_xgb": "pending_canonical_win4070",
        "git_commit": "none (no git commit per red line)",
    }
    OUT_PROV.write_text(json.dumps(prov, indent=2, ensure_ascii=False) + "\n")

    report = build_report(catalog, totals, headline)
    OUT_REPORT.write_text(report)

    write_sidecars([OUT_CATALOG, OUT_REPORT, OUT_PROV])
    print(f"[out] wrote {OUT_DIR}", flush=True)
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--self-check", action="store_true",
                    help="run pure-logic self-check and exit")
    args = ap.parse_args(argv)
    if args.self_check:
        return self_check()
    return run_catalog(args)


if __name__ == "__main__":
    raise SystemExit(main())
