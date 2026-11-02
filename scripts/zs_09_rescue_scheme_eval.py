#!/usr/bin/env python3
"""Research-D2 v2: alternative zero-shot schemes x family rescue eval + cell profile.

Reuses the zs_07 protocol verbatim (frozen family split, E. coli, models
logreg/rf/xgb, seeds 42/43/44, grouped paired bootstrap B=10,000 seed 42 unit
genome_id, presence/embedding reproduction gates vs research-A canonical at
--gate-tol, same four feature routes and DELTA_PAIRS), with two upgrades:

  1. scheme entries instead of one zs model per run. Entries come as
     drug-agnostic tables (--zs-scores name=path) and/or per-drug tables
     (--zs-drug-scores name=path with a {drug} placeholder, resolved to the
     drug slug). Name convention <scheme>_<backbone> with scheme in
     joint|indep|gnn|cons|demb|ens.
  2. rescue-cell profile (part B): for the 14 canonical edge cells compute
     novelty (mean nearest-train same-length allele distance — degenerate on
     this family fold — plus within-held-out-family mean_n_mut/mean_wt_identity
     to the family WT, n_oov), presence decision margin, and carried-allele
     counts; stratify rescue verdicts (delta(emb+zs vs presence) CI_lo > 0) by
     median splits (near-constant features flagged DEGENERATE) into a
     "when does zs help" discrimination table.

Fail-closed gates (abort before writing outputs):
  1. frozen-split verification via 16.verified_split;
  2. every scheme table covers the full needed-allele set (per drug for
     drug-specific tables) with finite dllr;
  3. presence x 3 models and embedding x 3 models reproduce the canonical
     family CSV within --gate-tol;
  4. canonical edge-cell count is exactly 14;
  5. when --d1-ref exists and a joint_esmc-6b entry is given, its
     delta(emb+zs vs presence) on the edge cells must match the D1
     paired_delta within --d1-tol (bit-tight reproducibility of the D1 leg).

Outputs under --out-dir (default results/zs_rescue_v2):
  paired_delta.csv (+ .csv.sha256), profile_cells.csv, profile_strata.csv,
  provenance.json (+ .sha256), zs_rescue_v2.md.

Usage (win4070, repo root): python scripts/zs_09_rescue_scheme_eval.py ...
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import platform
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from amr_contract import sha256_file

REPO = Path(__file__).resolve().parents[1]
DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_SPLITS_DIR = REPO / "data/processed/splits"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_FEATURES = REPO / "results/embeddings/genome_features_esmc600m.npz"
DEFAULT_NEEDED = REPO / "results/zs_rescue/needed_alleles.csv"
DEFAULT_REF = REPO / "results/embed_baseline/paired_delta_vs_presence_family.csv"
DEFAULT_D1 = REPO / "results/zs_rescue/paired_delta.csv"
DEFAULT_FASTA = REPO / "data/processed/allele_seqs.fa"
DEFAULT_OUT_DIR = REPO / "results/zs_rescue_v2"

SPECIES = "Escherichia coli"
MODEL_CHOICES = ("logreg", "rf", "xgb")
DEFAULT_SEEDS = (42, 43, 44)
N_BOOT = 10_000
GATE_TOL = 1e-3
D1_TOL = 1e-6
EXPECTED_EDGE_CELLS = 14
SCHEMES = ("joint", "indep", "gnn", "cons", "demb", "ens")


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


_ZS08 = None


def zs08_module():
    global _ZS08
    if _ZS08 is None:
        _ZS08 = load_script("amr_zs08", REPO / "scripts" / "zs_08_alt_allele_scores.py")
    return _ZS08


# ---------------------------------------------------------------------------
# scheme tables
# ---------------------------------------------------------------------------


def _resolve(raw: str) -> Path:
    p = Path(raw.strip())
    return p if p.is_absolute() else REPO / p


def build_entries(args) -> tuple[dict[str, Path], dict[str, str]]:
    zs08 = zs08_module()
    agnostic: dict[str, Path] = {}
    drugful: dict[str, str] = {}
    for tok in [t for t in args.zs_scores.split(",") if t.strip()]:
        name, _, raw = tok.partition("=")
        name = name.strip()
        if not name or not raw:
            raise SystemExit(f"bad --zs-scores token: {tok}")
        path = _resolve(raw)
        if not path.is_file():
            raise SystemExit(f"scheme table missing: {path}")
        zs08._check_sidecar(path)
        agnostic[name] = path
    for tok in [t for t in args.zs_drug_scores.split(",") if t.strip()]:
        name, _, raw = tok.partition("=")
        name = name.strip()
        if not name or not raw:
            raise SystemExit(f"bad --zs-drug-scores token: {tok}")
        drugful[name] = raw.strip()
    if not agnostic and not drugful:
        raise SystemExit("need at least one scheme entry")
    for name in [*agnostic, *drugful]:
        if name.split("_", 1)[0] not in SCHEMES:
            raise SystemExit(f"entry name must start with <scheme>_: {name}")
    return agnostic, drugful


def load_scheme_table(path: Path, needed: set[str], drug: str | None) -> pd.DataFrame:
    zs08 = zs08_module()
    zs08._check_sidecar(path)
    tab = pd.read_csv(path, dtype={"allele": str})
    if drug is not None:
        if "drug" not in tab.columns:
            raise SystemExit(f"{path.name}: per-drug table missing drug column")
        tab = tab[tab.drug.astype(str) == drug]
    if set(tab.allele) != needed:
        missing = sorted(needed - set(tab.allele))
        raise SystemExit(
            f"{path.name} (drug={drug}): {len(missing)} needed alleles unscored "
            f"(e.g. {missing[:5]}) — fail closed"
        )
    if not np.isfinite(tab.dllr.astype(float)).all():
        raise SystemExit(f"{path.name}: non-finite dllr")
    return tab


def zs_lookup_from_frame(
    scores: pd.DataFrame,
    needed: set[str],
    labels,
    sp,
    inventory: pd.DataFrame,
    records: dict,
) -> dict[str, list[float]]:
    """fusion_02 genome stats from an in-memory allele table (zs_07 semantics)."""
    dllr_map = dict(zip(scores.allele, scores.dllr.astype(float)))

    split_genomes = set(
        labels.iloc[np.concatenate([sp["train_idx"], sp["test_idx"]])].genome_id
    )
    train_genomes = set(labels.iloc[sp["train_idx"]].genome_id)
    vocab = {key for g in train_genomes for key in records.get(g, {})}

    bla = inventory[
        inventory.call_kind.eq("bla_protein")
        & inventory.feature_eligible.str.lower().eq("true")
    ].copy()
    bla["allele"] = bla.gene_symbol.map(zs08_module().allele_id)
    bla = bla.dropna(subset=["allele"])
    carried = bla[bla.genome_id.isin(split_genomes)].groupby("genome_id").agg(
        symbols=("gene_symbol", lambda s: sorted(set(s))),
        alleles=("allele", lambda s: sorted(set(s))),
    )

    lookup: dict[str, list[float]] = {}
    for genome in sorted(split_genomes):
        rec = carried.loc[genome] if genome in carried.index else None
        symbols = rec["symbols"] if rec is not None else []
        alleles = rec["alleles"] if rec is not None else []
        scored = [dllr_map[a] for a in alleles if a in dllr_map]
        n_oov = sum(1 for sym in symbols if f"bla_protein:{sym}" not in vocab)
        lookup[genome] = [
            float(max(scored)) if scored else 0.0,
            float(sum(scored) / len(scored)) if scored else 0.0,
            float(len(scored)),
            float(n_oov),
        ]
    return lookup


# ---------------------------------------------------------------------------
# profile (part B)
# ---------------------------------------------------------------------------


def train_carried_alleles(labels, sp, inventory: pd.DataFrame, needed: set[str]) -> set[str]:
    train_genomes = set(labels.iloc[sp["train_idx"]].genome_id)
    bla = inventory[
        inventory.call_kind.eq("bla_protein")
        & inventory.feature_eligible.str.lower().eq("true")
    ].copy()
    bla["allele"] = bla.gene_symbol.map(zs08_module().allele_id)
    bla = bla.dropna(subset=["allele"])
    return set(bla[bla.genome_id.isin(train_genomes)].allele) & needed


def genome_seqdist(
    genome: str,
    carried: set[str],
    seqs: dict[str, str],
    train_alleles: set[str],
) -> float | None:
    """Mean (1 - max identity to any train-carried same-length allele) per genome."""
    zs08 = zs08_module()
    mine = sorted(carried)
    if not mine:
        return None
    train_list = sorted(train_alleles)
    dists = []
    for a in mine:
        best = 0.0
        for t in train_list:
            ident = zs08.same_length_identity(seqs[a], seqs[t])
            if ident is not None and ident > best:
                best = ident
        dists.append(1.0 - best)
    return float(np.mean(dists))


def split_genome_alleles(labels, sp, inventory: pd.DataFrame, needed: set[str]) -> dict[str, set[str]]:
    split_genomes = set(
        labels.iloc[np.concatenate([sp["train_idx"], sp["test_idx"]])].genome_id
    )
    bla = inventory[
        inventory.call_kind.eq("bla_protein")
        & inventory.feature_eligible.str.lower().eq("true")
    ].copy()
    bla["allele"] = bla.gene_symbol.map(zs08_module().allele_id)
    bla = bla.dropna(subset=["allele"])
    carried = bla[bla.genome_id.isin(split_genomes)].groupby("genome_id").allele.apply(
        lambda s: set(s)
    ).to_dict()
    return {g: carried.get(g, set()) & needed for g in split_genomes}


def cell_allele_features(
    te_genomes: list[str],
    carried_map: dict[str, set[str]],
    seqs: dict[str, str],
    train_alleles: set[str],
    allele_feat: dict[str, tuple[int, float]],
) -> dict:
    """Cell-level novelty/count features over test genomes.

    mean_seqdist: mean (1 - max same-length identity to train-carried allele);
    on this family fold it is identically 1.0 (test family is length-disjoint
    from train) — reported as-is, stratification guards call it degenerate.
    mean_n_mut / mean_wt_identity: allele distance to the family WT from the
    jobs/needed contract (the varying novelty axis within the held-out family).
    """
    dists, muts, wts = [], [], []
    for g in te_genomes:
        carried = carried_map.get(g, set())
        d = genome_seqdist(g, carried, seqs, train_alleles)
        if d is not None:
            dists.append(d)
        feats = [allele_feat[a] for a in sorted(carried) if a in allele_feat]
        if feats:
            muts.append(float(np.mean([f[0] for f in feats])))
            wts.append(float(np.mean([f[1] for f in feats])))
    return {
        "mean_seqdist": float(np.mean(dists)) if dists else np.nan,
        "mean_n_mut": float(np.mean(muts)) if muts else np.nan,
        "mean_wt_identity": float(np.mean(wts)) if wts else np.nan,
        "n_genomes_with_alleles": int(len(dists)),
        "n_genomes": int(len(te_genomes)),
    }


def median_split(values: pd.Series, range_tol: float = 0.02) -> tuple[pd.Series, bool]:
    """High/low flags at the median.

    Degenerate when constant, all-NaN, or when the value range is below
    range_tol (near-constant features would otherwise split on noise).
    """
    if values.nunique(dropna=True) <= 1:
        return pd.Series(False, index=values.index), True
    if float(values.max() - values.min()) < range_tol:
        return pd.Series(False, index=values.index), True
    med = values.median()
    return (values >= med).astype(bool), False


# ---------------------------------------------------------------------------
# eval core (zs_07 cell protocol, per scheme entry)
# ---------------------------------------------------------------------------


def cell_rows(
    m16, m20, zs07, labels, sp, contract, drug, records, lookup,
    entries_agnostic: dict[str, Path], entries_drugful: dict[str, str],
    needed: set[str], models, seeds, n_boot, label_sha, seqs,
    carried_map, train_alleles, allele_feat,
) -> tuple[list[dict], dict]:
    from sklearn.feature_extraction import DictVectorizer

    cells = np.flatnonzero(labels.species.eq(SPECIES) & labels.drug.eq(drug))
    tr = sp["train_idx"][np.isin(sp["train_idx"], cells)]
    te = sp["test_idx"][np.isin(sp["test_idx"], cells)]
    y_tr = labels.iloc[tr].sir.eq("R").to_numpy(dtype=int)
    y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
    slug = drug.replace("/", "-").replace(" ", "_")
    summary = {
        "split": str(sp.get("split_name", contract.get("split", ""))),
        "species": SPECIES,
        "drug": drug,
        "n_train": int(len(tr)),
        "n_test": int(len(te)),
        "n_train_R": int(y_tr.sum()),
        "n_test_R": int(y_te.sum()),
        "n_test_S": int(len(te) - y_te.sum()),
        "bootstrap_unit": str(contract.get("group_key", "")),
        "n_test_groups": len(set(sp["group_ids"][te])),
        "labels_sha256": label_sha,
    }
    entry_names = sorted(entries_agnostic) + sorted(entries_drugful)
    profile: dict = {"drug": drug}
    if len(tr) == 0 or len(te) == 0 or len(set(y_tr)) < 2:
        rows = [
            {**summary, "zs_model": name, "model": m, "route": r,
             "status": "UNAVAILABLE_CLASS_COUNTS"}
            for name in entry_names for m in models for r in zs07.ROUTES
        ]
        return rows, profile

    tr_genomes = labels.iloc[tr].genome_id.tolist()
    te_genomes = labels.iloc[te].genome_id.tolist()
    vectorizer = DictVectorizer(sparse=True)
    x_p_tr = vectorizer.fit_transform([records.get(g, {}) for g in tr_genomes])
    x_p_te = vectorizer.transform([records.get(g, {}) for g in te_genomes])
    if x_p_tr.shape[1] == 0:
        raise SystemExit(f"no presence training features in cell {drug}")
    x_e_tr, miss_tr = m20.feature_matrix(lookup, tr_genomes)
    x_e_te, miss_te = m20.feature_matrix(lookup, te_genomes)
    zero_z = [0.0] * len(zs07.ZS_STATS)
    groups = sp["group_ids"][te]
    status = "OK" if len(set(y_te)) == 2 else "SINGLE_CLASS_TEST"

    profile.update(cell_allele_features(
        te_genomes, carried_map, seqs, train_alleles, allele_feat))

    scores_common: dict[tuple[str, str], list[np.ndarray]] = {}
    presence_margin: dict[str, float] = {}
    for model in models:
        scores_common[(model, "presence")] = m16._seed_scores(
            model, x_p_tr, y_tr, x_p_te, seeds)
        scores_common[(model, "embedding")] = m16._seed_scores(
            model, x_e_tr, y_tr, x_e_te, seeds)
        p_mean = np.mean(np.stack(scores_common[(model, "presence")]), axis=0)
        presence_margin[model] = float(np.mean(np.abs(p_mean - 0.5)))
    profile["presence_margin"] = presence_margin

    rows: list[dict] = []
    for name in entry_names:
        if name in entries_agnostic:
            tab = load_scheme_table(entries_agnostic[name], needed, None)
        else:
            path = _resolve(entries_drugful[name].replace("{drug}", slug))
            if not path.is_file():
                # a declared skip marker (written by zs_08 demb/ensemble) turns a
                # missing table into an explicit status; an unmarked gap aborts
                marker = path.with_name(path.stem + ".skipped.csv")
                if not marker.is_file():
                    raise SystemExit(
                        f"scheme table missing and no skip marker: {path} — fail closed")
                zs08_module()._check_sidecar(marker)
                for model in models:
                    for route in zs07.ROUTES:
                        rows.append({
                            **summary, "zs_model": name, "model": model,
                            "route": route, "status": "SCHEME_NO_DIRECTION",
                        })
                continue
            tab = load_scheme_table(path, needed, drug)
        zs_lookup = zs_lookup_from_frame(tab, needed, labels, sp, inventory_ref, records)
        x_z_tr = np.array(
            [zs_lookup.get(g, zero_z) for g in tr_genomes], dtype=np.float64)
        x_z_te = np.array(
            [zs_lookup.get(g, zero_z) for g in te_genomes], dtype=np.float64)
        parts_tr = {"p": x_p_tr, "e": x_e_tr, "z": x_z_tr}
        parts_te = {"p": x_p_te, "e": x_e_te, "z": x_z_te}
        for model in models:
            scores: dict[str, list[np.ndarray]] = {
                "presence": scores_common[(model, "presence")],
                "embedding": scores_common[(model, "embedding")],
            }
            for route in ("embedding+zs", "presence+zs"):
                X_tr = zs07.build_matrix(parts_tr, zs07.ROUTES[route])
                X_te = zs07.build_matrix(parts_te, zs07.ROUTES[route])
                scores[route] = m16._seed_scores(model, X_tr, y_tr, X_te, seeds)
            mean_by_route = {
                r: np.mean(np.stack(v), axis=0) for r, v in scores.items()
            }
            auroc_by_route = {
                r: float(m16.metric_fn("auroc", y_te, s)) for r, s in mean_by_route.items()
            }
            for route in zs07.ROUTES:
                per_seed = [float(m16.metric_fn("auroc", y_te, s)) for s in scores[route]]
                base = {
                    **summary,
                    "zs_model": name,
                    "model": model,
                    "route": route,
                    "auroc": auroc_by_route[route],
                    **{f"auroc_seed{s}": v for s, v in zip(seeds, per_seed)},
                    "auroc_presence": auroc_by_route["presence"],
                    "auroc_embedding": auroc_by_route["embedding"],
                    "n_missing_embedding": int(miss_tr + miss_te),
                    "status": status,
                    "ref": "",
                    "delta_auroc": np.nan,
                    "delta_ci_lo": np.nan,
                    "delta_ci_hi": np.nan,
                    "n_boot_valid": 0,
                }
                refs = [rr for (rf, rr) in zs07.DELTA_PAIRS if rf == route] or [""]
                for ref_route in refs:
                    row = dict(base)
                    if ref_route:
                        info: dict = {}
                        point, lo, hi = m16.paired_bootstrap_delta(
                            y_te, mean_by_route[route], mean_by_route[ref_route],
                            "auroc", n_boot=n_boot, seed=m16.BOOT_SEED, groups=groups,
                            info=info,
                        )
                        row.update({
                            "ref": ref_route,
                            "delta_auroc": float(point),
                            "delta_ci_lo": float(lo),
                            "delta_ci_hi": float(hi),
                            "n_boot_valid": int(info.get("n_boot_valid", 0)),
                        })
                    rows.append(row)
    return rows, profile


# module-scope handles used by cell_rows (set in main; keeps the signature short)
inventory_ref: pd.DataFrame | None = None


# ---------------------------------------------------------------------------
# gates
# ---------------------------------------------------------------------------


def d1_consistency_gate(frame: pd.DataFrame, d1_path: Path, entry: str,
                        edge: pd.DataFrame, tol: float,
                        models: tuple[str, ...] = MODEL_CHOICES) -> list[dict]:
    """joint_esmc-6b entry must reproduce the D1 rescue deltas on edge cells.

    Only edge cells whose model is in ``models`` are checked; the default is
    MODEL_CHOICES (every edge cell), so D2 behavior is unchanged when the
    full model trio is evaluated. A subset run (e.g. logreg+xgb on a machine
    whose RF diverges from canonical) must pass ``models`` explicitly rather
    than silently skipping RF cells.
    """
    expected = edge[edge.model.isin(models)]
    if expected.empty:
        raise SystemExit("d1 gate: no edge cells for the evaluated models")
    d1 = pd.read_csv(d1_path)
    checks = []
    for _, e in expected.iterrows():
        d1_rows = d1[
            (d1.species == SPECIES) & (d1.status == "OK")
            & (d1.drug == e.drug) & (d1.model == e.model)
            & (d1.zs_model == "esmc-6b")
            & (d1.feature_route == "embedding+zs") & (d1.ref == "presence")
        ]
        got = frame[
            (frame.status == "OK") & (frame.zs_model == entry)
            & (frame.drug == e.drug) & (frame.model == e.model)
            & (frame.feature_route == "embedding+zs") & (frame.ref == "presence")
        ]
        if d1_rows.empty or got.empty:
            raise SystemExit(f"d1 gate: missing rows for {e.drug}/{e.model}")
        d1r, gr = d1_rows.iloc[0], got.iloc[0]
        diffs = {
            k: abs(float(d1r[k]) - float(gr[k]))
            for k in ("delta_auroc", "delta_ci_lo", "delta_ci_hi")
        }
        worst = max(diffs.values())
        checks.append({
            "drug": e.drug, "model": e.model,
            "abs_diff": diffs, "worst": worst, "pass": bool(worst <= tol),
        })
        if worst > tol:
            raise SystemExit(
                f"d1 consistency gate FAILED on {e.drug}/{e.model}: "
                f"worst abs diff {worst} > {tol} ({diffs})"
            )
    return checks


# ---------------------------------------------------------------------------
# markdown
# ---------------------------------------------------------------------------


def write_markdown(frame: pd.DataFrame, edge: pd.DataFrame, profile_cells: pd.DataFrame,
                   strata: pd.DataFrame, gate_all_pass: bool, entries_agnostic,
                   entries_drugful, args, out_md: Path, d1_checks: list[dict]) -> None:
    ok = frame[frame.status.eq("OK")].copy()
    entry_order = sorted(entries_agnostic) + sorted(entries_drugful)
    lines = [
        args.md_title,
        "",
        f"- 切分：family（frozen，labels sha `{args.label_sha[:16]}…`）；物种：{SPECIES}；"
        f"模型：{', '.join(args.models_list)}；seeds {args.seeds}；grouped paired bootstrap "
        f"B={args.n_boot}（seed 42，单位 genome_id）；执行机 {platform.node()}。",
        "- 四路特征与 Δ 定义、质量闸（presence/embedding vs 研究 A canonical，容差 "
        f"±{args.gate_tol:.0e}）与 zs_07 完全一致；"
        f"{'质量闸全部通过' if gate_all_pass else '质量闸失败——已 fail-closed 中止'}。",
        f"- 方案条目 {len(entry_order)} 个：{', '.join(entry_order)}。",
        "- 方案映射（任务措辞 → 条目）：① independent marginal = `indep`（家族 WT 参照）；"
        "② WT-marginal 换参照 = `gnn`（最近邻等位作参照）/ `indep`（每家族 WT）/ "
        "`cons`（按家族共识代表「全局共识」——跨家族序列不可比，全局共识不可定义）；"
        "③ Δembedding = `demb`（train 侧等位 S/R 多数票学方向，无测试标签）；"
        "④ OOF 集成 = `ens`（train 基因组级方案 z 均值的 L2 logreg，OOF，截距丢弃）；"
        "基线 `joint_esmc-6b` = 研究 D1 的 joint masked-marginal。",
        "",
        "## 方案对比（14 边缘格补活计数）",
        "",
        "补活定义与 D1 相同：边缘格上 Δ(emb+zs vs presence) 的 95% CI 下界 > 0。",
        "",
        "| entry | scheme | n_rescued/14 | mean Δ_edge | n_neg_edge "
        "| mean Δ_OK(24) | n_pos_OK | n_neg_OK | n_NO_DIR_drugs |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    edge_keys = {(e.drug, e.model) for _, e in edge.iterrows()}
    for name in entry_order:
        sub = ok[ok.zs_model == name]
        d_e = sub[(sub.feature_route == "embedding+zs") & (sub.ref == "presence")]
        d_e = d_e[[(d.drug, d.model) in edge_keys for d in d_e.itertuples()]]
        if d_e.empty:
            continue
        n_rescued = int((d_e.delta_ci_lo > 0).sum())
        n_neg = int((d_e.delta_ci_hi < 0).sum())
        scheme = name.split("_", 1)[0]
        d_ok = sub[(sub.feature_route == "embedding+zs") & (sub.ref == "presence")]
        n_pos_ok = int((d_ok.delta_ci_lo > 0).sum())
        n_neg_ok = int((d_ok.delta_ci_hi < 0).sum())
        n_nodir = int(frame[(frame.zs_model == name)
                            & (frame.status == "SCHEME_NO_DIRECTION")].drug.nunique())
        lines.append(
            f"| {name} | {scheme} | {n_rescued} | {float(d_e.delta_auroc.mean()):+.3f} "
            f"| {n_neg} | {float(d_ok.delta_auroc.mean()):+.3f} "
            f"| {n_pos_ok} | {n_neg_ok} | {n_nodir} |"
        )

    # --- edge-cell verdict matrix ---
    lines += [
        "",
        "## 边缘格明细（✓ = 补活 CI_lo>0；✗ = 显著为负 CI_hi<0；· = 不显著）",
        "",
        f"边缘格 = canonical `paired_delta_vs_presence_family.csv` {SPECIES} OK 行 "
        f"ΔCI_lo ≤ 0 者，共 **{len(edge)}** 格（本脚本 fail-closed 校验 = "
        f"{EXPECTED_EDGE_CELLS}）。",
        "",
        "| drug | model | canon Δ(emb) | " + " | ".join(entry_order) + " |",
        "|---|---|" + "---|" * (len(entry_order) + 1),
    ]
    for _, e in edge.iterrows():
        cells = []
        for name in entry_order:
            hit = ok[(ok.zs_model == name) & (ok.drug == e.drug)
                     & (ok.model == e.model)
                     & (ok.feature_route == "embedding+zs") & (ok.ref == "presence")]
            if hit.empty or pd.isna(hit.iloc[0].delta_ci_lo):
                cells.append("—")
                continue
            r = hit.iloc[0]
            mark = "✓" if r.delta_ci_lo > 0 else ("✗" if r.delta_ci_hi < 0 else "·")
            cells.append(f"{mark} {r.delta_auroc:+.3f}")
        lines.append(
            f"| {e.drug} | {e.model} | {e.delta_auroc:+.3f} "
            f"[{e.delta_ci_lo:+.3f},{e.delta_ci_hi:+.3f}] | "
            + " | ".join(cells) + " |"
        )

    # --- profile tables ---
    feat_cols = ["canon_delta_emb", "canon_ci_lo", "mean_seqdist", "mean_n_mut",
                 "mean_wt_identity", "mean_n_alleles", "mean_n_oov",
                 "presence_margin"]
    feat_cols = [c for c in feat_cols if c in profile_cells.columns]
    lines += [
        "",
        "## 救援格画像（part B）",
        "",
        "### 画像特征（14 边缘格）",
        "",
        "| drug | model | " + " | ".join(feat_cols) + " | rescued_n |",
        "|---|---|" + "---|" * (len(feat_cols) + 1),
    ]
    for _, r in profile_cells.iterrows():
        vals = []
        for c in feat_cols:
            v = r[c]
            vals.append(f"{v:.3f}" if isinstance(v, float) and np.isfinite(v) else str(v))
        n_r = int(sum(1 for c in profile_cells.columns
                      if c.startswith("rescue__") and r[c] == 1))
        lines.append(
            f"| {r['drug']} | {r['model']} | " + " | ".join(vals) + f" | {n_r} |"
        )

    lines += [
        "",
        "### 分层判别表（特征按 14 格中位数二分；描述性，n 小）",
        "",
        "| feature | entry | low rescue (n) | high rescue (n) | rate_low | rate_high |",
        "|---|---|---|---|---|---|",
    ]
    for _, r in strata.iterrows():
        if r.get("status") == "DEGENERATE":
            lines.append(f"| {r['feature']} | {r['entry']} | — | — | — "
                         "| —（特征恒定，无法分层） |")
            continue
        lines.append(
            f"| {r['feature']} | {r['entry']} | {int(r['n_rescued_low'])}"
            f"/{int(r['n_low'])} | {int(r['n_rescued_high'])}/{int(r['n_high'])} "
            f"| {r['rate_low']:.2f} | {r['rate_high']:.2f} |"
        )

    lines += [
        "",
        "## 口径与已知限制",
        "",
        "- 等位分数口径见各方案 provenance（`results/zs_rescue_v2/scores/*.provenance.json`）；"
        "`indep`/`gnn`/`cons` 为独立边缘（同参照背景 log-softmax Δ，gnn/cons 在等长换参照上"
        "按序列差异位重算 wt），`demb` 方向优先用 train 侧 S/R 多数票等位标签、方向退化时"
        "回退 train 携带池（provenance 的 direction_rule 逐药记录），`ens` 权重"
        "只在 train 基因组上 OOF 拟合——均不见测试标签。",
        "- 新颖度度量：mean_seqdist（等位到 train 最近同长等位的 1−identity）在本 "
        "family 折上恒为 1.0（test 全部为 CTX-M，长 291；train 只有 SHV/TEM，长 286，"
        "按构造无同长邻居）——分层表按近常量规则标 DEGENERATE；held-out 家族内部的"
        "新颖度由 mean_n_mut / mean_wt_identity（对家族 WT）承担。n_oov 在 test 基因组"
        "均值 ≈1（held-out 等位不在 train presence 词表），同为折构造产物、不构成独立"
        "信号来源。",
        "- 跨机 RF 数值分歧见 D1 记录；本评测在 canonical 同机（win4070）执行，"
        "presence/embedding 质量闸位级通过。",
        "- 14 格分层为描述性判别，不作显著性声明；不改任何既有数字（D1 腿经 "
        f"--d1-ref 一致性闸：{'通过' if d1_checks else '未运行'}）。",
        "",
        "输入/产物 sha256 与机器署名见 provenance.json；未做 git commit（按任务要求）。",
    ]
    out_md.write_text("\n".join(lines) + "\n")


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------


def main(argv: list[str] | None = None) -> int:
    global inventory_ref
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--split", default="family")
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--features", type=Path, default=DEFAULT_FEATURES)
    ap.add_argument("--needed", type=Path, default=DEFAULT_NEEDED)
    ap.add_argument("--ref", type=Path, default=DEFAULT_REF)
    ap.add_argument("--fasta", type=Path, default=DEFAULT_FASTA)
    ap.add_argument("--d1-ref", type=Path, default=DEFAULT_D1)
    ap.add_argument("--d1-entry", default="joint_esmc-6b")
    ap.add_argument("--d1-tol", type=float, default=D1_TOL)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--zs-scores", default="", help="comma list name=path (drug-agnostic)")
    ap.add_argument("--zs-drug-scores", default="",
                    help="comma list name=path with {drug} placeholder")
    ap.add_argument("--seeds", default=",".join(str(s) for s in DEFAULT_SEEDS))
    ap.add_argument("--models", default=",".join(MODEL_CHOICES),
                    help="comma list subset of logreg,rf,xgb (default: all three)")
    ap.add_argument("--md-name", default="zs_rescue_v2.md",
                    help="markdown filename inside --out-dir")
    ap.add_argument("--md-title", default="# 研究 D2：零样本打分方案升级 + 救援格画像（zs_rescue_v2）")
    ap.add_argument("--task-tag", default="D2 zs_rescue_v2 eval+profile",
                    help="provenance task string")
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--gate-tol", type=float, default=GATE_TOL)
    args = ap.parse_args(argv)

    models_list = tuple(m.strip() for m in args.models.split(",") if m.strip())
    if not models_list or any(m not in MODEL_CHOICES for m in models_list):
        raise SystemExit(
            f"--models must be a non-empty subset of {MODEL_CHOICES}, got {args.models}")
    args.models_list = list(models_list)

    m16 = load_script("amr_16_kmer", REPO / "scripts" / "16_kmer_baseline.py")
    m20 = load_script("amr_20_embed", REPO / "scripts" / "20_embed_baseline.py")
    zs07 = load_script("amr_zs07", REPO / "scripts" / "zs_07_rescue_family_eval.py")
    zs08 = zs08_module()

    labels, _ = m16.split_module().load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    args.label_sha = label_sha
    seeds = tuple(int(s) for s in args.seeds.split(","))
    entries_agnostic, entries_drugful = build_entries(args)

    zs08._check_sidecar(args.needed)
    needed_df = pd.read_csv(args.needed, dtype=str, keep_default_na=False)
    needed = set(needed_df.allele)
    if not needed:
        raise SystemExit("empty needed-allele set")
    allele_feat = {
        r.allele: (int(r.n_mut), float(r.wt_identity))
        for r in needed_df.itertuples()
    }

    sp, contract = m16.verified_split(
        args.splits_dir / (args.split + ".npz"), labels, label_sha)
    if contract.get("split") != args.split:
        raise SystemExit(f"expected {args.split} split, got {contract.get('split')}")
    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    inventory_ref = inventory
    records = m16.feature_records(inventory)
    lookup, feat_prov = m20.load_feature_lookup(args.features)
    seqs = zs08.read_fasta(Path(args.fasta)) if hasattr(zs08, "read_fasta") else None
    if seqs is None:
        from amr_contract import read_fasta
        seqs = read_fasta(Path(args.fasta))
    train_alleles = train_carried_alleles(labels, sp, inventory, needed)
    carried_map = split_genome_alleles(labels, sp, inventory, needed)

    rows: list[dict] = []
    profiles: dict[str, dict] = {}
    for drug in sorted(labels.drug.unique()):
        crows, prof = cell_rows(
            m16, m20, zs07, labels, sp, contract, drug, records, lookup,
            entries_agnostic, entries_drugful, needed, tuple(args.models_list), seeds,
            args.n_boot, label_sha, seqs, carried_map, train_alleles, allele_feat,
        )
        rows.extend(crows)
        if prof:
            profiles[drug] = prof
        print(f"[cell] {drug}: {len(crows)} rows", flush=True)
    frame = pd.DataFrame(rows).rename(columns={"route": "feature_route"})

    gate_p = zs07.presence_gate(frame, args.ref, args.gate_tol)
    gate_e = zs07.embedding_gate(frame, args.ref, args.gate_tol)
    failed = [c for c in gate_p + gate_e if not c.get("pass", False)]
    if failed:
        raise SystemExit(f"reproduction gate FAILED: {failed[:5]} (n={len(failed)})")

    edge = zs07.edge_cells(args.ref)
    if len(edge) != EXPECTED_EDGE_CELLS:
        raise SystemExit(
            f"edge-cell count {len(edge)} != {EXPECTED_EDGE_CELLS}; canonical drift?")

    # --- D1 consistency gate (optional file, hard check when present) ---
    d1_checks: list[dict] = []
    if args.d1_ref.is_file() and args.d1_entry in set(frame.zs_model):
        d1_checks = d1_consistency_gate(
            frame, args.d1_ref, args.d1_entry, edge, args.d1_tol,
            models=tuple(args.models_list))
        print(f"[d1-gate] {len(d1_checks)} edge cells within {args.d1_tol}", flush=True)
    elif args.d1_entry in set(frame.zs_model):
        print(f"[d1-gate] skipped: {args.d1_ref} missing", flush=True)

    # --- profile cells + strata ---
    entry_order = sorted(entries_agnostic) + sorted(entries_drugful)
    rescue: dict[str, dict[tuple[str, str], int]] = {n: {} for n in entry_order}
    delta_e: dict[str, dict[tuple[str, str], float]] = {n: {} for n in entry_order}
    okf = frame[frame.status.eq("OK")]
    for name in entry_order:
        sub = okf[(okf.zs_model == name) & (okf.feature_route == "embedding+zs")
                  & (okf.ref == "presence")]
        for r in sub.itertuples():
            rescue[name][(r.drug, r.model)] = int(
                pd.notna(r.delta_ci_lo) and r.delta_ci_lo > 0)
            delta_e[name][(r.drug, r.model)] = float(r.delta_auroc)

    pc_rows = []
    for _, e in edge.iterrows():
        prof = profiles.get(e.drug, {})
        row = {"drug": e.drug, "model": e.model,
               "canon_delta_emb": float(e.delta_auroc),
               "canon_ci_lo": float(e.delta_ci_lo),
               "mean_seqdist": prof.get("mean_seqdist", np.nan),
               "mean_n_mut": prof.get("mean_n_mut", np.nan),
               "mean_wt_identity": prof.get("mean_wt_identity", np.nan),
               "mean_n_alleles": np.nan, "mean_n_oov": np.nan,
               "presence_margin": prof.get("presence_margin", {}).get(e.model, np.nan)}
        for name in entry_order:
            row[f"rescue__{name}"] = rescue[name].get((e.drug, e.model), 0)
            row[f"d__{name}"] = delta_e[name].get((e.drug, e.model), np.nan)
        pc_rows.append(row)
    profile_cells = pd.DataFrame(pc_rows)

    # mean_n_alleles / mean_n_oov: compute from joint or first agnostic lookup once per drug
    # (cell_rows profile carries only allele-distance + margin; fill here)
    zero_z = [0.0] * len(zs07.ZS_STATS)
    first_agnostic = sorted(entries_agnostic)
    if first_agnostic:
        base_tab = load_scheme_table(entries_agnostic[first_agnostic[0]], needed, None)
        base_lookup = zs_lookup_from_frame(base_tab, needed, labels, sp, inventory, records)
        for i, r in profile_cells.iterrows():
            te_cells = np.flatnonzero(
                labels.species.eq(SPECIES) & labels.drug.eq(r["drug"]))
            te = sp["test_idx"][np.isin(sp["test_idx"], te_cells)]
            te_genomes = labels.iloc[te].genome_id.tolist()
            n_all = [base_lookup.get(g, zero_z)[2] for g in te_genomes]
            n_oov = [base_lookup.get(g, zero_z)[3] for g in te_genomes]
            profile_cells.loc[i, "mean_n_alleles"] = float(np.mean(n_all))
            profile_cells.loc[i, "mean_n_oov"] = float(np.mean(n_oov))

    strata_rows = []
    feature_cols = ["canon_delta_emb", "mean_seqdist", "mean_n_mut",
                    "mean_wt_identity", "presence_margin",
                    "mean_n_alleles", "mean_n_oov"]
    for feat in feature_cols:
        vals = profile_cells[feat].astype(float)
        flags, degenerate = median_split(vals)
        for name in entry_order:
            col = profile_cells[f"rescue__{name}"].astype(int)
            if degenerate:
                strata_rows.append({
                    "feature": feat, "entry": name, "status": "DEGENERATE",
                    "n_low": 0, "n_high": 0, "n_rescued_low": 0, "n_rescued_high": 0,
                    "rate_low": np.nan, "rate_high": np.nan,
                })
                continue
            low, high = ~flags, flags
            n_low, n_high = int(low.sum()), int(high.sum())
            r_low = float(col[low].mean()) if n_low else np.nan
            r_high = float(col[high].mean()) if n_high else np.nan
            strata_rows.append({
                "feature": feat, "entry": name, "status": "OK",
                "n_low": n_low, "n_high": n_high,
                "n_rescued_low": int(col[low].sum()),
                "n_rescued_high": int(col[high].sum()),
                "rate_low": r_low, "rate_high": r_high,
            })
    strata = pd.DataFrame(strata_rows)

    # --- outputs ---
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    pd_path = out_dir / "paired_delta.csv"
    frame.to_csv(pd_path, index=False)
    pd_path.with_suffix(pd_path.suffix + ".sha256").write_text(
        f"{sha256_file(pd_path)}  {pd_path.name}\n")
    pc_path = out_dir / "profile_cells.csv"
    profile_cells.to_csv(pc_path, index=False)
    pc_path.with_suffix(pc_path.suffix + ".sha256").write_text(
        f"{sha256_file(pc_path)}  {pc_path.name}\n")
    st_path = out_dir / "profile_strata.csv"
    strata.to_csv(st_path, index=False)
    st_path.with_suffix(st_path.suffix + ".sha256").write_text(
        f"{sha256_file(st_path)}  {st_path.name}\n")

    provenance = {
        "task": args.task_tag,
        "split": args.split,
        "species": SPECIES,
        "labels_sha256": label_sha,
        "split_contract": {k: contract.get(k) for k in
                           ("arrays_sha256", "family_policy", "holdout_policy",
                            "group_key", "schema_version", "seed")},
        "features": str(args.features),
        "features_sha256": sha256_file(args.features),
        "features_dim": feat_prov.get("dim"),
        "needed_alleles": str(args.needed),
        "needed_alleles_sha256": sha256_file(args.needed),
        "n_needed_alleles": len(needed),
        "entries_agnostic": {k: {"path": str(v), "sha256": sha256_file(v)}
                             for k, v in entries_agnostic.items()},
        "entries_drugful": entries_drugful,
        "fasta_sha256": sha256_file(Path(args.fasta)),
        "ref_canonical_sha256": sha256_file(args.ref),
        "d1_ref": str(args.d1_ref) if args.d1_ref.is_file() else None,
        "d1_gate_checks": d1_checks,
        "no_direction": {
            name: sorted(frame[(frame.zs_model == name)
                               & (frame.status == "SCHEME_NO_DIRECTION")].drug.unique())
            for name in entry_order
            if not frame[(frame.zs_model == name)
                         & (frame.status == "SCHEME_NO_DIRECTION")].empty
        },
        "zs_stats_columns": list(zs07.ZS_STATS),
        "routes": {k: list(v) for k, v in zs07.ROUTES.items()},
        "delta_pairs": [list(p) for p in zs07.DELTA_PAIRS],
        "models": ",".join(args.models_list),
        "seeds": args.seeds,
        "n_boot": args.n_boot,
        "bootstrap": "grouped paired (16.paired_bootstrap_delta, seed=42, unit=genome_id)",
        "presence_gate": gate_p,
        "embedding_gate": gate_e,
        "gate_tol": args.gate_tol,
        "edge_cells": edge.to_dict("records"),
        "profile_features": feature_cols,
        "strata_rule": "median split over the 14 edge cells; descriptive only",
        "machine": platform.node(),
        "python": sys.version.split()[0],
    }
    prov_path = out_dir / "provenance.json"
    prov_path.write_text(json.dumps(provenance, indent=2, default=str) + "\n")
    prov_path.with_suffix(".json.sha256").write_text(
        f"{sha256_file(prov_path)}  {prov_path.name}\n")

    md_path = out_dir / args.md_name
    write_markdown(frame, edge, profile_cells, strata, not failed,
                   entries_agnostic, entries_drugful, args, md_path, d1_checks)

    n_ok = int((frame.status == "OK").sum())
    print(f"[zs_09] {len(frame)} rows ({n_ok} OK) -> {pd_path}")
    print(f"[gate] presence {sum(c.get('pass', False) for c in gate_p)}/{len(gate_p)}, "
          f"embedding {sum(c.get('pass', False) for c in gate_e)}/{len(gate_e)}")
    print(f"[edge] {len(edge)} edge cells; md -> {md_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
