#!/usr/bin/env python
"""P3 full ProteinGym v1.3 substitutions zero-shot scan (serial GPU; win4070).

Reuses zs_03 convert/score/stats and zs_01 scoring bodies via import (those files
untouched). Target: all zip assays except the C-line 8 + TEM-1 BLAT_ECOLX four.
Per-assay WT reverse-reconstruction gate; failures go to quarantine.tsv (no hard run).
Breakpoint: re-run skips existing normalized CSVs and non-empty score CSVs.

Subcommands
  inventory  zip -> assay_list.txt (exclusions applied)
  convert    zip -> raw + normalized + sources_full.tsv; WT gate per assay
  score      masked-marginal for --model over passed assays; length gate per model
  stats      zs_03 stats -> summary.csv + deltas.csv
  headline   group deltas into enzyme/AMR vs human/other -> group_headline.csv
  all        inventory -> convert -> score both models -> stats -> headline
"""
from __future__ import annotations

import argparse
import importlib.util
import traceback
import zipfile
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
EXT_DIR = REPO / "data" / "raw" / "proteingym_ext"
NORM_DIR = EXT_DIR / "normalized"
OUT_DIR = REPO / "results" / "zero_shot_full_pgym"
ZIP_PATH = EXT_DIR / "DMS_ProteinGym_substitutions_v1.3.zip"
ZS03_PATH = REPO / "scripts" / "zs_03_ext_zero_shot.py"

# C-line 8 (already done in results/zero_shot_extended) + TEM-1 four sets.
EXCLUDE = frozenset(
    {
        "A4GRB6_PSEAI_Chen_2020",
        "KKA2_KLEPN_Melnikov_2014",
        "AACC1_PSEAI_Dandage_2018",
        "DYR_ECOLI_Thompson_2019",
        "MTH3_HAEAE_RockahShmuel_2015",
        "TPMT_HUMAN_Matreyek_2018",
        "CP2C9_HUMAN_Amorosi_2021_activity",
        "RASH_HUMAN_Bandaru_2017",
        "BLAT_ECOLX_Deng_2012",
        "BLAT_ECOLX_Firnberg_2014",
        "BLAT_ECOLX_Jacquier_2013",
        "BLAT_ECOLX_Stiffler_2015",
    }
)

# Residue budgets: max_position_embeddings - cls - eos.
MODEL_MAX_RES = {"esmc-600m": 2046, "esmc-6b": 2046, "esm2-650m": 1024}

# Organism codes treated as metazoan (human/other). Viral codes handled separately.
METAZOAN_ORG = frozenset(
    {
        "HUMAN",
        "MOUSE",
        "RAT",
        "CHICK",
        "XENLA",
        "DROME",
        "CAEEL",
        "BOVIN",
        "CANFA",
        "MACFA",
        "PODFAB",
        "SHEEP",
        "PIG",
        "NEKPE",
        "TRIAD",
        "MYOLU",
        "OTOGA",
        "PANTR",
        "GORGOR",
        "RABIT",
        "FELCA",
        "MESAU",
        "MICMU",
        "CALJA",
        "PROCO",
    }
)
VIRAL_ORG = frozenset(
    {
        "9INFA",
        "9HIV1",
        "ZIKV",
        "HV1H2",
        "BPT7",
        "AAV2S",
        "POXV1",
        "MESV1",
        "9VIRU",
        "TOBV1",
        "WSSV1",
        "EBV",
        "HAVB1",
        "DENV1",
        "SARS2",
        "BVDV1",
        "HCV1",
        "HBVC1",
        "HTLV1",
        "RSV",
        "VACVV",
    }
)


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise SystemExit(f"cannot load {path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _log(msg: str) -> None:
    print(f"[{datetime.now().isoformat(timespec='seconds')}] {msg}", flush=True)


def _quarantine_path() -> Path:
    return OUT_DIR / "quarantine.tsv"


def _append_quarantine(rows: list[dict]) -> None:
    if not rows:
        return
    qpath = _quarantine_path()
    new = pd.DataFrame(rows, columns=["assay", "phase", "model", "reason"])
    if qpath.exists():
        old = pd.read_csv(qpath, sep="\t")
        new = pd.concat([old, new], ignore_index=True)
    new = new.drop_duplicates(subset=["assay", "phase", "model"], keep="last")
    tmp = qpath.with_suffix(".tsv.tmp")
    new.to_csv(tmp, sep="\t", index=False)
    tmp.rename(qpath)
    for r in rows:
        _log(f"[quarantine] {r['assay']} phase={r['phase']} model={r['model']} :: {r['reason']}")


def _ensure_out_dir() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# inventory / convert
# ---------------------------------------------------------------------------


def cmd_inventory(_args) -> list[str]:
    if not ZIP_PATH.exists():
        raise SystemExit(f"missing zip: {ZIP_PATH}")
    with zipfile.ZipFile(ZIP_PATH) as zf:
        names = [
            Path(n).name[: -len(".csv")]
            for n in zf.namelist()
            if n.endswith(".csv") and Path(n).name != "sources.csv"
        ]
    assays = sorted(set(names) - EXCLUDE)
    _ensure_out_dir()
    list_path = OUT_DIR / "assay_list.txt"
    list_path.write_text("".join(f"{a}\n" for a in assays))
    _log(f"zip members={len(set(names))} excluded={len(EXCLUDE)} target={len(assays)}")
    _log(f"[inventory] {list_path}")
    return assays


def cmd_convert(args) -> list[str]:
    zs03 = _load_module("zs03", ZS03_PATH)
    if not ZIP_PATH.exists():
        raise SystemExit(f"missing zip: {ZIP_PATH}")
    _ensure_out_dir()
    NORM_DIR.mkdir(parents=True, exist_ok=True)
    list_path = OUT_DIR / "assay_list.txt"
    assays = list(args.assays.split(",")) if args.assays else list_path.read_text().split()
    qrows: list[dict] = []
    src_rows: list[dict] = []
    passed: list[str] = []
    zf = zipfile.ZipFile(ZIP_PATH)
    by_base = {Path(n).name: n for n in zf.namelist() if n.endswith(".csv")}
    zip_sha = zs03.sha256_file(ZIP_PATH)
    today = datetime.now().date().isoformat()
    for assay in assays:
        norm = NORM_DIR / f"{assay}.csv"
        if norm.exists() and not args.force:
            passed.append(assay)
            _log(f"[skip-convert] {assay} normalized exists")
            continue
        member = by_base.get(f"{assay}.csv")
        if member is None:
            qrows.append(
                {"assay": assay, "phase": "convert", "model": "", "reason": "not_in_zip"}
            )
            continue
        try:
            info = zs03.convert_one(zf, member, assay, EXT_DIR, NORM_DIR)
        except (SystemExit, Exception) as e:  # noqa: BLE001 — quarantine any gate failure
            reason = str(e).splitlines()[0][:300]
            qrows.append(
                {"assay": assay, "phase": "convert", "model": "", "reason": f"WT_gate: {reason}"}
            )
            continue
        if info["n_kept"] == 0:
            qrows.append(
                {
                    "assay": assay,
                    "phase": "convert",
                    "model": "",
                    "reason": "empty_after_single_sub_filter",
                }
            )
            continue
        info["source_url"] = zs03.ZIP_URL
        info["download_date"] = today
        info["zip_sha256"] = zip_sha
        src_rows.append(info)
        passed.append(assay)
        _log(
            f"[converted] {assay} n_kept={info['n_kept']} "
            f"dropped={info['n_dropped_multi_or_stop']} L={info['wt_len']}"
        )
    zf.close()
    _append_quarantine(qrows)
    if src_rows:
        spath = OUT_DIR / "sources_full.tsv"
        pd.DataFrame(src_rows).to_csv(spath, sep="\t", index=False)
        _log(f"[sources] {spath} n={len(src_rows)}")
    # persist pass list for score/headline stages
    pass_path = OUT_DIR / "assays_passed_convert.txt"
    pass_path.write_text("".join(f"{a}\n" for a in passed))
    _log(f"convert pass={len(passed)} quarantined={len(qrows)}")
    return passed


# ---------------------------------------------------------------------------
# score
# ---------------------------------------------------------------------------


def cmd_score(args) -> None:
    zs03 = _load_module("zs03", ZS03_PATH)
    zs01 = zs03._load_zs01()
    zs01.DATA_PROTEINGYM = NORM_DIR
    _ensure_out_dir()
    list_path = OUT_DIR / "assays_passed_convert.txt"
    if args.assays:
        assays = list(args.assays.split(","))
    else:
        if not list_path.exists():
            raise SystemExit("missing assays_passed_convert.txt; run convert first")
        assays = list_path.read_text().split()
    if not assays:
        raise SystemExit("empty assay list")

    max_res = MODEL_MAX_RES[args.model]
    out_dir = OUT_DIR
    if args.limit:
        smoke_dir = EXT_DIR / "normalized_smoke"
        smoke_dir.mkdir(parents=True, exist_ok=True)
        for assay in assays:
            df = pd.read_csv(NORM_DIR / f"{assay}.csv").head(int(args.limit))
            df.to_csv(smoke_dir / f"{assay}.csv", index=False)
        zs01.DATA_PROTEINGYM = smoke_dir
        out_dir = OUT_DIR / "smoke"
    out_dir.mkdir(parents=True, exist_ok=True)

    _log(f"[score] model={args.model} device={args.device} n_assays={len(assays)} max_res={max_res}")
    scorer = zs01.make_scorer(args.model, device=args.device)
    qrows: list[dict] = []
    n_ok = n_skip = n_fail = 0
    for i, assay in enumerate(assays, 1):
        try:
            wt, _df = zs01.load_tem1_assay(assay)
        except (SystemExit, Exception) as e:  # noqa: BLE001
            reason = str(e).splitlines()[0][:300]
            qrows.append(
                {"assay": assay, "phase": "score_gate", "model": args.model, "reason": reason}
            )
            n_fail += 1
            _log(f"({i}/{len(assays)}) [FAIL-gate] {assay}: {reason}")
            continue
        if len(wt) > max_res:
            qrows.append(
                {
                    "assay": assay,
                    "phase": "score_length",
                    "model": args.model,
                    "reason": f"wt_len={len(wt)} > model_max={max_res}",
                }
            )
            n_fail += 1
            _log(f"({i}/{len(assays)}) [SKIP-len] {assay} L={len(wt)} > {max_res}")
            continue
        out_path = out_dir / f"{args.model}__{assay}.csv"
        existed = out_path.exists() and out_path.stat().st_size > 0
        try:
            zs01.score_tem1_assay(scorer, assay, out_dir, force=args.force)
        except (SystemExit, Exception) as e:  # noqa: BLE001
            reason = f"{type(e).__name__}: {e}"[:300]
            qrows.append(
                {"assay": assay, "phase": "score_run", "model": args.model, "reason": reason}
            )
            n_fail += 1
            _log(f"({i}/{len(assays)}) [FAIL-run] {assay}: {reason}")
            traceback.print_exc()
            continue
        if existed and not args.force:
            n_skip += 1
        else:
            n_ok += 1
        if (i % 20) == 0 or i == len(assays):
            _log(f"({i}/{len(assays)}) progress ok={n_ok} skip={n_skip} fail={n_fail}")
    _append_quarantine(qrows)
    _log(f"[score] model={args.model} done ok={n_ok} skip={n_skip} fail={n_fail}")


# ---------------------------------------------------------------------------
# stats / headline
# ---------------------------------------------------------------------------


def cmd_stats(args) -> None:
    zs03 = _load_module("zs03", ZS03_PATH)

    class _A:
        pass

    a = _A()
    a.scores_dir = str(OUT_DIR)
    a.n_boot = int(getattr(args, "n_boot", 1000))
    a.seed = int(getattr(args, "seed", 20261015))
    zs03.cmd_stats(a)
    # zs03 writes fixed-name summary.csv/deltas.csv; disambiguate per model so a
    # second model's stats run does not clobber the first (2026-10-25 m3 6B
    # overwrite incident).
    for name in ("summary", "deltas"):
        src = OUT_DIR / f"{name}.csv"
        if not src.exists():
            continue
        try:
            model = pd.read_csv(src)["model"].iloc[0]
        except (KeyError, IndexError, pd.errors.EmptyDataError):
            continue
        if pd.notna(model):
            dst = OUT_DIR / f"{name}_{model}.csv"
            if not dst.exists():
                src.rename(dst)


def _group_of(assay: str) -> str:
    """Rough split: metazoan/viral -> human_other; else (microbe/yeast/etc.) -> enzyme_amr."""
    parts = assay.split("_")
    org = parts[1] if len(parts) >= 3 else ""
    if org in METAZOAN_ORG or org in VIRAL_ORG:
        return "human_other"
    return "enzyme_amr"


def cmd_headline(_args) -> None:
    dpath = OUT_DIR / "deltas.csv"
    if not dpath.exists():
        raise SystemExit(f"missing {dpath}; run stats first")
    ddf = pd.read_csv(dpath)
    ddf["group"] = ddf["assay"].map(_group_of)
    rows = []
    for g, sub in ddf.groupby("group"):
        d = sub["delta_rho"].to_numpy()
        rows.append(
            {
                "group": g,
                "n_assays": len(sub),
                "median_delta_rho": float(np.median(d)),
                "mean_delta_rho": float(np.mean(d)),
                "win_rate_delta_gt_0": float(np.mean(d > 0)),
                "win_rate_ci_lo_gt_m0.02": float(sub["pass_lo_gt_m0.02"].mean()),
            }
        )
    out = pd.DataFrame(rows).sort_values("group")
    opath = OUT_DIR / "group_headline.csv"
    out.to_csv(opath, index=False)
    (OUT_DIR / "group_headline.sha256").write_text(
        f"{zs03_sha(opath)}  {opath.name}\n"
    )
    _log("=== group headline (esmc-600m - esm2-650m) ===")
    _log(out.to_string(index=False))


def zs03_sha(path: Path) -> str:
    zs03 = _load_module("zs03", ZS03_PATH)
    return zs03.sha256_file(path)


def write_methods() -> None:
    methods = (
        "P3 full ProteinGym v1.3 substitutions zero-shot scan: all 205 DMS assays "
        "excluding C-line 8 + TEM-1 BLAT_ECOLX x4; masked-marginal ΔLLR via zs_01 "
        "(esmc-600m bf16 local ~/esm, esm2-650m bf16 transformers, serial RTX4070-8G); "
        "per-assay WT reverse-reconstruction gate; Spearman + bootstrap B=1000 seed=20261015; "
        "group rule: human_other = metazoan/viral UniProt organism codes (HUMAN/MOUSE/... "
        "and viral), enzyme_amr = microbial/yeast/other; Δρ = esmc-600m − esm2-650m; "
        "length gate esm2≤1024 / esmc≤2046 residues."
    )
    (OUT_DIR / "methods.txt").write_text(methods + "\n")
    _log(f"[methods] {OUT_DIR / 'methods.txt'}")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="cmd", required=True)

    for name, fn in [
        ("inventory", cmd_inventory),
        ("convert", cmd_convert),
        ("score", cmd_score),
        ("stats", cmd_stats),
        ("headline", cmd_headline),
    ]:
        sp = sub.add_parser(name)
        sp.set_defaults(func=fn)
        if name in ("convert", "score"):
            sp.add_argument("--assays", default="", help="comma list; default=from file")
        if name == "score":
            sp.add_argument("--model", required=True,
                            choices=["esmc-600m", "esm2-650m", "esmc-6b"])
            sp.add_argument("--device", default="cuda")
            sp.add_argument("--limit", type=int, default=0, help="smoke: first N mutants")
            sp.add_argument("--force", action="store_true")
        if name == "convert":
            sp.add_argument("--force", action="store_true")
        if name == "stats":
            sp.add_argument("--n-boot", type=int, default=1000)
            sp.add_argument("--seed", type=int, default=20261015)

    a = sub.add_parser("all")
    a.add_argument("--device", default="cuda")
    a.set_defaults(func=None)

    args = p.parse_args()
    if args.cmd == "all":
        _ensure_out_dir()
        write_methods()
        cmd_inventory(args)
        args.assays = ""
        args.force = False
        cmd_convert(args)
        args.assays = ""
        args.limit = 0
        args.force = False
        args.model = "esmc-600m"
        cmd_score(args)
        args.model = "esm2-650m"
        cmd_score(args)
        cmd_stats(args)
        cmd_headline(args)
        _log("ALL_DONE")
        return
    args.func(args)
    if args.cmd == "stats":
        write_methods()


if __name__ == "__main__":
    main()
