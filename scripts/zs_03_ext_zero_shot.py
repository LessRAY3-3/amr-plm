#!/usr/bin/env python
"""C-line extended zero-shot validation: G3a-style masked-marginal on diverse ProteinGym DMS sets.

Question: is the ESMC zero-shot advantage seen on TEM-1 (BLAT_ECOLX, G3a) a TEM-1
special case or does it hold across proteins? Scoring reuses scripts/zs_01_masked_marginal.py
byte-for-byte (import + module-attribute rebinding; zs_01 body untouched).

Subcommands
  convert  extract selected assays from DMS_ProteinGym_substitutions zip -> raw csvs +
           normalized {mutant,mutated_sequence,DMS_score} csvs + sources.tsv manifest
  score    run zs_01 masked-marginal for --model over normalized assays
           (--limit N = smoke mode: first N mutants, outputs under <out-dir>/smoke/)
  stats    per assay x model Spearman rho vs dms_score + bootstrap CI (seed 20261015)
           -> <out-dir>/summary.csv (assay,n,model,rho,ci_lo,ci_hi,sha256) + deltas.csv
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import re
import zipfile
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
EXT_DIR = REPO / "data" / "raw" / "proteingym_ext"
NORM_DIR = EXT_DIR / "normalized"
OUT_DIR = REPO / "results" / "zero_shot_extended"
ZS01_PATH = REPO / "scripts" / "zs_01_masked_marginal.py"
ZIP_URL = "https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/DMS_ProteinGym_substitutions.zip"

# C-line panel (2026-10-20): beta-lactamase family + AMR enzymes + diverse enzymes.
# VIM-2 (A4GRB6_PSEAI) is the only non-TEM beta-lactamase in ProteinGym substitutions.
ASSAYS = [
    "A4GRB6_PSEAI_Chen_2020",  # VIM-2 metallo-beta-lactamase (class B MBL, clinical carbapenemase)
    "KKA2_KLEPN_Melnikov_2014",  # aminoglycoside 3'-phosphotransferase APH(3') (Tn903)
    "AACC1_PSEAI_Dandage_2018",  # gentamicin 3-N-acetyltransferase
    "DYR_ECOLI_Thompson_2019",  # E. coli DHFR (trimethoprim target)
    "MTH3_HAEAE_RockahShmuel_2015",  # M.HaeIII methyltransferase (classic DMS set)
    "TPMT_HUMAN_Matreyek_2018",  # thiopurine S-methyltransferase (pharmacogenomics)
    "CP2C9_HUMAN_Amorosi_2021_activity",  # CYP2C9 activity (drug-metabolism P450)
    "RASH_HUMAN_Bandaru_2017",  # HRAS GTPase (signaling)
]

SINGLE_SUB = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY][0-9]+[ACDEFGHIKLMNPQRSTVWY]$")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _load_zs01():
    """Import zs_01_masked_marginal.py as a module (no edits to that file)."""
    spec = importlib.util.spec_from_file_location("zs01_masked_marginal", ZS01_PATH)
    if spec is None or spec.loader is None:
        raise SystemExit(f"cannot load {ZS01_PATH}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------------------
# convert
# ---------------------------------------------------------------------------


def convert_one(
    zf: zipfile.ZipFile, member: str, assay: str, raw_dir: Path, norm_dir: Path
) -> dict:
    raw_path = raw_dir / f"{assay}.csv"
    if not raw_path.exists():
        raw_path.write_bytes(zf.read(member))
    df = pd.read_csv(raw_path)
    required = {"mutant", "mutated_sequence", "DMS_score"}
    if not required <= set(df.columns):
        raise SystemExit(f"{assay}: missing columns {required - set(df.columns)}")
    n_raw = len(df)
    df = df.dropna(subset=["mutant", "mutated_sequence", "DMS_score"]).copy()
    df["mutant"] = df["mutant"].astype(str)
    keep = df["mutant"].str.match(SINGLE_SUB)
    n_dropped = int((~keep).sum())
    df = df[keep].reset_index(drop=True)
    df["DMS_score"] = df["DMS_score"].astype(float)

    # WT reverse-reconstruction + residue-consistency gate (same helpers as G3a)
    zs01 = _load_zs01()
    mutants = df["mutant"].tolist()
    seqs = df["mutated_sequence"].tolist()
    wt = zs01.reverse_wt_from_mutants(mutants, seqs)
    errors = zs01.assert_wt_consistency(wt, mutants, seqs)
    if errors:
        raise SystemExit(
            f"WT consistency FAILED for {assay} ({len(errors)} issues); first 10:\n"
            + "\n".join(errors[:10])
        )

    out = norm_dir / f"{assay}.csv"
    tmp = out.with_suffix(".csv.tmp")
    df[["mutant", "mutated_sequence", "DMS_score"]].to_csv(tmp, index=False)
    tmp.rename(out)
    return {
        "assay": assay,
        "member": member,
        "n_raw": n_raw,
        "n_kept": len(df),
        "n_dropped_multi_or_stop": n_dropped,
        "wt_len": len(wt),
        "raw_sha256": sha256_file(raw_path),
        "normalized_sha256": sha256_file(out),
    }


def cmd_convert(args) -> None:
    zip_path = Path(args.zip)
    if not zip_path.exists():
        raise SystemExit(f"missing zip: {zip_path} (download {ZIP_URL})")
    raw_dir = Path(args.raw_dir)
    norm_dir = Path(args.norm_dir)
    raw_dir.mkdir(parents=True, exist_ok=True)
    norm_dir.mkdir(parents=True, exist_ok=True)

    zf = zipfile.ZipFile(zip_path)
    by_base = {Path(n).name: n for n in zf.namelist() if n.endswith(".csv")}
    zip_sha = sha256_file(zip_path)
    today = date.today().isoformat()
    rows = []
    for assay in args.assays.split(","):
        member = by_base.get(f"{assay}.csv")
        if member is None:
            raise SystemExit(f"{assay}.csv not in {zip_path.name}")
        if (norm_dir / f"{assay}.csv").exists() and not args.force:
            print(f"[skip] {assay} normalized exists", flush=True)
            continue
        info = convert_one(zf, member, assay, raw_dir, norm_dir)
        info["source_url"] = ZIP_URL
        info["download_date"] = today
        info["zip_sha256"] = zip_sha
        rows.append(info)
        print(
            f"[converted] {assay} n_kept={info['n_kept']} "
            f"dropped={info['n_dropped_multi_or_stop']} L={info['wt_len']}",
            flush=True,
        )
    if rows:
        manifest = pd.DataFrame(rows)
        mpath = raw_dir / "sources_append.tsv"
        manifest.to_csv(mpath, sep="\t", index=False)
        print(f"[manifest] {mpath}", flush=True)


# ---------------------------------------------------------------------------
# score (reuses zs_01 scoring path unchanged)
# ---------------------------------------------------------------------------


def cmd_score(args) -> None:
    zs01 = _load_zs01()
    out_dir = Path(args.out_dir)
    assays = ASSAYS if args.assay == "all" else [args.assay]

    if args.limit:
        smoke_dir = EXT_DIR / "normalized_smoke"
        smoke_dir.mkdir(parents=True, exist_ok=True)
        for assay in assays:
            src = Path(args.norm_dir) / f"{assay}.csv"
            df = pd.read_csv(src).head(int(args.limit))
            df.to_csv(smoke_dir / f"{assay}.csv", index=False)
        zs01.DATA_PROTEINGYM = smoke_dir
        out_dir = out_dir / "smoke"
    else:
        zs01.DATA_PROTEINGYM = Path(args.norm_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    scorer = zs01.make_scorer(args.model, device=args.device)
    for assay in assays:
        zs01.score_tem1_assay(scorer, assay, out_dir, force=args.force)


# ---------------------------------------------------------------------------
# stats: per assay x model Spearman + bootstrap CI (G3a 口径, B=1000)
# ---------------------------------------------------------------------------


def _score_files(scores_dir: Path) -> list[Path]:
    files = []
    for f in sorted(scores_dir.glob("*__*.csv")):
        stem_parts = f.stem.split("__")
        if len(stem_parts) == 2 and stem_parts[0] and stem_parts[1]:
            files.append(f)
    return files


def cmd_stats(args) -> None:
    from scipy.stats import spearmanr

    scores_dir = Path(args.scores_dir)
    files = _score_files(scores_dir)
    if not files:
        raise SystemExit(f"no score CSVs under {scores_dir}")
    df = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    # sha per (model, assay) from its own file
    file_sha = {}
    for f in files:
        model, assay = f.stem.split("__")
        file_sha[(model, assay)] = sha256_file(f)

    n_boot = int(args.n_boot)
    seed = int(args.seed)
    rng = np.random.default_rng(seed)
    rows = []
    for assay in sorted(df["assay"].unique()):
        sub = df[df["assay"] == assay]
        dms = sub.drop_duplicates("mutant").set_index("mutant")["dms_score"]
        y = dms.to_numpy()
        for model in sorted(sub["model"].unique()):
            s = (
                sub[sub["model"] == model]
                .drop_duplicates("mutant")
                .set_index("mutant")["dllr"]
                .reindex(dms.index)
                .to_numpy()
            )
            # one finite mask for rho, n and the bootstrap CI (same subset)
            ok = np.isfinite(s) & np.isfinite(y)
            s_ok, y_ok = s[ok], y[ok]
            n = int(ok.sum())
            rho, _ = spearmanr(s_ok, y_ok)
            boots = np.empty(n_boot)
            for i in range(n_boot):
                idx = rng.integers(0, n, n)
                boots[i] = spearmanr(s_ok[idx], y_ok[idx])[0]
            lo, hi = np.percentile(boots, [2.5, 97.5])
            rows.append(
                {
                    "assay": assay,
                    "n": n,
                    "model": model,
                    "rho": float(rho),
                    "ci_lo": float(lo),
                    "ci_hi": float(hi),
                    "sha256": file_sha.get((model, assay), ""),
                }
            )
    summary = pd.DataFrame(rows)
    out = scores_dir / "summary.csv"
    summary.to_csv(out, index=False)
    (scores_dir / "summary.sha256").write_text(f"{sha256_file(out)}  {out.name}\n")

    # paired bootstrap delta (esmc-600m - esm2-650m), mirrored G3a 口径 at B=n_boot
    deltas = []
    models = sorted(df["model"].unique())
    if "esmc-600m" in models and "esm2-650m" in models:
        rng2 = np.random.default_rng(seed)
        for assay in sorted(df["assay"].unique()):
            sub = df[df["assay"] == assay]
            dms = sub.drop_duplicates("mutant").set_index("mutant")["dms_score"]
            a = (
                sub[sub["model"] == "esmc-600m"]
                .drop_duplicates("mutant")
                .set_index("mutant")["dllr"]
                .reindex(dms.index)
                .to_numpy()
            )
            b = (
                sub[sub["model"] == "esm2-650m"]
                .drop_duplicates("mutant")
                .set_index("mutant")["dllr"]
                .reindex(dms.index)
                .to_numpy()
            )
            y = dms.to_numpy()
            ok = np.isfinite(a) & np.isfinite(b) & np.isfinite(y)
            a, b, y = a[ok], b[ok], y[ok]
            n = len(y)
            if n < 10:
                continue
            rho_a, _ = spearmanr(a, y)
            rho_b, _ = spearmanr(b, y)
            boots = np.empty(n_boot)
            for i in range(n_boot):
                idx = rng2.integers(0, n, n)
                boots[i] = spearmanr(a[idx], y[idx])[0] - spearmanr(b[idx], y[idx])[0]
            lo, hi = np.percentile(boots, [2.5, 97.5])
            deltas.append(
                {
                    "assay": assay,
                    "n": n,
                    "delta_rho": float(rho_a - rho_b),
                    "ci_lo": float(lo),
                    "ci_hi": float(hi),
                    "pass_lo_gt_m0.02": bool(lo > -0.02),
                }
            )
    if deltas:
        ddf = pd.DataFrame(deltas)
        dpath = scores_dir / "deltas.csv"
        ddf.to_csv(dpath, index=False)
        (scores_dir / "deltas.sha256").write_text(f"{sha256_file(dpath)}  {dpath.name}\n")

    print("=== extended zero-shot summary ===", flush=True)
    print(summary.to_string(index=False), flush=True)
    if deltas:
        print("=== delta (esmc-600m - esm2-650m) paired bootstrap ===", flush=True)
        print(pd.DataFrame(deltas).to_string(index=False), flush=True)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="cmd", required=True)

    c = sub.add_parser("convert", help="zip -> raw + normalized assay csvs")
    c.add_argument("--zip", default=str(EXT_DIR / "DMS_ProteinGym_substitutions_v1.3.zip"))
    c.add_argument("--assays", default=",".join(ASSAYS))
    c.add_argument("--raw-dir", default=str(EXT_DIR))
    c.add_argument("--norm-dir", default=str(NORM_DIR))
    c.add_argument("--force", action="store_true")
    c.set_defaults(func=cmd_convert)

    s = sub.add_parser("score", help="zs_01 masked-marginal on extended assays")
    s.add_argument("--model", required=True, choices=["esmc-600m", "esmc-6b", "esm2-650m"])
    s.add_argument("--assay", default="all", help="assay name or 'all'")
    s.add_argument("--device", default="cuda")
    s.add_argument("--out-dir", default=str(OUT_DIR))
    s.add_argument("--norm-dir", default=str(NORM_DIR))
    s.add_argument("--limit", type=int, default=0, help="smoke: first N mutants")
    s.add_argument("--force", action="store_true")
    s.set_defaults(func=cmd_score)

    t = sub.add_parser("stats", help="Spearman + bootstrap CI -> summary.csv")
    t.add_argument("--scores-dir", default=str(OUT_DIR))
    t.add_argument("--n-boot", type=int, default=1000)
    t.add_argument("--seed", type=int, default=20261015)
    t.set_defaults(func=cmd_stats)

    args = p.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
