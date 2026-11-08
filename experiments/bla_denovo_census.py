"""de novo bla calling census: novel-site census on the frozen random split.

Reads the 28 shard TSVs produced by ``scripts/42_bla_denovo_calling.py``
(``results/bla_site_novelty_de_novo/shard_N.tsv``), aligns them to the frozen
random split (``data/processed/splits/random.csv``), and counts, per family,
how many holdout genomes carry variants on sites never seen in train
(novel-site). If the total carrier count is < 20 the whole arm is
FAIL_NULL_DEGENERATE (empty axis, not estimable) — NOT a statistical null,
and it must not be reported as "no resistance signal" or "presence swamped".

Post-hoc descriptive census; no preregistration is produced because an empty
axis leaves nothing to confirm (same convention as the gyrA precedent).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
SHARD_DIR = REPO / "results" / "bla_site_novelty_de_novo"
SPLIT_CSV = REPO / "data" / "processed" / "splits" / "random.csv"
DEFAULT_OUT = SHARD_DIR / "census"

SHARD_RE = re.compile(r"shard_\d+\.tsv$")
FAMILIES = ("TEM", "SHV", "CTX-M", "KPC")
NOVEL_MIN_CARRIERS = 20
DATE = "2026-11-09"
BASE_COMMIT = "6a5f5c3"

PRODUCTS = (
    "census_report.md",
    "novelty_census.csv",
    "sites_by_family.csv",
    "provenance.json",
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def display_path(path):
    path = Path(path).resolve()
    try:
        return str(path.relative_to(REPO))
    except ValueError:
        return str(path)


def write_sidecars(paths):
    for p in paths:
        p.with_suffix(p.suffix + ".sha256").write_text(
            f"{sha256_file(p)}  {p.name}\n"
        )


def load_shards(shard_dir: Path) -> pd.DataFrame:
    files = sorted(
        f for f in shard_dir.glob("shard_*.tsv")
        if SHARD_RE.match(f.name)
    )
    if not files:
        raise SystemExit(f"no shard_N.tsv found in {shard_dir}")
    dfs = [pd.read_csv(f, sep="\t", low_memory=False, dtype={"genome_id": str}) for f in files]
    return pd.concat(dfs, ignore_index=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shards", type=Path, default=SHARD_DIR)
    parser.add_argument("--split", type=Path, default=SPLIT_CSV)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args(argv)
    shard_files = sorted(p for p in args.shards.glob("shard_*.tsv") if SHARD_RE.match(p.name))

    df = load_shards(args.shards)
    n_variant_rows = int(len(df))
    n_genomes = int(df.genome_id.nunique())
    omega_rows = int((df.is_omega_loop.astype(str).str.lower() == "true").sum())

    sp = pd.read_csv(args.split, low_memory=False, dtype={"genome_id": str})[["genome_id", "split"]]
    dfm = df.merge(sp, on="genome_id", how="left", validate="many_to_one")
    n_unaligned_rows = int(dfm.split.isna().sum())
    n_unaligned_genomes = int(dfm[dfm.split.isna()].genome_id.nunique())
    dfm = dfm[dfm.split.notna()]
    train = dfm[dfm.split == "train"]
    hold = dfm[dfm.split == "test"]

    census_rows = []
    site_rows = []
    total_novel_carriers = 0
    for fam in FAMILIES:
        t = train[train.family == fam]
        h = hold[hold.family == fam]
        train_sites = set(t.ambler_num)
        novel = h[~h.ambler_num.isin(train_sites)]
        seen = h[h.ambler_num.isin(train_sites)]
        novel_carriers = int(novel.genome_id.nunique()) if len(novel) else 0
        total_novel_carriers += novel_carriers
        omega = int((df[df.family == fam].is_omega_loop.astype(str).str.lower() == "true").sum())
        census_rows.append({
            "family": fam,
            "train_sites": len(train_sites),
            "hold_genomes": int(h.genome_id.nunique()) if len(h) else 0,
            "hold_rows": int(len(h)),
            "novel_site_genomes": novel_carriers,
            "novel_rows": int(len(novel)),
            "seen_rows": int(len(seen)),
            "omega_loop_rows": omega,
        })
        for site in sorted(train_sites):
            site_rows.append({"family": fam, "ambler_num": int(site), "seen_in_train": 1})
        for site in sorted(set(h.ambler_num) - train_sites):
            site_rows.append({"family": fam, "ambler_num": int(site), "seen_in_train": 0})

    verdict = (
        "FAIL_NULL_DEGENERATE" if total_novel_carriers < NOVEL_MIN_CARRIERS
        else "PROCEED_TO_PREREG"
    )

    out_dir = args.out
    out_dir.mkdir(parents=True, exist_ok=True)
    existing = [p for p in PRODUCTS if (out_dir / p).exists()]
    if existing:
        raise SystemExit(f"refusing to overwrite existing products: {existing}")

    nov_path = out_dir / "novelty_census.csv"
    pd.DataFrame(census_rows).to_csv(nov_path, index=False)
    site_path = out_dir / "sites_by_family.csv"
    pd.DataFrame(site_rows).to_csv(site_path, index=False)

    report = [
        "# de novo bla calling census (post-hoc descriptive; no prereg: empty axis)",
        "",
        f"- input: {len(shard_files)} variant shard TSVs in `{display_path(args.shards)}`; "
        "this census does not independently certify every upstream calling job",
        f"- variants: {n_variant_rows:,} rows over {n_genomes:,} genomes; omega-loop rows: {omega_rows}",
        f"- split: `{display_path(args.split)}`; unaligned rows: {n_unaligned_rows} (genomes: {n_unaligned_genomes})",
        "",
        "## Novel-site census (random split, holdout half)",
        "",
        "| family | train_sites | hold_genomes | novel_site_genomes | novel_rows | seen_rows |",
        "|---|---|---|---|---|---|",
    ]
    for r in census_rows:
        report.append(
            f"| {r['family']} | {r['train_sites']} | {r['hold_genomes']} | "
            f"**{r['novel_site_genomes']}** | {r['novel_rows']} | {r['seen_rows']} |"
        )
    report += [
        f"| **total** | | | **{total_novel_carriers}** | | |",
        "",
        f"## Verdict: **{verdict}**",
        "",
        f"- Sum of family-specific novel-site carrier counts: {total_novel_carriers}; "
        f"threshold {NOVEL_MIN_CARRIERS}. This sum need not count unique genomes across families.",
        ("- Too few observed carriers for the planned analysis; this is not evidence of no resistance signal."
         if total_novel_carriers < NOVEL_MIN_CARRIERS else
         "- Carrier-count screen permits a separately frozen analysis; it does not establish a predictive effect."),
        f"- Scope: {n_genomes:,} genomes represented in {n_variant_rows:,} reported variant rows. "
        "Genomes without variant rows are not counted by this table.",
        "- HSPs with indels and unaligned sequence are not assessed by this residue-difference census. "
        "Observed site coverage cannot prove whole-sequence saturation or rule out catalogue/annotation limitations.",
        "- This identity-reading correction retains the supplied historical split; it does not certify "
        "exact-duplicate repair, patient independence, or external validation.",
        "",
        f"- commit: pending (base {BASE_COMMIT}); date: {DATE}; machines: win4070 (calling) + m4air (census).",
        "",
    ]
    report_path = out_dir / "census_report.md"
    report_path.write_text("\n".join(report))

    prov = {
        "date": DATE,
        "base_commit": BASE_COMMIT,
        "post_hoc": True,
        "main_result": False,
        "verdict": verdict,
        "total_novel_site_carriers": total_novel_carriers,
        "n_variant_rows": n_variant_rows,
        "n_genomes": n_genomes,
        "n_shards": len(shard_files),
        "actual_shard_sha256": {display_path(p): sha256_file(p) for p in shard_files},
        "shards_sha256sums": sha256_file(args.shards / "sha256sums.txt"),
        "split": {
            "path": display_path(args.split),
            "sha256": sha256_file(args.split),
        },
        "script": {
            "path": "experiments/bla_denovo_census.py",
            "sha256": sha256_file(Path(__file__).resolve()),
        },
    }
    prov_path = out_dir / "provenance.json"
    prov_path.write_text(json.dumps(prov, indent=2, sort_keys=True))

    write_sidecars([out_dir / p for p in PRODUCTS])
    print(f"[census] OK verdict={verdict} novel_carriers={total_novel_carriers} "
          f"rows={n_variant_rows} genomes={n_genomes} out={display_path(out_dir)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
