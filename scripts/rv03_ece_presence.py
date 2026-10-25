#!/usr/bin/env python
"""Review-hardening P2: ECE for presence logreg main cells (17 tables).

Per table: ECE over s_presence (3-seed mean probability) with the repo's
established equal-width ECE — identical implementation to
scripts/16_kmer_baseline.py::ece (10 bins on [0, 1], per-bin weight n_b/n,
term |mean(y_b) − mean(p_b)|). Decision metrics elsewhere use the diagnostic
threshold 0.5 (methods口径, not a clinical operating point). ceftazidime-
avibactam tables are excluded (small-n case cell).
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
PREDS_DIR = REPO / "results" / "ft_paired_delta" / "presence_preds"
OUT_CSV = REPO / "results" / "ft_paired_delta" / "ece_presence_logreg.csv"
KMER_SCRIPT = REPO / "scripts" / "16_kmer_baseline.py"
N_BINS = 10
THRESHOLD = 0.5
EXCLUDE = "ceftazidime-avibactam"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_repo_ece():
    import sys

    if str(KMER_SCRIPT.parent) not in sys.path:
        sys.path.insert(0, str(KMER_SCRIPT.parent))
    spec = importlib.util.spec_from_file_location("kmer_baseline_16", KMER_SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.ece


MODEL_SUFFIXES = ("logreg", "rf", "xgb")


def parse_dump_stem(stem: str) -> tuple[str, str, str, str]:
    """'{family}_{species-slug}_{drug-slug}_{model}' -> family, species, drug, model.

    Inverse of 24_ft_paired_delta.dump_cell_preds naming. Slugs never contain
    underscores (slugify maps every non-alphanumeric run to '-'), so splitting
    from the right on '_' isolates the model suffix (anchored on
    logreg/rf/xgb), the drug slug and the species slug, leaving the family
    (which may itself contain '_', e.g. ft03_clonal) intact.
    """
    parts = stem.rsplit("_", 3)
    if len(parts) != 4 or parts[3] not in MODEL_SUFFIXES:
        raise ValueError(f"unparseable preds-dump name: {stem!r}")
    family, species, drug, model = parts
    return family, species, drug, model


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--preds-dir", type=Path, default=PREDS_DIR)
    p.add_argument("--out", type=Path, default=OUT_CSV)
    args = p.parse_args()

    repo_ece = load_repo_ece()
    files = sorted(args.preds_dir.glob("*_logreg.csv"))
    files = [f for f in files if EXCLUDE not in f.name]
    if len(files) != 17:
        raise SystemExit(f"expected 17 logreg tables after exclusion, got {len(files)}")

    rows = []
    for f in files:
        df = pd.read_csv(f)
        needed = {"s_presence", "y_true"}
        if not needed <= set(df.columns):
            raise SystemExit(f"{f.name}: missing columns {needed - set(df.columns)}")
        prob = df["s_presence"].to_numpy(dtype=float)
        y = df["y_true"].to_numpy(dtype=int)
        if pd.isna(prob).any():
            raise SystemExit(f"{f.name}: NaN in s_presence")
        family, species, drug, model = parse_dump_stem(f.stem)
        rows.append(
            {
                "table": f"{family}_{species}_{drug}",
                "species": species,
                "drug": drug,
                "n": int(len(y)),
                "n_pos": int(y.sum()),
                "ece": float(repo_ece(y, prob, n_bins=N_BINS)),
            }
        )

    out = pd.DataFrame(rows)
    mean_ece = float(out["ece"].mean())
    out.to_csv(args.out, index=False)
    digest = sha256_file(args.out)
    (args.out.parent / f"{args.out.stem}.sha256").write_text(f"{digest}  {args.out.name}\n")
    print(out.to_string(index=False))
    print(f"mean_ece={mean_ece:.6f} (n_tables={len(out)}, bins={N_BINS}, repo ece() 口径)")
    print(f"wrote {args.out} (+ .sha256)")


if __name__ == "__main__":
    main()
