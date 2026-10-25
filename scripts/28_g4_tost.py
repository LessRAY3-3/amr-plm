#!/usr/bin/env python3
"""G4 five-tier TOST equivalence test on paired ΔAUROC CIs.

Upgrades the "0/39 flip" negative result into a formal equivalence /
inferiority claim against the "underpowered, simply failed to detect"
objection. Method: two one-sided tests (TOST) with equivalence margin
ΔAUROC = ±0.01 (a clinically negligible increment), applied to the existing
per-cell paired-bootstrap (B=10,000) 95% CIs from 24_ft_paired_delta — a
90% CI would be the classical TOST interval, but the repo reports 95%
CIs throughout, so the (conservative) 95% CI is used as-is.

Per cell (same reporting caliber as g4_tiers_summary.md): keep status==OK
rows, pick the model with the best ``auroc_presence``, then classify:

- equivalent_to_zero : ci_lo > -0.01 and ci_hi < +0.01
- inferior_to_zero   : ci_hi < -0.01   (FT significantly worse than presence)
- superior_to_zero   : ci_lo > +0.01   (FT significantly better than presence)
- uncertain          : everything else (CI crosses a margin)

Quality control: exactly 39 cells (5 tiers x 5 focus cells + ft03's 19).

Usage (repo root):
    .venv/bin/python scripts/28_g4_tost.py
"""
from __future__ import annotations

import csv
import math
import sys
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from amr_contract import sha256_file  # noqa: E402

IN_DIR = REPO / "results" / "ft_paired_delta"
OUT_CSV = IN_DIR / "g4_tost_summary.csv"
DELTA_MARGIN = 0.01

# source family key -> G4 tier label (experiments/g4_tiers_summary.md)
TIERS = {
    "ft_tier1": ("tier1_frozen600m_head", 5),
    "ft01": ("tier2_lora600m", 5),
    "ft02": ("tier3_fullft300m", 5),
    "ft_tier4": ("tier4_fullft600m", 5),
    "ft03": ("tier5_multitask", 19),
}


def tost_verdict(ci_lo: float, ci_hi: float, margin: float = DELTA_MARGIN) -> str:
    if not (math.isfinite(ci_lo) and math.isfinite(ci_hi)):
        raise ValueError(f"non-finite CI [{ci_lo}, {ci_hi}] cannot be classified")
    if ci_lo > -margin and ci_hi < margin:
        return "equivalent_to_zero"
    if ci_hi < -margin:
        return "inferior_to_zero"
    if ci_lo > margin:
        return "superior_to_zero"
    return "uncertain"


def best_ok_rows(family: str) -> dict[str, dict]:
    """Per cell: OK row with max auroc_presence (reporting caliber of G4)."""
    path = IN_DIR / f"paired_delta_{family}_vs_presence.csv"
    with path.open(newline="") as fh:
        rows = [r for r in csv.DictReader(fh) if r["status"] == "OK"]
    per_cell: dict[str, dict] = {}
    for r in rows:
        cell = f"{r['species']}|{r['drug']}"
        cur = per_cell.get(cell)
        if cur is None or float(r["auroc_presence"]) > float(cur["auroc_presence"]):
            per_cell[cell] = r
    return per_cell


def main() -> None:
    out_rows = []
    tier_counts: dict[str, Counter] = {}
    for family, (tier, n_expected) in TIERS.items():
        per_cell = best_ok_rows(family)
        if len(per_cell) != n_expected:
            raise RuntimeError(
                f"{family}: expected {n_expected} cells, got {len(per_cell)}")
        counts: Counter = Counter()
        for cell in sorted(per_cell):
            r = per_cell[cell]
            ci_lo, ci_hi = float(r["delta_ci_lo"]), float(r["delta_ci_hi"])
            verdict = tost_verdict(ci_lo, ci_hi)
            counts[verdict] += 1
            out_rows.append({
                "family": family,
                "tier": tier,
                "cell": cell,
                "model": r["model"],
                "delta": r["delta_auroc"],
                "ci_lo": r["delta_ci_lo"],
                "ci_hi": r["delta_ci_hi"],
                "tost_verdict": verdict,
            })
        tier_counts[tier] = counts

    total = Counter()
    for counts in tier_counts.values():
        total.update(counts)
    if sum(total.values()) != 39:
        raise RuntimeError(f"expected 39 cells, got {sum(total.values())}")

    with OUT_CSV.open("w", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["family", "tier", "cell", "model",
                        "delta", "ci_lo", "ci_hi", "tost_verdict"],
        )
        writer.writeheader()
        writer.writerows(out_rows)

    digest = sha256_file(OUT_CSV)
    (IN_DIR / "g4_tost_summary.sha256").write_text(f"{digest}  g4_tost_summary.csv\n")

    print(f"wrote {OUT_CSV} ({len(out_rows)} cells, sha256 {digest[:12]}...)")
    print(f"{'tier':24s} {'equiv':>6s} {'infer':>6s} {'super':>6s} {'uncert':>7s}")
    for tier, _ in TIERS.values():
        c = tier_counts[tier]
        print(f"{tier:24s} {c['equivalent_to_zero']:6d} {c['inferior_to_zero']:6d} "
              f"{c['superior_to_zero']:6d} {c['uncertain']:7d}")
    print(f"{'TOTAL':24s} {total['equivalent_to_zero']:6d} "
          f"{total['inferior_to_zero']:6d} {total['superior_to_zero']:6d} "
          f"{total['uncertain']:7d}")


if __name__ == "__main__":
    main()
