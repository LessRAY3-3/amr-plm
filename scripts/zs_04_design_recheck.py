#!/usr/bin/env python
"""G5 recheck: independent rescore of the ESM3 design candidates (2026-10-24).

Recomputes, without trusting the design-time cached scores in
``results/esm3_design/candidates.csv``:

1. **esmc-600m joint multi-mutant masked-marginal ΔLLR** (CUDA): ProteinGym /
   26_esm3_design 口径 — per mutated position, logP(mut | mutant background)
   − logP(wt | WT background), summed over positions. Sequences are rebuilt
   from KPC-2 WT + mutation string and asserted against candidates.csv *before*
   scoring.
2. **esmc-6b additive ΔLLR** from the G3b full-scan table: exact for n_mut=1,
   additive approximation for n_mut>1 (same口径 as 26_esm3_design; 6B does not
   fit the 8G card so no fresh 6B forward pass is possible here).
3. **Single-mutant cross-check** of the recomputed joint values against
   results/g3b_kpc2/esmc-600m__kpc2_full_scan.csv (for n_mut=1 the joint
   context equals the WT context, so the two must match up to bf16 noise).

Scoring reuses zs_01's EsmcScorer forward path byte-for-byte (import +
attribute use; zs_01 body untouched). This driver owns only the joint formula
and the IO. Model weights: local HF cache (local_files_only).

Outputs (results/esm3_design/):
  recheck_600m_joint.csv  mutations, n_mut, orig_dllr600m, recheck_dllr600m,
                          delta, scan600m_dllr (singles only), status
  recheck_6b.csv          mutations, n_mut, orig_dllr6b, recheck_dllr6b, delta,
                          method (exact_single | additive_multi), status

Usage:
  python scripts/zs_04_design_recheck.py --device cuda
  python scripts/zs_04_design_recheck.py --skip-600m   # table checks only
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import os
import re
import sys
from pathlib import Path

REPO = Path(os.environ.get("AMR_PLM_ROOT", Path.home() / "amr-plm"))
ZS01_PATH = REPO / "scripts" / "zs_01_masked_marginal.py"
CANDIDATES = REPO / "results" / "esm3_design" / "candidates.csv"
G3B_6B_SCAN = REPO / "results" / "g3b_kpc2" / "esmc-6b__kpc2_full_scan.csv"
G3B_600M_SCAN = REPO / "results" / "g3b_kpc2" / "esmc-600m__kpc2_full_scan.csv"
FASTA = REPO / "data" / "processed" / "allele_seqs.fa"
OUT_DIR = REPO / "results" / "esm3_design"

WT_EXPECTED = {69: "S", 72: "K", 129: "S", 130: "D", 131: "N", 165: "E", 178: "D", 233: "K"}
MUT_RE = re.compile(r"^([ACDEFGHIKLMNPQRSTVWY])([0-9]+)([ACDEFGHIKLMNPQRSTVWY])$")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _load_zs01():
    spec = importlib.util.spec_from_file_location("zs01_masked_marginal", ZS01_PATH)
    if spec is None or spec.loader is None:
        raise SystemExit(f"cannot load {ZS01_PATH}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["zs01_masked_marginal"] = mod  # py3.12 dataclass/annotation resolution
    spec.loader.exec_module(mod)
    return mod


def load_kpc2(path: Path = FASTA) -> str:
    """KPC-2 record from allele_seqs.fa (same loader semantics as 26)."""
    seq_parts: list[str] = []
    grab = False
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if grab:
                    break
                grab = line[1:].split()[0] == "KPC-2"
                continue
            if grab:
                seq_parts.append(line)
    seq = "".join(seq_parts)
    if len(seq) != 293:
        raise SystemExit(f"KPC-2 length {len(seq)} != 293")
    for pos, aa in WT_EXPECTED.items():
        if seq[pos - 1] != aa:
            raise SystemExit(f"KPC-2 pos {pos} is {seq[pos-1]!r}, expected {aa!r}")
    return seq


def parse_mut_string(mut_str: str) -> list[tuple[int, str, str]]:
    """'S129T;D175E' -> [(129,'S','T'), (175,'D','E')], 1-based, sorted."""
    muts: list[tuple[int, str, str]] = []
    for token in mut_str.split(";"):
        m = MUT_RE.match(token)
        if m is None:
            raise ValueError(f"unparseable mutation token {token!r} in {mut_str!r}")
        wt_aa, pos, mut_aa = m.group(1), int(m.group(2)), m.group(3)
        muts.append((pos, wt_aa, mut_aa))
    return sorted(muts)


def apply_muts(wt: str, muts: list[tuple[int, str, str]]) -> str:
    chars = list(wt)
    for pos, wt_aa, mut_aa in muts:
        if chars[pos - 1] != wt_aa:
            raise ValueError(
                f"WT has {chars[pos-1]!r} at {pos}, mutation string claims {wt_aa!r}"
            )
        chars[pos - 1] = mut_aa
    return "".join(chars)


def load_accepted(path: Path) -> list[dict]:
    """Unique accepted candidates from candidates.csv (first occurrence keeps
    the scored row: accepted rows are written once, duplicates have no scores)."""
    by_mut: dict[str, dict] = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row["status"] != "accepted":
                continue
            key = row["mutations"]
            if key not in by_mut:
                by_mut[key] = row
    out = []
    for key in sorted(by_mut, key=lambda k: (k == "WT", k)):
        row = by_mut[key]
        out.append(
            {
                "mutations": key,
                "sequence": row["sequence"],
                "n_mut": int(row["n_mut"]),
                "orig_dllr6b": row["dllr6b_additive"].strip(),
                "orig_dllr600m": row["dllr600m_joint"].strip(),
            }
        )
    return out


def load_scan(path: Path) -> dict[tuple[int, str], float]:
    table: dict[tuple[int, str], float] = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            table[(int(row["sequential_pos"]), row["mut_aa"])] = float(row["dllr"])
    if len(table) < 293 * 19:
        raise SystemExit(f"scan incomplete: {path} has {len(table)} rows")
    return table


def joint_dllr(scorer, wt: str, seq: str, muts: list[tuple[int, str, str]]) -> float:
    """ProteinGym multi-mutant ΔLLR: per position, logP(mut | mut background)
    − logP(wt | WT background), summed. (Independently written; same formula
    as 26_esm3_design.Esmc600JointScorer.joint_dllr.)"""
    positions = [p for p, _, _ in muts]
    lps_mut = scorer.log_probs_at_masked_positions(seq, positions)
    lps_wt = scorer.log_probs_at_masked_positions(wt, positions)
    total = 0.0
    for pos, wt_aa, mut_aa in muts:
        total += float(
            lps_mut[pos][scorer.aa_to_id[mut_aa]] - lps_wt[pos][scorer.aa_to_id[wt_aa]]
        )
    return total


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--device", default="cuda")
    p.add_argument("--candidates", default=str(CANDIDATES))
    p.add_argument("--skip-600m", action="store_true", help="table checks only (no GPU)")
    args = p.parse_args(argv)

    wt = load_kpc2()
    cand_path = Path(args.candidates)
    if not cand_path.exists():
        raise SystemExit(f"missing {cand_path}")
    candidates = [c for c in load_accepted(cand_path) if c["mutations"] != "WT"]
    print(f"[recheck] accepted candidates (non-WT): {len(candidates)}", flush=True)

    table6b = load_scan(Path(G3B_6B_SCAN))
    table600m = load_scan(Path(G3B_600M_SCAN))

    # sequence rebuild assertion + 6B additive recheck ----------------------
    rows6b = []
    for c in candidates:
        muts = parse_mut_string(c["mutations"])
        rebuilt = apply_muts(wt, muts)
        if rebuilt != c["sequence"]:
            raise SystemExit(
                f"{c['mutations']}: rebuilt sequence != candidates.csv sequence"
            )
        d6 = sum(table6b[(pos, mut_aa)] for pos, _w, mut_aa in muts)
        orig = c["orig_dllr6b"]
        delta = f"{d6 - float(orig):.6f}" if orig else ""
        rows6b.append(
            {
                "mutations": c["mutations"],
                "n_mut": c["n_mut"],
                "orig_dllr6b": orig,
                "recheck_dllr6b": f"{d6:.4f}",
                "delta": delta,
                "method": "exact_single" if c["n_mut"] == 1 else "additive_multi",
                "status": "ok" if orig else "orig_missing",
            }
        )
    out6b = OUT_DIR / "recheck_6b.csv"
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    with open(out6b, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows6b[0].keys()))
        w.writeheader()
        w.writerows(rows6b)
    d6_deltas = [abs(float(r["delta"])) for r in rows6b if r["delta"]]
    print(
        f"[6b] {out6b.name} n={len(rows6b)} compared={len(d6_deltas)} "
        f"max|delta|={max(d6_deltas) if d6_deltas else 'n/a'} "
        f"sha256={sha256_file(out6b)[:12]}",
        flush=True,
    )

    if args.skip_600m:
        return 0

    # esmc-600m joint recheck (CUDA) ----------------------------------------
    zs01 = _load_zs01()
    scorer = zs01.make_scorer("esmc-600m", device=args.device)

    rows600m = []
    for c in candidates:
        muts = parse_mut_string(c["mutations"])
        dj = joint_dllr(scorer, wt, c["sequence"], muts)
        orig = c["orig_dllr600m"]
        delta = f"{dj - float(orig):.6f}" if orig else ""
        scan_val = ""
        scan_delta = ""
        if c["n_mut"] == 1:
            pos, _w, mut_aa = muts[0]
            scan_val = f"{table600m[(pos, mut_aa)]:.4f}"
            scan_delta = f"{dj - table600m[(pos, mut_aa)]:.6f}"
        rows600m.append(
            {
                "mutations": c["mutations"],
                "n_mut": c["n_mut"],
                "orig_dllr600m": orig,
                "recheck_dllr600m": f"{dj:.4f}",
                "delta": delta,
                "scan600m_dllr": scan_val,
                "scan_delta": scan_delta,
                "status": "ok" if orig else "orig_missing",
            }
        )
    out6m = OUT_DIR / "recheck_600m_joint.csv"
    with open(out6m, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows600m[0].keys()))
        w.writeheader()
        w.writerows(rows600m)
    deltas = [abs(float(r["delta"])) for r in rows600m if r["delta"]]
    scan_deltas = [abs(float(r["scan_delta"])) for r in rows600m if r["scan_delta"]]
    print(
        f"[600m] {out6m.name} n={len(rows600m)} compared={len(deltas)} "
        f"max|delta_vs_orig|={max(deltas) if deltas else 'n/a'} "
        f"max|delta_vs_scan|={max(scan_deltas) if scan_deltas else 'n/a'} "
        f"sha256={sha256_file(out6m)[:12]}",
        flush=True,
    )
    for r in rows600m:
        print(
            f"  {r['mutations']:<18} orig={r['orig_dllr600m'] or 'n/a':>10} "
            f"recheck={r['recheck_dllr600m']:>10} delta={r['delta'] or 'n/a':>10} "
            f"scan={r['scan600m_dllr'] or '-':>10}",
            flush=True,
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
