#!/usr/bin/env python3
"""G5 structure recheck: ESMFold2-fold design candidates + ProSST-2048 score.

Selected ESM3 design candidates (plus the KPC-2 WT baseline) are folded with
the ESMFold2 path of ``scripts/22_structures_kpc_panel.py`` (MPS bf16), then
scored with the ``scripts/23_prosst_score.py`` machinery (mutant sequence +
its own fold as context; zs_01 masked-marginal convention; WT baseline = 0).

All outputs land in ``results/prosst_design_check/`` so the stage-5 panel
(``results/prosst_kpc_panel/``, ``results/structures_kpc_panel/``) is not
touched: 22/23 bodies are NOT edited — their modules are imported and out/cache
paths are rebound at runtime (zs_03-style module-attribute rebinding).

Phases (two interpreters on m3):
  --phase fold    conda amr env          : ESMFold2 fold + summary + variants.fasta
  --phase score   .venv-prosst           : ProSST-2048 scoring -> scores.csv

Usage:
  python scripts/27_design_check_prosst.py --phase fold  --muts S181T,W164Y,D175K
  python scripts/27_design_check_prosst.py --phase score
  # erratum re-score on the tied LM head (m3; keeps the pre-fix scores.csv intact):
  #   .venv-prosst/bin/python scripts/27_design_check_prosst.py --phase score \
  #     --out-suffix _tied --legacy-token-cache \
  #     --supersedes results/prosst_design_check/scores.csv

--muts is a comma-separated list of constructs; one construct may carry several
substitutions joined with ';' and is folded as a single multi-mutant (e.g.
"S181T;W164Y"). Two substitutions at the same position inside one construct are
rejected as a position conflict.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import os
import re
import sys
from pathlib import Path

REPO = Path(os.environ.get("AMR_PLM_ROOT", Path(__file__).resolve().parents[1]))
FASTA = REPO / "data" / "processed" / "allele_seqs.fa"
SCRIPT22 = REPO / "scripts" / "22_structures_kpc_panel.py"
SCRIPT23 = REPO / "scripts" / "23_prosst_score.py"
OUT_BASE = REPO / "results" / "prosst_design_check"
STRUCTURES = OUT_BASE / "structures"
MODEL_ID = "biohub/ESMFold2"

WT_NAME = "KPC-2"
WT_EXPECTED = {69: "S", 72: "K", 129: "S", 130: "D", 131: "N", 165: "E", 178: "D", 233: "K"}
MUT_RE = re.compile(r"^([ACDEFGHIKLMNPQRSTVWY])([0-9]+)([ACDEFGHIKLMNPQRSTVWY])$")


def load_kpc2(path: Path = FASTA) -> str:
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


def apply_mut(wt: str, token: str) -> tuple[str, int]:
    """Apply one construct token to WT; return (sequence, n_substitutions).

    A token may join several substitutions with ';' (e.g. ``S181T;W164Y``), each
    applied to the WT background. Two substitutions at the same position inside
    one token are a conflict and are rejected; every substitution must match the
    WT residue at its position.
    """
    subs = [t.strip() for t in token.split(";") if t.strip()]
    if not subs:
        raise SystemExit(f"empty mutation token {token!r}")
    chars = list(wt)
    seen: dict[int, str] = {}
    for sub in subs:
        m = MUT_RE.match(sub)
        if m is None:
            raise SystemExit(f"bad mutation token {sub!r} in {token!r}")
        wt_aa, pos, mut_aa = m.group(1), int(m.group(2)), m.group(3)
        if wt[pos - 1] != wt_aa:
            raise SystemExit(f"WT has {wt[pos-1]!r} at {pos}, token claims {wt_aa!r}")
        if pos in seen:
            raise SystemExit(
                f"position conflict in token {token!r}: position {pos} already "
                f"mutated by {seen[pos]}"
            )
        seen[pos] = sub
        chars[pos - 1] = mut_aa
    return "".join(chars), len(subs)


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise SystemExit(f"cannot load {path}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod  # py3.12 dataclasses resolve cls.__module__ via sys.modules
    spec.loader.exec_module(mod)
    return mod


def phase_fold(mut_tokens: list[str]) -> int:
    wt = load_kpc2()
    mod = _load_module("sp22_structures", SCRIPT22)

    constructs: list[tuple[str, str, int]] = [(WT_NAME, wt, 0)]
    for token in mut_tokens:
        seq, n = apply_mut(wt, token)
        constructs.append((token, seq, n))

    variants = [
        mod.Variant(name=name, sequence=seq, n_variants=n, status="pending")
        for name, seq, n in constructs
    ]
    STRUCTURES.mkdir(parents=True, exist_ok=True)
    mod.fold_variants(variants, STRUCTURES, MODEL_ID)
    mod.write_summary(variants, STRUCTURES / "summary.csv")

    with open(STRUCTURES / "variants.fasta", "w", encoding="utf-8") as fh:
        for name, seq, n in constructs:
            fh.write(f">{name} n_variants={n} recheck=design_check\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i : i + 60] + "\n")

    for v in variants:
        print(f"[fold-summary] {v.name} status={v.status} {v.reason}", flush=True)
    return 0 if all(v.status == "ok" for v in variants) else 1


def phase_score(out_suffix: str = "", legacy_token_cache: bool = False,
                allow_overwrite: bool = False,
                supersedes: "Path | None" = None) -> int:
    mod = _load_module("sp23_prosst", SCRIPT23)
    cache_dir = OUT_BASE / "structure_tokens"
    # zs_03-style rebinding: keep the panel cache/out dirs untouched.
    mod.CACHE_DIR = cache_dir
    mod.OUT_DIR = OUT_BASE
    summary = STRUCTURES / "summary.csv"
    report = mod.readiness(STRUCTURES)
    print(report, flush=True)
    if not report["score_ready"]:
        print("blocked: ProSST weights/code missing", file=sys.stderr)
        return 2
    OUT_BASE.mkdir(parents=True, exist_ok=True)
    cache_dir.mkdir(parents=True, exist_ok=True)
    scorer = mod.ProSSTScorer(device="mps", dtype="float32")
    # erratum 2026-11-02: run_panel no longer replaces an existing artifact, so
    # a re-score needs --out-suffix (and --legacy-token-cache when the design
    # structures were quantized before the token cache pinned pdb_sha256).
    out = mod.run_panel(
        scorer, STRUCTURES, summary, suffix=out_suffix,
        allow_legacy_cache=legacy_token_cache, allow_overwrite=allow_overwrite,
        superseded=supersedes,
        extra_provenance={"flow": "design_check",
                          "note": "script 27 design-check panel (27 loads 23 in-process)"},
    )
    print(f"[score] wrote {out}", flush=True)

    with open(out, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            print(
                f"  {row['variant']:<12} prosst_score={row['prosst_score'] or 'n/a':>12} "
                f"status={row['status']}",
                flush=True,
            )
    return 0


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    p.add_argument("--phase", required=True, choices=["fold", "score"])
    p.add_argument(
        "--muts", default="S181T,W164Y,D175K",
        help='comma-separated constructs; ";" joins substitutions within one '
             "multi-mutant construct (position conflicts rejected)",
    )
    p.add_argument("--out-suffix", default="",
                   help="append to the panel output names (scores{S}.csv) so an "
                        "existing artifact is never replaced")
    p.add_argument("--legacy-token-cache", action="store_true",
                   help="accept structure-token entries quantized before the "
                        "cache pinned pdb_sha256")
    p.add_argument("--allow-overwrite", action="store_true",
                   help="permit replacing an existing output")
    p.add_argument("--supersedes", type=Path, default=None,
                   help="pre-fix artifact to record (sha256) in the provenance")
    args = p.parse_args(argv)
    tokens = [t.strip() for t in args.muts.split(",") if t.strip()]
    if args.phase == "fold":
        return phase_fold(tokens)
    return phase_score(
        out_suffix=args.out_suffix,
        legacy_token_cache=args.legacy_token_cache,
        allow_overwrite=args.allow_overwrite,
        supersedes=args.supersedes,
    )


if __name__ == "__main__":
    sys.exit(main())
