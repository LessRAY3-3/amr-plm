#!/usr/bin/env python3
"""Stage-5 prep: ProSST-2048 scoring chain over ESMFold2 panel structures.

Chain: PDB (script 22 output) -> Foldseek structure tokens (3Di, ProSST
structure vocabulary) -> ProSST-2048 masked-LM scoring (per-position
log-likelihood / delta-LLR of mutant vs WT residue).

This task only prepares the chain; full-panel scoring is a later stage.
What works today:
  * dependency readiness check (``--check``): foldseek binary, ProSST-2048
    weight cache, structure inventory from ``--structures``.
What is intentionally NOT implemented yet (integration points, each raising
``NotImplementedError`` with the intended wiring):
  * ``pdb_to_structure_tokens`` - Foldseek ``createdb`` + ``structuretotype``
    (3Di strings) following the official ProSST tokenizer wiring; install
    foldseek on m3 with:
        ~/miniforge3/bin/conda install -n amr -c bioconda -c conda-forge foldseek -y
    (no Homebrew on m3; apt does not exist on macOS; do not compile locally)
  * ``score_variant`` - ProSSTForMaskedLM (trust_remote_code) forward passes
    and delta-LLR over mutated positions.

Weights: AI4Protein/ProSST-2048 (448M, public; correct repo is AI4Protein,
not WestlakeNLP) - download on a networked machine with
``HF_ENDPOINT=https://hf-mirror.com HF_HUB_DISABLE_XET=1`` and place in the
HF cache (m3 has no direct huggingface.co route).

Usage:
  python scripts/23_prosst_score.py --check
  python scripts/23_prosst_score.py --structures results/structures_kpc_panel \
      --summary results/structures_kpc_panel/summary.csv --limit 5
"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
STRUCTURES_DEFAULT = REPO / "results" / "structures_kpc_panel"
MODEL_ID = "AI4Protein/ProSST-2048"
FOLDSEEK_INSTALL_HINT = (
    "~/miniforge3/bin/conda install -n amr -c bioconda -c conda-forge foldseek -y"
)


def check_foldseek() -> str | None:
    return shutil.which("foldseek")


def check_prosst_cache() -> str | None:
    """Return the local ProSST-2048 snapshot dir if present in the HF cache."""
    try:
        from huggingface_hub import snapshot_download

        return snapshot_download(MODEL_ID, local_files_only=True)
    except Exception:  # noqa: BLE001 - readiness probe only
        return None


def list_pdb_variants(structures: Path) -> list[str]:
    return sorted(p.stem for p in structures.glob("*.pdb"))


def readiness(structures: Path) -> dict:
    foldseek = check_foldseek()
    prosst = check_prosst_cache()
    ready = {
        "foldseek": foldseek or "blocked:foldseek_missing",
        "foldseek_install": None if foldseek else FOLDSEEK_INSTALL_HINT,
        "prosst_2048": prosst or f"missing:{MODEL_ID}",
        "structures_n": len(list_pdb_variants(structures)),
        "structures_dir": str(structures),
    }
    ready["score_ready"] = bool(foldseek and prosst)
    return ready


def pdb_to_structure_tokens(pdb_path: Path, workdir: Path) -> list[int]:
    """Integration point: PDB -> Foldseek 3Di structure tokens (ProSST vocab).

    Intended wiring (official ProSST tokenizer):
      foldseek createdb <pdb> <db>
      foldseek structuretotype <db> <out> --format-output "ss"
    then map each residue's 3Di letter through the ProSST-2048 structure
    tokenizer vocabulary (2048 discrete tokens, shipped with the model
    repo). Raises until foldseek is installed and the tokenizer is wired.
    """
    raise NotImplementedError(
        "blocked:foldseek_missing - install foldseek first: " + FOLDSEEK_INSTALL_HINT
    )


def score_variant(structure_tokens: list[int], sequence: str, mut_pos: list[int]) -> dict:
    """Integration point: ProSST-2048 delta-LLR over mutated positions.

    Intended wiring: AutoModelForMaskedLM.from_pretrained(MODEL_ID,
    trust_remote_code=True); tokenize sequence + structure tokens; score
    WT vs mutant residue log-likelihood at each mut_pos; return per-position
    and mean delta-LLR.
    """
    raise NotImplementedError("ProSST scoring wired after foldseek tokens are available")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("--structures", type=Path, default=STRUCTURES_DEFAULT)
    parser.add_argument("--summary", type=Path, default=None, help="script-22 summary.csv")
    parser.add_argument("--model-id", default=MODEL_ID)
    parser.add_argument("--limit", type=int, default=None)
    parser.add_argument("--check", action="store_true", help="readiness report only")
    args = parser.parse_args(argv)

    report = readiness(args.structures)
    print(json.dumps(report, indent=2))
    if args.check:
        return 0 if report["score_ready"] else 2

    if report["foldseek"].startswith("blocked"):
        print(f"blocked:foldseek_missing (install: {FOLDSEEK_INSTALL_HINT})", file=sys.stderr)
        return 2
    if report["prosst_2048"].startswith("missing"):
        print(
            f"missing weights: {MODEL_ID} - download via "
            "HF_ENDPOINT=https://hf-mirror.com HF_HUB_DISABLE_XET=1",
            file=sys.stderr,
        )
        return 2

    variants = list_pdb_variants(args.structures)
    if args.limit is not None:
        variants = variants[: args.limit]
    for name in variants:
        tokens = pdb_to_structure_tokens(args.structures / f"{name}.pdb", args.structures)
        score_variant(tokens, sequence="", mut_pos=[])  # wiring point
    return 0


if __name__ == "__main__":
    sys.exit(main())
