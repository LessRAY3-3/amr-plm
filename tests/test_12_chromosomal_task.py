"""Pure-logic tests for scripts/12_chromosomal_task.py (stdlib-only module).

Locks the 1-based codon slicing of the POINTX path: codon p of a CDS is
cds[(p-1)*3 : p*3], and the synthetic mutant swaps exactly that codon to CTG.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "12_chromosomal_task.py"


def _load_module():
    spec = importlib.util.spec_from_file_location("chromosomal_task_12", SCRIPT)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


ct = _load_module()

CDS = "AAACCCGGGTTT"  # codons: 1=AAA 2=CCC 3=GGG 4=TTT


def test_codon_slice_is_1_based():
    assert ct.codon_slice(CDS, 1)[0] == "AAA"
    assert ct.codon_slice(CDS, 2)[0] == "CCC"
    assert ct.codon_slice(CDS, 4)[0] == "TTT"  # last codon ends at len(cds)


def test_codon_slice_swaps_only_target_codon_to_ctg():
    codon, mut_cds = ct.codon_slice(CDS, 2)
    assert codon == "CCC"
    assert mut_cds == "AAACTGGGGTTT"
    assert len(mut_cds) == len(CDS)
    # mid-sequence 1-based position on a long CDS (the gyrA S83L regime)
    long_cds = "A" * ((83 - 1) * 3) + "TCC" + "GGG"  # codon 83 = TCC (Ser)
    codon, mut_cds = ct.codon_slice(long_cds, 83)
    assert codon == "TCC" and ct.translate_codon(codon) == "S"
    assert mut_cds == "A" * ((83 - 1) * 3) + "CTG" + "GGG"
