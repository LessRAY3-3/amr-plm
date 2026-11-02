"""Subprocess CLI tests for scripts/zs_10_struct_allele_scores.py (research D4).

Subprocess mode keeps this module free of importlib load sites, so
test_ci_hygiene's SCRIPTS_UNDER_TEST whitelist stays untouched (AGENTS rule 4:
producers run via subprocess CLI). Synthetic inputs only — no REPO-rooted
gitignored artifact is touched, so the suite is green on a fresh CI checkout.

Covers: help output, fail-closed preconditions (needed sidecar / row count
checked before any output is written), and the pure-logic helpers (Ambler
offset derivation from conserved motifs, criticality weights, DMS-transferred
scoring) via a subprocess import.
"""
from __future__ import annotations

import hashlib
import subprocess
import sys
from pathlib import Path

import pytest

pd = pytest.importorskip("pandas")
pytest.importorskip("numpy")

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "zs_10_struct_allele_scores.py"


def _run(argv):
    return subprocess.run(
        [sys.executable, str(SCRIPT), *[str(a) for a in argv]],
        capture_output=True, text=True, cwd=str(REPO))


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_help():
    rc = _run(["--help"])
    assert rc.returncode == 0, rc.stderr
    assert "Research-D4" in rc.stdout and "--needed" in rc.stdout


def test_missing_needed_sidecar_aborts(tmp_path):
    needed = tmp_path / "needed.csv"
    pd.DataFrame([{"allele": "A-1"}]).to_csv(needed, index=False)
    rc = _run(["--needed", needed, "--out-dir", tmp_path / "out"])
    assert rc.returncode != 0
    assert "sidecar" in (rc.stderr + rc.stdout)


def test_wrong_needed_row_count_aborts(tmp_path):
    needed = tmp_path / "needed.csv"
    pd.DataFrame([{"allele": "A-1"}]).to_csv(needed, index=False)
    needed.with_suffix(".csv.sha256").write_text(
        f"{_sha256(needed)}  {needed.name}\n")
    rc = _run(["--needed", needed, "--out-dir", tmp_path / "out"])
    assert rc.returncode != 0
    assert "needed rows" in (rc.stderr + rc.stdout)


def test_pure_helpers_via_import():
    code = (
        "import sys; sys.path.insert(0, 'scripts');"
        "import zs_10_struct_allele_scores as m;"
        # criticality: active-site halo (<=3 of any anchor) -> 2, omega -> 1,
        # everything else -> 0 (74 is within 3 of anchor 73 -> 2)
        "assert m.criticality_weight(70) == 2 and m.criticality_weight(73) == 2;"
        "assert m.criticality_weight(166) == 2 and m.criticality_weight(234) == 2;"
        "assert m.criticality_weight(74) == 2 and m.criticality_weight(100) == 0;"
        "assert m.criticality_weight(170) == 1 and m.criticality_weight(161) == 1;"
        "assert m.criticality_weight(180) == 0 and m.criticality_weight(160) == 0;"
        # synthetic precursor: SXXK@65, SDN@125, KTG@229 -> offset +5,
        # catalytic residues S65/S125/E161/K229 must check out
        "seq = ['A'] * 240;"
        "seq[64:68] = list('STFK'); seq[124:127] = list('SDN');"
        "seq[228:231] = list('KTG'); seq[160] = 'E';"
        "seq = ''.join(seq);"
        "info = m.derive_offset(seq, 'synthetic');"
        "assert info['offset'] == 5, info;"
        # scoring arms: ref_pos 65 -> Ambler 70 (DMS-covered, weight 2,
        # dist 0); ref_pos 200 -> Ambler 205 (uncovered, weight 0, dist 29)
        "subs = [{'ref_pos': 65, 'mut_pos': 65, 'wt': 'S', 'mut': 'A'},"
        "        {'ref_pos': 200, 'mut_pos': 200, 'wt': 'L', 'mut': 'P'}];"
        "dms = {(70, 'A'): [-2.0, -1.0]}; dms_wt = {70: 'S'};"
        "out = m.score_allele(subs, 5, dms, dms_wt);"
        "assert out['n_mut'] == 2 and out['n_dms_covered'] == 1;"
        "assert abs(out['dllr_ctxm14dms'] - (-1.5)) < 1e-12;"
        "assert abs(out['dllr_ambloop'] - 1.0) < 1e-12;"
        "assert abs(out['dllr_ambdist'] - (-14.5)) < 1e-12;"
        # no mutations -> all arms zero; uncovered DMS -> zero contribution
        "empty = m.score_allele([], 5, dms, dms_wt);"
        "assert empty['dllr_ambloop'] == 0.0 and empty['dllr_ambdist'] == 0.0;"
        "assert empty['dllr_ctxm14dms'] == 0.0;"
        "print('helpers OK')"
    )
    rc = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, cwd=str(REPO))
    assert rc.returncode == 0, rc.stderr
    assert "helpers OK" in rc.stdout
