"""Pure-logic tests for scripts/11_ctxm14_dms.py fitness-sheet parsing.

Locks the site-header parsing of parse_fitness: a header cell counts as a site
only when it is letter+digits ("S83"), plain text like "Mut AA" is ignored,
site columns must agree across the three condition sections, and each site's 20
aa label rows sit one column left of its header cell.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

pd = pytest.importorskip("pandas")

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "11_ctxm14_dms.py"


def _load_module():
    spec = importlib.util.spec_from_file_location("ctxm14_dms_11", SCRIPT)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


m11 = _load_module()


def _fitness_frame(section_sites):
    """section_sites: per SECTIONS entry, a list of (header_col, site) cells.

    Sheet layout matches parse_fitness: header rows at the SECTIONS offsets,
    20 aa label rows two rows below each header, labels one column left of the
    site cell, up to 3 replicate columns right of it (rep 3 left missing).
    """
    grid = [[None] * 8 for _ in range(68)]
    for (hdr_row, _cond, _cnt, _sel), sites in zip(m11.SECTIONS, section_sites):
        grid[hdr_row][0] = "Mut AA"  # non-site header text must be ignored
        for header_col, site in sites:
            grid[hdr_row][header_col] = site
            for i, aa in enumerate(m11.AA20):
                row = hdr_row + 2 + i
                grid[row][header_col - 1] = aa
                grid[row][header_col] = 1.0 + i * 0.1      # rep 1
                grid[row][header_col + 1] = 2.0 + i * 0.1  # rep 2
    return pd.DataFrame(grid)


def test_parse_fitness_site_headers():
    frame = _fitness_frame([[(1, "S83"), (5, "D87")]] * 3)
    rows, positions = m11.parse_fitness(frame)
    assert positions == [(1, "S83"), (5, "D87")]  # "Mut AA" is not a site header
    assert len(rows) == 2 * 20 * 3  # sites x aa x conditions
    assert {r["position"] for r in rows} == {83, 87}
    assert {r["wildtype"] for r in rows} == {"S", "D"}
    first = rows[0]
    assert first["mutant"] == "A" and first["condition"] == "ampicillin"
    assert first["n_reps"] == 2 and first["fitness_rep3"] == ""
    assert first["fitness_rep1"] == 1.0 and first["fitness_rep2"] == 2.0
    assert first["relative_fitness"] == 1.5  # mean of the 2 present reps


def test_parse_fitness_position_header_mismatch_raises():
    frame = _fitness_frame([
        [(1, "S83"), (5, "D87")],
        [(1, "S83")],  # the D87 column vanished in the cefotaxime section
        [(1, "S83"), (5, "D87")],
    ])
    with pytest.raises(SystemExit, match="position headers differ"):
        m11.parse_fitness(frame)
