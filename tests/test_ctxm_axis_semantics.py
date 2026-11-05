"""Regression: CTX-M presence-axis semantics via subprocess CLI."""
from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "experiments" / "ctxm_axis_semantics.py"
FIGURE_PRODUCT = "fig_ctxm_axis_semantics.png"
CORE_PRODUCTS = (
    "report.md",
    "axis_fits.csv",
    "block_decomposition.csv",
    "block_contributions.csv",
    "cells_annotated.csv",
    "leave_one_cell_out.csv",
    "lineage_group_breakdown.csv",
    "margin_bins.csv",
    "per_genome_annotated.csv",
    "provenance.json",
)


def _run(args, hashseed="0", timeout=300):
    env = dict(os.environ, PYTHONHASHSEED=hashseed)
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True,
        text=True,
        env=env,
        cwd=REPO,
        timeout=timeout,
        check=False,
    )


def _matplotlib_available():
    """True when the interpreter running this test can import matplotlib."""
    proc = subprocess.run(
        [sys.executable, "-c", "import matplotlib"],
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    return proc.returncode == 0


def test_self_check_passes_and_is_hash_seed_independent():
    assert SCRIPT.is_file(), f"missing {SCRIPT}"
    outs = {_run(["--self-check"], s).stdout.strip() for s in ("0", "424242")}
    assert len(outs) == 1, f"self-check output differs across hash seeds: {outs}"
    assert "SELF-CHECK OK" in outs.pop().splitlines()


def test_dry_run_writes_expected_product_set():
    proc = _run(["--dry-run"])
    assert proc.returncode == 0, proc.stderr
    line = proc.stdout.strip().splitlines()[-1]
    assert line.startswith("DRY-RUN OK verdict="), line
    match = re.search(r"\bproducts=(\d+)\b", line)
    assert match is not None, line
    n_products = int(match.group(1))
    assert n_products in (len(CORE_PRODUCTS), len(CORE_PRODUCTS) + 1), line
    out = Path(line.split("out=", 1)[1].strip())
    assert out.is_dir(), out
    all_files = sorted(p.name for p in out.iterdir() if p.is_file())
    written = sorted(n for n in all_files if not n.endswith(".sha256"))
    sidecars = sorted(n for n in all_files if n.endswith(".sha256"))
    assert len(written) == n_products, f"products={n_products} but {len(written)}: {written}"
    has_figure = FIGURE_PRODUCT in written
    assert has_figure == (n_products == len(CORE_PRODUCTS) + 1), written
    has_mpl = _matplotlib_available()
    assert has_figure == has_mpl, (
        f"figure={has_figure} but matplotlib available={has_mpl}: {written}"
    )
    expected = list(CORE_PRODUCTS) + ([FIGURE_PRODUCT] if has_figure else [])
    assert written == sorted(expected), written
    for name in expected:
        path = out / name
        assert path.is_file() and path.stat().st_size > 0, f"missing/empty {name}"
    assert sidecars == sorted(f"{n}.sha256" for n in written), sidecars