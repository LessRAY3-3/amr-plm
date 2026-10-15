"""CI hygiene: test modules must not import heavy third-party deps at module level.

CI installs only ruff + pytest. A bare top-level ``import numpy`` (etc.) makes
collection fail with ModuleNotFoundError on CI while staying green locally.
The sanctioned pattern is module-level ``pytest.importorskip(...)``, which is
an Assign node, not an Import node — so an AST walk over module-level imports
catches violations precisely.
"""
from __future__ import annotations

import ast
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
TESTS = REPO / "tests"

BLOCKLIST = {"numpy", "pandas", "sklearn", "scipy", "torch", "xgboost", "matplotlib", "biopython", "Bio", "requests", "h5py", "transformers"}


def _top_level_imports(tree: ast.Module):
    for node in tree.body:
        if isinstance(node, ast.Import):
            for alias in node.names:
                yield alias.name.split(".")[0]
        elif isinstance(node, ast.ImportFrom) and node.module:
            yield node.module.split(".")[0]


def test_no_bare_module_level_heavy_imports():
    offenders = []
    for path in sorted(TESTS.glob("test_*.py")):
        if path.name == "test_ci_hygiene.py":
            continue
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for name in _top_level_imports(tree):
            if name in BLOCKLIST:
                offenders.append(f"{path.name}: import {name}")
    assert not offenders, (
        "bare module-level imports of heavy deps (CI installs only ruff+pytest); "
        f"use pytest.importorskip instead: {offenders}"
    )
