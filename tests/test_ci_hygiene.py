"""CI hygiene: test modules must not import heavy third-party deps at module level.

CI installs only ruff + pytest. A bare top-level ``import numpy`` (etc.) makes
collection fail with ModuleNotFoundError on CI while staying green locally.
The sanctioned pattern is module-level ``pytest.importorskip(...)``, which is
an Assign node, not an Import node — so an AST walk over module-level imports
catches violations precisely.

The walk is recursive through try/if wrappers (a guarded import still executes
at collection time) and skips ``if TYPE_CHECKING:`` blocks (typing-only; the
sanctioned lazy idiom of scripts/zs_01_masked_marginal.py). Scope covers every
tests/ test module and conftest.py.

AGENTS rule 4 companion check: a script that tests load via importlib brings
its top-level imports into the test session, so test-loaded scripts must keep
heavy runtime stacks lazy (_load_torch idiom). Only the whitelisted set below
is scanned for now — CLI-only scripts (e.g. 09_bldb_scrape.py's requests) and
test-loaded scripts whose tests importorskip the dep first
(e.g. 08_ambler_map.py's Bio/requests) stay out of scope.
"""
from __future__ import annotations

import ast
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
TESTS = REPO / "tests"
SCRIPTS = REPO / "scripts"

BLOCKLIST = {"numpy", "pandas", "sklearn", "scipy", "torch", "xgboost", "matplotlib", "biopython", "Bio", "requests", "h5py", "transformers"}

# Heavy runtime stacks (AGENTS rule 4) that must never be top-level in a script
# the tests importlib-load: that import runs at collection and breaks .venv-ci.
SCRIPT_BLOCKLIST = {"torch", "Bio", "requests", "transformers", "h5py"}

# Whitelist of scripts loaded via importlib by tests (rule-4 scan scope).
# Excluded on purpose: 08_ambler_map.py (test_08 importorskips Bio/requests
# before loading — the sanctioned CLI + test-side fallback pattern).
SCRIPTS_UNDER_TEST = {
    "11_ctxm14_dms.py",
    "12_chromosomal_task.py",
    "14_build_labels.py",
    "15_make_splits.py",
    "16_kmer_baseline.py",
    "17b_embed_alleles.py",
    "18_fetch_mlst.py",
    "19_clone_qc.py",
    "20_embed_baseline.py",
    "21_boltz_kpc_case.py",
    "22_structures_kpc_panel.py",
    "23_prosst_score.py",
    "24_ft_paired_delta.py",
    "25_sae.py",
    "30_triage_recipe.py",
    "embed_01_extract_esmc600m.py",
    "embed_02_genome_pool.py",
    "ft_01_lora_esmc600m.py",
    "ft_02_fullft_esmc300m.py",
    "ft_03_multitask_ordinal.py",
    "zs_01_masked_marginal.py",
    "zs_02_g3_stats.py",
}


def _is_type_checking(test: ast.expr) -> bool:
    if isinstance(test, ast.Name):
        return test.id == "TYPE_CHECKING"
    return isinstance(test, ast.Attribute) and test.attr == "TYPE_CHECKING"


def _module_level_imports(tree: ast.Module):
    """Module-level import roots, descending into try/if/loop wrappers.

    Imports under ``if TYPE_CHECKING:`` are typing-only and skipped.
    """
    def walk(nodes):
        for node in nodes:
            if isinstance(node, ast.Import):
                for alias in node.names:
                    yield alias.name.split(".")[0]
            elif isinstance(node, ast.ImportFrom) and node.module:
                yield node.module.split(".")[0]
            elif isinstance(node, ast.If) and _is_type_checking(node.test):
                continue
            elif isinstance(node, (ast.If, ast.Try, ast.For, ast.While,
                                   ast.With, ast.AsyncWith)):
                yield from walk(node.body)
                yield from walk(node.orelse)
                if isinstance(node, ast.Try):
                    for handler in node.handlers:
                        yield from walk(handler.body)
                    yield from walk(node.finalbody)

    return walk(tree.body)


def _scanned_test_files():
    return sorted(
        p for p in TESTS.rglob("*.py")
        if p.name.startswith("test_") or p.name == "conftest.py"
    )


def test_no_bare_module_level_heavy_imports():
    offenders = []
    for path in _scanned_test_files():
        if path.name == "test_ci_hygiene.py":
            continue
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for name in _module_level_imports(tree):
            if name in BLOCKLIST:
                offenders.append(f"{path.name}: import {name}")
    assert not offenders, (
        "bare module-level imports of heavy deps (CI installs only ruff+pytest); "
        f"use pytest.importorskip instead: {offenders}"
    )


def test_test_loaded_scripts_keep_heavy_imports_lazy():
    """AGENTS rule 4: importlib-loaded scripts must lazy-load heavy stacks."""
    offenders = []
    for name in sorted(SCRIPTS_UNDER_TEST):
        path = SCRIPTS / name
        assert path.is_file(), f"whitelist entry missing: scripts/{name}"
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for mod in _module_level_imports(tree):
            if mod in SCRIPT_BLOCKLIST:
                offenders.append(f"scripts/{name}: import {mod}")
    assert not offenders, (
        "scripts loaded by tests must keep heavy deps lazy (AGENTS rule 4; "
        f"see scripts/zs_01_masked_marginal.py _load_torch idiom): {offenders}"
    )


def test_script_whitelist_entries_are_loaded_by_tests():
    """Every whitelist entry must actually be referenced by a test module, so
    the rule-4 scope cannot drift into fiction."""
    texts = "\n".join(
        p.read_text(encoding="utf-8") for p in sorted(TESTS.glob("test_*.py"))
    )
    missing = [
        name for name in sorted(SCRIPTS_UNDER_TEST)
        if name.removesuffix(".py") not in texts
    ]
    assert not missing, f"whitelist entries not loaded by any test: {missing}"
