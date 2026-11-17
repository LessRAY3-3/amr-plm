"""CI hygiene: test modules must not import heavy third-party deps at module level.

CI installs only the pinned light set (see .github/workflows/ci.yml — still no
torch). A bare top-level ``import numpy`` (etc.) makes collection fail with
ModuleNotFoundError on CI while staying green locally. The sanctioned pattern is
module-level ``pytest.importorskip(...)``, which is an Assign node, not an
Import node — so an AST walk over module-level imports catches violations
precisely.

The walk is recursive through try/if wrappers (a guarded import still executes
at collection time) and skips ``if TYPE_CHECKING:`` blocks (typing-only; the
sanctioned lazy idiom of scripts/zs_01_masked_marginal.py). Scope covers every
tests/ test module and conftest.py.

Three contracts live here:

1. (AGENTS rule 3) test modules: no bare module-level heavy imports.
2. (AGENTS rule 4) every file the tests importlib-load must be listed in
   SCRIPTS_UNDER_TEST and keep heavy runtime stacks lazy. The load set is
   extracted from the actual ``spec_from_file_location`` call sites of tests/
   (both directions checked), NOT from string greps — the parser covers every
   loading idiom in use (see ``_importlib_load_report``) and any future idiom it
   cannot resolve is a loud failure, so nothing silently drops out of scope.
   ``08_ambler_map.py`` is the single documented exemption: its test
   importorskips Bio+requests before loading (CLI + test-side fallback).
3. (AGENTS rule 6) test code that touches gitignored repo artifacts through
   default repo-relative paths must be inventoried in RULE6_ARTIFACT_LOADS and
   carry an artifact skip guard — the exists-probe idiom
   (``if not path.exists(): pytest.skip``) or the behavioral CLI-probe idiom
   (skip when the producer reports missing inputs); both are verified
   structurally (AST), never by line text. A fresh CI checkout must skip, not
   error. A structural scan for REPO-rooted gitignored paths keeps the
   inventory in sync — new unlisted touches fail, no repo-wide text matching.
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

# Whitelist of scripts loaded via importlib by tests (rule-4 scan scope),
# keyed by filename under scripts/. Maintained in both directions against the
# real load sites: every entry must be loaded by some test, and every loaded
# file must be an entry (modulo SCRIPT_LOAD_EXEMPT).
SCRIPTS_UNDER_TEST = {
    "check_committed_source.py",
    "04_download_assemblies.py",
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
    "27_kmer_recon_baseline.py",
    "29_zs_library_tost.py",
    "29b_rules_baseline.py",
    "30_triage_recipe.py",
    "embed_01_extract_esmc600m.py",
    "embed_02_bla_ablation_matrix.py",
    "embed_02_genome_pool.py",
    "ft_01_lora_esmc600m.py",
    "ft_02_fullft_esmc300m.py",
    "ft_03_multitask_ordinal.py",
    "zs_01_masked_marginal.py",
    "zs_02_g3_stats.py",
    "zs_02b_wtlr_delta_ci.py",
}

# The ONLY sanctioned exemption from SCRIPTS_UNDER_TEST / the rule-4 lazy scan:
# 08_ambler_map.py imports Bio/requests at module level and its test
# importorskips both before importlib-loading it (AGENTS rule 4 last line:
# CLI-only scripts with test-side importorskip fallback). Do not grow this set
# without an AGENTS rule-4 amendment — the reverse check asserts it is exactly
# {08_ambler_map.py}. Importlib loads outside scripts/ (e.g. experiments/) are
# rejected by the reverse check until a whitelist area is added for them; the
# Batch F producers deliberately run via subprocess CLI to stay out of scope.
SCRIPT_LOAD_EXEMPT = {"08_ambler_map.py"}

# Directory roots gitignored by .gitignore (artifact trees absent from a fresh
# CI checkout). Used by the rule-6 contract below.
GITIGNORED_ROOTS = (
    "results", "data/raw", "third_party", "models", "logs", "checkpoints", "release",
)

# AGENTS rule 6 inventory: tests that load gitignored repo artifacts through
# default repo-relative paths. Each entry MUST keep its artifact skip guard
# (exists-probe or behavioral CLI-probe idiom — both verified structurally, AST
# only, no same-line text matching) so a fresh CI checkout skips instead of
# erroring. The discovery check requires every test function touching a
# REPO-rooted gitignored path to be inventoried here (or in
# RULE6_SAFE_WITHOUT_GUARD) and every entry without a "via" marker to still be
# discoverable. "via" documents how the artifacts reach the test when no
# REPO-rooted expression exists in the test body (e.g. "cli-defaults": the
# producers' own default paths); those entries still owe a skip guard.
RULE6_ARTIFACT_LOADS = {
    ("test_label_saturation_audit.py", "test_real_artifacts_present"): {
        "artifacts": [
            "results/label_saturation_audit/report.md",
            "results/label_saturation_audit/cell_label_stats.csv",
            "results/label_saturation_audit/expressible_subset.csv",
        ],
        "regen": "experiments/label_saturation_audit.py",
    },
    ("test_30_triage_recipe.py", "test_end_to_end_real_artifacts_50_genomes"): {
        "artifacts": [
            "results/fusion_features/allele_dllr_600m.csv",
            "results/embeddings/esmc600m_allele.npz",
        ],
        "regen": "scripts/fusion_01_allele_dllr.py score + scripts/embed_01_extract_esmc600m.py",
    },
    ("test_analysis_reproduction.py", "test_real_cross_split_reproduction"): {
        "artifacts": [
            "results/embed_baseline/paired_delta_vs_presence_family.csv",
            "results/embed_baseline/paired_delta_vs_presence_time.csv",
            "results/embed_baseline/family_mechanism_cells.csv",
            "results/embed_baseline/paired_delta_vs_presence_family.json",
            "results/embed_baseline/paired_delta_vs_presence_time.json",
            "results/embed_baseline/cross_split_unified.csv",
        ],
        "regen": "experiments/rebuild_cross_split_unified.py",
        "via": "cli-defaults",  # artifacts reach the test as CLI default paths
    },
    ("test_analysis_reproduction.py", "test_real_seed_stability_state"): {
        "artifacts": [
            "results/embed_baseline/paired_delta_vs_presence_family.csv",
            "results/embed_baseline/paired_delta_vs_presence_family_seed8.csv",
            "results/embed_baseline/paired_delta_vs_presence_family.json",
            "results/embed_baseline/paired_delta_vs_presence_family_seed8.json",
        ],
        "regen": "experiments/rebuild_seed_stability.py",
        "via": "cli-defaults",
    },
    ("test_embed_alleles.py", "test_real_inputs_if_present"): {
        "artifacts": ["data/raw/bldb_cache_fasta"],
        "regen": "scripts/08_ambler_map.py (BLDB scrape cache)",
    },
    ("test_embed_baseline.py", "test_presence_metrics_header_if_present"): {
        "artifacts": ["results/kmer_baseline/metrics.csv"],
        "regen": "scripts/16_kmer_baseline.py",
    },
    ("test_prosst_score.py", "test_quantizer_smoke_wt_pdb"): {
        "artifacts": ["results/structures_kpc_panel/KPC-2.pdb"],
        "regen": "scripts/22_structures_kpc_panel.py",
    },
    ("test_29_zs_library_tost.py", "test_real_v2_artifact_scope_run_if_present"): {
        "artifacts": [
            "results/zero_shot_full_pgym/summary_full_v2.csv",
            "results/zero_shot_full_pgym/library_tie_tost.csv",
        ],
        "regen": ("experiments/zs05_summary_full_producer.py --allow-numeric-drift "
                  "--write-v2 then scripts/29_zs_library_tost.py"),
        "via": "cli-defaults",
    },
    ("test_unified_crosscheck.py", "out"): {
        "artifacts": ["results/unified_crosscheck"],
        "regen": "experiments/unified_crosscheck.py",
    },
    ("test_ctxm_composition_decomposition.py", "test_products_consistent"): {
        "artifacts": ["results/ctxm_composition_decomposition"],
        "regen": "experiments/ctxm_composition_decomposition.py",
    },
    ("test_within_group_dose_law.py", "test_artifacts"): {
        "artifacts": ["results/within_group_dose_law"],
        "regen": "experiments/within_group_dose_law.py",
    },
    ("test_within_group_dose_law_v2.py", "test_real_artifacts_present"): {
        "artifacts": ["results/within_group_dose_law_v2"],
        "regen": "experiments/within_group_dose_law_v2.py",
    },
    ("test_bla_denovo_census.py", "test_real_artifacts_present"): {
        "artifacts": ["results/bla_site_novelty_de_novo/census"],
        "regen": "experiments/bla_denovo_census.py",
    },
    ("test_g4_tier1_formal_figure.py", "test_published_tables_still_hold_the_documented_tallies"): {
        "artifacts": ["results/g4_tier1_formal_statistics_20261115"],
        "regen": "experiments/g4_tier1_formal_statistics.py --out results/g4_tier1_formal_statistics_20261115",
    },
}

# Touches a REPO-rooted gitignored path but cannot crash when the artifact is
# absent (read-side glob / presence probes only), so no skip guard is required.
RULE6_SAFE_WITHOUT_GUARD = {
    ("test_ft_paired_delta.py", "test_families_pattern_is_relative_repo_glob"):
        "REPO.glob cross-check reads only what exists; empty results/ yields zero hits",
}


# ---------------------------------------------------------------------------
# AST helpers: imports and scanning scope
# ---------------------------------------------------------------------------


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


# ---------------------------------------------------------------------------
# importlib load scanner (rule 4 whitelist, both directions)
# ---------------------------------------------------------------------------


def _call_dotted_name(node: ast.Call) -> str:
    parts = []
    func = node.func
    while isinstance(func, ast.Attribute):
        parts.append(func.attr)
        func = func.value
    if isinstance(func, ast.Name):
        parts.append(func.id)
    return ".".join(reversed(parts))


def _parent_map(tree: ast.AST) -> dict:
    parents = {}
    for node in ast.walk(tree):
        for child in ast.iter_child_nodes(node):
            parents[child] = node
    return parents


def _enclosing_function(node: ast.AST, parents: dict):
    cur = node
    while cur is not None:
        cur = parents.get(cur)
        if isinstance(cur, (ast.FunctionDef, ast.AsyncFunctionDef)):
            return cur
    return None


def _assigned_values(tree: ast.AST) -> dict[str, list[ast.expr]]:
    """Name -> every assigned value, all scopes (over-approximate on purpose).

    The scanner must not depend on one variable-naming convention: tests name
    their script paths SCRIPT / SCRIPTS+filename / local ``path`` / inline
    expressions, so name resolution goes through this table instead of matching
    a single variable name.
    """
    out: dict[str, list[ast.expr]] = {}
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign):
            targets, value = node.targets, node.value
        elif isinstance(node, ast.AnnAssign) and node.value is not None:
            targets, value = [node.target], node.value
        else:
            continue
        for target in targets:
            names = target.elts if isinstance(target, (ast.Tuple, ast.List)) else [target]
            for name in names:
                if isinstance(name, ast.Name):
                    out.setdefault(name.id, []).append(value)
    return out


def _top_level_assigns(tree: ast.Module) -> dict[str, list[ast.expr]]:
    out: dict[str, list[ast.expr]] = {}
    for node in tree.body:
        if isinstance(node, ast.Assign):
            targets, value = node.targets, node.value
        elif isinstance(node, ast.AnnAssign) and node.value is not None:
            targets, value = [node.target], node.value
        else:
            continue
        for target in targets:
            names = target.elts if isinstance(target, (ast.Tuple, ast.List)) else [target]
            for name in names:
                if isinstance(name, ast.Name):
                    out.setdefault(name.id, []).append(value)
    return out


def _script_ref(raw: str):
    """(area, filename) for a load path or stem; bare names are scripts/.

    'experiments/rebuild_seed_stability.py' -> ('experiments', ...);
    '18_fetch_mlst.py' or stem '18_fetch_mlst' -> ('scripts', '18_fetch_mlst.py').
    """
    p = Path(raw)
    name = p.name
    if not name.endswith(".py"):
        name += ".py"
    area = p.parent.as_posix()
    return ("scripts" if area in ("", ".") else area), name


def _joined_path_raw(node: ast.expr, assigns: dict, depth: int = 0):
    """Join a ``/`` chain of constant segments (REPO root = '') into one raw
    path string; None when the chain is not statically joinable (e.g. loader
    parameters, which need call-site resolution instead)."""
    if depth > 30:
        return None
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
        left = _joined_path_raw(node.left, assigns, depth + 1)
        right = _joined_path_raw(node.right, assigns, depth + 1)
        if left is None or right is None:
            return None
        return f"{left}/{right}" if left else right
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return node.value
    if isinstance(node, ast.Name):
        if node.id == "REPO":
            return ""
        return _path_segment_str(node, assigns, depth + 1)
    return None


def _resolve_path(node: ast.expr, assigns: dict, depth: int = 0):
    """(load refs, dynamic?, referenced names) of a load-path expression.

    Handles the idioms actually used in tests/: plain filename constants,
    ``REPO / "scripts" / "x.py"`` and ``REPO / "experiments/x.py"`` chains
    (joined first so the directory survives), names bound to such chains
    (whatever they are called), ``SCRIPTS / filename`` helper parameters, and
    ``SCRIPTS / f"{stem}.py"`` f-strings.
    """
    if depth > 30:
        return set(), True, set()
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        names = {_script_ref(node.value)} if node.value.endswith(".py") else set()
        return names, False, set()
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
        joined = _joined_path_raw(node, assigns)
        if joined is not None and joined.endswith(".py"):
            refs = {n.id for n in ast.walk(node) if isinstance(n, ast.Name)}
            return {_script_ref(joined)}, False, refs
        left = _resolve_path(node.left, assigns, depth + 1)
        right = _resolve_path(node.right, assigns, depth + 1)
        return left[0] | right[0], left[1] or right[1], left[2] | right[2]
    if isinstance(node, ast.Name):
        names, dyn, refs = set(), False, {node.id}
        for value in assigns.get(node.id, []):
            got = _resolve_path(value, assigns, depth + 1)
            names |= got[0]
            dyn = dyn or got[1]
            refs |= got[2]
        return names, dyn, refs
    if isinstance(node, ast.JoinedStr):
        refs = set()
        for value in node.values:
            if isinstance(value, ast.FormattedValue):
                refs |= {n.id for n in ast.walk(value.value) if isinstance(n, ast.Name)}
        return set(), True, refs
    # Unknown expression: keep referenced names and require call-site resolution.
    return set(), True, {n.id for n in ast.walk(node) if isinstance(n, ast.Name)}


def _parametrize_names(func: ast.FunctionDef, param: str, assigns: dict, parents: dict):
    """Script names bound to ``param`` via @pytest.mark.parametrize decorators."""
    names: set[str] = set()
    problems: set[str] = set()
    for dec in func.decorator_list:
        if not isinstance(dec, ast.Call):
            continue
        if not _call_dotted_name(dec).endswith("parametrize") or len(dec.args) < 2:
            continue
        names_arg, values_arg = dec.args[0], dec.args[1]
        if isinstance(names_arg, ast.Constant) and isinstance(names_arg.value, str):
            bound = [names_arg.value]
        elif isinstance(names_arg, (ast.Tuple, ast.List)):
            bound = [e.value for e in names_arg.elts
                     if isinstance(e, ast.Constant) and isinstance(e.value, str)]
        else:
            continue
        if param not in bound:
            continue
        idx = bound.index(param)
        for value in _iter_value_nodes(values_arg, assigns):
            if isinstance(value, ast.Constant) and isinstance(value.value, str):
                if len(bound) == 1:
                    names.add(_script_ref(value.value))
            elif isinstance(value, (ast.Tuple, ast.List)) and idx < len(value.elts):
                got = _bind_arg_names(value.elts[idx], func, assigns, parents, 0)
                names |= got[0]
                problems |= got[2]
                if got[1]:
                    problems.add(f"{func.name}({param}): dynamic parametrize value")
            else:
                problems.add(f"{func.name}({param}): unparseable parametrize values")
    return names, problems


def _iter_value_nodes(node: ast.expr, assigns: dict):
    if isinstance(node, ast.Name):
        for value in assigns.get(node.id, []):
            yield from _iter_value_nodes(value, assigns)
    else:
        yield node


def _bind_arg_names(node: ast.expr, enclosing, assigns: dict, parents: dict,
                    depth: int = 0):
    """(script names, dynamic params of ``enclosing``, problems) for a loader arg.

    ``dynamic params`` means the value is only known at the enclosing function's
    own call sites — a forwarded parameter or a stem f-string such as
    ``f"{name}.py"`` inside a wrapper loader — so the caller hops one level up
    (test_statistical_guards.py's ``_ft_module`` idiom).
    """
    if depth > 30:
        return set(), set(), {"loader arg recursion too deep"}
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return {_script_ref(node.value)}, set(), set()
    if isinstance(node, (ast.Tuple, ast.List)):
        names: set[str] = set()
        dyn: set[str] = set()
        problems: set[str] = set()
        for el in node.elts:
            got = _bind_arg_names(el, enclosing, assigns, parents, depth + 1)
            names |= got[0]
            dyn |= got[1]
            problems |= got[2]
        return names, dyn, problems
    if isinstance(node, ast.JoinedStr):
        params = {a.arg for a in enclosing.args.args} if enclosing else set()
        refs: set[str] = set()
        for value in node.values:
            if isinstance(value, ast.FormattedValue):
                refs |= {n.id for n in ast.walk(value.value) if isinstance(n, ast.Name)}
        dyn = refs & params
        if dyn:
            return set(), dyn, set()
        return set(), set(), {"f-string loader arg without resolvable params "
                              "(extend the scanner for this idiom)"}
    if isinstance(node, ast.Name):
        names: set[str] = set()
        problems: set[str] = set()
        params = {a.arg for a in enclosing.args.args} if enclosing else set()
        if node.id in params:
            got = _parametrize_names(enclosing, node.id, assigns, parents)
            names |= got[0]
            problems |= got[1]
            if names or problems:
                return names, set(), problems
            return set(), {node.id}, set()  # forwarded param: hop to call sites
        dyn = set()
        for value in assigns.get(node.id, []):
            got = _bind_arg_names(value, enclosing, assigns, parents, depth + 1)
            names |= got[0]
            dyn |= got[1]
            problems |= got[2]
        if not names and not dyn and not problems:
            problems.add(f"unresolvable load argument {node.id!r} "
                         "(extend the scanner for this idiom)")
        return names, dyn, problems
    return set(), set(), {f"unresolvable load argument ({type(node).__name__}) "
                          "(extend the scanner for this idiom)"}


def _resolve_loader(func: ast.FunctionDef, path_params: set[str], tree: ast.AST,
                    assigns: dict, parents: dict, loaded: set[str],
                    problems: list[str], seen: set):
    """Resolve ``func``'s script loads at every call site; hop one level up for
    forwarded params / stem f-strings (nested wrapper loaders)."""
    key = (func.name, tuple(sorted(path_params)))
    if key in seen:
        return
    seen.add(key)
    pos_params = [a.arg for a in func.args.args]
    sites = [site for site in ast.walk(tree)
             if isinstance(site, ast.Call) and isinstance(site.func, ast.Name)
             and site.func.id == func.name]
    if not sites:
        problems.append(f"loader {func.name}() has no call sites — cannot resolve {sorted(path_params)}")
        return
    for site in sites:
        binding = {}
        for i, arg in enumerate(site.args):
            if i < len(pos_params):
                binding[pos_params[i]] = arg
        for kw in site.keywords:
            if kw.arg is not None:
                binding[kw.arg] = kw.value
        enclosing = _enclosing_function(site, parents)
        for p in sorted(path_params):
            arg = binding.get(p)
            if arg is None:
                problems.append(f"{func.name}() call at line {site.lineno} without {p!r}")
                continue
            names, dyn, probs = _bind_arg_names(arg, enclosing, assigns, parents, 0)
            loaded |= names
            problems.extend(probs)
            if dyn:
                if enclosing is None:
                    problems.append(
                        f"{func.name}() call at line {site.lineno}: dynamic {sorted(dyn)} "
                        "outside a function (extend the scanner for this idiom)"
                    )
                else:
                    _resolve_loader(enclosing, dyn, tree, assigns, parents,
                                    loaded, problems, seen)


def _importlib_load_report(path: Path):
    """(loaded script filenames, parse problems) for one test module.

    Recognized idioms (the ones currently in tests/ are marked; the rest are
    supported up front so a reintroduction does not silently escape the scan):
      * ``spec_from_file_location("x", SCRIPT)`` with
        ``SCRIPT = REPO / "scripts" / "x.py"`` (test_08/11/12/21, test_prosst_score,
        test_structures_kpc_panel)
      * ``spec_from_file_location("x", REPO / "scripts" / "24_ft_paired_delta.py")``
        or ``REPO / "experiments/x.py"`` inline at module level (test_ft_paired_delta)
      * loader helpers ``_load(name, filename)`` -> ``SCRIPTS / filename`` called
        with literal filenames (test_18/19/30, test_embed_*, test_sae,
        test_stage4_prep, test_statistical_guards)
      * loader helpers ``_load(name, rel)`` -> ``REPO / rel`` called with
        repo-relative paths such as "experiments/x.py" (not currently used —
        the Batch F producers run via subprocess CLI)
      * loader helpers ``_load(name)`` -> ``SCRIPTS / f"{name}.py"`` called with
        literal stems or via ``@pytest.mark.parametrize("name", FT_SCRIPTS)``
        (test_ft_pipeline, test_zs_smoke)
      * nested wrapper loaders forwarding stems, e.g. ``_ft_module(name)`` ->
        ``_load(..., f"{name}.py")`` called with parametrized stems
        (test_statistical_guards)
    Anything else is reported as a parse problem instead of being skipped.
    """
    tree = ast.parse(path.read_text(encoding="utf-8"))
    assigns = _assigned_values(tree)
    parents = _parent_map(tree)
    loaded: set[str] = set()
    problems: list[str] = []
    for call in ast.walk(tree):
        if not isinstance(call, ast.Call):
            continue
        if not _call_dotted_name(call).endswith("spec_from_file_location"):
            continue
        if len(call.args) < 2:
            problems.append(f"{path.name}:{call.lineno}: spec_from_file_location without path")
            continue
        names, _dyn, refs = _resolve_path(call.args[1], assigns)
        if names:
            loaded |= names
            continue
        enclosing = _enclosing_function(call, parents)
        params = {a.arg for a in enclosing.args.args} if enclosing else set()
        path_params = refs & params
        if enclosing is None or not path_params:
            problems.append(
                f"{path.name}:{call.lineno}: unresolvable importlib load path "
                "(extend the scanner for this idiom)"
            )
            continue
        _resolve_loader(enclosing, path_params, tree, assigns, parents,
                        loaded, problems, seen=set())
    return loaded, problems


# ---------------------------------------------------------------------------
# rule-6 helpers: gitignored repo artifacts must be exists/skip-guarded
# ---------------------------------------------------------------------------

_GUARD_METHODS = {"exists", "is_file", "is_dir"}


def _repo_path_str(node: ast.expr, assigns: dict, depth: int = 0):
    """Join a ``REPO / "a" / "b"`` expression into 'a/b'; None if not REPO-rooted."""
    if depth > 30:
        return None
    if isinstance(node, ast.Name):
        return "" if node.id == "REPO" else None
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
        left = _repo_path_str(node.left, assigns, depth + 1)
        if left is None:
            return None
        right = _path_segment_str(node.right, assigns, depth + 1)
        if right is None:
            return None
        return f"{left}/{right}" if left else right
    return None


def _path_segment_str(node: ast.expr, assigns: dict, depth: int = 0):
    if depth > 30:
        return None
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return node.value
    if isinstance(node, ast.Name):
        for value in assigns.get(node.id, []):
            got = _path_segment_str(value, assigns, depth + 1)
            if got is not None:
                return got
    return None


def _is_gitignored_repo_path(rel: str) -> bool:
    return any(rel == root or rel.startswith(root + "/") for root in GITIGNORED_ROOTS)


def _func_gitignored_paths(func: ast.AST, module_assigns: dict) -> set[str]:
    """Gitignored repo-relative paths a function touches, directly or via
    module-level path constants (ART_* style)."""
    found: set[str] = set()
    for node in ast.walk(func):
        rel = _repo_path_str(node, module_assigns)
        if rel and _is_gitignored_repo_path(rel):
            found.add(rel)
        if isinstance(node, ast.Name):
            for value in module_assigns.get(node.id, []):
                rel = _repo_path_str(value, module_assigns)
                if rel and _is_gitignored_repo_path(rel):
                    found.add(rel)
    return found


def _contains_pytest_skip(stmt: ast.AST) -> bool:
    for node in ast.walk(stmt):
        if isinstance(node, ast.Call) and _call_dotted_name(node).rsplit(".", 1)[-1] == "skip":
            return True
    return False


def _is_probe_compare(node: ast.AST) -> bool:
    """A string comparison against a command result ("missing required input" in
    res.stderr) — the behavioral skip-guard idiom used by CLI-level tests."""
    for sub in ast.walk(node):
        if isinstance(sub, ast.Compare) and any(
            isinstance(op, (ast.In, ast.Eq)) for op in sub.ops
        ):
            if any(isinstance(c, ast.Constant) and isinstance(c.value, str)
                   for c in [sub.left, *sub.comparators]):
                return True
    return False


def _has_exists_skip_guard(func: ast.AST) -> bool:
    """True if some ``if <probe>: pytest.skip(...)`` guards the body. Two
    structural idioms qualify: an exists/is_file/is_dir probe on the artifact
    path, or a behavioral probe comparing command output to a missing-input
    marker (both verified by walking the AST, never line text)."""
    for node in ast.walk(func):
        if not isinstance(node, ast.If):
            continue
        checks_artifact = any(
            isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)
            and n.func.attr in _GUARD_METHODS
            for n in ast.walk(node.test)
        ) or _is_probe_compare(node.test)
        if checks_artifact and any(_contains_pytest_skip(s) for s in node.body):
            return True
    return False


def _find_function(tree: ast.AST, name: str):
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and node.name == name:
            return node
    return None


def _parse(path: Path) -> ast.Module:
    return ast.parse(path.read_text(encoding="utf-8"))


# ---------------------------------------------------------------------------
# rule 3: test modules
# ---------------------------------------------------------------------------


def test_no_bare_module_level_heavy_imports():
    offenders = []
    for path in _scanned_test_files():
        if path.name == "test_ci_hygiene.py":
            continue
        tree = _parse(path)
        for name in _module_level_imports(tree):
            if name in BLOCKLIST:
                offenders.append(f"{path.name}: import {name}")
    assert not offenders, (
        "bare module-level imports of heavy deps (CI installs only ruff+pytest); "
        f"use pytest.importorskip instead: {offenders}"
    )


# ---------------------------------------------------------------------------
# rule 4: importlib-loaded files stay lazy + whitelist in both directions
# ---------------------------------------------------------------------------


def _all_load_reports():
    """(loaded refs, problems) across every test module (excluding this one)."""
    loaded: set[tuple[str, str]] = set()
    problems: list[str] = []
    for path in _scanned_test_files():
        if path.name == "test_ci_hygiene.py":
            continue
        got, issues = _importlib_load_report(path)
        loaded |= got
        problems.extend(issues)
    return loaded, problems


def test_test_loaded_scripts_keep_heavy_imports_lazy():
    """AGENTS rule 4: importlib-loaded scripts must lazy-load heavy stacks."""
    offenders = []
    for name in sorted(SCRIPTS_UNDER_TEST):
        path = SCRIPTS / name
        assert path.is_file(), f"whitelist entry missing: scripts/{name}"
        tree = _parse(path)
        for mod in _module_level_imports(tree):
            if mod in SCRIPT_BLOCKLIST:
                offenders.append(f"scripts/{name}: import {mod}")
    assert not offenders, (
        "scripts loaded by tests must keep heavy deps lazy (AGENTS rule 4; "
        f"see scripts/zs_01_masked_marginal.py _load_torch idiom): {offenders}"
    )


def test_importlib_load_sites_are_fully_parsed():
    """Every spec_from_file_location in tests/ must classify as a resolvable
    static path or a loader with resolvable call sites — a new loading idiom
    fails here instead of silently escaping the rule-4 scan."""
    loaded, problems = _all_load_reports()
    assert not problems, f"importlib load sites the scanner cannot resolve: {problems}"
    assert loaded, "scanner found no importlib loads at all — scanner is broken"


def test_whitelist_entries_are_importlib_loaded():
    """Forward direction: every whitelist/exempt entry must actually be loaded
    by some test module, so the rule-4 scope cannot drift into fiction."""
    loaded, problems = _all_load_reports()
    assert not problems, f"load sites unparseable: {problems}"
    scripts_loaded = {n for a, n in loaded if a == "scripts"}
    stale = sorted((SCRIPTS_UNDER_TEST | SCRIPT_LOAD_EXEMPT) - scripts_loaded)
    assert not stale, f"listed but never importlib-loaded by any test: {stale}"
    double = sorted(SCRIPTS_UNDER_TEST & SCRIPT_LOAD_EXEMPT)
    assert not double, f"entries both whitelisted and exempt: {double}"


def test_importlib_loaded_scripts_are_whitelisted():
    """Reverse direction: everything the tests importlib-load must be in
    SCRIPTS_UNDER_TEST (hence rule-4 lazy-checked). 08_ambler_map.py is the one
    explicit exemption; the set may not grow without an AGENTS amendment.
    Loads outside scripts/ have no whitelist and fail here loudly until this
    contract is deliberately extended for that area."""
    assert SCRIPT_LOAD_EXEMPT == {"08_ambler_map.py"}, (
        "08_ambler_map.py is the only sanctioned exemption (AGENTS rule 4); "
        f"got {sorted(SCRIPT_LOAD_EXEMPT)}"
    )
    loaded, problems = _all_load_reports()
    assert not problems, f"load sites unparseable: {problems}"
    unlisted = [
        f"{area}/{name}"
        for area, name in sorted(loaded)
        if area != "scripts" or (name not in SCRIPTS_UNDER_TEST and name not in SCRIPT_LOAD_EXEMPT)
    ]
    assert not unlisted, (
        f"files importlib-loaded by tests but missing from SCRIPTS_UNDER_TEST: {unlisted}"
    )
    for area, name in sorted(loaded):
        if area == "scripts":
            assert (SCRIPTS / name).is_file(), f"loaded script vanished: scripts/{name}"


# ---------------------------------------------------------------------------
# rule 6: gitignored artifact loads need exists/skip guards
# ---------------------------------------------------------------------------


def test_rule6_artifact_loads_are_skip_guarded():
    """Each inventoried gitignored-artifact load must keep its artifact skip
    guard (exists-probe or behavioral CLI-probe idiom; verified structurally —
    no same-line text matching)."""
    problems = []
    for (mod_name, func_name), meta in sorted(RULE6_ARTIFACT_LOADS.items()):
        path = TESTS / mod_name
        if not path.is_file():
            problems.append(f"missing test module {mod_name}")
            continue
        func = _find_function(_parse(path), func_name)
        if func is None:
            problems.append(f"{mod_name}: no function {func_name}")
            continue
        if not _has_exists_skip_guard(func):
            problems.append(f"{mod_name}::{func_name} lost its artifact skip guard")
        for art in meta.get("artifacts", []):
            if not _is_gitignored_repo_path(art):
                problems.append(f"{mod_name}::{func_name}: {art} is not gitignored — stale entry")
        if not meta.get("regen"):
            problems.append(f"{mod_name}::{func_name} has no regen hint")
    for (mod_name, func_name), reason in sorted(RULE6_SAFE_WITHOUT_GUARD.items()):
        path = TESTS / mod_name
        func = _find_function(_parse(path), func_name) if path.is_file() else None
        if func is None:
            problems.append(f"{mod_name}: no function {func_name}")
        elif not reason:
            problems.append(f"{mod_name}::{func_name} safe-entry without reason")
    assert not problems, f"rule-6 inventory problems: {problems}"


def test_rule6_gitignored_touches_match_inventory():
    """Discovery: every test function touching a REPO-rooted gitignored path
    must be inventoried (new unguarded artifact loads fail here), and every
    entry without a "via" marker must still touch one (stale entries fail
    here). "via" entries (artifacts arriving as CLI default paths or loaded-
    module constants) are exempt from the discoverable-side check only — they
    still owe a skip guard (verified above)."""
    known = set(RULE6_ARTIFACT_LOADS) | set(RULE6_SAFE_WITHOUT_GUARD)
    discovered: set[tuple[str, str]] = set()
    for path in _scanned_test_files():
        if path.name == "test_ci_hygiene.py":
            continue
        tree = _parse(path)
        module_assigns = _top_level_assigns(tree)
        for node in ast.walk(tree):
            if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                continue
            if _func_gitignored_paths(node, module_assigns):
                discovered.add((path.name, node.name))
    unlisted = sorted(discovered - known)
    must_be_discoverable = {
        key for key, meta in RULE6_ARTIFACT_LOADS.items() if not meta.get("via")
    } | set(RULE6_SAFE_WITHOUT_GUARD)
    stale = sorted(must_be_discoverable - discovered)
    assert not unlisted and not stale, (
        f"untouched inventory — add skip guard + inventory entry (or a "
        f"RULE6_SAFE_WITHOUT_GUARD reason): {unlisted}; "
        f"stale entries to remove: {stale}"
    )
