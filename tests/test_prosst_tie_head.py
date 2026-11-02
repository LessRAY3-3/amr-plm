"""LM-head tying for scripts/23_prosst_score.py (ProSST untied-head erratum).

AI4Protein/ProSST-2048 ships no ``cls.predictions.decoder.weight`` and its
config carries no ``tie_word_embeddings``, so ``from_pretrained`` leaves the
masked-LM head randomly initialised on every load. Script 23 now ties that head
to the checkpoint's input embeddings and verifies the tie before it scores
anything (``scripts/zs_12_prosst_allele_scores.py`` found the defect; this is
the fix in the producer itself).

Subprocess mode keeps this module free of importlib load sites, so
test_ci_hygiene's SCRIPTS_UNDER_TEST whitelist stays untouched (AGENTS rule 4:
producers run via subprocess CLI). The guard logic runs on stub models that need
no torch; only the two-load proof needs the real weights, which is what the
ProSST-dedicated .venv-prosst layer runs for real.

Covers: CLI help, fail-closed tie-plan guards, tie verification, the
``--allow-untied-head`` refusal when there is nothing to reproduce, the
never-overwrite guards (a recompute must not touch pre-fix artifacts), the
``--legacy-token-cache`` gate, provenance contents, and the two-load
reproducibility proof.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "23_prosst_score.py"

# Snippet preamble: script 23 is stdlib-only at import time (torch/transformers
# are lazy), so loading it in a subprocess works in the CI layer too.
LOAD = textwrap.dedent(
    f"""
    import importlib.util, json, sys
    spec = importlib.util.spec_from_file_location('s23', r'{SCRIPT}')
    mod = importlib.util.module_from_spec(spec)
    sys.modules['s23'] = mod
    spec.loader.exec_module(mod)
    """
)

# Tiny stand-ins for a torch parameter / model / torch module: the tie guards
# are pure logic and must be checkable without torch installed.
STUBS = textwrap.dedent(
    """
    class Arr:
        def __init__(self, values):
            self.values = list(values)
        def tobytes(self):
            return ','.join(str(v) for v in self.values).encode()

    class Param:
        def __init__(self, values, device='cpu', dtype='float32'):
            self.values = list(values)
            self.shape = (len(self.values),)
            self.device = device
            self.dtype = dtype
        def detach(self):
            return Param(self.values, self.device, self.dtype)
        def float(self):
            return self
        def cpu(self):
            return self
        def to(self, device=None, dtype=None):
            return Param(self.values, device or self.device, dtype or self.dtype)
        def numpy(self):
            return Arr(self.values)
        def copy_(self, other):
            self.values = list(other.values)
            return self

    class NoGrad:
        def __enter__(self):
            return self
        def __exit__(self, *exc):
            return False

    class FakeTorch:
        no_grad = staticmethod(lambda: NoGrad())
        @staticmethod
        def equal(a, b):
            return list(a.values) == list(b.values)

    class Stubborn(Param):
        def copy_(self, other):
            return self

    class FakeModel:
        def __init__(self, params):
            self._params = params
        def named_parameters(self):
            return list(self._params.items())

    def model(dec=(1.0, 2.0), emb=(1.0, 2.0), stubborn=False):
        cls = Stubborn if stubborn else Param
        return FakeModel({
            'prosst.encoder.layers.0.self_attn.q_proj.weight': Param((0.5,)),
            'prosst.embeddings.word_embeddings.weight': Param(emb),
            'cls.predictions.decoder.weight': cls(dec),
        })

    class ModuleStub:
        def __init__(self, weight):
            self.weight = weight

    class LoaderTiedModel:
        # transformers<5 shape: the decoder *is* the embedding tensor, so it
        # never appears as a separate entry in named_parameters().
        def __init__(self, emb=(1.0, 2.0), dec=None):
            self.emb = Param(emb)
            self.dec = self.emb if dec is None else Param(dec)

        def named_parameters(self):
            return [('prosst.embeddings.word_embeddings.weight', self.emb)]

        def named_modules(self):
            return [
                ('prosst.embeddings.word_embeddings', ModuleStub(self.emb)),
                ('cls.predictions.decoder', ModuleStub(self.dec)),
            ]

    T = FakeTorch()
    """
)


def _run(argv, timeout: int = 60):
    return subprocess.run(
        [sys.executable, str(SCRIPT), *[str(a) for a in argv]],
        capture_output=True, text=True, cwd=str(REPO), timeout=timeout)


def _py(body: str, *, stubs: bool = False):
    src = LOAD + (STUBS if stubs else "") + textwrap.dedent(body)
    return subprocess.run(
        [sys.executable, "-c", src],
        capture_output=True, text=True, cwd=str(REPO), timeout=120)


def _ok(rc):
    assert rc.returncode == 0, rc.stdout + rc.stderr
    assert "OK" in rc.stdout, rc.stdout + rc.stderr


# ---------------------------------------------------------------------------
# tie-plan guards (pure, no torch)
# ---------------------------------------------------------------------------


def test_tie_plan_locates_head_and_embeddings():
    _ok(_py(
        """
        plan = mod.lm_head_tie_plan(dict(model().named_parameters()))
        assert plan == {'decoder_key': 'cls.predictions.decoder.weight',
                        'embeddings_key': 'prosst.embeddings.word_embeddings.weight',
                        'decoder_shape': [2]}, plan
        print('OK')
        """,
        stubs=True,
    ))


def test_tie_plan_missing_decoder_fails_closed():
    _ok(_py(
        """
        bad = {k: v for k, v in model().named_parameters() if 'decoder' not in k}
        try:
            mod.lm_head_tie_plan(bad)
            raise AssertionError('should have refused')
        except SystemExit as exc:
            assert 'cannot locate' in str(exc), exc
        bad2 = {k: v for k, v in model().named_parameters() if 'word_embeddings' not in k}
        try:
            mod.lm_head_tie_plan(bad2)
            raise AssertionError('should have refused')
        except SystemExit as exc:
            assert 'cannot locate' in str(exc), exc
        print('OK')
        """,
        stubs=True,
    ))


def test_tie_plan_shape_mismatch_fails_closed():
    _ok(_py(
        """
        bad = dict(model().named_parameters())
        bad['cls.predictions.decoder.weight'] = Param((1.0, 2.0, 3.0))
        try:
            mod.lm_head_tie_plan(bad)
            raise AssertionError('should have refused')
        except SystemExit as exc:
            assert 'cannot tie MLM head' in str(exc), exc
        print('OK')
        """,
        stubs=True,
    ))


def test_tie_lm_head_copies_embeddings_and_verifies():
    _ok(_py(
        """
        m = model(dec=(9.0, 9.0), emb=(1.0, 2.0))
        rep = mod.tie_lm_head(m, torch_mod=T)
        assert rep['status'] == 'tied', rep
        assert rep['decoder_key'] == 'cls.predictions.decoder.weight'
        assert rep['embeddings_key'] == 'prosst.embeddings.word_embeddings.weight'
        assert dict(m.named_parameters())['cls.predictions.decoder.weight'].values == [1.0, 2.0]
        assert rep['untied_weight_sha256'] != rep['weight_sha256']
        assert len(rep['weight_sha256']) == 64
        assert rep['reason'] == mod.UNTIED_HEAD_DEFECT
        print('OK')
        """,
        stubs=True,
    ))


def test_tie_lm_head_refuses_when_copy_does_not_take():
    """Fail-closed: a head that will not become the embeddings stops scoring."""
    _ok(_py(
        """
        m = model(dec=(9.0, 9.0), emb=(1.0, 2.0), stubborn=True)
        try:
            mod.tie_lm_head(m, torch_mod=T)
            raise AssertionError('should have refused')
        except SystemExit as exc:
            assert 'untied head' in str(exc), exc
        print('OK')
        """,
        stubs=True,
    ))


def test_head_report_covers_both_arms():
    """tied arm -> 'tied'; legacy arm -> 'untied_legacy'; a legacy arm asked for
    when the head is already tied (nothing to reproduce) must refuse."""
    _ok(_py(
        """
        rep = mod._scored_head_report(model(dec=(9.0, 9.0)), T, tie_head=True)
        assert rep['status'] == 'tied', rep
        rep2 = mod._scored_head_report(model(dec=(9.0, 9.0)), T, tie_head=False)
        assert rep2['status'] == 'untied_legacy', rep2
        assert rep2['reason'] == mod.UNTIED_HEAD_DEFECT
        try:
            mod._scored_head_report(model(dec=(9.0, 9.0), emb=(9.0, 9.0)),
                                    T, tie_head=False)
            raise AssertionError('should have refused')
        except SystemExit as exc:
            assert 'nothing to reproduce' in str(exc), exc
        print('OK')
        """,
        stubs=True,
    ))


def test_head_report_accepts_a_head_the_loader_already_tied():
    """transformers<5: no separate decoder param, head is the embedding tensor."""
    _ok(_py(
        """
        assert mod.TIED_HEAD_STATUSES == ('tied', 'tied_by_loader')
        m = LoaderTiedModel(emb=(1.0, 2.0))
        rep = mod._scored_head_report(m, T, tie_head=True)
        assert rep['status'] == 'tied_by_loader', rep
        assert rep['decoder_key'] == 'cls.predictions.decoder.weight', rep
        assert rep['weight_sha256'] == mod.sha256_tensor(m.emb)
        assert 'untied_weight_sha256' not in rep            # nothing was copied
        assert rep['reason'] == mod.LOADER_TIED_HEAD_NOTE
        # equal-but-distinct tensors also count as tied (element-wise fallback)
        m2 = LoaderTiedModel(emb=(1.0, 2.0), dec=(1.0, 2.0))
        assert mod._scored_head_report(m2, T, tie_head=True)['status'] == 'tied_by_loader'
        print('OK')
        """,
        stubs=True,
    ))


def test_head_report_refuses_a_untied_head_the_loader_should_have_tied():
    """Fail-closed: a separate, unequal decoder behind a missing param entry."""
    _ok(_py(
        """
        m = LoaderTiedModel(emb=(1.0, 2.0), dec=(9.0, 9.0))
        try:
            mod._scored_head_report(m, T, tie_head=True)
            raise AssertionError('should have refused')
        except SystemExit as exc:
            assert 'separate untied tensor' in str(exc), exc
        print('OK')
        """,
        stubs=True,
    ))


def test_untied_arm_refuses_when_the_loader_already_tied_the_head():
    _ok(_py(
        """
        try:
            mod._scored_head_report(LoaderTiedModel(), T, tie_head=False)
            raise AssertionError('should have refused')
        except SystemExit as exc:
            assert 'nothing to reproduce' in str(exc), exc
        print('OK')
        """,
        stubs=True,
    ))


def test_pkg_version_reports_absent_without_importing():
    _ok(_py(
        """
        assert mod._pkg_version('definitely-not-installed-pkg') == 'absent'
        assert mod._pkg_version('pip') != 'absent'
        print('OK')
        """
    ))


def test_token_fingerprint_is_variant_order_independent():
    _ok(_py(
        """
        a = mod.token_fingerprint([('KPC-2', [1, 2, 3]), ('KPC-3', [4, 5])])
        b = mod.token_fingerprint([('KPC-3', [4, 5]), ('KPC-2', [1, 2, 3])])
        c = mod.token_fingerprint([('KPC-2', [1, 2, 4]), ('KPC-3', [4, 5])])
        assert a == b and a != c and len(a) == 64, (a, b, c)
        print('OK')
        """
    ))


# ---------------------------------------------------------------------------
# structure-token cache: legacy entries need an explicit opt-in
# ---------------------------------------------------------------------------


def test_legacy_token_cache_needs_optin(tmp_path):
    _ok(_py(
        f"""
        from pathlib import Path
        tmp = Path(r'{tmp_path}')
        cache = tmp / 'cache'
        cache.mkdir()
        mod.CACHE_DIR = cache
        pdb = tmp / 'KPC-2.pdb'
        pdb.write_text('ATOM\\n')
        legacy = {{'variant': 'KPC-2', 'pdb': str(pdb), 'quantizer': mod.QUANTIZER_NAME,
                   'n_tokens': 4, 'seq_len': 4, 'sequence': 'ACDE',
                   'tokens': [11, 22, 33, 44]}}
        mod.cache_path('KPC-2').write_text(json.dumps(legacy))
        assert mod.load_cached_tokens('KPC-2', pdb) is None      # default: unusable
        hit = mod.load_cached_tokens('KPC-2', pdb, allow_legacy=True)
        assert hit is not None and hit['_legacy_pre_fingerprint'] is True
        assert hit['_pdb_sha256_now'] == mod.sha256_file(pdb)
        # the cache file itself is never rewritten by an accepted legacy hit
        assert json.loads(mod.cache_path('KPC-2').read_text()) == legacy
        # a fingerprinted entry whose PDB changed stays a miss even with opt-in
        fp = dict(legacy)
        fp['pdb_sha256'] = 'deadbeef'
        mod.cache_path('KPC-3').write_text(json.dumps(fp))
        assert mod.load_cached_tokens('KPC-3', pdb, allow_legacy=True) is None
        print('OK')
        """,
    ))


# ---------------------------------------------------------------------------
# panel flow guards (fake scorer, fake tokens; no torch, no weights)
# ---------------------------------------------------------------------------

PANEL_SETUP = textwrap.dedent(
    """
    from pathlib import Path
    TMP = Path(TMPL)
    out = TMP / 'out'
    out.mkdir()
    mod.OUT_DIR = out
    mod.CACHE_DIR = TMP / 'cache'
    mod._quantizer_or_none = lambda: None
    ref = mod.read_fasta_record(mod.REF_FASTA, mod.REF_SEQ_ID)
    assert len(ref) == 293
    mut = ref[:177] + ('Y' if ref[177] != 'Y' else 'A') + ref[178:]
    structures = TMP / 'structures'
    structures.mkdir()
    (structures / 'variants.fasta').write_text(
        f'>KPC-2 n_variants=0 status=ok\\n{ref}\\n'
        f'>KPC-2__D178Y n_variants=1 status=ok\\n{mut}\\n')
    summary = structures / 'summary.csv'
    summary.write_text('variant,n_variants,seq_len,plddt_mean,pdb_path,status\\n'
                       'KPC-2,0,293,0.9,x.pdb,ok\\n'
                       'KPC-2__D178Y,1,293,0.9,x.pdb,ok\\n')

    def fake_tokens(quantizer, variant, pdb_path, force=False, *, allow_legacy=False):
        seq = ref if variant == 'KPC-2' else mut
        return {'sequence': seq, 'tokens': [7] * len(seq)}

    mod.ensure_structure_tokens = fake_tokens

    class FakeScorer:
        name = 'prosst-2048'
        device = 'cpu'
        model_id = mod.MODEL_ID
        lm_head_tie = {'status': 'tied', 'weight_sha256': 'abc123',
                       'decoder_key': 'cls.predictions.decoder.weight',
                       'embeddings_key': 'prosst.embeddings.word_embeddings.weight',
                       'reason': mod.UNTIED_HEAD_DEFECT}

        def dllr_batch(self, seq, triples, structure_tokens):
            return [1.5] * len(triples)
    """
)


def _panel_py(tmp_path, body: str):
    src = LOAD + PANEL_SETUP.replace("TMPL", repr(str(tmp_path))) + textwrap.dedent(body)
    return subprocess.run(
        [sys.executable, "-c", src],
        capture_output=True, text=True, cwd=str(REPO), timeout=120)


def test_run_panel_writes_suffixed_output_and_provenance(tmp_path):
    _ok(_panel_py(tmp_path, """
        out_csv = mod.run_panel(FakeScorer(), structures, summary, suffix='_tied',
                                extra_provenance={'note': 'test'})
        assert out_csv.name == 'scores_tied.csv', out_csv
        prov = json.loads((out_csv.parent / 'provenance_tied.json').read_text())
        assert prov['lm_head']['status'] == 'tied', prov['lm_head']
        assert prov['erratum'] == mod.ERRATUM_ID
        assert len(prov['token_cache']['tokens_sha256']) == 64
        assert prov['counts'] == {'rows': 2, 'ok': 2, 'error': 0}
        assert prov['note'] == 'test'
        assert prov['script']['sha256'] == mod.sha256_file(mod.Path(mod.__file__))
        side = (out_csv.parent / 'scores_tied.sha256').read_text()
        assert side.split()[0] == mod.sha256_file(out_csv)
        assert not (out_csv.parent / 'scores.csv').exists()   # legacy name untouched
        print('OK')
        """))


def test_run_panel_refuses_to_overwrite_existing_scores(tmp_path):
    _ok(_panel_py(tmp_path, """
        (out / 'scores.csv').write_text(
            'variant,prosst_score,n_tokens,structure_source,status\\nLEGACY,1.0,293,x,ok\\n')
        try:
            mod.run_panel(FakeScorer(), structures, summary)
            raise AssertionError('should have refused')
        except SystemExit as exc:
            assert 'refusing to overwrite' in str(exc), exc
        assert 'LEGACY' in (out / 'scores.csv').read_text()      # untouched
        mod.run_panel(FakeScorer(), structures, summary, allow_overwrite=True)
        assert 'KPC-2__D178Y' in (out / 'scores.csv').read_text()
        print('OK')
        """))


def test_legacy_cache_flag_reaches_token_lookup(tmp_path):
    _ok(_panel_py(tmp_path, """
        seen = {}
        def spy(quantizer, variant, pdb_path, force=False, *, allow_legacy=False):
            seen['allow_legacy'] = allow_legacy
            return {'sequence': ref, 'tokens': [7] * 293,
                    '_legacy_pre_fingerprint': True}
        mod.ensure_structure_tokens = spy
        mod.run_panel(FakeScorer(), structures, summary, suffix='_tied',
                      allow_legacy_cache=True)
        assert seen['allow_legacy'] is True, seen
        mod.run_panel(FakeScorer(), structures, summary, suffix='_tied2')
        assert seen['allow_legacy'] is False, seen
        prov = json.loads((out / 'provenance_tied.json').read_text())
        assert prov['token_cache']['mode'] == 'legacy_pre_fingerprint_accepted'
        prov2 = json.loads((out / 'provenance_tied2.json').read_text())
        assert prov2['token_cache']['mode'] == 'pdb_sha256_required'
        print('OK')
        """))


def test_supersedes_block_records_legacy_sha(tmp_path):
    _ok(_panel_py(tmp_path, """
        legacy = out / 'scores_pre_fix.csv'
        legacy.write_text('variant,prosst_score,n_tokens,structure_source,status\\n'
                          'KPC-2,0.0,1,x,ok\\n')
        legacy.with_name('scores_pre_fix.sha256').write_text(
            mod.sha256_file(legacy) + '  scores_pre_fix.csv\\n')
        mod.write_provenance(out / 'p.json',
                             {'supersedes': mod.legacy_artifact_note(legacy)}, False)
        block = json.loads((out / 'p.json').read_text())['supersedes']
        assert block['sha256'] == mod.sha256_file(legacy)
        assert block['sidecar_matches'] is True
        assert block['n_rows'] == 1 and block['path'] == str(legacy)
        assert mod.legacy_artifact_note(out / 'nope.csv') is None
        print('OK')
        """))


def test_write_provenance_is_guarded_and_sidecarred(tmp_path):
    _ok(_panel_py(tmp_path, """
        p = out / 'prov.json'
        mod.write_provenance(p, {'a': 1}, False)
        assert json.loads(p.read_text()) == {'a': 1}
        assert (out / 'prov.sha256').read_text().split()[0] == mod.sha256_file(p)
        try:
            mod.write_provenance(p, {'a': 2}, False)
            raise AssertionError('should have refused')
        except SystemExit as exc:
            assert 'refusing to overwrite' in str(exc), exc
        mod.write_provenance(p, {'a': 2}, True)
        assert json.loads(p.read_text()) == {'a': 2}
        print('OK')
        """))


# ---------------------------------------------------------------------------
# CLI surface (no torch needed)
# ---------------------------------------------------------------------------


def test_help_documents_the_erratum_surface():
    rc = _run(["--help"])
    assert rc.returncode == 0, rc.stderr
    for flag in ("--self-check-head", "--out-suffix", "--legacy-token-cache",
                 "--allow-untied-head", "--supersedes", "--allow-overwrite",
                 "--out-dir", "--provenance-note", "--kpc-wt-fasta",
                 "--head-check-out"):
        assert flag in rc.stdout, flag


def test_head_probe_is_deterministic_and_artifact_free():
    _ok(_py(
        """
        a = mod.head_probe()
        b = mod.head_probe()
        assert a == b, 'probe must be reproducible'
        seq, tokens, positions = a
        assert len(seq) >= 16 and len(tokens) == len(seq)
        assert all(isinstance(t, int) and 0 <= t < 2048 for t in tokens)
        assert positions == sorted(set(positions))
        assert all(1 <= p <= len(seq) for p in positions)
        print('OK')
        """
    ))


def test_kpc_wt_fasta_override_is_still_sanity_checked(tmp_path):
    """--kpc-wt-fasta lets another machine supply the construct, but the 293-residue
    / pos-178=D sanity gate and the variants.fasta cross-check still apply."""
    _ok(_py(
        f"""
        from pathlib import Path
        tmp = Path(r'{tmp_path}')
        if not mod.REF_FASTA.is_file():
            print('OK')
            raise SystemExit(0)
        ref = mod.read_fasta_record(mod.REF_FASTA, mod.REF_SEQ_ID)
        if len(ref) != 293:
            print('OK')
            raise SystemExit(0)
        good = tmp / 'kpc2_wt.fasta'
        good.write_text('>KPC-2\\n'
                        + '\\n'.join(ref[i:i + 60] for i in range(0, len(ref), 60)) + '\\n')
        assert mod.load_kpc2_wt(good) == ref
        bad = tmp / 'bad.fasta'
        bad.write_text('>KPC-2\\n' + 'A' * 292 + '\\n')
        try:
            mod.load_kpc2_wt(bad)
            raise AssertionError('should have refused')
        except SystemExit as exc:
            assert 'sanity failed' in str(exc), exc
        print('OK')
        """,
    ))


def test_blocked_without_weights_exits_2(tmp_path, monkeypatch):
    """Readiness gate: no weights/code -> exit 2 and no output file (fail-closed).

    Skipped when the local ProSST snapshot is present (the normal case on the
    machines that score ProSST).
    """
    rc = _run(["--check"])
    report = json.loads(rc.stdout[rc.stdout.index("{"):])
    if report["score_ready"]:
        pytest.skip("ProSST-2048 weights present locally; blocked path not reachable")
    assert rc.returncode == 2, rc.stdout + rc.stderr


# ---------------------------------------------------------------------------
# rv01 (G3b CI) output guard — the erratum must not clobber a pre-fix artifact
# ---------------------------------------------------------------------------


def test_rv01_refuses_to_overwrite_existing_out(tmp_path):
    probe = subprocess.run([sys.executable, "-c", "import pandas, sklearn, numpy"],
                           capture_output=True, text=True)
    rv01 = REPO / "scripts" / "rv01_prosst_g3b_ci.py"
    if probe.returncode != 0 or not rv01.is_file():
        pytest.skip("pandas/sklearn or rv01 unavailable")
    # synthetic inputs: the guard must fire before anything is read or written
    names = ["A1V", "A1L", "G2S", "T3Y"]
    scan = tmp_path / "scan.csv"
    scan.write_text("mutant,dllr\n"
                    + "".join(f"{m},{-1.0 + 0.5 * i:.3f}\n" for i, m in enumerate(names)))
    detail = tmp_path / "detail.csv"
    detail.write_text("mutant,label\n"
                      + "".join(f"{m},{1 if i < 2 else 0}\n" for i, m in enumerate(names)))
    out = tmp_path / "existing.csv"
    out.write_text("SENTINEL\n")
    rc = subprocess.run(
        [sys.executable, str(rv01), "--scan", str(scan), "--detail", str(detail),
         "--out", str(out), "--n-boot", "5"],
        capture_output=True, text=True, cwd=str(REPO), timeout=600)
    assert rc.returncode != 0, rc.stdout + rc.stderr
    assert "refusing to overwrite" in rc.stdout + rc.stderr, rc.stdout + rc.stderr
    assert "SENTINEL" in out.read_text()          # untouched


# ---------------------------------------------------------------------------
# the real two-load proof (ProSST layer: .venv-prosst, weights cached locally)
# ---------------------------------------------------------------------------


def test_two_loads_tied_are_identical_and_untied_are_not(tmp_path):
    """The erratum claim end to end: untied loads disagree, tied loads do not.

    Needs torch + transformers + the local ProSST-2048 snapshot; that is the
    third test layer (.venv-prosst, numpy 1.26.4). The heavy deps are probed in
    a subprocess so this module stays importable without them.
    """
    probe = subprocess.run(
        [sys.executable, "-c", "import torch, transformers"],
        capture_output=True, text=True, timeout=180)
    if probe.returncode != 0:
        pytest.skip("torch/transformers unavailable in this interpreter")
    out_json = tmp_path / "head_check.json"
    rc = _run(["--self-check-head", "--device", "cpu",
               "--head-check-out", out_json], timeout=1200)
    if "untied legacy arm is unavailable" in rc.stderr:
        pytest.skip("this transformers release ties the head at load; the "
                    "legacy defect can only be shown under 5.x")
    if "blocked:" in rc.stderr or "missing:AI4Protein" in rc.stdout:
        pytest.skip("ProSST-2048 weights or ProSST code not present")
    assert rc.returncode == 0, rc.stdout + rc.stderr
    payload = json.loads(out_json.read_text())
    assert payload["env"]["transformers"].split(".")[0] in {"4", "5"}, payload["env"]
    assert payload["verdict"]["fix_restores_reproducibility"] is True
    assert payload["tied"]["identical_logp"] is True
    assert payload["tied"]["max_abs_delta_logp"] == 0.0
    assert payload["tied"]["head_status"][0] in ("tied", "tied_by_loader")
    assert len(set(payload["tied"]["head_sha256"])) == 1
    assert payload["verdict"]["legacy_defect_reproduced"] is True
    assert payload["untied_legacy"]["identical_logp"] is False
    assert len(set(payload["untied_legacy"]["head_sha256"])) == 2


# ---------------------------------------------------------------------------
# consumer-side guard: scripts/26_esm3_design.py must only read the tied panel
# ---------------------------------------------------------------------------

SCRIPT26 = REPO / "scripts" / "26_esm3_design.py"

TIED_HEAD_SHA = "42146fdf979351985c7f111b6d546b871e46b2f783f91aac8f91c7e3c1482b72"


def _run26_check(root: Path):
    """Run script 26 --check against a synthetic AMR_PLM_ROOT tree."""
    env = dict(os.environ, AMR_PLM_ROOT=str(root))
    return subprocess.run(
        [sys.executable, str(SCRIPT26), "--check"],
        capture_output=True,
        text=True,
        cwd=str(REPO),
        env=env,
        timeout=180,
    )


def _prosst_line(rc) -> str:
    hits = [ln for ln in rc.stdout.splitlines() if "ProSST panel" in ln]
    assert hits, rc.stdout + rc.stderr
    return hits[0]


def _panel_dir(root: Path) -> Path:
    d = root / "results" / "prosst_kpc_panel"
    d.mkdir(parents=True, exist_ok=True)
    return d


def test_design_guard_blocks_legacy_untied_panel(tmp_path):
    """A legacy-only panel must block: it would re-import random-head numbers."""
    d = _panel_dir(tmp_path)
    (d / "scores.csv").write_text("variant,prosst_score\nKPC-2,0.000000\n")
    rc = _run26_check(tmp_path)
    line = _prosst_line(rc)
    assert line.startswith("FAIL"), line
    assert "blocked" in line and "scores_tied.csv" in line, line


def test_design_guard_allows_tied_panel_with_head_provenance(tmp_path):
    d = _panel_dir(tmp_path)
    (d / "scores_tied.csv").write_text("variant,prosst_score\nKPC-2,0.000000\n")
    (d / "provenance_tied.json").write_text(
        json.dumps({"lm_head": {"status": "tied", "weight_sha256": TIED_HEAD_SHA}})
    )
    rc = _run26_check(tmp_path)
    line = _prosst_line(rc)
    assert line.startswith("OK"), line
    assert "status=tied" in line, line


def test_design_guard_rejects_tied_panel_without_provenance(tmp_path):
    """The tied file alone is not enough — the lm_head record has to travel with it."""
    d = _panel_dir(tmp_path)
    (d / "scores_tied.csv").write_text("variant,prosst_score\nKPC-2,0.000000\n")
    rc = _run26_check(tmp_path)
    line = _prosst_line(rc)
    assert line.startswith("FAIL"), line
    assert "provenance_tied.json" in line, line


def test_design_guard_rejects_wrong_head_sha_or_untied_status(tmp_path):
    for status, sha in (
        ("untied_legacy", TIED_HEAD_SHA),
        ("tied", "0" * 64),
    ):
        d = _panel_dir(tmp_path)
        (d / "scores_tied.csv").write_text("variant,prosst_score\nKPC-2,0.000000\n")
        (d / "provenance_tied.json").write_text(
            json.dumps({"lm_head": {"status": status, "weight_sha256": sha}})
        )
        rc = _run26_check(tmp_path)
        line = _prosst_line(rc)
        assert line.startswith("FAIL"), (status, sha, line)
        assert "blocked" in line, (status, sha, line)


def test_design_guard_accepts_4x_loader_tied_status(tmp_path):
    """transformers 4.x ties at load; that status is sanctioned too."""
    d = _panel_dir(tmp_path)
    (d / "scores_tied.csv").write_text("variant,prosst_score\nKPC-2,0.000000\n")
    (d / "provenance_tied.json").write_text(
        json.dumps({"lm_head": {"status": "tied_by_loader", "weight_sha256": TIED_HEAD_SHA}})
    )
    rc = _run26_check(tmp_path)
    assert _prosst_line(rc).startswith("OK"), _prosst_line(rc)


def test_design_guard_absent_panel_is_not_an_error(tmp_path):
    """A fresh checkout has no ProSST panel at all: the run may proceed column-less."""
    rc = _run26_check(tmp_path)
    line = _prosst_line(rc)
    assert line.startswith("OK"), line
    assert "panel absent" in line or "status=" in line, line
