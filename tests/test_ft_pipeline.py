"""Stage-6 fine-tuning script tests (ft_01 / ft_02 / ft_03).

Pure-logic coverage that runs without torch: batch packing, genome pooling,
label alignment, split filtering, inner group split, early-stop selection,
G1 task loading, multitask mask/loss-masking math (numpy side), and the
CORAL ordinal conversion helpers. Torch-dependent tests use
``pytest.importorskip`` and skip on torch-less venvs by design (the repo is
lazy-torch). Real-repo wiring checks (contract v2 via 16's verified_split,
allele index from 17b products) run wherever numpy+pandas exist.
"""
from __future__ import annotations

import importlib.util
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

np = pytest.importorskip("numpy")
pd = pytest.importorskip("pandas")

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"
FT_SCRIPTS = ("ft_01_lora_esmc600m", "ft_02_fullft_esmc300m", "ft_03_multitask_ordinal")

_LOADED: dict = {}


def _load(name: str):
    """Import scripts/<name>.py once per test session (heavy deps stay lazy)."""
    if name not in _LOADED:
        path = SCRIPTS / f"{name}.py"
        assert path.exists(), path
        spec = importlib.util.spec_from_file_location(f"testft_{name}", path)
        mod = importlib.util.module_from_spec(spec)
        sys.modules[f"testft_{name}"] = mod
        spec.loader.exec_module(mod)
        _LOADED[name] = mod
    return _LOADED[name]


@pytest.fixture(scope="module")
def ft01():
    return _load("ft_01_lora_esmc600m")


@pytest.fixture(scope="module")
def ft02():
    return _load("ft_02_fullft_esmc300m")


@pytest.fixture(scope="module")
def ft03():
    return _load("ft_03_multitask_ordinal")


# ---------------------------------------------------------------------------
# CLI wiring: --help must work without torch / esm installed
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("name", FT_SCRIPTS)
def test_help_and_defaults(name):
    mod = _load(name)
    args = mod.build_parser().parse_args([])
    assert args.outer_fold == "random"
    assert args.dry_run is False
    proc = subprocess.run(
        [sys.executable, str(SCRIPTS / f"{name}.py"), "--help"],
        capture_output=True, text=True, timeout=120,
    )
    assert proc.returncode == 0, proc.stderr
    assert "--dry-run" in proc.stdout
    assert "--outer-fold" in proc.stdout
    assert "--exclude-alleles" in proc.stdout
    assert "--no-exclusion" in proc.stdout
    # exclusion is default-on (committed study_b table); --no-exclusion is the
    # only escape hatch
    assert args.exclude_alleles == mod.DEFAULT_EXCLUSION
    assert args.no_exclusion is False
    assert mod.build_parser().parse_args(["--no-exclusion"]).no_exclusion is True


@pytest.mark.parametrize("name", FT_SCRIPTS)
def test_lazy_torch_cache_empty_after_load(name):
    mod = _load(name)
    assert mod._TORCH == {}, f"{name} imported torch at module level"


def test_mode_resolution(ft02, ft03):
    for mod in (ft02, ft03):
        assert mod.resolve_mode(mod.build_parser().parse_args([])) == "full"
        args = mod.build_parser().parse_args(["--frozen-head-only"])
        assert mod.resolve_mode(args) == "frozen-head"
        args = mod.build_parser().parse_args(["--full-finetune"])
        assert mod.resolve_mode(args) == "full"
        both = mod.build_parser().parse_args(["--full-finetune", "--frozen-head-only"])
        with pytest.raises(SystemExit):
            mod.resolve_mode(both)


def test_compile_flag_help_and_frozen_conflict(ft02):
    """--compile (experimental tier-4 switch): help exposure + frozen-head conflict."""
    proc = subprocess.run(
        [sys.executable, str(SCRIPTS / "ft_02_fullft_esmc300m.py"), "--help"],
        capture_output=True, text=True, timeout=120,
    )
    assert proc.returncode == 0, proc.stderr
    assert "--compile" in proc.stdout
    assert ft02.build_parser().parse_args([]).compile is False  # opt-in
    assert ft02.resolve_mode(ft02.build_parser().parse_args(["--compile"])) == "full"
    # conflict: resolve_mode runs first in main(), so this exits before any
    # data/model work — same SystemExit path as --full-finetune/--frozen-head-only
    both = ft02.build_parser().parse_args(["--compile", "--frozen-head-only"])
    with pytest.raises(SystemExit):
        ft02.resolve_mode(both)
    with pytest.raises(SystemExit):
        ft02.main(["--compile", "--frozen-head-only"])


def test_validate_args_cells_and_lr(ft02, ft03):
    args = ft02.build_parser().parse_args([])
    cells = ft02.validate_args(args, "full")
    assert len(cells) == ft02.EXPECTED_G1_CELLS
    assert ("Escherichia coli", "ampicillin") in cells
    assert args.lr == ft02.LR_FULL

    args = ft02.build_parser().parse_args(["--frozen-head-only"])
    ft02.validate_args(args, "frozen-head")
    assert args.lr == ft02.LR_FROZEN

    args = ft03.build_parser().parse_args(["--species", "Klebsiella pneumoniae"])
    tasks = ft03.validate_args(args, "full")
    assert len(tasks) == 8
    assert all(t[0] == "Klebsiella pneumoniae" for t in tasks)
    assert len(ft03.validate_args(ft03.build_parser().parse_args([]), "full")) == 17

    bad = ft02.build_parser().parse_args(["--patience", "0"])
    with pytest.raises(ValueError):
        ft02.validate_args(bad, "full")


# ---------------------------------------------------------------------------
# Batch packing & genome pooling (ft_01 / ft_02 share the implementation)
# ---------------------------------------------------------------------------


def test_pack_allele_batch(ft01):
    flat, counts = ft01.pack_allele_batch([["A", "B"], ["C"]])
    assert flat == ["A", "B", "C"]
    assert counts == [2, 1]
    with pytest.raises(ValueError):
        ft01.pack_allele_batch([[], ["A"]])
    with pytest.raises(ValueError):
        ft01.pack_allele_batch([])


def test_segment_mean(ft01):
    v = np.arange(12, dtype=np.float64).reshape(6, 2)
    out = ft01.segment_mean(v, [3, 1, 2])
    assert out.shape == (3, 2)
    np.testing.assert_allclose(out[0], v[0:3].mean(axis=0))
    np.testing.assert_allclose(out[1], v[3])
    np.testing.assert_allclose(out[2], v[4:6].mean(axis=0))
    with pytest.raises(ValueError):
        ft01.segment_mean(v, [3, 3, 1])  # sum mismatch
    with pytest.raises(ValueError):
        ft01.segment_mean(v, [3, 0, 3])  # empty genome
    with pytest.raises(ValueError):
        ft01.segment_mean(v[None], [3])  # not 2-D


# ---------------------------------------------------------------------------
# ft_02 token cache: per-sequence memoization + right padding (pure logic)
# ---------------------------------------------------------------------------


class _FakeTok:
    """Callable stand-in for EsmcTokenizer: counts single-sequence calls.

    Mirrors the HF single-string contract the cache relies on: returns
    ``{"input_ids": list[int]}`` truncated to ``max_length`` when asked.
    """

    pad_token_id = 0

    def __init__(self):
        self.n_calls = 0

    def __call__(self, seq, truncation=False, max_length=None, **kwargs):
        assert isinstance(seq, str), "cached path must tokenize one sequence at a time"
        self.n_calls += 1
        ids = [(ord(c) % 31) + 1 for c in seq]  # ids in 1..31, never pad (0)
        if truncation and max_length is not None:
            ids = ids[:max_length]
        return {"input_ids": ids}


def _naive_right_pad(rows, pad_id):
    """Independent reference: pad each row position-wise to the batch max."""
    max_len = max(len(r) for r in rows)
    exp_ids, exp_mask = [], []
    for r in rows:
        row_ids, row_mask = list(r), [1] * len(r)
        while len(row_ids) < max_len:
            row_ids.append(pad_id)
            row_mask.append(0)
        exp_ids.append(row_ids)
        exp_mask.append(row_mask)
    return exp_ids, exp_mask


def test_encode_token_cache_dedupes_and_matches_reference(ft02):
    ft02._ENC_CACHE.clear()
    tok = _FakeTok()
    args = SimpleNamespace(max_length=8)
    samples = [
        {"seqs": ["MKTAYIAK", "MKTA"]},
        {"seqs": ["MKTAYIAK", "QQ"]},  # MKTAYIAK repeats across genomes
    ]
    flat, counts = ft02.pack_allele_batch([s["seqs"] for s in samples])
    rows = ft02.tokenize_allele_seqs(tok, flat, args.max_length)
    # (a) one single-sequence tokenize per unique sequence, not per occurrence
    assert tok.n_calls == 3
    assert counts == [2, 2]

    # second identical set: fully cache-served, zero new tok calls
    rows2 = ft02.tokenize_allele_seqs(tok, flat, args.max_length)
    assert tok.n_calls == 3
    assert rows2 == rows

    # (b) right-padded ids/mask equal an independent naive reference
    ids, mask = ft02.right_pad_ids(rows, tok.pad_token_id)
    exp_ids, exp_mask = _naive_right_pad(rows, tok.pad_token_id)
    assert ids == exp_ids
    assert mask == exp_mask
    max_len = max(len(r) for r in rows)
    assert [len(r) for r in ids] == [max_len] * len(rows)
    assert [len(r) for r in mask] == [max_len] * len(rows)
    # padding uses pad id + zero mask; real tokens keep mask 1
    for row_ids, row_mask, src in zip(ids, mask, rows):
        assert row_ids[: len(src)] == src
        assert row_ids[len(src):] == [tok.pad_token_id] * (max_len - len(src))
        assert row_mask == [1] * len(src) + [0] * (max_len - len(src))

    # (c) truncation: overlong sequence is cut to max_length at cache time
    ft02._ENC_CACHE.clear()
    tok2 = _FakeTok()
    long_seq = "M" * 20
    rows3 = ft02.tokenize_allele_seqs(tok2, [long_seq, "MK"], args.max_length)
    assert len(rows3[0]) == args.max_length == 8
    assert rows3[0] == tok2(long_seq, truncation=True, max_length=8)["input_ids"]
    assert rows3[1] == tok2("MK", truncation=True, max_length=8)["input_ids"]
    ids3, mask3 = ft02.right_pad_ids(rows3, tok2.pad_token_id)
    assert all(len(r) == args.max_length for r in ids3)
    assert mask3[1] == [1, 1] + [0] * (args.max_length - 2)


def test_encode_batch_cache_end_to_end():
    """encode_batch wires cache + padding + counts with real torch dtypes."""
    torch = pytest.importorskip("torch")
    ft02 = _load("ft_02_fullft_esmc300m")
    ft02._ENC_CACHE.clear()
    tok = _FakeTok()
    args = SimpleNamespace(max_length=8)
    samples = [
        {"seqs": ["MKTAYIAK", "MKTA"]},
        {"seqs": ["MKTAYIAK"]},
    ]
    ids, mask, counts = ft02.encode_batch(tok, samples, args, torch.device("cpu"))
    assert counts == [2, 1]
    assert tok.n_calls == 2  # MKTAYIAK tokenized once for two genomes
    assert ids.dtype == torch.long and mask.dtype == torch.long
    assert ids.shape == mask.shape == (3, args.max_length)
    assert ids.device.type == mask.device.type == "cpu"
    # position-wise identical to an uncached reference tokenization
    uncached = _FakeTok()
    rows = [
        uncached(seq, truncation=True, max_length=args.max_length)["input_ids"]
        for s in samples
        for seq in s["seqs"]
    ]
    exp_ids, exp_mask = _naive_right_pad(rows, tok.pad_token_id)
    assert ids.tolist() == exp_ids
    assert mask.tolist() == exp_mask


def test_pooling_forward_matches_numpy():
    """AlleleGenomeNet pooling == numpy reference (dummy backbone, no weights)."""
    torch = pytest.importorskip("torch")
    ft01 = _load("ft_01_lora_esmc600m")
    dim = 4

    class DummyBackbone(torch.nn.Module):
        def forward(self, input_ids=None, attention_mask=None):
            h = input_ids.unsqueeze(-1).float().expand(
                input_ids.shape[0], input_ids.shape[1], dim
            ).clone()
            return SimpleNamespace(last_hidden_state=h * torch.arange(1, dim + 1))

    head = torch.nn.Linear(dim, 1, bias=False)
    with torch.no_grad():
        head.weight.copy_(torch.arange(1, dim + 1, dtype=torch.float32))
    net = ft01.build_net(DummyBackbone(), head)

    ids = torch.tensor([[1, 2, 0], [3, 0, 0], [4, 5, 6]])
    mask = torch.tensor([[1, 1, 0], [1, 0, 0], [1, 1, 1]])
    counts = [2, 1]  # genome A = alleles 1-2, genome B = allele 3
    out = net(ids, mask, counts)
    assert out.shape == (2,)

    h = ids.numpy()[..., None].astype(np.float64) * np.arange(1, dim + 1)
    m = mask.numpy()[..., None].astype(np.float64)
    allele = (h * m).sum(axis=1) / np.clip(m.sum(axis=1), 1, None)
    genome = ft01.segment_mean(allele, counts)
    expected = (genome @ head.weight.detach().numpy().astype(np.float64).T).squeeze(-1)
    np.testing.assert_allclose(out.detach().numpy(), expected, rtol=1e-4, atol=1e-5)


# ---------------------------------------------------------------------------
# Allele index (real 17b contract) and label/split alignment
# ---------------------------------------------------------------------------


def _write_fixture_inputs(tmp_path: Path) -> tuple[Path, Path]:
    fasta = tmp_path / "allele_seqs.fa"
    fasta.write_text(">TEM-1 src=bldb:A-TEM-1-prot.fasta\nMKTAA\n"
                      ">KPC-2 src=bldb:A-KPC-2-prot.fasta\nMKKFF\n")
    variants = tmp_path / "amrfinder_variants.csv"
    variants.write_text(
        "genome_id,gene_symbol,element_subtype\n"
        "g1,blaTEM-1,AMR\n"
        "g1,blaTEM-1,AMR\n"      # duplicate call on same genome -> deduped
        "g1,blaKPC-2,AMR\n"
        "g2,blaNOVEL-9,AMR\n"    # allele absent from FASTA -> dropped+counted
        "g3,blaTEMp_C32T,AMR\n"  # promoter allele_id -> filtered by 17b
        "g3,gyrA,AMR\n"          # non-bla -> filtered by 17b
        "g4,blaKPC-2,AMR\n"
    )
    return variants, fasta


def test_load_allele_index(tmp_path, ft01):
    variants, fasta = _write_fixture_inputs(tmp_path)
    index, stats = ft01.load_allele_index(variants, fasta)
    # g2's only allele has no sequence -> genome absent; g3 rows filtered out
    assert set(index) == {"g1", "g4"}
    assert index["g1"] == ["MKTAA", "MKKFF"]
    assert index["g4"] == ["MKKFF"]
    assert stats["n_variant_rows"] == 5
    assert stats["n_pairs_allele_missing_in_fasta"] == 1
    assert stats["n_genomes_with_alleles"] == 2
    assert stats["n_fasta_alleles"] == 2

    with pytest.raises(FileNotFoundError):
        ft01.load_allele_index(tmp_path / "nope.csv", fasta)


def test_cell_split_and_sample_alignment(ft01):
    labels = pd.DataFrame(
        {
            "genome_id": ["g1", "g1", "g2", "g3"],
            "species": ["E", "E", "E", "E"],
            "drug": ["d1", "d2", "d1", "d1"],
            "sir": ["R", "S", "S", "R"],
        }
    )
    split = {"train_idx": np.array([0, 1, 2]), "test_idx": np.array([3])}
    tr, te = ft01.cell_split_indices(split, labels, "E", "d1")
    assert tr.tolist() == [0, 2]  # row 1 is drug d2
    assert te.tolist() == [3]

    groups = np.array(["c1", "c1", "c2", "c3"])
    allele_index = {"g1": ["AAA"], "g3": ["CCC", "DDD"]}
    samples, skipped = ft01.build_cell_samples(
        labels, np.array([0, 1, 2, 3]), groups, allele_index
    )
    assert skipped == 1  # g2 has no allele sequences
    assert [s["genome_id"] for s in samples] == ["g1", "g1", "g3"]
    assert [s["y"] for s in samples] == [1, 0, 1]  # R=1, S=0, per row
    assert samples[0]["group_id"] == "c1"
    assert samples[2]["seqs"] == ["CCC", "DDD"]


def test_group_train_valid_split(ft01):
    idx = np.arange(100)
    groups = np.array([f"g{i // 5}" for i in range(100)])  # 20 groups of 5
    tr, va = ft01.group_train_valid_split(idx, groups, 0.2, seed=42)
    assert sorted(np.concatenate([tr, va]).tolist()) == list(range(100))
    g_tr, g_va = set(groups[tr]), set(groups[va])
    assert g_va and g_tr
    assert not (g_tr & g_va), "inner split must be group-disjoint"
    tr2, va2 = ft01.group_train_valid_split(idx, groups, 0.2, seed=42)
    np.testing.assert_array_equal(va, va2)  # deterministic per seed
    with pytest.raises(ValueError):
        ft01.group_train_valid_split(idx, groups, 0.0, seed=1)
    with pytest.raises(ValueError):
        ft01.group_train_valid_split(idx, np.array(["only"] * 100), 0.5, seed=1)


def test_select_best_early_stop(ft01):
    assert ft01.select_best([0.5, 0.7], 2) == (1, False)
    assert ft01.select_best([0.5, 0.7, 0.6, 0.5], 2) == (1, True)
    assert ft01.select_best([0.9, 0.8, 0.7], 5) == (0, False)
    assert ft01.select_best([0.4, 0.5, 0.6], 1) == (2, False)  # still improving
    with pytest.raises(ValueError):
        ft01.select_best([], 1)
    with pytest.raises(ValueError):
        ft01.select_best([0.5], 0)


def test_cell_slug(ft01):
    assert ft01.cell_slug("Escherichia coli", "piperacillin/tazobactam") == (
        "escherichia-coli-piperacillin-tazobactam"
    )
    assert ft01.cell_slug("Klebsiella pneumoniae", "ceftazidime/avibactam") == (
        "klebsiella-pneumoniae-ceftazidime-avibactam"
    )


# ---------------------------------------------------------------------------
# G1 task list (all three scripts) on the real verdict table
# ---------------------------------------------------------------------------


def test_load_g1_tasks_real_table(ft01, ft02, ft03):
    for mod in (ft01, ft02, ft03):
        tasks = mod.load_g1_tasks(mod.DEFAULT_G1_COUNTS, expected=mod.EXPECTED_G1_CELLS)
        assert len(tasks) == 17
        assert tasks == sorted(tasks)
        assert ("Escherichia coli", "ampicillin") in tasks
        # CASE_ONLY cells are not tasks
        assert ("Escherichia coli", "cefpodoxime") not in tasks
    with pytest.raises(ValueError):
        ft01.load_g1_tasks(ft01.DEFAULT_G1_COUNTS, expected=16)


# ---------------------------------------------------------------------------
# ft_03 multitask label vectors + CORAL ordinal helpers
# ---------------------------------------------------------------------------


def test_build_multitask_samples(ft03):
    tasks = [("E", "d1"), ("K", "d1")]
    labels = pd.DataFrame(
        {
            "genome_id": ["g1", "g1", "g2", "g3", "g4"],
            "species": ["E", "K", "E", "E", "K"],
            "drug": ["d1", "d1", "d1", "d2", "d1"],
            "sir": ["R", "S", "S", "R", "R"],
        }
    )
    groups = np.array(["c1", "c1", "c2", "c3", "c4"])
    allele_index = {"g1": ["AAA"], "g2": ["BBB"]}  # g4 has no sequences
    samples, skipped = ft03.build_multitask_samples(
        labels, np.arange(5), groups, tasks, allele_index
    )
    # g3 only has a non-task (drug d2) row; g4 skipped for missing alleles
    assert [s["genome_id"] for s in samples] == ["g1", "g2"]
    assert skipped == 1
    g1 = samples[0]
    np.testing.assert_array_equal(g1["y"], np.array([1, 0], dtype=np.float32))
    np.testing.assert_array_equal(g1["mask"], np.array([1, 1], dtype=np.float32))
    g2 = samples[1]
    np.testing.assert_array_equal(g2["y"], np.array([0, 0], dtype=np.float32))
    np.testing.assert_array_equal(g2["mask"], np.array([1, 0], dtype=np.float32))
    assert g1["group_id"] == "c1"
    counts = ft03.observed_counts(samples, len(tasks))
    np.testing.assert_array_equal(counts, np.array([2, 1]))


def test_coral_category_probs_shape_and_validity(ft03):
    z = np.array([[-8.0, -8.0], [8.0, 8.0], [0.0, 0.0]])
    p = ft03.coral_category_probs(z)
    assert p.shape == (3, 3)
    np.testing.assert_allclose(p.sum(axis=-1), 1.0, atol=1e-9)
    assert (p >= 0).all() and (p <= 1).all()
    grades = ft03.coral_expected_grade(p)
    assert grades[0] < 0.5      # both thresholds "no" -> grade ~0
    assert grades[1] > 1.5      # both thresholds "yes" -> grade ~2
    assert 0.0 <= grades[2] <= 2.0

    # monotonicity repair: invalid increasing thresholds still yield valid probs
    p_bad = ft03.coral_category_probs(np.array([[-5.0, 5.0]]))
    assert p_bad.shape == (1, 3)
    np.testing.assert_allclose(p_bad.sum(), 1.0, atol=1e-9)
    assert (p_bad >= 0).all()

    # batched inputs keep leading dims; K-1=4 -> K=5 categories
    rng = np.random.default_rng(0)
    p3 = ft03.coral_category_probs(rng.normal(size=(2, 3, 4)))
    assert p3.shape == (2, 3, 5)
    np.testing.assert_allclose(p3.sum(axis=-1), 1.0, atol=1e-9)

    with pytest.raises(ValueError):
        ft03.coral_category_probs(np.empty((0,)))
    with pytest.raises(ValueError):
        ft03.coral_expected_grade(np.array([[1.0]]))  # K=1 invalid

    # exact grade mapping on deterministic probs
    assert ft03.coral_expected_grade(np.array([[0.0, 0.0, 1.0]]))[0] == pytest.approx(2.0)
    assert ft03.coral_expected_grade(np.array([[0.25, 0.5, 0.25]]))[0] == pytest.approx(1.0)


def test_multitask_bce_shape_and_masking():
    torch = pytest.importorskip("torch")
    ft03 = _load("ft_03_multitask_ordinal")
    torch.manual_seed(0)
    b, n_tasks = 4, 17
    logits = torch.randn(b, n_tasks)
    y = (torch.rand(b, n_tasks) > 0.5).float()
    ones = torch.ones(b, n_tasks)
    loss = ft03.multitask_bce(logits, y, ones)
    assert loss.ndim == 0 and torch.isfinite(loss)

    mask = torch.ones(b, n_tasks)
    mask[:, ::2] = 0  # half the tasks unobserved
    y_flipped = y.clone()
    y_flipped[:, ::2] = 1.0 - y_flipped[:, ::2]  # labels under mask must not matter
    loss_a = ft03.multitask_bce(logits, y_flipped, mask)
    loss_b = ft03.multitask_bce(logits, y, mask)
    assert torch.allclose(loss_a, loss_b)

    with pytest.raises(ValueError):
        ft03.multitask_bce(logits, y, torch.zeros(b, n_tasks))


def test_build_heads_shape():
    torch = pytest.importorskip("torch")
    ft03 = _load("ft_03_multitask_ordinal")
    heads = ft03.build_heads(8, 17)
    g = torch.randn(3, 8)
    out = torch.cat([head(g) for head in heads], dim=1)
    assert out.shape == (3, 17)


# ---------------------------------------------------------------------------
# Real-repo wiring: contract v2 import from 16 + real allele index
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("name", FT_SCRIPTS)
def test_verified_split_wiring(name):
    mod = _load(name)
    s16 = mod.kmer16()
    labels, _ = s16.split_module().load_labels(mod.DEFAULT_LABELS)
    sha = s16.sha256_file(mod.DEFAULT_LABELS)
    data, contract = s16.verified_split(mod.DEFAULT_SPLITS_DIR / "random.npz", labels, sha,
                                      allow_legacy_exact=True)
    assert contract["schema_version"] == 2
    assert contract["labels_sha256"] == sha
    assert str(data["labels_sha256"]) == sha
    assert "train_idx" in data and "test_idx" in data and "group_ids" in data
    assert len(data["group_ids"]) == len(labels)


def test_build_multitask_samples_on_real_split(ft03):
    s16 = ft03.kmer16()
    labels, _ = s16.split_module().load_labels(ft03.DEFAULT_LABELS)
    sha = s16.sha256_file(ft03.DEFAULT_LABELS)
    data, _ = s16.verified_split(ft03.DEFAULT_SPLITS_DIR / "random.npz", labels, sha,
                               allow_legacy_exact=True)
    group_ids = np.asarray(data["group_ids"])
    allele_index, stats = ft03.load_allele_index(
        ft03.DEFAULT_VARIANTS, ft03.DEFAULT_ALLELE_FASTA
    )
    assert stats["n_genomes_with_alleles"] > 0
    tasks = ft03.load_g1_tasks(ft03.DEFAULT_G1_COUNTS, expected=17)
    samples, skipped = ft03.build_multitask_samples(
        labels, data["train_idx"][:4000], group_ids, tasks, allele_index
    )
    assert samples, "real split slice must yield trainable genomes"
    assert skipped >= 0
    for s in samples[:20]:
        assert s["y"].shape == (17,) and s["mask"].shape == (17,)
        assert set(np.unique(s["mask"])).issubset({0.0, 1.0})
        assert s["seqs"]
    n_obs = ft03.observed_counts(samples, 17)
    assert n_obs.shape == (17,) and n_obs.sum() > 0


# ---------------------------------------------------------------------------
# D179Y/Ω-loop allele-level exclusion (study B red line, 3.6-d semantics)
# ---------------------------------------------------------------------------


def test_load_exclusion_alleles(tmp_path, ft01, ft02, ft03):
    for mod in (ft01, ft02, ft03):
        excl, stats = mod.load_exclusion_alleles(None)
        assert excl == set() and stats == {"enabled": False}
        p = tmp_path / "exclusion.csv"
        p.write_text(
            "allele,gene_family,exclusion_reason\n"
            "KPC-31,KPC,kpc_d178y_equals_ambler_d179y;omega_loop\n"
            "TEM-20,TEM,omega_loop_sequential_163_182\n"
            "KPC-31,KPC,duplicate row must dedupe\n"
        )
        excl, stats = mod.load_exclusion_alleles(p)
        assert excl == {"KPC-31", "TEM-20"}
        assert stats["enabled"] is True
        assert stats["n_excluded_alleles"] == 2
        assert len(stats["sha256"]) == 64
        with pytest.raises(FileNotFoundError):
            mod.load_exclusion_alleles(tmp_path / "missing.csv")
        empty = tmp_path / "empty.csv"
        empty.write_text("allele,gene_family\n")
        with pytest.raises(ValueError):
            mod.load_exclusion_alleles(empty)


def test_load_allele_index_exclusion_subset(tmp_path, ft01, ft02, ft03):
    for mod in (ft01, ft02, ft03):
        variants, fasta = _write_fixture_inputs(tmp_path)
        index, stats = mod.load_allele_index(variants, fasta, exclude_alleles={"KPC-2"})
        # allele-subset: g1 keeps TEM-1 (genome NOT dropped); g4 (only KPC-2) empties
        assert index == {"g1": ["MKTAA"]}
        assert stats["n_pairs_excluded"] == 2
        assert stats["n_genomes_hit_by_exclusion"] == 2
        assert stats["n_genomes_empty_after_exclusion"] == 1
        index0, stats0 = mod.load_allele_index(variants, fasta)
        assert set(index0) == {"g1", "g4"}  # default path unchanged
        assert stats0["n_pairs_excluded"] == 0


def test_exclusion_carrier_genomes(tmp_path, ft01, ft02, ft03):
    for mod in (ft01, ft02, ft03):
        variants, fasta = _write_fixture_inputs(tmp_path)
        assert mod.exclusion_carrier_genomes(variants, fasta, {"KPC-2"}) == {"g1", "g4"}
        assert mod.exclusion_carrier_genomes(variants, fasta, set()) == set()


def test_load_case_tasks_and_extra_drugs(ft03):
    cells = ft03.load_case_tasks(ft03.DEFAULT_G1_COUNTS, {"ceftazidime/avibactam"})
    assert cells == [
        ("Escherichia coli", "ceftazidime/avibactam"),
        ("Klebsiella pneumoniae", "ceftazidime/avibactam"),
    ]
    assert ft03.load_case_tasks(ft03.DEFAULT_G1_COUNTS, set()) == []
    args = ft03.build_parser().parse_args(["--extra-drugs", "ceftazidime/avibactam"])
    tasks = ft03.validate_args(args, "full")
    assert len(tasks) == ft03.EXPECTED_G1_CELLS + 2
    assert ("Klebsiella pneumoniae", "ceftazidime/avibactam") in tasks
    assert len(ft03.validate_args(ft03.build_parser().parse_args([]), "full")) == 17
    bad = ft03.build_parser().parse_args(["--extra-drugs", "no/such-drug"])
    with pytest.raises(ValueError):
        ft03.validate_args(bad, "full")
