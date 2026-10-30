"""95% allele/protein-cluster sensitivity prep (dedup95) — driver + splits.

Three layers, all on tmp files only:

1) experiments/dedup95_prepare.sh runs in a tmp repo layout against a fake
   mmseqs binary (records argv; honors the real easy-linclust contract by
   writing <prefix>_cluster.tsv) and a fake scripts/15_make_splits.py that
   records its argv — so dry-run zero-side-effects, missing-binary fail-closed,
   the <prefix>_cluster.tsv -> allele95_cluster.tsv install, the never-overwrite
   red line (complete pair reused for staged acceptance, partial pair aborts),
   the exact `--min-seq-id 0.95 --cov-mode 1 -c 0.8` invocation, tmpdir cleanup,
   and the --with-split command path into script 15 are all pinned without
   real MMseqs2 or the real data.

2) script 15 (importlib, same idiom as test_stage4_prep): the dedup95 branch
   maps cluster TSV members (allele_seqs.fa id space) to genomes through the
   17b canonical bla protein-allele rows (amrfinder_variants.csv allele_id),
   NOT the inventory sequence_id space (zero intersection with the fasta):
   connected_allele_groups reuses connected_genome_groups' union-find
   semantics, requires --cluster-tsv + --variants, freezes group_key=cluster_id
   with inputs recording the cluster/variants hashes and min_seq_id=0.95,
   keeps whole-cluster isolation, and aborts fail-closed on zero allele
   coverage — while mmseqs2_40 stays inventory-based and byte-identical.
   run_mmseqs gains the optional min_seq_id parameter with default 0.4.

3) dedup95_purged (fair-comparison sensitivity): freezes from a verified
   frozen base split (default random) whose test_idx/excluded_idx stay
   verbatim; train genomes sharing a 95% allele cluster with any test
   genome are moved to excluded. The base npz must pass its contract's
   labels_sha256 + arrays_sha256 and a genome-level partition check; the
   frozen product must pass scripts/16 verified_split end to end.

4) dedup95_balanced (preferred sensitivity): whole clusters are assigned by
   a deterministic multi-start flip + swap climb (seed 42, 128 restarts) to
   match the base split's per-(species,drug) test counts and R/S shares.
   The fixture's optimizer solution is pinned against an independent
   brute-force optimum over all 2^K cluster assignments; determinism,
   base-sha guards, zero-coverage/K<2 fail-closed, and 16 verified_split
   are covered. Old random/mmseqs2_40/dedup95/dedup95_purged tests pin the
   prior behavior unchanged.

5) genome_dedup95_purged (whole-genome near-duplicate purge): the cluster
   TSV member/rep IDs are genome_ids themselves or BV-BRC contig
   accessions whose genome is the prefix before '.con.' -- no
   variants/allele join either way. Base test_idx and base excluded rows
   stay verbatim; only train genomes sharing a whole-genome 95% cluster
   with a test genome are purged (minimal loss); genomes absent from the
   TSV stay singleton groups on their base side. Covers the direct
   genome_id mapping, the contig-accession path (cross-contig same-genome
   merge), test verbatim, minimal purge count, singletons, zero coverage,
   base arrays_sha256 and cross-side base genome fail-closed, 16
   verified_split, determinism, and the allele/whole-genome branches being
   non-interchangeable (cross-feed aborts); old dedup95_purged contract
   inputs stay pinned.

6) genome_ani99_grouped (grouped bootstrap at 99% ANI): the verified base
   partition is kept verbatim -- no purge, no row removed -- and only the
   99% whole-genome cluster roots land in group_ids (unmapped genomes stay
   singletons). Covers base element-wise identity, the purpose-gated
   validate_arrays rule (train/test cluster sharing allowed ONLY when the
   arrays carry purpose=clustered_bootstrap; absent/other purposes still
   abort), zero coverage fail-closed, the --min-seq-id 0.99 contract
   inputs, 16 verified_split with a shared cluster present, and old split
   artifacts carrying no purpose key under the unchanged strict check.

CI-light (AGENTS): stdlib at module level; numpy/pandas via importorskip.
"""

from __future__ import annotations

import importlib.util
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
pd = pytest.importorskip("pandas")

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"
EXPERIMENTS = REPO / "experiments"
PREP = "dedup95_prepare.sh"
BASH = shutil.which("bash")
assert BASH, "host lacks bash"

CLUSTER_REL = "data/processed/dedup95/allele95_cluster.tsv"
PROV_REL = "data/processed/dedup95/allele95_cluster.provenance.json"
FASTA_REL = "data/processed/allele_seqs.fa"
VARIANTS_REL = "data/processed/amrfinder_variants.csv"
LABELS_REL = "data/processed/audit_v3/labels_genome_drug.csv"
SPLIT_OUT_REL = "data/processed/splits_dedup95"
CANONICAL = "easy-linclust --min-seq-id 0.95 --cov-mode 1 -c 0.8"
FAKE_CLUSTER = "repA\tmem1\nrepA\tmem2\nrepB\tmem3\n"

# Fake mmseqs: `version` answers; `easy-linclust in prefix tmp [flags...]`
# records the flags after the three positional args and writes the native
# <prefix>_cluster.tsv, exactly like the real tool contract script 15 relies on.
FAKE_MMSEQS = r'''#!/usr/bin/env bash
if [[ "${1:-}" == "version" ]]; then
  echo "18.8cc5c-fake"
  exit 0
fi
if [[ "${1:-}" == "easy-linclust" ]]; then
  in="$2"
  prefix="$3"
  tmp="$4"
  shift 4
  if [[ -n "${FAKE_MMSEQS_ARGS:-}" ]]; then
    printf '%s\n' "$@" > "$FAKE_MMSEQS_ARGS"
  fi
  if [[ ! -s "$in" ]]; then
    echo "fake mmseqs: missing input $in" >&2
    exit 2
  fi
  if [[ "${FAKE_MMSEQS_FAIL:-}" == "1" ]]; then
    echo "fake mmseqs: injected failure" >&2
    exit 3
  fi
  mkdir -p "$tmp"
  printf 'repA\tmem1\nrepA\tmem2\nrepB\tmem3\n' > "${prefix}_cluster.tsv"
  exit 0
fi
echo "fake mmseqs: unknown command ${1:-}" >&2
exit 2
'''

# Fake script 15 for the --with-split wiring test: records argv, nothing else.
FAKE_SPLIT_RECORDER = '''import json
import os
import sys

with open(os.environ["FAKE_SPLIT_RUNS"], "a") as fh:
    fh.write(json.dumps(sys.argv[1:]) + "\\n")
'''


def _load(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / filename)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


m15 = _load("dedup95_15", "15_make_splits.py")
m16 = _load("dedup95_16", "16_kmer_baseline.py")


# ---------------------------------------------------------------- shell driver


@pytest.fixture
def repo(tmp_path: Path) -> Path:
    """Tmp repo layout with the real prep script + fake mmseqs / fake script 15."""
    root = tmp_path / "repo"
    (root / "experiments").mkdir(parents=True)
    (root / "scripts").mkdir()
    (root / "logs").mkdir()
    (root / "tmproot").mkdir()
    shutil.copy(EXPERIMENTS / PREP, root / "experiments" / PREP)
    (root / "scripts" / "15_make_splits.py").write_text(FAKE_SPLIT_RECORDER)
    inputs = {
        FASTA_REL: ">TEM-1\nMKT\n>CTX-M-15\nMKV\n",
        VARIANTS_REL: "genome_id,gene_symbol,element_subtype\n"
                      "G1,blaTEM-1,AMR\nG2,blaCTX-M-15,AMR\n",
        LABELS_REL: "genome_id,drug,sir\nG1,cefotaxime,S\nG2,cefotaxime,R\n",
    }
    for rel, content in inputs.items():
        path = root / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content)
    bin_dir = root / "fakebin"
    bin_dir.mkdir()
    fake = bin_dir / "mmseqs"
    fake.write_text(FAKE_MMSEQS)
    fake.chmod(0o755)
    return root


def run_prep(root: Path, *args: str, **extra) -> subprocess.CompletedProcess:
    env = os.environ.copy()
    env.update({
        "PATH": f"{root / 'fakebin'}{os.pathsep}{env.get('PATH', '')}",
        "CONDA_DEFAULT_ENV": "test",  # skip the conda activate block
        "PYTHON": sys.executable,
        "FAKE_MMSEQS_ARGS": str(root / "logs" / "fake_mmseqs_args.txt"),
        "FAKE_SPLIT_RUNS": str(root / "logs" / "fake_split_runs.txt"),
        "TMPDIR": str(root / "tmproot"),
    })
    env.update(extra)
    return subprocess.run(
        [BASH, str(root / "experiments" / PREP), *args],
        cwd=root, env=env, capture_output=True, text=True, timeout=120,
    )


def test_dry_run_preflight_zero_side_effects(repo: Path):
    proc = run_prep(repo, "--dry-run", "--with-split")
    assert proc.returncode == 0, proc.stderr
    assert "DRY RUN" in proc.stdout
    assert CANONICAL in proc.stdout
    assert "stage 1: would run" in proc.stdout
    assert "stage 2: would run" in proc.stdout  # --with-split requested
    # zero side effects: no out-dir, no split dir, no tmpdir usage, no fake runs
    assert not (repo / "data/processed/dedup95").exists()
    assert not (repo / SPLIT_OUT_REL).exists()
    assert not list((repo / "tmproot").iterdir())
    assert not (repo / "logs" / "fake_mmseqs_args.txt").exists()
    assert not (repo / "logs" / "fake_split_runs.txt").exists()


def test_missing_mmseqs_binary_fails(repo: Path):
    for args in (("--dry-run",), ()):
        proc = run_prep(repo, *args, PATH="/usr/bin:/bin")
        assert proc.returncode != 0
        assert "mmseqs2 binary unavailable" in proc.stderr
    assert not (repo / "data/processed/dedup95").exists()


def test_missing_input_fails_preflight(repo: Path):
    (repo / FASTA_REL).unlink()
    proc = run_prep(repo, "--dry-run")
    assert proc.returncode != 0
    assert "missing or empty required input" in proc.stderr
    proc = run_prep(repo)  # real run fails the same way, before mkdir
    assert proc.returncode != 0
    assert not (repo / "data/processed/dedup95").exists()


def test_real_run_installs_prefix_cluster_tsv_with_exact_min_id(repo: Path):
    proc = run_prep(repo)
    assert proc.returncode == 0, proc.stderr
    cluster = repo / CLUSTER_REL
    assert cluster.is_file()
    assert cluster.read_text() == FAKE_CLUSTER  # <prefix>_cluster.tsv content
    # min-seq-id exact, with cov-mode/coverage adjacency
    args = (repo / "logs" / "fake_mmseqs_args.txt").read_text().splitlines()
    i = args.index("--min-seq-id")
    assert args[i + 1] == "0.95"
    assert args[i + 2:i + 6] == ["--cov-mode", "1", "-c", "0.8"]
    # the run log spells the canonical command out
    assert CANONICAL in proc.stdout
    # temp workdir cleaned by the EXIT trap
    assert not list((repo / "tmproot").iterdir())


def test_real_run_writes_provenance_with_hashes_and_version(repo: Path):
    import hashlib

    proc = run_prep(repo)
    assert proc.returncode == 0, proc.stderr
    prov = json.loads((repo / PROV_REL).read_text())
    assert prov["min_seq_id"] == 0.95
    assert prov["canonical_command"] == CANONICAL
    assert prov["tool_version"] == "18.8cc5c-fake"
    assert "--min-seq-id" in prov["command"] and "0.95" in prov["command"]

    def sha(path: Path) -> str:
        return hashlib.sha256(path.read_bytes()).hexdigest()

    assert prov["inputs"]["fasta"] == {"path": FASTA_REL, "sha256": sha(repo / FASTA_REL)}
    assert prov["inputs"]["variants"] == {"path": VARIANTS_REL, "sha256": sha(repo / VARIANTS_REL)}
    assert prov["inputs"]["labels"] == {"path": LABELS_REL, "sha256": sha(repo / LABELS_REL)}
    assert prov["output"] == {"path": CLUSTER_REL, "sha256": sha(repo / CLUSTER_REL)}


def test_never_overwrites_and_reuses_complete_outputs(repo: Path):
    # partial pair (cluster without provenance) = failed publication -> abort
    out = repo / "data/processed/dedup95"
    out.mkdir(parents=True)
    sentinel = out / "allele95_cluster.tsv"
    sentinel.write_text("sentinel\n")
    proc = run_prep(repo)
    assert proc.returncode != 0
    assert "incomplete dedup95 outputs" in proc.stderr
    assert sentinel.read_text() == "sentinel\n"
    assert not (repo / "logs" / "fake_mmseqs_args.txt").exists()  # mmseqs never ran

    # complete pair -> stage 1 is reused, never rewritten, mmseqs never runs
    (out / "allele95_cluster.provenance.json").write_text('{"sentinel": true}\n')
    proc = run_prep(repo)
    assert proc.returncode == 0, proc.stderr
    assert "reusing existing" in proc.stdout
    assert sentinel.read_text() == "sentinel\n"
    assert (out / "allele95_cluster.provenance.json").read_text() == '{"sentinel": true}\n'
    assert not (repo / "logs" / "fake_mmseqs_args.txt").exists()


def test_mmseqs_failure_fails_closed_and_cleans_tmp(repo: Path):
    proc = run_prep(repo, FAKE_MMSEQS_FAIL="1")
    assert proc.returncode != 0
    assert "easy-linclust failed" in proc.stderr
    assert not (repo / CLUSTER_REL).exists()
    assert not (repo / PROV_REL).exists()
    assert not list((repo / "tmproot").iterdir())


def test_with_split_runs_script15_with_expected_path_and_args(repo: Path):
    proc = run_prep(repo, "--with-split")
    assert proc.returncode == 0, proc.stderr
    runs = (repo / "logs" / "fake_split_runs.txt").read_text().splitlines()
    assert len(runs) == 1
    # cwd=repo + relative path: only the tmp repo's scripts/15_make_splits.py
    # exists at that path, so a recorded run proves the invocation path too.
    assert json.loads(runs[0]) == [
        "--labels", LABELS_REL,
        "--out-dir", SPLIT_OUT_REL,
        "--splits", "dedup95",
        "--cluster-tsv", CLUSTER_REL,
        "--variants", VARIANTS_REL,
    ]


def test_dry_run_never_executes_split_stage(repo: Path):
    proc = run_prep(repo, "--dry-run", "--with-split")
    assert proc.returncode == 0, proc.stderr
    assert "stage 2: would run" in proc.stdout
    assert not (repo / "logs" / "fake_split_runs.txt").exists()


# ---------------------------------------------------------------- script 15 side


def _write_labels(path: Path) -> None:
    rows = [{
        "genome_id": f"G{i:02d}",
        "species": "Escherichia coli" if i <= 5 else "Klebsiella pneumoniae",
        "families": "TEM" if i % 2 else "CTX-M",
        "collection_year": "2015",
        "holdout_reason": "",
        "drug": "cefotaxime",
        "sir": "S" if i % 3 else "R",
    } for i in range(1, 11)]
    pd.DataFrame(rows).to_csv(path, index=False)


@pytest.fixture
def fx(tmp_path: Path) -> dict[str, Path]:
    """10 genomes; allele clusters A(TEM)=G01-04, B(CTX-M)=G05-08, C(SHV)=G09-10.

    variants rows use the real amrfinder schema (gene_symbol/element_subtype)
    including a POINT call and a promoter row that protein_allele_rows must
    drop; the dedup95 cluster TSV members are allele_ids (the allele_seqs.fa
    id space). cluster_seq is the isomorphic sequence_id-space TSV +
    inventory pair that only mmseqs2_40 consumes.
    """
    labels = tmp_path / "labels.csv"
    _write_labels(labels)
    variants = tmp_path / "amrfinder_variants.csv"
    pd.DataFrame([
        {"genome_id": "G01", "gene_symbol": "blaTEM-1", "element_subtype": "AMR"},
        {"genome_id": "G02", "gene_symbol": "blaTEM-1", "element_subtype": "AMR"},
        {"genome_id": "G03", "gene_symbol": "blaTEM-101", "element_subtype": "AMR"},
        {"genome_id": "G04", "gene_symbol": "blaTEM-102", "element_subtype": "AMR"},
        {"genome_id": "G05", "gene_symbol": "blaCTX-M-15", "element_subtype": "AMR"},
        {"genome_id": "G06", "gene_symbol": "blaCTX-M-2", "element_subtype": "AMR"},
        {"genome_id": "G07", "gene_symbol": "blaCTX-M-32", "element_subtype": "AMR"},
        {"genome_id": "G08", "gene_symbol": "blaCTX-M-27", "element_subtype": "AMR"},
        {"genome_id": "G09", "gene_symbol": "blaSHV-1", "element_subtype": "AMR"},
        {"genome_id": "G10", "gene_symbol": "blaSHV-12", "element_subtype": "AMR"},
        # decoys: POINT mutation / promoter / non-bla rows are not alleles
        {"genome_id": "G01", "gene_symbol": "blaSHV_C-112A", "element_subtype": "POINT"},
        {"genome_id": "G02", "gene_symbol": "blaTEMp_C32T", "element_subtype": "AMR"},
        {"genome_id": "G03", "gene_symbol": "gyrA", "element_subtype": "AMR"},
    ]).to_csv(variants, index=False)
    inventory = tmp_path / "inventory.csv"  # only mmseqs2_40 consumes this
    pd.DataFrame({"genome_id": [f"G{i:02d}" for i in range(1, 11)],
                  "sequence_id": [f"s{i}" for i in range(1, 11)]}).to_csv(inventory, index=False)
    cluster = tmp_path / "allele95_cluster.tsv"
    cluster.write_text(
        "repA\tTEM-1\nrepA\tTEM-101\nrepA\tTEM-102\n"
        "repB\tCTX-M-15\nrepB\tCTX-M-2\nrepB\tCTX-M-32\nrepB\tCTX-M-27\n"
        "repC\tSHV-1\nrepC\tSHV-12\n")
    cluster_seq = tmp_path / "mmseqs40_cluster.tsv"
    cluster_seq.write_text(
        "".join(f"repA\ts{i}\n" for i in range(1, 5))
        + "".join(f"repB\ts{i}\n" for i in range(5, 9))
        + "repC\ts9\nrepC\ts10\n")
    return {"labels": labels, "variants": variants, "inventory": inventory,
            "cluster": cluster, "cluster_seq": cluster_seq, "out": tmp_path / "splits"}


def _freeze(fx, split: str, out_name: str = "splits", extra=()) -> int:
    return m15.main([
        "--labels", str(fx["labels"]), "--out-dir", str(fx["out"].parent / out_name),
        "--splits", split, "--cluster-tsv", str(fx["cluster"]),
        "--variants", str(fx["variants"]), "--inventory", str(fx["inventory"]), *extra,
    ])


def test_dedup95_contract_group_key_and_isolation(fx):
    assert _freeze(fx, "dedup95") == 0
    contract = json.loads((fx["out"] / "dedup95.json").read_text())
    assert contract["group_key"] == "cluster_id"
    assert contract["inputs"]["min_seq_id"] == 0.95
    assert contract["inputs"]["cluster_tsv"] == m15.sha256_file(fx["cluster"])
    assert contract["inputs"]["variants"] == m15.sha256_file(fx["variants"])
    assert set(contract["inputs"]) == {"cluster_tsv", "variants", "min_seq_id"}

    idx = pd.read_csv(fx["out"] / "dedup95.csv", dtype=str, keep_default_na=False)
    sides = dict(zip(idx.genome_id, idx.split, strict=True))
    assert sides == {**{f"G{i:02d}": "train" for i in range(1, 9)},
                     "G09": "test", "G10": "test"}
    for cid in idx.group_id.unique():  # whole clusters stay on one side
        assert idx[idx.group_id == cid].split.nunique() == 1

    with np.load(fx["out"] / "dedup95.npz", allow_pickle=False) as d:
        group_ids = d["group_ids"].tolist()
        assert group_ids == ["G01"] * 4 + ["G05"] * 4 + ["G09"] * 2
        assert not set(d["group_ids"][d["train_idx"]]) & set(d["group_ids"][d["test_idx"]])

    report = json.loads((fx["out"] / "availability.json").read_text())
    assert report["splits"]["dedup95"]["status"] == "READY"
    assert report["benchmark_ready"] is False  # dedup95 is not one of ALL_SPLITS
    assert _freeze(fx, "dedup95") == 0  # frozen compare-before-write


def test_connected_allele_groups_canonical_filter_and_unmapped():
    """Union-find over allele clusters; canonical row filter; unmapped genomes."""
    var = pd.DataFrame([
        {"genome_id": "G1", "gene_symbol": "blaTEM-1", "element_subtype": "AMR"},
        {"genome_id": "G2", "gene_symbol": "blaTEM-102", "element_subtype": "AMR"},
        {"genome_id": "G3", "gene_symbol": "blaCTX-M-15", "element_subtype": "AMR"},
        {"genome_id": "G4", "gene_symbol": "blaSHV_C-112A", "element_subtype": "POINT"},
        {"genome_id": "G5", "gene_symbol": "blaTEMp_C32T", "element_subtype": "AMR"},
        {"genome_id": "G6", "gene_symbol": "gyrA", "element_subtype": "AMR"},
    ])
    clusters = {"TEM-1": "repA", "TEM-102": "repA", "CTX-M-15": "repB"}
    groups = m15.connected_allele_groups(var, clusters, {f"G{i}" for i in range(1, 7)})
    assert groups["G1"] == groups["G2"] != groups["G3"]  # union per allele cluster
    assert set(groups) == {"G1", "G2", "G3"}  # POINT/promoter/non-bla stay unmapped


def test_dedup95_zero_allele_coverage_fails_closed(fx, tmp_path: Path):
    """A sequence_id-style TSV (wrong id space) aborts instead of splitting nothing."""
    bad = tmp_path / "seqid_cluster.tsv"
    bad.write_text("".join(f"repA\tG{i:02d}|c1|1|300|blaTEM-1\n" for i in range(1, 5)))
    args = ["--labels", str(fx["labels"]), "--out-dir", str(tmp_path / "zc"),
            "--splits", "dedup95", "--cluster-tsv", str(bad),
            "--variants", str(fx["variants"])]
    with pytest.raises(ValueError, match="cover no development genome"):
        m15.main(args)
    assert m15.main([*args, "--allow-unavailable"]) == 0
    report = json.loads((tmp_path / "zc" / "availability.json").read_text())
    status = report["splits"]["dedup95"]
    assert status["status"] == "UNAVAILABLE"
    assert "cover no development genome" in status["reason"]
    assert not (tmp_path / "zc" / "dedup95.npz").exists()


def test_dedup95_requires_cluster_tsv_and_variants(fx):
    args = ["--labels", str(fx["labels"]), "--out-dir", str(fx["out"].parent / "mm"),
            "--splits", "dedup95"]
    with pytest.raises(ValueError, match="dedup95"):
        m15.main(args)
    assert m15.main([*args, "--allow-unavailable"]) == 0
    report = json.loads((fx["out"].parent / "mm" / "availability.json").read_text())
    status = report["splits"]["dedup95"]
    assert status["status"] == "UNAVAILABLE"
    assert "--cluster-tsv" in status["reason"] and "--variants" in status["reason"]

    # an explicit missing --variants file also fails closed
    missing = fx["out"].parent / "nope_variants.csv"
    with pytest.raises(ValueError, match="dedup95"):
        m15.main([*args, "--cluster-tsv", str(fx["cluster"]), "--variants", str(missing)])


def test_dedup95_matches_mmseqs2_40_and_leaves_40_contract_unchanged(fx):
    """Isomorphic allele- vs sequence-space groupings freeze identical arrays;
    mmseqs2_40 stays inventory-based and its contract gains nothing."""
    assert _freeze(fx, "mmseqs2_40", out_name="splits40",
                   extra=["--cluster-tsv", str(fx["cluster_seq"])]) == 0
    assert _freeze(fx, "dedup95") == 0
    with np.load(fx["out"].parent / "splits40" / "mmseqs2_40.npz", allow_pickle=False) as a, \
            np.load(fx["out"] / "dedup95.npz", allow_pickle=False) as b:
        assert set(a.files) == set(b.files)
        assert all(np.array_equal(a[k], b[k]) for k in a.files)

    old = json.loads((fx["out"].parent / "splits40" / "mmseqs2_40.json").read_text())
    assert set(old["inputs"]) == {"cluster_tsv", "inventory"}  # no min_seq_id leak
    assert old["group_key"] == "cluster_id" and old["purpose"] == "diagnostic"
    new = json.loads((fx["out"] / "dedup95.json").read_text())
    assert set(new["inputs"]) == {"cluster_tsv", "variants", "min_seq_id"}
    assert new["inputs"]["cluster_tsv"] == m15.sha256_file(fx["cluster"])


def test_run_mmseqs_min_seq_id_default_and_override(tmp_path: Path, monkeypatch):
    fake = tmp_path / "mmseqs"
    fake.write_text(FAKE_MMSEQS)
    fake.chmod(0o755)
    args_log = tmp_path / "mmseqs_args.txt"
    monkeypatch.setenv("FAKE_MMSEQS_ARGS", str(args_log))
    fasta = tmp_path / "in.fa"
    fasta.write_text(">s1\nMKT\n")
    work = tmp_path / "work"
    work.mkdir()

    out40 = tmp_path / "out40.tsv"
    m15.run_mmseqs(fasta, out40, mmseqs_bin=str(fake), workdir=str(work))
    args = args_log.read_text().splitlines()
    assert args[args.index("--min-seq-id") + 1] == "0.4"  # default unchanged
    assert out40.read_text() == FAKE_CLUSTER  # <prefix>_cluster.tsv contract
    assert not list(work.iterdir())  # TemporaryDirectory cleaned

    out95 = tmp_path / "out95.tsv"
    m15.run_mmseqs(fasta, out95, mmseqs_bin=str(fake), workdir=str(work), min_seq_id=0.95)
    args = args_log.read_text().splitlines()
    assert args[args.index("--min-seq-id") + 1] == "0.95"

    with pytest.raises(ValueError, match="unavailable"):
        m15.run_mmseqs(fasta, tmp_path / "nope.tsv", mmseqs_bin=str(tmp_path / "absent"))


# ---------------------------------------------------------------- dedup95_purged


def _freeze_random_base(fx) -> Path:
    base = fx["out"].parent / "base_splits"
    assert m15.main(["--labels", str(fx["labels"]), "--out-dir", str(base),
                     "--splits", "random"]) == 0
    return base


def _load_npz(path: Path) -> dict:
    with np.load(path, allow_pickle=False) as d:
        return {k: d[k].copy() for k in d.files}


def _craft_purge_cluster(fx, test_g: set, train_g: set, path: Path) -> dict:
    """TSV where one train genome's allele shares a cluster with a test genome."""
    var = pd.read_csv(fx["variants"], dtype=str, keep_default_na=False)
    rows = m15.allele_module().protein_allele_rows(var)
    allele_of = dict(zip(rows.genome_id, rows.allele_id, strict=True))
    shared = {allele_of[sorted(test_g)[0]], allele_of[sorted(train_g)[0]]}
    text = "".join(f"repX\t{a}\n" for a in sorted(shared))
    text += "".join(f"{a}\t{a}\n" for a in sorted(set(allele_of.values()) - shared))
    path.write_text(text)
    return {"var": var, "clusters": m15.load_cluster_tsv(path)}


def _purged_args(fx, base_dir: Path, cluster: Path, out_name: str = "purged"):
    return ["--labels", str(fx["labels"]), "--out-dir", str(fx["out"].parent / out_name),
            "--splits", "dedup95_purged", "--cluster-tsv", str(cluster),
            "--variants", str(fx["variants"]), "--base-split-dir", str(base_dir)]


def test_dedup95_purged_keeps_test_and_purges_shared_clusters(fx):
    base_dir = _freeze_random_base(fx)
    base = _load_npz(base_dir / "random.npz")
    row_g = pd.read_csv(fx["labels"], dtype=str, keep_default_na=False).genome_id.tolist()
    test_g = {row_g[r] for r in base["test_idx"].tolist()}
    train_g = {row_g[r] for r in base["train_idx"].tolist()}
    cluster = fx["out"].parent / "purge_cluster.tsv"
    crafted = _craft_purge_cluster(fx, test_g, train_g, cluster)

    # independent purge expectation (never derived from the implementation)
    groups = m15.connected_allele_groups(crafted["var"], crafted["clusters"], set(row_g))
    test_roots = {groups[g] for g in test_g if g in groups}
    expect_purged = {g for g in train_g if g in groups and groups[g] in test_roots}
    assert expect_purged  # the crafted overlap guarantees at least one purge
    purged_rows = {r for r, g in enumerate(row_g) if g in expect_purged}

    base_npz = base_dir / "random.npz"
    base_bytes = base_npz.read_bytes()
    args = _purged_args(fx, base_dir, cluster)
    assert m15.main(args) == 0
    assert base_npz.read_bytes() == base_bytes  # base arrays immutable

    purged = _load_npz(fx["out"].parent / "purged" / "dedup95_purged.npz")
    assert np.array_equal(purged["test_idx"], base["test_idx"])  # test set verbatim
    assert set(purged["excluded_idx"].tolist()) \
        == set(base["excluded_idx"].tolist()) | purged_rows
    assert set(purged["train_idx"].tolist()) == set(base["train_idx"].tolist()) - purged_rows
    assert len(purged["train_idx"]) == len(base["train_idx"]) - len(purged_rows)

    # no surviving train genome shares a cluster root with the test genomes
    train_g2 = {row_g[r] for r in purged["train_idx"].tolist()}
    assert not ({groups[g] for g in train_g2 if g in groups} & test_roots)
    # group ids: covered genomes get the canonical root, unmapped stay independent
    gids = purged["group_ids"].astype(str)
    assert not (set(gids[purged["train_idx"]]) & set(gids[purged["test_idx"]]))
    for g, gid in zip(row_g, gids, strict=True):
        assert gid == (groups[g] if g in groups else g)

    contract = json.loads((fx["out"].parent / "purged" / "dedup95_purged.json").read_text())
    assert contract["group_key"] == "cluster_id" and contract["purpose"] == "diagnostic"
    assert contract["labels_sha256"] == m15.sha256_file(fx["labels"])
    base_contract = json.loads((base_dir / "random.json").read_text())
    assert contract["inputs"] == {
        "base_split": "random",
        "base_arrays_sha256": base_contract["arrays_sha256"],
        "cluster_tsv": m15.sha256_file(cluster),
        "variants": m15.sha256_file(fx["variants"]),
        "min_seq_id": 0.95,
    }
    assert m15.main(args) == 0  # frozen compare-before-write
    # the base random freeze is still intact and re-verifiable afterwards
    assert m15.main(["--labels", str(fx["labels"]), "--out-dir", str(base_dir),
                     "--splits", "random"]) == 0


def test_dedup95_purged_base_verification_fails_closed(fx, tmp_path: Path):
    base_dir = _freeze_random_base(fx)
    args = _purged_args(fx, base_dir, fx["cluster"])

    empty = tmp_path / "empty_dir"
    empty.mkdir()
    with pytest.raises(ValueError, match="needs frozen base split"):
        m15.main([*args, "--base-split", "nope", "--base-split-dir", str(empty)])

    # tampered base arrays (contract not updated) -> arrays_sha256 abort
    base_npz = base_dir / "random.npz"
    backup = tmp_path / "random_backup.npz"
    shutil.copy(base_npz, backup)
    tampered = _load_npz(base_npz)
    tampered["group_ids"][0] = "tampered"
    np.savez(base_npz, **tampered)
    with pytest.raises(ValueError, match="arrays_sha256 mismatch"):
        m15.main(args)
    shutil.copy(backup, base_npz)  # byte-identical restore
    assert m15.main(args) == 0

    # labels drift vs the frozen base -> contract mismatch abort
    bad_labels = tmp_path / "labels_bad.csv"
    lab = pd.read_csv(fx["labels"], dtype=str, keep_default_na=False)
    lab.loc[0, "sir"] = "R" if lab.loc[0, "sir"] == "S" else "S"
    lab.to_csv(bad_labels, index=False)
    with pytest.raises(ValueError, match="base contract does not match"):
        m15.main(["--labels", str(bad_labels), "--out-dir", str(fx["out"].parent / "badlab"),
                  "--splits", "dedup95_purged", "--cluster-tsv", str(fx["cluster"]),
                  "--variants", str(fx["variants"]), "--base-split-dir", str(base_dir)])


def test_dedup95_purged_zero_allele_coverage_fails_closed(fx, tmp_path: Path):
    base_dir = _freeze_random_base(fx)
    bad = tmp_path / "seqid_cluster.tsv"
    bad.write_text("".join(f"repA\tG{i:02d}|c1|1|300|blaTEM-1\n" for i in range(1, 5)))
    args = _purged_args(fx, base_dir, bad, out_name="zc")
    with pytest.raises(ValueError, match="cover no development genome"):
        m15.main(args)
    assert m15.main([*args, "--allow-unavailable"]) == 0
    report = json.loads((fx["out"].parent / "zc" / "availability.json").read_text())
    assert report["splits"]["dedup95_purged"]["status"] == "UNAVAILABLE"
    assert not (fx["out"].parent / "zc" / "dedup95_purged.npz").exists()


def test_dedup95_purged_passes_16_verified_split(fx):
    base_dir = _freeze_random_base(fx)
    base = _load_npz(base_dir / "random.npz")
    row_g = pd.read_csv(fx["labels"], dtype=str, keep_default_na=False).genome_id.tolist()
    cluster = fx["out"].parent / "purge_cluster.tsv"
    _craft_purge_cluster(fx, {row_g[r] for r in base["test_idx"].tolist()},
                         {row_g[r] for r in base["train_idx"].tolist()}, cluster)
    assert m15.main(_purged_args(fx, base_dir, cluster)) == 0

    labels_df, _ = m15.load_labels(fx["labels"])
    data, contract = m16.verified_split(
        fx["out"].parent / "purged" / "dedup95_purged.npz", labels_df,
        m15.sha256_file(fx["labels"]))
    assert contract["schema_version"] == 2 and contract["group_key"] == "cluster_id"
    assert data["train_idx"].size > 0 and data["test_idx"].size > 0
    m15.validate_arrays(labels_df, data)  # verified_split already ran this; explicit


def test_dedup95_purged_availability_and_benchmark_untouched(fx):
    base_dir = _freeze_random_base(fx)
    assert m15.main(_purged_args(fx, base_dir, fx["cluster"])) == 0
    report = json.loads((fx["out"].parent / "purged" / "availability.json").read_text())
    assert set(report["splits"]) == {"dedup95_purged"}
    assert report["splits"]["dedup95_purged"]["status"] == "READY"
    assert report["benchmark_ready"] is False
    assert m15.ALL_SPLITS == ("random", "genome_clonal", "family", "time")


# ---------------------------------------------------------------- dedup95_balanced


def _balanced_args(fx, base_dir: Path, cluster: Path, out_name: str = "balanced"):
    return ["--labels", str(fx["labels"]), "--out-dir", str(fx["out"].parent / out_name),
            "--splits", "dedup95_balanced", "--cluster-tsv", str(cluster),
            "--variants", str(fx["variants"]), "--base-split-dir", str(base_dir)]


def _rebuild_cluster_matrices(fx, cluster: Path):
    """Test-side rebuild of Cmat/Rmat/cells/groups (independent of the branch)."""
    labels = pd.read_csv(fx["labels"], dtype=str, keep_default_na=False)
    var = pd.read_csv(fx["variants"], dtype=str, keep_default_na=False)
    groups = m15.connected_allele_groups(var, m15.load_cluster_tsv(cluster), set(labels.genome_id))
    roots = sorted({groups.get(g, g) for g in labels.genome_id})
    root_ix = {r: i for i, r in enumerate(roots)}
    cells = sorted(set(zip(labels.species, labels.drug)))
    cell_ix = {c: j for j, c in enumerate(cells)}
    Cmat = np.zeros((len(roots), len(cells)))
    Rmat = np.zeros((len(roots), len(cells)))
    for row in labels.itertuples():
        k = root_ix[groups.get(row.genome_id, row.genome_id)]
        j = cell_ix[(row.species, row.drug)]
        Cmat[k, j] += 1
        if row.sir == "R":
            Rmat[k, j] += 1
    return labels, Cmat, Rmat, cells, groups


def _brute_force_optimum(Cmat, Rmat, n_t, r_t):
    """Independent optimum over every two-sided cluster assignment (K small)."""
    best = np.inf
    for m in range(1, 2 ** len(Cmat) - 1):
        mask = np.array([(m >> i) & 1 for i in range(len(Cmat))], dtype=bool)
        obj = m15.balanced_objective(Cmat[mask].sum(axis=0), Rmat[mask].sum(axis=0), n_t, r_t)
        best = min(best, obj)
    return best


def test_dedup95_balanced_optimal_whole_clusters_and_not_base_copy(fx):
    base_dir = _freeze_random_base(fx)
    base = _load_npz(base_dir / "random.npz")
    labels = pd.read_csv(fx["labels"], dtype=str, keep_default_na=False)
    row_g = labels.genome_id.tolist()
    test_g = {row_g[r] for r in base["test_idx"].tolist()}
    train_g = {row_g[r] for r in base["train_idx"].tolist()}
    # crafted shared cluster spans the base sides -> balanced test != base test
    cluster = fx["out"].parent / "purge_cluster.tsv"
    _craft_purge_cluster(fx, test_g, train_g, cluster)

    labels, Cmat, Rmat, cells, _ = _rebuild_cluster_matrices(fx, cluster)
    n_cells = len(cells)
    cell_of = {c: j for j, c in enumerate(cells)}
    row_cell = np.array([cell_of[(s, d)] for s, d in zip(labels.species, labels.drug)])
    row_is_r = labels.sir.eq("R").to_numpy()
    base_test_rows = sorted(base["test_idx"].tolist())
    n_t = np.bincount(row_cell[base_test_rows], minlength=n_cells)
    r_t = np.bincount(row_cell[base_test_rows][row_is_r[base_test_rows]], minlength=n_cells)
    optimum = _brute_force_optimum(Cmat, Rmat, n_t, r_t)

    args = _balanced_args(fx, base_dir, cluster)
    assert m15.main(args) == 0
    out = fx["out"].parent / "balanced"
    bal = _load_npz(out / "dedup95_balanced.npz")
    contract = json.loads((out / "dedup95_balanced.json").read_text())
    opt = contract["optimization"]

    # optimality: frozen solution equals the brute-force optimum; never worse
    # than its own constructive start
    assert opt["objective_final"] == pytest.approx(optimum, abs=1e-9)
    assert opt["objective_final"] <= opt["objective_initial"]
    assert opt["algorithm"] == "greedy_multi_start_flip_swap_climb"
    assert opt["restarts"] == 128 and opt["seed"] == 42 and opt["iterations"] >= 0

    # whole clusters never span sides
    idx = pd.read_csv(out / "dedup95_balanced.csv", dtype=str, keep_default_na=False)
    for cid in idx.group_id.unique():
        assert idx[idx.group_id == cid].split.nunique() == 1
    gids = bal["group_ids"].astype(str)
    assert not (set(gids[bal["train_idx"]]) & set(gids[bal["test_idx"]]))

    # test is not a copy of the base test assignment
    assert not np.array_equal(bal["test_idx"], base["test_idx"])
    # train coverage stays near the base (no purged-style shrink)
    assert len(bal["train_idx"]) + len(bal["test_idx"]) + len(bal["excluded_idx"]) == len(labels)
    assert len(bal["train_idx"]) > 0.5 * len(base["train_idx"])

    # per-cell deviations match an independent recomputation
    test_genomes = set(idx[idx.split == "test"].genome_id)
    in_test = labels.genome_id.isin(test_genomes).to_numpy()
    cn = np.bincount(row_cell[in_test], minlength=n_cells)
    cr = np.bincount(row_cell[in_test][row_is_r[in_test]], minlength=n_cells)
    pos = n_t > 0
    assert opt["cell_count_max_rel_dev"] == pytest.approx(
        float(np.max(np.abs(cn - n_t) / np.maximum(n_t, 1.0))))
    assert opt["cell_rs_max_abs_dev"] == pytest.approx(
        float(np.max(np.abs(cr[pos] / np.maximum(cn[pos], 1.0) - r_t[pos] / n_t[pos]))))
    assert opt["test_fraction_target"] == pytest.approx(len(base_test_rows) / len(labels))
    assert abs(opt["test_fraction_actual"] - opt["test_fraction_target"]) \
        <= Cmat.sum(axis=1).max() / len(labels)

    base_contract = json.loads((base_dir / "random.json").read_text())
    assert contract["group_key"] == "cluster_id" and contract["purpose"] == "diagnostic"
    assert contract["inputs"] == {
        "base_split": "random",
        "base_arrays_sha256": base_contract["arrays_sha256"],
        "cluster_tsv": m15.sha256_file(cluster),
        "variants": m15.sha256_file(fx["variants"]),
        "min_seq_id": 0.95,
    }
    assert m15.main(args) == 0  # frozen compare-before-write


def test_dedup95_balanced_deterministic(fx):
    base_dir = _freeze_random_base(fx)
    assert m15.main(_balanced_args(fx, base_dir, fx["cluster"], out_name="bal1")) == 0
    assert m15.main(_balanced_args(fx, base_dir, fx["cluster"], out_name="bal2")) == 0
    a = _load_npz(fx["out"].parent / "bal1" / "dedup95_balanced.npz")
    b = _load_npz(fx["out"].parent / "bal2" / "dedup95_balanced.npz")
    assert all(np.array_equal(a[k], b[k]) for k in a)
    ca = json.loads((fx["out"].parent / "bal1" / "dedup95_balanced.json").read_text())
    cb = json.loads((fx["out"].parent / "bal2" / "dedup95_balanced.json").read_text())
    assert ca == cb  # byte-stable contract incl. the optimization record


def test_dedup95_balanced_fail_closed(fx, tmp_path: Path):
    base_dir = _freeze_random_base(fx)
    args = _balanced_args(fx, base_dir, fx["cluster"], out_name="bal_fail")

    base_npz = base_dir / "random.npz"
    backup = tmp_path / "random_backup.npz"
    shutil.copy(base_npz, backup)
    tampered = _load_npz(base_npz)
    tampered["group_ids"][0] = "tampered"
    np.savez(base_npz, **tampered)
    with pytest.raises(ValueError, match="arrays_sha256 mismatch"):
        m15.main(args)
    shutil.copy(backup, base_npz)

    bad = tmp_path / "seqid_cluster.tsv"
    bad.write_text("".join(f"repA\tG{i:02d}|c1|1|300|blaTEM-1\n" for i in range(1, 5)))
    with pytest.raises(ValueError, match="cover no development genome"):
        m15.main(_balanced_args(fx, base_dir, bad, out_name="bal_zc"))

    one = tmp_path / "one_cluster.tsv"
    rows = m15.allele_module().protein_allele_rows(
        pd.read_csv(fx["variants"], dtype=str, keep_default_na=False))
    one.write_text("".join(f"repZ\t{a}\n" for a in sorted(set(rows.allele_id))))
    with pytest.raises(ValueError, match="at least two allele clusters"):
        m15.main(_balanced_args(fx, base_dir, one, out_name="bal_one"))


def test_dedup95_balanced_passes_16_verified_split(fx):
    base_dir = _freeze_random_base(fx)
    assert m15.main(_balanced_args(fx, base_dir, fx["cluster"])) == 0
    labels_df, _ = m15.load_labels(fx["labels"])
    data, contract = m16.verified_split(
        fx["out"].parent / "balanced" / "dedup95_balanced.npz", labels_df,
        m15.sha256_file(fx["labels"]))
    assert contract["schema_version"] == 2 and contract["group_key"] == "cluster_id"
    assert "optimization" in contract
    assert data["train_idx"].size > 0 and data["test_idx"].size > 0


def test_dedup95_balanced_preserves_base_excluded(fx, tmp_path: Path):
    """time-style base: excluded rows (missing year) stay excluded verbatim
    and never re-enter train/test to inflate coverage."""
    labels = pd.read_csv(fx["labels"], dtype=str, keep_default_na=False)
    years = {f"G{i:02d}": "2015" for i in range(1, 8)}
    years.update({"G08": "2019", "G09": "2019", "G10": ""})  # G10 missing year
    labels["collection_year"] = labels.genome_id.map(years)
    gap_labels = tmp_path / "labels_gap.csv"
    labels.to_csv(gap_labels, index=False)

    base_dir = tmp_path / "base_time"
    assert m15.main(["--labels", str(gap_labels), "--out-dir", str(base_dir),
                     "--splits", "time"]) == 0
    base = _load_npz(base_dir / "time.npz")
    row_g = labels.genome_id.tolist()
    assert [row_g[r] for r in base["excluded_idx"].tolist()] == ["G10"]
    test_g = {row_g[r] for r in base["test_idx"].tolist()}      # G08, G09
    train_g = {row_g[r] for r in base["train_idx"].tolist()}    # G01..G07

    # crafted shared cluster spans the base train/test sides (G01 with G08)
    cluster = tmp_path / "purge_cluster.tsv"
    _craft_purge_cluster(fx, test_g, train_g, cluster)
    args = ["--labels", str(gap_labels), "--out-dir", str(tmp_path / "balanced_gap"),
            "--splits", "dedup95_balanced", "--cluster-tsv", str(cluster),
            "--variants", str(fx["variants"]), "--base-split", "time",
            "--base-split-dir", str(base_dir)]
    assert m15.main(args) == 0
    out = tmp_path / "balanced_gap"
    bal = _load_npz(out / "dedup95_balanced.npz")
    contract = json.loads((out / "dedup95_balanced.json").read_text())

    # excluded rows preserved element-wise; never in train/test
    assert np.array_equal(bal["excluded_idx"], base["excluded_idx"])
    excluded_rows = set(bal["excluded_idx"].tolist())
    assert not (excluded_rows & set(bal["train_idx"].tolist()))
    assert not (excluded_rows & set(bal["test_idx"].tolist()))
    assert "G10" not in set(row_g[r] for r in bal["train_idx"].tolist())
    assert "G10" not in set(row_g[r] for r in bal["test_idx"].tolist())
    # allocation covers exactly the base train+test (alloc) rows
    assert len(bal["train_idx"]) + len(bal["test_idx"]) == \
        len(base["train_idx"]) + len(base["test_idx"]) == 9

    # whole clusters never span sides; test is not a copy of the base test
    idx = pd.read_csv(out / "dedup95_balanced.csv", dtype=str, keep_default_na=False)
    for cid in idx.group_id.unique():
        assert idx[idx.group_id == cid].split.nunique() == 1
    assert not np.array_equal(bal["test_idx"], base["test_idx"])
    # fractions are computed over the allocatable pool (9 rows), not all rows
    assert contract["optimization"]["test_fraction_target"] == pytest.approx(2 / 9)
    assert contract["optimization"]["test_fraction_actual"] == pytest.approx(
        len(bal["test_idx"]) / 9)


# --------------------------------------------------- genome_dedup95_purged


def _genome_purge_args(fx, base_dir: Path, cluster: Path, out_name: str = "gpurged"):
    """No --variants: the whole-genome branch maps genome_id members directly."""
    return ["--labels", str(fx["labels"]), "--out-dir", str(fx["out"].parent / out_name),
            "--splits", "genome_dedup95_purged", "--cluster-tsv", str(cluster),
            "--base-split-dir", str(base_dir)]


def _craft_genome_cluster(test_g: set, train_g: set, all_g, path: Path, drop=None):
    """Whole-genome TSV: one shared cluster (test rep + train member), self
    clusters for the rest, and `drop` genomes omitted (unmapped singletons).
    Returns the train genome that must be purged."""
    drop = set() if drop is None else set(drop)
    shared_rep = sorted(test_g)[0]
    shared_member = sorted(train_g)[0]
    lines = [f"{shared_rep}\t{shared_rep}", f"{shared_rep}\t{shared_member}"]
    for g in sorted(all_g):
        if g in (shared_rep, shared_member) or g in drop:
            continue
        lines.append(f"{g}\t{g}")
    path.write_text("\n".join(lines) + "\n")
    return shared_member


def test_genome_dedup95_purged_direct_ids_minimal_purge(fx):
    base_dir = _freeze_random_base(fx)
    base = _load_npz(base_dir / "random.npz")
    row_g = pd.read_csv(fx["labels"], dtype=str, keep_default_na=False).genome_id.tolist()
    test_g = {row_g[r] for r in base["test_idx"].tolist()}
    train_g = {row_g[r] for r in base["train_idx"].tolist()}
    drop = sorted(train_g)[1]  # unmapped train singleton (never the shared member)
    cluster = fx["out"].parent / "genome_cluster.tsv"
    shared_member = _craft_genome_cluster(test_g, train_g, set(row_g), cluster, drop={drop})
    shared_rep = sorted(test_g)[0]

    # independent expectation parsed from the raw TSV (never via the script)
    groups = {}
    for line in cluster.read_text().splitlines():
        rep, mem = line.split("\t")
        groups[mem] = rep
    expect_purged = {g for g in train_g
                     if groups.get(g, g) in {groups.get(t, t) for t in test_g}}
    assert expect_purged == {shared_member}
    purged_rows = {i for i, g in enumerate(row_g) if g in expect_purged}

    args = _genome_purge_args(fx, base_dir, cluster)
    assert m15.main(args) == 0
    out = fx["out"].parent / "gpurged"
    new = _load_npz(out / "genome_dedup95_purged.npz")

    # test_idx element-wise verbatim; base excluded rows all stay excluded
    assert np.array_equal(new["test_idx"], base["test_idx"])
    base_ex = set(base["excluded_idx"].tolist())
    assert base_ex <= set(new["excluded_idx"].tolist())
    assert set(new["excluded_idx"].tolist()) == base_ex | purged_rows
    assert not (base_ex & set(new["train_idx"].tolist()))
    # minimal purge: exactly the shared-cluster train genome leaves train
    assert set(new["train_idx"].tolist()) == set(base["train_idx"].tolist()) - purged_rows
    assert len(new["train_idx"]) == len(base["train_idx"]) - 1

    # direct genome_id mapping; the dropped genome stays a train singleton
    gids = new["group_ids"].astype(str)
    assert not (set(gids[new["train_idx"]]) & set(gids[new["test_idx"]]))
    by_g = dict(zip(row_g, gids, strict=True))
    assert by_g[shared_member] == shared_rep == by_g[shared_rep]
    assert by_g[drop] == drop
    assert drop in {row_g[r] for r in new["train_idx"].tolist()}

    contract = json.loads((out / "genome_dedup95_purged.json").read_text())
    assert contract["group_key"] == "cluster_id" and contract["purpose"] == "diagnostic"
    base_contract = json.loads((base_dir / "random.json").read_text())
    assert contract["inputs"] == {
        "base_split": "random",
        "base_arrays_sha256": base_contract["arrays_sha256"],
        "cluster_tsv": m15.sha256_file(cluster),
        "min_seq_id": 0.95,
    }
    assert m15.main(args) == 0  # frozen compare-before-write


def test_genome_dedup95_purged_zero_cluster_coverage_fails_closed(fx, tmp_path: Path):
    base_dir = _freeze_random_base(fx)
    bad = tmp_path / "seqid_cluster.tsv"
    bad.write_text("".join(f"repA\tG{i:02d}|c1|1|300|blaTEM-1\n" for i in range(1, 5)))
    args = _genome_purge_args(fx, base_dir, bad, out_name="gzc")
    with pytest.raises(ValueError, match="cover no development genome"):
        m15.main(args)
    assert m15.main([*args, "--allow-unavailable"]) == 0
    report = json.loads((fx["out"].parent / "gzc" / "availability.json").read_text())
    assert report["splits"]["genome_dedup95_purged"]["status"] == "UNAVAILABLE"
    assert not (fx["out"].parent / "gzc" / "genome_dedup95_purged.npz").exists()


def test_genome_dedup95_purged_base_sha_failure_fails_closed(fx, tmp_path: Path):
    base_dir = _freeze_random_base(fx)
    cluster = fx["out"].parent / "genome_self.tsv"
    cluster.write_text("".join(f"G{i:02d}\tG{i:02d}\n" for i in range(1, 11)))
    args = _genome_purge_args(fx, base_dir, cluster, out_name="gsha")

    base_npz = base_dir / "random.npz"
    backup = tmp_path / "random_backup.npz"
    shutil.copy(base_npz, backup)
    tampered = _load_npz(base_npz)
    tampered["group_ids"][0] = "tampered"
    np.savez(base_npz, **tampered)
    with pytest.raises(ValueError, match="arrays_sha256 mismatch"):
        m15.main(args)
    shutil.copy(backup, base_npz)  # byte-identical restore
    assert m15.main(args) == 0


def test_genome_dedup95_purged_cross_side_base_genome_fails(fx, tmp_path: Path):
    """A base whose rows place one genome on both sides must abort (fail closed)."""
    labels = pd.read_csv(fx["labels"], dtype=str, keep_default_na=False)
    two = pd.concat([labels, labels.assign(drug="meropenem")], ignore_index=True)
    two_csv = tmp_path / "labels_two_drug.csv"
    two.to_csv(two_csv, index=False)
    base_dir = tmp_path / "base_two"
    assert m15.main(["--labels", str(two_csv), "--out-dir", str(base_dir),
                     "--splits", "random"]) == 0

    base_npz = base_dir / "random.npz"
    arr = _load_npz(base_npz)
    row_g = two.genome_id.tolist()
    tr = arr["train_idx"].tolist()
    g = row_g[tr[0]]
    rows_of_g = [i for i, x in enumerate(row_g) if x == g]
    assert len(rows_of_g) == 2 and set(rows_of_g) <= set(tr)
    move = rows_of_g[1]  # same genome, other row -> test: partition intact, sides leak
    arr["train_idx"] = np.array(sorted(set(tr) - {move}))
    arr["test_idx"] = np.array(sorted(set(arr["test_idx"].tolist()) | {move}))
    np.savez(base_npz, **arr)
    contract_path = base_dir / "random.json"
    contract = json.loads(contract_path.read_text())
    contract["arrays_sha256"] = m15.arrays_sha256(arr)  # re-sign: only the guard may fire
    contract_path.write_text(json.dumps(contract, sort_keys=True, indent=2) + "\n")

    cluster = tmp_path / "genome_self.tsv"
    cluster.write_text("".join(f"G{i:02d}\tG{i:02d}\n" for i in range(1, 11)))
    args = ["--labels", str(two_csv), "--out-dir", str(tmp_path / "gxside"),
            "--splits", "genome_dedup95_purged", "--cluster-tsv", str(cluster),
            "--base-split-dir", str(base_dir)]
    with pytest.raises(ValueError, match="genome-consistent"):
        m15.main(args)


def test_genome_dedup95_purged_passes_16_verified_split(fx):
    base_dir = _freeze_random_base(fx)
    base = _load_npz(base_dir / "random.npz")
    row_g = pd.read_csv(fx["labels"], dtype=str, keep_default_na=False).genome_id.tolist()
    cluster = fx["out"].parent / "genome_cluster.tsv"
    _craft_genome_cluster({row_g[r] for r in base["test_idx"].tolist()},
                          {row_g[r] for r in base["train_idx"].tolist()},
                          set(row_g), cluster)
    assert m15.main(_genome_purge_args(fx, base_dir, cluster, out_name="gver")) == 0

    labels_df, _ = m15.load_labels(fx["labels"])
    data, contract = m16.verified_split(
        fx["out"].parent / "gver" / "genome_dedup95_purged.npz", labels_df,
        m15.sha256_file(fx["labels"]))
    assert contract["schema_version"] == 2 and contract["group_key"] == "cluster_id"
    assert contract["purpose"] == "diagnostic"
    assert data["train_idx"].size > 0 and data["test_idx"].size > 0
    m15.validate_arrays(labels_df, data)  # verified_split already ran this; explicit


def test_genome_dedup95_purged_deterministic(fx):
    base_dir = _freeze_random_base(fx)
    base = _load_npz(base_dir / "random.npz")
    row_g = pd.read_csv(fx["labels"], dtype=str, keep_default_na=False).genome_id.tolist()
    cluster = fx["out"].parent / "genome_cluster.tsv"
    _craft_genome_cluster({row_g[r] for r in base["test_idx"].tolist()},
                          {row_g[r] for r in base["train_idx"].tolist()},
                          set(row_g), cluster)
    assert m15.main(_genome_purge_args(fx, base_dir, cluster, out_name="gdet1")) == 0
    assert m15.main(_genome_purge_args(fx, base_dir, cluster, out_name="gdet2")) == 0
    a = _load_npz(fx["out"].parent / "gdet1" / "genome_dedup95_purged.npz")
    b = _load_npz(fx["out"].parent / "gdet2" / "genome_dedup95_purged.npz")
    assert all(np.array_equal(a[k], b[k]) for k in a)
    ca = json.loads((fx["out"].parent / "gdet1" / "genome_dedup95_purged.json").read_text())
    cb = json.loads((fx["out"].parent / "gdet2" / "genome_dedup95_purged.json").read_text())
    assert ca == cb  # byte-stable contract


def test_genome_branch_and_allele_purged_not_interchangeable(fx):
    """Old dedup95_purged (allele id space) keeps its exact contract inputs;
    each branch aborts on the other's TSV id space (zero coverage)."""
    base_dir = _freeze_random_base(fx)
    assert m15.main(_purged_args(fx, base_dir, fx["cluster"])) == 0
    allele = json.loads((fx["out"].parent / "purged" / "dedup95_purged.json").read_text())
    assert set(allele["inputs"]) == {"base_split", "base_arrays_sha256",
                                     "cluster_tsv", "variants", "min_seq_id"}

    base = _load_npz(base_dir / "random.npz")
    row_g = pd.read_csv(fx["labels"], dtype=str, keep_default_na=False).genome_id.tolist()
    genome_cluster = fx["out"].parent / "genome_cluster.tsv"
    _craft_genome_cluster({row_g[r] for r in base["test_idx"].tolist()},
                          {row_g[r] for r in base["train_idx"].tolist()},
                          set(row_g), genome_cluster)
    assert m15.main(_genome_purge_args(fx, base_dir, genome_cluster, out_name="gnew")) == 0
    whole = json.loads((fx["out"].parent / "gnew" / "genome_dedup95_purged.json").read_text())
    assert set(whole["inputs"]) == {"base_split", "base_arrays_sha256",
                                    "cluster_tsv", "min_seq_id"}
    assert "variants" not in whole["inputs"]

    # cross-feed fails closed both ways
    with pytest.raises(ValueError, match="cover no development genome"):
        m15.main(_genome_purge_args(fx, base_dir, fx["cluster"], out_name="gxf"))
    with pytest.raises(ValueError, match="cover no development genome"):
        m15.main(_purged_args(fx, base_dir, genome_cluster, out_name="axf"))
    assert m15.ALL_SPLITS == ("random", "genome_clonal", "family", "time")


def test_genome_dedup95_purged_min_seq_id_override(fx):
    """--min-seq-id (default 0.95) is recorded only in the genome branch's
    contract inputs — the Mash ANI99 prep passes 0.99; allele branches keep
    the hardcoded 0.95 and the default genome contract stays unchanged."""
    base_dir = _freeze_random_base(fx)
    base = _load_npz(base_dir / "random.npz")
    row_g = pd.read_csv(fx["labels"], dtype=str, keep_default_na=False).genome_id.tolist()
    cluster = fx["out"].parent / "genome_cluster.tsv"
    _craft_genome_cluster({row_g[r] for r in base["test_idx"].tolist()},
                          {row_g[r] for r in base["train_idx"].tolist()},
                          set(row_g), cluster)

    args99 = _genome_purge_args(fx, base_dir, cluster, out_name="g99") + ["--min-seq-id", "0.99"]
    assert m15.main(args99) == 0
    out = fx["out"].parent / "g99"
    contract = json.loads((out / "genome_dedup95_purged.json").read_text())
    assert contract["inputs"]["min_seq_id"] == 0.99
    assert set(contract["inputs"]) == {"base_split", "base_arrays_sha256",
                                       "cluster_tsv", "min_seq_id"}

    # still a verified frozen split end to end
    labels_df, _ = m15.load_labels(fx["labels"])
    data, _ = m16.verified_split(out / "genome_dedup95_purged.npz", labels_df,
                                 m15.sha256_file(fx["labels"]))
    assert data["train_idx"].size > 0 and data["test_idx"].size > 0

    # allele dedup95_purged ignores --min-seq-id: contract keeps 0.95
    assert m15.main(_purged_args(fx, base_dir, fx["cluster"],
                                 out_name="ap99") + ["--min-seq-id", "0.99"]) == 0
    allele = json.loads((fx["out"].parent / "ap99" / "dedup95_purged.json").read_text())
    assert allele["inputs"]["min_seq_id"] == 0.95


def _craft_contig_cluster(test_g: set, train_g: set, all_g, path: Path):
    """BV-BRC contig-accession TSV: two train genomes reach the test rep's
    genome through DIFFERENT contigs of the same genome -- M's first contig
    joins T's cluster while M's second contig reps a second cluster that
    contains N -- so only a genome-level (cross-contig) merge purges both.
    Returns the train genomes that must be purged."""
    t = sorted(test_g)[0]
    m = sorted(train_g)[0]
    n = sorted(train_g)[1]
    lines = [
        f"{t}.con.0001\t{t}.con.0001",  # T's first contig: own cluster
        f"{t}.con.0002\t{t}.con.0002",  # T's second contig: rep of the shared cluster
        f"{t}.con.0002\t{m}.con.0001",  # M's first contig joins T's cluster
        f"{m}.con.0002\t{m}.con.0002",  # M's second contig: rep of its own cluster
        f"{m}.con.0002\t{n}.con.0001",  # N's contig joins M's second cluster
    ]
    for g in sorted(set(all_g) - {t, m, n}):
        lines.append(f"{g}.con.0001\t{g}.con.0001")
    path.write_text("\n".join(lines) + "\n")
    return {m, n}


def test_genome_dedup95_purged_contig_accessions_merge_across_contigs(fx):
    base_dir = _freeze_random_base(fx)
    base = _load_npz(base_dir / "random.npz")
    row_g = pd.read_csv(fx["labels"], dtype=str, keep_default_na=False).genome_id.tolist()
    test_g = {row_g[r] for r in base["test_idx"].tolist()}
    train_g = {row_g[r] for r in base["train_idx"].tolist()}
    cluster = fx["out"].parent / "contig_cluster.tsv"
    expect_purged = _craft_contig_cluster(test_g, train_g, set(row_g), cluster)

    # independent expectation: '.con.' normalization + BFS components
    edges = {}
    for line in cluster.read_text().splitlines():
        rep, mem = line.split("\t")
        r = rep.split(".con.", 1)[0]
        m_ = mem.split(".con.", 1)[0]
        edges.setdefault(m_, set()).add(r)
        edges.setdefault(r, set()).add(m_)
    comp_of = {}
    for start in edges:
        if start in comp_of:
            continue
        stack, members = [start], set()
        while stack:
            x = stack.pop()
            if x not in members:
                members.add(x)
                stack.extend(edges.get(x, ()))
        for x in members:
            comp_of[x] = min(members)
    test_comp = {comp_of[g] for g in test_g if g in comp_of}
    assert {g for g in train_g if comp_of.get(g) in test_comp} == expect_purged

    args = _genome_purge_args(fx, base_dir, cluster)
    assert m15.main(args) == 0
    out = fx["out"].parent / "gpurged"
    new = _load_npz(out / "genome_dedup95_purged.npz")

    # test_idx element-wise verbatim; only the cross-contig genomes purged
    assert np.array_equal(new["test_idx"], base["test_idx"])
    purged_rows = {i for i, g in enumerate(row_g) if g in expect_purged}
    assert len(expect_purged) == 2
    assert set(new["train_idx"].tolist()) == set(base["train_idx"].tolist()) - purged_rows
    assert len(new["train_idx"]) == len(base["train_idx"]) - 2
    assert set(new["excluded_idx"].tolist()) \
        == set(base["excluded_idx"].tolist()) | purged_rows

    # both contig-bridged train genomes share the test rep genome's root
    gids = new["group_ids"].astype(str)
    by_g = dict(zip(row_g, gids, strict=True))
    t = sorted(test_g)[0]
    m_, n = sorted(expect_purged)
    assert by_g[m_] == t == by_g[n] == by_g[t]
    assert not (set(gids[new["train_idx"]]) & set(gids[new["test_idx"]]))

    contract = json.loads((out / "genome_dedup95_purged.json").read_text())
    assert contract["group_key"] == "cluster_id" and contract["purpose"] == "diagnostic"
    base_contract = json.loads((base_dir / "random.json").read_text())
    assert contract["inputs"] == {
        "base_split": "random",
        "base_arrays_sha256": base_contract["arrays_sha256"],
        "cluster_tsv": m15.sha256_file(cluster),
        "min_seq_id": 0.95,
    }
    assert m15.main(args) == 0  # frozen compare-before-write


# ------------------------------------------------------ genome_ani99_grouped


def _ani99_args(fx, base_dir: Path, cluster: Path, out_name: str = "ani99", extra=()):
    """No --variants: the grouped branch maps genome_id/contig members directly."""
    return ["--labels", str(fx["labels"]), "--out-dir", str(fx["out"].parent / out_name),
            "--splits", "genome_ani99_grouped", "--cluster-tsv", str(cluster),
            "--base-split-dir", str(base_dir), *extra]


def test_genome_ani99_grouped_base_verbatim_with_cluster_groups(fx):
    base_dir = _freeze_random_base(fx)
    base = _load_npz(base_dir / "random.npz")
    row_g = pd.read_csv(fx["labels"], dtype=str, keep_default_na=False).genome_id.tolist()
    test_g = {row_g[r] for r in base["test_idx"].tolist()}
    train_g = {row_g[r] for r in base["train_idx"].tolist()}
    cluster = fx["out"].parent / "ani99_cluster.tsv"
    shared = _craft_contig_cluster(test_g, train_g, set(row_g), cluster)  # T/M/N one component

    # the real command's flag shape: --min-seq-id 0.99 recorded in inputs
    args = _ani99_args(fx, base_dir, cluster, extra=["--min-seq-id", "0.99"])
    assert m15.main(args) == 0
    out = fx["out"].parent / "ani99"
    ani = _load_npz(out / "genome_ani99_grouped.npz")

    # base partition element-wise verbatim — nothing purged, nothing moved
    assert np.array_equal(ani["train_idx"], base["train_idx"])
    assert np.array_equal(ani["test_idx"], base["test_idx"])
    assert np.array_equal(ani["excluded_idx"], base["excluded_idx"])

    # group_ids = 99% cluster roots; unmapped singleton; shared cluster kept
    gids = ani["group_ids"].astype(str)
    by_g = dict(zip(row_g, gids, strict=True))
    t = sorted(test_g)[0]
    m_, n = sorted(shared)
    assert by_g[m_] == t == by_g[n] == by_g[t]
    for g in set(row_g) - shared - {t}:
        assert by_g[g] == g  # self-cluster root == the genome itself
    assert set(gids[ani["train_idx"]]) & set(gids[ani["test_idx"]])  # sharing kept
    assert str(ani["purpose"]) == "clustered_bootstrap"

    contract = json.loads((out / "genome_ani99_grouped.json").read_text())
    assert contract["group_key"] == "cluster_id"
    assert contract["purpose"] == "clustered_bootstrap"
    base_contract = json.loads((base_dir / "random.json").read_text())
    assert contract["inputs"] == {
        "base_split": "random",
        "base_arrays_sha256": base_contract["arrays_sha256"],
        "cluster_tsv": m15.sha256_file(cluster),
        "min_seq_id": 0.99,
    }
    report = json.loads((out / "availability.json").read_text())
    assert report["splits"]["genome_ani99_grouped"]["status"] == "READY"
    assert report["benchmark_ready"] is False
    assert m15.main(args) == 0  # frozen compare-before-write


def test_genome_ani99_grouped_min_seq_id_default_is_099(fx):
    base_dir = _freeze_random_base(fx)
    cluster = fx["out"].parent / "ani99_self.tsv"
    cluster.write_text("".join(f"G{i:02d}\tG{i:02d}\n" for i in range(1, 11)))
    assert m15.main(_ani99_args(fx, base_dir, cluster, out_name="ani99d")) == 0
    contract = json.loads(
        (fx["out"].parent / "ani99d" / "genome_ani99_grouped.json").read_text())
    assert contract["inputs"]["min_seq_id"] == 0.99  # branch default without the flag


def test_validate_arrays_group_sharing_only_for_clustered_bootstrap(fx):
    labels_df, _ = m15.load_labels(fx["labels"])
    # row 6 (test) shares cluster c2 with train rows 4-5
    arrays = {"train_idx": np.arange(6), "test_idx": np.array([6, 7]),
              "excluded_idx": np.array([8, 9]),
              "group_ids": np.array(["c0", "c0", "c1", "c1", "c2", "c2",
                                     "c2", "c3", "c4", "c4"])}
    with pytest.raises(ValueError, match="group leakage"):
        m15.validate_arrays(labels_df, arrays)  # absent purpose: strict
    arrays["purpose"] = np.str_("diagnostic")
    with pytest.raises(ValueError, match="group leakage"):
        m15.validate_arrays(labels_df, arrays)  # other purposes stay strict
    arrays["purpose"] = np.str_("clustered_bootstrap")
    m15.validate_arrays(labels_df, arrays)  # resampling grouping: allowed


def test_genome_ani99_grouped_zero_coverage_fails_closed(fx, tmp_path: Path):
    base_dir = _freeze_random_base(fx)
    bad = tmp_path / "seqid_cluster.tsv"
    bad.write_text("".join(f"repA\tG{i:02d}|c1|1|300|blaTEM-1\n" for i in range(1, 5)))
    args = _ani99_args(fx, base_dir, bad, out_name="azc")
    with pytest.raises(ValueError, match="cover no development genome"):
        m15.main(args)
    assert m15.main([*args, "--allow-unavailable"]) == 0
    report = json.loads((fx["out"].parent / "azc" / "availability.json").read_text())
    assert report["splits"]["genome_ani99_grouped"]["status"] == "UNAVAILABLE"
    assert not (fx["out"].parent / "azc" / "genome_ani99_grouped.npz").exists()


def test_genome_ani99_grouped_passes_16_verified_split(fx):
    base_dir = _freeze_random_base(fx)
    base = _load_npz(base_dir / "random.npz")
    row_g = pd.read_csv(fx["labels"], dtype=str, keep_default_na=False).genome_id.tolist()
    cluster = fx["out"].parent / "ani99_cluster.tsv"
    _craft_contig_cluster({row_g[r] for r in base["test_idx"].tolist()},
                          {row_g[r] for r in base["train_idx"].tolist()},
                          set(row_g), cluster)
    assert m15.main(_ani99_args(fx, base_dir, cluster, out_name="aver")) == 0

    labels_df, _ = m15.load_labels(fx["labels"])
    data, contract = m16.verified_split(
        fx["out"].parent / "aver" / "genome_ani99_grouped.npz", labels_df,
        m15.sha256_file(fx["labels"]))
    assert contract["schema_version"] == 2
    assert contract["group_key"] == "cluster_id"
    assert contract["purpose"] == "clustered_bootstrap"
    assert str(data["purpose"]) == "clustered_bootstrap"
    # the shared train/test cluster survived verified_split (purpose-gated)
    gids = data["group_ids"].astype(str)
    assert set(gids[data["train_idx"]]) & set(gids[data["test_idx"]])
    assert data["train_idx"].size > 0 and data["test_idx"].size > 0


def test_genome_ani99_grouped_leaves_old_artifacts_untouched(fx):
    """Old splits carry no purpose key and keep the strict group-leakage check."""
    base_dir = _freeze_random_base(fx)
    base = _load_npz(base_dir / "random.npz")
    assert "purpose" not in base
    row_g = pd.read_csv(fx["labels"], dtype=str, keep_default_na=False).genome_id.tolist()
    purge_cluster = fx["out"].parent / "purge_cluster.tsv"
    _craft_purge_cluster(fx, {row_g[r] for r in base["test_idx"].tolist()},
                         {row_g[r] for r in base["train_idx"].tolist()}, purge_cluster)
    assert m15.main(_purged_args(fx, base_dir, purge_cluster, out_name="aold")) == 0
    old = _load_npz(fx["out"].parent / "aold" / "dedup95_purged.npz")
    assert "purpose" not in old
    old_contract = json.loads(
        (fx["out"].parent / "aold" / "dedup95_purged.json").read_text())
    assert old_contract["purpose"] == "diagnostic"
    assert m15.ALL_SPLITS == ("random", "genome_clonal", "family", "time")
