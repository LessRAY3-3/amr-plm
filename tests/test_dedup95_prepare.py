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
