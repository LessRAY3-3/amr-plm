"""Batch D pipeline-reproducibility tests (tmp/synthetic, no GPU, CI-safe).

Coverage targets (plan Batch D):
  * 05 claim ownership: per-owner unique tmp, payload-checked release, and
    ownership-checked publish (a stale-steal loser must neither delete the
    winner's claim nor publish an interleaved TSV). 05 is stdlib-only but not
    in test_ci_hygiene's SCRIPTS_UNDER_TEST whitelist, so it is exercised
    out-of-process with a fake amrfinder binary (the sanctioned pattern for
    scripts outside the importlib-load scope).
  * 14/15 default paths (audit_v3 / data/processed/splits), 15 seed contract
    (only random records `seed`; deterministic splits keep a config
    fingerprint so drift still aborts re-freeze), Ω-loop exclusion coverage
    that never false-fails 0-variant WT/reference alleles.
  * KPC naming/numbering: the processed 76-row trajectory table lives under
    kpc2_directed_evolution_trajectory.csv (raw 37-row beneficial gold keeps
    data/raw/kpc2/kpc2_directed_evolution.csv), and the trajectory columns
    keep paper Ambler-style `position` apart from `position_precursor`.
  * embed_02 --labels '' really disables the labels universe.
"""
from __future__ import annotations

import importlib.util
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
pd = pytest.importorskip("pandas")

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"


def _load(name: str):
    path = SCRIPTS / f"{name}.py"
    assert path.exists(), path
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ------------------------------------------------------- 05 claim ownership


def _setup_out_dir(tmp_path: Path, gids: list[str]) -> Path:
    out_dir = tmp_path / "assemblies"
    (out_dir / "amrfinder").mkdir(parents=True)
    rows = "".join(f"{g},Escherichia coli\n" for g in gids)
    (out_dir / "manifest.tsv").write_text("genome_id,species\n" + rows)
    for g in gids:
        (out_dir / f"{g}.fna").write_text(">contig\nATGCATGC\n")
    return out_dir


def _write_fake_amrfinder(path: Path, tmp_log: Path, steal_claim: Path | None) -> Path:
    """Fake amrfinder: logs the -o tmp path, writes a non-empty report.

    With steal_claim set it replaces the genome's claim file before exiting,
    simulating a concurrent stale-steal winner taking over mid-run.
    """
    script = (
        "#!/bin/bash\n"
        'out=""\n'
        'prev=""\n'
        'for a in "$@"; do\n'
        '  if [ "$prev" = "-o" ]; then out="$a"; fi\n'
        '  prev="$a"\n'
        "done\n"
        f'echo "$out" >> {tmp_log}\n'
        'echo "fake amrfinder report" > "$out"\n'
    )
    if steal_claim is not None:
        script += f"printf '99999 4102444800.000000\\n' > {steal_claim}\n"
    path.write_text(script)
    path.chmod(0o755)
    return path


def _run_call(out_dir: Path, amrfinder: Path, env_extra: dict | None = None):
    env = dict(os.environ)
    env.update(env_extra or {})
    return subprocess.run(
        [sys.executable, str(SCRIPTS / "05_amrfinder_call.py"), "call",
         "--out-dir", str(out_dir), "--amrfinder", str(amrfinder), "--workers", "1"],
        capture_output=True, text=True, env=env, timeout=180,
    )


def test_05_publishes_and_releases_own_claim(tmp_path):
    out_dir = _setup_out_dir(tmp_path, ["fake1"])
    tmp_log = tmp_path / "tmp_log.txt"
    fake = _write_fake_amrfinder(tmp_path / "fake_amrfinder.sh", tmp_log, None)
    proc = _run_call(out_dir, fake)
    assert proc.returncode == 0, proc.stderr
    reports = out_dir / "amrfinder"
    final = reports / "fake1.tsv"
    assert final.is_file() and final.stat().st_size > 0
    assert not (reports / "fake1.claim").exists()  # released by its owner
    assert list(reports.glob("*.tmp*")) == []  # unique tmp cleaned/renamed


def test_05_live_claim_blocks_second_owner(tmp_path):
    out_dir = _setup_out_dir(tmp_path, ["fake1"])
    reports = out_dir / "amrfinder"
    claim = reports / "fake1.claim"
    payload = "%d %.6f\n" % (os.getpid(), time.time())
    claim.write_text(payload)
    fake = _write_fake_amrfinder(tmp_path / "fake_amrfinder.sh", tmp_path / "tmp_log.txt", None)
    proc = _run_call(out_dir, fake)
    assert proc.returncode == 0, proc.stderr
    assert not (reports / "fake1.tsv").exists()  # busy: never ran the genome
    assert claim.read_text() == payload  # live owner's claim untouched


def test_05_stale_claim_is_stolen_then_released(tmp_path):
    out_dir = _setup_out_dir(tmp_path, ["fake1"])
    reports = out_dir / "amrfinder"
    stale = "%d %.6f\n" % (999991, time.time() - 100_000)  # far past CLAIM_STALE_S
    (reports / "fake1.claim").write_text(stale)
    fake = _write_fake_amrfinder(tmp_path / "fake_amrfinder.sh", tmp_path / "tmp_log.txt", None)
    proc = _run_call(out_dir, fake)
    assert proc.returncode == 0, proc.stderr
    assert (reports / "fake1.tsv").is_file()  # steal succeeded and published
    assert not (reports / "fake1.claim").exists()  # thief released its own claim


def test_05_old_owner_cannot_delete_new_claim_or_publish(tmp_path):
    """After a stale steal the loser must not unlink the winner's claim and
    must not os.replace() its own report over the winner's TSV."""
    out_dir = _setup_out_dir(tmp_path, ["fake1"])
    reports = out_dir / "amrfinder"
    claim = reports / "fake1.claim"
    fake = _write_fake_amrfinder(
        tmp_path / "fake_amrfinder.sh", tmp_path / "tmp_log.txt", steal_claim=claim)
    proc = _run_call(out_dir, fake)
    assert proc.returncode == 0, proc.stderr
    # the mid-run "winner" claim survives the old owner's release
    assert claim.read_text().strip() == "99999 4102444800.000000"
    # ownership-checked publish: no TSV was published from the stolen run
    assert not (reports / "fake1.tsv").exists()
    assert list(reports.glob("*.tmp*")) == []  # losing tmp discarded


def test_05_owner_tmp_unique_per_owner(tmp_path):
    out_dir = _setup_out_dir(tmp_path, ["fake1", "fake2"])
    tmp_log = tmp_path / "tmp_log.txt"
    fake = _write_fake_amrfinder(tmp_path / "fake_amrfinder.sh", tmp_log, None)
    proc = _run_call(out_dir, fake)
    assert proc.returncode == 0, proc.stderr
    tmps = [line.strip() for line in tmp_log.read_text().splitlines() if line.strip()]
    assert len(tmps) == 2 and len(set(tmps)) == 2  # owners never share a tmp
    for path in tmps:
        assert re.search(r"fake[12]\.tsv\.tmp\.\d+\.[0-9a-f]{8}$", path), path


# ----------------------------------------------------- 14/15 default paths


def test_14_15_default_paths_align_with_audit_v3_and_splits():
    m14 = _load("14_build_labels")
    m15 = _load("15_make_splits")
    args14 = m14.build_parser().parse_args([])
    assert args14.out_dir == REPO / "data" / "processed" / "audit_v3"
    args15 = m15.build_parser().parse_args([])
    assert args15.labels == REPO / "data" / "processed" / "audit_v3" / "labels_genome_drug.csv"
    assert args15.out_dir == REPO / "data" / "processed" / "splits"


def test_embed_02_default_labels_and_empty_string_disable(tmp_path):
    m = _load("embed_02_genome_pool")
    assert m.DEFAULT_LABELS == REPO / "data" / "processed" / "audit_v3" / "labels_genome_drug.csv"

    allele_npz = tmp_path / "allele.npz"
    np.savez(allele_npz, ids=np.array(["TEM-1"], dtype="<U8"),
             embedding=np.zeros((1, 4), dtype=np.float32), sha256=np.str_("f" * 8))
    variants = tmp_path / "variants.csv"
    pd.DataFrame([
        {"genome_id": "g1", "gene_symbol": "blaTEM-1", "element_subtype": "AMR"},
    ]).to_csv(variants, index=False)
    labels = tmp_path / "labels.csv"
    pd.DataFrame({"genome_id": ["g1", "g9"]}).to_csv(labels, index=False)

    out_off = tmp_path / "pool_off.npz"
    rc = m.main(["--allele-npz", str(allele_npz), "--variants", str(variants),
                 "--labels", "", "--out", str(out_off)])
    assert rc == 0
    with np.load(out_off, allow_pickle=False) as data:
        assert sorted(data["genome_ids"]) == ["g1"]  # labels universe disabled

    out_on = tmp_path / "pool_on.npz"
    rc = m.main(["--allele-npz", str(allele_npz), "--variants", str(variants),
                 "--labels", str(labels), "--out", str(out_on)])
    assert rc == 0
    with np.load(out_on, allow_pickle=False) as data:
        assert sorted(data["genome_ids"]) == ["g1", "g9"]  # labels universe on


# ----------------------------------------- 15 seed contract / freeze drift


def _synthetic_labels(path: Path) -> Path:
    rows = []
    plan = ([("TEM", 2015)] * 4 + [("CTX-M", 2020)] * 4
            + [("TEM", 2020)] * 2 + [("CTX-M", 2015)] * 2)
    for i, (fam, year) in enumerate(plan, start=1):
        rows.append({
            "genome_id": f"G{i:02d}", "species": "Escherichia coli",
            "families": fam, "collection_year": str(year), "holdout_reason": "",
            "drug": "cefotaxime", "sir": "R" if i % 2 else "S",
        })
    pd.DataFrame(rows).to_csv(path, index=False)
    return path


def test_15_contract_records_seed_only_for_random(tmp_path):
    m15 = _load("15_make_splits")
    labels = _synthetic_labels(tmp_path / "labels.csv")
    clone = tmp_path / "clones.csv"
    pd.DataFrame({"genome_id": [f"G{i:02d}" for i in range(1, 13)],
                  "cluster_id": [f"C{(i + 1) // 2:02d}" for i in range(1, 13)]}
                 ).to_csv(clone, index=False)
    splits = tmp_path / "splits"
    rc = m15.main(["--labels", str(labels), "--out-dir", str(splits),
                   "--splits", "random,genome_clonal,family,time",
                   "--clone-groups", str(clone)])
    assert rc == 0

    random_c = json.loads((splits / "random.json").read_text())
    assert random_c["seed"] == 42 and "requested_seed" not in random_c
    for name in ("family", "time", "genome_clonal"):
        contract = json.loads((splits / f"{name}.json").read_text())
        assert "seed" not in contract, name
        assert contract["requested_seed"] == 42, name

    # deterministic splits keep --seed only as a config fingerprint: drift
    # still aborts a re-freeze (same contract-drift protection as before)
    with pytest.raises(ValueError, match="frozen contract changed"):
        m15.main(["--labels", str(labels), "--out-dir", str(splits),
                  "--splits", "family", "--clone-groups", str(clone),
                  "--seed", "7"])


def test_15_normalize_contract_reads_legacy_seed(tmp_path):
    m15 = _load("15_make_splits")
    legacy = {"split": "time", "seed": 42, "schema_version": 2}
    normalized = m15._normalize_contract(legacy, "time")
    assert normalized == {"split": "time", "requested_seed": 42, "schema_version": 2}
    assert m15._normalize_contract({"split": "random", "seed": 7}, "random")["seed"] == 7

    # a legacy on-disk freeze (seed recorded on a deterministic split) still
    # verifies against a new-style contract with the same fingerprint
    arrays = {
        "train_idx": np.array([0, 1], dtype=int),
        "test_idx": np.array([2], dtype=int),
        "excluded_idx": np.array([], dtype=int),
        "group_ids": np.array(["a", "a", "b"]),
        "labels_sha256": np.str_("deadbeef"),
    }
    index = pd.DataFrame({"genome_id": ["g1", "g2", "g3"], "split": ["train", "train", "test"],
                          "group_id": ["a", "a", "b"]})
    new_contract = {"schema_version": 2, "split": "family", "requested_seed": 42}
    legacy_contract = {"schema_version": 2, "split": "family", "seed": 42}
    m15.freeze(tmp_path, "family", arrays, index, legacy_contract)  # writes legacy meta
    m15.freeze(tmp_path, "family", arrays, index, new_contract)  # must not raise
    with pytest.raises(ValueError, match="frozen contract changed"):
        m15.freeze(tmp_path, "family", arrays, index,
                   {"schema_version": 2, "split": "family", "requested_seed": 7})


# ------------------------------------------ 14 Ω-loop exclusion coverage


def test_14_omega_exclusion_zero_variant_reference_and_coverage():
    m14 = _load("14_build_labels")
    bla = pd.DataFrame([
        {"allele": "KPC-2", "gene_family": "KPC", "variants_json": "[]"},
        {"allele": "TEM-1", "gene_family": "TEM", "variants_json": ""},
        {"allele": "KPC-901", "gene_family": "KPC",
         "variants_json": json.dumps([{"type": "sub", "pos": 178, "ref_aa": "D",
                                       "mut_aa": "Y"}])},
        {"allele": "CTX-M-900", "gene_family": "CTX-M",
         "variants_json": json.dumps([{"type": "sub", "pos": 170, "ref_aa": "P",
                                       "mut_aa": "S"}])},
    ])
    table = m14.study_b_exclusion(bla)
    assert sorted(table.allele) == ["CTX-M-900", "KPC-901"]
    # 0-variant WT/reference alleles carry nothing to exclude and are never
    # misreported as failures
    report = m14.omega_exclusion_coverage(bla, table)
    assert report["status"] == "ok"
    assert report["zero_variant_not_applicable"] == ["KPC-2", "TEM-1"]
    assert report["uncovered"] == []

    # a real coverage hole fails explainably, naming the uncovered allele
    with pytest.raises(ValueError, match="coverage incomplete.*KPC-901"):
        m14.omega_exclusion_coverage(bla, table[table.allele != "KPC-901"])
    # malformed variants_json fails with the allele named, not a bare traceback
    bad = pd.DataFrame([{"allele": "TEM-9", "gene_family": "TEM",
                         "variants_json": "{not json"}])
    with pytest.raises(ValueError, match="TEM-9"):
        m14.study_b_exclusion(bad)


# ------------------------------------------- KPC naming / numbering contract


TRAJECTORY_CSV = REPO / "data" / "processed" / "kpc2_directed_evolution_trajectory.csv"


def test_kpc_trajectory_renamed_off_the_beneficial_gold_name():
    assert TRAJECTORY_CSV.is_file()
    # the processed table no longer collides with the raw 37-row beneficial
    # gold at data/raw/kpc2/kpc2_directed_evolution.csv (raw path unchanged)
    assert not (REPO / "data" / "processed" / "kpc2_directed_evolution.csv").exists()


def test_kpc_trajectory_schema_keeps_numberings_apart():
    if not TRAJECTORY_CSV.is_file():
        pytest.skip("artifact not in git; regenerate via scripts/10_kpc2_directed_evolution.py")
    df = pd.read_csv(TRAJECTORY_CSV, dtype=str, keep_default_na=False)
    assert len(df) == 76  # 61 data cells x new substitutions + mutation=none rows
    assert df.trajectory.nunique() == 18
    assert {"mutation", "position", "position_precursor",
            "beneficial_first_round"} <= set(df.columns)

    # paper Ambler-style `position` (D179Y) never overwrites the sequential
    # precursor coordinate (D178Y, the numbering of bla_variant_labels.csv
    # and of the raw beneficial gold)
    d179y = df[df.mutation == "D179Y"]
    assert not d179y.empty
    assert set(d179y.position) == {"179"}
    assert set(d179y.position_precursor) == {"178"}

    # Fig. 5B duplicate entries keep the earliest round (min-round policy)
    assert set(df[df.mutation == "P94L"].beneficial_first_round) == {"1*"}
    assert set(df[df.mutation == "E168G"].beneficial_first_round) == {"2"}
