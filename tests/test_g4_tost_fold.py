"""Subprocess CLI tests for experiments/g4_tost_fold.py on synthetic tmp inputs.

The fold script is exercised only through its CLI against synthetic
``paired_delta_<tier>_<fold>_vs_presence.csv`` files in tmp dirs — never via
importlib (loads outside ``scripts/`` are outside the test_ci_hygiene
whitelist, AGENTS rule 4). No repo results/ paths are touched: the random
authority table's safety is asserted on tmp stand-ins, and the results/
no-overwrite rule on a tmp copy of the script (whose REPO root is the tmp dir).
"""
from __future__ import annotations

import csv
import hashlib
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "experiments" / "g4_tost_fold.py"

MODELS = ("logreg", "rf", "xgb")
FIELDS = ("species", "drug", "model", "status", "auroc_ft", "auroc_presence",
          "delta_auroc", "delta_ci_lo", "delta_ci_hi")

FOCUS_CELLS = (
    ("Klebsiella pneumoniae", "meropenem"),
    ("Klebsiella pneumoniae", "piperacillin/tazobactam"),
    ("Escherichia coli", "aztreonam"),
    ("Escherichia coli", "ceftazidime"),
    ("Klebsiella pneumoniae", "ertapenem"),
)
FT03_CELLS = (
    ("Escherichia coli", "ampicillin"),
    ("Escherichia coli", "aztreonam"),
    ("Escherichia coli", "cefotaxime"),
    ("Escherichia coli", "ceftazidime"),
    ("Escherichia coli", "ceftazidime/avibactam"),
    ("Escherichia coli", "ceftriaxone"),
    ("Escherichia coli", "ertapenem"),
    ("Escherichia coli", "imipenem"),
    ("Escherichia coli", "meropenem"),
    ("Escherichia coli", "piperacillin/tazobactam"),
    ("Klebsiella pneumoniae", "aztreonam"),
    ("Klebsiella pneumoniae", "cefotaxime"),
    ("Klebsiella pneumoniae", "ceftazidime"),
    ("Klebsiella pneumoniae", "ceftazidime/avibactam"),
    ("Klebsiella pneumoniae", "ceftriaxone"),
    ("Klebsiella pneumoniae", "ertapenem"),
    ("Klebsiella pneumoniae", "imipenem"),
    ("Klebsiella pneumoniae", "meropenem"),
    ("Klebsiella pneumoniae", "piperacillin/tazobactam"),
)
TIER_NAMES = (
    ("tier1_frozen600m_head", "ft_tier1"),
    ("tier2_lora600m", "ft01"),
    ("tier3_fullft300m", "ft02"),
    ("tier4_fullft600m", "ft_tier4"),
    ("tier5_multitask", "ft03"),
)

# Cell i of a family's list gets CI_CYCLE[i % 4] on all three models and a
# best-auroc_presence model of MODELS[i % 3] — hand-checked expectations below.
CI_CYCLE = ((-0.005, 0.005), (-0.05, -0.02), (0.02, 0.05), (-0.02, 0.02))
VERDICT_CYCLE = ("equivalent_to_zero", "inferior_to_zero", "superior_to_zero", "uncertain")


def _specs(fold: str):
    return [(tier, f"{stem}_{fold}",
             FT03_CELLS if stem == "ft03" else FOCUS_CELLS)
            for tier, stem in TIER_NAMES]


def _synthetic_rows(cells):
    rows = []
    for i, (species, drug) in enumerate(cells):
        lo, hi = CI_CYCLE[i % 4]
        best = MODELS[i % 3]
        for j, model in enumerate(MODELS):
            auroc = 0.50 + 0.05 * j + (0.20 if model == best else 0.0)
            rows.append({
                "species": species, "drug": drug, "model": model, "status": "OK",
                "auroc_ft": f"{0.60 + 0.01 * i:.4f}",
                "auroc_presence": f"{auroc:.4f}",
                "delta_auroc": f"{0.01 * (i % 5) - 0.02:.4f}",
                "delta_ci_lo": f"{lo:.4f}", "delta_ci_hi": f"{hi:.4f}",
            })
    return rows


def _build_inputs(in_dir: Path, fold: str, mutate=None) -> None:
    in_dir.mkdir(parents=True, exist_ok=True)
    for _tier, family, cells in _specs(fold):
        rows = _synthetic_rows(cells)
        if mutate is not None:
            rows = mutate(family, rows)
        with (in_dir / f"paired_delta_{family}_vs_presence.csv").open(
                "w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=FIELDS)
            writer.writeheader()
            writer.writerows(rows)


def _run(fold, in_dir, out_dir, *extra):
    return subprocess.run(
        [sys.executable, str(SCRIPT), "--fold", fold,
         "--in-dir", str(in_dir), "--out-dir", str(out_dir), *extra],
        capture_output=True, text=True, timeout=120)


def _read_summary(path: Path):
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh))


def _cell(row):
    return (row["species"], row["drug"])


def _drop(rows, cell, model=None):
    return [r for r in rows if not (_cell(r) == cell and
                                   (model is None or r["model"] == model))]


def _set(rows, cell, model, **fields):
    for r in rows:
        if _cell(r) == cell and r["model"] == model:
            r.update(fields)
    return rows


def _blank_ci():
    return {"auroc_presence": "", "delta_auroc": "",
            "delta_ci_lo": "", "delta_ci_hi": ""}


def test_full_39_cell_run_counts_both_buckets_and_leaves_random_table(tmp_path):
    in_dir, out_dir = tmp_path / "in", tmp_path / "out"
    _build_inputs(in_dir, "family")
    out_dir.mkdir()
    (out_dir / "g4_tost_summary.csv").write_bytes(b"random-authority\n")
    (out_dir / "g4_tost_summary.sha256").write_bytes(b"deadbeef  g4_tost_summary.csv\n")

    r = _run("family", in_dir, out_dir)
    assert r.returncode == 0, r.stderr
    assert "evaluable cells: 39" in r.stdout
    assert "not_evaluable cells: 0" in r.stdout

    out = out_dir / "g4_tost_summary_family.csv"
    rows = _read_summary(out)
    assert len(rows) == 39
    assert len({(x["family"], x["cell"]) for x in rows}) == 39
    assert {x["fold"] for x in rows} == {"family"}
    assert all(x["tost_verdict"] != "not_evaluable" for x in rows)

    by_key = {(x["family"], x["cell"]): x for x in rows}
    for i, cell in enumerate(FOCUS_CELLS):
        row = by_key[("ft01_family", f"{cell[0]}|{cell[1]}")]
        assert row["tier"] == "tier2_lora600m"
        assert row["model"] == MODELS[i % 3]  # best auroc_presence model
        assert row["statuses"] == "OK"
        assert row["tost_verdict"] == VERDICT_CYCLE[i % 4]
    assert by_key[("ft_tier1_family", "Escherichia coli|aztreonam")]["tier"] == (
        "tier1_frozen600m_head")
    assert by_key[("ft03_family", "Escherichia coli|ampicillin")]["tier"] == (
        "tier5_multitask")

    digest = hashlib.sha256(out.read_bytes()).hexdigest()
    assert (out_dir / "g4_tost_summary_family.sha256").read_text() == (
        f"{digest}  g4_tost_summary_family.csv\n")
    # the random-fold authority table and its sidecar are byte-identical
    assert (out_dir / "g4_tost_summary.csv").read_bytes() == b"random-authority\n"
    assert (out_dir / "g4_tost_summary.sha256").read_bytes() == (
        b"deadbeef  g4_tost_summary.csv\n")
    assert sorted(p.name for p in out_dir.glob("*.csv")) == [
        "g4_tost_summary.csv", "g4_tost_summary_family.csv"]


def test_missing_cell_fails_closed(tmp_path):
    in_dir, out_dir = tmp_path / "in", tmp_path / "out"
    _build_inputs(in_dir, "family", mutate=lambda fam, rows: (
        _drop(rows, ("Klebsiella pneumoniae", "ertapenem"))
        if fam == "ft02_family" else rows))
    r = _run("family", in_dir, out_dir)
    assert r.returncode != 0
    assert "missing cell" in (r.stderr + r.stdout)
    assert "ertapenem" in (r.stderr + r.stdout)
    assert not (out_dir / "g4_tost_summary_family.csv").exists()


def test_missing_model_fails_closed(tmp_path):
    in_dir, out_dir = tmp_path / "in", tmp_path / "out"
    _build_inputs(in_dir, "family", mutate=lambda fam, rows: (
        _drop(rows, ("Escherichia coli", "aztreonam"), model="xgb")
        if fam == "ft01_family" else rows))
    r = _run("family", in_dir, out_dir)
    assert r.returncode != 0
    assert "missing model" in (r.stderr + r.stdout)
    assert "xgb" in (r.stderr + r.stdout)
    assert not (out_dir / "g4_tost_summary_family.csv").exists()


def test_duplicate_cell_model_fails_closed(tmp_path):
    in_dir, out_dir = tmp_path / "in", tmp_path / "out"

    def mutate(fam, rows):
        if fam == "ft02_family":
            rows = rows + [dict(rows[0])]
        return rows

    _build_inputs(in_dir, "family", mutate=mutate)
    r = _run("family", in_dir, out_dir)
    assert r.returncode != 0
    assert "duplicate" in (r.stderr + r.stdout)
    assert not (out_dir / "g4_tost_summary_family.csv").exists()


def test_unknown_cell_fails_closed(tmp_path):
    in_dir, out_dir = tmp_path / "in", tmp_path / "out"

    def mutate(fam, rows):
        if fam == "ft_tier4_family":
            extra = dict(rows[0])
            extra.update(species="Unknown species", drug="meropenem")
            rows = rows + [extra]
        return rows

    _build_inputs(in_dir, "family", mutate=mutate)
    r = _run("family", in_dir, out_dir)
    assert r.returncode != 0
    assert "unknown cell" in (r.stderr + r.stdout)
    assert not (out_dir / "g4_tost_summary_family.csv").exists()


def test_nan_and_blank_ci_fail_closed(tmp_path):
    for bad in ("nan", ""):
        in_dir, out_dir = tmp_path / f"in-{bad}", tmp_path / f"out-{bad}"

        def mutate(fam, rows, bad=bad):
            if fam == "ft_tier1_family":
                rows = _set(rows, FOCUS_CELLS[0], "logreg",
                            delta_ci_lo=f"{bad}" if bad else "")
            return rows

        _build_inputs(in_dir, "family", mutate=mutate)
        r = _run("family", in_dir, out_dir)
        assert r.returncode != 0, bad
        assert "non-finite" in (r.stderr + r.stdout) or "non-numeric" in (
            r.stderr + r.stdout), (bad, r.stderr, r.stdout)
        assert not (out_dir / "g4_tost_summary_family.csv").exists()


def test_empty_input_file_fails_closed(tmp_path):
    in_dir, out_dir = tmp_path / "in", tmp_path / "out"
    _build_inputs(in_dir, "family")
    (in_dir / "paired_delta_ft01_family_vs_presence.csv").write_bytes(b"")
    r = _run("family", in_dir, out_dir)
    assert r.returncode != 0
    assert "empty input file" in (r.stderr + r.stdout)
    assert not (out_dir / "g4_tost_summary_family.csv").exists()


def test_non_ok_cell_keeps_full_denominator(tmp_path):
    in_dir, out_dir = tmp_path / "in", tmp_path / "out"

    def mutate(fam, rows):
        if fam == "ft03_family":
            for model in MODELS:
                rows = _set(rows, ("Escherichia coli", "ampicillin"), model,
                            status="SINGLE_CLASS_TEST", **_blank_ci())
        return rows

    _build_inputs(in_dir, "family", mutate=mutate)
    r = _run("family", in_dir, out_dir)
    assert r.returncode == 0, r.stderr
    # the non-OK cell stays in the denominator: still 39 rows, bucketed apart
    assert "evaluable cells: 38" in r.stdout
    assert "not_evaluable cells: 1" in r.stdout
    rows = _read_summary(out_dir / "g4_tost_summary_family.csv")
    assert len(rows) == 39
    row = next(x for x in rows if x["cell"] == "Escherichia coli|ampicillin")
    assert row["family"] == "ft03_family"
    assert row["tost_verdict"] == "not_evaluable"
    assert row["statuses"] == "SINGLE_CLASS_TEST"
    assert row["model"] == ""
    assert row["delta"] == "" and row["ci_lo"] == "" and row["ci_hi"] == ""


def test_mixed_status_cell_is_whole_cell_not_evaluable(tmp_path):
    in_dir, out_dir = tmp_path / "in", tmp_path / "out"

    def mutate(fam, rows):
        if fam == "ft_tier1_family":
            rows = _set(rows, FOCUS_CELLS[0], "rf",
                        status="FT_GENOMES_OUTSIDE_FROZEN_SPLIT", **_blank_ci())
        return rows

    _build_inputs(in_dir, "family", mutate=mutate)
    r = _run("family", in_dir, out_dir)
    assert r.returncode == 0, r.stderr
    assert "evaluable cells: 38" in r.stdout
    assert "not_evaluable cells: 1" in r.stdout
    rows = _read_summary(out_dir / "g4_tost_summary_family.csv")
    assert len(rows) == 39
    row = next(x for x in rows if x["family"] == "ft_tier1_family"
               and x["cell"] == "Klebsiella pneumoniae|meropenem")
    # conservative whole-cell call: no cherry-picking the two OK models
    assert row["tost_verdict"] == "not_evaluable"
    assert row["statuses"] == (
        "logreg:OK;rf:FT_GENOMES_OUTSIDE_FROZEN_SPLIT;xgb:OK")
    assert row["model"] == ""
    assert row["delta"] == "" and row["ci_lo"] == "" and row["ci_hi"] == ""


def test_existing_summary_not_overwritten_without_force(tmp_path):
    in_dir, out_dir = tmp_path / "in", tmp_path / "out"
    _build_inputs(in_dir, "family")
    out_dir.mkdir()
    (out_dir / "g4_tost_summary_family.csv").write_bytes(b"stale\n")
    (out_dir / "g4_tost_summary.csv").write_bytes(b"random-authority\n")

    r = _run("family", in_dir, out_dir)
    assert r.returncode != 0
    assert "--force" in (r.stderr + r.stdout)
    assert (out_dir / "g4_tost_summary_family.csv").read_bytes() == b"stale\n"
    assert (out_dir / "g4_tost_summary.csv").read_bytes() == b"random-authority\n"

    r = _run("family", in_dir, out_dir, "--force")
    assert r.returncode == 0, r.stderr
    assert len(_read_summary(out_dir / "g4_tost_summary_family.csv")) == 39
    # even --force must not touch the random-fold authority table
    assert (out_dir / "g4_tost_summary.csv").read_bytes() == b"random-authority\n"


def test_force_never_overwrites_results_authoritative_file(tmp_path):
    fake_repo = tmp_path / "fake_repo"
    (fake_repo / "experiments").mkdir(parents=True)
    (fake_repo / "scripts").mkdir(parents=True)
    shutil.copy(SCRIPT, fake_repo / "experiments" / SCRIPT.name)
    shutil.copy(REPO / "scripts" / "amr_contract.py",
                fake_repo / "scripts" / "amr_contract.py")
    in_dir = tmp_path / "in"
    _build_inputs(in_dir, "family")
    out_dir = fake_repo / "results" / "ft_paired_delta"
    out_dir.mkdir(parents=True)
    (out_dir / "g4_tost_summary_family.csv").write_bytes(b"stale\n")

    r = subprocess.run(
        [sys.executable, str(fake_repo / "experiments" / SCRIPT.name),
         "--fold", "family", "--in-dir", str(in_dir),
         "--out-dir", str(out_dir), "--force"],
        capture_output=True, text=True, timeout=120)
    assert r.returncode != 0
    assert "never overwritten" in (r.stderr + r.stdout)
    assert (out_dir / "g4_tost_summary_family.csv").read_bytes() == b"stale\n"


def test_time_fold_writes_only_fold_suffixed_summary(tmp_path):
    in_dir, out_dir = tmp_path / "in", tmp_path / "out"
    _build_inputs(in_dir, "time")
    r = _run("time", in_dir, out_dir)
    assert r.returncode == 0, r.stderr
    assert (out_dir / "g4_tost_summary_time.csv").exists()
    assert (out_dir / "g4_tost_summary_time.sha256").exists()
    assert not (out_dir / "g4_tost_summary_family.csv").exists()
    assert not (out_dir / "g4_tost_summary.csv").exists()
    rows = _read_summary(out_dir / "g4_tost_summary_time.csv")
    assert len(rows) == 39
    assert {x["fold"] for x in rows} == {"time"}
    assert all(x["family"].endswith("_time") for x in rows)


def test_fold_flag_required_and_random_rejected(tmp_path):
    in_dir, out_dir = tmp_path / "in", tmp_path / "out"
    _build_inputs(in_dir, "family")
    out_dir.mkdir()
    for argv in ([], ["--fold", "random"]):
        r = subprocess.run(
            [sys.executable, str(SCRIPT), "--in-dir", str(in_dir),
             "--out-dir", str(out_dir), *argv],
            capture_output=True, text=True, timeout=120)
        assert r.returncode != 0, argv
        assert list(out_dir.glob("*.csv")) == []
