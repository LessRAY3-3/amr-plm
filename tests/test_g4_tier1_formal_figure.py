"""Guards for experiments/g4_tier1_formal_figure.py.

Two layers, neither of which writes into the repo:

* the fail-closed table checks, exercised on synthetic 27/54-row mirrors in
  ``tmp_path`` (so a gate that stops firing is visible here even though the
  numbers are not statistically meaningful);
* the renderer, skipped when matplotlib is absent (the CI layer only pins
  pandas), and a skip-guarded read-only check of the published figure plus the
  published tables under gitignored ``results/`` (AGENTS rule 6).
"""
from __future__ import annotations

import struct
import sys
from pathlib import Path

import pytest

pd = pytest.importorskip("pandas")

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "experiments"))
import g4_tier1_formal_figure as mod  # noqa: E402

INPUT_DIR = REPO / "results" / "g4_tier1_formal_statistics_20261115"
PUBLISHED = REPO / "figures" / "g4_tier1_formal_statistics_reviewed_20261118.png"

GENOME_INFERIOR = 13
ANI99_EQUIVALENT = (0, 1)
ANI99_SUPERIOR = 2
ANI99_INFERIOR = (3, 4)
ANI99_COLLAPSED = (0, 1, 2, 3, 12, 15, 19)


def synthetic_rows() -> tuple[list[dict], list[dict]]:
    """27 master rows / 54 TOST rows that satisfy every pinned tally."""
    master: list[dict] = []
    tost: list[dict] = []
    index = 0
    for fold, species, drug in mod.CELL_ORDER:
        cell = mod.cell_key(fold, species, drug)
        for model in mod.MODELS:
            delta = -0.03 - 0.002 * index
            genome_outcome = "inferior_beyond_margin" if index < GENOME_INFERIOR else "uncertain"
            if index in ANI99_EQUIVALENT:
                ani99_outcome = "equivalent_within_margin"
            elif index == ANI99_SUPERIOR:
                ani99_outcome = "superior_beyond_margin"
            elif index in ANI99_INFERIOR:
                ani99_outcome = "inferior_beyond_margin"
            else:
                ani99_outcome = "uncertain"
            collapsed = index in ANI99_COLLAPSED
            master.append(
                {
                    "cell": cell,
                    "fold": fold,
                    "species": species,
                    "drug": drug,
                    "model": model,
                    "delta": delta,
                    "ci95_lo_genome_id": delta - 0.012,
                    "ci95_hi_genome_id": delta + 0.012,
                    "n_boot_valid_genome_id": 10000,
                    "outcome_genome_id": genome_outcome,
                    "ci95_lo_ani99": delta - 0.020,
                    "ci95_hi_ani99": delta + 0.020,
                    "n_boot_valid_ani99": 6493 if collapsed else 10000,
                    "outcome_ani99": ani99_outcome,
                }
            )
            tost.append(
                {
                    "cell": cell,
                    "fold": fold,
                    "species": species,
                    "drug": drug,
                    "model": model,
                    "unit": "genome_id",
                    "delta": delta,
                    "ci95_lo": delta - 0.012,
                    "ci95_hi": delta + 0.012,
                    "n_units": 400,
                    "n_boot_valid": 10000,
                    "se_ratio_boot_over_delong": 1.0,
                    "outcome_primary": genome_outcome,
                    "se_ratio_collapse": False,
                }
            )
            tost.append(
                {
                    "cell": cell,
                    "fold": fold,
                    "species": species,
                    "drug": drug,
                    "model": model,
                    "unit": "ani99",
                    "delta": delta,
                    "ci95_lo": delta - 0.020,
                    "ci95_hi": delta + 0.020,
                    "n_units": 6 if index >= 24 else 12,
                    "n_boot_valid": 6493 if collapsed else 10000,
                    "se_ratio_boot_over_delong": 0.1 if collapsed else 1.0,
                    "outcome_primary": ani99_outcome,
                    "se_ratio_collapse": collapsed,
                }
            )
            index += 1
    return master, tost


def frames() -> tuple[pd.DataFrame, pd.DataFrame]:
    master, tost = synthetic_rows()
    return pd.DataFrame(master), pd.DataFrame(tost)


def write_tables(directory: Path, master: pd.DataFrame, tost: pd.DataFrame) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    master.to_csv(directory / "tier1_master.csv", index=False)
    tost.to_csv(directory / "formal_tost.csv", index=False)


def raises(match: str, master: pd.DataFrame, tost: pd.DataFrame) -> None:
    with pytest.raises(SystemExit, match=match):
        mod.build_frame(master, tost)


# ------------------------------------------------------------------ valid path

def test_synthetic_tables_validate():
    master, tost = frames()
    frame = mod.build_frame(master, tost)
    assert len(frame) == 54
    assert list(frame["unit"].unique()) == ["ani99", "genome_id"]
    assert frame.groupby("unit").size().to_dict() == {"ani99": 27, "genome_id": 27}
    assert int(frame["is_collapse"].sum()) == 7
    assert frame.loc[frame["is_collapse"], "unit"].unique().tolist() == ["ani99"]


def test_frame_is_ordered_by_fold_then_cell_then_model():
    master, tost = frames()
    frame = mod.build_frame(master, tost)
    genome = frame[frame["unit"] == "genome_id"].reset_index(drop=True)
    assert genome["fold"].tolist() == ["random"] * 12 + ["time"] * 9 + ["family"] * 6
    assert genome["cell_ord"].is_monotonic_increasing
    first = genome.groupby("cell_ord", sort=True)["model"].apply(list)
    assert all(models == ["logreg", "rf", "xgb"] for models in first)
    label = genome.loc[genome["cell"] == mod.cell_key("family", "Escherichia coli", "aztreonam"),
                       "cell_label"].iloc[0]
    assert label == "Ec · aztreonam"


def test_layout_rows_puts_random_on_top_and_bands_do_not_overlap():
    master, tost = frames()
    frame = mod.build_frame(master, tost)
    genome = frame[frame["unit"] == "genome_id"].reset_index(drop=True)
    rows, bands = mod.layout_rows(genome)
    ys = [r["y"] for r in rows]
    assert ys == sorted(ys)
    assert rows[0]["fold"] == "random" and rows[-1]["fold"] == "family"
    assert [b[0] for b in bands] == ["random", "time", "family"]
    for (_, start, end), nxt in zip(bands, bands[1:], strict=False):
        assert start < end
        assert nxt[1] > end


def test_load_tables_reads_the_csv_roundtrip(tmp_path):
    master, tost = frames()
    write_tables(tmp_path, master, tost)
    loaded_master, loaded_tost = mod.load_tables(tmp_path)
    frame = mod.build_frame(loaded_master, loaded_tost)
    assert len(frame) == 54


def test_load_tables_fails_closed_on_missing_file(tmp_path):
    write_tables(tmp_path, *frames())
    (tmp_path / "formal_tost.csv").unlink()
    with pytest.raises(SystemExit, match="missing input table"):
        mod.load_tables(tmp_path)


# --------------------------------------------------------------- negative paths

def test_rejects_wrong_master_row_count():
    master, tost = frames()
    raises("expected 27 master comparisons", master.iloc[:-1], tost)


def test_rejects_wrong_tost_row_count():
    master, tost = frames()
    raises("expected 54 TOST rows", master, tost.iloc[:-1])


def test_rejects_unknown_unit():
    master, tost = frames()
    tost.loc[tost["unit"] == "ani99", "unit"] = "ani"
    raises("unexpected units", master, tost)


def test_rejects_delta_disagreement_between_tables():
    master, tost = frames()
    tost.loc[tost["unit"] == "ani99", "delta"] = -0.05
    raises("disagrees between tables", master, tost)


def test_rejects_ci_disagreement_between_tables():
    master, tost = frames()
    tost.loc[3, "ci95_lo"] = tost.loc[3, "delta"] + 0.001
    raises("95% CI lo disagrees", master, tost)


def test_rejects_master_interval_not_covering_delta():
    master, tost = frames()
    master.loc[2, "ci95_hi_ani99"] = master.loc[2, "delta"] - 0.001
    raises("outside its own 95% CI", master, tost)


def test_rejects_boot_draws_out_of_range():
    master, tost = frames()
    master.loc[0, "n_boot_valid_genome_id"] = 0
    raises("n_boot_valid outside", master, tost)


def test_rejects_collapse_flag_on_primary_units():
    master, tost = frames()
    genome_row = tost.index[tost["unit"] == "genome_id"][0]
    tost.loc[genome_row, "se_ratio_collapse"] = True
    spare = tost.index[(tost["unit"] == "ani99") & (tost["se_ratio_collapse"])][-1]
    tost.loc[spare, "se_ratio_collapse"] = False
    tost.loc[spare, "se_ratio_boot_over_delong"] = 1.0
    raises("ANI99-only", master, tost)


def test_rejects_collapse_flag_disagreeing_with_se_ratio():
    master, tost = frames()
    row = tost.index[(tost["unit"] == "ani99") & (tost["se_ratio_collapse"])][0]
    tost.loc[row, "se_ratio_boot_over_delong"] = 0.9
    raises("collapse flag disagrees|collapse flag set without", master, tost)


def test_rejects_changed_outcome_tally():
    master, tost = frames()
    tost.loc[(tost["unit"] == "genome_id") & (tost["outcome_primary"] == "uncertain"),
             "outcome_primary"] = "superior_beyond_margin"
    raises("outcome tally", master, tost)


def test_rejects_duplicate_comparison():
    master, tost = frames()
    duplicated = pd.concat([master, master.iloc[[0]]], ignore_index=True)
    raises("expected 27 master comparisons|repeats a", duplicated, tost)


# ------------------------------------------------------------------- rendering

def test_render_writes_a_non_empty_png(tmp_path):
    pytest.importorskip("matplotlib")
    master, tost = frames()
    frame = mod.build_frame(master, tost)
    out = tmp_path / "figure.png"
    summary = mod.render(frame, out, dpi=120)
    data = out.read_bytes()
    assert data[:8] == b"\x89PNG\r\n\x1a\n"
    width, height = struct.unpack(">II", data[16:24])
    assert width > 1000 and height > 700
    assert len(data) > 50_000
    assert summary["n_comparisons"] == 27
    assert summary["genome_id"].startswith("0 equivalent / 13 inferior / 0 superior / 14 uncertain")
    assert summary["ani99"].startswith("2 equivalent / 2 inferior / 1 superior / 22 uncertain")
    assert summary["n_collapse"] == 7
    img = pytest.importorskip("matplotlib.image")
    rgba = img.imread(out)
    assert rgba.shape[:2] == (height, width)
    assert float(rgba[..., :3].std()) > 0.02  # not a blank canvas


# ------------------------------------------------------- published artifacts

def test_published_tables_still_hold_the_documented_tallies():
    if not INPUT_DIR.exists():
        pytest.skip("results/ not in git; regenerate via experiments/g4_tier1_formal_statistics.py")
    frame = mod.build_frame(*mod.load_tables(INPUT_DIR))
    genome = frame[frame["unit"] == "genome_id"]["outcome_primary"].value_counts().to_dict()
    ani99 = frame[frame["unit"] == "ani99"]["outcome_primary"].value_counts().to_dict()
    assert genome["inferior_beyond_margin"] == 13 and genome["uncertain"] == 14
    assert "equivalent_within_margin" not in genome and "superior_beyond_margin" not in genome
    assert ani99["equivalent_within_margin"] == 2 and ani99["inferior_beyond_margin"] == 2
    assert ani99["superior_beyond_margin"] == 1 and ani99["uncertain"] == 22
    collapsed = frame[frame["is_collapse"]]
    assert len(collapsed) == 7
    assert set(collapsed["cell"]) == {
        mod.cell_key("time", "Klebsiella pneumoniae", "meropenem"),
        mod.cell_key("time", "Klebsiella pneumoniae", "piperacillin/tazobactam"),
        mod.cell_key("time", "Klebsiella pneumoniae", "ertapenem"),
    }
    assert (collapsed["se_ratio_boot_over_delong"] < 0.5).all()


def test_published_figure_is_present_and_sized():
    if not PUBLISHED.exists():
        pytest.skip("figure not in git; regenerate via experiments/g4_tier1_formal_figure.py")
    data = PUBLISHED.read_bytes()
    width, height = struct.unpack(">II", data[16:24])
    assert width >= 2800 and height >= 1800
    assert len(data) > 200_000
