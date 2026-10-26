#!/usr/bin/env python
"""Regenerate figures/fig_rq5_tradeoff.png from the RQ5 3-seed summary CSV.

Reads ``results/ft03/rq5_3seed/rq5_3seed_summary.csv`` (written by
``scripts/rv02b_rq5_3seed.py``: three seeds x two species) and redraws the
RQ5 trade-off figure with values computed from that table only — the Kp
carrier R_S proportion mean±std (ddof=1) over the three seeds, the Ec
proportion, and the observed R_S counts — never with hard-coded percentages.
Missing or inconsistent inputs (missing seeds/species rows, cross-seed
disagreement in n_carriers / observed counts / Ec proportion, or
prop != n_carriers_pred_R_S / n_carriers) exit non-zero without touching the
figure. The PNG is written atomically.

Usage (repo root; matplotlib lives in .venv, not .venv-ci):

    .venv/bin/python scripts/rv02c_rq5_tradeoff_figure.py
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import math
import os
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DEFAULT_SUMMARY = REPO / "results" / "ft03" / "rq5_3seed" / "rq5_3seed_summary.csv"
DEFAULT_OUT = REPO / "figures" / "fig_rq5_tradeoff.png"
EXPECTED_SOURCES = ("s42-filtered", "s43", "s44")
SPECIES_ORDER = ("Klebsiella pneumoniae", "Escherichia coli")
DISPLAY = {"Klebsiella pneumoniae": "K. pneumoniae", "Escherichia coli": "E. coli"}
REQUIRED_COLS = (
    "source", "species", "prop_carriers_pred_R_S", "n_carriers",
    "n_carriers_pred_R_S", "n_obs_true_R_S", "n_obs_both_labels",
)
FLOAT_TOL = 1e-12
BAR_COLOR = "#4c72b0"
FIGSIZE = (12.8, 8.8)
DPI = 100


def _fail(msg: str):
    raise SystemExit(f"[rq5-tradeoff] {msg}")


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _load_summary(path: Path) -> dict[tuple[str, str], dict]:
    if not path.is_file():
        _fail(f"missing input: {path}")
    with path.open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        rows = list(reader)
        fieldnames = reader.fieldnames or []
    missing = [c for c in REQUIRED_COLS if c not in fieldnames]
    if missing:
        _fail(f"{path}: missing columns {missing}")
    if not rows:
        _fail(f"{path}: empty summary")

    by: dict[tuple[str, str], dict] = {}
    for i, raw in enumerate(rows, start=2):
        where = f"{path}:{i}"
        source = (raw.get("source") or "").strip()
        species = (raw.get("species") or "").strip()
        if source not in EXPECTED_SOURCES:
            _fail(f"{where}: unexpected source {source!r}")
        if species not in SPECIES_ORDER:
            _fail(f"{where}: unexpected species {species!r}")
        key = (source, species)
        if key in by:
            _fail(f"{where}: duplicate row for {key}")
        try:
            n_car = int((raw.get("n_carriers") or "").strip())
            n_car_pred = int((raw.get("n_carriers_pred_R_S") or "").strip())
            n_obs_rs = int((raw.get("n_obs_true_R_S") or "").strip())
            n_obs_both = int((raw.get("n_obs_both_labels") or "").strip())
            prop = float((raw.get("prop_carriers_pred_R_S") or "").strip())
        except ValueError:
            _fail(f"{where}: unreadable numeric field")
        if n_car <= 0 or n_obs_both <= 0:
            _fail(f"{where}: non-positive n_carriers/n_obs_both_labels")
        if not math.isfinite(prop) or not 0.0 <= prop <= 1.0:
            _fail(f"{where}: prop_carriers_pred_R_S out of range: {prop}")
        if abs(prop - n_car_pred / n_car) > FLOAT_TOL:
            _fail(
                f"{where}: prop {prop} != n_carriers_pred_R_S/n_carriers "
                f"{n_car_pred}/{n_car}"
            )
        by[key] = {
            "prop": prop, "n_carriers": n_car, "n_carriers_pred_R_S": n_car_pred,
            "n_obs_true_R_S": n_obs_rs, "n_obs_both_labels": n_obs_both,
        }

    expected = {(s, sp) for s in EXPECTED_SOURCES for sp in SPECIES_ORDER}
    if set(by) != expected:
        _fail(f"{path}: rows {sorted(by)} != expected {sorted(expected)}")
    for species in SPECIES_ORDER:
        picks = [by[(s, species)] for s in EXPECTED_SOURCES]
        for field in ("n_carriers", "n_obs_true_R_S", "n_obs_both_labels"):
            values = {p[field] for p in picks}
            if len(values) != 1:
                _fail(f"{species}: {field} disagrees across seeds: {sorted(values)}")
    ec_props = {by[(s, "Escherichia coli")]["prop"] for s in EXPECTED_SOURCES}
    if len(ec_props) != 1:
        _fail(f"Escherichia coli proportion disagrees across seeds: {sorted(ec_props)}")
    return by


def _render(kp_mean: float, kp_std: float, ec_prop: float,
            obs_labels: dict[str, str], n_seeds: int) -> bytes:
    try:
        import matplotlib
    except ModuleNotFoundError:
        _fail("matplotlib not installed — run with .venv/bin/python")
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    kp_pct, std_pct, ec_pct = kp_mean * 100, kp_std * 100, ec_prop * 100
    x = [0, 1]
    width = 0.35
    fig, ax = plt.subplots(figsize=FIGSIZE, dpi=DPI)
    ax.bar(
        [xi - width / 2 for xi in x], [kp_pct, ec_pct], width,
        color=BAR_COLOR, edgecolor="black", label="ft03 predicted (%)",
    )
    ax.bar(
        [xi + width / 2 for xi in x], [0.0, 0.0], width,
        facecolor="white", edgecolor="black", hatch="///", label="observed (%)",
    )
    if std_pct > 0:
        ax.errorbar(
            [x[0] - width / 2], [kp_pct], yerr=[std_pct], fmt="none",
            ecolor="black", elinewidth=3, capsize=10, capthick=3,
        )
    pad = 0.5
    ax.text(
        x[0] - width / 2, kp_pct + std_pct + pad,
        f"{kp_pct:.2f}±{std_pct:.2f}% ({n_seeds}-seed)",
        ha="center", va="bottom", fontsize=16,
    )
    ax.text(
        x[1] - width / 2, ec_pct + pad, f"{ec_pct:.1f}%",
        ha="center", va="bottom", fontsize=16,
    )
    for xi, species in zip(x, SPECIES_ORDER):
        ax.text(
            xi + width / 2, pad, obs_labels[species],
            ha="center", va="bottom", fontsize=16,
        )
    ax.set_ylim(0, max(kp_pct + std_pct, 1.0) * 1.25)
    ax.set_xticks(x, [DISPLAY[sp] for sp in SPECIES_ORDER], fontsize=16)
    ax.tick_params(axis="y", labelsize=15)
    ax.set_ylabel("carriers predicted CAZ-AVI R ∧ meropenem S (%)", fontsize=16)
    ax.set_title(
        "RQ5 trade-off: multi-task head predicts a pattern\n"
        "the phenotype data never shows",
        fontsize=21,
    )
    ax.yaxis.grid(True, color="#cccccc")
    ax.set_axisbelow(True)
    ax.legend(loc="upper right", fontsize=15)
    fig.tight_layout()
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=DPI)
    plt.close(fig)
    return buf.getvalue()


def _write_atomic(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(dir=str(path.parent), prefix=path.name + ".", suffix=".tmp")
    tmp = Path(tmp_name)
    try:
        with os.fdopen(fd, "wb") as fh:
            fh.write(data)
        os.chmod(tmp, 0o644)
        os.replace(tmp, path)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--summary", type=Path, default=DEFAULT_SUMMARY)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()

    by = _load_summary(args.summary)
    raw = args.summary.read_bytes()
    print(f"[rq5-tradeoff] input {args.summary} sha256={_sha256_bytes(raw)}", flush=True)

    kp_props = []
    for source in EXPECTED_SOURCES:
        rec = by[(source, "Klebsiella pneumoniae")]
        kp_props.append(rec["prop"])
        print(f"[rq5-tradeoff] {source} Kp prop={rec['prop']:.6f} "
              f"({rec['prop'] * 100:.2f}%)", flush=True)
    ec_prop = by[(EXPECTED_SOURCES[0], "Escherichia coli")]["prop"]
    kp_rec = by[(EXPECTED_SOURCES[0], "Klebsiella pneumoniae")]
    ec_rec = by[(EXPECTED_SOURCES[0], "Escherichia coli")]

    n_seeds = len(kp_props)
    kp_mean = sum(kp_props) / n_seeds
    kp_std = math.sqrt(sum((p - kp_mean) ** 2 for p in kp_props) / (n_seeds - 1))
    obs_labels = {
        "Klebsiella pneumoniae":
            f"{kp_rec['n_obs_true_R_S']}/{kp_rec['n_obs_both_labels']}",
        "Escherichia coli":
            f"{ec_rec['n_obs_true_R_S']}/{ec_rec['n_obs_both_labels']}",
    }
    print(
        f"[rq5-tradeoff] Kp {n_seeds}-seed mean={kp_mean * 100:.2f}% "
        f"std_ddof1={kp_std * 100:.2f}% -> label "
        f"\"{kp_mean * 100:.2f}±{kp_std * 100:.2f}% ({n_seeds}-seed)\"",
        flush=True,
    )
    print(
        f"[rq5-tradeoff] Ec prop={ec_prop * 100:.1f}%; observed "
        f"Kp {obs_labels['Klebsiella pneumoniae']} "
        f"Ec {obs_labels['Escherichia coli']}; "
        f"n_carrier={kp_rec['n_carriers']}/fold",
        flush=True,
    )

    png = _render(kp_mean, kp_std, ec_prop, obs_labels, n_seeds)
    _write_atomic(args.out, png)
    print(f"[rq5-tradeoff] wrote {args.out} sha256={_sha256_bytes(png)}", flush=True)


if __name__ == "__main__":
    main()
