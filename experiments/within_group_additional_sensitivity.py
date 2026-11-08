#!/usr/bin/env python3
"""Whole-genome pooling and exact two-way residualization diagnostics, without tuning."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

import within_group_dose_law as v1


def exact_slope(frame):
    x = frame.presence_margin.to_numpy(float)
    y = frame.rescue_contrib.to_numpy(float)
    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError("raw sensitivity expected complete paired variables")
    cell = frame.family.astype(str) + "::" + frame.cell.astype(str)
    lineage = frame.family.astype(str) + "::" + frame.lineage_stratum.astype(str)
    design = np.column_stack([pd.get_dummies(z).to_numpy(float) for z in (cell, lineage)])
    xy = np.column_stack([x, y])
    residual = xy - design @ np.linalg.lstsq(design, xy, rcond=None)[0]
    denominator = np.dot(residual[:, 0], residual[:, 0])
    if denominator <= 1e-12:
        raise ValueError("no residual predictor variation")
    exact = float(np.dot(residual[:, 0], residual[:, 1]) / denominator)
    cc, nc = v1._codes(cell)
    lc, nl = v1._codes(lineage)
    sequential = v1._chain_slope(x, y, cc, nc, lc, nl)
    return dict(n=len(frame), sequential=sequential, exact_two_way=exact,
                residual_design_inner_product_max=float(np.abs(design.T @ residual).max()))


def main():
    path = v1.DEFAULT_INPUT
    frame = pd.read_csv(path)
    root = v1.REPO / "results/within_group_cluster_repair_20261109/additional_sensitivity"
    root.mkdir(exist_ok=False)
    points = {family: exact_slope(g) for family, g in frame.groupby("family")}
    points["pooled"] = exact_slope(frame)
    cc, nc = v1._codes(frame.family.astype(str) + "::" + frame.cell.astype(str))
    lc, nl = v1._codes(frame.family.astype(str) + "::" + frame.lineage_stratum.astype(str))
    gc, ng = v1._codes(frame.genome_id)
    fit = v1.fe_slope(frame.presence_margin, frame.rescue_contrib, cc, nc, 10000, 42,
                     lc, nl, cluster_codes=gc, n_clusters=ng)
    result = dict(exact_point_sensitivity=points, pooled_genome_cluster_bootstrap=fit,
                  n_genomes=ng, n_boot=10000, bootstrap_seed=42,
                  input_sha256=v1.sha256_file(path), script_sha256=v1.sha256_file(Path(__file__)),
                  kernel_sha256=v1.sha256_file(Path(v1.__file__)),
                  protocol_sha256=v1.sha256_file(v1.REPO / "docs/within_group_sensitivity_protocol_2026-11-09.md"))
    (root / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
