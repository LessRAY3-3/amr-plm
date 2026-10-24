#!/usr/bin/env python
"""Review-hardening P2: RQ5 final口径 one-liner (s43/s44 only; s42 fleet口径 retired).

Kp prop_carriers_pred_R_S mean±std (pandas default ddof=1) across the s43/s44
joint summaries; Ec/Kp observed counts are asserted from the same files.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
FT03 = REPO / "results" / "ft03"
OUT_TXT = FT03 / "rq5_final.txt"
SEED_FILES = {43: FT03 / "s43" / "joint_summary_random.csv", 44: FT03 / "s44" / "joint_summary_random.csv"}


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--decimals", type=int, default=4)
    args = p.parse_args()

    props = []
    ec = kp = None
    for seed, path in SEED_FILES.items():
        df = pd.read_csv(path)
        kp_row = df[df["species"] == "Klebsiella pneumoniae"]
        ec_row = df[df["species"] == "Escherichia coli"]
        if len(kp_row) != 1 or len(ec_row) != 1:
            raise SystemExit(f"{path}: expected exactly one Kp and one Ec row")
        if int(kp_row["n_carriers"].iloc[0]) != 334:
            raise SystemExit(f"{path}: n_carriers != 334")
        props.append(float(kp_row["prop_carriers_pred_R_S"].iloc[0]))
        ec_n = (int(ec_row["n_obs_true_R_S"].iloc[0]), int(ec_row["n_obs_both_labels"].iloc[0]))
        kp_n = (int(kp_row["n_obs_true_R_S"].iloc[0]), int(kp_row["n_obs_both_labels"].iloc[0]))
        if ec is None:
            ec, kp = ec_n, kp_n
        elif (ec, kp) != (ec_n, kp_n):
            raise SystemExit(f"{path}: observed counts disagree with s43")
    if ec != (0, 19) or kp != (0, 46):
        raise SystemExit(f"unexpected observed counts: Ec {ec[0]}/{ec[1]}, Kp {kp[0]}/{kp[1]}")

    s = pd.Series(props)
    d = args.decimals
    line = (
        f"Kp {s.mean():.{d}f}±{s.std(ddof=1):.{d}f}"
        f"（s43/s44 口径，n_carrier=334/fold）；Ec {ec[0]}/{ec[1]}；实测 Kp {kp[0]}/{kp[1]}"
    )
    OUT_TXT.write_text(line + "\n", encoding="utf-8")
    print(line)
    print(f"raw mean={s.mean()!r} std_ddof1={s.std(ddof=1)!r}")
    print(f"wrote {OUT_TXT}")


if __name__ == "__main__":
    main()
