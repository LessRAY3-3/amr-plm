#!/usr/bin/env python3
"""Build data/processed/ctxm14_dms.csv.

Source: Judge DC et al. (Palzkill lab), Commun Biol 2023,
doi:10.1038/s42003-023-04422-z (PMID 36635385, PMC9837174).

Files consumed (downloaded on demand into data/raw/ctxm14/):
  - 42003_2023_4422_MOESM4_ESM.xlsx = Supplementary Data 1 (raw counts,
    17 active-site positions x 20 aa, AMP/CTX/CAZ selections + naive library)
  - 42003_2023_4422_MOESM5_ESM.xlsx = Supplementary Data 2 (fitness values
    behind Figs 2, 3, 4, 6 and Figs. S2-S4)

Fitness is the paper's Eq. 1:
    F = log10(N_mut_sel / N_mut_naive) - log10(N_WT_sel / N_WT_naive)
(WT = 0; negative = depleted under selection), provided per replicate.

Output: one row per (position, mutant, condition); relative_fitness is the
mean over available replicates, individual replicates kept in fitness_rep1..3.
Validation on every run: replicate-1 fitness recomputed from Supplementary
Data 1 counts is cross-checked against Eq. 1 (<=5e-4) and recorded per
condition — AMP/CTX mismatches are fatal, CAZ deviations are recorded, not
fatal; WT rows must be 0.

Downloaded raw files get their sha256 appended to data/raw/sha256sums.txt
(scripts/12_chromosomal_task.py ensure_manifest format; new entries only,
existing lines are never overwritten).
"""

from __future__ import annotations

import csv
import hashlib
import math
import sys
import urllib.request
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
RAW = REPO / "data" / "raw" / "ctxm14"
OUT = REPO / "data" / "processed" / "ctxm14_dms.csv"

BASE = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1038%2Fs42003-023-04422-z/MediaObjects"
)
FILES = {
    "42003_2023_4422_MOESM4_ESM.xlsx": f"{BASE}/42003_2023_4422_MOESM4_ESM.xlsx",
    "42003_2023_4422_MOESM5_ESM.xlsx": f"{BASE}/42003_2023_4422_MOESM5_ESM.xlsx",
}
SOURCE_TAG = (
    "Judge et al. Commun Biol 2023 doi:10.1038/s42003-023-04422-z "
    "(PMC9837174) Supplementary Data 2"
)
FITNESS_SHEET = "Figs 2, 6, S2, S3, S4 (fitness)"
# (row of the position-header line in the fitness sheet, condition, count sheet,
#  selected-count column in Supplementary Data 1)
SECTIONS = [
    (0, "ampicillin", "ampicillin", "AMP rep 1"),
    (23, "cefotaxime", "cefotaxime", "CTX rep 1"),
    (46, "ceftazidime", "ceftazidime", "CAZ rep 1"),
]
AA20 = list("ACDEFGHIKLMNPQRSTVWY")


def fetch(url: str, dest: Path) -> None:
    if dest.exists() and dest.stat().st_size > 0:
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    print(f"downloading {dest.name}")
    req = urllib.request.Request(url, headers={"User-Agent": "amr-plm-data/1.0"})
    with urllib.request.urlopen(req, timeout=120) as r:
        dest.write_bytes(r.read())


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# line-oriented raw files get a line count in the manifest; binary ones "-"
TEXT_MANIFEST_SUFFIXES = {".txt", ".fasta", ".fa", ".csv", ".tsv", ".json"}


def manifest_lines(path: Path) -> int | str:
    if path.suffix.lower() not in TEXT_MANIFEST_SUFFIXES:
        return "-"
    with path.open("rb") as fh:
        return sum(1 for _ in fh)


def ensure_manifest(manifest: Path, sha: str, n_lines: int | str, rel_path: str) -> bool:
    """Append-only manifest (scripts/12_chromosomal_task.py format): add new
    paths, never overwrite an existing entry."""
    if manifest.exists() and rel_path in manifest.read_text(encoding="utf-8"):
        return False
    manifest.parent.mkdir(parents=True, exist_ok=True)
    with manifest.open("a", encoding="utf-8") as fh:
        fh.write(f"{sha}  {n_lines}  {rel_path}\n")
    return True


def load_counts(xl: pd.ExcelFile, sheet: str) -> pd.DataFrame:
    d = pd.read_excel(xl, sheet_name=sheet, header=0)
    d.columns = [str(c).strip() for c in d.columns]
    d = d[d["WT AA"].astype(str).str.match(r"^[A-Z]\d+$")].copy()
    d["Mut AA"] = d["Mut AA"].astype(str).str.strip()
    return d


def parse_fitness(fit: pd.DataFrame) -> tuple[list[dict], list[tuple[int, str]]]:
    positions: list[tuple[int, str]] = []
    rows: list[dict] = []
    for hdr_row, condition, _, _ in SECTIONS:
        headers = []
        for c in fit.columns:
            v = fit.iloc[hdr_row, c]
            if isinstance(v, str) and len(v) > 1 and v[0].isalpha() and v[1:].isdigit():
                headers.append((int(c), v))
        if not positions:
            positions = headers
        elif headers != positions:
            raise SystemExit(f"position headers differ in section {condition}")
        for header_col, site in headers:
            label_col = header_col - 1
            wt = site[0]
            pos_num = int(site[1:])
            for i, aa in enumerate(AA20):
                data_row = hdr_row + 2 + i
                label = str(fit.iloc[data_row, label_col]).strip()
                if label != aa:
                    raise SystemExit(
                        f"aa label mismatch at {site} row {data_row}: {label!r} != {aa!r}"
                    )
                reps: list[float] = []
                for vc in (header_col, header_col + 1, header_col + 2):
                    if vc >= fit.shape[1]:
                        break
                    v = fit.iloc[data_row, vc]
                    if pd.isna(v):
                        continue
                    reps.append(float(v))
                rows.append({
                    "position": pos_num,
                    "wildtype": wt,
                    "mutant": aa,
                    "condition": condition,
                    "relative_fitness": round(sum(reps) / len(reps), 6) if reps else "",
                    "fitness_rep1": reps[0] if len(reps) > 0 else "",
                    "fitness_rep2": reps[1] if len(reps) > 1 else "",
                    "fitness_rep3": reps[2] if len(reps) > 2 else "",
                    "n_reps": len(reps),
                    "source": SOURCE_TAG,
                })
    return rows, positions


def main() -> int:
    RAW.mkdir(parents=True, exist_ok=True)
    manifest = REPO / "data" / "raw" / "sha256sums.txt"
    for name, url in FILES.items():
        fetch(url, RAW / name)
        raw = RAW / name
        rel = str(raw.relative_to(REPO))
        if ensure_manifest(manifest, sha256_file(raw), manifest_lines(raw), rel):
            print(f"manifest + {rel}")

    fit = pd.read_excel(RAW / "42003_2023_4422_MOESM5_ESM.xlsx",
                        sheet_name=FITNESS_SHEET, header=None)
    rows, positions = parse_fitness(fit)

    problems: list[str] = []
    expected = len(positions) * len(AA20) * len(SECTIONS)
    if len(rows) != expected:
        problems.append(f"row count {len(rows)} != expected {expected}")
    wt_rows = [r for r in rows if r["mutant"] == r["wildtype"]]
    if len(wt_rows) != len(positions) * len(SECTIONS):
        problems.append(f"WT row count {len(wt_rows)} != {len(positions) * len(SECTIONS)}")
    for r in wt_rows:
        if r["relative_fitness"] == "":
            problems.append(f"WT row empty: {r}")
        elif abs(float(r["relative_fitness"])) > 1e-9:
            problems.append(f"WT row not 0: {r}")

    # cross-check replicate 1 against Eq. 1 recomputed from raw counts
    xl = pd.ExcelFile(RAW / "42003_2023_4422_MOESM4_ESM.xlsx")
    naive = load_counts(xl, "naive (pre-selection libraries)")
    n_idx = naive.set_index(["WT AA", "Mut AA"])
    skipped = 0
    stats: dict[str, dict[str, float]] = {
        c: {"ok": 0, "bad": 0, "max_delta": 0.0} for _, c, _, _ in SECTIONS
    }
    index = {(r["position"], r["mutant"], r["condition"]): r for r in rows}
    for _, condition, sel_sheet, sel_col in SECTIONS:
        sel = load_counts(xl, sel_sheet)
        s_idx = sel.set_index(["WT AA", "Mut AA"])
        for site in sorted(sel["WT AA"].unique()):
            wt = site[0]
            pos_num = int(site[1:])
            for aa in AA20:
                try:
                    v_mut_sel = float(s_idx.loc[(site, aa), sel_col])
                    v_wt_sel = float(s_idx.loc[(site, wt), sel_col])
                    v_mut_ns = float(n_idx.loc[(site, aa), "NS rep 1"])
                    v_wt_ns = float(n_idx.loc[(site, wt), "NS rep 1"])
                except KeyError:
                    skipped += 1
                    continue
                if min(v_mut_sel, v_wt_sel, v_mut_ns, v_wt_ns) == 0:
                    skipped += 1
                    continue
                f = math.log10(v_mut_sel / v_mut_ns) - math.log10(v_wt_sel / v_wt_ns)
                cell = index[(pos_num, aa, condition)]
                if cell["fitness_rep1"] == "":
                    skipped += 1
                    continue
                sheet_f = float(cell["fitness_rep1"])
                delta = abs(f - sheet_f)
                st = stats[condition]
                st["max_delta"] = max(st["max_delta"], delta)
                if delta <= 5e-4:
                    st["ok"] += 1
                else:
                    st["bad"] += 1
                    # AMP/CTX replicate 1 must reproduce Eq. 1 exactly; the CAZ
                    # block of Supplementary Data 2 deviates by an aa-specific
                    # offset (unexplained by the published counts) — recorded,
                    # not fatal.
                    if condition != "ceftazidime":
                        problems.append(
                            f"Eq.1 rep1 mismatch {site}{aa} {condition}: "
                            f"recomputed {f:.6f} vs sheet {sheet_f:.6f}"
                        )
    if problems:
        print("VALIDATION ISSUES:", file=sys.stderr)
        for p in problems:
            print("  " + p, file=sys.stderr)
        return 1

    OUT.parent.mkdir(parents=True, exist_ok=True)
    fields = ["position", "wildtype", "mutant", "condition", "relative_fitness",
              "fitness_rep1", "fitness_rep2", "fitness_rep3", "n_reps", "source"]
    with OUT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    print(f"wrote {OUT}")
    print(f"rows={len(rows)} positions={len(positions)} "
          f"conditions={len(SECTIONS)} aa/position={len(AA20)} (incl. WT)")
    for _, condition, _, _ in SECTIONS:
        st = stats[condition]
        print(f"  Eq.1 rep1 cross-check [{condition}]: ok={int(st['ok'])} "
              f"bad={int(st['bad'])} max|delta|={st['max_delta']:.3g}")
    print(f"  (skipped zero-count cells: {skipped}; "
          f"CAZ deviations are informational, see data/README.md)")
    for name in FILES:
        print(f"  raw {name}: sha256={sha256_file(RAW / name)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
