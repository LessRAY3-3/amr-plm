#!/usr/bin/env python3
"""Research-D4: structure/mechanism-prior allele scores (annotation-only).

Three drug-agnostic allele tables over the 92 family-split needed alleles,
zero training, no test labels (zs_06 column contract: allele, gene_family,
dllr + provenance columns; sha256 sidecars next to every CSV):

  ambloop   per-allele mean criticality weight over substitutions:
              w = 2 when the Ambler position lies within ±3 of a catalytic
                  anchor {70, 73, 130, 166, 234} (class A);
              w = 1 when it lies in the Ambler Omega-loop window 161-179;
              w = 0 otherwise;
            allele score = mean(w) over its substitutions; 0 mutations -> 0.0
  ambdist   per-allele mean of -min|Ambler - anchor| over the same anchors
            (Å-like Ambler-space distance, uncapped); 0 mutations -> 0.0
  ctxm14dms Judge et al. Commun Biol 2023 (doi:10.1038/s42003-023-04422-z)
            CTX-M-14 active-site DMS (17 Ambler positions x 20 aa, three
            selection conditions) transferred onto each substitution via
            Ambler numbering; a substitution is covered only when its Ambler
            position is on the DMS panel AND the DMS wild-type residue equals
            the substitution's reference residue (per-mutation fail-closed,
            mismatches are dropped, not guessed); allele score = mean covered
            relative_fitness across available conditions; no covered
            substitution -> 0.0

Ambler offset derivation (fail-closed, per family on the annotated WT
precursor from allele_seqs.fa): find the three conserved class-A motifs
SXXK (start in 60..80 -> Ambler 70-73), SDN (-> 130-132) and K[ST]G
(-> 234-236); the three implied offsets must agree, the four catalytic
residues S70/S130/E166/K234 must then check out, and the derived offsets
must equal the pinned values TEM +2 / SHV +4 / CTX-M -3. KPC-2 is derived
as an extra cross-check and must equal +1 — the repo-documented
sequential D178 == Ambler D179 rule (scripts/14_build_labels.py). Any
inconsistency aborts before outputs are written.

Fail-closed gates:
  1. needed table sha256 sidecar verifies; exactly 92 rows, status ok,
     gene families covered by the pinned offset table;
  2. every allele / ref_allele / wt_allele exists in allele_seqs.fa;
  3. every substitution: ref_seq[ref_pos] == wt, allele_seq[mut_pos] == mut;
     Ambler position derived from ref_pos (ref numbering, indel columns are
     not in subs and stay unscored — same convention as zs_06);
  4. offset derivation + pinned assertions + KPC cross-check;
  5. every output table covers all 92 alleles with finite dllr; each CSV
     gets a sha256 sidecar; one provenance JSON records input hashes,
     offsets, coverage and machine.

Blocked arms (documented here so the report can cite one place): ProSST-2048
per-allele scoring needs a per-allele structure (scripts/23_prosst_score.py
contract) and no fold exists for the 92 family-fold alleles (only KPC-panel
PDBs under results/structures_kpc_panel/); the ESM3-sm-open weights are not
on this machine. Both wait for remote recovery (m3 folding env / win4070).

Usage (repo root, m4):  .venv/bin/python scripts/zs_10_struct_allele_scores.py
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
DEFAULT_NEEDED = REPO / "results" / "zs_rescue" / "needed_alleles.csv"
DEFAULT_FASTA = REPO / "data" / "processed" / "allele_seqs.fa"
DEFAULT_DMS = REPO / "data" / "processed" / "ctxm14_dms.csv"
DEFAULT_OUT_DIR = REPO / "results" / "zs_rescue_struct" / "scores"

EXPECTED_N_ALLELES = 92
ANCHORS = (70, 73, 130, 166, 234)
OMEGA_WINDOW = (161, 179)
ACTIVE_HALO = 3
EXPECTED_OFFSETS = {"TEM": 2, "SHV": 4, "CTX-M": -3}
KPC_OFFSET = 1  # documented: sequential D178 == Ambler D179
MOTIF_SXXK = re.compile(r"S..K")
MOTIF_SDN = re.compile(r"SDN")
MOTIF_KTG = re.compile(r"K[ST]G")
ENTRIES = ("indep_ambloop", "indep_ambdist", "indep_ctxm14dms")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_sidecar(path: Path) -> str:
    digest = sha256_file(path)
    path.with_suffix(path.suffix + ".sha256").write_text(f"{digest}  {path.name}\n")
    return digest


def check_sidecar(path: Path) -> None:
    candidates = [
        path.with_suffix(path.suffix + ".sha256"),
        path.with_suffix(".sha256"),
    ]
    side = next((c for c in candidates if c.is_file()), None)
    if side is None:
        raise SystemExit(f"missing sha256 sidecar for {path}")
    want = side.read_text().split()[0]
    got = sha256_file(path)
    if want != got:
        raise SystemExit(f"sha256 mismatch for {path.name}: {got} != {want}")


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    name: str | None = None
    parts: list[str] = []
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(parts).upper()
                name = line[1:].split()[0]
                parts = []
            else:
                if name is None:
                    raise SystemExit(f"{path}: sequence before header")
                parts.append(line)
    if name is not None:
        records[name] = "".join(parts).upper()
    return records


# ---------------------------------------------------------------------------
# Ambler offset derivation (fail-closed)
# ---------------------------------------------------------------------------


def _motif_start(seq: str, pattern: re.Pattern[str], lo: int, hi: int,
                  label: str) -> int:
    hits = [m.start() + 1 for m in pattern.finditer(seq) if lo <= m.start() + 1 <= hi]
    if len(hits) != 1:
        raise SystemExit(f"offset derivation: {label} expected 1 hit in "
                         f"[{lo},{hi}], got {hits}")
    return hits[0]


def derive_offset(seq: str, label: str) -> dict:
    """Conserved-motif offset derivation + catalytic-residue checks."""
    sxxk = _motif_start(seq, MOTIF_SXXK, 60, 80, f"{label} SXXK")
    sdn = _motif_start(seq, MOTIF_SDN, 120, 140, f"{label} SDN")
    ktg = _motif_start(seq, MOTIF_KTG, 225, 245, f"{label} K[ST]G")
    offsets = {"SXXK": 70 - sxxk, "SDN": 130 - sdn, "KTG": 234 - ktg}
    if len(set(offsets.values())) != 1:
        raise SystemExit(f"{label}: motif offsets disagree: {offsets}")
    offset = next(iter(offsets.values()))
    checks = {}
    for amb, want in ((70, "S"), (130, "S"), (166, "E"), (234, "K")):
        pos = amb - offset
        if not 1 <= pos <= len(seq):
            raise SystemExit(f"{label}: Ambler {amb} -> seq {pos} out of range")
        got = seq[pos - 1]
        checks[f"ambler_{amb}"] = {"seq_pos": pos, "residue": got, "want": want}
        if got != want:
            raise SystemExit(
                f"{label}: Ambler {amb} residue {got} != {want} (offset {offset})")
    return {"offset": offset, "motifs": offsets, "motif_starts":
            {"SXXK": sxxk, "SDN": sdn, "KTG": ktg}, "residue_checks": checks}


def build_offsets(seqs: dict[str, str]) -> dict[str, dict]:
    out: dict[str, dict] = {}
    for family, wt in (("TEM", "TEM-1"), ("SHV", "SHV-1"), ("CTX-M", "CTX-M-9")):
        if wt not in seqs:
            raise SystemExit(f"family WT {wt} missing from fasta")
        info = derive_offset(seqs[wt], f"{family}({wt})")
        want = EXPECTED_OFFSETS[family]
        if info["offset"] != want:
            raise SystemExit(
                f"{family}: derived offset {info['offset']} != pinned {want}")
        out[family] = {**info, "wt_allele": wt}
    if "KPC-2" in seqs:
        kpc = derive_offset(seqs["KPC-2"], "KPC-2(cross-check)")
        if kpc["offset"] != KPC_OFFSET:
            raise SystemExit(
                f"KPC-2 cross-check: {kpc['offset']} != documented {KPC_OFFSET}")
        out["KPC-2__crosscheck"] = kpc
    return out


# ---------------------------------------------------------------------------
# scoring arms
# ---------------------------------------------------------------------------


def ambler_of(ref_pos: int, offset: int) -> int:
    return int(ref_pos) + int(offset)


def criticality_weight(ambler: int) -> int:
    if min(abs(ambler - a) for a in ANCHORS) <= ACTIVE_HALO:
        return 2
    if OMEGA_WINDOW[0] <= ambler <= OMEGA_WINDOW[1]:
        return 1
    return 0


def load_dms(path: Path) -> tuple[dict[tuple[int, str], list[float]], dict[int, str]]:
    frame = pd.read_csv(path)
    required = {"position", "wildtype", "mutant", "condition", "relative_fitness"}
    if not required.issubset(frame.columns):
        raise SystemExit(f"{path.name}: missing columns {required - set(frame.columns)}")
    table: dict[tuple[int, str], list[float]] = {}
    wt_by_pos: dict[int, str] = {}
    for row in frame.itertuples():
        pos = int(row.position)
        wt_by_pos.setdefault(pos, str(row.wildtype))
        if wt_by_pos[pos] != str(row.wildtype):
            raise SystemExit(f"DMS position {pos}: inconsistent wildtype")
        try:
            fitness = float(row.relative_fitness)
        except (TypeError, ValueError):
            continue
        if np.isfinite(fitness):
            table.setdefault((pos, str(row.mutant)), []).append(fitness)
    return table, wt_by_pos


def score_allele(
    subs: list[dict],
    offset: int,
    dms_table: dict[tuple[int, str], list[float]],
    dms_wt: dict[int, str],
) -> dict:
    weights, dists, dms_vals = [], [], []
    for sub in subs:
        ref_pos = int(sub["ref_pos"])
        mut = str(sub["mut"])
        wt = str(sub["wt"])
        amb = ambler_of(ref_pos, offset)
        weights.append(criticality_weight(amb))
        dists.append(min(abs(amb - a) for a in ANCHORS))
        if amb in dms_wt and dms_wt[amb] == wt:
            vals = dms_table.get((amb, mut))
            if vals:
                dms_vals.append(float(np.mean(vals)))
    n_mut = len(subs)
    return {
        "n_mut": n_mut,
        "dllr_ambloop": float(np.mean(weights)) if n_mut else 0.0,
        "dllr_ambdist": float(-np.mean(dists)) if n_mut else 0.0,
        "dllr_ctxm14dms": float(np.mean(dms_vals)) if dms_vals else 0.0,
        "n_dms_covered": len(dms_vals),
        "n_active_or_loop": int(sum(1 for w in weights if w > 0)),
    }


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    ap.add_argument("--needed", type=Path, default=DEFAULT_NEEDED)
    ap.add_argument("--fasta", type=Path, default=DEFAULT_FASTA)
    ap.add_argument("--dms", type=Path, default=DEFAULT_DMS)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args(argv)

    check_sidecar(args.needed)
    needed = pd.read_csv(args.needed, dtype=str, keep_default_na=False)
    if len(needed) != EXPECTED_N_ALLELES:
        raise SystemExit(f"needed rows {len(needed)} != {EXPECTED_N_ALLELES}")
    if not (needed.status == "ok").all():
        raise SystemExit("needed table has non-ok rows")
    unknown = sorted(set(needed.gene_family) - set(EXPECTED_OFFSETS))
    if unknown:
        raise SystemExit(f"unknown gene families (no pinned offset): {unknown}")

    seqs = read_fasta(args.fasta)
    for col in ("allele", "ref_allele", "wt_allele"):
        missing = sorted(set(needed[col]) - set(seqs))
        if missing:
            raise SystemExit(f"{col} missing from fasta: {missing[:5]}")

    offsets = build_offsets(seqs)
    dms_table, dms_wt = load_dms(args.dms)

    rows = []
    for rec in needed.itertuples():
        allele_seq = seqs[rec.allele]
        ref_seq = seqs[rec.ref_allele]
        subs = json.loads(rec.subs) if rec.subs else []
        if int(rec.n_indel) and not subs:
            # indel-only alleles: no substitution columns, all arms -> 0.0
            pass
        for sub in subs:
            ref_pos = int(sub["ref_pos"])
            mut_pos = int(sub["mut_pos"])
            if not 1 <= ref_pos <= len(ref_seq) or not 1 <= mut_pos <= len(allele_seq):
                raise SystemExit(f"{rec.allele}: sub position out of range {sub}")
            if ref_seq[ref_pos - 1] != str(sub["wt"]):
                raise SystemExit(
                    f"{rec.allele}: ref_seq[{ref_pos}]={ref_seq[ref_pos - 1]} != "
                    f"wt {sub['wt']}")
            if allele_seq[mut_pos - 1] != str(sub["mut"]):
                raise SystemExit(
                    f"{rec.allele}: allele_seq[{mut_pos}]={allele_seq[mut_pos - 1]} != "
                    f"mut {sub['mut']}")
        offset = offsets[rec.gene_family]["offset"]
        scored = score_allele(subs, offset, dms_table, dms_wt)
        rows.append({
            "allele": rec.allele,
            "gene_family": rec.gene_family,
            "ref_allele": rec.ref_allele,
            "ambler_offset": offset,
            "n_mut": scored["n_mut"],
            "n_dms_covered": scored["n_dms_covered"],
            "n_active_or_loop": scored["n_active_or_loop"],
            "dllr_ambloop": f"{scored['dllr_ambloop']:.6f}",
            "dllr_ambdist": f"{scored['dllr_ambdist']:.6f}",
            "dllr_ctxm14dms": f"{scored['dllr_ctxm14dms']:.6f}",
        })
    frame = pd.DataFrame(rows)
    if set(frame.allele) != set(needed.allele):
        raise SystemExit("output allele set != needed set")
    if len(frame) != EXPECTED_N_ALLELES:
        raise SystemExit(f"output rows {len(frame)} != {EXPECTED_N_ALLELES}")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    methods = {
        "indep_ambloop": "ambler_annotation_active_site_pm3_or_omega161_179_mean_weight",
        "indep_ambdist": "ambler_annotation_negative_mean_distance_to_catalytic_anchors",
        "indep_ctxm14dms": "judge2023_ctxm14_dms_mean_relative_fitness_ambler_transfer",
    }
    dllr_cols = {
        "indep_ambloop": "dllr_ambloop",
        "indep_ambdist": "dllr_ambdist",
        "indep_ctxm14dms": "dllr_ctxm14dms",
    }
    written: dict[str, dict] = {}
    for entry in ENTRIES:
        col = dllr_cols[entry]
        out = frame[[
            "allele", "gene_family", "ref_allele", "ambler_offset", "n_mut",
            "n_dms_covered", "n_active_or_loop", col,
        ]].rename(columns={col: "dllr"}).copy()
        out["dllr"] = out["dllr"].astype(float)
        if not np.isfinite(out.dllr).all():
            raise SystemExit(f"{entry}: non-finite dllr")
        out["model"] = entry.split("_", 1)[1]
        out["method"] = methods[entry]
        path = args.out_dir / f"allele_score_{entry}.csv"
        tmp = path.with_suffix(".csv.tmp")
        out.to_csv(tmp, index=False)
        tmp.rename(path)
        digest = write_sidecar(path)
        written[entry] = {
            "path": str(path),
            "sha256": digest,
            "n_alleles": int(len(out)),
            "n_nonzero": int((out.dllr != 0).sum()),
            "dllr_mean": float(out.dllr.mean()),
            "dllr_std": float(out.dllr.std()),
        }
        print(f"[table] {entry}: n={len(out)} nonzero={written[entry]['n_nonzero']} "
              f"sha={digest[:12]}", flush=True)

    provenance = {
        "task": "D4 structure/mechanism-prior allele scores (zs_10)",
        "created": datetime.now(timezone.utc).isoformat(),
        "machine": platform.node(),
        "python": sys.version.split()[0],
        "inputs": {
            "needed": {"path": str(args.needed), "sha256": sha256_file(args.needed)},
            "fasta": {"path": str(args.fasta), "sha256": sha256_file(args.fasta)},
            "dms": {"path": str(args.dms), "sha256": sha256_file(args.dms)},
        },
        "n_alleles": EXPECTED_N_ALLELES,
        "ambler_offsets": offsets,
        "anchors": list(ANCHORS),
        "omega_window": list(OMEGA_WINDOW),
        "active_halo": ACTIVE_HALO,
        "definitions": methods,
        "tables": written,
        "dms_panel_positions": sorted(int(p) for p in dms_wt),
        "blocked_arms": {
            "indep_prosst2048": (
                "no per-allele structures for the 92 family-fold alleles "
                "(results/structures_kpc_panel/ is KPC-only; folding backend "
                "absent on m4; m3/win4070 ssh down) — deferred to remote recovery"
            ),
            "esm3_style": (
                "ESM3-sm-open weights/package not on m4; remote recovery"
            ),
        },
        "notes": [
            "annotation-only, zero training, no test labels",
            "indel columns are not in needed.subs and stay unscored (zs_06 convention)",
            "scheme prefix indep_ in entry names is the zs_09 taxonomy requirement; "
            "these are annotation scores, not masked marginals",
            "no git commit (task red line)",
        ],
    }
    prov_path = args.out_dir.parent / "struct_allele_scores.provenance.json"
    prov_path.write_text(json.dumps(provenance, indent=2, default=str) + "\n")
    write_sidecar(prov_path)
    print(f"[provenance] {prov_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
