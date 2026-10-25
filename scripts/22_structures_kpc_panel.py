#!/usr/bin/env python3
"""Stage-5: batch ESMFold2 structures for the KPC clinical variant panel.

ProSST structure-token preparation: build every unique in-scope KPC variant
protein from ``data/processed/clinical_variant_panel.csv`` and fold each one
with ESMFold2 (MPS, bf16) into ``results/structures_kpc_panel/<variant>.pdb``.

Scope (explicit decisions, see experiments/LOG.md for the run record):
  * ``gene == KPC`` rows only. One construct per NCBI allele
    (``enzyme_variant`` = real allele name, rows = full protein diff vs
    KPC-2), plus literature-only variants that have no NCBI rows, plus BLDB
    rows taken one row at a time (BLDB rows are single-mutant catalogue
    entries on a fixed background - e.g. four different AAs at Ambler 105 -
    not multi-row alleles).
  * a construct is in scope when it carries >=1 substitution (the panel's
    single/combo variants); indel-only alleles are counted and skipped; the
    NCBI reference row builds the WT baseline (0 mutations).

Numbering (verified against the data before application):
  * ``numbering == "KPC-2 precursor"`` rows are 1-based sequential
    coordinates on the KPC-2 reference (293 aa) - 332/332 sub rows
    WT-assert.
  * ``numbering == "Ambler"`` rows (Hobson 2022 / Karaiskos 2025 / BLDB)
    are converted with the 08 anchor ``seq = Ambler - 1`` (Ambler 179 ==
    sequential 178; scripts/08_ambler_map.py). Every converted row is
    WT-asserted against the reference before application; failures go to
    quarantine.csv - no per-region offset hard-coding (Ambler gaps make the
    offset drift at the C-term; 6/56 Ambler sub rows fail the -1 anchor and
    are quarantined rather than fudged).
  * Ambler insertion/deletion rows are never applied: indel anchors are not
    convertible by the 08 anchor (empirical NCBI-vs-Hobson anchor offsets
    range -1..-4, plus one gross mismatch) and applying them would
    double-count events NCBI already carries. They are quarantined with
    reason ``ambler_indel_anchor_unreliable``. NCBI indel rows apply
    normally (reference coordinates).
  * Hobson substitution rows whose allele also has NCBI rows are
    cross-checks only (NCBI protein diffs are ground truth); failures are
    quarantined as ``cross_check_*``, the construct still builds from NCBI.

Build rules: all mutations are reference coordinates; substitutions are
applied simultaneously (order-independent on reference coords), deletions
skip their span, insertions emit after their anchor residue. Any
in-construct conflict (two different substitutions at one position,
sub/ins inside a deleted span, ...) quarantines the whole construct, and so
does any quarantined row of an NCBI construct (a partial mutation set would
fold a missing-mutation fake protein). Construct names — and therefore PDB
filenames — are ``_sanitize_name``-normalized on both name fields
(``enzyme_variant`` and ``genotype_context``).

Outputs (under --outdir):
  * variants.fasta   unique in-scope sequences (fold queue, post-dedup)
  * quarantine.csv   every excluded row/construct and why
  * summary.csv      variant,n_variants,seq_len,plddt_mean,pdb_path,status
  * <variant>.pdb    one structure per folded variant

Resume: re-running skips constructs whose summary status is ``ok`` with a
PDB on disk; ``pending``/``failed`` constructs are (re)tried. One fold takes
~45 s on the M3 Max (MPS bf16, official cookbook档 num_loops=10 /
num_sampling_steps=50, single sequence, no MSA). The two MPS must-patches
from docs/setup_m3max.md (outer autocast bf16 + linalg.det -> fp32) are
applied in the fold loop; torch/esm imports stay lazy so the build logic
tests run without them.

Usage:
  python scripts/22_structures_kpc_panel.py --build-only      # construct only
  python scripts/22_structures_kpc_panel.py --limit 3         # fold smoke
  nohup python scripts/22_structures_kpc_panel.py \
      > logs/structures_kpc_panel_$(date +%Y%m%d).log 2>&1 &  # full run
"""

from __future__ import annotations

import argparse
import os
import re
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
PANEL_DEFAULT = REPO / "data" / "processed" / "clinical_variant_panel.csv"
FASTA_DEFAULT = REPO / "data" / "processed" / "allele_seqs.fa"
OUTDIR_DEFAULT = REPO / "results" / "structures_kpc_panel"
MODEL_ID_DEFAULT = "biohub/ESMFold2"

# 08 anchor: Ambler 179 == sequential 178 (scripts/08_ambler_map.py)
AMBLER_TO_SEQ_OFFSET = -1
REF_SEQ_ID = "KPC-2"

NCBI_SOURCE = "NCBI Pathogen Detection ReferenceGeneCatalog"
BLDB_SOURCE = "BLDB"
LITERATURE_SOURCES = frozenset({"Hobson 2022 AAC", "Karaiskos 2025 Antibiotics"})

SUMMARY_COLUMNS = ["variant", "n_variants", "seq_len", "plddt_mean", "pdb_path", "status"]
QUARANTINE_COLUMNS = [
    "variant",
    "source",
    "numbering",
    "position",
    "wt_aa",
    "mut_aa",
    "reason",
    "detail",
]


@dataclass(frozen=True)
class NormRow:
    """One panel row normalized to sequential (KPC-2 precursor) coordinates."""

    kind: str  # sub | ins | del | ref
    pos: int  # 1-based; ins: insert AFTER this residue; ref: 0
    wt: str
    mut: str
    source: str
    numbering: str
    raw_pos: str
    context: str


@dataclass
class Variant:
    name: str
    rows: list[NormRow] = field(default_factory=list)
    sequence: str | None = None
    status: str = "pending"  # pending | ok | quarantined | failed
    reason: str = ""
    n_variants: int = 0


def _s(value) -> str:
    """Normalize a CSV cell to a stripped string ('' for NaN/None)."""
    if value is None or pd.isna(value):
        return ""
    return str(value).strip()


def _pos(value) -> int | None:
    """Panel positions arrive as floats ('103.0'); None when absent."""
    text = _s(value)
    if not text:
        return None
    return int(float(text))


def parse_reference_fasta(path: Path, seq_id: str = REF_SEQ_ID) -> str:
    """Minimal FASTA reader (biopython is not a CI-parity dependency)."""
    seq_parts: list[str] = []
    found = False
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if found:
                    break
                found = line[1:].split()[0] == seq_id
            elif found:
                seq_parts.append(line)
    if not found or not seq_parts:
        raise KeyError(f"{seq_id} not found in {path}")
    return "".join(seq_parts).upper()


def to_seq_position(pos: int, numbering: str) -> int:
    """Convert a panel position to 1-based sequential coordinates."""
    if numbering == "KPC-2 precursor":
        return pos
    if numbering == "Ambler":
        return pos + AMBLER_TO_SEQ_OFFSET
    raise ValueError(f"unknown numbering scheme: {numbering!r}")


def normalize_row(row: pd.Series, ref: str) -> tuple[NormRow | None, dict | None]:
    """Normalize one panel row; return (NormRow, None) or (None, quarantine dict)."""
    enzyme = _s(row["enzyme_variant"])
    source = _s(row["source"])
    numbering = _s(row["numbering"])
    vtype = _s(row["variant_type"])
    raw_pos = _s(row["position"])
    wt = _s(row["wt_aa"]).upper()
    mut = _s(row["mut_aa"]).upper()
    context = _s(row["genotype_context"])

    def bad(reason: str, detail: str) -> tuple[None, dict]:
        return None, {
            "variant": enzyme,
            "source": source,
            "numbering": numbering,
            "position": raw_pos,
            "wt_aa": wt,
            "mut_aa": mut,
            "reason": reason,
            "detail": detail,
        }

    if vtype == "reference":
        return NormRow("ref", 0, "", "", source, numbering, raw_pos, context), None
    if vtype not in {"sub", "ins", "del"}:
        return bad("unknown_variant_type", vtype)

    pos = _pos(row["position"])
    if pos is None:
        return bad("missing_position", vtype)
    try:
        seq_pos = to_seq_position(pos, numbering)
    except ValueError as exc:
        return bad("unknown_numbering", str(exc))

    if vtype == "sub":
        if not (1 <= seq_pos <= len(ref)) or ref[seq_pos - 1] != wt:
            actual = ref[seq_pos - 1] if 1 <= seq_pos <= len(ref) else "out_of_range"
            return bad("wt_assert_failed", f"seq_pos={seq_pos} ref={actual} expected={wt}")
        return NormRow("sub", seq_pos, wt, mut, source, numbering, raw_pos, context), None
    if vtype == "del":
        if not wt or not (1 <= seq_pos <= len(ref)):
            return bad("del_out_of_range", f"seq_pos={seq_pos}")
        if ref[seq_pos - 1 : seq_pos - 1 + len(wt)] != wt:
            actual = ref[seq_pos - 1 : seq_pos - 1 + len(wt)]
            return bad("wt_assert_failed", f"seq_pos={seq_pos} ref={actual} expected={wt}")
        return NormRow("del", seq_pos, wt, mut, source, numbering, raw_pos, context), None
    # ins: mut carries the inserted residues; anchor is "after seq_pos"
    if not mut:
        return bad("ins_missing_sequence", f"seq_pos={seq_pos}")
    if not (0 <= seq_pos <= len(ref)):
        return bad("anchor_out_of_range", f"seq_pos={seq_pos}")
    return NormRow("ins", seq_pos, wt, mut, source, numbering, raw_pos, context), None


def build_sequence(ref: str, rows: list[NormRow]) -> tuple[str | None, str]:
    """Apply normalized rows on reference coordinates; return (seq, conflict_reason)."""
    subs: dict[int, str] = {}
    dels: list[tuple[int, int]] = []
    ins: dict[int, str] = {}
    for row in rows:
        if row.kind == "ref":
            continue
        if row.kind == "sub":
            prior = subs.get(row.pos)
            if prior is not None and prior != row.mut:
                return None, f"sub_conflict@{row.pos}:{prior}/{row.mut}"
            subs[row.pos] = row.mut
        elif row.kind == "del":
            start, end = row.pos - 1, row.pos - 1 + len(row.wt)
            if any(not (end <= a or start >= b) for a, b in dels):
                return None, f"del_overlap@{row.pos}"
            dels.append((start, end))
        else:  # ins
            prior = ins.get(row.pos)
            if prior is not None and prior != row.mut:
                return None, f"ins_conflict@{row.pos}"
            ins[row.pos] = row.mut

    del_set = {i for a, b in dels for i in range(a, b)}
    for pos in subs:
        if (pos - 1) in del_set:
            return None, f"sub_inside_del@{pos}"
    for pos in ins:
        if pos and (pos - 1) in del_set:
            return None, f"ins_anchor_inside_del@{pos}"

    out: list[str] = []
    if 0 in ins:
        out.append(ins[0])
    for i, aa in enumerate(ref, start=1):
        if (i - 1) in del_set:
            continue
        out.append(subs.get(i, aa))
        if i in ins:
            out.append(ins[i])
    return "".join(out), ""


def _sanitize_name(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9_-]+", "_", text).strip("_")


def construct_variants(panel: pd.DataFrame, ref: str) -> tuple[list[Variant], list[dict], dict]:
    """Build all in-scope constructs; return (variants, quarantine_rows, stats)."""
    kpc = panel[panel["gene"] == "KPC"].copy()
    quarantines: list[dict] = []
    constructs: list[Variant] = []

    # --- NCBI alleles: one construct per enzyme_variant ------------------
    ncbi = kpc[kpc["source"] == NCBI_SOURCE]
    ncbi_names = {_sanitize_name(str(e)) for e in ncbi["enzyme_variant"]}
    for enzyme, group in ncbi.groupby("enzyme_variant", sort=True):
        var = Variant(name=_sanitize_name(str(enzyme)) or "unnamed")
        raw_mut_rows = 0
        failed_row = ""
        for _, row in group.iterrows():
            if _s(row["variant_type"]) != "reference":
                raw_mut_rows += 1
            norm, badrow = normalize_row(row, ref)
            if badrow is not None:
                quarantines.append(badrow)
                failed_row = failed_row or str(badrow["reason"])
                continue
            if norm is not None and norm.kind != "ref":
                var.rows.append(norm)
        if failed_row or (raw_mut_rows and not var.rows):
            # one quarantined row quarantines the construct whole: keeping the
            # remaining rows would fold a missing-mutation fake protein
            var.status = "quarantined"
            var.reason = (
                f"row_quarantined:{failed_row}" if failed_row else "all_rows_quarantined"
            )
        constructs.append(var)

    # --- literature rows (Hobson / Karaiskos, Ambler) ---------------------
    lit_names: set[str] = set()
    for _, row in kpc[kpc["source"].isin(LITERATURE_SOURCES)].iterrows():
        enzyme = _s(row["enzyme_variant"])
        vtype = _s(row["variant_type"])
        if vtype in {"ins", "del"}:
            quarantines.append(
                {
                    "variant": enzyme,
                    "source": _s(row["source"]),
                    "numbering": _s(row["numbering"]),
                    "position": _s(row["position"]),
                    "wt_aa": _s(row["wt_aa"]),
                    "mut_aa": _s(row["mut_aa"]),
                    "reason": "ambler_indel_anchor_unreliable",
                    "detail": "Ambler indel anchors are not convertible by the 08 anchor",
                }
            )
            continue
        norm, badrow = normalize_row(row, ref)
        if badrow is not None:
            badrow["reason"] = f"cross_check_{badrow['reason']}"
            quarantines.append(badrow)
            continue
        if norm is None:
            continue
        if _sanitize_name(enzyme) in ncbi_names:
            continue  # cross-check passed; NCBI rows already carry the allele
        name = _sanitize_name(enzyme) or "unnamed"
        lit_names.add(name)
        target = next((v for v in constructs if v.name == name), None)
        if target is None:
            target = Variant(name=name)
            constructs.append(target)
        target.rows.append(norm)

    # --- BLDB rows: each row is an independent single mutant --------------
    for _, row in kpc[kpc["source"] == BLDB_SOURCE].iterrows():
        enzyme = _sanitize_name(_s(row["enzyme_variant"])) or "unnamed"
        context = _sanitize_name(_s(row["genotype_context"])) or "unknown"
        name = f"{enzyme}__{context}"
        norm, badrow = normalize_row(row, ref)
        var = Variant(name=name)
        if badrow is not None:
            quarantines.append(badrow)
            var.status = "quarantined"
            var.reason = badrow["reason"]
            constructs.append(var)
            continue
        if norm is not None and norm.kind != "ref":
            var.rows.append(norm)
        constructs.append(var)

    # --- build sequences + scope filter ------------------------------------
    in_scope: list[Variant] = []
    indel_only = 0
    for var in constructs:
        if var.status == "quarantined":
            in_scope.append(var)
            continue
        seq, conflict = build_sequence(ref, var.rows)
        n_sub = sum(1 for r in var.rows if r.kind == "sub")
        if seq is None:
            var.status = "quarantined"
            var.reason = conflict
            quarantines.append(
                {
                    "variant": var.name,
                    "source": "",
                    "numbering": "",
                    "position": "",
                    "wt_aa": "",
                    "mut_aa": "",
                    "reason": "construct_conflict",
                    "detail": conflict,
                }
            )
            in_scope.append(var)
            continue
        if n_sub == 0 and var.rows:
            indel_only += 1  # out of scope: no substitution content
            continue
        var.sequence = seq
        var.n_variants = len(var.rows)
        in_scope.append(var)

    # --- dedup by sequence (keep NCBI-backed names first) ------------------
    seen: dict[str, Variant] = {}
    for var in sorted(in_scope, key=lambda v: (0 if v.name in ncbi_names else 1, v.name)):
        if var.status != "pending" or var.sequence is None:
            continue
        kept = seen.get(var.sequence)
        if kept is None:
            seen[var.sequence] = var
            continue
        var.status = "quarantined"
        var.reason = f"dedup_duplicate_of:{kept.name}"
        quarantines.append(
            {
                "variant": var.name,
                "source": "",
                "numbering": "",
                "position": "",
                "wt_aa": "",
                "mut_aa": "",
                "reason": "dedup_duplicate",
                "detail": f"identical sequence to {kept.name}",
            }
        )

    in_scope.sort(key=lambda v: v.name)
    stats = {
        "kpc_rows": int(len(kpc)),
        "constructs": len(constructs),
        "in_scope": sum(1 for v in in_scope if v.status in {"pending", "ok"}),
        "indel_only_excluded": indel_only,
        "quarantined_constructs": sum(1 for v in in_scope if v.status == "quarantined"),
        "quarantined_rows": len(quarantines),
        "literature_standalone": sorted(lit_names),
    }
    return in_scope, quarantines, stats


# ---------------------------------------------------------------------------
# ESMFold2 fold loop (torch / esm imports stay lazy)
# ---------------------------------------------------------------------------


def _apply_mps_patches(torch_mod) -> None:
    """docs/setup_m3max.md must-do #2: linalg.det gets bf16 under the outer

    autocast (Kabsch det(U @ Vh)) and crashes on MPS; promote to fp32.
    """
    original_det = torch_mod.linalg.det

    def det_fp32(input, *args, **kwargs):  # noqa: PT001 - mirrors torch.linalg.det
        return original_det(input.to(dtype=torch_mod.float32), *args, **kwargs)

    torch_mod.linalg.det = det_fp32


def fold_variants(
    variants: list[Variant],
    outdir: Path,
    model_id: str,
    limit: int | None = None,
) -> None:
    """Fold every pending variant to <outdir>/<name>.pdb; update summary.csv.

    ``ok`` constructs with a PDB on disk are skipped (resume); ``failed`` ones
    are retried by default (transient MPS errors should not lose a variant).
    """
    import torch
    from esm.models.esmfold2 import (
        ESMFold2InputBuilder,
        EsmFold2Model,
        ProteinInput,
        StructurePredictionInput,
    )

    _apply_mps_patches(torch)
    print(f"[fold] loading {model_id} (mps, bf16 trunk fp32) ...", flush=True)
    t0 = time.perf_counter()
    model = EsmFold2Model.from_pretrained(
        model_id,
        device="mps",
        esmc_precision="bf16",
        local_files_only=True,
    )
    model.set_kernel_backend(None)
    builder = ESMFold2InputBuilder()
    print(f"[fold] load {time.perf_counter() - t0:.1f}s", flush=True)

    queue = [
        v for v in variants if v.sequence is not None and v.status not in {"quarantined", "ok"}
    ]
    if limit is not None:
        queue = queue[:limit]
    print(f"[fold] queue {len(queue)} variants", flush=True)

    summary_path = outdir / "summary.csv"
    for idx, var in enumerate(queue, start=1):
        pdb_path = outdir / f"{var.name}.pdb"
        tmp_path = outdir / f".{var.name}.pdb.tmp"
        t0 = time.perf_counter()
        try:
            spi = StructurePredictionInput(sequences=[ProteinInput(id="A", sequence=var.sequence)])
            with torch.inference_mode(), torch.autocast(device_type="mps", dtype=torch.bfloat16):
                result = builder.fold(
                    model,
                    spi,
                    num_loops=10,
                    num_sampling_steps=50,
                    num_diffusion_samples=1,
                    seed=0,
                )
            plddt = float(result.plddt.float().mean())
            complex_pdb = result.complex.to_protein_complex().normalize_chain_ids_for_pdb()
            complex_pdb.to_pdb(str(tmp_path))
            os.replace(tmp_path, pdb_path)
            var.status = "ok"
            var.reason = ""
            print(
                f"[fold] {idx}/{len(queue)} {var.name} ok "
                f"plddt={plddt:.4f} {time.perf_counter() - t0:.1f}s",
                flush=True,
            )
            _attach_plddt(var, plddt)
        except Exception as exc:  # noqa: BLE001 - one bad variant must not kill the batch
            var.status = "failed"
            var.reason = f"{type(exc).__name__}: {exc}"
            print(f"[fold] {idx}/{len(queue)} {var.name} FAILED {var.reason}", flush=True)
        write_summary(variants, summary_path)
        if idx % 10 == 0:
            torch.mps.empty_cache()


_PLDDT: dict[str, float] = {}


def _attach_plddt(var: Variant, value: float) -> None:
    _PLDDT[var.name] = value


def _plddt_of(var: Variant) -> float | str:
    return _PLDDT.get(var.name, "")


def write_summary(variants: list[Variant], path: Path) -> None:
    rows = [
        {
            "variant": v.name,
            "n_variants": v.n_variants,
            "seq_len": len(v.sequence) if v.sequence else "",
            "plddt_mean": _plddt_of(v) if v.status == "ok" else "",
            "pdb_path": str(path.parent / f"{v.name}.pdb") if v.status == "ok" else "",
            "status": v.status,
        }
        for v in variants
    ]
    tmp = path.with_suffix(".csv.tmp")
    pd.DataFrame(rows, columns=SUMMARY_COLUMNS).to_csv(tmp, index=False)
    os.replace(tmp, path)


def _merge_previous_status(variants: list[Variant], path: Path) -> None:
    """On resume, keep ok/failed history so completed PDBs are not redone."""
    if not path.exists():
        return
    prev = pd.read_csv(path)
    by_name = {str(r["variant"]): r for _, r in prev.iterrows()}
    for var in variants:
        row = by_name.get(var.name)
        if row is None:
            continue
        status = str(row["status"])
        pdb = path.parent / f"{var.name}.pdb"
        if status == "ok" and pdb.exists():
            var.status = "ok"
            if not pd.isna(row.get("plddt_mean", float("nan"))):
                _attach_plddt(var, float(row["plddt_mean"]))
        elif status == "failed" and var.status == "pending":
            var.status = "pending"  # retried by default


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("--panel", type=Path, default=PANEL_DEFAULT)
    parser.add_argument("--fasta", type=Path, default=FASTA_DEFAULT)
    parser.add_argument("--outdir", type=Path, default=OUTDIR_DEFAULT)
    parser.add_argument("--model-id", default=MODEL_ID_DEFAULT)
    parser.add_argument("--limit", type=int, default=None, help="fold at most N variants")
    parser.add_argument("--build-only", action="store_true", help="construct + quarantine only")
    args = parser.parse_args(argv)

    ref = parse_reference_fasta(args.fasta)
    panel = pd.read_csv(args.panel)
    variants, quarantines, stats = construct_variants(panel, ref)

    args.outdir.mkdir(parents=True, exist_ok=True)
    quarantine_path = args.outdir / "quarantine.csv"
    pd.DataFrame(quarantines, columns=QUARANTINE_COLUMNS).to_csv(quarantine_path, index=False)

    _merge_previous_status(variants, args.outdir / "summary.csv")
    write_summary(variants, args.outdir / "summary.csv")

    with (args.outdir / "variants.fasta").open("w") as handle:
        for var in variants:
            if var.sequence is None or var.status == "quarantined":
                continue
            handle.write(f">{var.name} n_variants={var.n_variants} status={var.status}\n")
            seq = var.sequence
            for i in range(0, len(seq), 60):
                handle.write(seq[i : i + 60] + "\n")

    print(f"[build] ref_len={len(ref)} panel_kpc_rows={stats['kpc_rows']}", flush=True)
    print(f"[build] constructs={stats['constructs']} in_scope={stats['in_scope']}", flush=True)
    print(
        f"[build] indel_only_excluded={stats['indel_only_excluded']} "
        f"quarantined_constructs={stats['quarantined_constructs']} "
        f"quarantine_rows={stats['quarantined_rows']}",
        flush=True,
    )
    print(f"[build] literature_standalone={stats['literature_standalone']}", flush=True)
    for var in variants:
        if var.status == "quarantined":
            print(f"[build] quarantined {var.name}: {var.reason}", flush=True)

    if args.build_only:
        return 0

    fold_variants(variants, args.outdir, args.model_id, limit=args.limit)
    write_summary(variants, args.outdir / "summary.csv")
    summary = pd.read_csv(args.outdir / "summary.csv")
    counts = summary["status"].value_counts().to_dict()
    print(f"[done] summary status counts: {counts}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
