#!/usr/bin/env python3
"""Task-B fusion step 1: per-allele zero-shot joint ΔLLR with ESMC-600M.

Every allele in data/processed/allele_seqs.fa is scored as a multi-mutant
ProteinGym-style *joint* ΔLLR (same formula as 26_esm3_design /
zs_04_design_recheck): per substituted position,
    logP(mut | allele sequence masked at mut_pos)
  - logP(wt  | reference sequence masked at ref_pos),
summed over substitutions. Indel alignment columns are not scored and are
counted in n_indel (lower-bound approximation, as in the novel-allele triage).

Reference (WT) definition, per gene_family (family = allele name up to the
last '-<number>'; bare names such as 'CMY' form their own family):
  1. annotated BLDB WT from bla_variant_labels.reference_allele (majority
     vote), when that allele is in the library (TEM-1/SHV-1/CTX-M-9/KPC-2);
  2. otherwise the bare family-symbol allele (e.g. 'NDM'), if present;
  3. otherwise '<family>-1', if present;
  4. otherwise the family medoid (max mean global-alignment identity to the
     other library members; lexicographic tie-break).
Per allele the family WT is kept when global-alignment identity >= 0.90
(same threshold as the novel-allele triage LOO baseline); below that the
reference falls back to the nearest library allele within the family
(lexicographic tie-break). This defuses cross-subfamily WT ambiguity —
notably OXA, whose annotated WT (OXA-837) is absent from the library and
whose bare symbol belongs to a different subfamily than OXA-48-like.

Subcommands
  jobs   CPU  allele_seqs.fa + bla_variant_labels -> allele_dllr_jobs.csv
  score  CUDA joint ΔLLR per allele -> allele_dllr_600m.csv (+ mutations csv)

Bio.Align / torch load lazily so the jobs logic stays importable without them.

Usage (repo root):
  .venv/bin/python scripts/fusion_01_allele_dllr.py jobs
  .venv/bin/python scripts/fusion_01_allele_dllr.py score --device cuda
  win4070: ~/miniforge3/envs/amr/bin/python scripts/fusion_01_allele_dllr.py ...
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import pandas as pd

from amr_contract import read_fasta, sha256_file

REPO = Path(__file__).resolve().parents[1]
DEFAULT_FASTA = REPO / "data/processed/allele_seqs.fa"
DEFAULT_LABELS = REPO / "data/processed/bla_variant_labels.csv"
DEFAULT_OUT_DIR = REPO / "results/fusion_features"

IDENT_THRESHOLD = 0.90
FAMILY_RE = re.compile(r"^(.*)-[0-9][0-9A-Za-z]*$")
AA20 = list("ACDEFGHIKLMNPQRSTVWY")

_TORCH: dict = {}


def _load_torch():
    if "torch" not in _TORCH:
        import torch
        import torch.nn.functional as F

        _TORCH["torch"] = torch
        _TORCH["F"] = F
    return _TORCH["torch"], _TORCH["F"]


# ----------------------------------------------------------------- references


def family_of(allele: str) -> str:
    """'CTX-M-15' -> 'CTX-M'; 'OKP-A-11' -> 'OKP-A'; bare 'CMY' -> 'CMY'."""
    m = FAMILY_RE.match(allele)
    return m.group(1) if m else allele


def _make_aligner():
    from Bio import Align

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    return aligner


def alignment_identity(aligner, seq_a: str, seq_b: str) -> float:
    """Matches / max(ungapped lengths) over one global alignment."""
    if seq_a == seq_b:
        return 1.0
    aln = aligner.align(seq_a, seq_b)[0]
    rseq, aseq = str(aln[0]), str(aln[1])
    match = sum(1 for x, y in zip(rseq, aseq) if x == y and x != "-")
    return match / max(len(seq_a), len(seq_b))


def alignment_subs(aligner, ref_seq: str, alt_seq: str) -> tuple[list[dict], int]:
    """Substitutions (ref/mut 1-based coordinates) + count of indel columns."""
    if ref_seq == alt_seq:
        return [], 0
    aln = aligner.align(ref_seq, alt_seq)[0]
    rseq, aseq = str(aln[0]), str(aln[1])
    subs: list[dict] = []
    n_indel = 0
    ref_pos = mut_pos = 0
    for rc, ac in zip(rseq, aseq):
        if rc != "-":
            ref_pos += 1
        if ac != "-":
            mut_pos += 1
        if rc == "-" or ac == "-":
            n_indel += 1
            continue
        if rc != ac:
            subs.append({"ref_pos": ref_pos, "mut_pos": mut_pos, "wt": rc, "mut": ac})
    return subs, n_indel


def annotated_wt(labels: pd.DataFrame) -> dict[str, str]:
    """gene_family -> majority reference_allele from bla_variant_labels."""
    out = {}
    for fam, group in labels.groupby("gene_family"):
        out[str(fam)] = str(group.reference_allele.value_counts().idxmax())
    return out


def family_wt_and_rule(fam: str, members: list[str], seqs: dict[str, str],
                       annot: dict[str, str], aligner) -> tuple[str, str]:
    """Family WT allele + the rule that selected it (steps 1-4 of the doc)."""
    if fam in annot and annot[fam] in seqs:
        return annot[fam], "annotated_bldb_wt"
    if fam in seqs:
        return fam, "bare_family_symbol"
    numbered = f"{fam}-1"
    if numbered in seqs:
        return numbered, "numbered_wt_-1"
    mean_id = {
        a: sum(alignment_identity(aligner, seqs[a], seqs[b])
               for b in members if b != a) / max(len(members) - 1, 1)
        for a in members
    }
    top = max(mean_id.values())
    best = sorted(a for a in members if abs(mean_id[a] - top) < 1e-12)[0]
    return best, "medoid"


def build_reference_table(seqs: dict[str, str], labels: pd.DataFrame) -> pd.DataFrame:
    """Per allele: family WT, chosen scoring reference, identities, rules."""
    aligner = _make_aligner()
    annot = annotated_wt(labels)
    members: dict[str, list[str]] = {}
    for allele in seqs:
        members.setdefault(family_of(allele), []).append(allele)
    rows = []
    for fam in sorted(members):
        wt, wt_rule = family_wt_and_rule(fam, sorted(members[fam]), seqs, annot, aligner)
        for allele in sorted(members[fam]):
            wt_ident = alignment_identity(aligner, seqs[wt], seqs[allele])
            if allele == wt:
                ref, rule, ident = allele, "is_wt", 1.0
            elif wt_ident >= IDENT_THRESHOLD:
                ref, rule = wt, wt_rule
                ident = wt_ident
            else:
                cands = [(alignment_identity(aligner, seqs[b], seqs[allele]), b)
                         for b in members[fam] if b != allele]
                top = max(c[0] for c in cands)
                ref = sorted(b for i2, b in cands if abs(i2 - top) < 1e-12)[0]
                rule, ident = "family_nearest_fallback", top
            rows.append({
                "allele": allele,
                "gene_family": fam,
                "wt_allele": wt,
                "wt_rule": wt_rule,
                "wt_identity": round(float(wt_ident), 6),
                "ref_allele": ref,
                "ref_rule": rule,
                "ref_identity": round(float(ident), 6),
            })
    return pd.DataFrame(rows)


# ------------------------------------------------------------------- jobs


def cmd_jobs(args) -> int:
    seqs = read_fasta(Path(args.fasta))
    labels = pd.read_csv(args.labels, dtype=str, keep_default_na=False)
    refs = build_reference_table(seqs, labels)
    aligner = _make_aligner()

    rows = []
    for rec in refs.to_dict("records"):
        allele, ref = rec["allele"], rec["ref_allele"]
        subs, n_indel = alignment_subs(aligner, seqs[ref], seqs[allele])
        for sub in subs:
            if seqs[ref][sub["ref_pos"] - 1] != sub["wt"]:
                raise ValueError(f"{allele}: ref residue mismatch at {sub['ref_pos']}")
            if seqs[allele][sub["mut_pos"] - 1] != sub["mut"]:
                raise ValueError(f"{allele}: allele residue mismatch at {sub['mut_pos']}")
        rows.append({
            **rec,
            "n_mut": len(subs),
            "n_indel": n_indel,
            "subs": json.dumps(subs, separators=(",", ":")),
            "status": "ok",
        })
    frame = pd.DataFrame(rows)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(out, index=False)
    out.with_suffix(".sha256").write_text(f"{sha256_file(out)}  {out.name}\n")

    n_fallback = int((frame.ref_rule == "family_nearest_fallback").sum())
    print(
        f"[jobs] {len(frame)} alleles, {frame.gene_family.nunique()} families, "
        f"{int(frame.n_mut.sum())} substitutions, {int(frame.n_indel.sum())} indel columns, "
        f"{n_fallback} nearest-ref fallbacks -> {out}"
    )
    return 0


# ------------------------------------------------------------------- score


class EsmcLogp:
    """Cached per-position log-probs; scoring math matches zs_01/zs_novel."""

    def __init__(self, device: str = "cuda"):
        torch, _ = _load_torch()
        from esm.models.esmc import EsmcForMaskedLM, EsmcTokenizer

        self.tokenizer = EsmcTokenizer()
        self.model = EsmcForMaskedLM.from_pretrained(
            "biohub/ESMC-600M", device=device, dtype=torch.bfloat16, local_files_only=True
        ).eval()
        self.device = torch.device(device)
        self.mask_id = int(self.tokenizer.mask_token_id)
        self.cls_id = int(self.tokenizer.cls_token_id)
        self.eos_id = int(self.tokenizer.eos_token_id)
        self.aa_to_id = {aa: int(self.tokenizer.encode(aa, add_special_tokens=False)[0])
                         for aa in AA20}
        self._cache: dict[tuple[str, int], object] = {}

    def log_probs_at(self, seq: str, pos: int):
        key = (seq, pos)
        if key in self._cache:
            return self._cache[key]
        torch, F = _load_torch()
        ids = [self.cls_id] + [self.aa_to_id[aa] for aa in seq] + [self.eos_id]
        ids[pos] = self.mask_id
        t = torch.tensor([ids], dtype=torch.long, device=self.device)
        with torch.no_grad():
            logits = self.model(t).logits[0, pos]
        lp = F.log_softmax(logits.float(), dim=-1)
        self._cache[key] = lp
        return lp

    def joint_position(self, ref_seq: str, alt_seq: str, sub: dict) -> float:
        lp_ref = self.log_probs_at(ref_seq, sub["ref_pos"])
        lp_alt = self.log_probs_at(alt_seq, sub["mut_pos"])
        return float(lp_alt[self.aa_to_id[sub["mut"]]] - lp_ref[self.aa_to_id[sub["wt"]]])


def cmd_score(args) -> int:
    seqs = read_fasta(Path(args.fasta))
    jobs = pd.read_csv(args.jobs, dtype=str, keep_default_na=False)
    scorer = EsmcLogp(device=args.device)

    allele_rows, mut_rows = [], []
    for i, rec in enumerate(jobs.to_dict("records")):
        allele, ref = rec["allele"], rec["ref_allele"]
        ref_seq, alt_seq = seqs[ref], seqs[allele]
        subs = json.loads(rec["subs"]) if rec["subs"] else []
        total = 0.0
        for sub in subs:
            d = scorer.joint_position(ref_seq, alt_seq, sub)
            total += d
            mut_rows.append({
                "allele": allele, "ref_allele": ref,
                "ref_pos": sub["ref_pos"], "mut_pos": sub["mut_pos"],
                "wt": sub["wt"], "mut": sub["mut"], "dllr": d,
            })
        allele_rows.append({
            "allele": allele, "gene_family": rec["gene_family"],
            "wt_allele": rec["wt_allele"], "wt_rule": rec["wt_rule"],
            "wt_identity": rec["wt_identity"],
            "ref_allele": ref, "ref_rule": rec["ref_rule"],
            "ref_identity": rec["ref_identity"],
            "n_mut": int(rec["n_mut"]), "n_indel": int(rec["n_indel"]),
            "dllr": total, "model": "esmc-600m",
            "method": "joint_masked_marginal_multi_mutant",
        })
        if (i + 1) % 50 == 0 or i + 1 == len(jobs):
            print(f"[{i + 1}/{len(jobs)}] {allele} vs {ref}: n={len(subs)} "
                  f"dllr={total:.4f}", flush=True)

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    frame = pd.DataFrame(allele_rows)
    frame.to_csv(out, index=False)
    out.with_suffix(".sha256").write_text(f"{sha256_file(out)}  {out.name}\n")
    muts_path = out.with_name(out.stem + "_mutations.csv")
    pd.DataFrame(mut_rows).to_csv(muts_path, index=False)
    muts_path.with_suffix(".csv.sha256").write_text(
        f"{sha256_file(muts_path)}  {muts_path.name}\n")
    print(f"[done] {out} ({len(frame)} alleles), {muts_path} ({len(mut_rows)} mutations)")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    j = sub.add_parser("jobs", help="build per-allele reference jobs (CPU)")
    j.add_argument("--fasta", type=Path, default=DEFAULT_FASTA)
    j.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    j.add_argument("--out", type=Path, default=DEFAULT_OUT_DIR / "allele_dllr_jobs.csv")
    j.set_defaults(func=cmd_jobs)

    s = sub.add_parser("score", help="joint ΔLLR scoring (CUDA)")
    s.add_argument("--jobs", type=Path, default=DEFAULT_OUT_DIR / "allele_dllr_jobs.csv")
    s.add_argument("--fasta", type=Path, default=DEFAULT_FASTA)
    s.add_argument("--out", type=Path, default=DEFAULT_OUT_DIR / "allele_dllr_600m.csv")
    s.add_argument("--device", default="cuda")
    s.set_defaults(func=cmd_score)

    args = ap.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
