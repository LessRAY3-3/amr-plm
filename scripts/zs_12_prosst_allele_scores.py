#!/usr/bin/env python3
"""Research-D4 follow-up: ProSST-2048 allele scores for the zs_09 rescue arms.

This fills the arm zs_10 had to declare blocked: a structure-conditioned
substitution score over the 92 family-split needed alleles (SHV 55 / TEM 24 /
CTX-M 13), scored with the official ProSST-2048 chain from
``scripts/23_prosst_score.py`` and handed to ``scripts/zs_09_rescue_scheme_eval.py``
as ``indep_prosst2048`` (``--scheme indep``, the original leg) or
``joint_prosst2048`` (``--scheme joint``, added 2026-11-04).

Why 9 folds and not 92 for ``indep``: the arm follows the zs_08 ``indep``
scheme, and that scheme's forward pass is on the **jobs family-WT reference**
sequence — ``scheme_ref_choice(row, "indep")`` returns ``(kind="allele", ref_id=
jobs_ref_allele, rule="ref_pos")`` and the scorer only ever sees ``rseq``.
ProSST's structure tokens must match the scored sequence, so the structure the
chain needs is the structure of the reference protein. The 92 alleles share 9
distinct references (SHV-1, TEM-1, CTX-M-15, CTX-M-32, CTX-M-9, CTX-M,
CTX-M-200, CTX-M-1, CTX-M-40), so 9 folds cover the arm.

``joint`` mirrors the zs_06 D1 contract per substitution:
    ΔLLR = logP(mut | allele with mut_pos masked, allele SST)
         − logP(wt  | ref   with ref_pos  masked, ref   SST)
so it needs the per-allele structures on top of the 9 references: the fold
set is the union (92 alleles + 3 refs outside the needed set = 95 PDBs),
expected under ``--struct-dir`` (default
``results/zs_rescue_prosst/structures_joint``) with m3 MPS 10×50 fp32
sampling (canonical sampling档; the KPC-2 calibration fold of the same run
gives pLDDT 0.9702 vs the panel's 0.96948).

Chain (classes imported from scripts/23 so the wiring cannot drift):
  reference/allele PDB (scripts/zs_11_fold_prosst_structures.py)
    -> ProSSTQuantizer (GVP AE.pt + 2048.joblib)  -> structure tokens
    -> ProSSTScorer masked marginal on the scheme background
    -> allele score = Σ over that allele's job substitutions
       (alleles with no substitution score 0.0, the zs_06/zs_08/zs_10 rule)

Fail-closed gates:
  1. needed table: sha256 sidecar verifies, 92 rows, every status ok;
  2. every allele and every reference exists in the allele FASTA; every
     substitution satisfies ref_seq[ref_pos-1] == wt and
     allele_seq[mut_pos-1] == mut and wt != mut;
  3. every scored structure (references for ``indep``; the allele ∪ reference
     union for ``joint``) has an ``ok`` row in the fold ledger, its PDB exists,
     and the PDB bytes match the ledger sha256;
  4. the quantizer's own view of the structure (aa_seq read out of the PDB)
     must equal allele_seqs.fa[owner] residue for residue — a fold of a
     different sequence would otherwise silently renumber every position;
  5. token count == sequence length;
  6. the LM head tie must land on the pinned tied-head sha256
     (``EXPECTED_TIED_HEAD_SHA``, erratum ``prosst_untied_head_2026-11-02``);
  7. the output table covers all 92 alleles with finite scores.

Structure-token cache: <out-dir>/../sst_tokens[_joint]/<name>.json, keyed by
the quantized PDB's sha256 (a re-fold is a cache miss), same rule as scripts/23.

Outputs (scheme-tagged; under --out-dir, default results/zs_rescue_prosst/scores):
  allele_score_<scheme>_prosst2048.csv (+ .sha256)     zs_06 column contract
  <scheme>_prosst2048_mutations.csv    (+ .sha256)     per-substitution ΔLLR
  ../prosst_allele_scores[_<scheme>_prosst2048].provenance.json (+ .sha256)

Usage (repo root, m4; .venv-prosst pins the numpy the ProSST chain needs):
  .venv-prosst/bin/python scripts/zs_12_prosst_allele_scores.py --dry-run
  .venv-prosst/bin/python scripts/zs_12_prosst_allele_scores.py --device mps
  .venv-prosst/bin/python scripts/zs_12_prosst_allele_scores.py \
      --scheme joint --device mps --sampling-note "m3 MPS bf16 10x50 canonical"
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
import platform
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
PROSST_SCRIPT = REPO / "scripts" / "23_prosst_score.py"
DEFAULT_NEEDED = REPO / "results" / "zs_rescue" / "needed_alleles.csv"
DEFAULT_JOBS = REPO / "results" / "fusion_features" / "allele_dllr_jobs.csv"
DEFAULT_FASTA = REPO / "data" / "processed" / "allele_seqs.fa"
DEFAULT_STRUCT_DIR = REPO / "results" / "zs_rescue_prosst" / "structures"
DEFAULT_STRUCT_DIR_JOINT = REPO / "results" / "zs_rescue_prosst" / "structures_joint"
DEFAULT_OUT_DIR = REPO / "results" / "zs_rescue_prosst" / "scores"
MODEL_NAME = "prosst-2048"
METHODS = {
    "indep": "independent_marginal_family_wt_ref_prosst2048_structure_conditioned",
    # zs_06 D1 contract, structure-conditioned: mut on the masked allele
    # background, wt on the masked family-WT reference background.
    "joint": "joint_masked_marginal_multi_mutant_prosst2048_structure_conditioned",
}
SCHEMES = ("indep", "joint")
# Erratum prosst_untied_head_2026-11-02: the tied LM head (decoder <-
# word_embeddings) is a unique model definition — transformers 5.20 and 4.57
# converge on this sha. Scoring on any other head is fail-closed.
EXPECTED_TIED_HEAD_SHA = (
    "42146fdf979351985c7f111b6d546b871e46b2f783f91aac8f91c7e3c1482b72"
)
EXPECTED_N_ALLELES = 92
TABLE_COLUMNS = [
    "allele", "gene_family", "wt_allele", "jobs_ref_allele", "ref_allele",
    "pos_rule", "n_mut", "n_indel", "n_scored", "plddt_mean", "fold_loops",
    "fold_steps", "structure_sha256", "dllr", "model", "scheme", "method",
]
MUT_COLUMNS = [
    "allele", "gene_family", "ref_allele", "pos_rule", "ref_pos", "mut_pos",
    "wt", "mut", "ambler", "dllr", "plddt_at_pos", "model", "scheme",
]
# Ambler offsets pinned by zs_10 (derived fail-closed there from the SXXK/SDN/KTG
# motifs); used here only as an annotation column, never as a scoring input.
AMBLER_OFFSETS = {"TEM": 2, "SHV": 4, "CTX-M": -3}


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
    # accept both repo conventions: "name.sha256" (replace, zs_06/fusion) and
    # "name.csv.sha256" (append, zs_08/10/12 outputs); the hash always gates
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
        raise SystemExit(f"{path}: sha256 sidecar mismatch ({got[:12]} != {want[:12]})")


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    name = None
    parts: list[str] = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(parts)
                name = line[1:].split()[0]
                parts = []
            elif name is not None:
                parts.append(line.upper())
            else:
                raise SystemExit(f"{path}: sequence line before any header")
    if name is not None:
        seqs[name] = "".join(parts)
    return seqs


def write_json_atomic(path: Path, payload: dict) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2, default=str) + "\n")
    os.replace(tmp, path)


def load_prosst_module() -> object:
    """Import scripts/23 to reuse its ProSSTQuantizer / ProSSTScorer verbatim."""
    if PROSST_SCRIPT.is_file():
        path = PROSST_SCRIPT
    else:
        alt = Path(__file__).resolve().parent / "23_prosst_score.py"
        if not alt.is_file():
            raise SystemExit(f"cannot find scripts/23_prosst_score.py (tried {path}, {alt})")
        path = alt
    spec = importlib.util.spec_from_file_location("amr_23_prosst", path)
    if spec is None or spec.loader is None:
        raise SystemExit(f"cannot import {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules["amr_23_prosst"] = module
    spec.loader.exec_module(module)
    for attr in ("ProSSTQuantizer", "ProSSTScorer", "PROSST_CODE_ROOT", "MODEL_ID"):
        if not hasattr(module, attr):
            raise SystemExit(f"{path} lost its {attr} wiring")
    return module


def load_folds(struct_dir: Path) -> dict[str, dict]:
    ledger = struct_dir / "summary.csv"
    if not ledger.is_file():
        raise SystemExit(f"{ledger}: missing — run scripts/zs_11_fold_prosst_structures.py first")
    check_sidecar(ledger)
    frame = pd.read_csv(ledger, dtype=str, keep_default_na=False)
    folds = {}
    for rec in frame.to_dict("records"):
        if str(rec.get("status", "")).lower() != "ok":
            continue
        pdb = struct_dir / f"{rec['variant']}.pdb"
        if not pdb.is_file():
            raise SystemExit(f"{rec['variant']}: ledger ok but {pdb} missing")
        digest = sha256_file(pdb)
        if digest != str(rec.get("pdb_sha256", "")):
            raise SystemExit(
                f"{rec['variant']}: {pdb} sha256 {digest[:12]} != ledger "
                f"{str(rec['pdb_sha256'])[:12]} (PDB changed under the ledger)")
        folds[rec["variant"]] = {**rec, "pdb": str(pdb), "pdb_sha256": digest}
    return folds


def structure_tokens(ps: object, ref: str, ref_seq: str, fold: dict,
                     cache_dir: Path, force: bool) -> tuple[list[int], dict]:
    """SST tokens for one reference structure, cached by PDB sha256."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    entry = cache_dir / f"{ref}.json"
    if entry.is_file() and not force:
        payload = json.loads(entry.read_text())
        if payload.get("pdb_sha256") == fold["pdb_sha256"] and payload.get("aa_seq") == ref_seq:
            tokens = [int(x) for x in payload["tokens"]]
            if len(tokens) != len(ref_seq):
                raise SystemExit(f"{ref}: cached tokens {len(tokens)} != {len(ref_seq)}")
            return tokens, {"cache": "hit", "n_tokens": len(tokens)}
    quantizer = ps.ProSSTQuantizer(code_root=ps.PROSST_CODE_ROOT, device="cpu")
    aa_seq, tokens = quantizer.quantize(Path(fold["pdb"]))
    if len(tokens) != len(aa_seq):
        raise SystemExit(f"{ref}: quantizer returned {len(tokens)} tokens for {len(aa_seq)} aa")
    if aa_seq != ref_seq:
        first_diff = next((i for i, (x, y) in enumerate(zip(aa_seq, ref_seq)) if x != y), None)
        raise SystemExit(
            f"{ref}: structure sequence != allele_seqs.fa[{ref}] "
            f"(pdb {len(aa_seq)} aa vs fasta {len(ref_seq)} aa; "
            f"first mismatch at index {first_diff}) — refusing to score positions "
            "numbered on a different chain")
    write_json_atomic(entry, {
        "reference": ref, "pdb": fold["pdb"], "pdb_sha256": fold["pdb_sha256"],
        "aa_seq": aa_seq, "tokens": tokens,
        "quantizer": "GVP AE.pt + 2048.joblib (scripts/23 ProSSTQuantizer)",
        "fold": {k: fold.get(k) for k in ("num_loops", "num_sampling_steps", "device",
                                           "precision", "plddt_mean", "fold_s")},
        "written_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    })
    return [int(x) for x in tokens], {"cache": "miss_quantized", "n_tokens": len(tokens)}


def tie_lm_head(scorer: object) -> dict:
    """Point the MLM decoder at the checkpoint's input embeddings. Fail-closed.

    AI4Protein/ProSST-2048 ships 275 tensors but NOT ``cls.predictions.decoder
    .weight``, and its config carries no ``tie_word_embeddings`` flag, so
    ``from_pretrained`` leaves that head randomly initialised on every load
    (``initializer_range`` normal). The vendor modelling code says the head is
    tied ("The output weights are the same as the input embeddings") and lists
    it in ``_tied_weights_keys``, so an untied load makes every masked-LM
    log-prob a draw from a random matrix: two loads of the same weights moved a
    single logP by 1.39 nat, and two zs_12 runs over identical structure-token
    caches disagreed on ΔLLR by up to 2.21. Tying restores bit-reproducibility.

    Script 23's own ``ProSSTScorer`` does not tie, so anything scored through it
    inherits the defect; this fixes the arm locally without touching 23.
    """
    import torch

    params = dict(scorer.model.named_parameters())
    dec_key = next((k for k in params if k.endswith("cls.predictions.decoder.weight")), None)
    emb_key = next((k for k in params if k.endswith("word_embeddings.weight")), None)
    if dec_key is None or emb_key is None:
        raise SystemExit(
            f"cannot locate MLM head / input embeddings for tying "
            f"(decoder={dec_key}, embeddings={emb_key})")
    dec, emb = params[dec_key], params[emb_key]
    if tuple(dec.shape) != tuple(emb.shape):
        raise SystemExit(
            f"cannot tie MLM head: decoder {tuple(dec.shape)} != "
            f"word_embeddings {tuple(emb.shape)}")
    with torch.no_grad():
        dec.copy_(emb.detach().to(device=dec.device, dtype=dec.dtype))
    live = dict(scorer.model.named_parameters())[dec_key]
    if not torch.equal(live, emb):
        raise SystemExit("LM head tie was requested but the decoder is not the "
                         "input embeddings — refusing to score an untied head")
    digest = hashlib.sha256(live.detach().float().cpu().numpy().tobytes()).hexdigest()
    return {"status": "tied", "decoder_key": dec_key, "embeddings_key": emb_key,
            "decoder_shape": list(live.shape), "weight_sha256": digest,
            "reason": "checkpoint omits cls.predictions.decoder.weight and config "
                      "sets no tie_word_embeddings, so from_pretrained initialises "
                      "it randomly; vendor code intends it tied to word_embeddings"}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    ap.add_argument("--needed", type=Path, default=DEFAULT_NEEDED)
    ap.add_argument("--jobs", type=Path, default=DEFAULT_JOBS)
    ap.add_argument("--fasta", type=Path, default=DEFAULT_FASTA)
    ap.add_argument("--scheme", choices=SCHEMES, default="indep",
                    help="indep = score on the family-WT reference background "
                         "(9 folds); joint = zs_06 D1 contract, mut on the "
                         "masked allele + wt on the masked reference "
                         "(95 folds = 92 alleles ∪ 9 refs)")
    ap.add_argument("--struct-dir", type=Path, default=None,
                    help="fold ledger dir; default per scheme "
                         "(indep: results/zs_rescue_prosst/structures, "
                         "joint: results/zs_rescue_prosst/structures_joint92)")
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--device", default="mps", help="mps | cpu")
    ap.add_argument("--dtype", default="float32")
    ap.add_argument("--limit", type=int, default=None, help="first N alleles (smoke)")
    ap.add_argument("--force", action="store_true", help="re-quantize, ignore token cache")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--sampling-note", default="",
                    help="provenance note on the fold sampling (e.g. calibration result)")
    args = ap.parse_args(argv)
    scheme = args.scheme
    entry = f"{scheme}_prosst2048"
    method = METHODS[scheme]
    struct_dir = args.struct_dir if args.struct_dir is not None else (
        DEFAULT_STRUCT_DIR if scheme == "indep" else DEFAULT_STRUCT_DIR_JOINT
    )

    # ---- gate 1: needed table ----------------------------------------------
    for path in (args.needed, args.jobs, args.fasta):
        if not path.is_file():
            raise SystemExit(f"input missing: {path}")
    check_sidecar(args.needed)
    needed = pd.read_csv(args.needed, dtype=str, keep_default_na=False)
    if len(needed) != EXPECTED_N_ALLELES:
        raise SystemExit(f"{args.needed}: {len(needed)} rows, expected {EXPECTED_N_ALLELES}")
    if set(needed.status.str.lower()) != {"ok"}:
        raise SystemExit(f"{args.needed}: rows with status != ok: "
                         f"{sorted(set(needed.status))}")
    alleles = list(needed.allele)
    if len(set(alleles)) != len(alleles):
        raise SystemExit(f"{args.needed}: duplicate allele names")

    jobs = pd.read_csv(args.jobs, dtype=str, keep_default_na=False).set_index("allele")
    missing = [a for a in alleles if a not in jobs.index]
    if missing:
        raise SystemExit(f"jobs table lacks needed alleles: {missing[:5]}")

    # ---- gate 2: sequences + substitutions ----------------------------------
    seqs = read_fasta(args.fasta)
    for name in set(alleles) | {str(jobs.loc[a, "ref_allele"]) for a in alleles}:
        if name not in seqs:
            raise SystemExit(f"allele absent from {args.fasta}: {name}")
    plans = []
    for allele in alleles:
        row = jobs.loc[allele]
        ref = str(row["ref_allele"])
        subs = json.loads(row["subs"]) if row["subs"] else []
        ref_seq, alt_seq = seqs[ref], seqs[allele]
        for sub in subs:
            if ref_seq[sub["ref_pos"] - 1] != sub["wt"]:
                raise SystemExit(f"{allele}: ref residue != wt at {sub['ref_pos']}")
            if alt_seq[sub["mut_pos"] - 1] != sub["mut"]:
                raise SystemExit(f"{allele}: allele residue != mut at {sub['mut_pos']}")
            if sub["wt"] == sub["mut"]:
                raise SystemExit(f"{allele}: synonymous substitution at {sub['ref_pos']}")
        fam = str(row["gene_family"])
        plans.append({
            "allele": allele, "gene_family": fam,
            "wt_allele": str(row["wt_allele"]), "jobs_ref_allele": ref,
            "ref_allele": ref, "pos_rule": "ref_pos", "n_mut": int(row["n_mut"]),
            "n_indel": int(row["n_indel"]), "n_scored": len(subs),
            "pairs": [(int(s["ref_pos"]), int(s["mut_pos"]), s["wt"], s["mut"]) for s in subs],
            "ambler": [int(s["ref_pos"]) + AMBLER_OFFSETS.get(fam, 0) for s in subs],
        })
    if args.limit:
        plans = plans[: args.limit]
    refs = sorted({p["ref_allele"] for p in plans})
    if scheme == "indep":
        # the indep forward only ever sees the family-WT reference sequence
        fold_keys = refs
    else:
        # joint needs the allele background (mut term) AND the reference
        # background (wt term) — the union of both
        fold_keys = sorted({p["allele"] for p in plans} | set(refs))

    # ---- gate 3: folds ------------------------------------------------------
    folds = load_folds(struct_dir)
    no_fold = [r for r in fold_keys if r not in folds]
    if no_fold:
        raise SystemExit(f"structures without an ok fold in {struct_dir}: {no_fold}")
    print(f"[zs_12] scheme={scheme} alleles={len(plans)} fold_keys={len(fold_keys)} "
          f"refs={len(refs)} "
          f"sampling={sorted({(folds[r]['num_loops'], folds[r]['num_sampling_steps']) for r in fold_keys})} "
          f"device={args.device}", flush=True)

    out_dir = args.out_dir
    cache_dir = out_dir.parent / ("sst_tokens" if scheme == "indep" else "sst_tokens_joint")
    if args.dry_run:
        for key in fold_keys:
            print(f"[dry-run] would quantize {key} ({Path(folds[key]['pdb']).name}, "
                  f"{len(seqs[key])} aa) and score on the {scheme} background", flush=True)
        print(f"[dry-run] {len(plans)} alleles, "
              f"{sum(len(p['pairs']) for p in plans)} substitutions", flush=True)
        return 0
    out_dir.mkdir(parents=True, exist_ok=True)

    # ---- quantize + score ---------------------------------------------------
    ps = load_prosst_module()
    t0 = time.perf_counter()
    tokens_by_ref: dict[str, list[int]] = {}
    token_report: dict[str, dict] = {}
    for ref in fold_keys:
        tokens, info = structure_tokens(ps, ref, seqs[ref], folds[ref], cache_dir, args.force)
        tokens_by_ref[ref] = tokens
        token_report[ref] = {**info, "n_residues": len(seqs[ref]),
                            "plddt_mean": float(folds[ref]["plddt_mean"]),
                            "pdb_sha256": folds[ref]["pdb_sha256"],
                            "fold_s": folds[ref].get("fold_s"),
                            "num_loops": folds[ref].get("num_loops"),
                            "num_sampling_steps": folds[ref].get("num_sampling_steps"),
                            "fold_device": folds[ref].get("device"),
                            "fold_precision": folds[ref].get("precision")}
        print(f"[zs_12] quantize {ref}: {info['cache']} n_tokens={info['n_tokens']} "
              f"({time.perf_counter() - t0:.1f}s)", flush=True)
    quantize_s = time.perf_counter() - t0

    t1 = time.perf_counter()
    scorer = ps.ProSSTScorer(model_id=ps.MODEL_ID, device=args.device, dtype=args.dtype)
    head_report = tie_lm_head(scorer)
    # gate 6: the tied head is a unique model definition (erratum 2026-11-02);
    # any other digest means the copy did not land on THIS checkpoint's
    # word_embeddings — scoring would be irreproducible, so refuse.
    if head_report.get("weight_sha256") != EXPECTED_TIED_HEAD_SHA:
        raise SystemExit(
            f"tied LM head sha256 {head_report.get('weight_sha256')} != "
            f"expected {EXPECTED_TIED_HEAD_SHA} — fail closed, refusing to score")
    print(f"[zs_12] lm_head {head_report['status']}: "
          f"decoder<-word_embeddings ({head_report.get('weight_sha256', '')[:12]}) "
          f"== expected tied-head sha", flush=True)

    # One masked forward per (scored sequence, position). indep: only reference
    # backgrounds (wt term would be the same table); joint: the wt term on the
    # reference at ref_pos AND the mut term on the allele at mut_pos, per zs_06.
    logp_cache: dict[tuple[str, int], object] = {}

    def _forward(owner: str, positions: list[int]) -> None:
        batch: dict[int, object] = {}
        positions = sorted(positions)
        chunk = positions[:64]
        rest = positions[64:]
        while chunk:
            batch.update(scorer.log_probs_at_masked_positions(
                seqs[owner], chunk, tokens_by_ref[owner]))
            chunk = rest[:64]
            rest = rest[64:]
        for pos in positions:
            logp_cache[(owner, pos)] = batch[pos]

    need: dict[str, set[int]] = {}
    if scheme == "indep":
        # single reference background, positions in ref coordinates
        for p in plans:
            positions = {pos for pos, _, _, _ in p["pairs"]}
            if positions:
                need.setdefault(p["ref_allele"], set()).update(positions)
    else:
        # wt term on the reference at ref_pos + mut term on the allele at
        # mut_pos (zs_06); a name that is both allele and reference merges
        # into one forward namespace (same sequence, same structure)
        for p in plans:
            wt_pos = {pos for pos, _, _, _ in p["pairs"]}
            mut_pos = {mpos for _, mpos, _, _ in p["pairs"]}
            if wt_pos:
                need.setdefault(p["ref_allele"], set()).update(wt_pos)
            if mut_pos:
                need.setdefault(p["allele"], set()).update(mut_pos)
    for owner, positions in sorted(need.items()):
        todo_pos = [q for q in sorted(positions) if (owner, q) not in logp_cache]
        if todo_pos:
            _forward(owner, todo_pos)
    score_s = time.perf_counter() - t1

    aa_to_id = scorer.aa_to_id
    table_rows: list[dict] = []
    mut_rows: list[dict] = []
    for plan in plans:
        ref, allele = plan["ref_allele"], plan["allele"]
        # per-row structure attribution: indep scores on the reference,
        # joint's scored background (mut term) is the allele itself
        bg = ref if scheme == "indep" else allele
        total = 0.0
        for (ref_pos, mut_pos, wt, mut), ambler in zip(plan["pairs"], plan["ambler"]):
            if scheme == "indep":
                lp = logp_cache[(ref, ref_pos)]
                d = float(lp[aa_to_id[mut]] - lp[aa_to_id[wt]])
                pos_for_plddt = ref_pos
            else:
                d = float(
                    logp_cache[(allele, mut_pos)][aa_to_id[mut]]
                    - logp_cache[(ref, ref_pos)][aa_to_id[wt]]
                )
                pos_for_plddt = mut_pos
            if not (d == d and abs(d) != float("inf")):
                raise SystemExit(f"{plan['allele']}: non-finite ΔLLR at {ref}:{ref_pos}")
            total += d
            mut_rows.append({
                "allele": allele, "gene_family": plan["gene_family"],
                "ref_allele": ref, "pos_rule": "ref_pos", "ref_pos": ref_pos,
                "mut_pos": mut_pos, "wt": wt, "mut": mut, "ambler": ambler,
                "dllr": round(d, 6),
                "plddt_at_pos": plddt_at(Path(folds[bg]["pdb"]), pos_for_plddt),
                "model": MODEL_NAME, "scheme": scheme,
            })
        if not (total == total and abs(total) != float("inf")):
            raise SystemExit(f"{plan['allele']}: non-finite allele dllr")
        table_rows.append({**{k: plan[k] for k in TABLE_COLUMNS if k in plan},
                           "pos_rule": "ref_pos" if scheme == "indep" else "mut_pos",
                           "plddt_mean": round(float(folds[bg]["plddt_mean"]), 6),
                           "fold_loops": folds[bg].get("num_loops"),
                           "fold_steps": folds[bg].get("num_sampling_steps"),
                           "structure_sha256": folds[bg]["pdb_sha256"],
                           "dllr": round(total, 6), "model": MODEL_NAME,
                           "scheme": scheme, "method": method})

    if len(table_rows) != len(plans):
        raise SystemExit(f"table rows {len(table_rows)} != alleles {len(plans)}")
    table = pd.DataFrame(table_rows, columns=TABLE_COLUMNS)
    if not args.limit and set(table.allele) != set(alleles):
        raise SystemExit("output allele set != needed allele set")
    if not table.dllr.map(lambda x: x == x and abs(x) != float("inf")).all():
        raise SystemExit("non-finite dllr in table")

    table_path = out_dir / f"allele_score_{entry}.csv"
    mut_path = out_dir / f"{entry}_mutations.csv"
    if table_path.exists():
        raise SystemExit(f"refusing to overwrite existing artifact: {table_path}")

    def write_csv(path: Path, frame: pd.DataFrame) -> str:
        tmp = path.with_suffix(".csv.tmp")
        frame.to_csv(tmp, index=False)
        os.replace(tmp, path)
        return write_sidecar(path)

    table_sha = write_csv(table_path, table)
    mut_sha = write_csv(mut_path, pd.DataFrame(mut_rows, columns=MUT_COLUMNS))

    import torch

    provenance = {
        "entry": entry, "scheme": scheme, "model": MODEL_NAME, "method": method,
        "produced_utc": datetime.now(timezone.utc).isoformat(),
        "machine": {"host": platform.node(), "system": platform.system(),
                    "machine": platform.machine(), "python": platform.python_version(),
                    "torch": torch.__version__, "device": args.device, "dtype": args.dtype},
        "script": {"path": str(Path(__file__).resolve()),
                   "sha256": sha256_file(Path(__file__).resolve()),
                   "reused_chain": {"path": str(PROSST_SCRIPT),
                                    "sha256": sha256_file(PROSST_SCRIPT)}},
        "inputs": {
            "needed": {"path": str(args.needed), "sha256": sha256_file(args.needed),
                       "n_alleles": int(len(needed))},
            "jobs": {"path": str(args.jobs), "sha256": sha256_file(args.jobs)},
            "fasta": {"path": str(args.fasta), "sha256": sha256_file(args.fasta)},
            "struct_dir": str(struct_dir),
            "fold_ledger": {"path": str(struct_dir / "summary.csv"),
                            "sha256": sha256_file(struct_dir / "summary.csv")},
            "model_id": ps.MODEL_ID,
            "prosst_snapshot": str(psf_snapshot(ps)),
        },
        "lm_head": head_report,
        "expected_tied_head_sha256": EXPECTED_TIED_HEAD_SHA,
        ("references" if scheme == "indep" else "structures"): token_report,
        "counts": {
            "n_alleles": int(len(table)), "n_refs": len(refs),
            "n_fold_keys": len(fold_keys),
            "n_mutations": int(len(mut_rows)),
            "n_zero_substitution_alleles": int((table.n_scored == 0).sum()),
            "distinct_dllr": int(table.dllr.nunique()),
            "dllr_min": float(table.dllr.min()), "dllr_max": float(table.dllr.max()),
            "masked_forwards": len(logp_cache),
        },
        "hashes": {"table_sha256": table_sha, "mutations_sha256": mut_sha},
        "timing": {"quantize_s": round(quantize_s, 1), "score_s": round(score_s, 1),
                   "scorer_load_s": round(scorer.load_s, 1)},
        "sampling_note": args.sampling_note,
        "contract": {
            "columns": TABLE_COLUMNS,
            "dllr_definition": (
                "Σ over job substitutions of logP(mut | reference with "
                "ref_pos masked, structure tokens) − logP(wt | same); "
                "scored on the family-WT reference background (zs_08 indep)"
                if scheme == "indep" else
                "Σ over job substitutions of logP(mut | allele with mut_pos masked, "
                "allele structure tokens) − logP(wt | reference with ref_pos masked, "
                "reference structure tokens) — zs_06 joint contract, both terms "
                "structure-conditioned"),
            "zero_substitution_alleles": "dllr = 0.0",
            "structure_scope": (
                "reference structures only — the indep scheme never "
                "forwards an allele sequence, so per-allele folds would "
                "belong to a joint-scheme variant of this arm"
                if scheme == "indep" else
                "per-allele structures (mut term) + reference structures "
                "(wt term), all from --struct-dir"),
            "token_cache": str(cache_dir),
            "sidecar_format": "sha256sum text (digest␣␣filename)",
        },
    }
    prov_path = out_dir.parent / (
        "prosst_allele_scores.provenance.json" if scheme == "indep"
        else f"prosst_allele_scores_{entry}.provenance.json")
    write_json_atomic(prov_path, provenance)
    write_sidecar(prov_path)
    print(f"[zs_12] wrote {table_path} n={len(table)} distinct_dllr="
          f"{provenance['counts']['distinct_dllr']} "
          f"zero_sub={provenance['counts']['n_zero_substitution_alleles']} "
          f"masked_forwards={provenance['counts']['masked_forwards']}", flush=True)
    print(f"[zs_12] provenance {prov_path}", flush=True)
    return 0


def psf_snapshot(ps: object) -> Path | None:
    """HF snapshot dir of the ProSST-2048 weights, for provenance."""
    try:
        from huggingface_hub import snapshot_download

        return Path(snapshot_download(ps.MODEL_ID, local_files_only=True))
    except Exception:  # noqa: BLE001 - provenance detail only
        return None


_PDDT_CACHE: dict[str, list[float]] = {}


def plddt_at(pdb: Path, pos_1based: int) -> str:
    """Per-residue pLDDT from the B-factor column (annotation only)."""
    key = str(pdb)
    if key not in _PDDT_CACHE:
        values: dict[int, float] = {}
        try:
            for line in pdb.read_text().splitlines():
                # PDB atom name is columns 13-16, right-justified: " CA " for CA.
                if line.startswith("ATOM") and line[12:16].strip() == "CA":
                    resid = int(line[22:26])
                    values.setdefault(resid, float(line[60:66]))
        except Exception:  # noqa: BLE001 - annotation column, never a gate
            _PDDT_CACHE[key] = []
            return ""
        if not values:  # no CA rows parsed: annotation only, do not crash the run
            _PDDT_CACHE[key] = []
            return ""
        _PDDT_CACHE[key] = [values.get(i, float("nan")) for i in range(1, max(values) + 1)]
    series = _PDDT_CACHE[key]
    if not series or pos_1based > len(series):
        return ""
    value = series[pos_1based - 1]
    return "" if value != value else round(float(value) / 100.0, 4)


if __name__ == "__main__":
    raise SystemExit(main())
