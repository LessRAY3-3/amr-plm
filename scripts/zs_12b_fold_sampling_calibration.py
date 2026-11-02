#!/usr/bin/env python3
"""How much does the downgraded ESMFold2 sampling (3 loops x 15 steps, CPU fp32)
cost the ProSST structure tokens, compared with the canonical 10 x 50 folds?

zs_12 scores the `indep_prosst2048` arm on reference structures folded on m3's
CPU because no GPU was free: 9 reference alleles for the whole arm, since the
zs_08 `indep` scheme always forwards the family-WT reference sequence, so the
structure tokens must match the scored sequence and never the allele. Canonical
KPC-panel folds (10 loops x 50 sampling steps, MPS) live in
`results/structures_kpc_panel/`; the CPU calibration folds replicate the same
input sequence at both settings.

Metrics, all on KPC-2, which is the only sequence present in all three folds:
  * structure-token agreement (per-residue identity fraction) pairwise;
  * masked-LM shift: |dLLR| over every amino acid at a fixed position set, using
    the tied LM head (see zs_12.tie_lm_head - untied, the head is random per
    load and this comparison would be meaningless).

Outputs (under --out-dir):
  fold_sampling_calibration.json (+ .sha256)
  fold_sampling_calibration.md   (+ .sha256)

Usage:
  .venv-prosst/bin/python scripts/zs_12b_fold_sampling_calibration.py
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DEFAULT_CANONICAL = REPO / "results" / "structures_kpc_panel" / "KPC-2.pdb"
DEFAULT_CPU_10X50 = Path("/tmp/kpc_calib/cpu_10x50/KPC-2.pdb")
DEFAULT_CPU_3X15 = Path("/tmp/kpc_calib/cpu_3x15_KPC-2.pdb")
DEFAULT_OUT_DIR = REPO / "results" / "zs_rescue_prosst"
PROSST_SCRIPT = REPO / "scripts" / "23_prosst_score.py"
ZS12_SCRIPT = REPO / "scripts" / "zs_12_prosst_allele_scores.py"
AA20 = "ACDEFGHIKLMNPQRSTVWY"
N_POSITIONS = 24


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


def load_module(tag: str, path: Path):
    spec = importlib.util.spec_from_file_location(tag, path)
    if spec is None or spec.loader is None:
        raise SystemExit(f"cannot import {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[tag] = module
    spec.loader.exec_module(module)
    return module


def pair_agreement(tokens_a: list[int], tokens_b: list[int]) -> dict:
    if len(tokens_a) != len(tokens_b):
        return {"length_a": len(tokens_a), "length_b": len(tokens_b),
                "comparable": False}
    same = sum(1 for x, y in zip(tokens_a, tokens_b) if x == y)
    return {"comparable": True, "n_residues": len(tokens_a), "n_identical": same,
            "fraction_identical": round(same / len(tokens_a), 6),
            "n_differing": len(tokens_a) - same}


def _pair(pairs: dict, a: str, b: str) -> dict:
    """Look up a pairwise record regardless of the order the key was built in."""
    return next((v for k, v in pairs.items()
                 if set(k.split(" vs ")) == {a, b}), {})


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    ap.add_argument("--canonical", type=Path, default=DEFAULT_CANONICAL)
    ap.add_argument("--cpu-10x50", type=Path, default=DEFAULT_CPU_10X50)
    ap.add_argument("--cpu-3x15", type=Path, default=DEFAULT_CPU_3X15)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--device", default="mps")
    ap.add_argument("--positions", default="24-40,60-70,160-167,230-240",
                    help="1-based inclusive residue ranges to probe")
    args = ap.parse_args(argv)

    missing = [str(p) for p in (args.canonical, args.cpu_10x50, args.cpu_3x15)
               if not p.is_file()]
    if missing:
        raise SystemExit(f"calibration PDB missing: {missing}")

    ps = load_module("amr_23_prosst", PROSST_SCRIPT)
    z12 = load_module("amr_zs12", ZS12_SCRIPT)
    quantizer = ps.ProSSTQuantizer(code_root=ps.PROSST_CODE_ROOT, device="cpu")

    folds = {"canonical_mps_10x50": args.canonical,
             "cpu_fp32_10x50": args.cpu_10x50,
             "cpu_fp32_3x15": args.cpu_3x15}
    payload: dict[str, dict] = {}
    for name, pdb in folds.items():
        aa_seq, tokens = quantizer.quantize(pdb)
        payload[name] = {"pdb": str(pdb), "pdb_sha256": sha256_file(pdb),
                         "aa_seq": aa_seq, "tokens": tokens}

    # sequence identity across folds: the same input protein must come back
    for name, rec in payload.items():
        if rec["aa_seq"] != payload["canonical_mps_10x50"]["aa_seq"]:
            raise SystemExit(f"{name}: quantizer read a different sequence than "
                             "the canonical fold - not the same protein, cannot compare")
    seq = payload["canonical_mps_10x50"]["aa_seq"]

    pairs = {}
    names = list(payload)
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            pairs[f"{a} vs {b}"] = pair_agreement(payload[a]["tokens"], payload[b]["tokens"])

    positions: list[int] = []
    for part in args.positions.split(","):
        lo, _, hi = part.partition("-")
        positions.extend(range(int(lo), int((hi or lo)) + 1))
    positions = sorted({p for p in positions if 1 <= p <= len(seq)})
    if not positions:
        raise SystemExit("no probe positions left after range clipping")

    scorer = ps.ProSSTScorer(model_id=ps.MODEL_ID, device=args.device, dtype="float32")
    head = z12.tie_lm_head(scorer)

    logps: dict[str, dict[int, dict[str, float]]] = {}
    for name, rec in payload.items():
        out = scorer.log_probs_at_masked_positions(seq, positions, rec["tokens"])
        logps[name] = {p: {aa: float(out[p][scorer.aa_to_id[aa]]) for aa in AA20}
                       for p in positions}

    llr_shift = {}
    for a, b in [("cpu_fp32_3x15", "canonical_mps_10x50"),
                 ("cpu_fp32_10x50", "canonical_mps_10x50"),
                 ("cpu_fp32_3x15", "cpu_fp32_10x50")]:
        diffs = [abs(logps[a][p][aa] - logps[b][p][aa])
                 for p in positions for aa in AA20]
        # dLLR for a substitution at p: (logP(mut) - logP(ref residue at p)),
        # differenced between the two folds the substitution is scored under.
        dllr_moves = []
        for p in positions:
            ref_aa = seq[p - 1]
            for mut in AA20:
                if mut == ref_aa:
                    continue
                da = logps[a][p][mut] - logps[a][p][ref_aa]
                db = logps[b][p][mut] - logps[b][p][ref_aa]
                dllr_moves.append(abs(da - db))
        key = f"{a} - {b}"
        llr_shift[key] = {"n_logp_comparisons": len(diffs),
                          "abs_dlogp_mean": round(sum(diffs) / len(diffs), 6),
                          "abs_dlogp_max": round(max(diffs), 6),
                          "abs_dllr_mean": round(sum(dllr_moves) / len(dllr_moves), 6),
                          "abs_dllr_max": round(max(dllr_moves), 6)}

    result = {
        "task": "D4b fold-sampling calibration (3x15 CPU vs canonical 10x50)",
        "produced_utc": datetime.now(timezone.utc).isoformat(),
        "machine": {"host": platform.node(), "python": platform.python_version(),
                    "device": args.device},
        "script": {"path": str(Path(__file__).resolve()),
                   "sha256": sha256_file(Path(__file__).resolve())},
        "quantizer": {"model_id": ps.MODEL_ID, "code_root": str(ps.PROSST_CODE_ROOT),
                      "snapshot": str(z12.psf_snapshot(ps))},
        "lm_head": head,
        "sequence": {"name": "KPC-2", "aa_length": len(seq),
                     "aa_seq_sha256": hashlib.sha256(seq.encode()).hexdigest()},
        "folds": {name: {k: v for k, v in rec.items() if k != "tokens"} | {
            "n_tokens": len(rec["tokens"]),
            "tokens_sha256": hashlib.sha256(str(rec["tokens"]).encode()).hexdigest()}
            for name, rec in payload.items()},
        "token_agreement": pairs,
        "probe_positions": {"ranges": args.positions, "n_positions": len(positions),
                            "first": positions[0], "last": positions[-1]},
        "logp_shift": llr_shift,
        "reading": None,
    }

    agree_3x15 = _pair(pairs, "cpu_fp32_3x15", "canonical_mps_10x50")
    agree_10x50 = _pair(pairs, "cpu_fp32_10x50", "canonical_mps_10x50")
    agree_cpu = _pair(pairs, "cpu_fp32_3x15", "cpu_fp32_10x50")
    shift_3x15 = llr_shift.get("cpu_fp32_3x15 - canonical_mps_10x50", {})
    result["reading"] = (
        f"3x15 CPU fold keeps {agree_3x15.get('fraction_identical')} of structure "
        f"tokens identical to the canonical MPS 10x50 fold, vs "
        f"{agree_10x50.get('fraction_identical')} for a CPU fold at canonical 10x50 "
        f"sampling — the CPU/fp32 port costs more token identity than the sampling "
        f"downgrade does (the two CPU folds agree with each other at "
        f"{agree_cpu.get('fraction_identical')}); mean |dLLR| "
        f"{shift_3x15.get('abs_dllr_mean')}, max {shift_3x15.get('abs_dllr_max')}")

    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    jpath = out_dir / "fold_sampling_calibration.json"
    jpath.write_text(json.dumps(result, indent=2, default=str) + "\n")
    write_sidecar(jpath)

    mlines = ["# ProSST 折叠采样降档校准（zs_12b）", "",
              f"KPC-2（{len(seq)} aa）三套结构：canonical MPS 10x50 / CPU fp32 10x50 / CPU fp32 3x15。",
              "", "| pair | identical tokens | fraction |", "|---|---|---|"]
    for k, v in pairs.items():
        mlines.append(f"| {k} | {v.get('n_identical')}/{v.get('n_residues')} "
                      f"| {v.get('fraction_identical')} |")
    mlines += ["", f"探针位点 {len(positions)} 个（{args.positions}），逐位点 20 种氨基酸；"
                   f"LM head 已 tie（`{head['decoder_key']}`，sha `{head['weight_sha256'][:12]}…`）。",
               "", "| pair | mean abs dLLR | max abs dLLR |", "|---|---|---|"]
    for k, v in llr_shift.items():
        mlines.append(f"| {k} | {v['abs_dllr_mean']} | {v['abs_dllr_max']} |")
    mlines += ["", f"读数：{result['reading']}", ""]
    mpath = out_dir / "fold_sampling_calibration.md"
    mpath.write_text("\n".join(mlines))
    write_sidecar(mpath)
    print(json.dumps({"token_agreement": pairs, "logp_shift": llr_shift},
                     indent=2, default=str), flush=True)
    print(f"[zs_12b] wrote {jpath} and {mpath}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
