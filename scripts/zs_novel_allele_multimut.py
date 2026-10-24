#!/usr/bin/env python
"""Novel-allele triage demo: multi-mutant additive ΔLLR vs family reference (ESMC-600M).

Per mutation (pos, ref_aa -> alt_aa) on a reference background:
  dllr = log P(alt | masked pos) - logP(ref | masked pos)   (masked marginal, zs_01 logic)
Allele score = sum over substitutions (additive approximation; indels not scored).
One forward pass per unique masked position per reference sequence.

Input : --jobs JSON  [{"role","allele","family","ref","ref_seq","subs":[[pos,wt,mut],...]}]
Output: CSV rows    role,allele,family,ref,pos,wt,mut,dllr
        (+ per-allele sum printed as a second file --out-sum)

Runs on win4070 (conda env "amr": torch 2.14.1+cu126, esm 3.4.1, local HF cache).
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

AA20 = list("ACDEFGHIKLMNPQRSTVWY")
_TORCH: dict = {}


def _load_torch():
    if "torch" not in _TORCH:
        import torch
        import torch.nn.functional as F

        _TORCH["torch"] = torch
        _TORCH["F"] = F
    return _TORCH["torch"], _TORCH["F"]


class EsmcScorer:
    """Byte-for-byte same scoring math as zs_01_masked_marginal.EsmcScorer (cuda)."""

    def __init__(self, repo: str = "biohub/ESMC-600M", device: str = "cuda"):
        torch, _ = _load_torch()
        from esm.models.esmc import EsmcForMaskedLM, EsmcTokenizer

        self.tokenizer = EsmcTokenizer()
        self.model = EsmcForMaskedLM.from_pretrained(
            repo, device=device, dtype=torch.bfloat16, local_files_only=True
        ).eval()
        self.device = torch.device(device)
        self.mask_id = int(self.tokenizer.mask_token_id)
        self.cls_id = int(self.tokenizer.cls_token_id)
        self.eos_id = int(self.tokenizer.eos_token_id)
        self.aa_to_id = {}
        for aa in AA20:
            ids = self.tokenizer.encode(aa, add_special_tokens=False)
            self.aa_to_id[aa] = int(ids[0])

    def dllr_batch(self, wt: str, pairs: list[tuple[int, str, str]]) -> list[float]:
        """pairs: (pos_1based, wt_aa, mut_aa) -> dllr on the wt background."""
        torch, F = _load_torch()
        L = len(wt)
        base = [self.cls_id] + [self.aa_to_id[aa] for aa in wt] + [self.eos_id]
        lps: dict[int, object] = {}
        for pos in sorted({p for p, _, _ in pairs}):
            if pos < 1 or pos > L:
                raise ValueError(f"position {pos} out of range L={L}")
            ids = list(base)
            ids[pos] = self.mask_id
            t = torch.tensor([ids], dtype=torch.long, device=self.device)
            with torch.no_grad():
                logits = self.model(t).logits[0, pos]
            lps[pos] = F.log_softmax(logits.float(), dim=-1)
        out = []
        for pos, wt_aa, mut_aa in pairs:
            if wt[pos - 1] != wt_aa:
                raise ValueError(f"ref mismatch at {pos}: job={wt_aa} seq={wt[pos - 1]}")
            lp = lps[pos]
            out.append(float(lp[self.aa_to_id[mut_aa]] - lp[self.aa_to_id[wt_aa]]))
        return out


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", required=True)
    p.add_argument("--out", required=True, help="per-mutation scores csv")
    p.add_argument("--out-sum", required=True, help="per-allele sum dllr csv")
    p.add_argument("--device", default="cuda")
    args = p.parse_args()

    jobs = json.loads(Path(args.jobs).read_text())
    scorer = EsmcScorer(device=args.device)

    rows, sums = [], []
    for i, job in enumerate(jobs):
        subs = job["subs"]
        if not subs:
            sums.append(
                {
                    "role": job["role"],
                    "allele": job["allele"],
                    "family": job["family"],
                    "ref": job["ref"],
                    "n_subs": 0,
                    "sum_dllr": 0.0,
                }
            )
            continue
        pairs = [(int(pos), wt, mut) for pos, wt, mut in subs]
        dllrs = scorer.dllr_batch(job["ref_seq"], pairs)
        for (pos, wt, mut), d in zip(pairs, dllrs):
            rows.append(
                {
                    "role": job["role"],
                    "allele": job["allele"],
                    "family": job["family"],
                    "ref": job["ref"],
                    "pos": pos,
                    "wt": wt,
                    "mut": mut,
                    "dllr": d,
                }
            )
        sums.append(
            {
                "role": job["role"],
                "allele": job["allele"],
                "family": job["family"],
                "ref": job["ref"],
                "n_subs": len(pairs),
                "sum_dllr": float(sum(dllrs)),
            }
        )
        print(
            f"[{i + 1}/{len(jobs)}] {job['allele']} vs {job['ref']}: "
            f"n={len(pairs)} sum={sum(dllrs):.4f}",
            flush=True,
        )

    pd.DataFrame(rows).to_csv(args.out, index=False)
    pd.DataFrame(sums).to_csv(args.out_sum, index=False)
    print(f"[done] {args.out} ({len(rows)} rows), {args.out_sum} ({len(sums)} rows)")


if __name__ == "__main__":
    main()
