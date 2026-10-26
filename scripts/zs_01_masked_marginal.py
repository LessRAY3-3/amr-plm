#!/usr/bin/env python
"""Stage 5 zero-shot calibration: masked-marginal ΔLLR scoring (v4).

Models: ESMC-600M / ESMC-6B (bf16 MPS, ~/esm) and ESM2-650M (transformers, mask=32).
Tasks: TEM-1 ProteinGym assays (G3a) and KPC-2 single-mutant full scan (G3b).

Breakpoint: one CSV per (model, assay/task); resume skips existing non-empty CSVs.
"""
from __future__ import annotations

import argparse
import hashlib
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import torch

_TORCH: dict = {}


def _load_torch():
    """Lazy torch import: pure-logic helpers stay importable without it."""
    if "torch" not in _TORCH:
        import torch
        import torch.nn.functional as F

        _TORCH["torch"] = torch
        _TORCH["F"] = F
    return _TORCH["torch"], _TORCH["F"]


def _lazy_no_grad(fn):
    import functools

    @functools.wraps(fn)
    def wrapper(*args, **kwargs):
        torch, _ = _load_torch()
        with torch.no_grad():
            return fn(*args, **kwargs)

    return wrapper

# Default REPO = repo root derived from this file; AMR_PLM_ROOT overrides it
# (cwd-independent — the old Path.home()/"amr-plm" default broke any checkout
# not sitting at ~/amr-plm).
REPO = Path(os.environ.get("AMR_PLM_ROOT", Path(__file__).resolve().parents[1]))
DATA_PROTEINGYM = REPO / "data" / "raw" / "proteingym"
DATA_KPC = REPO / "data" / "raw" / "kpc2"
OUT_TEM1 = REPO / "results" / "zero_shot_tem1_calibration"
OUT_KPC = REPO / "results" / "g3b_kpc2"
ESM_REPO = Path.home() / "esm"

AA20 = list("ACDEFGHIKLMNPQRSTVWY")
TEM1_ASSAYS = [
    "BLAT_ECOLX_Deng_2012",
    "BLAT_ECOLX_Firnberg_2014",
    "BLAT_ECOLX_Jacquier_2013",
    "BLAT_ECOLX_Stiffler_2015",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_mutant(mut: str) -> tuple[str, int, str]:
    """'H24S' -> ('H', 24, 'S'); ProteinGym uses 1-based full-precursor indexing."""
    wt, rest = mut[0], mut[1:]
    pos = int(rest[:-1])
    mut_aa = rest[-1]
    return wt, pos, mut_aa


def reverse_wt_from_mutants(mutants: list[str], mutated_seqs: list[str]) -> str:
    """Reconstruct WT by reverse-applying each single substitution."""
    if not mutants:
        raise ValueError("empty assay")
    L = len(mutated_seqs[0])
    wt = list(mutated_seqs[0])
    for mut, seq in zip(mutants, mutated_seqs):
        if len(seq) != L:
            raise ValueError(f"mutated_sequence length mismatch for {mut}")
        wt_aa, pos, mut_aa = parse_mutant(mut)
        if seq[pos - 1] != mut_aa:
            raise ValueError(
                f"mutant {mut}: mutated_sequence[{pos}]={seq[pos - 1]} != {mut_aa}"
            )
        wt[pos - 1] = wt_aa
    return "".join(wt)


def assert_wt_consistency(wt: str, mutants: list[str], mutated_seqs: list[str]) -> list[str]:
    """Return list of error strings; non-empty means abort."""
    errors: list[str] = []
    for mut, seq in zip(mutants, mutated_seqs):
        wt_aa, pos, mut_aa = parse_mutant(mut)
        if pos < 1 or pos > len(wt):
            errors.append(f"{mut}: position out of range (L={len(wt)})")
            continue
        if wt[pos - 1] != wt_aa:
            errors.append(
                f"{mut}: mutant claims WT={wt_aa} at pos {pos} but reference has {wt[pos - 1]}"
            )
        if seq[pos - 1] != mut_aa:
            errors.append(
                f"{mut}: mutated_sequence has {seq[pos - 1]} at pos {pos}, expected mut {mut_aa}"
            )
    return errors


# ---------------------------------------------------------------------------
# Model backends
# ---------------------------------------------------------------------------


class EsmcScorer:
    """ESMC via official ~/esm package (HuggingFace-style EsmcForMaskedLM)."""

    def __init__(self, model_name: str, device: str = "mps", dtype=None):
        torch, _ = _load_torch()
        if dtype is None:
            dtype = torch.bfloat16
        if str(ESM_REPO) not in sys.path:
            sys.path.insert(0, str(ESM_REPO))
        from esm.models.esmc import EsmcForMaskedLM, EsmcTokenizer

        self.name = model_name
        self.tokenizer = EsmcTokenizer()
        repo = {
            "esmc-600m": "biohub/ESMC-600M",
            "esmc-6b": "biohub/ESMC-6B",
        }[model_name]
        t0 = time.time()
        self.model = EsmcForMaskedLM.from_pretrained(
            repo,
            device=device,
            dtype=dtype,
            local_files_only=True,
        ).eval()
        self.device = torch.device(device)
        self.mask_id = int(self.tokenizer.mask_token_id)
        self.cls_id = int(self.tokenizer.cls_token_id)
        self.eos_id = int(self.tokenizer.eos_token_id)
        self.aa_to_id = {}
        for aa in AA20:
            ids = self.tokenizer.encode(aa, add_special_tokens=False)
            self.aa_to_id[aa] = int(ids[0])
        self.load_s = time.time() - t0
        print(f"[{self.name}] loaded in {self.load_s:.1f}s mask_id={self.mask_id}", flush=True)

    @_lazy_no_grad
    def log_probs_at_masked_positions(
        self, wt: str, positions_1based: list[int]
    ) -> dict[int, torch.Tensor]:
        """One forward per unique position; return log_softmax over vocab at that pos."""
        torch, F = _load_torch()
        out: dict[int, torch.Tensor] = {}
        L = len(wt)
        base = [self.cls_id] + [self.aa_to_id[aa] for aa in wt] + [self.eos_id]
        for pos in sorted(set(positions_1based)):
            if pos < 1 or pos > L:
                raise ValueError(f"position {pos} out of range L={L}")
            ids = list(base)
            ids[pos] = self.mask_id  # pos is 1-based; ids[0]=cls so ids[pos] is residue pos
            t = torch.tensor([ids], dtype=torch.long, device=self.device)
            logits = self.model(t).logits[0, pos]  # (vocab,)
            out[pos] = F.log_softmax(logits.float(), dim=-1)
        return out

    def dllr_batch(
        self, wt: str, pairs: list[tuple[int, str]]
    ) -> list[float]:
        """pairs: (pos_1based, mut_aa) -> ΔLLR = logP(mut) - logP(wt)."""
        positions = [p for p, _ in pairs]
        lps = self.log_probs_at_masked_positions(wt, positions)
        scores = []
        for pos, mut_aa in pairs:
            if mut_aa not in self.aa_to_id:
                raise ValueError(f"unknown AA {mut_aa}")
            lp = lps[pos]
            scores.append(
                float(lp[self.aa_to_id[mut_aa]] - lp[self.aa_to_id[wt[pos - 1]]])
            )
        return scores


class Esm2Scorer:
    """ESM2-650M via transformers; mask token id = 32."""

    MASK_ID = 32

    def __init__(self, model_name: str = "esm2-650m", device: str = "mps", dtype=None):
        torch, _ = _load_torch()
        if dtype is None:
            dtype = torch.bfloat16
        from transformers import AutoModelForMaskedLM, AutoTokenizer

        self.name = model_name
        repo = "facebook/esm2_t33_650M_UR50D"
        t0 = time.time()
        self.tokenizer = AutoTokenizer.from_pretrained(repo, local_files_only=True)
        self.model = AutoModelForMaskedLM.from_pretrained(
            repo, dtype=dtype, local_files_only=True
        ).to(device).eval()
        self.device = torch.device(device)
        assert int(self.tokenizer.mask_token_id) == self.MASK_ID, self.tokenizer.mask_token_id
        self.aa_to_id = {}
        for aa in AA20:
            self.aa_to_id[aa] = int(self.tokenizer.convert_tokens_to_ids(aa))
        assert all(a in self.aa_to_id and self.aa_to_id[a] >= 0 for a in AA20)
        self.load_s = time.time() - t0
        print(f"[{self.name}] loaded in {self.load_s:.1f}s", flush=True)

    @_lazy_no_grad
    def log_probs_at_masked_positions(
        self, wt: str, positions_1based: list[int]
    ) -> dict[int, torch.Tensor]:
        torch, F = _load_torch()
        out: dict[int, torch.Tensor] = {}
        L = len(wt)
        base = (
            [int(self.tokenizer.cls_token_id)]
            + [int(self.tokenizer.convert_tokens_to_ids(aa)) for aa in wt]
            + [int(self.tokenizer.eos_token_id)]
        )
        for pos in sorted(set(positions_1based)):
            if pos < 1 or pos > L:
                raise ValueError(f"position {pos} out of range L={L}")
            ids = list(base)
            ids[pos] = self.MASK_ID  # ids[0]=cls → residue pos at ids[pos]
            t = torch.tensor([ids], dtype=torch.long, device=self.device)
            assert int(t[0, pos]) == self.MASK_ID
            logits = self.model(t).logits[0, pos]
            out[pos] = F.log_softmax(logits.float(), dim=-1)
        return out

    def dllr_batch(self, wt: str, pairs: list[tuple[int, str]]) -> list[float]:
        positions = [p for p, _ in pairs]
        lps = self.log_probs_at_masked_positions(wt, positions)
        scores = []
        for pos, mut_aa in pairs:
            lp = lps[pos]
            scores.append(
                float(lp[self.aa_to_id[mut_aa]] - lp[self.aa_to_id[wt[pos - 1]]])
            )
        return scores


def make_scorer(model_name: str, device: str = "mps"):
    if model_name in ("esmc-600m", "esmc-6b"):
        return EsmcScorer(model_name, device=device)
    if model_name == "esm2-650m":
        return Esm2Scorer(model_name, device=device)
    raise ValueError(model_name)


# ---------------------------------------------------------------------------
# Tasks
# ---------------------------------------------------------------------------


def load_tem1_assay(assay: str) -> tuple[str, pd.DataFrame]:
    path = DATA_PROTEINGYM / f"{assay}.csv"
    if not path.exists():
        raise FileNotFoundError(path)
    df = pd.read_csv(path)
    required = {"mutant", "mutated_sequence", "DMS_score"}
    if not required <= set(df.columns):
        raise ValueError(f"{assay}: missing columns {required - set(df.columns)}")
    df = df.dropna(subset=["mutant", "mutated_sequence", "DMS_score"]).reset_index(drop=True)
    mutants = df["mutant"].tolist()
    seqs = df["mutated_sequence"].tolist()
    wt = reverse_wt_from_mutants(mutants, seqs)
    errors = assert_wt_consistency(wt, mutants, seqs)
    if errors:
        raise SystemExit(
            f"WT consistency FAILED for {assay} ({len(errors)} issues); first 10:\n"
            + "\n".join(errors[:10])
        )
    return wt, df


def score_tem1_assay(scorer, assay: str, out_dir: Path, force: bool = False) -> Path:
    out_path = out_dir / f"{scorer.name}__{assay}.csv"
    if out_path.exists() and out_path.stat().st_size > 0 and not force:
        print(f"[skip] {out_path.name} exists", flush=True)
        return out_path

    wt, df = load_tem1_assay(assay)
    pairs = [parse_mutant(m)[1:] for m in df["mutant"]]  # (pos, mut_aa)
    pairs = [(p, a) for p, a in pairs]
    t0 = time.time()
    scores = scorer.dllr_batch(wt, pairs)
    dt = time.time() - t0

    out = pd.DataFrame(
        {
            "model": scorer.name,
            "assay": assay,
            "mutant": df["mutant"],
            "dms_score": df["DMS_score"].astype(float),
            "dllr": scores,
            "wt_len": len(wt),
        }
    )
    tmp = out_path.with_suffix(".csv.tmp")
    out.to_csv(tmp, index=False)
    tmp.rename(out_path)
    digest = sha256_file(out_path)
    (out_dir / f"{scorer.name}__{assay}.sha256").write_text(
        f"{digest}  {out_path.name}\n"
    )
    print(
        f"[done] {out_path.name} n={len(out)} wall={dt:.1f}s "
        f"({dt / max(len(set(p for p, _ in pairs)), 1):.2f}s/pos) sha256={digest[:12]}",
        flush=True,
    )
    return out_path


def load_kpc2_wt() -> str:
    fa = DATA_KPC / "kpc2_wt.fasta"
    if not fa.exists():
        raise FileNotFoundError(fa)
    seq = "".join(
        line.strip() for line in fa.read_text().splitlines() if not line.startswith(">")
    )
    if len(seq) != 293 or seq[177] != "D":
        raise SystemExit(f"KPC-2 WT sanity failed: L={len(seq)} pos178={seq[177] if len(seq)>=178 else '?'}")
    return seq


def score_kpc2_full_scan(scorer, out_dir: Path, force: bool = False) -> Path:
    out_path = out_dir / f"{scorer.name}__kpc2_full_scan.csv"
    if out_path.exists() and out_path.stat().st_size > 0 and not force:
        print(f"[skip] {out_path.name} exists", flush=True)
        return out_path

    wt = load_kpc2_wt()
    pairs = [(pos, aa) for pos in range(1, len(wt) + 1) for aa in AA20 if aa != wt[pos - 1]]
    assert len(pairs) == 293 * 19 == 5567

    t0 = time.time()
    scores = scorer.dllr_batch(wt, pairs)
    dt = time.time() - t0

    pos = [p for p, _ in pairs]
    mut_aa = [a for _, a in pairs]
    wt_aa = [wt[p - 1] for p in pos]
    out = pd.DataFrame(
        {
            "model": scorer.name,
            "mutant": [f"{w}{p}{m}" for w, p, m in zip(wt_aa, pos, mut_aa)],
            "sequential_pos": pos,
            "wt_aa": wt_aa,
            "mut_aa": mut_aa,
            "dllr": scores,
        }
    )
    tmp = out_path.with_suffix(".csv.tmp")
    out.to_csv(tmp, index=False)
    tmp.rename(out_path)
    digest = sha256_file(out_path)
    (out_dir / f"{scorer.name}__kpc2_full_scan.sha256").write_text(
        f"{digest}  {out_path.name}\n"
    )
    print(
        f"[done] {out_path.name} n={len(out)} wall={dt:.1f}s sha256={digest[:12]}",
        flush=True,
    )
    return out_path


def smoke() -> None:
    """Synthetic smoke: tiny WT + mock scoring path without loading weights if --smoke-only logic."""
    print("SMOKE: synthetic", flush=True)
    # synthetic WT and consistency checks
    wt_syn = "ACDEFGHIKLMNPQRSTVWYACDE"
    muts = ["A1C", "C2D", "E24A"]  # pos24=E
    seqs = []
    for m in muts:
        s = list(wt_syn)
        w, p, a = parse_mutant(m)
        assert wt_syn[p - 1] == w
        s[p - 1] = a
        seqs.append("".join(s))
    wt_rec = reverse_wt_from_mutants(muts, seqs)
    assert wt_rec == wt_syn
    errs = assert_wt_consistency(wt_syn, muts, seqs)
    assert not errs, errs
    # inject error: claims WT=C at pos1 but WT has A
    bad_errs = assert_wt_consistency(wt_syn, ["C1C"], seqs[:1])
    assert bad_errs
    print("SMOKE synthetic OK", flush=True)

    # real tiny forward if weights available
    if os.environ.get("ZS_SMOKE_REAL", "1") == "1":
        scorer = make_scorer("esm2-650m")
        seq = "MSIQHFRVALIPFFAAFCLPVFASPETLVKVKDAEDQLGARVGYIELDLNSGKILESFRPEER"
        scores = scorer.dllr_batch(seq, [(5, "A"), (24, "C"), (60, "W")])  # L=63
        assert len(scores) == 3 and all(np.isfinite(scores)), scores
        print(f"SMOKE real ESM2-650M OK scores={scores}", flush=True)
        scorer600 = make_scorer("esmc-600m")
        scores2 = scorer600.dllr_batch(seq, [(5, "A"), (24, "C")])
        assert len(scores2) == 2 and all(np.isfinite(scores2)), scores2
        print(f"SMOKE real ESMC-600M OK scores={scores2}", flush=True)


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument(
        "--model",
        default="esm2-650m",
        choices=["esmc-600m", "esmc-6b", "esm2-650m"],
    )
    p.add_argument("--task", default="tem1", choices=["tem1", "kpc2", "smoke"])
    p.add_argument("--assay", default="all", help="assay name or 'all'")
    p.add_argument("--force", action="store_true")
    p.add_argument("--device", default="mps")
    args = p.parse_args()

    if args.task == "smoke":
        smoke()
        return

    OUT_TEM1.mkdir(parents=True, exist_ok=True)
    OUT_KPC.mkdir(parents=True, exist_ok=True)

    scorer = make_scorer(args.model, device=args.device)
    if args.task == "kpc2":
        score_kpc2_full_scan(scorer, OUT_KPC, force=args.force)
        return

    assays = TEM1_ASSAYS if args.assay == "all" else [args.assay]
    for assay in assays:
        score_tem1_assay(scorer, assay, OUT_TEM1, force=args.force)


if __name__ == "__main__":
    main()
