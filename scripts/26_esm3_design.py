#!/usr/bin/env python
"""Stage 9: ESM3-open resensitization variant design on the KPC-2 backbone (G5).

Generator: ESM3-sm-open-v1 (1.4B, bf16 CUDA) via the official ``~/esm`` package
(``ESM3.from_pretrained``), iterative masked sequence generation over the
omega-loop (sequential 163-182) plus active-site-adjacent positions
(S69/K72, SDN 129-131, E165, K233 — Ambler S70/K73/S130/E166/K234).

Screen (each round, on accepted children):
  1. dllr_6b_additive — additive approximation over single-mutant ΔLLR from the
     precomputed ESMC-6B KPC-2 full scan (``results/g3b_kpc2/
     esmc-6b__kpc2_full_scan.csv``). 6B does not fit the 8G card; the scan is
     exact for single mutants and additive for multi-mutants (method recorded).
  2. dllr_600m_joint (optional, default top-K per round) — ProteinGym-style
     masked-marginal ΔLLR of the full multi-mutant with ESMC-600M on GPU.
  3. Consistency constraints — identity-to-WT >= threshold, n_mut <= cap,
     only standard amino acids, no duplicate sequences.
  4. ProSST panel score — attached only when the candidate already has a
     structure on disk (``results/prosst_kpc_panel/scores_tied.csv``; the tied
     LM head only — erratum ``prosst_untied_head_2026-11-02`` retires the
     legacy ``scores.csv``); de-novo designs are skipped (no structure fold in
     this stage).

Outputs (results/esm3_design/):
  candidates.csv    every accepted candidate: round / mutations / sequences /
                    dllr6b_additive / dllr600m_joint / prosst / sha256 / status
  provenance.json   model + revision + weight sha256 + license snapshot +
                    seed + full config + library versions
  design_log.jsonl  one JSON line per round (audit trail)

Usage:
  python scripts/26_esm3_design.py --check            # paths/deps self-test
  python scripts/26_esm3_design.py --limit            # smoke: 2 rounds x 4 samples
  python scripts/26_esm3_design.py                    # full: 8 rounds x 12 samples
  python scripts/26_esm3_design.py --rounds 10 --samples 16 --seed 20261020
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import platform
import random
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import torch

_TORCH: dict = {}

AA20 = list("ACDEFGHIKLMNPQRSTVWY")
REPO = Path(os.environ.get("AMR_PLM_ROOT", Path(__file__).resolve().parents[1]))
ESM_REPO = Path.home() / "esm"
FASTA = REPO / "data" / "processed" / "allele_seqs.fa"
G3B_6B_SCAN = REPO / "results" / "g3b_kpc2" / "esmc-6b__kpc2_full_scan.csv"
PROSST_SCORES = REPO / "results" / "prosst_kpc_panel" / "scores_tied.csv"
PROSST_PANEL_PROVENANCE = REPO / "results" / "prosst_kpc_panel" / "provenance_tied.json"
# Audit-only: produced with a randomly initialised LM head (see ERRATUM_ID).
PROSST_SCORES_LEGACY = REPO / "results" / "prosst_kpc_panel" / "scores.csv"
ERRATUM_ID = "prosst_untied_head_2026-11-02"
TIED_HEAD_STATUSES = ("tied", "tied_by_loader")
TIED_HEAD_SHA = "42146fdf979351985c7f111b6d546b871e46b2f783f91aac8f91c7e3c1482b72"
OUT_DIR = REPO / "results" / "esm3_design"
LOG_DIR = REPO / "logs"
LICENSE_SNAPSHOT = REPO / "licenses" / "ESM3-open.LICENSE"
WEIGHT_SHA_FILE = LOG_DIR / "esm3_sm_open_v1.pth.sha256"

# Sequential (KPC-2 precursor) numbering; Ambler D179Y == sequential D178Y
# (scripts/08_ambler_map.py anchor). Omega loop per g3b eval_detail is
# 164-182; 163 included to match the stage-9 plan window 163-182.
OMEGA_LOOP = tuple(range(163, 183))
ACTIVE_SITE_ADJACENT = (69, 72, 129, 130, 131, 165, 233)  # S69 K72 SDN E165 K233
DESIGN_POOL = sorted(set(OMEGA_LOOP) | set(ACTIVE_SITE_ADJACENT))
WT_EXPECTED = {
    69: "S", 72: "K", 129: "S", 130: "D", 131: "N",
    165: "E", 178: "D", 233: "K",
}

HF_REPO_ID = "biohub/esm3-sm-open-v1"
HF_REVISION = "47f0545b2b6daf26a93439a3cd610f4f7f3d5478"
MODEL_NAME = "esm3_sm_open_v1"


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


def sha256_text(s: str) -> str:
    return hashlib.sha256(s.encode("utf-8")).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_kpc2(fasta: Path = FASTA) -> str:
    seq_parts: list[str] = []
    grab = False
    with open(fasta, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if grab:
                    break
                grab = line[1:].split()[0] == "KPC-2"
                continue
            if grab:
                seq_parts.append(line)
    seq = "".join(seq_parts)
    if len(seq) != 293:
        raise ValueError(f"KPC-2 length {len(seq)} != 293")
    for pos, aa in WT_EXPECTED.items():
        if seq[pos - 1] != aa:
            raise ValueError(f"KPC-2 position {pos} is {seq[pos-1]!r}, expected {aa!r}")
    return seq


def load_dllr6b_scan(path: Path = G3B_6B_SCAN) -> dict[tuple[int, str], float]:
    """(pos, mut_aa) -> single-mutant ΔLLR from the precomputed 6B scan."""
    table: dict[tuple[int, str], float] = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            table[(int(row["sequential_pos"]), row["mut_aa"])] = float(row["dllr"])
    if len(table) < 293 * 19:
        raise ValueError(f"6B scan incomplete: {len(table)} rows")
    return table


def mutations_of(wt: str, seq: str) -> list[tuple[int, str, str]]:
    """[(pos, wt_aa, mut_aa)] 1-based, sorted by position."""
    if len(wt) != len(seq):
        raise ValueError("length mismatch")
    return [(i + 1, a, b) for i, (a, b) in enumerate(zip(wt, seq)) if a != b]


def mut_str(muts: list[tuple[int, str, str]]) -> str:
    return ";".join(f"{w}{p}{m}" for p, w, m in muts)


def identity(wt: str, seq: str) -> float:
    same = sum(1 for a, b in zip(wt, seq) if a == b)
    return same / len(wt)


def dllr6b_additive(
    muts: list[tuple[int, str, str]], table: dict[tuple[int, str], float]
) -> float:
    return sum(table[(p, m)] for p, _w, m in muts)


def prosst_head_check(path: Path | None = None, provenance: Path | None = None) -> dict:
    """Fail closed on anything but a tied-head ProSST panel (erratum ERRATUM_ID).

    Returns the lm_head block recorded by script 23. An absent panel is not an
    error (de-novo runs simply carry no prosst column); a *legacy* untied panel
    sitting there without the tied one is, because silently reading it would put
    irreproducible numbers back into candidates.csv.
    """
    if path is None:
        path = PROSST_SCORES
    if provenance is None:
        provenance = PROSST_PANEL_PROVENANCE
    if not path.exists():
        if PROSST_SCORES_LEGACY.exists():
            raise SystemExit(
                f"blocked: {PROSST_SCORES_LEGACY} exists but {path.name} does not. The untied "
                f"panel came from a randomly initialised LM head and is audit-only — rerun "
                f"scripts/23_prosst_score.py --out-suffix _tied (erratum {ERRATUM_ID}); "
                "reading the legacy file is not supported."
            )
        return {}
    if not provenance.exists():
        raise SystemExit(
            f"blocked: {path.name} present without {provenance.name}; the tied panel must carry "
            f"its lm_head provenance (erratum {ERRATUM_ID})"
        )
    head = (json.loads(provenance.read_text(encoding="utf-8")) or {}).get("lm_head") or {}
    if head.get("status") not in TIED_HEAD_STATUSES:
        raise SystemExit(
            f"blocked: {provenance.name} lm_head status={head.get('status')!r} is not one of "
            f"{TIED_HEAD_STATUSES} (erratum {ERRATUM_ID})"
        )
    if head.get("weight_sha256") != TIED_HEAD_SHA:
        raise SystemExit(
            f"blocked: {provenance.name} lm_head weight_sha256={head.get('weight_sha256')!r} "
            f"!= tied head sha {TIED_HEAD_SHA} (erratum {ERRATUM_ID})"
        )
    return head


def parse_prosst_scores(path: Path = PROSST_SCORES) -> dict[str, float]:
    """variant label -> prosst_score; empty dict when the panel is absent."""
    if not path.exists():
        return {}
    out: dict[str, float] = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            try:
                out[row["variant"]] = float(row["prosst_score"])
            except (KeyError, ValueError):
                continue
    return out


class Esm3Generator:
    """ESM3-sm-open-v1 on CUDA bf16; sequence-track masked generation only."""

    def __init__(self, device: str = "cuda"):
        torch, _ = _load_torch()
        if str(ESM_REPO) not in sys.path:
            sys.path.insert(0, str(ESM_REPO))
        from esm.models.esm3 import ESM3
        from esm.sdk.api import ESMProtein, GenerationConfig

        self._ESMProtein = ESMProtein
        self._GenerationConfig = GenerationConfig
        t0 = time.time()
        if device == "cuda" and not torch.cuda.is_available():
            raise RuntimeError("CUDA not available; ESM3 1.4B requires the GPU here")
        self.model = ESM3.from_pretrained(MODEL_NAME, device=torch.device(device))
        self.device = torch.device(device)
        self.load_s = time.time() - t0
        free, total = torch.cuda.mem_get_info() if device == "cuda" else (0, 0)
        print(
            f"[esm3] {MODEL_NAME} loaded in {self.load_s:.1f}s "
            f"device={self.device} dtype={next(self.model.parameters()).dtype} "
            f"vram_free={free/1e9:.2f}GB/{total/1e9:.2f}GB",
            flush=True,
        )

    def generate_batch(
        self,
        prompt_seqs: list[str],
        num_steps: int,
        temperature: float,
        top_p: float = 1.0,
        seeds: list[int] | None = None,
    ) -> list[str]:
        """Fill '_' masks in each prompt; returns completed sequences.

        ``temperature_annealing=False`` keeps sampling stochastic (the default
        annealing collapses to greedy decoding and returns identical copies).
        An optional per-sample seed is applied to torch's global RNG.
        """
        torch, _ = _load_torch()
        out: list[str] = []
        for i, prompt in enumerate(prompt_seqs):
            if seeds is not None and i < len(seeds):
                torch.manual_seed(int(seeds[i]))
            protein = self._ESMProtein(sequence=prompt)
            result = self.model.generate(
                protein,
                self._GenerationConfig(
                    track="sequence",
                    num_steps=num_steps,
                    temperature=temperature,
                    top_p=top_p,
                    temperature_annealing=False,
                ),
            )
            if not hasattr(result, "sequence") or result.sequence is None:
                raise RuntimeError(f"ESM3 generate failed for prompt len={len(prompt)}")
            out.append(str(result.sequence))
        return out


class Esmc600JointScorer:
    """ProteinGym-style multi-mutant ΔLLR with ESMC-600M (local HF cache)."""

    def __init__(self, device: str = "cuda"):
        torch, _ = _load_torch()
        if str(ESM_REPO) not in sys.path:
            sys.path.insert(0, str(ESM_REPO))
        from esm.models.esmc import EsmcForMaskedLM, EsmcTokenizer

        t0 = time.time()
        self.tokenizer = EsmcTokenizer()
        self.model = EsmcForMaskedLM.from_pretrained(
            "biohub/ESMC-600M",
            device=device,
            dtype=torch.bfloat16,
            local_files_only=True,
        ).eval()
        self.device = torch.device(device)
        self.mask_id = int(self.tokenizer.mask_token_id)
        self.cls_id = int(self.tokenizer.cls_token_id)
        self.eos_id = int(self.tokenizer.eos_token_id)
        self.aa_to_id = {
            aa: int(self.tokenizer.encode(aa, add_special_tokens=False)[0]) for aa in AA20
        }
        self.load_s = time.time() - t0
        print(f"[esmc-600m] loaded in {self.load_s:.1f}s", flush=True)

    @_lazy_no_grad
    def _logp(self, seq: str, pos: int) -> torch.Tensor:
        torch, F = _load_torch()
        ids = [self.cls_id] + [self.aa_to_id[a] for a in seq] + [self.eos_id]
        ids[pos] = self.mask_id
        t = torch.tensor([ids], dtype=torch.long, device=self.device)
        logits = self.model(t).logits[0, pos]
        return F.log_softmax(logits.float(), dim=-1)

    @_lazy_no_grad
    def joint_dllr(
        self, wt: str, seq: str, muts: list[tuple[int, str, str]]
    ) -> float:
        """Multi-mutant ΔLLR under a double-forward (mut background + WT background) convention.

        Each site contributes logp(mut_aa) read from the *mutant* background and
        logp(wt_aa) read from the *WT* background, with that site masked in both
        forwards; the per-site differences are summed. This double-forward
        (mut background + WT background) convention is NOT directly comparable
        to a single-forward masked-marginal ΔLLR (which scores both residues
        against one common background): cross-method numbers live on different
        scales and must not be differenced or ranked together.
        """
        total = 0.0
        for pos, wt_aa, mut_aa in muts:
            lp_mut = self._logp(seq, pos)
            lp_wt = self._logp(wt, pos)
            total += float(
                lp_mut[self.aa_to_id[mut_aa]] - lp_wt[self.aa_to_id[wt_aa]]
            )
        return total


def sample_positions(
    rng: random.Random,
    parent_muts: dict[int, str],
    n_mask: int,
    pool: list[int],
) -> list[int]:
    """Maskable = design-pool positions (mutated ones may be re-designed)."""
    candidates = list(pool)
    return sorted(rng.sample(candidates, k=n_mask))


def build_prompt(seq: str, mask_positions: list[int]) -> str:
    chars = list(seq)
    for p in mask_positions:
        chars[p - 1] = "_"
    return "".join(chars)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--check", action="store_true", help="self-test paths/deps and exit")
    p.add_argument("--limit", action="store_true", help="smoke mode: 2 rounds x 4 samples")
    p.add_argument("--rounds", type=int, default=8)
    p.add_argument("--samples", type=int, default=12, help="samples per round")
    p.add_argument("--beam", type=int, default=4)
    p.add_argument("--mask-min", type=int, default=1)
    p.add_argument("--mask-max", type=int, default=3)
    p.add_argument("--max-mut", type=int, default=6)
    p.add_argument("--min-identity", type=float, default=0.97)
    p.add_argument("--temperature", type=float, default=1.0)
    p.add_argument("--top-p", type=float, default=1.0)
    p.add_argument("--num-steps", type=int, default=12)
    p.add_argument("--seed", type=int, default=20261020)
    p.add_argument("--device", default="cuda")
    p.add_argument("--no-joint", action="store_true", help="skip ESMC-600M rescoring")
    p.add_argument("--joint-topk", type=int, default=4)
    p.add_argument("--min-dllr6b", type=float, default=None,
                   help="reject candidates below this additive 6B ΔLLR")
    return p.parse_args(argv)


def self_check(args: argparse.Namespace) -> int:
    ok = True

    def chk(cond: bool, msg: str) -> None:
        nonlocal ok
        print(("OK   " if cond else "FAIL ") + msg)
        ok = ok and bool(cond)

    chk(FASTA.exists(), f"FASTA {FASTA}")
    try:
        wt = load_kpc2()
        chk(len(wt) == 293, f"KPC-2 len=293 identity_check (starts {wt[:10]})")
    except Exception as e:  # noqa: BLE001
        chk(False, f"KPC-2 load: {e}")
        wt = ""
    chk(G3B_6B_SCAN.exists(), f"6B scan {G3B_6B_SCAN}")
    try:
        head = prosst_head_check()
        chk(
            not head or head.get("weight_sha256") == TIED_HEAD_SHA,
            f"ProSST panel tied head ({PROSST_SCORES.name}, "
            f"status={head.get('status', 'panel absent')})",
        )
    except SystemExit as e:  # fail-closed guard reports through chk
        chk(False, f"ProSST panel: {e}")
    if G3B_6B_SCAN.exists():
        try:
            table = load_dllr6b_scan()
            chk(len(table) == 293 * 19, f"6B table {len(table)} entries")
        except Exception as e:  # noqa: BLE001
            chk(False, f"6B table: {e}")
    chk(LICENSE_SNAPSHOT.exists(), f"license snapshot {LICENSE_SNAPSHOT}")
    if str(ESM_REPO) not in sys.path:
        sys.path.insert(0, str(ESM_REPO))
    try:
        import esm  # noqa: F401

        chk(True, f"esm package importable ({getattr(esm, '__version__', '?')})")
    except Exception as e:  # noqa: BLE001
        chk(False, f"esm import: {e}")
    try:
        import torch

        chk(torch.cuda.is_available(), f"CUDA available ({torch.__version__})")
        if torch.cuda.is_available():
            free, total = torch.cuda.mem_get_info()
            chk(free > 4e9, f"VRAM free {free/1e9:.2f}GB / {total/1e9:.2f}GB")
    except Exception as e:  # noqa: BLE001
        chk(False, f"torch/cuda: {e}")
    snap = Path.home() / (
        ".cache/huggingface/hub/models--biohub--esm3-sm-open-v1/snapshots/"
        + HF_REVISION
    )
    chk(snap.exists(), f"ESM3 snapshot dir {snap}")
    pth = snap / "data/weights/esm3_sm_open_v1.pth"
    chk(pth.exists() and pth.stat().st_size > 2e9, f"main weights {pth}")
    print("SELF-CHECK", "PASSED" if ok else "FAILED")
    return 0 if ok else 1


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if args.check:
        return self_check(args)

    if args.limit:
        args.rounds = 2
        args.samples = 4
        args.joint_topk = 2
        args.beam = min(args.beam, 2)

    torch, _ = _load_torch()
    random.seed(args.seed)
    torch.manual_seed(args.seed)
    rng = random.Random(args.seed)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")

    wt = load_kpc2()
    table = load_dllr6b_scan()
    prosst_head = prosst_head_check()
    prosst = parse_prosst_scores()

    # ---- header -----------------------------------------------------------
    # Rough ETA: ~4-8 s per ESM3 sample on 4070 for L=293, steps=12 (observed
    # smoke); joint rescoring ~0.15 s per masked position on ESMC-600M.
    per_sample_s = 6.0
    est_gen_min = args.rounds * args.samples * per_sample_s / 60.0
    est_joint_min = args.rounds * args.joint_topk * 6 * 2 * 0.2 / 60.0
    est_total_min = est_gen_min + est_joint_min + 5.0  # + load/IO slack
    header = (
        f"=== esm3_design start {stamp} seed={args.seed} "
        f"rounds={args.rounds} samples/round={args.samples} "
        f"mask={args.mask_min}-{args.mask_max} beam={args.beam} "
        f"max_mut={args.max_mut} min_identity={args.min_identity} "
        f"joint={'off' if args.no_joint else f'top{args.joint_topk}'} ===\n"
        f"START_UTC {datetime.now(timezone.utc).isoformat()}\n"
        f"ESTIMATED_TOTAL_MIN ~{est_total_min:.0f} "
        f"(gen ~{est_gen_min:.0f} + joint ~{est_joint_min:.0f} + load/IO 5)\n"
        f"EXPECTED_END_UTC ~"
        f"{datetime.now(timezone.utc).timestamp() + est_total_min * 60:.0f}\n"
        f"HOST {platform.node()} DEVICE {args.device} "
        f"TORCH {torch.__version__} CUDA {torch.version.cuda}\n"
        f"OUT {OUT_DIR}\n"
    )
    sys.stdout.write(header)
    sys.stdout.flush()
    sys.stderr.write(header)
    sys.stderr.flush()

    t_load0 = time.time()
    gen = Esm3Generator(device=args.device)
    joint = None if args.no_joint else Esmc600JointScorer(device=args.device)
    load_s = time.time() - t_load0

    csv_path = OUT_DIR / "candidates.csv"
    fields = [
        "round", "parent_mutations", "mutations", "n_mut", "sequence",
        "identity_wt", "dllr6b_additive", "dllr600m_joint", "prosst_score",
        "prosst_status", "masked_positions", "generation_seed", "sha256",
        "status", "timestamp_utc",
    ]
    write_header = not csv_path.exists() or csv_path.stat().st_size == 0
    csv_fh = open(csv_path, "a", newline="", encoding="utf-8")
    writer = csv.DictWriter(csv_fh, fieldnames=fields)
    if write_header:
        writer.writeheader()
        csv_fh.flush()

    log_path = OUT_DIR / "design_log.jsonl"
    log_fh = open(log_path, "a", encoding="utf-8")

    seen: set[str] = {wt}
    beam: list[tuple[str, list[tuple[int, str, str]], float]] = [
        (wt, [], float("inf"))
    ]  # (seq, muts, dllr) — WT baseline inf
    t_start = time.time()

    for rnd in range(1, args.rounds + 1):
        t_round = time.time()
        parent_seq, parent_muts, _ = beam[0]
        n_mask = rng.randint(args.mask_min, args.mask_max)
        mask_pos = sample_positions(rng, dict(parent_muts), n_mask, DESIGN_POOL)
        prompt = build_prompt(parent_seq, mask_pos)

        prompts = [prompt] * args.samples
        sample_seeds = [
            args.seed * 100000 + rnd * 1000 + si for si in range(args.samples)
        ]
        t_gen = time.time()
        raw = gen.generate_batch(
            prompts, num_steps=args.num_steps, temperature=args.temperature,
            top_p=args.top_p, seeds=sample_seeds,
        )
        gen_s = time.time() - t_gen

        round_rows = []
        accepted = []
        for si, seq in enumerate(raw):
            gseed = args.seed * 100000 + rnd * 1000 + si
            if len(seq) != len(parent_seq) or any(c not in AA20 for c in seq):
                writer.writerow({
                    "round": rnd, "parent_mutations": mut_str(parent_muts),
                    "mutations": "", "n_mut": "", "sequence": "",
                    "identity_wt": "", "dllr6b_additive": "",
                    "dllr600m_joint": "", "prosst_score": "", "prosst_status": "",
                    "masked_positions": ";".join(map(str, mask_pos)),
                    "generation_seed": gseed, "sha256": "",
                    "status": "invalid_tokens_or_length",
                    "timestamp_utc": datetime.now(timezone.utc).isoformat(),
                })
                continue
            muts = mutations_of(wt, seq)
            mstr = mut_str(muts)
            base = {
                "round": rnd, "parent_mutations": mut_str(parent_muts),
                "mutations": mstr, "n_mut": len(muts),
                "sequence": seq, "identity_wt": f"{identity(wt, seq):.4f}",
                "masked_positions": ";".join(map(str, mask_pos)),
                "generation_seed": gseed, "sha256": sha256_text(seq),
                "timestamp_utc": datetime.now(timezone.utc).isoformat(),
            }
            if seq in seen:
                base.update({
                    "mutations": mstr or "WT",
                    "dllr6b_additive": "", "dllr600m_joint": "",
                    "prosst_score": "", "prosst_status": "",
                    "status": "duplicate",
                })
                writer.writerow(base)
                round_rows.append(base)
                continue
            seen.add(seq)
            if len(muts) > args.max_mut:
                base.update({
                    "dllr6b_additive": "", "dllr600m_joint": "",
                    "prosst_score": "", "prosst_status": "",
                    "status": "too_many_mutations",
                })
                writer.writerow(base)
                round_rows.append(base)
                continue
            if identity(wt, seq) < args.min_identity:
                base.update({
                    "dllr6b_additive": "", "dllr600m_joint": "",
                    "prosst_score": "", "prosst_status": "",
                    "status": "identity_below_threshold",
                })
                writer.writerow(base)
                round_rows.append(base)
                continue
            d6 = dllr6b_additive(muts, table)
            if args.min_dllr6b is not None and d6 < args.min_dllr6b:
                base.update({
                    "dllr6b_additive": f"{d6:.4f}", "dllr600m_joint": "",
                    "prosst_score": "", "prosst_status": "",
                    "status": "dllr6b_below_threshold",
                })
                writer.writerow(base)
                round_rows.append(base)
                continue
            # ProSST only when the exact variant already has a structure score
            if mstr in prosst:
                base["prosst_score"] = f"{prosst[mstr]:.4f}"
                base["prosst_status"] = "panel_hit"
            else:
                base["prosst_score"] = ""
                base["prosst_status"] = "skipped_no_structure"
            base["dllr6b_additive"] = f"{d6:.4f}"
            base["dllr600m_joint"] = ""
            base["status"] = "accepted"
            round_rows.append(base)
            accepted.append((seq, muts, d6, base))

        # Joint ESMC-600M rescoring on top-K accepted of this round, then
        # write accepted rows exactly once (avoids duplicate CSV rows).
        if accepted:
            accepted.sort(key=lambda x: x[2], reverse=True)
            if joint is not None:
                for seq, muts, d6, base in accepted[: args.joint_topk]:
                    try:
                        dj = joint.joint_dllr(wt, seq, muts)
                        base["dllr600m_joint"] = f"{dj:.4f}"
                    except Exception as e:  # noqa: BLE001
                        base["dllr600m_joint"] = ""
                        base["status"] = f"joint_failed:{type(e).__name__}"
            for _seq, _muts, _d6, base in accepted:
                writer.writerow(base)

        csv_fh.flush()

        # Rebuild beam: previous beam + accepted, ranked by dllr6b_additive
        # (WT keeps +inf and always stays available as parent option).
        pool_beam = list(beam)
        for seq, muts, d6, _base in accepted:
            pool_beam.append((seq, muts, d6))
        pool_beam = sorted(
            {b[0]: b for b in pool_beam}.values(), key=lambda x: x[2], reverse=True
        )
        beam = pool_beam[: args.beam]

        round_s = time.time() - t_round
        elapsed = time.time() - t_start
        done_frac = rnd / args.rounds
        eta_min = (elapsed / done_frac) * (1 - done_frac) / 60.0 if done_frac else 0
        rec = {
            "round": rnd,
            "masked_positions": mask_pos,
            "n_accepted": len(accepted),
            "beam": [(mut_str(m), d if d != float("inf") else "wt") for _s, m, d in beam],
            "gen_s": round(gen_s, 2),
            "round_s": round(round_s, 2),
            "elapsed_s": round(elapsed, 1),
            "eta_min": round(eta_min, 1),
            "utc": datetime.now(timezone.utc).isoformat(),
        }
        log_fh.write(json.dumps(rec, ensure_ascii=False) + "\n")
        log_fh.flush()
        print(
            f"[round {rnd}/{args.rounds}] masks={mask_pos} "
            f"accepted={len(accepted)} gen={gen_s:.1f}s total={round_s:.1f}s "
            f"eta={eta_min:.1f}min beam={[mut_str(m) for _s, m, _d in beam]}",
            flush=True,
        )

    csv_fh.close()
    log_fh.close()

    # ---- provenance -------------------------------------------------------
    weight_sha = ""
    if WEIGHT_SHA_FILE.exists():
        weight_sha = WEIGHT_SHA_FILE.read_text().split()[0]
    prov = {
        "stage": 9,
        "name": "esm3_design_resensitization",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "host": platform.node(),
        "seed": args.seed,
        "config": {k: getattr(args, k) for k in vars(args)},
        "generator": {
            "model": MODEL_NAME,
            "hf_repo": HF_REPO_ID,
            "hf_revision": HF_REVISION,
            "download_endpoint_used": "https://hf-mirror.com/biohub/esm3-sm-open-v1",
            "canonical_url": f"https://huggingface.co/{HF_REPO_ID}",
            "weight_sha256": weight_sha,
            "weight_sha256_source": str(WEIGHT_SHA_FILE),
            "esm_package": "evolutionaryscale/esm @ ~/esm (editable)",
            "device": args.device,
            "dtype": "bfloat16",
        },
        "license": {
            "snapshot": str(LICENSE_SNAPSHOT),
            "snapshot_sha256": sha256_file(LICENSE_SNAPSHOT)
            if LICENSE_SNAPSHOT.exists() else "",
            "user_accepted": "ESM3-open Community License (non-commercial academic)",
            "current_official": "MIT (CZ Biohub, 2026-10 snapshot); see license file",
        },
        "screen": {
            "dllr6b_additive": {
                "source": str(G3B_6B_SCAN),
                "source_sha256": sha256_file(G3B_6B_SCAN),
                "method": "sum of precomputed ESMC-6B single-mutant ΔLLR "
                          "(exact for n_mut=1; additive approximation for n_mut>1; "
                          "6B weights do not fit the 8G card)",
            },
            "dllr600m_joint": {
                "model": "biohub/ESMC-600M (local HF cache)",
                "method": "ProteinGym masked-marginal multi-mutant ΔLLR "
                          "(mut background logP(mut) - WT background logP(wt))",
                "enabled": not args.no_joint,
                "top_k_per_round": args.joint_topk,
            },
            "prosst": {
                "status": "attached_only_if_structure_exists",
                "scores_file": str(PROSST_SCORES),
                "scores_present": PROSST_SCORES.exists(),
                "scores_sha256": sha256_file(PROSST_SCORES) if PROSST_SCORES.exists() else None,
                "erratum": ERRATUM_ID,
                "lm_head": prosst_head or None,
                "note": "de-novo designs skipped: no structure fold in stage 9; the tied panel is "
                        "the only sanctioned input (the legacy untied scores.csv is audit-only)",
            },
            "constraints": {
                "design_pool_sequential": DESIGN_POOL,
                "omega_loop": list(OMEGA_LOOP),
                "active_site_adjacent": list(ACTIVE_SITE_ADJACENT),
                "min_identity": args.min_identity,
                "max_mutations": args.max_mut,
            },
        },
        "backbone": {
            "id": "KPC-2",
            "fasta": str(FASTA),
            "length": len(wt),
            "sequence_sha256": sha256_text(wt),
        },
        "versions": {
            "python": platform.python_version(),
            "torch": torch.__version__,
            "cuda": torch.version.cuda,
        },
        "outputs": {
            "candidates_csv": str(csv_path),
            "candidates_sha256": sha256_file(csv_path),
            "design_log": str(log_path),
        },
        "elapsed_s": round(time.time() - t_start, 1),
        "load_s": round(load_s, 1),
    }
    prov_path = OUT_DIR / "provenance.json"
    prov_path.write_text(json.dumps(prov, indent=2, ensure_ascii=False) + "\n")
    print(f"DONE candidates={csv_path} provenance={prov_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
