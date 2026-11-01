#!/usr/bin/env python3
"""Stage-E rescue: MLM adaptation on the frozen family fold (transductive TTA + inductive DA).

Two corpus premises share one pipeline (E2 = transductive TTA; E3 = inductive
domain adaptation), distinguished by ``--corpus-side``:

* ``--corpus-side test`` (default, E2 transductive): the family-fold HELD-OUT
  test side has NO labels but DOES have sequences. Can k steps of unlabeled MLM
  continued training on those test-side allele sequences move the backbone
  toward the unseen family and improve family-extrapolation S/R classification?
* ``--corpus-side train`` (E3 inductive domain adaptation): adaptation consumes
  ONLY train-side unlabeled allele sequences (zero test-sequence contact —
  asserted fail-closed at corpus build). Science question: does AMR domain
  MLM continued training on the in-distribution train side rescue the backbone
  for family-extrapolation classification, i.e. can DA revive what TTA could not?

Pipeline (4 phases, composable via --phase data,adapt,embed,eval):

* data   — verify the frozen split contract (fail-closed), collect the
           chosen-side protein-allele sequences into an unlabeled adaptation
           corpus (corpus.fa + corpus.json). NEVER reads the sir column.
* adapt  — k steps of MLM continued training on the corpus only:
           --adapt-mode full (all parameters) or lora (minimal in-repo LoRA on
           trunk nn.Linear modules; no peft dependency) or none (control-only).
* embed  — mean-pool residue embeddings of ALL fasta alleles with the base
           backbone (control arm, taken BEFORE adaptation) and with the
           adapted backbone (adapted arm); write both npz caches.
* eval   — genome-level mean pooling (embed_02 contract), then the frozen
           split classification protocol per (species, drug) cell:
           presence features (invariant reference) + per-arm embedding
           features, logreg/rf/xgb x 3 seeds, grouped paired bootstrap
           B=10,000. Headline: AUROC(adapted) - AUROC(control) per cell.
           --split selects the eval fold (family or family_era_matched); the
           adapt/embed phases always use --split's train side for --corpus-side
           train (eval-only re-runs may reuse one cache pair across folds).

Anti-leakage contract (see results/tta_family/design_note.md):
* adaptation consumes ONLY sequence strings from the chosen side;
  build_adaptation_corpus() takes a genome-id set, not the labels frame.
* --corpus-side train additionally asserts corpus ∩ opposite-side sequences
  = 0 (fail-closed) — the E3 inductive guarantee.
* sir labels are read only inside eval (train fit + test scoring); they never
  reach adapt/embed.
* the control arm is the identical pipeline with zero adaptation steps.

Hyperparameters carry explicit "design values" (设计值) — they are engineering
choices of this rescue experiment, not results. esmc-6b is gated behind
--allow-6b (GPU/MPS red line: never launch the formal 6B run casually).

Outputs under <out-root>/<run-name>/ (default root results/tta_family; E3 runs
pass --out-root results/domain_adapt; gitignored; sha256 in provenance.json).
This script never writes experiments/LOG.md and never touches git.

Usage (m4 smoke; esmc-300m weights in the HF cache):
  .venv/bin/python experiments/tta_family_adapt.py --model esmc-300m \
      --adapt-mode lora --adapt-steps 2 --batch-size 2 --models logreg \
      --seeds 42 --n-boot 200 --win-cells --run-name smoke300m_lora

Usage (E3 inductive domain adaptation, train-side corpus, win4070):
  .venv/bin/python experiments/tta_family_adapt.py --model esmc-600m \
      --corpus-side train --adapt-mode lora --adapt-steps 500 \
      --run-name formal600m_da_lora --out-root results/domain_adapt \
      --device cuda

Usage (m3 formal TTA, ONLY after the LoRA-6B queue reports ALL DONE):
  nohup python experiments/tta_family_adapt.py --model esmc-6b --allow-6b \
      --adapt-mode lora --run-name formal6b_lora \
      > logs/tta_family_formal6b.log 2>&1 &
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

_TORCH: dict = {}
_SCRIPTS: dict = {}

REPO = Path(__file__).resolve().parents[1]
if str(REPO / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO / "scripts"))

from amr_contract import read_fasta, sha256_file  # noqa: E402  (scripts/ path)

DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_SPLITS_DIRS = {
    "family": REPO / "data/processed/splits",
    "family_era_matched": REPO / "data/processed/splits_era_matched",
}
DEFAULT_VARIANTS = REPO / "data/processed/amrfinder_variants.csv"
DEFAULT_FASTA = REPO / "data/processed/allele_seqs.fa"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_OUT_ROOT = REPO / "results/tta_family"
ESM_REPO = Path.home() / "esm"

MODEL_REPOS = {
    "esmc-300m": "biohub/ESMC-300M",
    "esmc-600m": "biohub/ESMC-600M",
    "esmc-6b": "biohub/ESMC-6B",
}
ADAPT_MODES = ("full", "lora", "none")
ALL_PHASES = ("data", "adapt", "embed", "eval")
CLASSIFIER_CHOICES = ("logreg", "rf", "xgb")
DEFAULT_SEEDS = (42, 43, 44)
DEFAULT_N_BOOT = 10_000
SPLIT_CHOICES = ("family", "family_era_matched")
CORPUS_SIDES = ("test", "train")
SPLIT = "family"  # default eval fold (E2 TTA); E3 DA passes --split explicitly when needed

# The three pre-registered family-fold win cells (defining models) from
# scripts/embed_02_family_lofo_eval.py — used by --win-cells for a cheap readout.
WIN_CELLS = (
    ("Escherichia coli", "piperacillin/tazobactam", "logreg"),
    ("Escherichia coli", "ertapenem", "logreg"),
    ("Escherichia coli", "ceftazidime", "xgb"),
)

# ---------------------------------------------------------------- design values
# Every adaptation hyperparameter below is a DESIGN VALUE (设计值) of this
# rescue experiment, recorded verbatim into provenance.json. They are not
# results and were not tuned on the family test labels.
DESIGN = {
    "mlm_mask_rate": 0.15,        # Bernoulli mask over residue tokens (design)
    "adapt_steps": 100,           # optimizer steps over the tiny corpus (design)
    "batch_size": 8,              # sequences per MLM step; sampled with replacement
    "lr_full": 1e-5,              # full MLM continued training (design)
    "lr_lora": 1e-4,              # LoRA-MLM (design)
    "weight_decay": 0.01,         # AdamW, constant LR, no scheduler (design)
    "lora_rank": 8,
    "lora_alpha": 16,
    "lora_dropout": 0.0,
    "mlm_seed": 42,
    "mask_policy": "100% <mask> replacement of selected positions "
                   "(no 80/10/10 decoy schedule; design value)",
}


def _load_torch():
    """Lazy torch import: data/eval phases stay runnable without torch."""
    if "torch" not in _TORCH:
        import torch

        _TORCH["torch"] = torch
    return _TORCH["torch"]


def load_script(name: str):
    """Import another repo script by file path (16's kernel, 17b filter, ...)."""
    if name not in _SCRIPTS:
        scripts_dir = str(REPO / "scripts")
        if scripts_dir not in sys.path:
            sys.path.insert(0, scripts_dir)
        path = REPO / "scripts" / f"{name}.py"
        spec = importlib.util.spec_from_file_location(f"amr_{name}", path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        _SCRIPTS[name] = module
    return _SCRIPTS[name]


def kmer16():
    return load_script("16_kmer_baseline")


def alleles17b():
    return load_script("17b_embed_alleles")


def pool02():
    return load_script("embed_02_genome_pool")


def embed20():
    return load_script("20_embed_baseline")


def embed01():
    return load_script("embed_01_extract_esmc600m")


# ---------------------------------------------------------------- pure helpers


def parse_seeds(text: str) -> tuple[int, ...]:
    seeds = tuple(int(s) for s in text.split(",") if s.strip())
    if not seeds:
        raise ValueError("empty --seeds")
    return seeds


def parse_cells(text: str, win_cells: bool) -> list[tuple[str, str, str | None]]:
    """'Species|drug;...' -> [(species, drug, None)]; --win-cells -> WIN_CELLS."""
    if win_cells and text:
        raise ValueError("--win-cells conflicts with an explicit --cells list")
    if win_cells:
        return [(s, d, m) for s, d, m in WIN_CELLS]
    if not text:
        return []  # all cells
    out: list[tuple[str, str, str | None]] = []
    for chunk in text.split(";"):
        chunk = chunk.strip()
        if not chunk:
            continue
        if "|" not in chunk:
            raise ValueError(f"--cells entry must be 'Species|drug': {chunk!r}")
        species, drug = chunk.split("|", 1)
        out.append((species.strip(), drug.strip(), None))
    if not out:
        raise ValueError("empty --cells")
    return out


def resolve_device(spec: str):
    torch = _load_torch()
    if spec != "auto":
        return torch.device(spec)
    if torch.cuda.is_available():
        return torch.device("cuda")
    mps = getattr(torch.backends, "mps", None)
    if mps is not None and mps.is_available():
        return torch.device("mps")
    return torch.device("cpu")


def default_lr(mode: str, cli_lr: float | None) -> float:
    if cli_lr is not None:
        return float(cli_lr)
    return {"full": DESIGN["lr_full"], "lora": DESIGN["lr_lora"], "none": 0.0}[mode]


def format_fasta(records: dict[str, str], width: int = 60) -> str:
    lines = []
    for name, seq in records.items():
        lines.append(f">{name}")
        lines.extend(seq[i:i + width] for i in range(0, len(seq), width))
    return "\n".join(lines) + "\n"


def sequences_sha256(sequences: list[str]) -> str:
    h = hashlib.sha256()
    for seq in sequences:  # sorted-unique order enforced by caller
        h.update(seq.encode())
        h.update(b"\n")
    return h.hexdigest()


def build_adaptation_corpus(
    side_genomes: set[str],
    variants_rows: pd.DataFrame,
    fasta: dict[str, str],
    max_alleles: int | None = None,
    seed: int = 42,
    side: str = "test",
) -> tuple[dict[str, str], dict]:
    """Chosen-side protein-allele sequences -> deduplicated adaptation corpus.

    Takes a genome-id set (family-fold test side for E2 TTA, train side for E3
    domain adaptation), NEVER the labels frame or any sir column — this is the
    structural zero-label-leakage guarantee. ``variants_rows`` must already
    carry the canonical ``allele_id`` column (17b protein_allele_rows).
    Sequences are deduplicated (one representative allele id per unique
    sequence; design value: adaptation sees each distinct sequence once per
    epoch). ``max_alleles`` subsamples unique sequences with a seeded RNG
    (smoke runs only; formal runs use all). ``side`` only names the emitted
    stats keys (test -> E2 backward-compatible key names).
    """
    if side not in CORPUS_SIDES:
        raise ValueError(f"corpus side must be one of {CORPUS_SIDES}")
    if not side_genomes:
        raise ValueError("empty corpus genome set")
    rows = variants_rows[variants_rows["genome_id"].astype(str).isin(side_genomes)]
    if rows.empty:
        raise ValueError(f"no protein-allele rows for the family {side} genomes")
    allele_ids = sorted(set(rows["allele_id"].astype(str)))
    missing = [a for a in allele_ids if a not in fasta]
    if missing:
        raise ValueError(
            f"{side}-side alleles missing from FASTA ({len(missing)}): {missing[:10]}")
    by_seq: dict[str, str] = {}
    for allele in allele_ids:  # sorted -> deterministic representative choice
        seq = fasta[allele]
        by_seq.setdefault(seq, allele)
    seqs_sorted = sorted(by_seq)  # deterministic corpus order
    if max_alleles is not None:
        if max_alleles < 1:
            raise ValueError("--max-corpus-alleles must be >= 1")
        rng = np.random.default_rng(seed)
        if max_alleles < len(seqs_sorted):
            pick = rng.choice(len(seqs_sorted), size=max_alleles, replace=False)
            seqs_sorted = [seqs_sorted[i] for i in sorted(pick)]
    corpus = {by_seq[s]: s for s in seqs_sorted}
    # side-neutral keys always; E2-compatible aliases when side == "test"
    side_keys = {
        f"n_{side}_genomes": len(side_genomes),
        f"n_{side}_allele_rows": int(len(rows)),
        f"n_unique_{side}_allele_ids": len(allele_ids),
    }
    stats = {
        **side_keys,
        "corpus_side": side,
        "n_corpus_genomes": len(side_genomes),
        "n_unique_sequences": len(by_seq),
        "n_corpus_sequences": len(corpus),
        "corpus_subsampled": bool(max_alleles is not None and max_alleles < len(by_seq)),
        "corpus_sequence_sha256": sequences_sha256(
            [corpus[a] for a in sorted(corpus)]),
        "corpus_allele_ids": sorted(corpus),
        "sequence_length_min": min(len(s) for s in corpus.values()),
        "sequence_length_max": max(len(s) for s in corpus.values()),
    }
    return corpus, stats


def load_allele_cache(path: Path) -> tuple[list[str], np.ndarray, dict]:
    """npz written by this script: ids + embedding + fasta_sha + model/label."""
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(path)
    with np.load(path, allow_pickle=False) as data:
        ids = data["ids"].astype(str).tolist()
        embedding = data["embedding"].astype(np.float32)
        meta = {k: str(data[k]) for k in data.files if data[k].ndim == 0}
    if embedding.ndim != 2 or embedding.shape[0] != len(ids):
        raise ValueError(f"{path.name}: id/embedding shape mismatch")
    if len(set(ids)) != len(ids):
        raise ValueError(f"{path.name}: duplicate ids")
    if not np.isfinite(embedding).all():
        raise ValueError(f"{path.name}: non-finite embedding values")
    return ids, embedding, meta


def save_allele_cache(path: Path, ids: list[str], embedding: np.ndarray,
                      fasta_sha256: str, model: str, arm: str) -> None:
    if embedding.dtype != np.float32:
        raise ValueError("embedding must be float32")
    if embedding.shape != (len(ids), embedding.shape[1] if embedding.ndim == 2 else -1):
        raise ValueError("embedding/ids length mismatch")
    if not np.isfinite(embedding).all():
        raise ValueError("non-finite values in embedding")
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "wb") as fh:
        np.savez(
            fh,
            ids=np.asarray(ids, dtype=np.str_),
            embedding=embedding,
            fasta_sha256=np.str_(fasta_sha256),
            model=np.str_(model),
            arm=np.str_(arm),
        )
    tmp.replace(path)


def cache_matches_fasta(ids: list[str], meta: dict, fasta_ids: list[str],
                        fasta_sha256: str, expect_arm: str) -> None:
    """Fail-closed cache/fasta/arm consistency before the eval phase trusts it."""
    if ids != fasta_ids:
        raise ValueError(
            f"{expect_arm} cache id list does not match the FASTA allele list "
            f"(n_cache={len(ids)} n_fasta={len(fasta_ids)})")
    if meta.get("fasta_sha256", "") != fasta_sha256:
        raise ValueError(
            f"{expect_arm} cache fasta_sha256 mismatch "
            f"({meta.get('fasta_sha256', '')[:12]} != {fasta_sha256[:12]})")
    if meta.get("arm", "") != expect_arm:
        raise ValueError(
            f"cache arm label {meta.get('arm', '')!r} != expected {expect_arm!r}")


def atomic_write_json(path: Path, payload: dict) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    tmp.replace(path)


def git_commit() -> str:
    try:
        out = subprocess.run(
            ["git", "rev-parse", "--short", "HEAD"], cwd=str(REPO),
            capture_output=True, text=True, timeout=10)
        return out.stdout.strip() if out.returncode == 0 else "unknown"
    except Exception:
        return "unknown"


def artifact_ready(path: Path, force: bool) -> bool:
    """True when the artifact exists and may be skipped (resume semantics)."""
    if force or not path.exists() or path.stat().st_size == 0:
        return False
    print(f"[skip] {path.name} exists (resume; --force to redo)", flush=True)
    return True


# ------------------------------------------------------------- torch: adapt


def load_esmc(model_name: str, device, local_files_only: bool = True):
    """HF-style EsmcForMaskedLM + tokenizer via the official ~/esm checkout."""
    torch = _load_torch()
    if str(ESM_REPO) not in sys.path:
        sys.path.insert(0, str(ESM_REPO))
    from esm.models.esmc import EsmcForMaskedLM, EsmcTokenizer

    dtype = torch.bfloat16 if device.type in ("cuda", "mps") else torch.float32
    t0 = time.time()
    head = EsmcForMaskedLM.from_pretrained(
        MODEL_REPOS[model_name], device=str(device), dtype=dtype,
        local_files_only=local_files_only,
    ).eval()
    tok = EsmcTokenizer()
    print(f"[model] {model_name} -> {MODEL_REPOS[model_name]} device={device.type} "
          f"dtype={dtype} load={time.time() - t0:.1f}s", flush=True)
    return head, tok


def trunk_of(head):
    """Encoder trunk (hidden states) of an EsmcForMaskedLM build."""
    return getattr(head, "esmc", None) or getattr(head, "model", None) or head


def encode_seq(tok, seq: str) -> list[int]:
    return [int(i) for i in tok.encode(seq, add_special_tokens=True)]


def make_mlm_batch(tok, seqs: list[str], device, mask_rate: float, rng):
    """Pad one batch; Bernoulli-mask residues; labels = -100 except masked."""
    torch = _load_torch()
    eos_id = int(tok.eos_token_id)
    pad_id = int(getattr(tok, "pad_token_id", None) or eos_id)
    mask_id = int(tok.mask_token_id)
    encoded = [encode_seq(tok, s) for s in seqs]
    width = max(len(e) for e in encoded)
    input_ids = torch.full((len(encoded), width), pad_id, dtype=torch.long,
                           device=device)
    attn = torch.zeros((len(encoded), width), dtype=torch.long, device=device)
    labels = torch.full((len(encoded), width), -100, dtype=torch.long, device=device)
    n_masked_total = 0
    for i, e in enumerate(encoded):
        input_ids[i, :len(e)] = torch.tensor(e, dtype=torch.long, device=device)
        attn[i, :len(e)] = 1
        residues = [p for p in range(1, len(e) - 1)]  # drop cls/eos
        if not residues:
            raise ValueError("sequence with no residue tokens")
        mask_flags = [rng.random() < mask_rate for p in residues]
        if not any(mask_flags):
            mask_flags[rng.randrange(len(residues))] = True  # never a zero-loss step
        for p, flagged in zip(residues, mask_flags):
            if flagged:
                labels[i, p] = input_ids[i, p]
                input_ids[i, p] = mask_id
                n_masked_total += 1
    return input_ids, attn, labels, n_masked_total


def discover_lora_targets(head) -> list[str]:
    """Trunk nn.Linear module names (runtime discovery; lm_head excluded)."""
    torch = _load_torch()
    names = []
    for name, mod in head.named_modules():
        if isinstance(mod, torch.nn.Linear) and not name.startswith("lm_head"):
            names.append(name)
    return sorted(names)


def wrap_lora(head, target_names: list[str], rank: int, alpha: int, dropout: float):
    """Minimal in-repo LoRA: freeze base, wrap each target Linear.

    Returns (n_wrapped, trainable_param_count). Fused EsmcLayerNormLinear /
    EsmcLayerNormMLP projections are NOT wrapped in v1 (design limitation,
    recorded in the design note) — targets are plain nn.Linear modules only.
    """
    torch = _load_torch()
    nn = torch.nn
    for p in head.parameters():  # freeze the whole base; adapters unfreeze below
        p.requires_grad_(False)

    class LoRALinear(nn.Module):
        def __init__(self, base: nn.Linear, r: int, a: int, drop: float):
            super().__init__()
            self.base = base
            base.weight.requires_grad_(False)
            if base.bias is not None:
                base.bias.requires_grad_(False)
            self.rank = r
            self.scale = a / r
            self.lora_a = nn.Parameter(
                torch.empty(r, base.in_features, device=base.weight.device,
                            dtype=torch.float32))
            self.lora_b = nn.Parameter(
                torch.zeros(base.out_features, r, device=base.weight.device,
                            dtype=torch.float32))
            nn.init.kaiming_uniform_(self.lora_a, a=5 ** 0.5)
            self.drop = nn.Dropout(drop) if drop > 0 else nn.Identity()

        def forward(self, x):
            out = self.base(x)
            lora = self.drop(x).float() @ self.lora_a.t() @ self.lora_b.t()
            return out + (lora * self.scale).to(out.dtype)

    modules = dict(head.named_modules())
    n_wrapped = 0
    for name in target_names:
        parts = name.split(".")
        parent = head
        for part in parts[:-1]:
            parent = getattr(parent, part)
        setattr(parent, parts[-1], LoRALinear(
            modules[name], rank, alpha, dropout))
        n_wrapped += 1
    trainable = sum(p.numel() for p in head.parameters() if p.requires_grad)
    return n_wrapped, trainable


def adapt_mlm(head, tok, corpus_seqs: list[str], steps: int, batch_size: int,
              lr: float, weight_decay: float, mask_rate: float, seed: int,
              device) -> dict:
    """k steps of MLM continued training; respects the caller's freeze state."""
    torch = _load_torch()
    trainable = [p for p in head.parameters() if p.requires_grad]
    if not trainable:
        raise RuntimeError(
            "no trainable parameters (full mode must unfreeze; LoRA mode must "
            "wrap adapters first)")
    opt = torch.optim.AdamW(trainable, lr=lr, weight_decay=weight_decay)
    rng = np.random.default_rng(seed)
    torch.manual_seed(seed)
    losses: list[float] = []
    n_masked_total = 0
    head.train()
    t0 = time.time()
    for step in range(steps):
        idx = rng.integers(0, len(corpus_seqs), size=batch_size)
        seqs = [corpus_seqs[i] for i in idx]
        input_ids, attn, labels, n_masked = make_mlm_batch(
            tok, seqs, device, mask_rate, rng)
        n_masked_total += n_masked
        opt.zero_grad(set_to_none=True)
        out = head(input_ids=input_ids, attention_mask=attn, labels=labels,
                   return_dict=True)
        loss = out.loss
        if loss is None or not torch.isfinite(loss):
            raise RuntimeError(f"non-finite MLM loss at step {step}")
        loss.backward()
        opt.step()
        losses.append(float(loss.detach().float().cpu()))
        if step % max(1, steps // 10) == 0 or step == steps - 1:
            print(f"[adapt] step {step + 1}/{steps} loss={losses[-1]:.4f} "
                  f"masked={n_masked}", flush=True)
    head.eval()
    return {
        "steps": steps,
        "batch_size": batch_size,
        "lr": lr,
        "weight_decay": weight_decay,
        "mask_rate": mask_rate,
        "mlm_seed": seed,
        "n_masked_positions_total": n_masked_total,
        "loss_first": losses[0] if losses else None,
        "loss_last": losses[-1] if losses else None,
        "loss_curve": losses,
        "wall_s": round(time.time() - t0, 1),
        "corpus_sequences_used": len(corpus_seqs),
    }


# ------------------------------------------------------------ torch: embed


def embed_alleles(head, tok, records: dict[str, str], ids: list[str],
                  batch_size: int, device) -> np.ndarray:
    """(n, hidden) mean-pooled residue embeddings of the trunk (embed_01 contract)."""
    torch = _load_torch()
    m01 = embed01()
    trunk = trunk_of(head)
    cls_id = int(tok.cls_token_id)
    eos_id = int(tok.eos_token_id)
    pad_id = int(getattr(tok, "pad_token_id", None) or eos_id)
    chunks: list[np.ndarray] = []
    with torch.no_grad():
        for start in range(0, len(ids), batch_size):
            batch_ids = ids[start:start + batch_size]
            seqs = [records[i] for i in batch_ids]
            encoded = [encode_seq(tok, s) for s in seqs]
            width = max(len(e) for e in encoded)
            input_ids = torch.full((len(encoded), width), pad_id,
                                   dtype=torch.long, device=device)
            for i, e in enumerate(encoded):
                input_ids[i, :len(e)] = torch.tensor(e, dtype=torch.long,
                                                     device=device)
            lengths = [len(e) for e in encoded]
            mask_np = m01.residue_pool_mask(
                lengths, width, strip_cls=encoded[0][0] == cls_id,
                strip_eos=all(e[-1] == eos_id for e in encoded))
            attn = torch.tensor(
                [[1] * L + [0] * (width - L) for L in lengths],
                dtype=torch.long, device=device)
            hidden = trunk(input_ids=input_ids, attention_mask=attn
                           ).last_hidden_state
            pool = torch.from_numpy(mask_np).to(device=hidden.device,
                                                dtype=hidden.dtype)
            pooled = (hidden.float() * pool.unsqueeze(-1)).sum(dim=1) \
                / pool.sum(dim=1, keepdim=True)
            chunks.append(pooled.cpu().numpy().astype(np.float32))
            print(f"[embed] {start + len(batch_ids)}/{len(ids)}", flush=True)
    return np.concatenate(chunks, axis=0) if chunks else np.zeros((0, 0), np.float32)


# ------------------------------------------------------------------- phases


def phase_data(args, out_dir: Path) -> dict:
    """Verify the frozen split; write the unlabeled chosen-side corpus."""
    m16 = kmer16()
    m17 = alleles17b()
    labels, _ = m16.split_module().load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    split_npz = args.splits_dir / (args.split + ".npz")
    sp, contract = m16.verified_split(split_npz, labels, label_sha)
    if contract.get("split") != args.split:
        raise ValueError(f"expected {args.split} split, got {contract.get('split')}")

    test_genomes = set(labels.iloc[sp["test_idx"]].genome_id.astype(str))
    train_genomes = set(labels.iloc[sp["train_idx"]].genome_id.astype(str))
    if test_genomes & train_genomes:
        raise ValueError("genome leakage between family train and test sides")

    side = args.corpus_side
    side_genomes = test_genomes if side == "test" else train_genomes
    other_genomes = train_genomes if side == "test" else test_genomes

    fasta_path = args.fasta
    if not fasta_path.is_file():
        raise SystemExit(f"FASTA not found: {fasta_path}")
    fasta = read_fasta(fasta_path)
    variants = pd.read_csv(args.variants, dtype=str, keep_default_na=False)
    rows = m17.protein_allele_rows(variants)

    corpus, stats = build_adaptation_corpus(
        side_genomes, rows, fasta,
        max_alleles=args.max_corpus_alleles, seed=DESIGN["mlm_seed"], side=side)

    # cross-side support check. For the E2 test-side corpus the train overlap is
    # recorded, never acted upon (unlabeled test sequences remain protocol-legal
    # either way). For the E3 train-side corpus the opposite side IS the test
    # side — zero sequence contact is the inductive guarantee and fails closed.
    other_alleles = set(
        rows[rows["genome_id"].astype(str).isin(other_genomes)]["allele_id"].astype(str))
    other_seqs = {fasta[a] for a in other_alleles if a in fasta}
    n_shared_alleles = len(other_alleles & set(stats["corpus_allele_ids"]))
    n_shared_seqs = len(set(corpus.values()) & other_seqs)
    stats["n_allele_ids_shared_across_sides"] = n_shared_alleles
    stats["n_sequences_shared_with_opposite_side"] = n_shared_seqs
    stats["n_opposite_unique_allele_ids"] = len(other_alleles)
    stats["n_opposite_unique_sequences"] = len(other_seqs)
    if side == "train" and n_shared_seqs > 0:
        raise ValueError(
            f"inductive corpus breach: {n_shared_seqs} train-corpus sequence(s) "
            "also appear on the test side (zero test-sequence contact required)")
    if side == "train" and n_shared_alleles > 0:
        raise ValueError(
            f"inductive corpus breach: {n_shared_alleles} corpus allele id(s) "
            "shared with the test side")

    fasta_sha = sha256_file(fasta_path)
    stats.update({
        "labels_sha256": label_sha,
        "split_npz_sha256": sha256_file(split_npz),
        "variants_sha256": sha256_file(args.variants),
        "fasta_sha256": fasta_sha,
        "family_policy": contract.get("family_policy", ""),
        "group_key": contract.get("group_key", ""),
        "adaptation_input": (
            "unlabeled train-side protein-allele sequences only"
            if side == "train" else
            "unlabeled test-side protein-allele sequences only"),
        "sir_column_read": False,
    })

    corpus_fa = out_dir / "corpus.fa"
    if not artifact_ready(corpus_fa, args.force):
        out_dir.mkdir(parents=True, exist_ok=True)
        corpus_fa.write_text(format_fasta(corpus))
    atomic_write_json(out_dir / "corpus.json", stats)
    print(f"[data] corpus side={side} sequences={stats['n_corpus_sequences']} "
          f"(unique {side} alleles={stats[f'n_unique_{side}_allele_ids']}) "
          f"{side} genomes={stats[f'n_{side}_genomes']} "
          f"shared_test_seqs={n_shared_seqs}", flush=True)
    return {"corpus": stats, "fasta_sha256": fasta_sha,
            "labels_sha256": label_sha,
            "split": {k: contract.get(k) for k in
                      ("split", "family_policy", "group_key", "labels_sha256",
                       "arrays_sha256") if k in contract}}


def _check_allow_6b(model: str, allow: bool) -> None:
    if model == "esmc-6b" and not allow:
        raise SystemExit(
            "[abort] esmc-6b requires --allow-6b (red line: the formal 6B run "
            "must wait for the m3 LoRA-6B queue to finish; queue command:\n"
            "  nohup .venv/bin/python experiments/tta_family_adapt.py "
            "--model esmc-6b --allow-6b --adapt-mode lora "
            "--run-name formal6b_lora > logs/tta_family_formal6b.log 2>&1 &\n"
            "or use esmc-300m/600m for local smoke tests)")


def phase_adapt_embed(args, out_dir: Path, corpus_fa: Path) -> dict:
    """One process: embed control -> adapt in-place -> embed adapted.

    Control embeddings are taken BEFORE adaptation so both modes (full/lora)
    share one code path; LoRA only adds adapters, full mode changes weights.
    """
    _load_torch()  # fail fast on a torch-less interpreter before any load
    device = resolve_device(args.device)
    fasta = read_fasta(args.fasta)
    fasta_ids = sorted(fasta)
    fasta_sha = sha256_file(args.fasta)
    corpus = read_fasta(corpus_fa)
    corpus_seqs = [corpus[a] for a in sorted(corpus)]

    head, tok = load_esmc(args.model, device, local_files_only=not args.no_local_files_only)

    cache_control = out_dir / "allele_embeddings_control.npz"
    cache_adapted = out_dir / "allele_embeddings_adapted.npz"
    adapt_meta: dict = {"adapt_mode": args.adapt_mode,
                        "skipped": args.adapt_mode == "none"}
    t_embed = time.time()

    if artifact_ready(cache_control, args.force):
        ids_c, _, meta_c = load_allele_cache(cache_control)
        cache_matches_fasta(ids_c, meta_c, fasta_ids, fasta_sha, "control")
    else:
        emb = embed_alleles(head, tok, fasta, fasta_ids, args.embed_batch_size,
                            device)
        save_allele_cache(cache_control, fasta_ids, emb, fasta_sha, args.model,
                          "control")
        print(f"[embed] control cache -> {cache_control.name} "
              f"{emb.shape} ({time.time() - t_embed:.1f}s)", flush=True)

    if args.adapt_mode != "none":
        lr = default_lr(args.adapt_mode, args.lr)
        if args.adapt_mode == "full":
            for p in head.parameters():
                p.requires_grad_(True)
            n_wrapped, trainable = 0, sum(p.numel() for p in head.parameters())
        else:
            targets = discover_lora_targets(head)
            if not targets:
                raise RuntimeError("LoRA target discovery found no nn.Linear modules")
            n_wrapped, trainable = wrap_lora(
                head, targets, args.lora_rank, args.lora_alpha, DESIGN["lora_dropout"])
            adapt_meta["lora_targets"] = targets
        adapt_meta.update({
            "lora_wrapped_modules": n_wrapped,
            "trainable_params": int(trainable),
            "weight_decay": DESIGN["weight_decay"],
            "mask_policy": DESIGN["mask_policy"],
            **adapt_mlm(
                head, tok, corpus_seqs,
                steps=args.adapt_steps, batch_size=args.batch_size, lr=lr,
                weight_decay=DESIGN["weight_decay"],
                mask_rate=args.mlm_mask_rate, seed=args.mlm_seed, device=device),
        })
    else:
        print("[adapt] mode=none — control-only run (unadapted backbone)",
              flush=True)

    if artifact_ready(cache_adapted, args.force):
        ids_a, _, meta_a = load_allele_cache(cache_adapted)
        cache_matches_fasta(ids_a, meta_a, fasta_ids, fasta_sha, "adapted")
    else:
        t_embed = time.time()
        emb = embed_alleles(head, tok, fasta, fasta_ids, args.embed_batch_size,
                            device)
        save_allele_cache(cache_adapted, fasta_ids, emb, fasta_sha, args.model,
                          "adapted")
        print(f"[embed] adapted cache -> {cache_adapted.name} "
              f"{emb.shape} ({time.time() - t_embed:.1f}s)", flush=True)

    atomic_write_json(out_dir / "adapt_meta.json", adapt_meta)
    return {"adapt": adapt_meta,
            "caches": {"control": str(cache_control), "adapted": str(cache_adapted)}}


def _cell_indices(labels, sp, species: str, drug: str):
    cells = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
    tr = sp["train_idx"][np.isin(sp["train_idx"], cells)]
    te = sp["test_idx"][np.isin(sp["test_idx"], cells)]
    return tr, te


def phase_eval(args, out_dir: Path, control_npz: Path, adapted_npz: Path) -> dict:
    """Frozen-split classification, both arms, paired grouped bootstrap."""
    from sklearn.feature_extraction import DictVectorizer

    m16 = kmer16()
    m17 = alleles17b()
    m02 = pool02()
    m20 = embed20()
    labels, _ = m16.split_module().load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    split_npz = args.splits_dir / (args.split + ".npz")
    sp, contract = m16.verified_split(split_npz, labels, label_sha)
    if contract.get("split") != args.split:
        raise ValueError(f"expected {args.split} split, got {contract.get('split')}")

    fasta = read_fasta(args.fasta)
    fasta_ids = sorted(fasta)
    fasta_sha = sha256_file(args.fasta)
    ids_c, emb_c, meta_c = load_allele_cache(control_npz)
    ids_a, emb_a, meta_a = load_allele_cache(adapted_npz)
    cache_matches_fasta(ids_c, meta_c, fasta_ids, fasta_sha, "control")
    cache_matches_fasta(ids_a, meta_a, fasta_ids, fasta_sha, "adapted")

    variants = pd.read_csv(args.variants, dtype=str, keep_default_na=False)
    rows = m17.protein_allele_rows(variants)
    pairs = list(zip(rows["genome_id"].astype(str), rows["allele_id"].astype(str),
                     strict=True))
    universe = sorted(set(labels.genome_id.astype(str)))
    pool_c = m02.pool_genome_features(ids_c, emb_c, pairs, universe)
    pool_a = m02.pool_genome_features(ids_a, emb_a, pairs, universe)
    lookup_c = {g: pool_c["features"][i] for i, g in enumerate(pool_c["genome_ids"])}
    lookup_a = {g: pool_a["features"][i] for i, g in enumerate(pool_a["genome_ids"])}

    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    records = m16.feature_records(inventory)

    wanted = parse_cells(args.cells, args.win_cells)
    models = tuple(m.strip() for m in args.models.split(",") if m.strip())
    if set(models) - set(CLASSIFIER_CHOICES):
        raise ValueError(f"--models must be within {CLASSIFIER_CHOICES}")
    seeds = parse_seeds(args.seeds)

    if wanted:
        cell_iter = []
        for species, drug, model in wanted:
            cell_iter.append((species, drug, model))
    else:
        cell_iter = [(s, d, None) for s in sorted(labels.species.unique())
                     for d in sorted(labels.drug.unique())]

    summary_rows: list[dict] = []
    delta_rows: list[dict] = []
    for species, drug, model_hint in cell_iter:
        tr, te = _cell_indices(labels, sp, species, drug)
        if len(tr) == 0 and len(te) == 0 and not wanted:
            continue  # all-cells mode skips empty combinations silently
        y_tr = labels.iloc[tr].sir.eq("R").to_numpy(dtype=int)
        y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
        base = {
            "split": args.split, "species": species, "drug": drug,
            "n_train": int(len(tr)), "n_test": int(len(te)),
            "n_train_R": int(y_tr.sum()), "n_test_R": int(y_te.sum()),
            "n_test_S": int(len(te) - y_te.sum()),
            "bootstrap_unit": contract.get("group_key", ""),
            "labels_sha256": label_sha, "seeds": args.seeds,
            "n_boot": int(args.n_boot),
        }
        cell_models = ((model_hint,) if model_hint else models)
        for model in cell_models:
            if len(tr) == 0 or len(te) == 0 or len(set(y_tr)) < 2:
                for variant in ("presence", "embedding_control", "embedding_adapted"):
                    summary_rows.append({**base, "model": model, "variant": variant,
                                         "auroc": float("nan"),
                                         "status": "UNAVAILABLE_CLASS_COUNTS"})
                delta_rows.append({**base, "model": model,
                                   "delta_auroc_adapted_vs_control": float("nan"),
                                   "delta_ci_lo": float("nan"),
                                   "delta_ci_hi": float("nan"),
                                   "n_boot_valid": 0,
                                   "status": "UNAVAILABLE_CLASS_COUNTS"})
                continue
            tr_genomes = labels.iloc[tr].genome_id.tolist()
            te_genomes = labels.iloc[te].genome_id.tolist()
            groups = sp["group_ids"][te]

            # presence: fit once per (cell, model); invariant to adaptation
            vec = DictVectorizer(sparse=True)
            x_p_tr = vec.fit_transform([records.get(g, {}) for g in tr_genomes])
            x_p_te = vec.transform([records.get(g, {}) for g in te_genomes])
            if x_p_tr.shape[1] == 0:
                for variant in ("presence", "embedding_control", "embedding_adapted"):
                    summary_rows.append({**base, "model": model, "variant": variant,
                                         "auroc": float("nan"),
                                         "status": "NO_PRESENCE_FEATURES"})
                delta_rows.append({**base, "model": model,
                                   "delta_auroc_adapted_vs_control": float("nan"),
                                   "delta_ci_lo": float("nan"),
                                   "delta_ci_hi": float("nan"),
                                   "n_boot_valid": 0,
                                   "status": "NO_PRESENCE_FEATURES"})
                continue
            scores_p = m16._seed_scores(model, x_p_tr, y_tr, x_p_te, seeds)
            mean_p = np.mean(np.stack(scores_p), axis=0)

            arm_scores: dict[str, np.ndarray] = {}
            for tag, lookup in (("embedding_control", lookup_c),
                                ("embedding_adapted", lookup_a)):
                x_e_tr, _ = m20.feature_matrix(lookup, tr_genomes)
                x_e_te, _ = m20.feature_matrix(lookup, te_genomes)
                scores_e = m16._seed_scores(model, x_e_tr, y_tr, x_e_te, seeds)
                arm_scores[tag] = np.mean(np.stack(scores_e), axis=0)

            status = "OK" if len(set(y_te)) == 2 else "SINGLE_CLASS_TEST"
            auroc_p = float(m16.metric_fn("auroc", y_te, mean_p))
            summary_rows.append({**base, "model": model, "variant": "presence",
                                 "auroc": auroc_p, "status": status})
            aurocs: dict[str, float] = {}
            for tag, mean_e in arm_scores.items():
                aurocs[tag] = float(m16.metric_fn("auroc", y_te, mean_e))
                summary_rows.append({**base, "model": model, "variant": tag,
                                     "auroc": aurocs[tag], "status": status})
            info_c: dict = {}
            point, lo, hi = m16.paired_bootstrap_delta(
                y_te, arm_scores["embedding_adapted"],
                arm_scores["embedding_control"], "auroc",
                n_boot=args.n_boot, seed=m16.BOOT_SEED, groups=groups, info=info_c)
            info_p1: dict = {}
            p1, lo1, hi1 = m16.paired_bootstrap_delta(
                y_te, arm_scores["embedding_control"], mean_p, "auroc",
                n_boot=args.n_boot, seed=m16.BOOT_SEED, groups=groups, info=info_p1)
            info_p2: dict = {}
            p2, lo2, hi2 = m16.paired_bootstrap_delta(
                y_te, arm_scores["embedding_adapted"], mean_p, "auroc",
                n_boot=args.n_boot, seed=m16.BOOT_SEED, groups=groups, info=info_p2)
            delta_rows.append({
                **base, "model": model, "status": status,
                "auroc_control": aurocs["embedding_control"],
                "auroc_adapted": aurocs["embedding_adapted"],
                "auroc_presence": auroc_p,
                "delta_auroc_adapted_vs_control": float(point),
                "delta_ci_lo": float(lo), "delta_ci_hi": float(hi),
                "n_boot_valid": int(info_c.get("n_boot_valid", 0)),
                "delta_control_vs_presence": float(p1),
                "control_vs_presence_ci_lo": float(lo1),
                "control_vs_presence_ci_hi": float(hi1),
                "delta_adapted_vs_presence": float(p2),
                "adapted_vs_presence_ci_lo": float(lo2),
                "adapted_vs_presence_ci_hi": float(hi2),
            })
            print(f"[eval] {species}/{drug} x{model}: "
                  f"control={aurocs['embedding_control']:.4f} "
                  f"adapted={aurocs['embedding_adapted']:.4f} "
                  f"delta={float(point):+.4f} "
                  f"[{float(lo):+.4f}, {float(hi):+.4f}]", flush=True)

    summary = pd.DataFrame(summary_rows)
    deltas = pd.DataFrame(delta_rows)
    summary_path = out_dir / "summary.csv"
    delta_path = out_dir / "paired_delta.csv"
    for path, frame in ((summary_path, summary), (delta_path, deltas)):
        tmp = path.with_name(path.name + ".tmp")
        frame.to_csv(tmp, index=False)
        tmp.replace(path)
    print(f"[eval] wrote {len(summary)} summary rows and {len(deltas)} delta rows "
          f"to {out_dir}", flush=True)
    return {"n_summary_rows": int(len(summary)), "n_delta_rows": int(len(deltas)),
            "summary_csv_sha256": sha256_file(summary_path),
            "paired_delta_csv_sha256": sha256_file(delta_path),
            "models": args.models, "seeds": args.seeds, "n_boot": args.n_boot,
            "cells": args.cells or "all",
            "win_cells": args.win_cells}


# --------------------------------------------------------------------- main


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    p.add_argument("--split", default=SPLIT, choices=SPLIT_CHOICES,
                   help="frozen eval fold (family=E2 default; "
                        "family_era_matched for the era-matched readout)")
    p.add_argument("--splits-dir", type=Path, default=None,
                   help="default: canonical frozen dir for --split "
                        "(splits/ or splits_era_matched/)")
    p.add_argument("--corpus-side", default="test", choices=CORPUS_SIDES,
                   help="adaptation corpus side: test (E2 transductive TTA) "
                        "or train (E3 inductive domain adaptation; asserts "
                        "zero test-sequence contact)")
    p.add_argument("--variants", type=Path, default=DEFAULT_VARIANTS)
    p.add_argument("--fasta", type=Path, default=DEFAULT_FASTA)
    p.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    p.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    p.add_argument("--run-name", default=None,
                   help="default: <model>_<mode>_s<steps>_<timestamp>")
    p.add_argument("--phase", default=",".join(ALL_PHASES),
                   help=f"comma list from {{{','.join(ALL_PHASES)}}}; "
                        "data alone, or eval alone (with --*-allele-npz), "
                        "or a full prefix data[,adapt[,embed[,eval]]]")
    p.add_argument("--model", default="esmc-300m", choices=sorted(MODEL_REPOS))
    p.add_argument("--allow-6b", action="store_true",
                   help="explicit gate for the formal ESMC-6B run (red line)")
    p.add_argument("--no-local-files-only", action="store_true",
                   help="allow hub download if weights are not cached")
    p.add_argument("--adapt-mode", default="lora", choices=ADAPT_MODES)
    p.add_argument("--adapt-steps", type=int, default=DESIGN["adapt_steps"])
    p.add_argument("--mlm-mask-rate", type=float, default=DESIGN["mlm_mask_rate"])
    p.add_argument("--lr", type=float, default=None,
                   help="AdamW lr; default 1e-5 (full) / 1e-4 (lora)")
    p.add_argument("--batch-size", type=int, default=DESIGN["batch_size"])
    p.add_argument("--mlm-seed", type=int, default=DESIGN["mlm_seed"])
    p.add_argument("--lora-rank", type=int, default=DESIGN["lora_rank"])
    p.add_argument("--lora-alpha", type=int, default=DESIGN["lora_alpha"])
    p.add_argument("--max-corpus-alleles", type=int, default=None,
                   help="subsample unique corpus sequences (smoke only)")
    p.add_argument("--embed-batch-size", type=int, default=16)
    p.add_argument("--device", default="auto")
    p.add_argument("--cells", default="",
                   help="'Species|drug;Species|drug' or empty = all cells")
    p.add_argument("--win-cells", action="store_true",
                   help="only the 3 pre-registered family win cells")
    p.add_argument("--models", default=",".join(CLASSIFIER_CHOICES))
    p.add_argument("--seeds", default=",".join(str(s) for s in DEFAULT_SEEDS))
    p.add_argument("--n-boot", type=int, default=DEFAULT_N_BOOT)
    p.add_argument("--control-allele-npz", type=Path, default=None,
                   help="eval-phase override for the control embedding cache")
    p.add_argument("--adapted-allele-npz", type=Path, default=None,
                   help="eval-phase override for the adapted embedding cache")
    p.add_argument("--force", action="store_true",
                   help="redo phases whose outputs already exist")
    return p


def resolve_phases(text: str) -> list[str]:
    phases = [x.strip() for x in text.split(",") if x.strip()]
    if not phases or any(p not in ALL_PHASES for p in phases):
        raise ValueError(f"--phase must be a comma list within {ALL_PHASES}")
    if "embed" in phases and "adapt" in phases and phases.index("embed") < phases.index("adapt"):
        raise ValueError("--phase order must be data,adapt,embed,eval")
    if "embed" in phases and "adapt" not in phases:
        raise ValueError(
            "--phase embed requires adapt in the same run (adapted weights are "
            "in-memory); for precomputed caches use --phase eval with "
            "--control-allele-npz/--adapted-allele-npz")
    return phases


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    _check_allow_6b(args.model, args.allow_6b)
    phases = resolve_phases(args.phase)
    if args.adapt_steps < 1 and "adapt" in phases:
        raise ValueError("--adapt-steps must be >= 1")
    if not 0.0 < args.mlm_mask_rate <= 1.0:
        raise ValueError("--mlm-mask-rate must be in (0, 1]")
    if args.n_boot < 1:
        raise ValueError("--n-boot must be >= 1")
    for path, name in ((args.labels, "--labels"), (args.variants, "--variants"),
                       (args.fasta, "--fasta"), (args.inventory, "--inventory")):
        if not path.is_file():
            raise SystemExit(f"missing required input ({name}): {path}")
    if args.splits_dir is None:
        args.splits_dir = DEFAULT_SPLITS_DIRS[args.split]
    split_npz = args.splits_dir / (args.split + ".npz")
    if not split_npz.is_file():
        raise SystemExit(f"missing frozen split: {split_npz}")

    run_name = args.run_name or (
        f"{args.model}_{args.adapt_mode}_s{args.adapt_steps}_"
        f"{time.strftime('%Y%m%d_%H%M%S')}")
    out_dir = args.out_root / run_name
    out_dir.mkdir(parents=True, exist_ok=True)

    experiment = (
        "tta_family_adapt (stage-E transductive rescue)"
        if args.corpus_side == "test" else
        "tta_family_adapt (stage-E3 inductive domain adaptation)")
    provenance: dict = {
        "experiment": experiment,
        "split": args.split,
        "corpus_side": args.corpus_side,
        "run_name": run_name,
        "out_dir": str(out_dir),
        "phases": phases,
        "model": args.model,
        "model_repo": MODEL_REPOS[args.model],
        "allow_6b": bool(args.allow_6b),
        "device": args.device,
        "git_commit": git_commit(),
        "hyperparameters": {
            "adapt_mode": args.adapt_mode,
            "adapt_steps": args.adapt_steps,
            "mlm_mask_rate": args.mlm_mask_rate,
            "lr": default_lr(args.adapt_mode, args.lr),
            "lr_is_design_value": args.lr is None,
            "batch_size": args.batch_size,
            "mlm_seed": args.mlm_seed,
            "lora_rank": args.lora_rank,
            "lora_alpha": args.lora_alpha,
            "weight_decay": DESIGN["weight_decay"],
            "mask_policy": DESIGN["mask_policy"],
            "note": "all adaptation hyperparameters are design values (设计值); "
                    "no tuning against family test labels",
        },
        "inputs": {
            "labels": {"path": str(args.labels), "sha256": sha256_file(args.labels)},
            "split_npz": {"path": str(split_npz), "sha256": sha256_file(split_npz)},
            "variants": {"path": str(args.variants), "sha256": sha256_file(args.variants)},
            "fasta": {"path": str(args.fasta), "sha256": sha256_file(args.fasta)},
            "inventory": {"path": str(args.inventory),
                          "sha256": sha256_file(args.inventory)},
        },
        "anti_leakage": {
            "adaptation_uses_labels": False,
            "adaptation_corpus": (
                "family-fold train-side protein-allele sequences only "
                "(unlabeled; zero test-sequence contact asserted fail-closed; "
                "build_adaptation_corpus never sees the labels frame)"
                if args.corpus_side == "train" else
                "family-fold test-side protein-allele sequences "
                "(unlabeled; build_adaptation_corpus never sees "
                "the labels frame)"),
            "sir_read_scope": "eval phase only (train fit + test scoring)",
            "control_arm": "identical pipeline with zero adaptation steps "
                           "(unadapted backbone embeddings)",
        },
        "control_arm_note": "presence features are fit once per cell and reused "
                            "across variants (adaptation cannot change them)",
    }

    if phases == ["data"]:
        provenance.update(phase_data(args, out_dir))
        atomic_write_json(out_dir / "provenance.json", provenance)
        return 0

    if "data" in phases:
        provenance.update(phase_data(args, out_dir))

    if "adapt" in phases:
        corpus_fa = out_dir / "corpus.fa"
        if not corpus_fa.is_file():
            if "data" in phases:
                raise SystemExit(f"corpus.fa missing after data phase: {corpus_fa}")
            phase_data(args, out_dir)  # resume: rebuild corpus from frozen inputs
        if not corpus_fa.is_file():
            raise SystemExit(f"corpus.fa not found: {corpus_fa}")
        provenance.update(phase_adapt_embed(args, out_dir, corpus_fa))

    if "eval" in phases and "adapt" in phases:
        # xgboost + torch segfault in one process (libomp clash on macOS); the
        # eval phase is torch-free, so re-exec it in a fresh interpreter.
        atomic_write_json(out_dir / "provenance.json", provenance)
        cmd = [sys.executable, str(Path(__file__).resolve()),
               *sys.argv[1:], "--phase", "eval", "--run-name", run_name]
        print(f"[eval] re-exec in a fresh interpreter (torch/xgb separation): "
              f"{' '.join(cmd[1:4])} ... --phase eval", flush=True)
        raise SystemExit(subprocess.run(cmd, cwd=str(REPO)).returncode)

    if "eval" in phases:
        # standalone eval: re-attach the on-disk fragments of earlier phases
        for frag_name, key in (("corpus.json", "corpus"),
                               ("adapt_meta.json", "adapt")):
            frag = out_dir / frag_name
            if frag.is_file():
                provenance[key] = json.loads(frag.read_text())
        control_npz = args.control_allele_npz or out_dir / "allele_embeddings_control.npz"
        adapted_npz = args.adapted_allele_npz or out_dir / "allele_embeddings_adapted.npz"
        for path, tag in ((control_npz, "control"), (adapted_npz, "adapted")):
            if not Path(path).is_file():
                raise SystemExit(
                    f"{tag} embedding cache not found: {path} "
                    "(run --phase adapt,embed first or pass --*-allele-npz)")
        provenance["eval"] = phase_eval(args, out_dir, Path(control_npz),
                                        Path(adapted_npz))

    atomic_write_json(out_dir / "provenance.json", provenance)
    digest = sha256_file(out_dir / "provenance.json")
    print(f"[done] provenance -> {out_dir / 'provenance.json'} sha256={digest[:12]}",
          flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
