#!/usr/bin/env python3
"""ESMC-600M mean-pool embeddings for allele_seqs.fa -> results cache (contract).

Stage-4 pLM half: batch-encode every protein allele in the input FASTA with
biohub/ESMC-600M and mean-pool residue tokens (CLS/EOS excluded) to a
1152-dim float32 vector per sequence. Output npz stores ids + embedding +
sha256 of the input FASTA plus model/pooling labels — the embedding cache
contract from AGENTS.md (swap model/layer => swap filename, downstream only
reads the cache).

Device: cuda (bf16) preferred, then mps (bf16), then cpu (fp32); batch size
adapts to device memory — RTX 4070 8G -> batch 16. Resume: an existing cache
with matching FASTA sha256 and identical id list is skipped unless --force.
Subsets via --limit / --ids-file (one id per line, '#' comments allowed).

torch loads lazily (same pattern as zs_01_masked_marginal) so the pure
helpers stay importable/testable in torch-less environments.

Usage (repo root): .venv/bin/python scripts/embed_01_extract_esmc600m.py
"""
from __future__ import annotations

import argparse
import functools
import sys
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from amr_contract import read_fasta, sha256_file

if TYPE_CHECKING:
    pass

_TORCH: dict = {}

REPO = Path(__file__).resolve().parents[1]
DEFAULT_FASTA = REPO / "data/processed/allele_seqs.fa"
DEFAULT_OUT = REPO / "results/embeddings/esmc600m_allele.npz"
ESM_REPO = Path.home() / "esm"
ESMC_REPO = "biohub/ESMC-600M"
EMBED_DIM = 1152


def _load_torch():
    """Lazy torch import: pure-logic helpers stay importable without it."""
    if "torch" not in _TORCH:
        import torch

        _TORCH["torch"] = torch
    return _TORCH["torch"]


def _lazy_no_grad(fn):
    @functools.wraps(fn)
    def wrapper(*args, **kwargs):
        torch = _load_torch()
        with torch.no_grad():
            return fn(*args, **kwargs)

    return wrapper


# ------------------------------------------------------------- pure helpers


def auto_device(cuda_available: bool, mps_available: bool) -> str:
    """cuda > mps > cpu."""
    if cuda_available:
        return "cuda"
    if mps_available:
        return "mps"
    return "cpu"


def pick_dtype_str(device_type: str) -> str:
    """bf16 on accelerators, fp32 on cpu (bf16 matmul on cpu is not a win)."""
    return "float32" if device_type == "cpu" else "bfloat16"


def auto_batch_size(device_type: str, mem_gb: float | None = None, max_len: int = 0) -> int:
    """VRAM-adaptive batch size; 4070-class 8G cards get 16."""
    if device_type == "cuda":
        gb = 8.0 if mem_gb is None else float(mem_gb)  # unknown VRAM -> 4070-class
        batch = 16 if gb <= 9 else 32 if gb <= 17 else 64 if gb <= 25 else 128
    elif device_type == "mps":
        batch = 32  # unified memory; sequences here are <= ~301 aa
    else:
        batch = 4
    if max_len > 1024:
        batch = max(1, batch // 2)
    return batch


def residue_pool_mask(lengths: list[int], total: int, strip_cls: bool = True,
                      strip_eos: bool = True) -> np.ndarray:
    """(B, total) float mask over residue tokens: CLS/EOS and padding excluded."""
    if total <= 0 or not lengths:
        raise ValueError("empty pooling request")
    mask = np.zeros((len(lengths), total), dtype=np.float32)
    for i, length in enumerate(lengths):
        if length < 1 or length > total:
            raise ValueError(f"sequence length {length} outside batch width {total}")
        mask[i, :length] = 1.0
        if strip_cls:
            mask[i, 0] = 0.0
        if strip_eos:
            mask[i, length - 1] = 0.0
        if mask[i].sum() == 0.0:
            raise ValueError("pooling mask empty; sequence too short to drop CLS/EOS")
    return mask


def parse_ids_file(text: str) -> set[str]:
    ids: set[str] = set()
    for line in text.splitlines():
        line = line.strip()
        if line and not line.startswith("#"):
            ids.add(line)
    return ids


def select_subset(ids: list[str], ids_file: Path | None, limit: int | None) -> list[str]:
    """Order-preserving filter; unknown ids-file entries are an error."""
    selected = list(ids)
    if ids_file is not None:
        wanted = parse_ids_file(Path(ids_file).read_text())
        missing = sorted(wanted - set(ids))
        if missing:
            raise ValueError(f"--ids-file entries not in FASTA: {missing[:10]}")
        selected = [i for i in selected if i in wanted]
    if limit is not None:
        if limit < 1:
            raise ValueError("--limit must be >= 1")
        selected = selected[:limit]
    if not selected:
        raise ValueError("no sequences selected")
    return selected


def save_cache(path: Path, ids: list[str], embedding: np.ndarray, fasta_sha256: str,
               model: str = ESMC_REPO, pooling: str = "mean_residue") -> None:
    if embedding.dtype != np.float32:
        raise ValueError(f"embedding must be float32, got {embedding.dtype}")
    if embedding.shape != (len(ids), EMBED_DIM):
        raise ValueError(f"expected ({len(ids)}, {EMBED_DIM}) embedding, got {embedding.shape}")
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
            sha256=np.str_(fasta_sha256),
            model=np.str_(model),
            pooling=np.str_(pooling),
        )
    tmp.replace(path)


def load_cache(path: Path) -> dict:
    with np.load(path, allow_pickle=False) as data:
        return {key: data[key].copy() for key in data.files}


def cache_is_fresh(path: Path, fasta_sha256: str, want_ids: list[str]) -> bool:
    """True when the cache on disk matches this FASTA sha and id list."""
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        return False
    try:
        cached = load_cache(path)
    except Exception:
        return False
    if "ids" not in cached or "sha256" not in cached or "embedding" not in cached:
        return False
    if str(cached["sha256"]) != fasta_sha256:
        return False
    return list(cached["ids"].astype(str)) == list(want_ids)


# ------------------------------------------------------------ model backend


def _last_hidden(out):
    """Last-layer hidden states from an HF-style or tuple model output."""
    hidden = getattr(out, "last_hidden_state", None)
    if hidden is not None:
        return hidden
    states = getattr(out, "hidden_states", None)
    if states is not None:
        return states[-1]
    return out[0]


class AlleleEmbedder:
    """ESMC-600M encoder via the official ~/esm package (local weights)."""

    def __init__(self, device: str | None = None):
        torch = _load_torch()
        if str(ESM_REPO) not in sys.path:
            sys.path.insert(0, str(ESM_REPO))
        from esm.models.esmc import EsmcForMaskedLM, EsmcTokenizer

        if device is None:
            device = auto_device(
                torch.cuda.is_available(),
                bool(getattr(torch.backends, "mps", None))
                and torch.backends.mps.is_available(),
            )
        dtype = getattr(torch, pick_dtype_str(device))
        self.device = device
        self.dtype_str = pick_dtype_str(device)
        self.tokenizer = EsmcTokenizer()
        head = EsmcForMaskedLM.from_pretrained(
            ESMC_REPO, device=device, dtype=dtype, local_files_only=True
        ).eval()
        # hidden states come from the encoder trunk, not the MLM head
        self.model = getattr(head, "model", head).eval()
        self.cls_id = int(self.tokenizer.cls_token_id)
        self.eos_id = int(self.tokenizer.eos_token_id)
        pad = getattr(self.tokenizer, "pad_token_id", None)
        self.pad_id = int(pad) if pad is not None else int(self.tokenizer.eos_token_id)

    def _encode(self, seq: str) -> list[int]:
        ids = self.tokenizer.encode(seq, add_special_tokens=True)
        return [int(i) for i in ids]

    @_lazy_no_grad
    def embed_seqs(self, seqs: list[str]) -> np.ndarray:
        """(B, 1152) float32 mean-pooled residue embeddings for one batch."""
        torch = _load_torch()
        if not seqs:
            raise ValueError("empty batch")
        encoded = [self._encode(s) for s in seqs]
        if any(len(ids) < 2 for ids in encoded):
            raise ValueError("sequence shorter than CLS+EOS")
        width = max(len(ids) for ids in encoded)
        input_ids = torch.full((len(encoded), width), self.pad_id,
                               dtype=torch.long, device=self.device)
        for i, ids in enumerate(encoded):
            input_ids[i, :len(ids)] = torch.tensor(ids, dtype=torch.long, device=self.device)
        lengths = [len(ids) for ids in encoded]
        mask_np = residue_pool_mask(lengths, width,
                                    strip_cls=encoded[0][0] == self.cls_id,
                                    strip_eos=all(ids[-1] == self.eos_id for ids in encoded))
        attn = torch.tensor(
            [[1] * L + [0] * (width - L) for L in lengths],
            dtype=torch.long, device=self.device,
        )
        try:
            hidden = _last_hidden(self.model(input_ids=input_ids, attention_mask=attn))
        except TypeError:
            # encoder variant without attention_mask: pad tokens are excluded
            # from the pool anyway, so per-row forward is equivalent
            hidden = torch.cat(
                [_last_hidden(self.model(input_ids=input_ids[i:i + 1]))
                 for i in range(len(encoded))],
                dim=0,
            )
        pool = torch.from_numpy(mask_np).to(device=hidden.device, dtype=hidden.dtype)
        pooled = (hidden.float() * pool.unsqueeze(-1)).sum(dim=1) / pool.sum(dim=1, keepdim=True)
        return pooled.cpu().numpy().astype(np.float32)


def cuda_mem_gb(torch_module) -> float | None:
    if not torch_module.cuda.is_available():
        return None
    props = torch_module.cuda.get_device_properties(0)
    return float(props.total_memory) / (1024 ** 3)


# --------------------------------------------------------------------- main


def embed_all(embedder: AlleleEmbedder, records: dict[str, str], ids: list[str],
              batch_size: int) -> np.ndarray:
    chunks: list[np.ndarray] = []
    for start in range(0, len(ids), batch_size):
        batch_ids = ids[start:start + batch_size]
        emb = embedder.embed_seqs([records[i] for i in batch_ids])
        chunks.append(emb)
        print(f"[embed_01] {start + len(batch_ids)}/{len(ids)}", flush=True)
    return np.concatenate(chunks, axis=0) if chunks else np.zeros((0, EMBED_DIM), np.float32)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fasta", type=Path, default=DEFAULT_FASTA)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--device", default=None, help="cuda/mps/cpu (default: auto)")
    ap.add_argument("--batch-size", type=int, default=None)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--ids-file", type=Path, default=None)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args(argv)

    if not args.fasta.is_file():
        raise SystemExit(f"FASTA not found: {args.fasta}")
    records = read_fasta(args.fasta)
    ids = select_subset(list(records), args.ids_file, args.limit)
    fasta_sha = sha256_file(args.fasta)

    if not args.force and cache_is_fresh(args.out, fasta_sha, ids):
        print(f"[embed_01] cache fresh, skip: {args.out}", flush=True)
        return 0

    embedder = AlleleEmbedder(device=args.device)
    if args.batch_size is not None:
        batch = args.batch_size
        if batch < 1:
            raise SystemExit("--batch-size must be >= 1")
    else:
        torch = _load_torch()
        mem = cuda_mem_gb(torch) if embedder.device == "cuda" else None
        max_len = max(len(records[i]) for i in ids)
        batch = auto_batch_size(embedder.device, mem, max_len)
    print(f"[embed_01] device={embedder.device} dtype={embedder.dtype_str} "
          f"batch={batch} n={len(ids)}", flush=True)

    embedding = embed_all(embedder, records, ids, batch)
    save_cache(args.out, ids, embedding, fasta_sha)
    digest = sha256_file(args.out)
    print(f"[embed_01] wrote {args.out} shape={embedding.shape} "
          f"npz_sha256={digest[:12]}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
