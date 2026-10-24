#!/usr/bin/env python3
"""ESMC-6B last-layer mean-pool embeddings for allele_seqs.fa -> npz cache.

Task-C companion to embed_01_extract_esmc600m.py: same embedding-cache
contract (ids + embedding float32 + sha256 + model + pooling), but for
biohub/ESMC-6B (hidden_size=2560, 80 layers; last-layer mean-pool) with
exact-sequence dedup (first-id-wins, 354 -> 342) mirroring 25_sae.py
extract's dedupe_sequences. Twin ids that share a sequence (e.g. KPC-3 ==
KPC) are dropped here; the genome-pool driver embed_02_genome_pool_esmc6b.py
re-expands them via the FASTA before pooling.

Device: mps (bf16) preferred on m3max; ESMC-6B weights (~13 GB bf16) do not
fit a cuda-8G 4070. torch loads lazily (zs_01 pattern) so pure helpers stay
importable without it. Resume: an existing cache with matching FASTA sha256
and identical deduped id list is skipped unless --force.

Usage (repo root): .venv/bin/python scripts/embed_01_extract_esmc6b.py
       (m3max, low priority: nohup nice -n 15 <env>/bin/python ...)
"""
from __future__ import annotations

import argparse
import functools
import sys
from pathlib import Path

import numpy as np

from amr_contract import read_fasta, sha256_file

_TORCH: dict = {}

REPO = Path(__file__).resolve().parents[1]
DEFAULT_FASTA = REPO / "data/processed/allele_seqs.fa"
DEFAULT_OUT = REPO / "results/embeddings/esmc6b_allele.npz"
ESM_REPO = Path.home() / "esm"
ESMC_REPO = "biohub/ESMC-6B"
EMBED_DIM = 2560
AA20 = set("ACDEFGHIKLMNPQRSTVWY")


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
    """cuda > mps > cpu (6B weights fit cuda-24G+, mps unified, or cpu)."""
    if cuda_available:
        return "cuda"
    if mps_available:
        return "mps"
    return "cpu"


def pick_dtype_str(device_type: str) -> str:
    """bf16 on accelerators, fp32 on cpu."""
    return "float32" if device_type == "cpu" else "bfloat16"


def auto_batch_size(device_type: str, mem_gb: float | None = None, max_len: int = 0) -> int:
    """Conservative VRAM-adaptive batch for 6B; m3max shared memory stays light."""
    if device_type == "cuda":
        gb = 8.0 if mem_gb is None else float(mem_gb)
        batch = 4 if gb <= 17 else 8 if gb <= 25 else 16
    elif device_type == "mps":
        batch = 16  # unified memory; co-runner friendly (ft03 may be training)
    else:
        batch = 2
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


def dedupe_sequences(ids: list[str], seqs: list[str]) -> tuple[list[str], list[str], dict]:
    """First-id-wins dedup by exact sequence; 25_sae.dedupe_sequences mirror."""
    if len(ids) != len(seqs):
        raise ValueError("ids/seqs length mismatch")
    seen: dict[str, str] = {}
    keep_ids: list[str] = []
    keep_seqs: list[str] = []
    for i, s in zip(ids, seqs):
        if not s or set(s) - AA20:
            raise ValueError(f"noncanonical or empty sequence for id {i}")
        if s in seen:
            continue
        seen[s] = i
        keep_ids.append(i)
        keep_seqs.append(s)
    stats = {
        "n_input": len(ids),
        "n_unique": len(keep_ids),
        "n_dup_dropped": len(ids) - len(keep_ids),
    }
    return keep_ids, keep_seqs, stats


def cache_is_fresh(path: Path, fasta_sha256: str, want_ids: list[str]) -> bool:
    """True when the cache on disk matches this FASTA sha and deduped id list."""
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        return False
    try:
        with np.load(path, allow_pickle=False) as data:
            ids = data["ids"].astype(str).tolist()
            sha = str(data["sha256"])
            emb = data["embedding"]
            model = str(data["model"]) if "model" in data.files else ""
            pooling = str(data["pooling"]) if "pooling" in data.files else ""
    except Exception:
        return False
    if emb.shape != (len(want_ids), EMBED_DIM) or not np.isfinite(emb).all():
        return False
    if model != ESMC_REPO or pooling != "mean_residue":
        return False
    return sha == fasta_sha256 and ids == want_ids


def save_cache(path: Path, ids: list[str], embedding: np.ndarray, fasta_sha256: str) -> None:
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
            model=np.str_(ESMC_REPO),
            pooling=np.str_("mean_residue"),
        )
    tmp.replace(path)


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
    """ESMC-6B encoder via the official ~/esm package (local HF weights)."""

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
        """(B, 2560) float32 mean-pooled last-layer residue embeddings."""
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
        mask_np = residue_pool_mask(
            lengths, width,
            strip_cls=encoded[0][0] == self.cls_id,
            strip_eos=all(ids[-1] == self.eos_id for ids in encoded),
        )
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
        if hidden.shape[-1] != EMBED_DIM:
            raise ValueError(f"expected {EMBED_DIM}-dim hidden states, got {hidden.shape[-1]}")
        pool = torch.from_numpy(mask_np).to(device=hidden.device, dtype=hidden.dtype)
        pooled = (hidden.float() * pool.unsqueeze(-1)).sum(dim=1) / pool.sum(dim=1, keepdim=True)
        return pooled.cpu().numpy().astype(np.float32)


def cuda_mem_gb(torch_module) -> float | None:
    if not torch_module.cuda.is_available():
        return None
    props = torch_module.cuda.get_device_properties(0)
    return float(props.total_memory) / (1024 ** 3)


# --------------------------------------------------------------------- main


def embed_all(embedder: AlleleEmbedder, seq_map: dict[str, str], ids: list[str],
              batch_size: int) -> np.ndarray:
    chunks: list[np.ndarray] = []
    for start in range(0, len(ids), batch_size):
        batch_ids = ids[start:start + batch_size]
        chunks.append(embedder.embed_seqs([seq_map[i] for i in batch_ids]))
        print(f"[embed_01_6b] {start + len(batch_ids)}/{len(ids)}", flush=True)
    if not chunks:
        return np.zeros((0, EMBED_DIM), dtype=np.float32)
    return np.concatenate(chunks, axis=0)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fasta", type=Path, default=DEFAULT_FASTA)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--device", default=None, help="mps/cpu (6B does not fit cuda-8G)")
    ap.add_argument("--batch-size", type=int, default=None)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args(argv)

    if not args.fasta.is_file():
        raise SystemExit(f"FASTA not found: {args.fasta}")
    records = read_fasta(args.fasta)
    ids_in = list(records)
    keep_ids, keep_seqs, dstats = dedupe_sequences(ids_in, [records[i] for i in ids_in])
    seq_map = dict(zip(keep_ids, keep_seqs))
    if args.limit is not None:
        if args.limit < 1:
            raise SystemExit("--limit must be >= 1")
        keep_ids = keep_ids[:args.limit]
        seq_map = {i: seq_map[i] for i in keep_ids}
    print(f"[embed_01_6b] sequences: input={dstats['n_input']} unique={dstats['n_unique']} "
          f"dup_dropped={dstats['n_dup_dropped']} using={len(keep_ids)}", flush=True)
    fasta_sha = sha256_file(args.fasta)

    if not args.force and cache_is_fresh(args.out, fasta_sha, keep_ids):
        print(f"[embed_01_6b] cache fresh, skip: {args.out}", flush=True)
        return 0

    embedder = AlleleEmbedder(device=args.device)
    if args.batch_size is not None:
        batch = args.batch_size
        if batch < 1:
            raise SystemExit("--batch-size must be >= 1")
    else:
        torch = _load_torch()
        mem = cuda_mem_gb(torch) if embedder.device == "cuda" else None
        max_len = max(len(seq_map[i]) for i in keep_ids)
        batch = auto_batch_size(embedder.device, mem, max_len)
    print(f"[embed_01_6b] device={embedder.device} dtype={embedder.dtype_str} "
          f"model={ESMC_REPO} batch={batch}", flush=True)

    embedding = embed_all(embedder, seq_map, keep_ids, batch)
    save_cache(args.out, keep_ids, embedding, fasta_sha)
    print(f"[embed_01_6b] wrote {args.out} shape={embedding.shape} "
          f"npz_sha256={sha256_file(args.out)[:12]}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
