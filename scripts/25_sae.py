#!/usr/bin/env python3
"""Stage 8 SAE interpretability pipeline: extract / train / analyze.

Subcommands (each with its own --help):
  extract  ESMC-600M layer-L mean-pool embeddings for allele_seqs.fa (+ optional
           --variants unique-sequence expansion) -> npz cache (ids+emb float32+
           sha256+model+pooling+layer). Resume/gap-fill: a cache with matching
           input sha256 and layer only embeds missing ids.
  train    npz -> classic SAE (encoder Linear d->dict + ReLU, untied decoder
           Linear dict->d, L1 on mean |activation|) -> results/sae weights npz +
           meta.json (final cosine / L0 + last-batch train loss/mse/l1 — the last
           minibatch's values, not epoch means — + full hyperparameter provenance).
           Quality gate (cos>=0.95, L0<=200) is recorded, never raised.
  analyze  latent activations -> three annotation families (TEM-1 DMS four-assay
           Spearman, KPC-2 full-scan label MWU, Omega-loop 163-182 hypergeometric
           on max-activating mutants) -> per-family BH-FDR q *and* pooled
           family×latent BH q_pooled (global calls; cross-family min-q is not a
           global FDR and is gone) -> latent_annotations.csv +
           top-latent max-activating sequences + sha256 sidecars.

Device: extract needs ESMC weights (~/esm, local files, cuda/mps/cpu); train
uses torch (cuda preferred); analyze is pure numpy unless mutant embeddings are
missing (then lazy torch for one ESMC pass, resumable npz cache).

torch loads lazily so pure-logic helpers stay importable/testable without it
(same pattern as zs_01_masked_marginal / embed_01).

Usage (repo root): .venv/bin/python scripts/25_sae.py {extract,train,analyze} --help
"""
from __future__ import annotations

import argparse
import csv
import functools
import importlib.util
import json
import math
import re
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from amr_contract import read_fasta, sha256_file

if TYPE_CHECKING:
    pass

_TORCH: dict = {}
_EMBED01 = None
_M17 = None

REPO = Path(__file__).resolve().parents[1]
DEFAULT_FASTA = REPO / "data/processed/allele_seqs.fa"
DEFAULT_VARIANTS = REPO / "data/processed/amrfinder_variants.csv"
DEFAULT_EMB = REPO / "results/embeddings/esmc600m_allele_L18.npz"
DEFAULT_SAE_DIR = REPO / "results/sae"
DEFAULT_TEM1_DIR = REPO / "results/zero_shot_tem1_calibration"
DEFAULT_KPC2_CSV = REPO / "results/g3b_kpc2/esmc-6b__kpc2_eval_detail.csv"
ESM_REPO = Path.home() / "esm"
ESMC_REPO = "biohub/ESMC-600M"
EMBED_DIM = 1152
ESMC_N_LAYERS = 36
TEM1_ASSAYS = [
    "BLAT_ECOLX_Deng_2012",
    "BLAT_ECOLX_Firnberg_2014",
    "BLAT_ECOLX_Jacquier_2013",
    "BLAT_ECOLX_Stiffler_2015",
]
MUTANT_RE = re.compile(r"^([ACDEFGHIKLMNPQRSTVWY])(\d{1,4})([ACDEFGHIKLMNPQRSTVWY])$")
AA20 = set("ACDEFGHIKLMNPQRSTVWY")
COS_GATE = 0.95
L0_GATE = 200.0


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


def _embed01():
    """Load embed_01_extract_esmc600m for shared pooling/batch helpers."""
    global _EMBED01
    if _EMBED01 is None:
        path = Path(__file__).resolve().parent / "embed_01_extract_esmc600m.py"
        spec = importlib.util.spec_from_file_location("amr_embed_01_sae", path)
        if spec is None or spec.loader is None:
            raise RuntimeError(f"cannot load embed_01 from {path}")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _EMBED01 = mod
    return _EMBED01


def _m17():
    """Load 17b_embed_alleles for the shared bla-allele row filter (pandas)."""
    global _M17
    if _M17 is None:
        path = Path(__file__).resolve().parent / "17b_embed_alleles.py"
        spec = importlib.util.spec_from_file_location("amr_17b_sae", path)
        if spec is None or spec.loader is None:
            raise RuntimeError(f"cannot load 17b from {path}")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _M17 = mod
    return _M17


# ------------------------------------------------------------- pure helpers


def dedupe_sequences(ids: list[str], seqs: list[str]) -> tuple[list[str], list[str], dict]:
    """First-id-wins dedup by exact sequence; returns (keep_ids, keep_seqs, stats)."""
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


def expand_variant_sequences(variants_path: Path, fasta_records: dict[str, str]) -> dict:
    """Unique bla allele ids from the variants long table -> sequences via FASTA.

    The amrfinder_variants table is genome x allele calls (point_mutation is a
    0/1 flag, not a mutation string), so library-external mutant sequences
    cannot be reconstructed from it; expansion is allele-id resolution only.
    """
    pd = __import__("pandas")
    m17 = _m17()
    variants = pd.read_csv(variants_path, dtype=str, keep_default_na=False)
    allele_ids = m17.extract_allele_ids(variants)
    resolved = {a: fasta_records[a] for a in allele_ids if a in fasta_records}
    unresolved = [a for a in allele_ids if a not in fasta_records]
    return {
        "allele_ids": allele_ids,
        "resolved": resolved,
        "unresolved": unresolved,
        "n_allele_ids": len(allele_ids),
        "n_resolved": len(resolved),
        "n_unresolved": len(unresolved),
    }


def load_layer_cache(path: Path) -> dict | None:
    """Load an extract npz; None when absent/corrupt. Validates the contract."""
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        return None
    try:
        with np.load(path, allow_pickle=False) as data:
            cache = {key: data[key].copy() for key in data.files}
    except Exception:
        return None
    need = {"ids", "embedding", "sha256", "model", "pooling", "layer"}
    if not need <= set(cache):
        return None
    if cache["embedding"].ndim != 2 or cache["embedding"].shape[0] != len(cache["ids"]):
        return None
    if cache["embedding"].shape[1] != EMBED_DIM:
        return None
    return cache


def resume_plan(cache: dict | None, want_ids: list[str], input_sha: str, layer: int,
                variants_sha: str | None) -> tuple[list[str], list[str]]:
    """(ids already cached, ids still to embed) for gap-fill resume."""
    if cache is None or int(cache["layer"]) != layer or str(cache["sha256"]) != input_sha:
        return [], list(want_ids)
    if str(cache.get("variants_sha256", "")) != (variants_sha or ""):
        return [], list(want_ids)
    done = set(cache["ids"].astype(str))
    missing = [i for i in want_ids if i not in done]
    kept = [i for i in want_ids if i in done]
    return kept, missing


def parse_mutant(mutant: str) -> tuple[int, str, str]:
    """'D179Y' -> (179, 'D', 'Y'); raises ValueError on anything else."""
    m = MUTANT_RE.match(str(mutant).strip())
    if not m:
        raise ValueError(f"unparsable mutant: {mutant!r}")
    return int(m.group(2)), m.group(1), m.group(3)


def apply_mutations(wt: str, mutants: dict[str, tuple[int, str, str]]) -> dict[str, str]:
    """Build single-mutant sequences; validate wt letter against the WT string."""
    out: dict[str, str] = {}
    for mid, (pos, wt_aa, mut_aa) in mutants.items():
        if pos < 1 or pos > len(wt):
            raise ValueError(f"{mid}: position outside WT length {len(wt)}")
        if wt[pos - 1] != wt_aa:
            raise ValueError(f"{mid}: wt letter {wt_aa} != WT {wt[pos - 1]} at {pos}")
        out[mid] = wt[: pos - 1] + mut_aa + wt[pos:]
    return out


def rankdata_average(a: np.ndarray) -> np.ndarray:
    """Average ranks (1-based) along axis 0 for a 1-D array; ties get mean rank."""
    a = np.asarray(a, dtype=np.float64).ravel()
    n = a.shape[0]
    if n == 0:
        raise ValueError("empty rank input")
    order = np.argsort(a, kind="mergesort")
    inv = np.empty(n, dtype=np.intp)
    inv[order] = np.arange(n)
    sa = a[order]
    is_start = np.r_[True, sa[1:] != sa[:-1]]
    starts = np.nonzero(is_start)[0]
    ends = np.r_[starts[1:] - 1, n - 1]
    avg = (starts + ends + 2) / 2.0  # 1-based average of [start+1 .. end+1]
    dense = np.cumsum(is_start)[inv]
    return avg[dense - 1]


def rank_columns(X: np.ndarray, chunk: int = 4096) -> tuple[np.ndarray, np.ndarray]:
    """Per-column average ranks over rows; returns (ranks float64, tie term T).

    T is sum(t^3 - t) over tie groups per column (Mann-Whitney tie correction).
    """
    X = np.asarray(X)
    n, d = X.shape
    ranks = np.empty((n, d), dtype=np.float64)
    tie_t = np.zeros(d, dtype=np.float64)
    idx = np.arange(n, dtype=np.float64)[:, None]
    for c0 in range(0, d, chunk):
        c1 = min(c0 + chunk, d)
        block = np.asarray(X[:, c0:c1], dtype=np.float64)
        order = np.argsort(block, axis=0, kind="mergesort")
        Xs = np.take_along_axis(block, order, axis=0)
        is_start = np.empty(block.shape, dtype=bool)
        is_start[0, :] = True
        is_start[1:, :] = Xs[1:] != Xs[:-1]
        is_end = np.empty(block.shape, dtype=bool)
        is_end[-1, :] = True
        is_end[:-1, :] = Xs[:-1] != Xs[1:]
        start_row = np.maximum.accumulate(np.where(is_start, idx, -1.0), axis=0)
        tmp_end = np.where(is_end, idx, float(n))
        end_row = np.minimum.accumulate(tmp_end[::-1], axis=0)[::-1]
        avg = (start_row + end_row + 2.0) / 2.0
        # scatter group-average ranks back to original row order
        ranks[:, c0:c1] = np.empty_like(avg)
        np.put_along_axis(ranks[:, c0:c1], order, avg, axis=0)
        sizes = (end_row - start_row + 1.0) * is_start
        tie_t[c0:c1] = (sizes ** 3 - sizes).sum(axis=0)
    return ranks, tie_t


def spearman_columns(X: np.ndarray, y: np.ndarray, chunk: int = 4096) -> tuple[np.ndarray, np.ndarray]:
    """Spearman rho and two-sided normal-approx p per column of X vs y."""
    y = np.asarray(y, dtype=np.float64).ravel()
    n = X.shape[0]
    if y.shape[0] != n or n < 3:
        raise ValueError("spearman needs matching n >= 3")
    ry = rankdata_average(y)
    ry -= ry.mean()
    y_norm = float(np.linalg.norm(ry))
    ranks, _ = rank_columns(X, chunk=chunk)
    ranks -= ranks.mean(axis=0, keepdims=True)
    if y_norm == 0.0:
        z = np.zeros(X.shape[1], dtype=np.float64)
        return z, np.ones(X.shape[1], dtype=np.float64)
    numer = ranks.T @ ry
    denom = np.linalg.norm(ranks, axis=0) * y_norm
    rho = np.divide(numer, denom, out=np.zeros_like(numer), where=denom > 0)
    rho = np.clip(rho, -1.0, 1.0)
    # t = rho * sqrt((n-2)/(1-rho^2)); two-sided p via normal approx (n large here)
    one_m = np.clip(1.0 - rho ** 2, 1e-12, None)
    t = rho * np.sqrt((n - 2) / one_m)
    p = np.array([math.erfc(abs(float(ti)) / math.sqrt(2.0)) for ti in t])
    return rho, p


def mwu_label_test(X: np.ndarray, labels: np.ndarray, chunk: int = 4096) -> tuple[np.ndarray, np.ndarray]:
    """Mann-Whitney U (label=1 vs 0): rank-biserial effect and normal-approx p."""
    labels = np.asarray(labels).astype(bool).ravel()
    n1 = int(labels.sum())
    n0 = int(labels.size - n1)
    if n1 < 1 or n0 < 1:
        raise ValueError("MWU needs both classes present")
    ranks, tie_t = rank_columns(X, chunk=chunk)
    r1 = ranks[labels].sum(axis=0)
    u1 = r1 - n1 * (n1 + 1) / 2.0
    mu = n1 * n0 / 2.0
    n = n1 + n0
    var = n1 * n0 / 12.0 * ((n + 1) - tie_t / (n * (n - 1)))
    var = np.maximum(var, 1e-300)
    # continuity-corrected normal approximation (matches scipy mannwhitneyu asymptotic)
    z = (np.abs(u1 - mu) - 0.5) / np.sqrt(var)
    z = np.sign(u1 - mu) * np.maximum(z, 0.0)
    p = np.array([math.erfc(abs(float(zi)) / math.sqrt(2.0)) for zi in z])
    effect = 2.0 * u1 / (n1 * n0) - 1.0  # rank-biserial correlation
    return effect, p


def _logcomb(n: int, k: int) -> float:
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def hypergeom_sf(k: int, N: int, K: int, n: int) -> float:
    """P(X >= k) for X ~ Hypergeometric(N population, K successes, n draws)."""
    if k <= 0:
        return 1.0
    hi = min(K, n)
    if k > hi:
        return 0.0
    if N < 1 or n < 0 or K < 0 or K > N or n > N:
        raise ValueError(f"bad hypergeometric params N={N} K={K} n={n}")
    denom = _logcomb(N, n)
    total = 0.0
    for i in range(k, hi + 1):
        total += math.exp(_logcomb(K, i) + _logcomb(N - K, n - i) - denom)
    return min(1.0, total)


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg q-values; stable under ties and NaN-free input."""
    p = np.asarray(pvals, dtype=np.float64).ravel()
    if p.size == 0:
        return p.copy()
    if np.any(~np.isfinite(p)) or np.any(p < 0) or np.any(p > 1):
        raise ValueError("bh_fdr expects finite p in [0, 1]")
    n = p.size
    order = np.argsort(p, kind="mergesort")
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(n, dtype=np.float64)
    q[order] = np.clip(ranked, 0.0, 1.0)
    return q


def pooled_bh_fdr(p_by_family: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    """Pooled BH over the joint family x latent hypothesis set (pure).

    Global claims must not be made from per-family q-values: taking the
    min-q across families is not a global FDR (it ignores how many families
    were searched and inflates significance). Here every family x latent
    p-value enters one BH pool and the returned per-family arrays are the
    pooled adjusted p-values; the per-family q (``bh_fdr`` within family) is
    still reported separately.
    """
    keys = list(p_by_family)
    if not keys:
        return {}
    flat_parts = []
    for fam in keys:
        arr = np.asarray(p_by_family[fam], dtype=np.float64).ravel()
        flat_parts.append(arr)
    q_flat = bh_fdr(np.concatenate(flat_parts))
    out: dict[str, np.ndarray] = {}
    offset = 0
    for fam, part in zip(keys, flat_parts):
        out[fam] = q_flat[offset:offset + part.size].reshape(
            np.asarray(p_by_family[fam]).shape)
        offset += part.size
    return out


def omega_flags(positions: np.ndarray, start: int, end: int) -> np.ndarray:
    pos = np.asarray(positions, dtype=np.int64)
    return (pos >= start) & (pos <= end)


class ScoreSourceError(ValueError):
    """A score table was only found under a foreign model prefix (provenance)."""


def collect_tem1_rows(tem1_dir: Path) -> tuple[list[str], dict[str, tuple[int, str, str]], dict[str, list[tuple[str, float]]]]:
    """Unique TEM-1 mutants + per-assay (mutant, dms_score) rows from CSVs.

    Score sources are pinned to the esmc-600m export prefix. A ``*__<assay>.csv``
    carrying any other model prefix is a provenance error: it raises
    ScoreSourceError with the offending filenames (so the run log records which
    sources were seen), never a silent fallback to another model's scores.
    """
    mutants: dict[str, tuple[int, str, str]] = {}
    by_assay: dict[str, list[tuple[str, float]]] = {}
    for assay in TEM1_ASSAYS:
        path = Path(tem1_dir) / f"esmc-600m__{assay}.csv"
        if not path.is_file():
            alt = sorted(Path(tem1_dir).glob(f"*__{assay}.csv"))
            if not alt:
                continue
            pinned = [p for p in alt if p.name.startswith("esmc-600m__")]
            if pinned:
                path = pinned[0]
            else:
                raise ScoreSourceError(
                    f"TEM-1 score provenance error: expected esmc-600m__{assay}.csv "
                    f"in {tem1_dir}, found only {[p.name for p in alt]} "
                    "(non esmc-600m prefix)"
                )
        rows: list[tuple[str, float]] = []
        with path.open() as fh:
            for row in csv.DictReader(fh):
                mid = str(row["mutant"]).strip()
                pos, wt_aa, mut_aa = parse_mutant(mid)
                mutants[mid] = (pos, wt_aa, mut_aa)
                rows.append((mid, float(row["dms_score"])))
        by_assay[assay] = rows
    return sorted(mutants), mutants, by_assay


def collect_kpc2_rows(kpc2_csv: Path) -> tuple[list[str], dict[str, tuple[int, str, str]], np.ndarray]:
    """Unique KPC-2 mutants, mutation dict, and beneficial label vector (row-aligned)."""
    mutants: dict[str, tuple[int, str, str]] = {}
    labels: dict[str, int] = {}
    with Path(kpc2_csv).open() as fh:
        for row in csv.DictReader(fh):
            mid = str(row["mutant"]).strip()
            pos, wt_aa, mut_aa = parse_mutant(mid)
            prev = mutants.get(mid)
            if prev is not None and prev != (pos, wt_aa, mut_aa):
                raise ValueError(f"conflicting mutation record for {mid}")
            mutants[mid] = (pos, wt_aa, mut_aa)
            labels[mid] = max(labels.get(mid, 0), int(float(row["label"])))
    ids = sorted(mutants)
    label_vec = np.array([labels[m] for m in ids], dtype=np.int64)
    return ids, mutants, label_vec


def sae_forward_np(W_enc: np.ndarray, b_enc: np.ndarray, W_dec: np.ndarray, b_dec: np.ndarray,
                   X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Numpy SAE forward (analyze path): f = relu(X @ W_enc + b_enc); x' = f @ W_dec + b_dec."""
    X = np.asarray(X, dtype=np.float32)
    f = np.maximum(X @ np.asarray(W_enc, dtype=np.float32) + np.asarray(b_enc, dtype=np.float32), 0.0)
    x_hat = f @ np.asarray(W_dec, dtype=np.float32) + np.asarray(b_dec, dtype=np.float32)
    return f, x_hat


def sae_gate(cosine: float, l0: float) -> dict:
    """meta['gate'] record of the train-time quality gate: cos >= COS_GATE and
    L0 <= L0_GATE (both edges inclusive). Recorded only, never raised —
    sub-threshold results are reported as negative."""
    return {
        "cosine_min": COS_GATE,
        "l0_max": L0_GATE,
        "passed": bool(cosine >= COS_GATE and l0 <= L0_GATE),
        "note": "recorded only; sub-threshold results are reported as negative",
    }


def save_json(path: Path, payload: dict) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    tmp.replace(path)


def write_csv_with_sha(path: Path, header: list[str], rows: list[list]) -> str:
    """Atomic CSV write + <name>.sha256 sidecar; returns the digest."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w", newline="") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)
    tmp.replace(path)
    digest = sha256_file(path)
    path.with_name(path.name + ".sha256").write_text(f"{digest}  {path.name}\n")
    return digest


# ------------------------------------------------------------ model backend


class LayerEmbedder:
    """ESMC-600M encoder via ~/esm, mean-pooling one intermediate layer."""

    def __init__(self, device: str | None = None, layer: int = 18):
        torch = _load_torch()
        e01 = _embed01()
        if not (1 <= layer <= ESMC_N_LAYERS):
            raise ValueError(f"--layer must be in 1..{ESMC_N_LAYERS}, got {layer}")
        if str(ESM_REPO) not in sys.path:
            sys.path.insert(0, str(ESM_REPO))
        from esm.models.esmc import EsmcForMaskedLM, EsmcTokenizer

        if device is None:
            device = e01.auto_device(
                torch.cuda.is_available(),
                bool(getattr(torch.backends, "mps", None)) and torch.backends.mps.is_available(),
            )
        dtype = getattr(torch, e01.pick_dtype_str(device))
        self.device = device
        self.dtype_str = e01.pick_dtype_str(device)
        self.layer = layer
        self.tokenizer = EsmcTokenizer()
        head = EsmcForMaskedLM.from_pretrained(
            ESMC_REPO, device=device, dtype=dtype, local_files_only=True
        ).eval()
        self.model = getattr(head, "model", head).eval()
        self.cls_id = int(self.tokenizer.cls_token_id)
        self.eos_id = int(self.tokenizer.eos_token_id)
        pad = getattr(self.tokenizer, "pad_token_id", None)
        self.pad_id = int(pad) if pad is not None else int(self.tokenizer.eos_token_id)

    def _encode(self, seq: str) -> list[int]:
        return [int(i) for i in self.tokenizer.encode(seq, add_special_tokens=True)]

    @_lazy_no_grad
    def embed_seqs(self, seqs: list[str]) -> np.ndarray:
        """(B, 1152) float32 mean-pooled residue embeddings of hidden_states[layer]."""
        torch = _load_torch()
        e01 = _embed01()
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
        mask_np = e01.residue_pool_mask(
            lengths, width,
            strip_cls=encoded[0][0] == self.cls_id,
            strip_eos=all(ids[-1] == self.eos_id for ids in encoded),
        )
        attn = torch.tensor(
            [[1] * L + [0] * (width - L) for L in lengths],
            dtype=torch.long, device=self.device,
        )
        out = self.model(input_ids=input_ids, attention_mask=attn, output_hidden_states=True)
        hidden = out.hidden_states[self.layer]
        pool = torch.from_numpy(mask_np).to(device=hidden.device, dtype=hidden.dtype)
        pooled = (hidden.float() * pool.unsqueeze(-1)).sum(dim=1) / pool.sum(dim=1, keepdim=True)
        return pooled.cpu().numpy().astype(np.float32)


def embed_ids(embedder: LayerEmbedder, seq_map: dict[str, str], ids: list[str],
              batch_size: int) -> np.ndarray:
    chunks: list[np.ndarray] = []
    for start in range(0, len(ids), batch_size):
        batch = ids[start:start + batch_size]
        chunks.append(embedder.embed_seqs([seq_map[i] for i in batch]))
        print(f"[25_sae] embedded {start + len(batch)}/{len(ids)}", flush=True)
    if not chunks:
        return np.zeros((0, EMBED_DIM), dtype=np.float32)
    return np.concatenate(chunks, axis=0)


# ---------------------------------------------------------------- extract


def cmd_extract(args) -> int:
    e01 = _embed01()
    if not args.fasta.is_file():
        raise SystemExit(f"FASTA not found: {args.fasta}")
    records = read_fasta(args.fasta)
    ids = list(records)
    seq_map = dict(records)
    input_sha = sha256_file(args.fasta)

    variants_sha = None
    if args.variants is not None:
        if not args.variants.is_file():
            raise SystemExit(f"variants table not found: {args.variants}")
        variants_sha = sha256_file(args.variants)
        exp = expand_variant_sequences(args.variants, records)
        for a, s in exp["resolved"].items():
            if a not in seq_map:
                seq_map[a] = s
                ids.append(a)
        print(f"[25_sae] variants: allele_ids={exp['n_allele_ids']} "
              f"resolved_via_fasta={exp['n_resolved']} unresolved={exp['n_unresolved']} "
              f"(table is genome x allele calls; no library-external mutant seqs)",
              flush=True)
        if exp["unresolved"]:
            print(f"[25_sae] unresolved allele ids (skipped): {exp['unresolved'][:10]}", flush=True)

    keep_ids, keep_seqs, dstats = dedupe_sequences(ids, [seq_map[i] for i in ids])
    seq_map = dict(zip(keep_ids, keep_seqs))
    if args.limit is not None:
        if args.limit < 1:
            raise SystemExit("--limit must be >= 1")
        keep_ids = keep_ids[:args.limit]
        keep_seqs = [seq_map[i] for i in keep_ids]
        seq_map = dict(zip(keep_ids, keep_seqs))
    print(f"[25_sae] sequences: input={dstats['n_input']} unique={dstats['n_unique']} "
          f"dup_dropped={dstats['n_dup_dropped']} using={len(keep_ids)}", flush=True)

    layer = args.layer
    out = Path(args.out)
    cache = load_layer_cache(out) if not args.force else None
    done_ids, missing = resume_plan(cache, keep_ids, input_sha, layer, variants_sha)
    if cache is not None and not missing:
        print(f"[25_sae] cache fresh ({len(done_ids)} ids, layer {layer}), skip: {out}", flush=True)
        return 0
    if done_ids:
        print(f"[25_sae] resume: {len(done_ids)} cached, embedding {len(missing)} missing", flush=True)

    embedder = LayerEmbedder(device=args.device, layer=layer)
    if args.batch_size is not None:
        if args.batch_size < 1:
            raise SystemExit("--batch-size must be >= 1")
        batch = args.batch_size
    else:
        torch = _load_torch()
        mem = e01.cuda_mem_gb(torch) if embedder.device == "cuda" else None
        max_len = max(len(seq_map[i]) for i in keep_ids) if keep_ids else 0
        batch = e01.auto_batch_size(embedder.device, mem, max_len)
    print(f"[25_sae] device={embedder.device} dtype={embedder.dtype_str} layer={layer} "
          f"batch={batch} n_missing={len(missing)}", flush=True)

    new_emb = embed_ids(embedder, seq_map, missing, batch)
    if done_ids and cache is not None:
        done_list = cache["ids"].astype(str).tolist()
        done_emb = cache["embedding"].astype(np.float32)
        order = {i: k for k, i in enumerate(done_list)}
        order.update({i: len(done_list) + k for k, i in enumerate(missing)})
        merged_ids = sorted(keep_ids, key=lambda i: order[i])
        merged_emb = np.concatenate([done_emb, new_emb], axis=0)
        merged_emb = merged_emb[[order[i] for i in merged_ids]]
    else:
        merged_ids, merged_emb = list(missing), new_emb

    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.name + ".tmp")
    payload = dict(
        ids=np.asarray(merged_ids, dtype=np.str_),
        embedding=merged_emb.astype(np.float32),
        sha256=np.str_(input_sha),
        model=np.str_(ESMC_REPO),
        pooling=np.str_("mean_residue"),
        layer=np.int64(layer),
    )
    if variants_sha is not None:
        payload["variants_sha256"] = np.str_(variants_sha)
    with open(tmp, "wb") as fh:
        np.savez(fh, **payload)
    tmp.replace(out)
    print(f"[25_sae] wrote {out} shape={merged_emb.shape} "
          f"npz_sha256={sha256_file(out)[:12]}", flush=True)
    return 0


# ----------------------------------------------------------------- train


def cmd_train(args) -> int:
    torch = _load_torch()
    import torch.nn.functional as F  # local: keeps module import lazy

    npz_path = Path(args.npz)
    if not npz_path.is_file():
        raise SystemExit(f"npz not found: {npz_path}")
    with np.load(npz_path, allow_pickle=False) as data:
        ids = data["ids"].astype(str).tolist()
        X = data["embedding"].astype(np.float32)
        emb_sha = str(data["sha256"])
        layer = int(data["layer"]) if "layer" in data.files else None
        model_name = str(data["model"]) if "model" in data.files else ""
    if X.ndim != 2 or X.shape[0] != len(ids):
        raise SystemExit("npz id/embedding shape mismatch")
    n, d = X.shape
    if d != EMBED_DIM:
        raise SystemExit(f"expected dim {EMBED_DIM}, got {d}")
    if args.dict_size < 1 or args.batch_size < 1 or args.epochs < 1:
        raise SystemExit("dict-size/batch-size/epochs must be >= 1")
    if args.l1 < 0 or args.lr <= 0:
        raise SystemExit("l1 >= 0 and lr > 0 required")

    device = "cuda" if torch.cuda.is_available() else "cpu"
    torch.manual_seed(args.seed)
    np.random.seed(args.seed)

    dict_size = args.dict_size
    batch = min(args.batch_size, n)

    class SAE(torch.nn.Module):
        def __init__(self):
            super().__init__()
            self.enc = torch.nn.Linear(d, dict_size)
            self.dec = torch.nn.Linear(dict_size, d)

        def forward(self, x):
            f = torch.relu(self.enc(x))
            return f, self.dec(f)

    model = SAE().to(device)
    opt = torch.optim.Adam(model.parameters(), lr=args.lr)
    X_t = torch.from_numpy(X)

    last = {"loss": float("nan"), "mse": float("nan"), "l1": float("nan")}
    for epoch in range(args.epochs):
        perm = torch.randperm(n)
        for start in range(0, n, batch):
            xb = X_t[perm[start:start + batch]].to(device)
            f, x_hat = model(xb)
            mse = F.mse_loss(x_hat, xb)
            l1 = f.abs().mean()
            loss = mse + args.l1 * l1
            opt.zero_grad()
            loss.backward()
            opt.step()
            last = {"loss": float(loss.item()), "mse": float(mse.item()), "l1": float(l1.item())}
        print(f"[25_sae] epoch {epoch + 1}/{args.epochs} "
              f"loss={last['loss']:.6f} mse={last['mse']:.6f} l1={last['l1']:.6f}", flush=True)

    model.eval()
    cos_sum, l0_sum, n_eval = 0.0, 0.0, 0
    with torch.no_grad():
        for start in range(0, n, 4096):
            xb = X_t[start:start + 4096].to(device)
            f, x_hat = model(xb)
            cos = F.cosine_similarity(x_hat, xb, dim=1)
            cos_sum += float(cos.sum().item())
            l0_sum += float((f > 0).float().sum(dim=1).sum().item())
            n_eval += xb.shape[0]
    cosine = cos_sum / max(n_eval, 1)
    l0 = l0_sum / max(n_eval, 1)
    gate = sae_gate(cosine, l0)
    gate_pass = gate["passed"]

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    weights_path = out_dir / "sae_weights.npz"
    with open(weights_path, "wb") as fh:
        np.savez(
            fh,
            W_enc=model.enc.weight.detach().cpu().numpy().T.astype(np.float32),
            b_enc=model.enc.bias.detach().cpu().numpy().astype(np.float32),
            W_dec=model.dec.weight.detach().cpu().numpy().T.astype(np.float32),
            b_dec=model.dec.bias.detach().cpu().numpy().astype(np.float32),
        )
    meta = {
        "script": "25_sae.py",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "npz": str(npz_path),
        "npz_sha256": sha256_file(npz_path),
        "embedding_sha256": emb_sha,
        "model": model_name,
        "layer": layer,
        "n_train": n,
        "dim": d,
        "dict_size": dict_size,
        "l1": args.l1,
        "batch_size": batch,
        "epochs": args.epochs,
        "lr": args.lr,
        "seed": args.seed,
        "device": device,
        "weights": str(weights_path),
        "weights_sha256": sha256_file(weights_path),
        "final": {
            # loss/mse/l1 are the LAST training minibatch's values (not epoch
            # means): keep them under an unambiguous name for downstream readers.
            "cosine": cosine, "l0": l0,
            "last_batch_loss": last["loss"], "last_batch_mse": last["mse"],
            "last_batch_l1": last["l1"],
        },
        "gate": gate,
    }
    save_json(out_dir / "meta.json", meta)
    status = "PASS" if gate_pass else "NOT MET (recorded, not an error)"
    print(f"[25_sae] wrote {weights_path} cosine={cosine:.4f} L0={l0:.1f} "
          f"gate={status}", flush=True)
    return 0


# --------------------------------------------------------------- analyze


def _embed_mutants(args, tag: str, seqs: dict[str, str], source_sha: str, layer: int) -> np.ndarray:
    """(n_mut, 1152) mutant embeddings, cached in out-dir; gap-fill resume."""
    out_dir = Path(args.out_dir)
    cache_path = out_dir / f"mutant_emb_{tag}_L{layer}.npz"
    want = sorted(seqs)
    cache = load_layer_cache(cache_path) if not args.force_embed else None
    done, missing = resume_plan(cache, want, source_sha, layer, None)
    if cache is not None and not missing:
        order = {i: k for k, i in enumerate(cache["ids"].astype(str).tolist())}
        emb = cache["embedding"].astype(np.float32)
        return emb[[order[i] for i in want]]
    if done:
        print(f"[25_sae] mutant cache {tag}: {len(done)} hit, {len(missing)} to embed", flush=True)
    embedder = LayerEmbedder(device=args.device, layer=layer)
    e01 = _embed01()
    batch = args.batch_size
    if batch is None:
        torch = _load_torch()
        mem = e01.cuda_mem_gb(torch) if embedder.device == "cuda" else None
        batch = e01.auto_batch_size(embedder.device, mem, max(len(s) for s in seqs.values()))
    new_emb = embed_ids(embedder, seqs, missing, batch)
    if done and cache is not None:
        done_list = cache["ids"].astype(str).tolist()
        order = {i: k for k, i in enumerate(done_list)}
        order.update({i: len(done_list) + k for k, i in enumerate(missing)})
        merged_ids = sorted(want, key=lambda i: order[i])
        merged = np.concatenate([cache["embedding"].astype(np.float32), new_emb], axis=0)
        merged = merged[[order[i] for i in merged_ids]]
    else:
        merged_ids, merged = list(missing), new_emb
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = cache_path.with_name(cache_path.name + ".tmp")
    with open(tmp, "wb") as fh:
        np.savez(
            fh,
            ids=np.asarray(merged_ids, dtype=np.str_),
            embedding=merged.astype(np.float32),
            sha256=np.str_(source_sha),
            model=np.str_(ESMC_REPO),
            pooling=np.str_("mean_residue"),
            layer=np.int64(layer),
        )
    tmp.replace(cache_path)
    order = {i: k for k, i in enumerate(merged_ids)}
    return merged[[order[i] for i in want]]


def _top_activating_rows(latent_ids: list[int], F_train: np.ndarray, train_ids: list[str],
                         seq_map: dict[str, str], top_k: int) -> list[list]:
    rows: list[list] = []
    for j in latent_ids:
        act = F_train[:, j]
        k = min(top_k, act.shape[0])
        top = np.argpartition(act, -k)[-k:]
        top = top[np.argsort(act[top])[::-1]]
        for rank, idx in enumerate(top, start=1):
            sid = train_ids[int(idx)]
            rows.append([j, rank, sid, f"{float(act[idx]):.6f}", seq_map[sid]])
    return rows


def cmd_analyze(args) -> int:
    npz_path = Path(args.npz)
    sae_dir = Path(args.sae_dir)
    out_dir = Path(args.out_dir)
    weights_path = sae_dir / "sae_weights.npz"
    meta_path = sae_dir / "meta.json"
    for p in (npz_path, weights_path, meta_path):
        if not p.is_file():
            raise SystemExit(f"missing input: {p}")
    meta = json.loads(meta_path.read_text())
    layer = int(meta.get("layer") or args.layer)
    with np.load(npz_path, allow_pickle=False) as data:
        train_ids = data["ids"].astype(str).tolist()
        X = data["embedding"].astype(np.float32)
    with np.load(weights_path, allow_pickle=False) as data:
        W_enc = data["W_enc"].astype(np.float32)
        b_enc = data["b_enc"].astype(np.float32)
        W_dec = data["W_dec"].astype(np.float32)
        b_dec = data["b_dec"].astype(np.float32)
    if W_enc.shape[0] != X.shape[1]:
        raise SystemExit(f"weight dim {W_enc.shape} vs embedding dim {X.shape}")
    F_train, _ = sae_forward_np(W_enc, b_enc, W_dec, b_dec, X)
    n_latent = F_train.shape[1]
    print(f"[25_sae] analyze: n_train={X.shape[0]} n_latent={n_latent} layer={layer}", flush=True)

    records = read_fasta(args.fasta)
    families: dict[str, tuple[np.ndarray, np.ndarray, int]] = {}  # name -> (effect, p, n)

    # ---- TEM-1 DMS: Spearman per assay + combined
    tem1_mutants: dict[str, tuple[int, str, str]] = {}
    tem1_by_assay: dict[str, list[tuple[str, float]]] = {}
    if not args.skip_annotations and Path(args.tem1_dir).is_dir():
        try:
            _, tem1_mutants, tem1_by_assay = collect_tem1_rows(Path(args.tem1_dir))
        except ScoreSourceError:
            raise  # foreign-prefix score source: fail closed, never annotate from it
        except ValueError as exc:
            print(f"[25_sae] TEM-1 collect failed ({exc}); family skipped", flush=True)
            tem1_mutants, tem1_by_assay = {}, {}
    tem1_F = None
    tem1_index: dict[str, int] = {}
    if tem1_mutants:
        if "TEM-1" not in records:
            print("[25_sae] TEM-1 WT missing from fasta; TEM family skipped", flush=True)
        else:
            seqs = apply_mutations(records["TEM-1"], tem1_mutants)
            src = sha256_file(Path(args.tem1_dir) / "esmc-600m__BLAT_ECOLX_Deng_2012.csv") \
                if (Path(args.tem1_dir) / "esmc-600m__BLAT_ECOLX_Deng_2012.csv").is_file() else "tem1"
            if args.mutant_limit is not None:
                keep = sorted(seqs)[: args.mutant_limit]
                seqs = {k: seqs[k] for k in keep}
            emb = _embed_mutants(args, "tem1", seqs, src, layer)
            tem1_F, _ = sae_forward_np(W_enc, b_enc, W_dec, b_dec, emb)
            tem1_index = {m: i for i, m in enumerate(sorted(seqs))}
            for assay, rows in tem1_by_assay.items():
                usable = [(m, s) for m, s in rows if m in tem1_index]
                if len(usable) < 3:
                    continue
                y = np.array([s for _, s in usable], dtype=np.float64)
                idx = np.array([tem1_index[m] for m, _ in usable], dtype=np.int64)
                rho, p = spearman_columns(tem1_F[idx], y)
                families[f"tem1_{assay}"] = (rho, p, len(usable))
            # combined: per-mutant mean dms_score across assays (no row replication)
            acc: dict[str, list[float]] = {}
            for rows in tem1_by_assay.values():
                for m, s in rows:
                    if m in tem1_index:
                        acc.setdefault(m, []).append(s)
            if len(acc) >= 3:
                combined_ids = sorted(acc)
                y = np.array([float(np.mean(acc[m])) for m in combined_ids], dtype=np.float64)
                idx = np.array([tem1_index[m] for m in combined_ids], dtype=np.int64)
                rho, p = spearman_columns(tem1_F[idx], y)
                families["tem1_combined"] = (rho, p, len(combined_ids))

    # ---- KPC-2 full scan: MWU on label + Omega-loop hypergeometric
    kpc_F = None
    kpc_positions = None
    if not args.skip_annotations and Path(args.kpc2_csv).is_file() and "KPC-2" in records:
        kpc_ids, kpc_mutants, kpc_labels = collect_kpc2_rows(Path(args.kpc2_csv))
        if args.mutant_limit is not None:
            kpc_ids = kpc_ids[: args.mutant_limit]
            kpc_mutants = {m: kpc_mutants[m] for m in kpc_ids}
            kpc_labels = kpc_labels[: len(kpc_ids)]
        seqs = apply_mutations(records["KPC-2"], kpc_mutants)
        src = sha256_file(Path(args.kpc2_csv))
        emb = _embed_mutants(args, "kpc2", seqs, src, layer)
        kpc_F, _ = sae_forward_np(W_enc, b_enc, W_dec, b_dec, emb)
        if int(kpc_labels.sum()) >= 1 and int((1 - kpc_labels).sum()) >= 1:
            effect, p = mwu_label_test(kpc_F, kpc_labels.astype(bool))
            families["kpc2_label"] = (effect, p, int(kpc_labels.size))
        kpc_positions = np.array([kpc_mutants[m][0] for m in kpc_ids], dtype=np.int64)
    elif not args.skip_annotations:
        print("[25_sae] KPC-2 inputs missing; kpc2 families skipped", flush=True)

    # ---- Omega-loop hypergeometric on max-activating mutants (TEM + KPC pools)
    def omega_family(F_pool: np.ndarray, positions: np.ndarray, name: str) -> None:
        n_pool = F_pool.shape[0]
        if n_pool < 10:
            return
        n_top = int(min(max(10, math.ceil(0.05 * n_pool)), 200, n_pool))
        in_omega = omega_flags(positions, args.omega_start, args.omega_end)
        K = int(in_omega.sum())
        if K < 1:
            families[name] = (np.zeros(n_latent), np.ones(n_latent), n_pool)
            return
        sf_table = [hypergeom_sf(k, n_pool, K, n_top) for k in range(n_top + 1)]
        enrich = np.zeros(n_latent, dtype=np.float64)
        p = np.ones(n_latent, dtype=np.float64)
        base = K / n_pool
        for j in range(n_latent):
            top = np.argpartition(F_pool[:, j], -n_top)[-n_top:]
            k_obs = int(in_omega[top].sum())
            enrich[j] = (k_obs / n_top) / base if base > 0 else 0.0
            p[j] = sf_table[k_obs]
        families[name] = (enrich, p, n_pool)

    if tem1_F is not None:
        tem_pos = np.array([tem1_mutants[m][0] for m in sorted(tem1_index)], dtype=np.int64)
        omega_family(tem1_F, tem_pos, "omega_tem1")
    if kpc_F is not None and kpc_positions is not None:
        omega_family(kpc_F, kpc_positions, "omega_kpc2")

    # ---- FDR: per-family q (kept) + pooled family x latent BH for global calls
    ann_rows: list[list] = []
    pooled_q = pooled_bh_fdr({fam: p for fam, (_, p, _) in families.items()})
    best_pooled_q = np.ones(n_latent, dtype=np.float64)
    for fam, (effect, p, n_obs) in families.items():
        q = bh_fdr(p)          # within-family q, reported as before
        q_pool = pooled_q[fam]  # one BH pool over every family x latent test
        best_pooled_q = np.minimum(best_pooled_q, q_pool)
        for j in range(n_latent):
            ann_rows.append([j, fam, n_obs, f"{float(effect[j]):.6g}",
                             f"{float(p[j]):.6g}", f"{float(q[j]):.6g}",
                             f"{float(q_pool[j]):.6g}"])
    out_dir.mkdir(parents=True, exist_ok=True)
    ann_path = out_dir / "latent_annotations.csv"
    ann_sha = write_csv_with_sha(
        ann_path,
        ["latent_id", "test", "n", "statistic", "p", "q", "q_pooled"],
        ann_rows,
    )

    # ---- top-latent max-activating training sequences
    sig = np.nonzero(best_pooled_q < 0.05)[0]
    max_act = F_train.max(axis=0)
    if sig.size:
        order = sig[np.lexsort((-max_act[sig], best_pooled_q[sig]))][: args.max_latents]
    else:
        order = np.argsort(max_act)[::-1][: args.max_latents]
    top_rows = _top_activating_rows(
        [int(j) for j in order], F_train, train_ids, records, args.top_k
    )
    top_path = out_dir / "latent_top_activating.csv"
    top_sha = write_csv_with_sha(
        top_path,
        ["latent_id", "rank", "seq_id", "activation", "sequence"],
        top_rows,
    )

    n_sig = int((best_pooled_q < 0.05).sum())
    n_sig_family = sum(
        int((bh_fdr(p) < 0.05).sum()) for _, p, _ in families.values()
    )
    print(f"[25_sae] annotations: families={sorted(families)} rows={len(ann_rows)} "
          f"latents_pooled_q<0.05={n_sig} (per-family q<0.05 test-count={n_sig_family}; "
          f"global calls use pooled family x latent BH, never cross-family min-q)",
          flush=True)
    print(f"[25_sae] wrote {ann_path} sha256={ann_sha[:12]}", flush=True)
    print(f"[25_sae] wrote {top_path} rows={len(top_rows)} sha256={top_sha[:12]}", flush=True)
    return 0


# ------------------------------------------------------------------- CLI


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="25_sae.py",
        description="Stage 8 SAE interpretability: extract / train / analyze",
    )
    sub = ap.add_subparsers(dest="command", required=True)

    p_ex = sub.add_parser("extract", help="ESMC layer-L mean-pool embeddings -> npz")
    p_ex.add_argument("--fasta", type=Path, default=DEFAULT_FASTA)
    p_ex.add_argument("--variants", type=Path, default=None,
                      help="optional amrfinder_variants.csv for unique allele-id expansion")
    p_ex.add_argument("--layer", type=int, default=18,
                      help=f"ESMC hidden_states index 1..{ESMC_N_LAYERS} (default 18)")
    p_ex.add_argument("--out", type=Path, default=None,
                      help="default: results/embeddings/esmc600m_allele_L<layer>.npz")
    p_ex.add_argument("--device", default=None, help="cuda/mps/cpu (default: auto)")
    p_ex.add_argument("--batch-size", type=int, default=None)
    p_ex.add_argument("--limit", type=int, default=None)
    p_ex.add_argument("--force", action="store_true", help="ignore cache, re-embed all")
    p_ex.set_defaults(func=cmd_extract)

    p_tr = sub.add_parser("train", help="npz -> SAE weights + meta.json")
    p_tr.add_argument("--npz", type=Path, default=DEFAULT_EMB)
    p_tr.add_argument("--out-dir", type=Path, default=DEFAULT_SAE_DIR)
    p_tr.add_argument("--dict-size", type=int, default=32768)
    p_tr.add_argument("--l1", type=float, default=0.02)
    p_tr.add_argument("--batch-size", type=int, default=1024)
    p_tr.add_argument("--epochs", type=int, default=50)
    p_tr.add_argument("--lr", type=float, default=3e-4)
    p_tr.add_argument("--seed", type=int, default=42)
    p_tr.set_defaults(func=cmd_train)

    p_an = sub.add_parser("analyze", help="latent activations -> annotated FDR tables")
    p_an.add_argument("--npz", type=Path, default=DEFAULT_EMB)
    p_an.add_argument("--sae-dir", type=Path, default=DEFAULT_SAE_DIR)
    p_an.add_argument("--out-dir", type=Path, default=DEFAULT_SAE_DIR)
    p_an.add_argument("--fasta", type=Path, default=DEFAULT_FASTA)
    p_an.add_argument("--tem1-dir", type=Path, default=DEFAULT_TEM1_DIR)
    p_an.add_argument("--kpc2-csv", type=Path, default=DEFAULT_KPC2_CSV)
    p_an.add_argument("--layer", type=int, default=18, help="fallback when meta.json lacks layer")
    p_an.add_argument("--omega-start", type=int, default=163)
    p_an.add_argument("--omega-end", type=int, default=182)
    p_an.add_argument("--top-k", type=int, default=10, help="max-activating seqs per top latent")
    p_an.add_argument("--max-latents", type=int, default=50)
    p_an.add_argument("--mutant-limit", type=int, default=None,
                      help="cap unique mutants per pool (smoke tests)")
    p_an.add_argument("--skip-annotations", action="store_true",
                      help="train-set max-activating table only; empty annotation rows")
    p_an.add_argument("--force-embed", action="store_true")
    p_an.add_argument("--device", default=None)
    p_an.add_argument("--batch-size", type=int, default=None)
    p_an.set_defaults(func=cmd_analyze)
    return ap


def _apply_extract_defaults(args) -> None:
    if getattr(args, "command", None) == "extract" and args.out is None:
        args.out = REPO / f"results/embeddings/esmc600m_allele_L{args.layer}.npz"


def main(argv: list[str] | None = None) -> int:
    ap = build_parser()
    args = ap.parse_args(argv)
    _apply_extract_defaults(args)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
