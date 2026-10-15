#!/usr/bin/env python3
"""Stage 6 RQ5: multi-task per-drug heads on a shared ESMC backbone.

One model predicts every G1 PASS cell at once: shared backbone + **每药一个
头**（17 个 (species, drug) 任务，来自
``audit_v3/g1_counts_with_clones.csv`` 的 PASS / PASS+CLONE_WARNING 格，
按 species 展开）。同接口沿用 ft_01/ft_02：frozen splits contract v2 经
``16_kmer_baseline.verified_split``（import 不复制）、3 seed、
``--outer-fold`` 外层折、组不相交内层 valid、early stop、--dry-run。

**序数头选型（简单实现，注明）**：采用**每药独立 sigmoid 二分类头组**
（17 × MLP 头，输出 (B, 17) logit）。开发标签按 15 号脚本契约只有 S/R
二值（无 I / MIC 分档），CORAL 式累积序数头当前没有监督信号可训；作为
MIC 分档真值的预备通路，本文件同时提供纯函数 ``coral_category_probs``
（累积 logit → 类别概率，带单调性钳制）与 ``coral_expected_grade``
（类别概率 → 期望等级），已有测试覆盖——真值接入后把每头输出扩为 K-1
即可切换，损失与评估接口不变。

* **样本 = 基因组，标签 = 任务向量**：等位逐条前向 → masked-mean 等位
  表示 → 基因组 mean pooling → 17 头输出。某基因组只对它有 AST 记录的
  任务贡献损失（mask）。
* **损失 = 各任务均值**：先在观测样本上算每任务 BCE 均值，再对本 batch
  有观测的任务取均值（``multitask_bce``）。
* 评估：**仍出每格 (species, drug) AUROC** 到 ``results/ft03/metrics_*``
  供与阶段 4 基线并表；per-fold 长表预测 CSV 供 grouped bootstrap。
* 模式：默认全量微调（``--full-finetune`` 显式开关）；``--frozen-head-only``
  冻结主干只训 17 头的对照。checkpoint 落 ``models/ft03/``（gitignored）。
  阈值 0.5 仅诊断，非临床操作点；不单独证 G2/G4。
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_SPLITS_DIR = REPO / "data/processed/splits"
DEFAULT_ALLELE_FASTA = REPO / "data/processed/allele_seqs.fa"
DEFAULT_VARIANTS = REPO / "data/processed/amrfinder_variants.csv"
DEFAULT_G1_COUNTS = REPO / "data/processed/audit_v3/g1_counts_with_clones.csv"
DEFAULT_OUT_DIR = REPO / "results/ft03"
DEFAULT_CKPT_DIR = REPO / "models/ft03"
ESM_REPO = Path.home() / "esm"

ALL_SPLITS = ("random", "genome_clonal", "family", "time")
MODEL_REPOS = {
    "esmc-300m": "biohub/ESMC-300M",
    "esmc-600m": "biohub/ESMC-600M",
}
DEFAULT_SEEDS = (42, 43, 44)
G1_PASS_VERDICTS = ("PASS", "PASS+CLONE_WARNING")
EXPECTED_G1_CELLS = 17
HEAD_DROPOUT = 0.1
MODE_FULL = "full"
MODE_FROZEN = "frozen-head"
LR_FULL = 2e-5
LR_FROZEN = 1e-3

_TORCH: dict = {}
_SCRIPTS: dict = {}


def _load_torch():
    """Lazy torch import: pure-logic helpers stay importable without it."""
    if "torch" not in _TORCH:
        import torch
        import torch.nn.functional as F

        _TORCH["torch"] = torch
        _TORCH["F"] = F
    return _TORCH["torch"], _TORCH["F"]


def load_script(name: str):
    """Import another repo script by file path (16's verified_split etc.)."""
    if name not in _SCRIPTS:
        scripts_dir = str(REPO / "scripts")
        if scripts_dir not in sys.path:
            sys.path.insert(0, scripts_dir)
        path = REPO / "scripts" / f"{name}.py"
        spec = importlib.util.spec_from_file_location(f"amr_{name}", path)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _SCRIPTS[name] = mod
    return _SCRIPTS[name]


def kmer16():
    """scripts/16_kmer_baseline.py — split contract checks are imported, not copied."""
    return load_script("16_kmer_baseline")


# ---------------------------------------------------------------------------
# Pure data logic (tested without torch)
# ---------------------------------------------------------------------------


def pack_allele_batch(genomes: list[list[str]]) -> tuple[list[str], list[int]]:
    """Flatten per-genome allele lists into one packed sequence list + counts."""
    flat: list[str] = []
    counts: list[int] = []
    for seqs in genomes:
        if not seqs:
            raise ValueError("genome with zero allele sequences must be filtered upstream")
        flat.extend(seqs)
        counts.append(len(seqs))
    if not flat:
        raise ValueError("empty allele batch")
    return flat, counts


def segment_mean(values: np.ndarray, counts: list[int]) -> np.ndarray:
    """(N, D) allele rows grouped by counts -> (B, D) per-genome mean pooling."""
    values = np.asarray(values)
    if values.ndim != 2:
        raise ValueError(f"values must be 2-D, got {values.shape}")
    if sum(counts) != len(values):
        raise ValueError(f"counts sum {sum(counts)} != rows {len(values)}")
    out = np.zeros((len(counts), values.shape[1]), dtype=values.dtype)
    start = 0
    for i, c in enumerate(counts):
        if c < 1:
            raise ValueError("every genome needs >=1 allele")
        out[i] = values[start:start + c].mean(axis=0)
        start += c
    return out


def load_allele_index(variants_path: Path, fasta_path: Path) -> tuple[dict[str, list[str]], dict]:
    """genome_id -> deduped observed bla allele sequences (embed-pipeline inputs).

    Joins ``amrfinder_variants.csv`` (row filter imported from
    ``17b_embed_alleles.protein_allele_rows``, not copied) with
    ``allele_seqs.fa`` (allele_id -> sequence, built by 17b). Alleles missing
    from the FASTA are dropped and counted; genomes left with zero sequences
    never enter the index and are counted later by ``build_multitask_samples``.
    """
    for p in (variants_path, fasta_path):
        if not Path(p).exists():
            raise FileNotFoundError(
                f"{p} not found (embed 管线产物：先跑 17b_embed_alleles 生成 "
                "allele_seqs.fa，再微调)"
            )
    m17 = load_script("17b_embed_alleles")
    variants = pd.read_csv(variants_path, dtype=str, keep_default_na=False)
    rows = m17.protein_allele_rows(variants)
    seqs = m17.read_fasta(fasta_path)
    index: dict[str, list[str]] = {}
    seen: dict[str, set[str]] = {}
    n_pairs = 0
    n_missing = 0
    for genome, allele in zip(
        rows["genome_id"].astype(str), rows["allele_id"].astype(str), strict=True
    ):
        n_pairs += 1
        seq = seqs.get(allele)
        if seq is None:
            n_missing += 1
            continue
        if allele in seen.setdefault(genome, set()):
            continue
        seen[genome].add(allele)
        index.setdefault(genome, []).append(seq)
    if not index:
        raise ValueError("no genome has a resolvable allele sequence; check 17b outputs")
    stats = {
        "n_variant_rows": int(len(rows)),
        "n_genome_allele_pairs": n_pairs,
        "n_pairs_allele_missing_in_fasta": n_missing,
        "n_genomes_with_alleles": len(index),
        "n_fasta_alleles": len(seqs),
    }
    return index, stats


def load_g1_tasks(path: Path, expected: int | None = None) -> list[tuple[str, str]]:
    """G1 PASS cells (species, drug) from g1_counts_with_clones.csv, sorted."""
    if not Path(path).exists():
        raise FileNotFoundError(path)
    df = pd.read_csv(path, dtype=str, keep_default_na=False)
    required = {"species", "drug", "verdict"}
    if required - set(df.columns):
        raise ValueError(f"g1_counts missing columns {sorted(required - set(df.columns))}")
    ok = df[df.verdict.isin(G1_PASS_VERDICTS)]
    tasks = sorted({(r.species, r.drug) for r in ok.itertuples(index=False)})
    if expected is not None and len(tasks) != expected:
        raise ValueError(
            f"expected {expected} G1 PASS cells, found {len(tasks)} in {path}; "
            "数据卡变更需同步更新 EXPECTED_G1_CELLS"
        )
    return tasks


def build_multitask_samples(
    labels: pd.DataFrame,
    indices: np.ndarray,
    group_ids: np.ndarray,
    tasks: list[tuple[str, str]],
    allele_index: dict[str, list[str]],
) -> tuple[list[dict], int]:
    """Label rows -> one sample per genome with a task-vector label + mask.

    Sample = ``{genome_id, group_id, seqs, y: (T,) float32, mask: (T,)}``;
    ``y[j]`` is R/S for tasks[j] when observed (mask 1), else masked out.
    Genomes with no usable allele sequence are skipped and counted.
    """
    task_col = {t: j for j, t in enumerate(tasks)}
    n_tasks = len(tasks)
    if n_tasks == 0:
        raise ValueError("empty task list")
    acc: dict[str, dict] = {}
    for i in np.asarray(indices, dtype=int):
        row = labels.iloc[int(i)]
        col = task_col.get((row.species, row.drug))
        if col is None:
            continue
        entry = acc.setdefault(
            row.genome_id,
            {
                "group_id": str(group_ids[int(i)]),
                "y": np.zeros(n_tasks, dtype=np.float32),
                "mask": np.zeros(n_tasks, dtype=np.float32),
            },
        )
        entry["y"][col] = 1.0 if row.sir == "R" else 0.0
        entry["mask"][col] = 1.0
    samples: list[dict] = []
    skipped = 0
    for genome_id, entry in acc.items():
        seqs = allele_index.get(genome_id)
        if not seqs:
            skipped += 1
            continue
        samples.append(
            {
                "genome_id": genome_id,
                "group_id": entry["group_id"],
                "seqs": list(seqs),
                "y": entry["y"],
                "mask": entry["mask"],
            }
        )
    return samples, skipped


def observed_counts(samples: list[dict], n_tasks: int) -> np.ndarray:
    """Per-task observed sample count (for metrics rows / class sanity)."""
    if not samples:
        return np.zeros(n_tasks, dtype=np.int64)
    mask = np.stack([s["mask"] for s in samples])
    return mask.sum(axis=0).astype(np.int64)


def coral_category_probs(threshold_logits: np.ndarray) -> np.ndarray:
    """(…, K-1) cumulative CORAL logits (score k ~ P(y > k)) -> (…, K) probs.

    Sigmoid scores are forced non-increasing along the threshold axis
    (``np.minimum.accumulate``) so implied thresholds stay ordered; category
    probabilities are differences of consecutive scores and sum to 1.
    """
    z = np.clip(np.asarray(threshold_logits, dtype=np.float64), -60.0, 60.0)
    if z.ndim < 1 or z.shape[-1] < 1:
        raise ValueError("threshold_logits needs a (K-1) axis with K-1 >= 1")
    q = 1.0 / (1.0 + np.exp(-z))
    q = np.minimum.accumulate(q, axis=-1)
    parts = [1.0 - q[..., :1], q[..., :-1] - q[..., 1:], q[..., -1:]]
    probs = np.concatenate(parts, axis=-1)
    return np.clip(probs, 0.0, 1.0)


def coral_expected_grade(probs: np.ndarray) -> np.ndarray:
    """(…, K) category probabilities -> expected grade in [0, K-1]."""
    probs = np.asarray(probs, dtype=np.float64)
    if probs.ndim < 1 or probs.shape[-1] < 2:
        raise ValueError("probs needs a (K,) axis with K >= 2")
    return probs @ np.arange(probs.shape[-1], dtype=np.float64)


def group_train_valid_split(
    indices: np.ndarray, group_ids: np.ndarray, val_fraction: float, seed: int
) -> tuple[np.ndarray, np.ndarray]:
    """Group-disjoint (clone-safe) inner train/valid split for early stopping."""
    if not 0.0 < val_fraction < 1.0:
        raise ValueError("val_fraction must be in (0, 1)")
    indices = np.asarray(indices, dtype=int)
    if len(indices) == 0:
        raise ValueError("empty train indices")
    groups = np.asarray(group_ids)[indices]
    uniq = np.array(sorted(set(groups.tolist())))
    rng = np.random.default_rng(seed)
    order = rng.permutation(len(uniq))
    n_target = max(1, int(round(len(indices) * val_fraction)))
    val_groups: list[str] = []
    acc = 0
    for gi in order:
        if acc >= n_target:
            break
        if len(val_groups) + 1 >= len(uniq):
            break  # never consume every group
        val_groups.append(str(uniq[gi]))
        acc += int((groups == uniq[gi]).sum())
    if not val_groups:
        val_groups = [str(uniq[order[-1]])]
    is_val = np.isin(groups, np.array(val_groups))
    if is_val.all() or not is_val.any():
        raise ValueError(
            f"cannot build inner split: {len(uniq)} groups, val_fraction={val_fraction}"
        )
    return indices[~is_val], indices[is_val]


def select_best(scores: list[float], patience: int) -> tuple[int, bool]:
    """(best_index, should_stop) for higher-is-better early-stopping scores."""
    if not scores:
        raise ValueError("empty score history")
    if patience < 1:
        raise ValueError("patience must be >=1")
    best_i = int(np.argmax(scores))
    return best_i, (len(scores) - 1 - best_i) >= patience


def cell_slug(species: str, drug: str) -> str:
    return re.sub(r"[^a-z0-9]+", "-", f"{species}-{drug}".lower()).strip("-")


def parse_seeds(text: str) -> tuple[int, ...]:
    seeds = tuple(int(s) for s in text.split(",") if s.strip())
    if not seeds:
        raise ValueError("no seeds given")
    return seeds


# ---------------------------------------------------------------------------
# Model plumbing (torch/esm lazily imported)
# ---------------------------------------------------------------------------


def resolve_device(spec: str):
    torch, _ = _load_torch()
    if spec != "auto":
        return torch.device(spec)
    if torch.cuda.is_available():
        return torch.device("cuda")
    mps = getattr(torch.backends, "mps", None)
    if mps is not None and mps.is_available():
        return torch.device("mps")
    return torch.device("cpu")


def load_backbone(model_name: str, device, local_files_only: bool = True):
    """Bare ESMC encoder; checkpoint keys adapt automatically (hub loader)."""
    torch, _ = _load_torch()
    if str(ESM_REPO) not in sys.path:
        sys.path.insert(0, str(ESM_REPO))
    from esm.models.esmc import EsmcModel

    dtype = torch.bfloat16 if device.type in ("cuda", "mps") else torch.float32
    model = EsmcModel.from_pretrained(
        MODEL_REPOS[model_name],
        device=str(device),
        dtype=dtype,
        local_files_only=local_files_only,
    )
    print(f"[backbone] {model_name} -> {MODEL_REPOS[model_name]} "
          f"device={device.type} dtype={dtype} local_files_only={local_files_only}",
          flush=True)
    return model.eval()


def freeze_backbone(backbone) -> int:
    """frozen-head mode: detach every backbone parameter; return count."""
    n = 0
    for p in backbone.parameters():
        p.requires_grad_(False)
        n += 1
    print(f"[frozen] backbone frozen ({n} params); per-drug heads only", flush=True)
    return n


def build_head(hidden: int):
    """One per-drug head (same MLP capacity as ft_01/ft_02's single head)."""
    torch, _ = _load_torch()
    nn = torch.nn
    return nn.Sequential(
        nn.Linear(hidden, hidden),
        nn.Dropout(HEAD_DROPOUT),
        nn.Tanh(),
        nn.Dropout(HEAD_DROPOUT),
        nn.Linear(hidden, 1),
    )


def build_heads(hidden: int, n_tasks: int):
    torch, _ = _load_torch()
    return torch.nn.ModuleList([build_head(hidden) for _ in range(n_tasks)])


def build_net(backbone, heads):
    """Allele forward -> masked-mean allele rep -> genome mean -> per-drug heads."""
    torch, _ = _load_torch()
    nn = torch.nn

    class MultitaskGenomeNet(nn.Module):
        def __init__(self, backbone_mod, heads_mod):
            super().__init__()
            self.backbone = backbone_mod
            self.heads = heads_mod

        def forward(self, input_ids, attention_mask, counts):
            out = self.backbone(input_ids=input_ids, attention_mask=attention_mask)
            h = out.last_hidden_state  # (n_alleles, T, D)
            m = attention_mask.unsqueeze(-1).to(h.dtype)
            allele = (h * m).sum(dim=1) / m.sum(dim=1).clamp(min=1.0)  # masked mean
            idx = torch.repeat_interleave(
                torch.arange(len(counts), device=allele.device),
                torch.as_tensor(counts, device=allele.device),
            )
            genome = torch.zeros(
                len(counts), allele.shape[1], dtype=allele.dtype, device=allele.device
            )
            genome.index_add_(0, idx, allele)
            genome = genome / torch.as_tensor(counts, dtype=genome.dtype,
                                              device=genome.device).unsqueeze(1)
            return torch.cat([head(genome) for head in self.heads], dim=1)

    return MultitaskGenomeNet(backbone, heads)


def enable_gradient_checkpointing(backbone) -> int:
    """Per-block activation checkpointing; ESMC exposes no native API."""
    torch, _ = _load_torch()
    if hasattr(backbone, "gradient_checkpointing_enable"):
        backbone.gradient_checkpointing_enable()
        print("[ckpt] native gradient_checkpointing_enable()", flush=True)
        return -1
    stack = getattr(backbone, "transformer", None)
    blocks = getattr(stack, "blocks", None)
    if blocks is None:
        print("[warn] no gradient checkpointing API found on this ESMC build; "
              "use smaller --batch-size/--grad-accum to fit VRAM", flush=True)
        return 0
    from torch.utils.checkpoint import checkpoint

    n = 0
    for block in blocks:
        if getattr(block, "_ft03_ckpt", False):
            continue
        orig = block.forward

        def wrapped(x, sequence_id=None, output_attentions=False, _orig=orig):
            return checkpoint(_orig, x, sequence_id, output_attentions,
                              use_reentrant=False)

        block.forward = wrapped
        block._ft03_ckpt = True
        n += 1
    print(f"[ckpt] wrapped {n} transformer blocks with torch.utils.checkpoint "
          "(use_reentrant=False)", flush=True)
    return n


def multitask_bce(logits, y, mask):
    """Loss = 各任务均值: per-task masked BCE mean, then mean over observed tasks."""
    torch, F = _load_torch()
    per_elem = F.binary_cross_entropy_with_logits(logits, y, reduction="none") * mask
    denom = mask.sum(dim=0).clamp(min=1.0)
    per_task = per_elem.sum(dim=0) / denom
    observed = mask.sum(dim=0) > 0
    if not bool(observed.any()):
        raise ValueError("batch has no observed task labels")
    return per_task[observed].mean()


def encode_batch(tok, samples, args, device):
    """Tokenize the packed allele batch; returns (ids, mask, counts) on device."""
    flat, counts = pack_allele_batch([s["seqs"] for s in samples])
    enc = tok(flat, return_tensors="pt", padding=True, truncation=True,
              max_length=args.max_length)
    return (enc["input_ids"].to(device), enc["attention_mask"].to(device), counts)


# ---------------------------------------------------------------------------
# Training / evaluation
# ---------------------------------------------------------------------------


def make_step_fn(args, tok, device):
    torch, _ = _load_torch()

    def step_fn(net, batch):
        ids, mask, counts = encode_batch(tok, batch, args, device)
        y = torch.as_tensor(np.stack([s["y"] for s in batch]), device=device)
        m = torch.as_tensor(np.stack([s["mask"] for s in batch]), device=device)
        with torch.autocast(device_type=device.type, dtype=torch.bfloat16,
                            enabled=(device.type == "cuda")):
            logits = net(ids, mask, counts)
            return multitask_bce(logits, y, m)

    return step_fn


def predict_multitask(args, net, tok, samples, device):
    """Stacked (Y, P, M) matrices of shape (n_samples, n_tasks)."""
    torch, _ = _load_torch()
    ys: list[np.ndarray] = []
    ps: list[np.ndarray] = []
    ms: list[np.ndarray] = []
    net.eval()
    with torch.no_grad():
        for start in range(0, len(samples), args.batch_size):
            batch = samples[start:start + args.batch_size]
            ids, mask, counts = encode_batch(tok, batch, args, device)
            logits = net(ids, mask, counts)
            ps.append(torch.sigmoid(logits.float()).cpu().numpy())
            ys.append(np.stack([s["y"] for s in batch]))
            ms.append(np.stack([s["mask"] for s in batch]))
    return np.concatenate(ys), np.concatenate(ps), np.concatenate(ms)


def cell_aurocs(y: np.ndarray, p: np.ndarray, mask: np.ndarray, auroc_fn):
    """Per-task AUROC on observed rows; NaN when a task has <2 classes."""
    out = []
    for j in range(y.shape[1]):
        obs = mask[:, j] > 0
        if not obs.any():
            out.append(math.nan)
            continue
        out.append(float(auroc_fn(y[obs, j].astype(np.int64), p[obs, j])))
    return out


def make_eval_fn(args, tok, device, auroc_fn, n_tasks: int):
    def eval_fn(net, samples):
        y, p, m = predict_multitask(args, net, tok, samples, device)
        scores = [s for s in cell_aurocs(y, p, m, auroc_fn) if np.isfinite(s)]
        if scores:
            return float(np.mean(scores)), "mean_cell_auroc"
        eps = np.clip(p, 1e-6, 1 - 1e-6)
        nll = -(y * np.log(eps) + (1 - y) * np.log(1 - eps)) * m
        return float(nll.sum() / max(m.sum(), 1.0)) * -1.0, "neg_valid_bce"

    return eval_fn


def fit(args, net, samples_tr, samples_va, seed, device, step_fn, eval_fn,
        frozen_backbone: bool = False) -> dict:
    """Epoch loop with grad accumulation, early stop on valid mean AUROC."""
    torch, _ = _load_torch()
    torch.manual_seed(seed)
    params = [p for p in net.parameters() if p.requires_grad]
    if not params:
        raise ValueError("no trainable parameters")
    trainable_names = {n for n, p in net.named_parameters() if p.requires_grad}
    opt = torch.optim.AdamW(params, lr=args.lr, weight_decay=args.weight_decay)
    rng = np.random.default_rng(seed)

    best = {"score": -math.inf, "state": None, "epoch": -1, "metric": None}
    history: list[float] = []
    metric_name = "mean_cell_auroc"
    for epoch in range(args.max_epochs):
        net.train()
        if frozen_backbone and hasattr(net, "backbone"):
            net.backbone.eval()
        order = rng.permutation(len(samples_tr))
        starts = list(range(0, len(samples_tr), args.batch_size))
        groups = [starts[i:i + args.grad_accum]
                  for i in range(0, len(starts), args.grad_accum)]
        for group in groups:
            opt.zero_grad(set_to_none=True)
            for st in group:
                batch = [samples_tr[int(i)] for i in order[st:st + args.batch_size]]
                loss = step_fn(net, batch) / len(group)
                loss.backward()
            if args.grad_clip > 0:
                torch.nn.utils.clip_grad_norm_(params, args.grad_clip)
            opt.step()

        score, metric_name = eval_fn(net, samples_va)
        history.append(score)
        best_i, stop = select_best(history, args.patience)
        if best_i == len(history) - 1:
            best = {
                "score": score,
                "state": {
                    k: v.detach().cpu().clone()
                    for k, v in net.state_dict().items()
                    if k in trainable_names
                },
                "epoch": epoch,
                "metric": metric_name,
            }
        print(f"    epoch {epoch:02d} valid_{metric_name}={score:.4f} "
              f"best={best['score']:.4f}@{best['epoch']}", flush=True)
        if stop:
            print(f"    early stop at epoch {epoch} "
                  f"({len(history) - 1 - best_i} epochs no improvement)", flush=True)
            break

    if best["state"] is None:
        raise RuntimeError("training produced no best checkpoint")
    net.load_state_dict(best["state"], strict=False)
    return {"best_epoch": best["epoch"], "best_score": float(best["score"]),
            "val_metric": best["metric"], "history": history}


def save_checkpoint(args, net, mode: str, seed: int, meta: dict) -> Path:
    torch, _ = _load_torch()
    seed_dir = Path(args.ckpt_dir) / f"seed{seed}"
    seed_dir.mkdir(parents=True, exist_ok=True)
    payload: dict = {"meta": meta, "mode": mode}
    if mode == MODE_FULL and not args.no_save_backbone:
        payload["net"] = {k: v.detach().cpu() for k, v in net.state_dict().items()}
    else:
        payload["heads"] = {k: v.detach().cpu() for k, v in net.heads.state_dict().items()}
    torch.save(payload, seed_dir / "checkpoint.pt")
    (seed_dir / "meta.json").write_text(
        json.dumps(meta, indent=2, ensure_ascii=False) + "\n"
    )
    return seed_dir


# ---------------------------------------------------------------------------
# CLI / orchestration
# ---------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    p.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    p.add_argument("--allele-fasta", type=Path, default=DEFAULT_ALLELE_FASTA,
                   help="allele_id -> sequence FASTA (17b_embed_alleles output)")
    p.add_argument("--variants", type=Path, default=DEFAULT_VARIANTS,
                   help="amrfinder_variants.csv; genome -> allele calls (17b filter)")
    p.add_argument("--g1-counts", type=Path, default=DEFAULT_G1_COUNTS,
                   help="G1 verdict table; PASS/PASS+CLONE_WARNING cells = tasks")
    p.add_argument("--outer-fold", default="random", choices=list(ALL_SPLITS),
                   help="frozen split used as the outer CV fold")
    p.add_argument("--species", default="", help="comma filter over task species")
    p.add_argument("--drugs", default="", help="comma filter over task drugs")
    p.add_argument("--model", default="esmc-300m", choices=sorted(MODEL_REPOS))
    p.add_argument("--full-finetune", action="store_true",
                   help="train every backbone parameter (default mode; explicit switch)")
    p.add_argument("--frozen-head-only", action="store_true",
                   help="freeze the backbone, train the 17 heads only")
    p.add_argument("--no-save-backbone", action="store_true",
                   help="full mode: save head weights only (disk-constrained runs)")
    p.add_argument("--seeds", default=",".join(map(str, DEFAULT_SEEDS)))
    p.add_argument("--batch-size", type=int, default=4, help="genomes per micro-batch")
    p.add_argument("--grad-accum", type=int, default=4, help="micro-batches per step")
    p.add_argument("--max-epochs", type=int, default=30)
    p.add_argument("--patience", type=int, default=5,
                   help="early stop on valid mean per-cell AUROC")
    p.add_argument("--inner-val-fraction", type=float, default=0.15,
                   help="group-disjoint inner valid fraction from outer train")
    p.add_argument("--lr", type=float, default=None,
                   help=f"defaults: {LR_FULL:g} full / {LR_FROZEN:g} frozen-head")
    p.add_argument("--weight-decay", type=float, default=0.01)
    p.add_argument("--grad-clip", type=float, default=1.0, help="0 disables")
    p.add_argument("--max-length", type=int, default=1024, help="allele token cap")
    p.add_argument("--gradient-checkpointing", action="store_true", default=True)
    p.add_argument("--no-gradient-checkpointing", dest="gradient_checkpointing",
                   action="store_false")
    p.add_argument("--device", default="auto", help="auto|cuda|mps|cpu")
    p.add_argument("--allow-hub-download", action="store_true",
                   help="default is local_files_only weights")
    p.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    p.add_argument("--ckpt-dir", type=Path, default=DEFAULT_CKPT_DIR)
    p.add_argument("--dry-run", action="store_true",
                   help="build data + model + first batch, print shapes, "
                        "then stop before the first forward; writes no files")
    return p


def resolve_mode(args) -> str:
    if args.full_finetune and args.frozen_head_only:
        raise SystemExit("--full-finetune and --frozen-head-only are mutually exclusive")
    if args.frozen_head_only:
        return MODE_FROZEN
    return MODE_FULL


def validate_args(args, mode: str) -> list[tuple[str, str]]:
    if args.batch_size < 1 or args.grad_accum < 1:
        raise ValueError("batch-size and grad-accum must be >=1")
    if args.max_epochs < 1 or args.patience < 1:
        raise ValueError("max-epochs/patience must be >=1")
    if not 0.0 < args.inner_val_fraction < 1.0:
        raise ValueError("inner-val-fraction must be in (0, 1)")
    if args.lr is None:
        args.lr = LR_FROZEN if mode == MODE_FROZEN else LR_FULL
    if args.lr <= 0:
        raise ValueError("lr must be >0")
    tasks = load_g1_tasks(args.g1_counts, expected=EXPECTED_G1_CELLS)
    species_filter = {s.strip() for s in args.species.split(",") if s.strip()}
    drugs_filter = {d.strip() for d in args.drugs.split(",") if d.strip()}
    tasks = [t for t in tasks
             if (not species_filter or t[0] in species_filter)
             and (not drugs_filter or t[1] in drugs_filter)]
    if not tasks:
        raise ValueError("no G1 tasks left after --species/--drugs filters")
    return tasks


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    mode = resolve_mode(args)
    tasks = validate_args(args, mode)
    seeds = parse_seeds(args.seeds)
    n_tasks = len(tasks)
    print(f"[mode] {mode} model={args.model} lr={args.lr:g} tasks={n_tasks}",
          flush=True)

    s16 = kmer16()
    labels, _ = s16.split_module().load_labels(args.labels)
    label_sha = s16.sha256_file(args.labels)
    split, contract = s16.verified_split(
        args.splits_dir / f"{args.outer_fold}.npz", labels, label_sha
    )
    group_ids = np.asarray(split["group_ids"])
    allele_index, allele_stats = load_allele_index(args.variants, args.allele_fasta)
    print(f"[data] labels={len(labels)} rows sha={label_sha[:12]} "
          f"split={args.outer_fold} (schema {contract['schema_version']}, "
          f"group_key={contract['group_key']}) alleles={allele_stats} "
          f"tasks={n_tasks} seeds={seeds}", flush=True)

    samples_tr_all, skip_tr = build_multitask_samples(
        labels, split["train_idx"], group_ids, tasks, allele_index
    )
    samples_te, skip_te = build_multitask_samples(
        labels, split["test_idx"], group_ids, tasks, allele_index
    )
    print(f"[multitask] train_genomes={len(samples_tr_all)} "
          f"test_genomes={len(samples_te)} "
          f"skipped_no_allele={skip_tr + skip_te}", flush=True)
    if not samples_tr_all or not samples_te:
        raise SystemExit("no trainable genomes after allele filtering; "
                         "check 17b/allele_seqs outputs")

    device = resolve_device(args.device)
    if str(ESM_REPO) not in sys.path:
        sys.path.insert(0, str(ESM_REPO))
    from esm.models.esmc import EsmcTokenizer

    tok = EsmcTokenizer()

    pred_rows: list[dict] = []
    metric_rows: list[dict] = []
    dry_done = False

    for seed in seeds:
        tr_pos, va_pos = group_train_valid_split(
            np.arange(len(samples_tr_all)),
            np.array([s["group_id"] for s in samples_tr_all]),
            args.inner_val_fraction, seed,
        )
        samples_tr = [samples_tr_all[int(i)] for i in tr_pos]
        samples_va = [samples_tr_all[int(i)] for i in va_pos]
        n_tr = observed_counts(samples_tr, n_tasks)
        n_va = observed_counts(samples_va, n_tasks)
        n_te = observed_counts(samples_te, n_tasks)

        base = load_backbone(args.model, device,
                             local_files_only=not args.allow_hub_download)
        if mode == MODE_FROZEN:
            freeze_backbone(base)
        elif args.gradient_checkpointing and device.type != "cpu":
            enable_gradient_checkpointing(base)
        heads = build_heads(int(base.config.hidden_size), n_tasks)
        net = build_net(base, heads).to(device)

        # ---- dry-run: first batch materialized, then stop before forward ----
        if args.dry_run:
            ids, mask, counts = encode_batch(tok, samples_tr, args, device)
            n_trainable = sum(p.numel() for p in net.parameters() if p.requires_grad)
            print(f"[dry-run] first batch: ids={tuple(ids.shape)} "
                  f"mask={tuple(mask.shape)} counts={counts} tasks={n_tasks} "
                  f"trainable_params={n_trainable} device={device.type} "
                  f"| train={len(samples_tr)} valid={len(samples_va)} "
                  f"test={len(samples_te)} | stop before first forward; "
                  "no files written", flush=True)
            dry_done = True
            break

        print(f"[seed] {seed} mode={mode} train={len(samples_tr)} "
              f"valid={len(samples_va)} test={len(samples_te)} "
              f"skipped_no_allele={skip_tr + skip_te}", flush=True)
        step_fn = make_step_fn(args, tok, device)
        eval_fn = make_eval_fn(args, tok, device, s16.auroc, n_tasks)
        summary = fit(args, net, samples_tr, samples_va, seed, device,
                      step_fn, eval_fn, frozen_backbone=(mode == MODE_FROZEN))
        meta = {"seed": seed, "outer_fold": args.outer_fold,
                "model": args.model, "mode": mode, "tasks": [list(t) for t in tasks],
                "labels_sha256": label_sha,
                "split_arrays_sha256": contract.get("arrays_sha256"),
                "best_epoch": summary["best_epoch"],
                "best_valid_score": summary["best_score"],
                "valid_metric": summary["val_metric"],
                "n_train_genomes": len(samples_tr),
                "n_valid_genomes": len(samples_va),
                "n_test_genomes": len(samples_te),
                "n_skipped_no_allele": skip_tr + skip_te,
                "head_design": "independent per-drug binary head group "
                               "(CORAL helpers ready, not trained)"}
        save_checkpoint(args, net, mode, seed, meta)

        y_te, p_te, m_te = predict_multitask(args, net, tok, samples_te, device)
        aurocs = cell_aurocs(y_te, p_te, m_te, s16.auroc)
        for j, (species, drug) in enumerate(tasks):
            status = "OK" if np.isfinite(aurocs[j]) else "SINGLE_CLASS_TEST"
            metric_rows.append(
                {"outer_fold": args.outer_fold, "seed": seed, "species": species,
                 "drug": drug, "model": args.model, "mode": mode,
                 "status": status, "n_train": int(n_tr[j]),
                 "n_valid": int(n_va[j]), "n_test": int(n_te[j]),
                 "n_skipped_no_allele": skip_tr + skip_te,
                 "best_epoch": summary["best_epoch"],
                 "valid_metric": summary["val_metric"],
                 "best_valid_score": summary["best_score"],
                 "test_auroc": float(aurocs[j])}
            )
            obs = m_te[:, j] > 0
            for i in np.flatnonzero(obs):
                s = samples_te[int(i)]
                pred_rows.append(
                    {"outer_fold": args.outer_fold, "seed": seed,
                     "species": species, "drug": drug,
                     "genome_id": s["genome_id"], "group_id": s["group_id"],
                     "y_true": int(y_te[int(i), j]),
                     "y_prob": float(p_te[int(i), j])}
                )
        n_ok = sum(1 for r in metric_rows
                   if r.get("seed") == seed and r.get("status") == "OK")
        print(f"    seed {seed}: {n_ok}/{n_tasks} cells OK "
              f"(mean valid {summary['val_metric']}="
              f"{summary['best_score']:.4f})", flush=True)

    if dry_done:
        print("[dry-run] OK", flush=True)
        return 0

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    preds_path = out_dir / f"preds_{args.outer_fold}.csv"
    pd.DataFrame(pred_rows).to_csv(preds_path, index=False)
    metrics_path = out_dir / f"metrics_{args.outer_fold}.csv"
    pd.DataFrame(metric_rows).to_csv(metrics_path, index=False)
    provenance = {"labels_sha256": label_sha,
                  "split_arrays_sha256": contract.get("arrays_sha256"),
                  "outer_fold": args.outer_fold, "seeds": list(seeds),
                  "model": args.model, "mode": mode, "n_tasks": n_tasks,
                  "tasks": [list(t) for t in tasks],
                  "full_finetune_flag": bool(args.full_finetune),
                  "lr": args.lr, "allele_stats": allele_stats,
                  "sample_unit": "genome_id (multi-label over G1 cells)",
                  "loss": "mean over observed per-task BCE",
                  "threshold_role": "diagnostic, not clinical",
                  "pooling": "allele masked-mean -> genome mean; per-drug heads",
                  "g2": "NOT_EVALUATED", "g4": "NOT_EVALUATED"}
    (out_dir / f"provenance_{args.outer_fold}.json").write_text(
        json.dumps(provenance, indent=2, ensure_ascii=False) + "\n"
    )
    n_ok = sum(1 for r in metric_rows if r.get("status") == "OK")
    print(f"[done] {len(pred_rows)} prediction rows -> {preds_path}; "
          f"{n_ok}/{len(metric_rows)} cell-seed metrics -> {metrics_path}",
          flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
