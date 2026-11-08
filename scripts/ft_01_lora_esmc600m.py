#!/usr/bin/env python3
"""Stage 6 tier 2/5: LoRA fine-tune ESMC on study-A genome×drug labels.

Five-tier fine-tuning economics (proposal §6): this script covers
**LoRA-600M (tier 2, win4070)** and **LoRA-6B (tier 5 stretch, m3max via
``--model esmc-6b``). Tier 1/3/4 live in ft_02; the multi-task ordinal head
(RQ5) lives in ft_03.

Design decisions (locked for the skeleton; iterate only after smoke):

* **微调对象 = 等位序列 → 基因组标签**。研究 A 的 presence 特征不可微、标签在
  genome×drug 级，所以微调样本 = 一个基因组的 ≥1 条 bla 等位序列：
  等位逐条前向 → masked-mean 得等位表示 → 对等位 mean pooling 得基因组表示
  （``segment_mean``）→ 基因组级二分类 BCE。标签不落到单条等位上，评估与
  grouped bootstrap 仍在基因组级 —— 与 3.6-d 评估口径（样本单元 genome×drug）
  保持一致。
* **LoRA 目标模块自适应、不写死**：ESMC block 的 Linear/fused 权重随
  transformer-engine 是否安装而变（``nn.Linear`` vs ``te.*`` + 裸
  ``nn.Parameter``）。运行时枚举并打印 target_modules / target_parameters
  候选；真实训练（非 ``--dry-run``）必须 ``--confirm-lora-targets`` 或显式
  ``--lora-targets`` / ``--lora-param-targets`` 才继续，人工/日志确认后才开跑。
* 数据：``data/processed/audit_v3/labels_genome_drug.csv`` + 等位序列
  （embed 管线产物：``data/processed/allele_seqs.fa`` 提供 allele_id→序列，
  ``data/processed/amrfinder_variants.csv`` 提供 genome→allele 调用；
  行过滤复用 ``17b_embed_alleles.protein_allele_rows``（import 不复制）；
  缺序列的等位跳过、无可用等位的基因组跳过并计数）。
* **D179Y/Ω-loop 等位级排除（案例红线，3.6-d 语义）**：默认启用
  ``data/processed/study_b_d179y_exclusion.csv``（仅显式 ``--no-exclusion``
  可关闭并留痕），``--exclude-alleles`` 可换表；按**等位子集排除**——
  train/valid 基因组只剔除命中的排除等位、保留其余等位（不做整基因组
  holdout），剔空的基因组跳过并计数；红线作用域 = 监督训练（proposal §2），
  **测试输入默认保留完整等位**，``--exclude-eval`` 改为测试同剔；预测行带
  ``carries_excluded_allele`` 标记。
  切分读 ``data/processed/splits/``（contract v2），校验直接 import
  ``scripts/16_kmer_baseline.py`` 的 ``verified_split`` / ``load_labels``，
  不复制逻辑。
* 训练循环：3 seed、``--outer-fold``（frozen split 当外层折，嵌套 CV 的外层），
  内层 valid 由 ``--inner-val-fraction`` 按 group（克隆）不相交切出，
  early stop on valid AUROC（单类时退化为 −valid loss，如实记录）；
  AMP bf16（CUDA autocast；MPS/CPU 直接 bf16/f32 权重）+ 梯度检查点
  （ESMC 无原生 API 时按 block 包 ``torch.utils.checkpoint``）+ 梯度累积 +
  grad clip。每 (cell, seed) 最优 checkpoint 落 ``models/ft01/``（gitignored），
  per-fold 预测 CSV 落 ``results/ft01/`` 供 grouped bootstrap。
  阈值 0.5 仅诊断，非临床操作点；结果不单独证 G2/G4。
"""
from __future__ import annotations

import argparse
import hashlib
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
DEFAULT_EXCLUSION = REPO / "data/processed/study_b_d179y_exclusion.csv"
DEFAULT_OUT_DIR = REPO / "results/ft01"
DEFAULT_CKPT_DIR = REPO / "models/ft01"
ESM_REPO = Path.home() / "esm"

ALL_SPLITS = ("random", "genome_clonal", "family", "time")
MODEL_REPOS = {
    "esmc-300m": "biohub/ESMC-300M",
    "esmc-600m": "biohub/ESMC-600M",
    "esmc-6b": "biohub/ESMC-6B",
}
DEFAULT_SEEDS = (42, 43, 44)
G1_PASS_VERDICTS = ("PASS", "PASS+CLONE_WARNING")
EXPECTED_G1_CELLS = 17
HEAD_DROPOUT = 0.1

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


def resolve_exclusion_path(cli_path: Path | None, no_exclusion: bool,
                           default_path: Path | None = DEFAULT_EXCLUSION
                           ) -> tuple[Path | None, str]:
    """Default-on exclusion path + provenance source tag (pure).

    The committed study_b D179Y/Ω-loop table is applied unless the caller
    passes ``--no-exclusion`` — the single explicit escape hatch, recorded as
    the source. An explicit ``--exclude-alleles`` overrides the table path;
    ``--no-exclusion`` together with a non-default path fails closed.
    """
    given = Path(cli_path) if cli_path is not None else None
    default = Path(default_path) if default_path is not None else None
    if no_exclusion:
        if given is not None and default is not None and given != default:
            raise ValueError(
                f"--no-exclusion conflicts with explicit --exclude-alleles {given}")
        return None, "--no-exclusion"
    if given is not None:
        return given, "default" if default is not None and given == default else "explicit"
    if default is not None:
        return default, "default"
    return None, "none"


def load_exclusion_alleles(path: Path | None) -> tuple[set[str], dict]:
    """study_b D179Y/Ω-loop exclusion CSV (``allele`` column) -> id set + stats.

    等位级排除表（3.6-d：allelic red line, NOT a genome-level holdout）。
    ``None`` -> 空集 + ``{"enabled": False}``；文件缺失 / 无 allele 列 / 空表
    fail-closed 抛错。统计含 sha256 供 provenance。
    """
    if path is None:
        return set(), {"enabled": False}
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(path)
    df = pd.read_csv(path, dtype=str, keep_default_na=False)
    if "allele" not in df.columns:
        raise ValueError(f"exclusion table missing 'allele' column: {path}")
    alleles = sorted({a for a in df["allele"] if a})
    if not alleles:
        raise ValueError(f"empty exclusion allele list: {path}")
    stats = {
        "enabled": True,
        "path": str(path),
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "n_excluded_alleles": len(alleles),
        "scope": "allele-subset strip on train/valid (3.6-d allelic semantics); "
                 "test inputs intact unless --exclude-eval",
    }
    return set(alleles), stats


def exclusion_carrier_genomes(variants_path: Path, fasta_path: Path,
                              excluded: set[str]) -> set[str]:
    """Genomes carrying >=1 excluded allele that has a FASTA sequence.

    预测行的 ``carries_excluded_allele`` 标记来源；与是否被 ``--exclude-eval``
    剔除无关（记录的是携带事实）。
    """
    if not excluded:
        return set()
    m17 = load_script("17b_embed_alleles")
    variants = pd.read_csv(variants_path, dtype=str, keep_default_na=False)
    rows = m17.protein_allele_rows(variants)
    seqs = m17.read_fasta(fasta_path)
    carriers: set[str] = set()
    for genome, allele in zip(
        rows["genome_id"].astype(str), rows["allele_id"].astype(str), strict=True
    ):
        if allele in excluded and allele in seqs:
            carriers.add(genome)
    return carriers


def load_allele_index(
    variants_path: Path,
    fasta_path: Path,
    exclude_alleles: set[str] | None = None,
) -> tuple[dict[str, list[str]], dict]:
    """genome_id -> deduped observed bla allele sequences (embed-pipeline inputs).

    Joins ``amrfinder_variants.csv`` (row filter imported from
    ``17b_embed_alleles.protein_allele_rows``, not copied) with
    ``allele_seqs.fa`` (allele_id -> sequence, built by 17b). Alleles missing
    from the FASTA are dropped and counted; genomes left with zero sequences
    never enter the index and are counted later by ``build_cell_samples``.

    ``exclude_alleles`` = **等位子集排除**：命中等位的 (genome, allele) 对不入
    索引并计数，基因组其余等位保留（非整基因组剔除）；剔空的基因组不入索引并
    以 ``n_genomes_empty_after_exclusion`` 计数。
    """
    for p in (variants_path, fasta_path):
        if not Path(p).exists():
            raise FileNotFoundError(
                f"{p} not found (embed 管线产物：先跑 17b_embed_alleles 生成 "
                "allele_seqs.fa，再微调)"
            )
    excluded = set(exclude_alleles or ())
    m17 = load_script("17b_embed_alleles")
    variants = pd.read_csv(variants_path, dtype=str, keep_default_na=False)
    rows = m17.protein_allele_rows(variants)
    seqs = m17.read_fasta(fasta_path)
    index: dict[str, list[str]] = {}
    seen: dict[str, set[str]] = {}
    seen_excluded: dict[str, set[str]] = {}
    n_pairs = 0
    n_missing = 0
    n_excluded = 0
    for genome, allele in zip(
        rows["genome_id"].astype(str), rows["allele_id"].astype(str), strict=True
    ):
        n_pairs += 1
        seq = seqs.get(allele)
        if seq is None:
            n_missing += 1
            continue
        if allele in excluded:
            # 先 add 后判：seen_excluded 必须真正记录命中等位，重复
            # (genome, allele) 行不重复计 n_pairs_excluded（终审修复）
            if allele in seen_excluded.setdefault(genome, set()):
                continue
            seen_excluded[genome].add(allele)
            n_excluded += 1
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
        "n_pairs_excluded": int(n_excluded),
        "n_genomes_hit_by_exclusion": len(seen_excluded),
        "n_genomes_empty_after_exclusion": len(set(seen_excluded) - set(index)),
        "n_excluded_alleles_listed": len(excluded),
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


def cell_positions(labels: pd.DataFrame, species: str, drug: str) -> np.ndarray:
    return np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug).to_numpy())


def cell_split_indices(
    split: dict, labels: pd.DataFrame, species: str, drug: str
) -> tuple[np.ndarray, np.ndarray]:
    """Restrict frozen train/test indices to one species×drug cell."""
    cell = cell_positions(labels, species, drug)
    tr = split["train_idx"][np.isin(split["train_idx"], cell)]
    te = split["test_idx"][np.isin(split["test_idx"], cell)]
    return tr, te


def build_cell_samples(
    labels: pd.DataFrame,
    indices: np.ndarray,
    group_ids: np.ndarray,
    allele_index: dict[str, list[str]],
) -> tuple[list[dict], int]:
    """One sample per genome: {genome_id, group_id, seqs, y}; count skips."""
    samples: list[dict] = []
    skipped = 0
    for i in np.asarray(indices, dtype=int):
        row = labels.iloc[int(i)]
        seqs = allele_index.get(row.genome_id)
        if not seqs:
            skipped += 1
            continue
        samples.append(
            {
                "genome_id": row.genome_id,
                "group_id": str(group_ids[int(i)]),
                "seqs": list(seqs),
                "y": 1 if row.sir == "R" else 0,
            }
        )
    return samples, skipped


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
# Model plumbing (torch/peft/esm lazily imported)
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


def build_head(hidden: int):
    torch, _ = _load_torch()
    nn = torch.nn
    # Mirrors ESMC's own sequence head (dense -> dropout -> tanh -> dropout -> out).
    return nn.Sequential(
        nn.Linear(hidden, hidden),
        nn.Dropout(HEAD_DROPOUT),
        nn.Tanh(),
        nn.Dropout(HEAD_DROPOUT),
        nn.Linear(hidden, 1),
    )


def build_net(backbone, head):
    """Allele forward -> masked-mean allele rep -> mean over alleles -> head."""
    torch, _ = _load_torch()
    nn = torch.nn

    class AlleleGenomeNet(nn.Module):
        def __init__(self, backbone_mod, head_mod):
            super().__init__()
            self.backbone = backbone_mod
            self.head = head_mod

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
            # pooled features follow the backbone dtype (bf16); heads are fp32
            return self.head(genome.float()).squeeze(-1)

    return AlleleGenomeNet(backbone, head)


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
        if getattr(block, "_ft01_ckpt", False):
            continue
        orig = block.forward

        def wrapped(x, sequence_id=None, output_attentions=False, _orig=orig):
            return checkpoint(_orig, x, sequence_id, output_attentions,
                              use_reentrant=False)

        block.forward = wrapped
        block._ft01_ckpt = True
        n += 1
    print(f"[ckpt] wrapped {n} transformer blocks with torch.utils.checkpoint "
          "(use_reentrant=False)", flush=True)
    return n


def discover_lora_targets(backbone) -> dict[str, list[str]]:
    """Runtime enumeration of LoRA candidates for THIS ESMC build (no hardcode)."""
    torch, _ = _load_torch()
    linears: list[str] = []
    params: list[str] = []
    for name, mod in backbone.named_modules():
        if isinstance(mod, torch.nn.Linear):
            linears.append(name)
            continue
        if isinstance(mod, (torch.nn.Embedding, torch.nn.LayerNorm)):
            continue
        for pname, p in mod.named_parameters(recurse=False):
            if p is None or "weight" not in pname:
                continue
            if pname.endswith("layer_norm_weight"):
                continue  # norm gains stay frozen (official notebook pattern)
            params.append(f"{name}.{pname}")
    return {"target_modules": sorted(linears), "target_parameters": sorted(params)}


def print_lora_targets(disc: dict[str, list[str]]) -> None:
    print("=== LoRA target discovery (runtime ESMC build; NOT hardcoded) ===")
    print("target_modules (nn.Linear):")
    for name in disc["target_modules"]:
        print(f"  {name}")
    if not disc["target_modules"]:
        print("  (none — fused/TE build?) use target_parameters")
    print("target_parameters (bare nn.Parameter, norm gains excluded):")
    for name in disc["target_parameters"]:
        print(f"  {name}")
    if not disc["target_parameters"]:
        print("  (none)")


def resolve_lora_targets(backbone, args) -> dict[str, list[str]]:
    """Print candidates; require human/log confirmation before real training."""
    disc = discover_lora_targets(backbone)
    print_lora_targets(disc)
    known = {name for name, _ in backbone.named_modules()}

    chosen_mods = None
    if args.lora_targets:
        chosen_mods = [t for t in args.lora_targets.split(",") if t.strip()]
        missing = [t for t in chosen_mods if t not in known]
        if missing:
            raise ValueError(f"--lora-targets not found in model: {missing}")
    chosen_params = None
    if args.lora_param_targets:
        chosen_params = [t for t in args.lora_param_targets.split(",") if t.strip()]

    if chosen_mods is None and chosen_params is None:
        if not args.confirm_lora_targets and not args.dry_run:
            raise SystemExit(
                "[abort] LoRA target modules must be confirmed manually.\n"
                "  Review the printed candidate lists, then re-run with "
                "--confirm-lora-targets (accept defaults) or pass explicit "
                "--lora-targets / --lora-param-targets.\n"
                "  (--dry-run prints candidates without requiring confirmation.)"
            )
        chosen_mods = disc["target_modules"]
        chosen_params = disc["target_parameters"]
    else:
        chosen_mods = chosen_mods if chosen_mods is not None else disc["target_modules"]
        chosen_params = (chosen_params if chosen_params is not None
                         else disc["target_parameters"])
    print(f"[lora] selected modules={chosen_mods} params={chosen_params}", flush=True)
    return {"target_modules": chosen_mods, "target_parameters": chosen_params}


def wrap_lora(backbone, targets: dict[str, list[str]], rank: int, alpha: int):
    from peft import LoraConfig, get_peft_model

    kwargs = dict(
        r=rank,
        lora_alpha=alpha,
        lora_dropout=0.0,  # peft rejects dropout on target_parameters
        target_modules=list(targets["target_modules"]),
    )
    if targets["target_parameters"]:
        try:
            cfg = LoraConfig(**kwargs, target_parameters=list(targets["target_parameters"]))
        except TypeError:
            print("[warn] installed peft lacks target_parameters; adapting "
                  f"bare fused weights will NOT be trained: {targets['target_parameters']}",
                  flush=True)
            cfg = LoraConfig(**kwargs)
    else:
        cfg = LoraConfig(**kwargs)
    model = get_peft_model(backbone, cfg)
    model.print_trainable_parameters()
    return model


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
    torch, F = _load_torch()

    def step_fn(net, batch):
        ids, mask, counts = encode_batch(tok, batch, args, device)
        y = torch.as_tensor(
            np.asarray([s["y"] for s in batch], dtype=np.float32), device=device
        )
        with torch.autocast(device_type=device.type, dtype=torch.bfloat16,
                            enabled=(device.type == "cuda")):
            logits = net(ids, mask, counts)
            return F.binary_cross_entropy_with_logits(logits, y)

    return step_fn


def predict(args, net, tok, samples, device) -> tuple[np.ndarray, np.ndarray]:
    """Genome-level labels and sigmoid probabilities for a sample list."""
    torch, _ = _load_torch()
    ys: list[np.ndarray] = []
    ps: list[np.ndarray] = []
    net.eval()
    with torch.no_grad():
        for start in range(0, len(samples), args.batch_size):
            batch = samples[start:start + args.batch_size]
            ids, mask, counts = encode_batch(tok, batch, args, device)
            logits = net(ids, mask, counts)
            prob = torch.sigmoid(logits.float()).cpu().numpy()
            ps.append(prob)
            ys.append(np.asarray([s["y"] for s in batch], dtype=np.int64))
    return np.concatenate(ys), np.concatenate(ps)


def make_eval_fn(args, tok, device, auroc_fn):
    def eval_fn(net, samples):
        y, p = predict(args, net, tok, samples, device)
        auroc = auroc_fn(y, p)
        if np.isfinite(auroc):
            return float(auroc), "auroc"
        # single-class valid cell: fall back to (−)BCE estimated from probabilities
        eps = np.clip(p, 1e-6, 1 - 1e-6)
        nll = float(-np.mean(y * np.log(eps) + (1 - y) * np.log(1 - eps)))
        return -nll, "neg_valid_bce"

    return eval_fn


def fit(args, net, samples_tr, samples_va, seed, device, step_fn, eval_fn,
        frozen_backbone: bool = False) -> dict:
    """Epoch loop with grad accumulation, early stop on valid AUROC, best-state keep."""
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
    metric_name = "auroc"
    for epoch in range(args.max_epochs):
        net.train()
        if frozen_backbone and hasattr(net, "backbone"):
            net.backbone.eval()  # backbone frozen: keep it out of train-mode side effects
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

    if best["state"] is None:  # degenerate: no epoch improved on -inf (never)
        raise RuntimeError("training produced no best checkpoint")
    net.load_state_dict(best["state"], strict=False)
    return {"best_epoch": best["epoch"], "best_score": float(best["score"]),
            "val_metric": best["metric"], "history": history}


def save_checkpoint(args, net, cell: tuple[str, str], seed: int, meta: dict) -> Path:
    torch, _ = _load_torch()
    slug = cell_slug(*cell)
    cell_dir = Path(args.ckpt_dir) / slug
    cell_dir.mkdir(parents=True, exist_ok=True)
    run_dir = cell_dir / f"seed{seed}"
    run_dir.mkdir(parents=True, exist_ok=True)
    net.backbone.save_pretrained(str(run_dir))  # peft adapter
    torch.save({"head": net.head.state_dict(), "meta": meta},
               cell_dir / f"seed{seed}_head.pt")
    (cell_dir / f"seed{seed}_meta.json").write_text(
        json.dumps(meta, indent=2, ensure_ascii=False) + "\n"
    )
    return run_dir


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
                   help="G1 verdict table; PASS/PASS+CLONE_WARNING cells are trained")
    p.add_argument("--exclude-alleles", type=Path, default=DEFAULT_EXCLUSION,
                   help="study_b D179Y/Ω-loop exclusion CSV (allele column), "
                        "applied by default; 等位子集排除 on train/valid —— "
                        "命中等位剔除、基因组保留其余等位（3.6-d allelic 语义，"
                        "非整基因组 holdout）")
    p.add_argument("--no-exclusion", action="store_true",
                   help="explicitly disable the D179Y/Ω-loop exclusion "
                        "(the only escape hatch; recorded in provenance)")
    p.add_argument("--exclude-eval", action="store_true",
                   help="test inputs also strip excluded alleles "
                        "(default: test intact — red line scopes supervised training)")
    p.add_argument("--outer-fold", default="random", choices=list(ALL_SPLITS),
                   help="frozen split used as the outer CV fold")
    p.add_argument("--species", default="", help="comma filter, default all G1 species")
    p.add_argument("--drugs", default="", help="comma filter, default all G1 drugs")
    p.add_argument("--model", default="esmc-600m", choices=sorted(MODEL_REPOS),
                   help="esmc-600m = tier 2 (4070); esmc-6b = tier 5 (m3max)")
    p.add_argument("--seeds", default=",".join(map(str, DEFAULT_SEEDS)))
    p.add_argument("--batch-size", type=int, default=4, help="genomes per micro-batch")
    p.add_argument("--grad-accum", type=int, default=4, help="micro-batches per step")
    p.add_argument("--max-epochs", type=int, default=30)
    p.add_argument("--patience", type=int, default=5, help="early stop on valid AUROC")
    p.add_argument("--inner-val-fraction", type=float, default=0.15,
                   help="group-disjoint inner valid fraction from outer train")
    p.add_argument("--lr", type=float, default=1e-4)
    p.add_argument("--weight-decay", type=float, default=0.01)
    p.add_argument("--grad-clip", type=float, default=1.0, help="0 disables")
    p.add_argument("--max-length", type=int, default=1024, help="allele token cap")
    p.add_argument("--lora-rank", type=int, default=8)
    p.add_argument("--lora-alpha", type=int, default=16)
    p.add_argument("--lora-targets", default="",
                   help="explicit comma list of nn.Linear module names")
    p.add_argument("--lora-param-targets", default="",
                   help="explicit comma list of bare parameter names")
    p.add_argument("--confirm-lora-targets", action="store_true",
                   help="accept the printed LoRA candidate lists for real training")
    p.add_argument("--gradient-checkpointing", action="store_true", default=True)
    p.add_argument("--no-gradient-checkpointing", dest="gradient_checkpointing",
                   action="store_false")
    p.add_argument("--device", default="auto", help="auto|cuda|mps|cpu")
    p.add_argument("--allow-hub-download", action="store_true",
                   help="default is local_files_only weights")
    p.add_argument("--max-cells", type=int, default=0, help="0 = all (smoke: N cells)")
    p.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    p.add_argument("--ckpt-dir", type=Path, default=DEFAULT_CKPT_DIR)
    p.add_argument("--dry-run", action="store_true",
                   help="build data + model + first batch, print shapes/targets, "
                        "then stop before the first forward; writes no files")
    return p


def validate_args(args) -> list[tuple[str, str]]:
    if args.batch_size < 1 or args.grad_accum < 1:
        raise ValueError("batch-size and grad-accum must be >=1")
    if args.max_epochs < 1 or args.patience < 1:
        raise ValueError("max-epochs/patience must be >=1")
    if not 0.0 < args.inner_val_fraction < 1.0:
        raise ValueError("inner-val-fraction must be in (0, 1)")
    if args.lr <= 0:
        raise ValueError("lr must be >0")
    cells = load_g1_tasks(args.g1_counts, expected=EXPECTED_G1_CELLS)
    species_filter = {s.strip() for s in args.species.split(",") if s.strip()}
    drugs_filter = {d.strip() for d in args.drugs.split(",") if d.strip()}
    cells = [c for c in cells
             if (not species_filter or c[0] in species_filter)
             and (not drugs_filter or c[1] in drugs_filter)]
    if not cells:
        raise ValueError("no G1 cells left after --species/--drugs filters")
    if args.max_cells > 0:
        cells = cells[:args.max_cells]
    return cells


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    cells = validate_args(args)
    seeds = parse_seeds(args.seeds)

    s16 = kmer16()
    labels, _ = s16.split_module().load_labels(args.labels)
    label_sha = s16.sha256_file(args.labels)
    split, contract = s16.verified_split(
        args.splits_dir / f"{args.outer_fold}.npz", labels, label_sha
    )
    group_ids = np.asarray(split["group_ids"])
    excl_path, excl_source = resolve_exclusion_path(
        args.exclude_alleles, args.no_exclusion)
    excluded, excl_stats = load_exclusion_alleles(excl_path)
    excl_stats["source"] = excl_source
    if excl_path is None:
        excl_stats["disabled_by"] = "--no-exclusion"
    allele_index_tr, allele_stats = load_allele_index(
        args.variants, args.allele_fasta, excluded
    )
    if excluded and not args.exclude_eval:
        allele_index_te, _ = load_allele_index(args.variants, args.allele_fasta)
        eval_scope = "intact"
    else:
        allele_index_te = allele_index_tr
        eval_scope = "stripped" if excluded else "n/a"
    carriers = (
        exclusion_carrier_genomes(args.variants, args.allele_fasta, excluded)
        if excluded else set()
    )
    print(f"[exclusion] enabled={bool(excluded)} eval_inputs={eval_scope} "
          f"excluded_alleles={len(excluded)} carrier_genomes={len(carriers)} "
          f"stats={excl_stats}", flush=True)
    print(f"[data] labels={len(labels)} rows sha={label_sha[:12]} "
          f"split={args.outer_fold} (schema {contract['schema_version']}, "
          f"group_key={contract['group_key']}) alleles={allele_stats} "
          f"cells={len(cells)} seeds={seeds}", flush=True)

    device = resolve_device(args.device)
    if str(ESM_REPO) not in sys.path:
        sys.path.insert(0, str(ESM_REPO))
    from esm.models.esmc import EsmcTokenizer

    tok = EsmcTokenizer()

    pred_rows: list[dict] = []
    metric_rows: list[dict] = []
    dry_done = False

    for seed in seeds:
        base = load_backbone(args.model, device,
                             local_files_only=not args.allow_hub_download)
        hidden = int(base.config.hidden_size)
        if args.gradient_checkpointing and device.type != "cpu":
            enable_gradient_checkpointing(base)
        targets = resolve_lora_targets(base, args)
        for species, drug in cells:
            tr_idx, te_idx = cell_split_indices(split, labels, species, drug)
            row_base = {"outer_fold": args.outer_fold, "seed": seed,
                        "species": species, "drug": drug,
                        "model": args.model, "mode": "lora"}
            if len(tr_idx) == 0 or len(te_idx) == 0:
                metric_rows.append({**row_base, "status": "NO_DATA"})
                continue
            y_tr_all = labels.iloc[tr_idx].sir.eq("R").to_numpy()
            if len(set(y_tr_all.tolist())) < 2:
                metric_rows.append({**row_base, "status": "UNAVAILABLE_CLASS_COUNTS"})
                continue
            tr_sub, va_idx = group_train_valid_split(
                tr_idx, group_ids, args.inner_val_fraction, seed
            )
            samples_tr, skip_tr = build_cell_samples(
                labels, tr_sub, group_ids, allele_index_tr
            )
            samples_va, _ = build_cell_samples(labels, va_idx, group_ids,
                                               allele_index_tr)
            samples_te, skip_te = build_cell_samples(labels, te_idx, group_ids,
                                                     allele_index_te)
            row_base["n_skipped_no_allele"] = skip_tr + skip_te
            if not samples_tr or not samples_va or not samples_te:
                metric_rows.append({**row_base, "status": "NO_ALLELES",
                                    "n_skipped_no_allele": skip_tr + skip_te})
                continue

            print(f"[cell] {species} | {drug} seed={seed} "
                  f"train={len(samples_tr)} valid={len(samples_va)} "
                  f"test={len(samples_te)} skipped_no_allele={skip_tr + skip_te}",
                  flush=True)
            lora = wrap_lora(base, targets, args.lora_rank, args.lora_alpha)
            head = build_head(hidden)
            net = build_net(lora, head).to(device)

            # ---- dry-run: first batch materialized, then stop before forward ----
            if args.dry_run:
                ids, mask, counts = encode_batch(
                    tok, samples_tr[:args.batch_size], args, device
                )
                n_trainable = sum(p.numel() for p in net.parameters() if p.requires_grad)
                print(f"[dry-run] first batch: ids={tuple(ids.shape)} "
                      f"mask={tuple(mask.shape)} counts={counts} "
                      f"trainable_params={n_trainable} device={device.type} "
                      "| stop before first forward; no files written", flush=True)
                dry_done = True
                break

            step_fn = make_step_fn(args, tok, device)
            eval_fn = make_eval_fn(args, tok, device, s16.auroc)
            summary = fit(args, net, samples_tr, samples_va, seed, device,
                          step_fn, eval_fn)
            meta = {"cell": [species, drug], "seed": seed,
                    "outer_fold": args.outer_fold, "model": args.model,
                    "mode": "lora", "lora_rank": args.lora_rank,
                    "lora_alpha": args.lora_alpha,
                    "lora_targets": targets, "labels_sha256": label_sha,
                    "split_arrays_sha256": contract.get("arrays_sha256"),
                    "exclusion": excl_stats,
                    "exclude_eval": bool(args.exclude_eval and excluded),
                    "eval_allele_scope": eval_scope,
                    "best_epoch": summary["best_epoch"],
                    "best_valid_score": summary["best_score"],
                    "valid_metric": summary["val_metric"],
                    "n_train": len(samples_tr), "n_valid": len(samples_va),
                    "n_test": len(samples_te),
                    "n_skipped_no_allele": row_base["n_skipped_no_allele"]}
            save_checkpoint(args, net, (species, drug), seed, meta)

            y_te, p_te = predict(args, net, tok, samples_te, device)
            test_auroc = s16.auroc(y_te, p_te)
            status = "OK" if np.isfinite(test_auroc) else "SINGLE_CLASS_TEST"
            metric_rows.append({**row_base, "status": status,
                                "n_train": len(samples_tr),
                                "n_valid": len(samples_va),
                                "n_test": len(samples_te),
                                "best_epoch": summary["best_epoch"],
                                "valid_metric": summary["val_metric"],
                                "best_valid_score": summary["best_score"],
                                "test_auroc": float(test_auroc)})
            print(f"    test AUROC={test_auroc:.4f} ({status})", flush=True)
            for s, yv, pv in zip(samples_te, y_te, p_te):
                pred_rows.append({"outer_fold": args.outer_fold, "seed": seed,
                                  "species": species, "drug": drug,
                                  "genome_id": s["genome_id"],
                                  "group_id": s["group_id"],
                                  "carries_excluded_allele":
                                      s["genome_id"] in carriers,
                                  "y_true": int(yv), "y_prob": float(pv)})
            base = lora.unload()  # pristine backbone for the next cell
            del net, head, lora
        if dry_done:
            break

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
                  "exact_sequence_audit": dict(s16.EXACT_SEQUENCE_RUNTIME_AUDIT),
                  "outer_fold": args.outer_fold, "seeds": list(seeds),
                  "model": args.model, "mode": "lora",
                  "allele_stats": allele_stats,
                  "exclusion": excl_stats,
                  "exclude_eval": bool(args.exclude_eval and excluded),
                  "eval_allele_scope": eval_scope,
                  "n_excluded_carrier_genomes": len(carriers),
                  "n_cells": len(cells), "cells": [list(c) for c in cells],
                  "sample_unit": "genome_id x drug",
                  "threshold_role": "diagnostic, not clinical",
                  "pooling": "allele masked-mean -> genome mean; genome-level BCE",
                  "g2": "NOT_EVALUATED", "g4": "NOT_EVALUATED"}
    (out_dir / f"provenance_{args.outer_fold}.json").write_text(
        json.dumps(provenance, indent=2, ensure_ascii=False) + "\n"
    )
    if device.type == "cuda":
        torch, _ = _load_torch()
        print(f"[mem] cuda_max_allocated_GiB="
              f"{torch.cuda.max_memory_allocated() / 2 ** 30:.2f} "
              f"cuda_max_reserved_GiB={torch.cuda.max_memory_reserved() / 2 ** 30:.2f}",
              flush=True)
    n_ok = sum(1 for r in metric_rows if r.get("status") == "OK")
    print(f"[done] {len(pred_rows)} predictions -> {preds_path}; "
          f"{n_ok}/{len(metric_rows)} cells OK -> {metrics_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
