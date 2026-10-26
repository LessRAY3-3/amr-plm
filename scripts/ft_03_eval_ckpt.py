#!/usr/bin/env python3
"""Recover ft_03 test predictions from a saved checkpoint (no training).

救回训练中断未落盘的 per-fold preds：``ft_03_multitask_ordinal.main`` 把
preds CSV 写在**全部 seed 训练完之后**，进程中途被杀则 best-valid 权重已在
``models/ft03/seed*/checkpoint.pt`` 但测试预测丢失。本脚本 importlib 加载
ft_03 本体，**复用其数据装配与预测路径**（frozen splits contract、等位级
排除、CASE_ONLY 追加头、``build_net``、``predict_multitask``），仅把训练
替换为 ``load_state_dict``。

输出列与 ft03 原生 ``preds_<outer_fold>.csv`` 的 pred 行完全一致（dict 插入
序）：outer_fold, seed, species, drug, genome_id, group_id,
carries_excluded_allele, y_true, y_prob —— ``24_ft_paired_delta.
aggregate_ft_preds`` 按 {species, drug, genome_id, y_true, y_prob} +
``dtype genome_id=str`` 读取，可直接并表。

进程内验证：行数 == 各任务观测掩码计数之和（与 ft03 日志 test=2146 口径
一致）；抽 3 格把 y_true 与 labels CSV 的 S/R 逐行核对；写出后打印 sha256。
checkpoint meta 与当前运行逐项比对（model / seed / exclusion sha256 /
eval_allele_scope / exclude_eval），任一不符或缺字段即 fail-closed 终止。
checkpoint 与当前代码键不兼容（版本漂移）时打印 missing/unexpected 摘要并
做最小适配（heads-only payload 用预训练 backbone + 载入 heads；仅 heads
漂移时保留 backbone 权重照常加载），不改 ft03 本体。

用法（m3, conda amr）:
    nohup python scripts/ft_03_eval_ckpt.py \
        --ckpt models/ft03/seed42/checkpoint.pt \
        --out results/ft03_clonal/preds_genome_clonal_ckpt42.csv \
        > logs/ft03_eval_ckpt42.log 2>&1 &
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]

# spot-check cells: one E. coli PASS, one K. pneumoniae PASS, one CASE_ONLY
SPOT_CHECK_CELLS = (
    ("Escherichia coli", "ampicillin"),
    ("Klebsiella pneumoniae", "meropenem"),
    ("Klebsiella pneumoniae", "ceftazidime/avibactam"),
)


def load_ft03():
    """importlib-load ft_03_multitask_ordinal (reuse; never copy its logic)."""
    path = REPO / "scripts" / "ft_03_multitask_ordinal.py"
    spec = importlib.util.spec_from_file_location("amr_ft03_eval_target", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def build_parser(ft03) -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--ckpt", type=Path,
                   default=REPO / "models/ft03/seed42/checkpoint.pt")
    p.add_argument("--labels", type=Path, default=ft03.DEFAULT_LABELS)
    p.add_argument("--splits-dir", type=Path, default=ft03.DEFAULT_SPLITS_DIR)
    p.add_argument("--allele-fasta", type=Path, default=ft03.DEFAULT_ALLELE_FASTA)
    p.add_argument("--variants", type=Path, default=ft03.DEFAULT_VARIANTS)
    p.add_argument("--g1-counts", type=Path, default=ft03.DEFAULT_G1_COUNTS)
    p.add_argument("--exclude-alleles", type=Path,
                   default=ft03.DEFAULT_EXCLUSION,
                   help="same allele-subset exclusion as the training run "
                        "(applied by default; train/valid strip; test inputs "
                        "intact unless --exclude-eval)")
    p.add_argument("--no-exclusion", action="store_true",
                   help="explicitly disable the D179Y/Ω-loop exclusion "
                        "(the only escape hatch; recorded in provenance)")
    p.add_argument("--exclude-eval", action="store_true",
                   help="match a training run that used --exclude-eval")
    p.add_argument("--extra-drugs", default="ceftazidime/avibactam",
                   help="CASE_ONLY extra heads; must match the training run")
    p.add_argument("--outer-fold", default="genome_clonal",
                   choices=list(ft03.ALL_SPLITS))
    p.add_argument("--model", default="esmc-300m", choices=sorted(ft03.MODEL_REPOS))
    p.add_argument("--batch-size", type=int, default=16,
                   help="genomes per forward batch (eval only)")
    p.add_argument("--max-length", type=int, default=1024)
    p.add_argument("--device", default="mps",
                   help="auto|mps|cpu (default mps: time-share under a "
                        "concurrent trainer; --device cpu as fallback)")
    p.add_argument("--allow-hub-download", action="store_true",
                   help="default local_files_only weights (same as training)")
    p.add_argument("--out", type=Path,
                   default=REPO / "results/ft03_clonal/preds_genome_clonal_ckpt42.csv")
    return p


def assemble_tasks(ft03, g1_counts: Path, extra_drugs_text: str):
    """Same task assembly as ft03.validate_args (17 PASS + CASE_ONLY extras)."""
    tasks = ft03.load_g1_tasks(g1_counts, expected=ft03.EXPECTED_G1_CELLS)
    extra_drugs = {d.strip() for d in extra_drugs_text.split(",") if d.strip()}
    if extra_drugs:
        extras = ft03.load_case_tasks(g1_counts, extra_drugs)
        missing = extra_drugs - {t[1] for t in extras}
        if missing:
            raise SystemExit(f"--extra-drugs not found in g1_counts: {sorted(missing)}")
        known = set(tasks)
        tasks = tasks + [t for t in extras if t not in known]
    return tasks


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_meta_consistency(meta: dict, args, excl_stats: dict,
                           eval_scope: str, excluded) -> None:
    """Fail-closed per-item consistency between this run and checkpoint meta.

    逐项比对 model / seed / exclusion sha256 / eval_allele_scope / exclude_eval；
    任一不符或 meta 缺字段即 SystemExit（无法验证 = 不通过，不静默降级）。
    seed 与 ``--ckpt`` 路径的 ``seed<N>`` 目录名交叉核对（目录名可解析时）。
    """
    required = ("model", "seed", "exclusion", "exclude_eval", "eval_allele_scope")
    missing = [k for k in required if k not in meta]
    if missing:
        raise SystemExit(f"checkpoint meta missing keys {missing} — "
                         f"cannot verify consistency (fail-closed)")
    mism: list[str] = []
    if str(meta["model"]) != str(args.model):
        mism.append(f"model: now={args.model} ckpt={meta['model']}")
    try:
        seed_val = int(meta["seed"])
    except (TypeError, ValueError):
        raise SystemExit(f"checkpoint meta seed is not an int: {meta['seed']!r}")
    parent = Path(args.ckpt).parent.name
    if parent.startswith("seed") and parent[4:].isdigit() \
            and int(parent[4:]) != seed_val:
        mism.append(f"seed: ckpt path {parent}/ vs meta={seed_val}")
    meta_excl = meta["exclusion"] or {}
    now_excl = excl_stats or {}
    if bool(meta_excl.get("enabled")) != bool(now_excl.get("enabled")):
        mism.append(f"exclusion: now enabled={bool(now_excl.get('enabled'))} "
                    f"ckpt enabled={bool(meta_excl.get('enabled'))}")
    elif now_excl.get("enabled"):
        if meta_excl.get("sha256") != now_excl.get("sha256"):
            mism.append(f"exclusion sha256: now={now_excl.get('sha256')} "
                        f"ckpt={meta_excl.get('sha256')}")
    if str(meta["eval_allele_scope"]) != str(eval_scope):
        mism.append(f"eval_allele_scope: now={eval_scope} "
                    f"ckpt={meta['eval_allele_scope']}")
    now_exclude_eval = bool(args.exclude_eval and excluded)
    if bool(meta["exclude_eval"]) != now_exclude_eval:
        mism.append(f"exclude_eval: now={now_exclude_eval} "
                    f"ckpt={bool(meta['exclude_eval'])}")
    if mism:
        raise SystemExit("checkpoint meta drift vs current run (fail-closed):\n  "
                         + "\n  ".join(mism))
    print(f"[meta] consistency OK: model={meta['model']} seed={seed_val} "
          f"exclude_eval={bool(meta['exclude_eval'])} "
          f"eval_allele_scope={meta['eval_allele_scope']} "
          f"exclusion_sha={(now_excl.get('sha256') or 'n/a')[:12]}", flush=True)


def load_net_state(ft03, ckpt_payload: dict, model_name: str, device,
                   n_tasks: int, local_files_only: bool):
    """Rebuild ft03 net and load the checkpoint; minimal key-drift adaptation."""
    mode = ckpt_payload.get("mode")
    if "net" in ckpt_payload:
        state = ckpt_payload["net"]
        kind = "full-net"
    elif "heads" in ckpt_payload:
        state = ckpt_payload["heads"]
        kind = "heads-only"
        print("[ckpt] heads-only payload: backbone stays at pretrained weights "
              "(same semantics as ft03 frozen/no-save-backbone)", flush=True)
    else:
        raise SystemExit(f"checkpoint has neither 'net' nor 'heads': "
                         f"{sorted(ckpt_payload.keys())}")

    base = ft03.load_backbone(model_name, device,
                              local_files_only=local_files_only)
    heads = ft03.build_heads(int(base.config.hidden_size), n_tasks)
    net = ft03.build_net(base, heads).to(device)
    try:
        net.load_state_dict(state, strict=True)
        print(f"[ckpt] load_state_dict(strict=True) OK ({kind}, mode={mode}, "
              f"{len(state)} tensors)", flush=True)
        return net, kind
    except RuntimeError as err:
        own_keys = set(net.state_dict())
        missing = sorted(own_keys - set(state))
        unexpected = sorted(set(state) - own_keys)
        print("[ckpt] strict load failed — key drift between checkpoint and "
              "current code:", flush=True)
        print(f"  missing ({len(missing)}): {missing[:8]}"
              f"{' ...' if len(missing) > 8 else ''}", flush=True)
        print(f"  unexpected ({len(unexpected)}): {unexpected[:8]}"
              f"{' ...' if len(unexpected) > 8 else ''}", flush=True)
        print(f"  original error: {err}", flush=True)
        # minimal script-side adaptation: every backbone tensor present in the
        # payload must still exist in the rebuilt net; then load backbone state
        # when there is any and adapt heads non-strictly, reporting residual
        # head drift. Heads-only payloads (no backbone. keys) keep the freshly
        # loaded pretrained backbone — the documented ft03 frozen /
        # --no-save-backbone semantics. Any backbone rename/shape change is
        # fatal.
        bb_state = {k: v for k, v in state.items() if k.startswith("backbone.")}
        bb_bad = [k for k in bb_state if k not in own_keys]
        if not bb_bad:
            if bb_state:
                net.load_state_dict(bb_state, strict=False)
            # heads key space: full-net payloads prefix with "heads."; heads-only
            # payloads are already net.heads' own state_dict keys ("0.0.weight"…)
            hd_state = {
                (k[len("heads."):] if k.startswith("heads.") else k): v
                for k, v in state.items()
                if not k.startswith("backbone.")
            }
            own_heads = {k[len("heads."):] for k in own_keys if k.startswith("heads.")}
            if not own_heads & set(hd_state):
                raise SystemExit(
                    "[ckpt] no head tensor survived key adaptation "
                    f"(payload head keys: {sorted(hd_state)[:8]}); "
                    "refusing to predict with randomly initialised heads"
                )
            incompatible = net.heads.load_state_dict(hd_state, strict=False)
            print(f"[ckpt] adapted: backbone tensors loaded "
                  f"({len(bb_state)}); heads missing="
                  f"{list(incompatible.missing_keys)} unexpected="
                  f"{list(incompatible.unexpected_keys)}", flush=True)
            return net, f"{kind}+heads-adapted"
        print(f"[ckpt] backbone tensors not in current net: {bb_bad[:8]}"
              f"{' ...' if len(bb_bad) > 8 else ''}", flush=True)
        raise SystemExit(
            "[ckpt] unrecoverable key drift (backbone tensors renamed/reshaped); "
            "not silently degrading — pin the ft_03 code revision that wrote "
            "this checkpoint"
        )


def spot_check_y_true(pred_df: pd.DataFrame, labels: pd.DataFrame,
                      cells=SPOT_CHECK_CELLS) -> list[dict]:
    """Re-derive y_true from labels CSV for 3 cells; raise on any mismatch."""
    results = []
    cell_set = set(cells)
    label_map = {
        (str(r.genome_id), str(r.species), str(r.drug)): (1 if r.sir == "R" else 0)
        for r in labels.itertuples(index=False)
        if (str(r.species), str(r.drug)) in cell_set
    }
    for species, drug in cells:
        sub = pred_df[(pred_df.species == species) & (pred_df.drug == drug)]
        if sub.empty:
            raise SystemExit(f"spot-check cell has no rows: {species}/{drug}")
        mism = 0
        for r in sub.itertuples(index=False):
            key = (str(r.genome_id), species, drug)
            if key not in label_map:
                raise SystemExit(f"spot-check: genome {r.genome_id} missing "
                                 f"from labels for {species}/{drug}")
            if int(r.y_true) != label_map[key]:
                mism += 1
        if mism:
            raise SystemExit(f"spot-check FAILED: {mism}/{len(sub)} y_true "
                             f"mismatches in {species}/{drug}")
        results.append({"cell": f"{species}/{drug}", "n_rows": int(len(sub)),
                        "n_R": int(sub.y_true.sum()), "mismatches": 0})
        print(f"[spot-check] {species}/{drug}: {len(sub)} rows, "
              f"{int(sub.y_true.sum())} R, 0 mismatches", flush=True)
    return results


def main(argv=None) -> int:
    ft03 = load_ft03()
    args = build_parser(ft03).parse_args(argv)
    torch, _ = ft03._load_torch()

    if not args.ckpt.exists():
        raise SystemExit(f"checkpoint not found: {args.ckpt}")
    payload = torch.load(args.ckpt, map_location="cpu", weights_only=True)
    meta = payload.get("meta") or {}
    print(f"[ckpt] {args.ckpt} mode={payload.get('mode')} "
          f"seed={meta.get('seed')} fold={meta.get('outer_fold')} "
          f"model={meta.get('model')} best_epoch={meta.get('best_epoch')} "
          f"best_valid={meta.get('best_valid_score')}", flush=True)

    # ---- tasks: same assembly as training; must equal checkpoint meta ----
    tasks = assemble_tasks(ft03, args.g1_counts, args.extra_drugs)
    meta_tasks = [tuple(t) for t in (meta.get("tasks") or [])]
    if meta_tasks and tasks != meta_tasks:
        raise SystemExit(f"task list drift vs checkpoint meta:\n  now={tasks}\n"
                         f"  ckpt={meta_tasks}")
    n_tasks = len(tasks)
    print(f"[tasks] {n_tasks} cells match checkpoint meta", flush=True)

    # ---- data assembly: identical to ft03.main() (no RNG involved on test) ----
    s16 = ft03.kmer16()
    labels, _ = s16.split_module().load_labels(args.labels)
    label_sha = s16.sha256_file(args.labels)
    if meta.get("labels_sha256") and meta["labels_sha256"] != label_sha:
        raise SystemExit(f"labels sha256 drift: now={label_sha} "
                         f"ckpt={meta['labels_sha256']}")
    split, contract = s16.verified_split(
        args.splits_dir / f"{args.outer_fold}.npz", labels, label_sha
    )
    group_ids = np.asarray(split["group_ids"])
    if meta.get("split_arrays_sha256") and \
            meta["split_arrays_sha256"] != contract.get("arrays_sha256"):
        raise SystemExit(f"split arrays sha256 drift: "
                         f"now={contract.get('arrays_sha256')} "
                         f"ckpt={meta['split_arrays_sha256']}")
    excl_path, excl_source = ft03.resolve_exclusion_path(
        args.exclude_alleles, args.no_exclusion)
    excluded, excl_stats = ft03.load_exclusion_alleles(excl_path)
    excl_stats["source"] = excl_source
    if excl_path is None:
        excl_stats["disabled_by"] = "--no-exclusion"
    allele_index_tr, allele_stats = ft03.load_allele_index(
        args.variants, args.allele_fasta, excluded
    )
    if excluded and not args.exclude_eval:
        allele_index_te, _ = ft03.load_allele_index(args.variants, args.allele_fasta)
        eval_scope = "intact"
    else:
        allele_index_te = allele_index_tr
        eval_scope = "stripped" if excluded else "n/a"
    check_meta_consistency(meta, args, excl_stats, eval_scope, excluded)
    carriers = (
        ft03.exclusion_carrier_genomes(args.variants, args.allele_fasta, excluded)
        if excluded else set()
    )
    samples_te, skip_te = ft03.build_multitask_samples(
        labels, split["test_idx"], group_ids, tasks, allele_index_te
    )
    print(f"[data] labels={len(labels)} sha={label_sha[:12]} "
          f"fold={args.outer_fold} eval_inputs={eval_scope} "
          f"test_genomes={len(samples_te)} skipped_no_allele={skip_te} "
          f"carriers={len(carriers)}", flush=True)
    if meta.get("n_test_genomes") is not None and \
            int(meta["n_test_genomes"]) != len(samples_te):
        raise SystemExit(f"test genome count drift: rebuilt={len(samples_te)} "
                         f"ckpt={meta['n_test_genomes']}")
    if not samples_te:
        raise SystemExit("no test samples after allele filtering")

    # ---- model: ft03 build_net path + checkpoint weights ----
    device = ft03.resolve_device(args.device)
    net, load_kind = load_net_state(
        ft03, payload, args.model, device, n_tasks,
        local_files_only=not args.allow_hub_download,
    )
    net.eval()
    if str(ft03.ESM_REPO) not in sys.path:
        sys.path.insert(0, str(ft03.ESM_REPO))
    from esm.models.esmc import EsmcTokenizer
    tok = EsmcTokenizer()

    # ---- predict: ft03.predict_multitask (its own pred path) ----
    ns = SimpleNamespace(batch_size=args.batch_size, max_length=args.max_length)
    print(f"[predict] device={device.type} batch_size={args.batch_size} "
          f"n_test={len(samples_te)} tasks={n_tasks}", flush=True)
    y_te, p_te, m_te = ft03.predict_multitask(ns, net, tok, samples_te, device)
    aurocs = ft03.cell_aurocs(y_te, p_te, m_te, s16.auroc)
    for j, (species, drug) in enumerate(tasks):
        n_obs = int(m_te[:, j].sum())
        n_r = int(y_te[m_te[:, j] > 0, j].sum())
        print(f"  cell {j + 1:02d} {species}/{drug}: n_test={n_obs} R={n_r} "
              f"auroc={aurocs[j]:.4f}", flush=True)

    # ---- rows: identical field set/order to ft03.main pred_rows ----
    seed = int(meta.get("seed", -1))
    pred_rows: list[dict] = []
    for j, (species, drug) in enumerate(tasks):
        obs = m_te[:, j] > 0
        for i in np.flatnonzero(obs):
            s = samples_te[int(i)]
            pred_rows.append(
                {"outer_fold": args.outer_fold, "seed": seed,
                 "species": species, "drug": drug,
                 "genome_id": s["genome_id"], "group_id": s["group_id"],
                 "carries_excluded_allele": s["genome_id"] in carriers,
                 "y_true": int(y_te[int(i), j]),
                 "y_prob": float(p_te[int(i), j])}
            )

    # ---- validation: row count vs observed masks ----
    expected_rows = int(m_te.sum())
    if len(pred_rows) != expected_rows:
        raise SystemExit(f"row count mismatch: rows={len(pred_rows)} "
                         f"observed={expected_rows}")
    print(f"[validate] row count OK: {len(pred_rows)} == sum(observed masks) "
          f"(test_genomes={len(samples_te)} x observed cells)", flush=True)

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(pred_rows)
    df.to_csv(out, index=False)
    back = pd.read_csv(out, dtype={"genome_id": str})
    if list(back.columns) != list(df.columns) or len(back) != len(df):
        raise SystemExit("round-trip read of written CSV failed")
    spot = spot_check_y_true(back, labels)
    digest = sha256_file(out)
    provenance = {
        "script": "scripts/ft_03_eval_ckpt.py",
        "ckpt": str(args.ckpt), "ckpt_load": load_kind, "seed": seed,
        "outer_fold": args.outer_fold, "n_tasks": n_tasks,
        "n_rows": len(pred_rows), "n_test_genomes": len(samples_te),
        "eval_allele_scope": eval_scope,
        "exclusion": excl_stats,
        "exclude_eval": bool(args.exclude_eval and excluded),
        "labels_sha256": label_sha,
        "split_arrays_sha256": contract.get("arrays_sha256"),
        "out_csv": str(out), "out_sha256": digest,
        "spot_checks": spot,
        "best_epoch_ckpt": meta.get("best_epoch"),
        "best_valid_score_ckpt": meta.get("best_valid_score"),
    }
    print("[done] " + json.dumps(provenance, ensure_ascii=False), flush=True)
    print(f"[sha256] {digest}  {out}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
