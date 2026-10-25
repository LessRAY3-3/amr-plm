#!/usr/bin/env python3
"""Post-hoc mechanism check: family-fold OOV genes vs embedding-minus-presence Δ.

Hypothesis (post-hoc, generated after seeing paired_delta_vs_presence_family.csv):
cells where the embedding wins are test sets rich in genes absent from the
family-fold training vocabulary (OOV), which the presence one-hot cannot use;
cells where presence wins are presence-type signals that the embedding dilutes.

Gene lookup reuses scripts/16 feature_records (feature_eligible rows keyed by
call_kind:gene_symbol). Train vocabulary = genes carried by any genome in the
family-fold train_idx (both species); a cell-level vocabulary (cell train rows
only) is computed as a robustness variant. Δ / presence AUROC are the logreg
rows (the headline within-model comparison in the embed-baseline CSV).

Note: frac_any_oov (share of test genomes with >=1 OOV gene) is expected to be
degenerate under a family holdout (near 1.0 everywhere); the discriminating
metric is mean_genome_oov_frac (per-genome share of carried genes that are OOV,
averaged over test genomes). Both are reported.

Usage (repo root): .venv/bin/python experiments/family_mechanism_oov.py
"""
from __future__ import annotations

import importlib.util
import sys
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import mannwhitneyu, spearmanr  # noqa: E402

REPO = Path(__file__).resolve().parents[1]

if str(REPO / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO / "scripts"))

DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_SPLIT = REPO / "data/processed/splits/family.npz"
DEFAULT_DELTA = REPO / "results/embed_baseline/paired_delta_vs_presence_family.csv"
SPECIES = "Escherichia coli"
OUT_MD = REPO / "results/embed_baseline/family_mechanism.md"
OUT_CSV = REPO / "results/embed_baseline/family_mechanism_cells.csv"
OUT_FIG = REPO / "results/embed_baseline/fig_family_mechanism.png"


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def feature_records(inventory: pd.DataFrame) -> dict[str, set[str]]:
    """Same genome -> gene-key mapping as scripts/16 feature_records."""
    records: dict[str, set[str]] = {}
    for r in inventory.to_dict("records"):
        if str(r["feature_eligible"]).lower() != "true":
            continue
        records.setdefault(r["genome_id"], set()).add(r["call_kind"] + ":" + r["gene_symbol"])
    return records


def cell_oov_stats(test_genomes: list[str], vocab: set[str],
                   records: dict[str, set[str]]) -> dict[str, float]:
    fracs, any_oov, all_oov, n_zero = [], 0, 0, 0
    for g in test_genomes:
        genes = records.get(g, set())
        if not genes:
            n_zero += 1
            continue
        n_oov = sum(1 for k in genes if k not in vocab)
        fracs.append(n_oov / len(genes))
        any_oov += n_oov > 0
        all_oov += n_oov == len(genes)
    n = len(test_genomes)
    n_with = n - n_zero
    return {
        "n_test": n,
        "n_test_with_genes": n_with,
        "n_zero_gene": n_zero,
        "frac_any_oov": any_oov / n if n else np.nan,
        "frac_all_oov": all_oov / n_with if n_with else np.nan,
        "mean_genome_oov_frac": float(np.mean(fracs)) if fracs else np.nan,
        "median_genome_oov_frac": float(np.median(fracs)) if fracs else np.nan,
    }


def fmt_p(p: float) -> str:
    if not np.isfinite(p):
        return "N/A (degenerate input)"
    return "< 0.001" if p < 0.001 else f"= {p:.3f}"


def fmt2(v: float) -> str:
    """Two-decimal half-up formatting (matches the hand-rounded report text)."""
    return str(Decimal(repr(float(v))).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))


def short_drug(name: str) -> str:
    """Report-style short drug names used in the conclusion paragraph."""
    return {"piperacillin/tazobactam": "pip-tazo"}.get(name, name)


def cn_num(n: int) -> str:
    """Chinese numeral for small counts, matching the report prose style."""
    return "零一二三四五六七八九"[n] if 0 <= n <= 9 else str(n)


def safe_spearman(x, y) -> tuple[float, float]:
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    mask = np.isfinite(x) & np.isfinite(y)
    x, y = x[mask], y[mask]
    if len(np.unique(x)) < 2 or len(x) < 3:
        return float("nan"), float("nan")
    return tuple(float(v) for v in spearmanr(x, y))


def main() -> int:
    kmer16 = load_script("kmer16", REPO / "scripts" / "16_kmer_baseline.py")
    labels = pd.read_csv(DEFAULT_LABELS, dtype=str, keep_default_na=False)
    inventory = pd.read_csv(DEFAULT_INVENTORY, dtype=str, keep_default_na=False)
    records = feature_records(inventory)

    with np.load(DEFAULT_SPLIT, allow_pickle=False) as saved:
        sp = {k: saved[k].copy() for k in saved.files}
    train_idx, test_idx = sp["train_idx"], sp["test_idx"]
    assert str(sp["labels_sha256"]) == kmer16.sha256_file(DEFAULT_LABELS)

    vocab_global: set[str] = set()
    for g in labels.iloc[train_idx].genome_id.tolist():
        vocab_global |= records.get(g, set())

    delta = pd.read_csv(DEFAULT_DELTA)
    cells = delta[(delta.species.eq(SPECIES)) & (delta.status.eq("OK"))]
    drugs = sorted(cells.drug.unique())

    rows = []
    for drug in drugs:
        cell_mask = labels.species.eq(SPECIES) & labels.drug.eq(drug)
        tr = train_idx[np.isin(train_idx, np.flatnonzero(cell_mask))]
        te = test_idx[np.isin(test_idx, np.flatnonzero(cell_mask))]
        te_genomes = labels.iloc[te].genome_id.tolist()
        # per-cell vocab: exactly what the presence DictVectorizer sees in 16
        vocab_cell: set[str] = set()
        for g in labels.iloc[tr].genome_id.tolist():
            vocab_cell |= records.get(g, set())
        stats = cell_oov_stats(te_genomes, vocab_global, records)
        stats_cell = cell_oov_stats(te_genomes, vocab_cell, records)
        sub = cells[cells.drug.eq(drug)]
        r0 = sub.iloc[0]
        row = {
            "split": "family", "species": SPECIES, "drug": drug,
            "n_train_cell": len(tr), "n_vocab_global": len(vocab_global),
            "n_vocab_cell": len(vocab_cell),
            **stats,
            "n_test_R": int(r0.n_test_R),
            "n_test_S": int(r0.n_test_S),
            "frac_any_oov_cellvocab": stats_cell["frac_any_oov"],
            "frac_all_oov_cellvocab": stats_cell["frac_all_oov"],
            "mean_genome_oov_frac_cellvocab": stats_cell["mean_genome_oov_frac"],
        }
        for m in ("logreg", "rf", "xgb"):
            mrow = sub[sub.model.eq(m)]
            if len(mrow):
                r = mrow.iloc[0]
                row[f"delta_{m}"] = r.delta_auroc
                row[f"auroc_presence_{m}"] = r.auroc_presence
                row[f"auroc_embedding_{m}"] = r.auroc_embedding
        row["delta_mean3"] = float(np.nanmean([row["delta_logreg"], row["delta_rf"], row["delta_xgb"]]))
        rows.append(row)
    tab = pd.DataFrame(rows)
    tab["group"] = np.where(tab.delta_logreg > 0, "win", "loss")
    tab.to_csv(OUT_CSV, index=False)

    d = tab.delta_logreg.to_numpy()
    x_any = tab.frac_any_oov.to_numpy()
    x_oov = tab.mean_genome_oov_frac.to_numpy()
    x_pres = tab.auroc_presence_logreg.to_numpy()

    rho_any, p_any = safe_spearman(x_any, d)          # degenerate: all 1.0
    rho_oov, p_oov = safe_spearman(x_oov, d)          # primary OOV metric
    rho_pres, p_pres = safe_spearman(x_pres, d)       # secondary
    rho_mean, p_mean = safe_spearman(x_oov, tab.delta_mean3.to_numpy())
    rho_cell, p_cell = safe_spearman(tab.mean_genome_oov_frac_cellvocab.to_numpy(), d)
    # ampicillin is a degenerate cell (252R/1S); check Δ~presence AUROC without it
    keep = ~tab.drug.eq("ampicillin").to_numpy()
    rho_pres7, p_pres7 = safe_spearman(x_pres[keep], d[keep])

    win = tab.loc[tab.group.eq("win"), "mean_genome_oov_frac"].to_numpy()
    loss = tab.loc[tab.group.eq("loss"), "mean_genome_oov_frac"].to_numpy()
    u_stat, p_mw = mannwhitneyu(win, loss, alternative="greater", method="auto")
    _, p_mw_two = mannwhitneyu(win, loss, alternative="two-sided", method="auto")

    win_all = tab.loc[tab.group.eq("win"), "frac_all_oov"].to_numpy()
    loss_all = tab.loc[tab.group.eq("loss"), "frac_all_oov"].to_numpy()
    _, p_mw_all = mannwhitneyu(win_all, loss_all, alternative="greater", method="auto")

    # ---- figure: two panels
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
    colors = np.where(tab.group.eq("win"), "#c0392b", "#2471a3")
    ax = axes[0]
    ax.scatter(x_oov, d, c=colors, s=70, zorder=3)
    for _, r in tab.iterrows():
        ax.annotate(r.drug, (r.mean_genome_oov_frac, r.delta_logreg),
                    textcoords="offset points", xytext=(6, 4), fontsize=8)
    ax.axhline(0, color="gray", lw=0.8)
    ax.set_xlabel("mean per-genome OOV gene share\n(fraction of carried genes absent from train vocab)")
    ax.set_ylabel("ΔAUROC (embedding − presence, logreg)")
    ax.set_title(f"A  Δ vs OOV intensity (Spearman ρ={rho_oov:.2f}, p {fmt_p(p_oov)})")
    ax = axes[1]
    ax.scatter(x_pres, d, c=colors, s=70, zorder=3)
    for _, r in tab.iterrows():
        ax.annotate(r.drug, (r.auroc_presence_logreg, r.delta_logreg),
                    textcoords="offset points", xytext=(6, 4), fontsize=8)
    ax.axhline(0, color="gray", lw=0.8)
    ax.axvline(0.5, color="gray", lw=0.8, ls="--")
    ax.set_xlabel("presence-model AUROC (logreg)")
    ax.set_ylabel("ΔAUROC (embedding − presence, logreg)")
    ax.set_title(f"B  Δ vs presence AUROC (Spearman ρ={rho_pres:.2f}, p {fmt_p(p_pres)})")
    fig.suptitle("G2 family fold: post-hoc mechanism check (red = embedding win, blue = loss)", y=1.02)
    fig.tight_layout()
    fig.savefig(OUT_FIG, dpi=200, bbox_inches="tight")
    plt.close(fig)

    # ---- markdown report
    def cell_line(r):
        return (f"| {r.drug} | {r.n_test} | {r.frac_any_oov:.3f} | {r.frac_all_oov:.3f} | "
                f"{r.mean_genome_oov_frac:.3f} | {r.delta_logreg:+.3f} | "
                f"{r.auroc_presence_logreg:.3f} | {r.group} |")

    lines = [
        "# G2 家族折 Δ(embedding−presence) 的 OOV 机制检验（post-hoc）",
        "",
        "**性质**：看完 `paired_delta_vs_presence_family.csv` 之后提出的探索性假说，"
        "属 post-hoc 机制解释，不是预注册检验；所有 p 值为描述性参考，未做多重比较校正。"
        "n=8 个药格（赢格 3 / 输格 5），检验功效极低。",
        "",
        "## 方法",
        "",
        "- 基因查表复用 `scripts/16_kmer_baseline.py::feature_records`：`feature_eligible=true` "
        "行按 `call_kind:gene_symbol` 计为该基因组携带的一个基因（presence 特征同款）。",
        "- family 折 train 词表 = `family.npz` 中 `train_idx` 全部基因组（两物种）携带的基因并集，"
        f"共 {len(vocab_global)} 个基因键；cell 级词表（仅该药 train 行）作为稳健性对照。",
        "- OOV = 测试基因组携带的基因不在 train 词表内。三个格级指标：",
        "  - `frac_any_oov`：测试基因组中携带 ≥1 个 OOV 基因的比例（假说原始指标）；",
        "  - `frac_all_oov`：在携带 ≥1 合格基因的测试基因组中全部基因均为 OOV 的比例；",
        "  - `mean_genome_oov_frac`：逐基因组算 OOV 基因占比后对测试基因组取均值"
        "（OOV「强度」，本分析的主指标）。",
        "- Δ 与 presence AUROC 取 embed-baseline CSV 的 **logreg** 行（与报告口径一致："
        "pip-tazo +0.81 / ertapenem +0.48 / ceftazidime −0.31）。",
        "- 统计：Spearman 秩相关（n=8 格）；赢格（Δ_logreg>0，n=3）vs 输格（Δ_logreg<0，n=5）"
        "Mann-Whitney（auto，无 ties 小样本时为 exact）。",
        "",
        "## 各格 OOV 与 Δ（Ec，family 折，8 个可评估格）",
        "",
        "| drug | n_test | frac_any_oov | frac_all_oov* | mean_genome_oov_frac | Δ_logreg | presence AUROC | 组 |",
        "|---|---|---|---|---|---|---|---|",
    ]
    lines += [cell_line(r) for _, r in tab.iterrows()]
    lines += [
        "",
        "\\* 分母为携带 ≥1 合格基因的测试基因组。完整数值见 `results/embed_baseline/family_mechanism_cells.csv`。",
        "",
        "## 检验结果",
        "",
        f"0. **假说原始指标退化**：`frac_any_oov` 在全部 8 格均 = 1.000——家族折下每个测试基因组"
        "都至少携带 1 个训练词表外基因，该指标无格间变异，无法支持或反驳假说"
        f"（Spearman ρ = {rho_any:.3f}，p {fmt_p(p_any)}）。因此主检验改用有变异的 OOV 强度指标"
        "`mean_genome_oov_frac`。",
        f"1. **Δ vs mean_genome_oov_frac（Spearman，主检验）**：ρ = {rho_oov:.3f}，"
        f"p {fmt_p(p_oov)}（n=8）。稳健性：cell 级词表变体 ρ = {rho_cell:.3f}，p {fmt_p(p_cell)}；"
        f"三模型平均 Δ 变体 ρ = {rho_mean:.3f}，p {fmt_p(p_mean)}。",
        f"2. **赢格 vs 输格 mean_genome_oov_frac（Mann-Whitney, auto）**：赢格 n={len(win)} "
        f"（均值 {win.mean():.3f}，范围 {win.min():.3f}–{win.max():.3f}），"
        f"输格 n={len(loss)}（均值 {loss.mean():.3f}，范围 {loss.min():.3f}–{loss.max():.3f}）；"
        f"U = {u_stat:.1f}，单侧 p {fmt_p(p_mw)}，双侧 p {fmt_p(p_mw_two)}。"
        f"frac_all_oov 单侧 p {fmt_p(p_mw_all)}。",
        f"3. **presence AUROC vs Δ（Spearman，二次分析）**：ρ = {rho_pres:.3f}，p {fmt_p(p_pres)}；"
        f"剔除退化格 ampicillin（252R/1S）后 n=7：ρ = {rho_pres7:.3f}，p {fmt_p(p_pres7)}。",
        "",
        "## 图",
        "",
        f"![family mechanism](fig_family_mechanism.png) — 保存于 `{OUT_FIG.relative_to(REPO)}`（dpi=200）。"
        "面板 A：Δ vs OOV 强度；面板 B：Δ vs presence AUROC。红色 = 嵌入赢格，蓝色 = 输格。",
        "",
        "## 可进报告讨论的结论（中文，post-hoc）",
        "",
        conclusion_text(tab, rho_oov, p_oov, p_mw, rho_pres, p_pres),
        "",
    ]
    OUT_MD.write_text("\n".join(lines), encoding="utf-8")
    print(f"wrote {OUT_MD}")
    print(f"wrote {OUT_CSV}")
    print(f"wrote {OUT_FIG}")
    print(f"frac_any_oov constant? unique={np.unique(x_any)}")
    print(f"Spearman Δ~mean_genome_oov_frac: rho={rho_oov:.3f} p={p_oov:.4f}")
    print(f"Spearman Δ~mean_oov (cell vocab): rho={rho_cell:.3f} p={p_cell:.4f}")
    print(f"Spearman Δ~mean_oov (mean3 Δ): rho={rho_mean:.3f} p={p_mean:.4f}")
    print(f"Mann-Whitney win>loss (oov intensity): U={u_stat} p_onesided={p_mw:.4f} two={p_mw_two:.4f}")
    print(f"Spearman Δ~presence AUROC: rho={rho_pres:.3f} p={p_pres:.4f}")
    print(f"Spearman Δ~presence AUROC (excl. ampicillin): rho={rho_pres7:.3f} p={p_pres7:.4f}")
    return 0


def conclusion_text(tab: pd.DataFrame, rho_oov: float, p_oov: float, p_mw: float,
                    rho_pres: float, p_pres: float) -> str:
    """Post-hoc conclusion paragraph; every number is formatted from `tab`/stats."""
    n_cells = len(tab)
    n_win = int(tab.group.eq("win").sum())
    x_oov = tab.mean_genome_oov_frac.to_numpy(dtype=float)
    any_vals = tab.frac_any_oov.to_numpy(dtype=float)
    any_disp = (f"{any_vals[0]:.3f}" if np.unique(any_vals).size == 1
                else f"{any_vals.min():.3f}–{any_vals.max():.3f}")
    win_tab = tab[tab.group.eq("win")]
    loss_tab = tab[tab.group.eq("loss")]
    win_names = "、".join(short_drug(d) for d in
                         win_tab.sort_values("delta_logreg", ascending=False).drug)
    loss_names = [short_drug(d) for d in loss_tab.drug]  # tab is drug-sorted
    loss_txt = (loss_names[0] if len(loss_names) < 2
                else loss_names[0] + "、\n" + "、".join(loss_names[1:]))
    win_mean = win_tab.mean_genome_oov_frac.mean()
    loss_mean = loss_tab.mean_genome_oov_frac.mean()
    top2 = loss_tab.nlargest(2, "mean_genome_oov_frac").sort_values("drug")
    loss_top = "/".join(short_drug(d) for d in top2.drug)
    loss_top_vals = "/".join(fmt2(v) for v in top2.mean_genome_oov_frac)
    win_min = win_tab.sort_values("mean_genome_oov_frac").iloc[0]
    amp = tab[tab.drug.eq("ampicillin")].iloc[0]
    win_pres = win_tab.sort_values("auroc_presence_logreg")
    win_pres_pairs = "、".join(
        f"{short_drug(r.drug)}≈{fmt2(r.auroc_presence_logreg)}" for _, r in win_pres.iterrows())
    # cephalosporin presence 命中（AUROC>0.5）的格-模型对范围；无命中时退回全范围
    cef_vals = tab.loc[tab.drug.str.startswith("cef"),
                       [f"auroc_presence_{m}" for m in ("logreg", "rf", "xgb")]]
    cef_vals = cef_vals.to_numpy(dtype=float).ravel()
    cef_hits = cef_vals[cef_vals > 0.5] if (cef_vals > 0.5).any() else cef_vals
    amp_emb = [float(amp[f"auroc_embedding_{m}"]) for m in ("logreg", "rf", "xgb")]
    return f"""\
（post-hoc 机制解释，非预注册检验）假说"赢格 = 测试集 OOV 基因比例高"在本数据中**不成立**，
分两层证据：（i）假说原始指标"测试基因组携带 ≥1 个 OOV 基因的比例"在家族折下全部 {n_cells} 格恒为
{any_disp}——家族外推切分使每个测试基因组都至少携带一个训练词表外基因，该指标无格间变异，结构上
就无法区分赢/输格；（ii）换用有变异的 OOV 强度指标（逐基因组 OOV 基因占比的格内均值，
格间范围 {fmt2(x_oov.min())}–{fmt2(x_oov.max())}）后，ΔAUROC 与 OOV 强度无相关（Spearman ρ={rho_oov:.2f}，p {fmt_p(p_oov)}），
赢格（{win_names}）OOV 强度均值 {win_mean:.2f} 与输格（{loss_txt}）{loss_mean:.2f} 差异不显著
（Mann-Whitney 单侧 p {fmt_p(p_mw)}）；且输格 {loss_top} 的 OOV 强度（{loss_top_vals}）
反而高于赢格 {short_drug(win_min.drug)}（{fmt2(win_min.mean_genome_oov_frac)}），方向与假说相悖。数据支持的替代解释是二次分析的结果：
presence AUROC 与 Δ 呈强负相关（ρ={rho_pres:.2f}，p {fmt_p(p_pres)}，剔除 {int(amp.n_test_R)}R/{int(amp.n_test_S)}S 的退化格
ampicillin 后方向不变）——**presence 基线越强，嵌入的相对优势越小乃至翻负**。{cn_num(n_win)}个赢格的
presence AUROC 均 ≤0.5（{win_pres_pairs}），即 presence
one-hot 在这些药上本身就失效（碳青霉烯/酶抑制剂复合制剂的耐药机制更分散、单基因 presence
信号弱），嵌入的"赢"主要是相对一个已失效的基线；而 cephalosporin 格 presence AUROC {fmt2(cef_hits.min())}–{fmt2(cef_hits.max())}
（TEM/SHV/CTX-M 等已知基因的 presence 命中率高），嵌入的分布式表征稀释了这种"某个已知基因
在不在"的判别信号，Δ 转负。口径警示：ampicillin 格测试集 {int(amp.n_test)} 株中 {int(amp.n_test_R)} 株为 R，其 Δ>0 反映
presence 基线在极端类别不平衡下的失效（AUROC≈{fmt2(amp.auroc_presence_logreg)} 反随机），嵌入绝对判别力也弱
（AUROC {fmt2(min(amp_emb))}–{fmt2(max(amp_emb))}），不宜作为"嵌入有效"的正面证据。综上，OOV 假说不获支持；
"presence 基线强度决定 Δ 符号"是与全部 {n_cells} 格数据一致的候选解释，但 n={n_cells}、赢格仅 {n_win}、
假说为事后提出，全部 p 值只作描述性参考；建议报告中标注为 post-hoc 探索，并以预注册的
机制实验（如按耐药机制分层、控制 presence 信号强度的重采样）作为后续验证路径。"""


if __name__ == "__main__":
    raise SystemExit(main())
