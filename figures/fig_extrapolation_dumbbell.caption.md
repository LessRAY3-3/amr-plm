# 图注草稿：fig_extrapolation_dumbbell.png

**图 X. 家族折外推区增量：presence 基线 vs ESMC-600M / ESMC-6B 嵌入的 AUROC
（大肠杆菌，8 个可评估药格，logreg 头）。** 左面板 A 为 dumbbell 图：每格一行，
三个点横排连线——蓝色菱形 = presence 基线 AUROC、橙色方块 = 600M 嵌入 AUROC、
绿色三角 = 6B 嵌入 AUROC；y 轴按 presence AUROC 从弱到强排列（下弱上强）。
右侧 Δ(6B) 列为 AUROC(6B 嵌入) − AUROC(presence)，红色加 `*` 标记 Δ 符号相对
600M 翻转的药格。600M 口径下嵌入赢 3/8 格（ampicillin、ertapenem、pip-tazo）；
6B 口径下赢 5/8 格——aztreonam（Δ600M −0.12 → Δ6B +0.20，6B bootstrap 95% CI
[−0.00, 0.39] 跨零）与 ceftazidime（−0.31 → +0.19，CI [0.11, 0.27] 不跨零）两格
翻盘，cefotaxime / ceftriaxone / meropenem 三格在两个规模下均为负。

右面板 B 复刻机制图：Δ vs presence AUROC 散点（橙 = 600M，绿 = 6B；空心点/红字
= 相对 600M 的符号翻盘格）。机制结论：**presence 强度决定 Δ 符号——presence 基线
越强，嵌入相对增量越小乃至翻负（Spearman ρ = −0.96，600M logreg，n = 7，剔除
退化格 ampicillin（252R/1S）；含该格 ρ = −0.90）**；6B 同口径 ρ = −0.89。三个
presence AUROC ≤ 0.27 的弱基线格（pip-tazo 0.15、ampicillin 0.05、ertapenem 0.27）
在两个规模下均为嵌入赢格——嵌入的"赢"主要是相对一个已失效的 one-hot 基线；而
presence AUROC ≥ 0.66 的头孢曲松/头孢他啶/头孢噻肟格，6B 只在 ceftazidime 一格
实现翻盘。口径警示：机制解释为 post-hoc 探索（见
`results/embed_baseline/family_mechanism.md`，OOV 假说不获支持；presence 强度假说
为事后提出，n = 8、p 值仅作描述性参考）；ampicillin 格极端类别不平衡（252R/1S），
不宜作为"嵌入有效"的正面证据。

数据：`results/embed_baseline/paired_delta_vs_presence_family.csv`（600M）与
`paired_delta_vs_presence_family_6b.csv`（6B），species=Escherichia coli、
model=logreg、status=OK 的 8 格（cefpodoxime、ceftazidime/avibactam、imipenem 为
UNAVAILABLE_CLASS_COUNTS，不入图）。作图：`scripts/rv06_fig_extrapolation_dumbbell.py`。

**Figure X. Family-split extrapolation region: AUROC of the presence baseline vs
ESMC-600M / ESMC-6B embeddings (8 evaluable E. coli drug cells, logreg head).**
Panel A (dumbbell): one row per drug cell; three horizontally aligned points joined
by a line — blue diamond = presence-baseline AUROC, orange square = 600M embedding
AUROC, green triangle = 6B embedding AUROC; rows are ordered by ascending presence
AUROC. The right-hand Δ(6B) column reports AUROC(6B embedding) − AUROC(presence);
red values with `*` mark cells whose Δ sign flips relative to 600M. Embeddings beat
presence in 3/8 cells at 600M (ampicillin, ertapenem, pip-tazo) and in 5/8 at 6B —
aztreonam (Δ600M −0.12 → Δ6B +0.20; 6B bootstrap 95% CI [−0.00, 0.39], crossing
zero) and ceftazidime (−0.31 → +0.19; CI [0.11, 0.27], excluding zero) flip, while
cefotaxime, ceftriaxone and meropenem stay negative at both scales.

Panel B replicates the mechanism scatter: Δ vs presence AUROC (orange = 600M,
green = 6B; open markers / red labels = sign flips vs 600M). Mechanism: **presence
strength sets the sign of Δ — the stronger the presence baseline, the smaller (and
eventually negative) the embedding increment (Spearman ρ = −0.96 for 600M logreg,
n = 7 excluding the degenerate ampicillin cell with 252R/1S; ρ = −0.90 including
it)**; 6B gives ρ = −0.89 on the same footing. All three weak-baseline cells
(presence AUROC ≤ 0.27: pip-tazo 0.15, ampicillin 0.05, ertapenem 0.27) are
embedding wins at both scales — the "win" is largely relative to a failed one-hot
baseline — whereas for the strong-baseline cephalosporin cells (presence AUROC
≥ 0.66) 6B flips only ceftazidime. Caveat: the mechanism account is post-hoc
exploratory (`results/embed_baseline/family_mechanism.md`; the OOV hypothesis is
unsupported, and the presence-strength hypothesis was formulated after inspecting
the data — n = 8, all p values descriptive); the ampicillin cell is extremely
class-imbalanced (252R/1S) and is not positive evidence for embeddings.

Data: `results/embed_baseline/paired_delta_vs_presence_family.csv` (600M) and
`paired_delta_vs_presence_family_6b.csv` (6B), species=Escherichia coli,
model=logreg, status=OK (cefpodoxime, ceftazidime/avibactam and imipenem are
UNAVAILABLE_CLASS_COUNTS and excluded). Plot: `scripts/rv06_fig_extrapolation_dumbbell.py`.
