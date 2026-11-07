# Within-group dose law v2: power/equivalence audit (post-hoc, descriptive)

- input: `results/ctxm_axis_semantics/per_genome_annotated.csv` (6909 rows, 1990 genomes)
- main protocol: B=10000, seeds=[42, 43, 44] (mean±std per target)
- verdict rule: 参考效应均为负值。若某族平均置信区间的下界满足 ci_lo_mean > r，称该族排除了参照效应 r（即 r 这个量级的负效应已被数据以 95% 置信排除）。一个族的全部参照都被排除时记 true_weak（效应缺失）；只要还有一个参照未被排除就记 underpowered（证据缺失）。

## 1. Family verdicts (v2 main protocol mean CI; v1 B=2000 frozen in brackets)

- **ctxm**: beta=-0.0070, CI [-0.5801, +0.6174] -> **true_weak** (excluded: tem_group_fe_raw, pooled_slope; not excluded: none) [v1: true_weak]
- **shv**: beta=-0.1732, CI [-0.4795, +0.1280] -> **true_weak** (excluded: tem_group_fe_raw, pooled_slope; not excluded: none) [v1: true_weak]
- **tem**: beta=-0.8050, CI [-0.9736, -0.6333] -> **underpowered** (excluded: none; not excluded: tem_group_fe_raw, pooled_slope) [v1: underpowered]

## 2. TEM downsampling to CTX-M scale

- reps=200, genomes/rep≈199, beta median=-0.8167, 2.5/97.5 pct=[-1.1568, -0.4151], share_negative=+1.0000

## 3. Pooled / per-family v2 numbers (mean over seeds)

- pooled: beta=-0.6459±+0.0000, ci_lo mean=-0.8029 (min -0.8041)
- ctxm: beta=-0.0070±+0.0000, ci_lo mean=-0.5801 (min -0.5965)
- shv: beta=-0.1732±+0.0000, ci_lo mean=-0.4795 (min -0.4841)
- tem: beta=-0.8050±+0.0000, ci_lo mean=-0.9736 (min -0.9753)

## 4. Honesty bounds

- post-hoc descriptive; reference magnitudes (TEM/pooled beta) come from the
  same data (circularity), so verdicts are audit-grade, not confirmatory;
- v1 tier (frozen, commit 90e72ca) = tier2_partial; v2 tiers per seed = ['tier2_partial', 'tier2_partial', 'tier2_partial'];
- v1 group_fe_z reported for context only.

## 5. Products

- `equivalence_bounds.csv`
- `tem_downsampling.csv`
- `main_protocol_runs.csv`
- `main_protocol_summary.csv`
- `pooled_stats_v2.json`
- `report.md`
- `provenance.json`

- commit: pending (base 345e8f6); machine: m4air; date: 2026-11-07.
