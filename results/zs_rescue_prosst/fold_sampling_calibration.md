# ProSST 折叠采样降档校准（zs_12b）

KPC-2（293 aa）三套结构：canonical MPS 10x50 / CPU fp32 10x50 / CPU fp32 3x15。

| pair | identical tokens | fraction |
|---|---|---|
| canonical_mps_10x50 vs cpu_fp32_10x50 | 150/293 | 0.511945 |
| canonical_mps_10x50 vs cpu_fp32_3x15 | 155/293 | 0.52901 |
| cpu_fp32_10x50 vs cpu_fp32_3x15 | 241/293 | 0.822526 |

探针位点 47 个（24-40,60-70,160-167,230-240），逐位点 20 种氨基酸；LM head 已 tie（`cls.predictions.decoder.weight`，sha `42146fdf9793…`）。

| pair | mean abs dLLR | max abs dLLR |
|---|---|---|
| cpu_fp32_3x15 - canonical_mps_10x50 | 0.679586 | 4.249254 |
| cpu_fp32_10x50 - canonical_mps_10x50 | 0.814793 | 6.973254 |
| cpu_fp32_3x15 - cpu_fp32_10x50 | 0.484797 | 8.018524 |

读数：3x15 CPU fold keeps 0.52901 of structure tokens identical to the canonical MPS 10x50 fold, vs 0.511945 for a CPU fold at canonical 10x50 sampling — the CPU/fp32 port costs more token identity than the sampling downgrade does (the two CPU folds agree with each other at 0.822526); mean |dLLR| 0.679586, max 4.249254
