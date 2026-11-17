# FT03 已验收折的区间分类汇总（2026-11-18 快照）

![FT03 accepted-fold evidence](../figures/ft03_evidence_overview_20261118.png)

本图只汇总已发表回执中的计数，不读取样本预测，不重新拟合或重抽区间。
random 与 family 的三 seed 重载及探索性统计已在各自范围验收；
time 与 genome_clonal 在此快照尚未完成整折验收，因此不画成零结果。

| 折 / 重采样单位 | 区间全部高于 +0.01 | 区间完全位于 (−0.01, +0.01) | 区间全部低于 −0.01 | 不确定 | 比较数 |
|---|---:|---:|---:|---:|---:|
| random / genome_id | 0 | 1 | 8 | 42 | 51 |
| random / ANI99 | 0 | 7 | 0 | 44 | 51 |
| family / genome_id | 4 | 0 | 4 | 16 | 24 |
| family / ANI99 | 2 | 0 | 3 | 19 | 24 |

每行比较数为可比较任务数 × logreg/rf/xgb 三基线。random 为17个主任务，
family 为8个主任务，后者另9个主任务不可比较；两折均有19个头，其中2个
CASE_ONLY头不进入主比较。回执的 `n_cells_evaluated` 实际记录51/24个比较，
不能把它解释为51/24个独立任务。两种重采样复用同一批比较，不能相加扩充分母，
也不能据本图直接检验两折差异。

分类沿用95% percentile区间与±0.01研究边界的严格不等式；碰到边界而不满足
任一整段条件时属于不确定。历史字段名 `equivalent_to_zero` 仅为区间位置类别，
不是正式TOST的等效结论。未作多重性校正，bootstrap条件于拟合后的三seed集成，
没有重抽seed，不代表完整训练不确定性。

family在两种单位下均保留的两项正向比较来自同一个任务，该任务少数类别测试
样本只有1个，FT集成AUROC为0.140873。相对某基线为正不表示绝对判别可用，
也不支持稳定外推或临床用途。主口径的另外两项正向比较在ANI99下变为不确定。
详见 [random结果](g4_ft03_random_results_2026-11-17.md) 与
[family结果及少数类别限制](g4_ft03_family_results_2026-11-17.md)。

## 来源与复绘

[随仓库发布的聚合计数](ft03_interval_counts_2026-11-18.json)包含两份原统计回执的
路径及SHA、对应provenance SHA、类别计数和日期。生成时逐一匹配原回执及provenance，
并核对三seed、repeat_a来源、三基线、17个主任务和不可比较分母。
原始回执仍在本地 `results/remote_harvest_20261117_evening/`，没有随图上传。
图和汇总足以复绘展示，不等于能在干净检出上重做原模型实验或独立认证远端验收。

在仓库根、有matplotlib的环境中运行（目标路径必须尚不存在）：

```bash
python experiments/ft03_evidence_overview.py --out /tmp/ft03_evidence_overview.png
```

脚本使用已发布聚合数据，校验类别、分母与本图适用范围后渲染；不联网。
本机实际用 `.venv` 渲染并目视核验，`.venv-ci` 未安装matplotlib。
本地图示回执为 `results/ft03_evidence_overview_20261118/receipt.json`；
原统计文件及既有图均保留，新图不替代历史模型结果。
