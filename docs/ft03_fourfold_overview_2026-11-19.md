# FT03四折封存统计：区间分类与分母核对

![四折区间分类](../figures/ft03_fourfold_overview_20261119.png)

2026-11-19：逐行核对已有ensemble与ANI99表，检查严格±0.01区间分类、基线唯一性、不可评估任务和原回执摘要。未运行模型、生成新预测或重算AUROC/置信区间。

| 折/口径 | 正向 | 区间内 | 负向 | 不确定 | 不可估计 | 比较数 |
|---|---:|---:|---:|---:|---:|---:|
| random/genome_id | 0 | 1 | 8 | 42 | 0 | 51 |
| random/ANI99 | 0 | 7 | 0 | 44 | 0 | 51 |
| family/genome_id | 4 | 0 | 4 | 16 | 0 | 24 |
| family/ANI99 | 2 | 0 | 3 | 19 | 0 | 24 |
| time/genome_id | 2 | 1 | 4 | 26 | 0 | 33 |
| time/ANI99 | 4 | 3 | 2 | 21 | 3 | 33 |
| genome_clonal/cluster_id | 1 | 0 | 3 | 47 | 0 | 51 |
| genome_clonal/ANI99 | 5 | 2 | 2 | 42 | 0 | 51 |

每折17个主任务，可比较任务为17/8/11/17，分别乘3个基线得到51/24/33/51比较。family的9个、time的6个不可评估任务保留；time ANI99的3项不可估计比较是另一层分母，不能混为0增益。clonal主单位为cluster_id；其他折为genome_id，两种重采样不得累加为独立证据。

所有分类均为探索性95% percentile区间位置，非正式TOST，未校正多重比较；bootstrap条件于已拟合集成，没有重抽训练seed。不确定不等于等效，局部正向不等于普遍胜出；family的少数类别限制继续保留。

## 复核边界与复绘

本轮完成159项主比较及对应159项ANI99分类的表内核对；这是核对既有区间和计数，不是重新生成区间。图中标注的是聚合核查时的边界；随后完成的time/clonal点估计复算与标签分母勘误见[独立核查记录](ft03_point_reconciliation_2026-11-19.md)，全文最终审查仍待完成。原11月18日图及原统计文件均保留。

聚合源：[JSON](ft03_interval_counts_2026-11-19.json)，含原receipt及provenance摘要。复绘不需样本数据；原训练无法仅靠这些聚合数重现。

```sh
python experiments/ft03_fourfold_overview.py --out /tmp/ft03_fourfold_overview.png
```

目标必须不存在。依赖matplotlib。本地核查记录在`results/ft03_aggregate_review_20261119_v2/`，未随仓库发布。

进度见[队列完成记录](ft03_queue_closeout_2026-11-19.md)，范围见[主线必需项](minimum_closeout_scope_2026-11-18.md)。
