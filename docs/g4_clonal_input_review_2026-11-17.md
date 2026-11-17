# Clonal 输入与历史 seed42 来源核查（未启动新训练）

本轮执行后续方案中“clonal 契约先核”。只读取旧检查点并核对摘要、重建输入材料，
没有运行新的模型前向，没有重新认证历史 0/19。

## 外层切分

修复 labels SHA 为 `f94f322a67462f2bb9dad0f8a9096cd5585faf23499c3b0c769485e30314fdac`。
canonical clonal split 位于
`results/date_sequence_repair_20261109_v2/splits/splits/genome_clonal.npz`，文件SHA为
`59404aade9adeb707c278e20ccb46619cb0b498ffe17661de88bc6ca5631260c`，数组SHA为
`6577ec7d91345b697e3fa94130a68247f420f6ab9e0ad91854d70c0b879e7d46`。

通过仓库现行 `verified_split`，不启用legacy放宽：

- train/test分别49553/14098个标签行，2326/581个cluster_id组；组交集0。
- 精确重复修复删除36个标签行；日期修复未再改变此折分区。
- 外层NPZ不包含valid_idx，不能把它当作已经核实内层验证划分。

## 已知历史检查点，按主机定位

M3 `/Users/leisirui/amr-plm/models/ft03/seed42/checkpoint.pt` 为734334987 bytes，
SHA仍是 `9e3f150abe5745830daa6b792df10adf745405b292c7ac45c6ce6b3577e7f8b0`，
与11月9日已登记值一致。对应meta SHA为
`0b122a008ef61fa85aebfd4b44a6189a3d62626b6ad1496c4b337b1fc0d579bd`，
fold=genome_clonal、seed=42、full ESMC-300M、19头。

它绑定的是旧labels `38a5a4f6…` / split数组 `548218cc…`，不能当成纠错后的权重。
4070同名目录的含义不能由M3路径推定；主机、fold、seed、摘要必须共同标识来源。

## 内层材料比较

使用当前FT03生成器、上述19任务、原排除表与训练/测试等位策略；
按现行默认inner_val_fraction=0.15分别重建三seed。历史lane仅为对照重建
而启用legacy读取，不用于训练。各lane的train/valid/test克隆组交集均为0。

| seed | 历史lane train/valid/test基因组数 | repaired lane | 输入材料变化 |
|---|---:|---:|---|
| 42 | 6064 / 1110 / 2146 | 6061 / 1110 / 2145 | train移除3株、test移除1株；valid有序材料摘要相同 |
| 43 | 5173 / 2001 / 2146 | 5171 / 2000 / 2145 | train移除2株、valid移除1株、test移除1株 |
| 44 | 6073 / 1101 / 2146 | 6070 / 1101 / 2145 | train移除3株、test移除1株；valid有序材料摘要相同 |

seed42历史lane人数与其原meta一致，但这只是人数对照成功，**不证明历史执行源码、
输入行序和默认参数已经全部追溯一致**。seed43验证集比例较大来自按整组划分的
当前算法，不能为了接近15%而拆开克隆组或另挑seed。

三个seed的训练材料和测试材料均已改变，因此不能直接复用旧权重当纠错后训练。
后续仍须冻结完整任务、源码、模型与参数契约，以独立输出/检查点目录重训并验收。
本轮没有据此提前调度clonal，也不将它混入正在运行的random/family/time队列。

本机证据（含源SHA及执行脚本）分别为
`results/clonal_input_review_20261117/` 与 `results/clonal_material_review_20261117/`。
