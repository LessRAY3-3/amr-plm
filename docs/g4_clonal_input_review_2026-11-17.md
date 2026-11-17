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

## 接续入口尚须补齐

接续检查时，原FT03验收器只注册random/family/time，统计器还显式要求split的
`group_key=genome_id`；此clonal输入的`group_key=cluster_id`，因此直接换fold参数
会被拒绝。仅把clonal加入CLI选项不足以完成接续，不能放宽守卫让它静默通过。

独立clonal执行前须同时注册已核实的split摘要、核对重载输入，并预先固定
整克隆组的配对重采样及输出单位名称。不能把cluster_id抽样写成genome_id，
也不能拆开克隆内样本来增加独立单位；ANI99另列敏感性。这些属于训练前的必要工作，不是等权重出来后再决定的口径。

本机证据（含源SHA及执行脚本）分别为
`results/clonal_input_review_20261117/` 与 `results/clonal_material_review_20261117/`。

本轮随后补入上述clonal文件/数组SHA，验收和统计CLI可识别此折。统计器仅在
`genome_clonal + cluster_id`配对下使用整克隆组主抽样；其他三折仍要求genome_id，
错误配对直接拒绝。ANI99另列敏感性，不改变现有三折的抽样单位。
新增`primary_bootstrap_unit`及`n_primary_groups`明确标识；历史兼容字段
`n_genome_groups`计的仍是分组数，不能在clonal中读成独立基因组数。

实际修复输入预检：6个文件摘要检查通过，数组摘要与已核实值一致；外层test
有581个克隆组，具体每任务/有预测人群的单位数仍须分别计算。相关轻环境测试
77 passed / 4 skipped（torch）；完整非slow轻环境1399 passed / 21 skipped /
7 deselected，完整环境1417 passed / 3 skipped / 7 deselected，ruff通过。凭据：
`results/clonal_acceptance_support_preflight_20261117/receipt.json`。
这仍不是重载通过：没有新clonal权重、没有执行clonal统计；独立训练/队列契约
仍待完成。当前FT03队列默认范围保持random/family/time，不自动添加clonal。

此处是在修复后clonal训练前明确的执行口径，不恢复原方案10-seed等预注册身份。

## M3 独立队列准备完成

已在新目录 `ft03_clonal_20261117` 部署23个明确列出的输入/源码文件
（71,663,877 bytes），逐文件SHA一致；未复用历史clonal权重。完整清单与记录在
`results/m3_clonal_setup_20261117_v2/`。训练源码SHA保持
`674f61df33db3e645731c5cc6c3108f71dacbd23863b70f58de2cb3cc1aab98c`；
每个依赖按payload清单绑定，不能将整个运行树笼统称为干净Git检出。

真实输入dry-run核对19任务、seed42 train/valid/test为6061/1110/2145，
模型在MPS加载并完成首批张量构建，停在首次forward之前。首轮因为高水位0.5低于
默认下水位1.4而拒绝初始化；日志保留。显式设置高水位0.5、下水位0.4后dry-run通过，
未写训练输出。保持 `HF_HUB_OFFLINE=1`、`PYTORCH_ENABLE_MPS_FALLBACK=0`；
两台机器当前ESMC-300M缓存9个文件逐项一致，不据此推定过去运行的缓存身份。

新队列显式只跑genome_clonal，设备MPS、seed42/43/44；默认三折范围不变。
其训练/双进程重载/整克隆组主bootstrap与ANI99敏感性均有独立输出与失败保留。
此处记录部署与dry-run完成，尚不代表训练或重载通过。不同设备须在方法和成本比较中
注明；clonal重训仍属于现有数据的内部验证，不构成独立外部队列验证。


随后已用提交14aef22对应的训练/队列/验收/统计源码启动独立MPS队列，
`results/g4_ft03_clonal_queue_20261117`，PID73000。启动前再次核对23文件和当前
300M缓存SHA；argv、环境覆盖与完整payload记录于本机setup目录的
`launch_stdout.json`及远端`preflight/launch.json`。现处seed42首次训练，尚无验收结论。
该启动不等于整个运行树均与该Git提交一致，依赖身份以逐文件payload为准。
