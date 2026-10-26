# 图注草稿：fig_rq5_tradeoff.png

**图 X. RQ5 trade-off 检验：ft03 多任务序数头预测的"CAZ-AVI 耐药 ∧ 碳青霉烯
敏感"比例 vs 实测表型。** 蓝色柱为 ft03（ESMC-300M fullFT 多任务序数头）
在携带排除等位（Ω-loop 排除规则，s42-filtered/s43/s44 三 seed 口径）基因组中
预测为 CAZ-AVI R ∧ meropenem S 的比例：肺炎克雷伯菌 18.16±2.42%（3-seed
mean±std（ddof=1），每折 n_carrier=334）；大肠杆菌 0%。斜线空心柱为同人群
实测表型：两药齐测的携带者中真实 R∧S 为 Kp 0/46、Ec 0/19——预测与实测相差
约两个数量级。该头系统性高估"用 CAZ-AVI 换碳青霉烯敏感"这一临床关注的
trade-off 模式，是微调多任务头不能直接用于临床表型推断的直接证据之一。全库
表型侧基率：4,957 个携带者基因组中 CAZ-AVI R ∧ meropenem S 仅 1 株
（0.020%；两药齐测 n=354 中 0.282%）。

数据与复现：主口径数值全部来自 `results/ft03/rq5_3seed/rq5_3seed_summary.csv`
（由 `scripts/rv02b_rq5_3seed.py` 按 `row.species == genome_species[genome_id]`
过滤 `results/ft03/s{42,43,44}/joint_cazavi_meropenem_random.csv` 重汇总生成，
provenance 见 `results/ft03/rq5_3seed/provenance_rq5_3seed.json`）。作图命令：
`.venv/bin/python scripts/rv02c_rq5_tradeoff_figure.py`（读该 CSV 计算三 seed
Kp 比例 mean±std(ddof=1)、Ec 比例与实测计数后原子重生成本图）。历史备注：
早期草稿曾用 LOG headline 17.7±2.4% 与双 seed（s43/s44）17.96±3.4%，现统一为
上述 3-seed 口径。
