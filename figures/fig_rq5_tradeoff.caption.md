# 图注草稿：fig_rq5_tradeoff.png

**图 X. RQ5 trade-off 检验：ft03 多任务序数头预测的"CAZ-AVI 耐药 ∧ 碳青霉烯
敏感"比例 vs 实测表型。** 蓝色柱为 ft03（ESMC-300M fullFT 多任务序数头）
在携带排除等位（Ω-loop 排除规则，s43/s44 口径）基因组中预测为
CAZ-AVI R ∧ meropenem S 的比例：肺炎克雷伯菌 17.7±2.4%（每折
n_carrier=334）；大肠杆菌 0%。斜线空心柱为同人群实测表型：两药齐测的
携带者中真实 R∧S 为 Kp 0/46、Ec 0/19——预测与实测相差约两个数量级。
该头系统性高估"用 CAZ-AVI 换碳青霉烯敏感"这一临床关注的 trade-off 模式，
是微调多任务头不能直接用于临床表型推断的直接证据之一。全库表型侧基率：
4,957 个携带者基因组中 CAZ-AVI R ∧ meropenem S 仅 1 株（0.020%；两药齐测
n=354 中 0.282%）。

数据：`experiments/LOG.md` 2026-10-16 条目（headline 17.7±2.4%）；
本图按 LOG 数值作图。复核备注：由 `results/ft03/s43|s44/joint_summary_random.csv`
复算得 s43=20.36%、s44=15.57%（均值 18.0±2.4%），与 LOG 的 17.7±2.4%
存在约 0.3 个百分点的口径差（std 一致）；正式引用以 LOG/终表口径为准，
作图值已按任务指定的 LOG headline。
