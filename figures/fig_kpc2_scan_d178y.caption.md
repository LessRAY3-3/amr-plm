# 图注草稿：fig_kpc2_scan_d178y.png

**图 X. D178Y（sequential 编号；Ambler D179Y）在 KPC-2 全扫描 dllr 分布中的位置。**
左：ESMC-6B masked-marginal ΔLLR 分布（n=5,567）；右：ProSST-2048 结构 token
ΔLLR 分布（同一批 5,567 个单突变，两图横轴刻度不同、独立分面）。黑色竖线为
D178Y：ESMC-6B dllr=−11.031（排名 4,840/5,567，偏低侧）；ProSST-2048
dllr=−0.767（排名 5,215/5,567，偏低侧）。两个原理迥异的打分器（序列
masked-marginal vs 结构 token 语言模型）均不认为单个 D178Y 提升蛋白适应度，
方向上与"D179Y 型等位需在临床背景（如 KPC-31 的 D178Y+H272Y 双突）中解读、
不能按单突变有益'预测'"的案例口径相容；也与 Boltz-2 结构侧"方向相容、
特异性不足"（KPC-3 仅 H272Y 对照即同向移动）互相印证。

数据：`results/g3b_kpc2/esmc-6b__kpc2_full_scan.csv`、
`results/g3b_kpc2/prosst-2048__kpc2_full_scan.csv`；排名为 dllr 降序
（1=最高）。D178Y 在四个打分器中的 dllr：ESM2-650M −13.156、ESMC-600M
−10.312、ESMC-6B −11.031、ProSST-2048 −0.767。
