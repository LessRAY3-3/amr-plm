# Tier1 图示判据与非劣效措辞勘误

本轮只审查已有tier1统计图的表达，没有重训、重抽bootstrap或改变统计分类。
原统计批次为9个任务、27个模型比较；在两种重采样口径下展示54行，不能写成54个独立比较。

## 修正内容

1. **四分类的 uncertain 不编码单独的非劣效判定。** 原图注写“never evidence of equivalence or non-inferiority”，范围过宽。四分类先检查等价、再检查劣超界限/优超界限；一行可以未满足这三类，同时拒绝单独的下界零假设。原表确有1行如此：`p_noninf_lower=0.00920934`、`p_equivalence=0.17749700`、`p_superior=0.82250300`。这行属于ANI99口径且有`se_ratio_collapse`标志，**不采用为可靠非劣效证据**；它只证明不能从四分类标签直接推断单侧检验的值。
2. **颜色与误差线使用不同判据。** 标记类别来自以bootstrap标准误构造的正态近似单侧检验（α=0.05），误差线则是95% percentile bootstrap区间。两者不能互换；不能只看误差线相对±0.01的位置重建颜色。新图注将两种方法分开写明，原类别和区间数值均未改。
3. **7个退化标志计的是比较行，不是7个独立重采样单位。** 同一任务的三个基线比较可以共享组结构。新版标题写“7 flagged comparisons”，仍保留其中4行非uncertain及灰色标记；组数与有效重抽样数在各行另报。

![已审阅的tier1统计图](../figures/g4_tier1_formal_statistics_reviewed_20261118.png)

图仍为探索性展示：研究界限±0.01、无多重比较校正；退化重采样下数值p值不能作可靠精度。
两口径计数保持原样：genome_id为0等价/13劣/0优/14不确定，ANI99为2/2/1/22。

## 来源与核验

- 原回执SHA：`5714192e3c0dd5b9a69c3315951494e0e99a9cf610bcb11b0dd714f89c001193`。
  它绑定的11个发布文件逐SHA一致，原表和回执未改写。
- 原图SHA：`90ceeba19dad34b358b43e1532aa0e20bdb1dc1ebf0266a061f24e7526ec08da`，旧文件保留。
- 新图另存为`figures/g4_tier1_formal_statistics_reviewed_20261118.png`，避免覆盖旧版本。
- 相对审阅前的绘图脚本，函数AST只有`render`改变；数据读取、表间对账、分母检查和行布局逻辑均未改。
  默认输出路径改为新版文件。此前未跟踪的绘图入口和现有19项测试在逐文件审阅后纳入本次明确提交范围。
- 两幅图已实际查看；新图54行、图例和四行说明可见，未发现文字重叠。核查回执在
  `results/tier1_figure_review_20261118/receipt.json`，包含输入、新旧源码/图片摘要及异常行。

验证：绘图定向19项通过；完整非slow轻环境1414 passed/21 skipped/7 deselected，
开发环境1433 passed/2 skipped/7 deselected，ruff通过。专用ProSST环境本轮未跑，
测试通过不代表统计假设或临床有效性成立。完整日志在同一核查目录。
上述1414/1433是当时含未提交文件的工作树检查。首次选择性提交遗漏了测试产物清单项，
GitHub run 44128298004 因此失败；`fe2014b`只补该登记，在隔离Git源码副本中
通过轻环境933项、开发环境949项。依赖环境复用本机，未重建；失败与修复日志保留在
`results/ci_source_inventory_repair_20261118/`。该提交的[GitHub CI](https://github.com/LessRAY3-3/amr-plm/actions/runs/44131549120)
已通过：933 passed/22 skipped/1 deselected/9 warnings。

这次修正不能替代统计方法全部假设的审查、其它档位验证或全项目发布。此前的
[提交边界快照](workspace_submission_review_2026-11-18.md)保持历史身份；这里只审核并采用其中两份绘图相关源码/测试，未整体签收其它文件。
