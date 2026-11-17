# ProteinGym 39-assay 来源恢复与汇总复现

本轮范围固定为原尾部清单39个assay，不删除不利assay，不重算模型，不挑选变体。
此前“逐变体原件不足”现已补齐；与官方成绩偏差的原因仍未确定。

## 恢复范围

- M3已有substitutions zip包含全部39项，原始CSV已收回，39/39逐SHA核验。
- M3收回39份normalized与39份6B评分；4070收回39份normalized及650M/600M各39份评分。
- 两机normalized文件39/39逐字节一致；模型评分原有SHA sidecar均核对一致。
- 原始CSV、两机中间文件以独立tar保存在
  `results/remote_harvest_20261117_evening/`，不覆盖旧文件，不新增入Git。

## 实际核查

运行 `experiments/proteingym_tail_recovery_audit.py`，按身份连接原始、normalized与
评分文件；不依赖行顺序。canonical输出为 `results/proteingym_tail_recovery_20261117_v2/`，
初版输出保留作历史记录。

| 检查 | 结果 |
|---|---:|
| fixed tail assay | 39 |
| normalized保留样本在原始表中可找到 | 39/39 |
| 保留样本标签/序列与原始表不符 | 0/0 |
| 两个原模型的评分覆盖normalized全部样本 | 78/78 |
| 评分中非有限值 | 0 |
| 重算Spearman与原本地汇总一致，atol=1e-12 | 78/78 |
| 最大绝对误差 | 1.6653345369377348e-16 |

原始与normalized的行数在39项中均不同。这证明两者的样本范围不同，
但**不证明这一差异造成官方/本地相关性偏差**：还缺对官方实际评分样本、
对应模型版本和评测规则的同范围比较。bf16、预处理或其他机制均不能据此定因。
6B评分虽已恢复并验SHA，不加入原650M/600M的两模型尾部比较。

复现命令（仓库根目录）：

```bash
.venv/bin/python experiments/proteingym_tail_recovery_audit.py \
  --harvest results/remote_harvest_20261117_evening \
  --tail results/m4_ordered_review_20261109/proteingym/tail_union.csv \
  --summary results/zero_shot_full_pgym/summary_full_v2.csv \
  --out results/proteingym_tail_recovery_fresh
```

脚本要求新输出目录；receipt保留输入与源码SHA。四项合成测试覆盖成功读取、
错误内容摘要、错误历史sidecar、重复archive成员；两个环境均4 passed。
