# 已知问题与口径备忘（2026-10-26 终审后）

> 两轮四域只读终审（6 个审查代理）+ 五批修复（A–F）后的剩余清单。
> **高危与中危已全部修复**；本文件只剩"刻意的口径决定"与一条平局排序小事。
> 修复范围：分诊 LOO 基线、eval_ckpt 死分支、autopilot 幂等、worker2 假
> marker、pairing 口径、FIG5B min-round、缓存 quantizer/PDB sha、CI 钉版、
> 队列 flock、数据工程 10 项、测试强化 12 条新增（284 全绿）。

## 刻意的口径决定（非缺陷）

1. **Ω-loop 排除窗口 = sequential 163–182**（KPC +1 锚定口径的保守超集）：
   多剔不少剔、红线本体（D179Y）恒在窗内；跨家族偏移（TEM +2）使非 KPC
   家族窗内等位可能落在 Ambler Ω-loop 之外——已在 `docs/methodology.md`
   实现口径节声明。
2. **AUPRC 无正类时返回 NaN**（`16_kmer_baseline.py`，docstring 声明）；
   sklearn 返回 0.0——对表时注意。
3. **Boltz `affinity_median` 列**实为单次预测值（单 invocation 单值），
   非多样本中位数；结果已发布不改 schema，列语义以 LOG 对应条目为准。
4. **ESM3 `joint_dllr` 为双前向口径**（mut 背景 + WT 背景），与 zs_01
   单前向 masked-marginal 不可直接比（provenance 已注明）。
5. **time 机制脚本的 MWU 用 method="auto"**（ties 校正）：regenerate 后
   两个 p 值比历史 LOG 引用的 exact 版更显著（0.018→<0.001 等），方向
   一致、统计上更正确；LOG 历史条目保留原值作为时点记录。
6. **pairing 估计自 2026-10-26 起为 confirmed_laboratory 口径**（旧口径
   含预测行、上界虚高 5-10%）；历史门判（G1.5 GO）不受影响，记录于
   `data/README.md`。

## 遗留小事（可不动）

- `experiments/time_mechanism_oov.py` §4 "R 等位 top" 第 6 位在
  `('OXA-181',10)`/`('SFO-1',10)` 间随 set 哈希序翻转——纯展示顺序，
  加一个排序键即可，无科学影响。
- `12` 号全量 main() 需在装有 amrfinder+DB 的机器复跑一次交叉验证
  （报告段已等价重生成）。

## 测试覆盖备注

无测试的关键脚本剩余：03/04/05/09（数据获取，逻辑薄且已过抽查）、
17_v4（重判留痕）、rv0x 图件（目视产物）、embed_02_* 池化族（被
embed_baseline 间接覆盖）。已在 `tests/` 对 11/12/14 补最小单测；
更系统的获取链测试属未来加固。
