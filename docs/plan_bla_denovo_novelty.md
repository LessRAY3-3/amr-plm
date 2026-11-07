# 重活任务书：bla 家族位点级新颖性——assembly 重比对自 call 变异（跳出 catalog 限制）

> 状态：**待点火**（等用户确认晚上派 m3 或 4070）。规划日期 2026-11-06。
> 规划人：主 agent（本任务书是自包含简报，任何子 agent 拿到即可开工）。

## 1. 动机（为什么值得做）

② gyrA 位点级新颖性死于结构性限制：AMRFinder POINTX **只报 catalog 内已知突变**，参考半必含 83/87 位点 → novel-site 在 holdout 恒为 0（FAIL_NULL_DEGENERATE）。同一限制也盖在 bla 家族头上：`data/processed/amrfinder_variants.csv` 的 bla 变异全是 catalog 等位，"训练未见过的 bla 位点上的突变"（novel-site）在现有管线上**根本不可观测**。D/F 系列刚确立"TEM 剂量律干净（within 主导）、CTX-M/SHV 被构成污染"，但那是**catalog 限定视角**下的结论——真正序列级的位点新颖性轴从未测过。

若做成：救援定律的"新颖性开空间"一侧得到序列级证据（不再依赖 catalog 记忆），且与 D/F 的 catalog 视角形成"同一问题、两种观测层"的对照。

## 2. 数据与工具链（全部已核实存在）

- **assembly**：BV-BRC Data API `genome_sequence/`（公开无鉴权，逐 contig md5 校验），22,866 基因组（Ec 12,912 / Kp 9,954），下载脚本 `scripts/04_download_assemblies.py`（含断点续传惯例）。**不需要重新下载**——当时 win4070 上调用过 assemblies（AMRFinder calling 溯源 2026-10-10 产出机器 win4070），先探 `ssh win4070 'ls ~/amr-plm/data/raw/assemblies* 或找 amrfinder 管线目录'`；4070 断连则查 m3；都没有才重新下（m3 跑，~几十 GB，707G 空闲够）。
- **参考等位**：`data/raw/bldb_cache/`（BLDB 比对基准，Ambler 编号映射源）+ `data/raw/clinical/kpc_alleles_proteins.fasta`。
- **标签**：`data/processed/audit_v3/labels_genome_drug.csv`（genome×drug 单元，全项目标准标签面）。
- **先例脚本**：`scripts/05_amrfinder_call.py`（当时的 calling 流程，看它怎么组织 assembly→输出的契约）。

## 3. 设计（预注册纪律，仿 ② 的 prereg 流程）

1. **冻结计划再揭盲**：预注册文档写假设、特征、切分、判定门，sha 留痕（仿 `results/gyra_site_novelty/prereg_gyra_site_novelty.md` 的格式与流程）
2. **calling 流程**（这是重活主体，m3 跑）：
   - 每基因组提取 bla 家族 CDS：blastn/或 miniprot 把家族参考等位（TEM/SHV/CTX-M/KPC 各家族代表）对 assembly contig，取最佳 hit 区域，提取 CDS
   - 多等位基因组（同时带 SHV+CTX-M 等）按家族分别处理
   - call 变异：CDS 对家族 consensus（或对每基因组取最常见等位做 within-genome 参考）做成对比对，产出 genome×site×substitution 矩阵——**位点坐标用 Ambler 编号统一**（沿用项目 G 红线，以 BLDB 比对为准）
   - 规模预估：22,866 基因组 × ~4 家族 × CDS ~900bp，blast 批处理在 m3 数小时-半天；建议分片 checkpoint（每 500 基因组一片，done-marker 断点续传，沿用 ft_queue 惯例）
3. **新颖性轴**：train 半的 site 集合已知，holdout 半上 novel-site（train 未见位点）计数/存在性 vs seen-site 新替换——与 ② 同款三对照（C−A/B−A/D−A）+ 剂量形式
4. **判定门**：ΔAUROC CI 下界>0 才 SIGNAL；fail-closed；3-seed ± std（模型面）；per-genome 回归用 paired bootstrap B=10,000
5. **风险预期（如实写进预注册）**：bla 家族 catalog 覆盖远比 gyrA 密，novel-site 可能照样稀少——若 census 阶段发现 novel-site < 20 个持有基因组，整臂预期 FAIL_NULL_DEGENERATE，照实报（② 的先例：阴性也干净收口）

## 4. 机器分工

- **m3**（首选，可达、707G 空）：calling 主体（blast/比对 CPU 重活，m3 最强）
- **win4070**（可选，单卡串行惯例）：如果需要嵌入打分（novel-site 变异的 zs mask-marginal 或嵌入预测），模型面跑 4070；若断连则 m3 CPU 顶
- **m4**：预注册文档、分析脚本、产物、测试、LOG——轻活归本地

## 5. 交付契约（与全项目一致）

- 产物 `results/bla_site_novelty_de_novo/`（census → 预注册 → 确认跑三段式）+ sidecar 全列
- 代码 `experiments/bla_site_novelty_denovo_*.py` + `scripts/42_bla_denovo_calling.py`（calling 主体）
- 测试 subprocess 模式 + RULE6 登记（若读 results/ 产物）
- 两层 pytest + ruff 绿；LOG.md 条目例外授权
- 红线全套：不 commit/push、fail-closed、既有产物零覆盖、大文件不入库、禁「pLM 全面胜出」「所有切分都基线更强」

## 6. 预计时长

- calling 主体（m3，分片）：半天-1 天
- census + 预注册 + 确认跑：半天
- 合计约 1-1.5 天（夜间跑 calling，白天收分析）

## 7. 点火前检查清单

- [ ] 探 4070 是否可达；assembly 在不在 4070/m3 盘上（没有则 m3 重下，先跑 `04_download_assemblies.py` 的 dry-run 看量）
- [ ] G1/G2 是否已收（G1 若判定"CTX-M underpowered"，本任务的优先级上调——序列级轴是绕过功效问题的另一条路）
- [ ] 用户拍板：做不做、放哪台机器
