# AMR-pLM 项目约定（AGENTS.md）

> 2026-11-09 审核更正：下述 2026-10 月历史验收叙述不代表当前重新认证。
> 精确重复与日期歧义另见 `docs/exact_sequence_repair_results_2026-11-09.md`
> 和 `docs/date_repair_protocol_2026-11-09.md`；G4 受影响权重尚未去重/纠错重训。
> 单一测试组不能估计组间 bootstrap 区间：grouped-time 39 个拟合格中 6 格
> CI 不可估计，剩余 33 格与 genome-id 区间比较有 8 格判定变化，替代旧 11 格。
> 修正后正/负/不确定/不可估计分别为 logreg 1/3/7/2、rf 1/2/8/2、xgb 1/0/10/2。
> 详见 `docs/single_group_ci_erratum_2026-11-09.md`；历史行保留供追溯。

蛋白语言模型 × 抗生素耐药（β-内酰胺酶）计算研究。工程约定对齐
`qsar-activity-prediction` 仓库；方案定稿见 `docs/proposal.md`，
核查记录见 `docs/literature_audit.md`。

## 目录用途

| 目录 | 用途 | 入库 |
|---|---|---|
| `scripts/` | 数据获取、清洗、聚类、训练与评测脚本（阶段 2+） | 是 |
| `experiments/` | `LOG.md` 实验日志（newest first）+ 可复现实验脚本 | 是 |
| `docs/` | proposal / literature_audit / methodology / interview | 是 |
| `data/raw/` | 原始数据，脚本可重建 | 否（sha256sums.txt 与 .gitkeep force-add） |
| `data/processed/` | 清洗后小文件、标签协调结果 | 是（大数组 npz 否） |
| `figures/` | 图（README 引用的进库） | 是 |
| `licenses/` | 下载权重仓库的许可快照（`<owner>-<repo>.LICENSE`，G0' 依据） | 是 |
| `notebooks/` | 探索性 notebook | 是 |
| `tests/` | pytest（testpaths=tests，slow marker 已注册） | 是 |
| `models/` `logs/` `results/` `release/` | 权重、长任务日志、结果、Release 大文件 | 否 |
| `.github/workflows/` | CI：push/PR → ruff check + `pytest -m "not slow"`（仅 docs/`*.md` 变更不触发；同 ref 新推送取消在跑任务，pip 缓存） | 是 |

## 数据工程规范（沿用 QSAR 标准）

1. **去重与聚类**：MMseqs2 linclust——95% 一致性去近重复（训练用），
   40% 一致性建簇（切分用）；参数入数据卡。
2. **Ambler 编号统一**：以 BLDB 比对为准，所有变异映射到标准编号。
3. **标签协调**：MIC → S/I/R 按 CLSI/EUCAST 折点；记录折点版本与
   冲突处理规则；基因组级 AST → 变异级标签的展开规则入卡。
4. **溯源与版本化**：每行数据的来源 URL、下载日期、版本写入
   `data/README.md` 数据卡；raw 文件 sha256 入 `raw/sha256sums.txt`；
   版本更新新增条目不覆盖。
5. **嵌入缓存契约**：npz 存序列 id + 层均值池化 + sha256；换模型/换层
   即换文件名，下游只读缓存。
6. **执行红线**：D179Y 等 Ω-loop 变异全程剔除出训练（见 proposal §2）。
7. **ProSST 打分约束**：ProSST 打分必须显式 tie LM head（decoder ←
   word embeddings），并把头权重 sha256 写入 provenance；未 tie 即
   fail-closed 拒打分（勘误 `prosst_untied_head_2026-11-02`）。

## 统计规矩

- 主结果一律 **3-seed mean ± std**；效应量 Δ + **paired bootstrap
  （B=10,000）95% CI**。
- **frozen splits** 复现校验失败即 abort，不许静默继续。
- 每个主实验跑全套四切分（random / **genome_clonal（MLST ST-clone）** /
  family 家族外推 / time ≤2017|2018–2023）。**as-executed 偏差（2026-10-26）**：
  G4 五档原只跑 random（+ ft03 genome_clonal 救援）；**family 已于
  2026-10-27 收齐（39 格 TOST 0/8/2/6/23，两格 superior）、time 已于
  2026-10-31 收齐（39 格 TOST 6/1/0/21/11，0 superior/6 equiv/1 inferior）**
  ——**已验收（2026-10-31）：四切分 as-executed 收口（random 0/39、
  genome_clonal 救援 0/19、family 0/8/2/6/23、time 6/1/0/21/11）**（预注册
  10-seed+TOST±0.02 vs as-executed 3-seed+TOST±0.01 差异照旧标注）；
  补跑方案 `docs/rerun_plan_2026-10-26.md`；**95% 近重复去重已于
  2026-10-28/30 补做并收口**（等位正式
  random 敏感性 = `dedup95_balanced`；**全基因组最终口径 =
  `genome_ani99_grouped` ANI99 grouped bootstrap 零损失**，219 Mash 簇、
  train/test 51017/12670/0 不变；**time 折同口径已跑**（57919/2745/3023
  不变；39 OK 格 logreg 1正/5负/7不确定、rf 2/2/9、xgb 2/1/10，对原
  genome_id bootstrap **11 格显著性翻转**）；purge 仅诊断；不改
  audit_v3/原四折/原门判）
  ——原 random 0/17 等指标在 balanced/ANI99 grouped 口径下不完全稳健，
  但 ANI99 grouped 也不支持"pLM 全面胜出"，引用需带敏感性注记。详见
  `experiments/LOG.md` 2026-10-26 总勘误条与 2026-10-28/30 dedup95 条。
- ruff line-length 100（select: E4,E7,E9,F）+ pytest slow marker +
  CI 从第 1 天生效；决策门（G0'–G5）结论必落 `experiments/LOG.md`。
  **G 门语义备忘**：G3 拆 G3a（TEM-1 per-assay Spearman vs ESM2 参考 − 0.02）
  与 G3b（KPC-2 有益集 AUROC vs one-hot **与 WT-LR** 基线、ΔCI_lo>0）——
  G3b 的 WT-LR 与位点分组 ΔCI 已于 2026-10-31 as-executed 补跑
  （`zs_02b_wtlr_delta_ci.py`，rerun_plan §4 建议口径、未逐行确认）：
  6B 对三基线 **ΔCI_lo 全部 ≤ 0**，**G3b 仍不得称完整预注册 PASS**。
- 阴性结果如实报告，不改口径、不挑 seed。

## results/ 入库例外（force-track）

`results/` 默认不入库（大产物 gitignored）；例外两类，均须在 `data/raw/
sha256sums.txt` 或数据卡留痕：① **frozen splits 四件套**
（`data/processed/splits/` npz+csv+json，~14MB 白名单，contract 带校验和）；
② 个别 force-add 小产物（如 `results/structures_kpc_panel/summary.csv`）。
其余 results 产物由脚本再生 + sha256 sidecar，不入 git。

## 测试覆盖实况（勿虚称）

- **CI（GitHub Actions）只跑一层**：ruff + `pytest -m "not slow"`，钉版轻依赖
  含 **biopython==1.88 + requests==2.34.2**（`test_08` 6 条**真跑**，不再 skip）；
  CI 无 torch。
- **本地 pre-push 两层**：`.venv-ci`（CI 一致性）+ `.venv`（全量；**torch
  2.14.1 已装**，torch 测试真跑）。ProSST smoke 在 `.venv` 主套件**显式 skip**
  （biotite 与 NumPy2 ABI 冲突），属已知限制、不隐瞒。
- **第三层 `.venv-prosst`（numpy 1.26.4 专用环境）**：同一 ProSST smoke
  **真实 1 passed**——三层各管一段（CI 轻依赖 / 本地全量 / ProSST 专用），
  任何单层不得代表全部覆盖；未跑的脚本清单见 `docs/known_issues.md`。

## LOG.md 维护约定

- Newest first；每条含：日期、问题（RQ/决策门）、方法、headline 数字
  （3-seed mean±std + bootstrap CI，没有写 N/A）、commit 短 hash、
  产出机器署名。
- 跨机并行实验分别署名；每个决策门无论过否都写一条。

## 三机分工

| 机器 | 角色 |
|---|---|
| **m4air**（M4 Air 本机） | 编排中枢：SSH 调度、写作、notebook、文档、演示、本仓库 git 操作 |
| **m3max**（64G 统一内存） | **CPU 重活默认归本机**（单核性能与内存带宽全 fleet 最强）：AMRFinder 类大规模 calling、MMseqs2 聚类、ESMC-6B 量化、fullFT-600M、Boltz-2/ESM3/ProSST、SAE、数据工程、嵌入分片、渲染 |
| **win4070**（Ubuntu 24.04.5 + RTX 4070 8G） | GPU 串行队列：LoRA-600M、fullFT-300M、嵌入提取、零样本校准、KPC 案例评测——**单卡串行，不并行多任务**；贴顶任务移交 m3max。CPU 重活仅在 m3max 被占/不可用时临时承担（如 2026-10-10 的 AMRFinder calling） |

- 长任务 `nohup` + 日志落 `logs/`；跨机种子级并行（如 4070 跑 seed 1/2、
  m3max 跑 seed 3）。
- 调度红线：G2 出来前不启动微调；G3 只改报告不改流水线；
  每阶段与每个决策门暂停并向用户汇报后再进下一步。

## 测试与 CI 契约（血的教训，2026-10-15 三次 CI 挂后立规）

1. **CI 环境 ≠ 开发环境**：CI 只装轻量钉版依赖（`.github/workflows/ci.yml`：
   ruff/pytest + numpy/pandas/scipy/scikit-learn/biopython 钉版，**无 torch**）。
   本地 `.venv` 全绿**不代表** CI 绿。
2. **CI 模拟是推送前强制步骤**：仓库根有 `.venv-ci`（Homebrew python3.12 构建；
   ruff+pytest+**与 CI 同钉版本**的轻量子集 numpy==2.5.3/pandas==3.0.6/scipy==1.18.1/
   scikit-learn==1.9.1，**不含 torch**——注意系统 python3 是 3.9，重建时必须用
   `/opt/homebrew/bin/python3.12 -m venv`）。
   任何 `git push` 前必须跑（m4air 的 git pre-push 钩子已自动双层拦截）：
   ```bash
   .venv-ci/bin/ruff check scripts experiments tests
   .venv-ci/bin/pytest -q -m "not slow"      # 第 1 层：CI 一致性（重依赖全跳）
   .venv/bin/pytest -q -m "not slow"         # 第 2 层：全量套件真实覆盖
   ```
   两层都绿才允许推送；win4070/m3 推送前手动跑同样命令。
3. **测试文件**：禁止裸顶层 `import numpy/pandas/sklearn/torch/...`；
   一律 `pytest.importorskip("pandas")` 模式（模块级，赋值用法）。
   `tests/test_ci_hygiene.py` 用 AST 扫描违规，CI 里直接红。
4. **脚本文件**：测试用 importlib 加载脚本，脚本的顶层 import 会变成测试期
   依赖——若该脚本的测试需要在**无某重依赖**环境下运行（如纯逻辑测试），
   脚本对该依赖必须**懒加载**（范例：`scripts/zs_01_masked_marginal.py` 的
   `_load_torch()` / `_lazy_no_grad` / `TYPE_CHECKING` 三件套）。
   只做 CLI、测试侧 importorskip 兜底的脚本（如 14/17/19 的 pandas）可顶层导入。
5. **新增测试的默认模板**：先写 `pytest.importorskip`，再 import；fixture 与
   纯逻辑测试必须在 `.venv-ci` 下也能跑过（这是"纯逻辑"的定义）。
6. **仓库相对产物的加载必须 skip-guard**（2026-10-16 教训）：测试/脚本函数若按
   默认相对路径加载 gitignored 产物（splits npz、results npz、embeddings 等），
   在全新检出的 CI 上必然 FileNotFoundError 而本地永远绿。规则：测试内加载前
   `if not path.exists(): pytest.skip("artifact not in git; regenerate via <script>")`；
   小体积可重建产物（如 splits npz，~14MB，contract 带校验和）**优先直接入库**。
7. **推送纪律**：任何机器 push 前跑本地双层门（m4 有 pre-push 钩子；m3/win4070
   手动跑 ruff+pytest）；push 后 CI 是唯一远端 truth——CI 红 = 立即修，不积压。
   无人值守长队列用 done-marker 断点续传（ft_queue*.sh / ft_worker2.sh），
   m3 配 m3_autopilot.sh（FAIL 留证不自动重跑 + ALL DONE 自动终收推送）；
   教训：触发器/看守的退出条件必须可验证（进程消失+产物存在），不猜文件名；
   多 seed 单进程"结束才落盘"的脚本不可跨机种子拆分（用检查点评估或逐 seed 单进程）。
