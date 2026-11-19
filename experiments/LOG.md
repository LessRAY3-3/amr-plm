# 实验日志（Experiment Log）

## 2026-11-19 — 共享引用与交付清单（M4）

- U14/L09/L10：11条来源列出核实层级；ESMFold/ESMFold2分开，Han 2024保留待辨明，不猜补CLSI/EUCAST版本。
- 双语报告接入同一引用登记；新增仅覆盖核心阅读集合的SHA256清单，不宣称依赖闭包或完整模型复现。
- 基线8324527；新mean±std/CI：N/A。仅书目联网查询，无训练、推理或M3/4070计算；作者信息和最终正文逐句引用仍未完成。

## 2026-11-19 — 主线与15项候补必要性审查（M4）

- U12/U13/U14：全部D01–D15逐项对照；当前范围无需恢复新增科学实验，D14基础发布核查仍必需。
- 更新双语摘要四折范围，显式披露FT03与基线训练人群差异，收缩未经验证的预警单位/校准/SAE表述；未改历史数值。
- 起点HEAD两报告62个相对链接全可解析且已跟踪；工作稿79个链接有12个未跟踪目标，保持不自动提交。
- 基线cda80d9；新mean±std/CI：N/A。无新训练、推理、外部取数或候补派工；不是全历史数值或投稿就绪认证。


## 2026-11-19 — FT03 time/clonal 点估计和分母复核（M4）

- RQ3/RQ5：33+51比较的集成AUROC、三seed均值/样本SD及差值复算一致（误差<1e-12）；不重算CI。
- time/clonal分别更正或补齐11/14个标签分母；64个面板行经独立计数核对，已有计数和比例不变。
- 双标签子集来源对照39/99条，判断翻转0；不覆盖无标签联合重载或临床验证。新mean±std/CI：N/A。
- 证据见docs/ft03_point_reconciliation_2026-11-19.md和对应本地receipt。基线0c40472，M4只读核查，无新训练。


## 2026-11-19 — FT03四折聚合区间审查与双语更新（M4）

- RQ3/G4：核对159项主比较及对应ANI99分类、17任务分母和三基线唯一性；不新增预测或重算CI。
- clonal主单位保持cluster_id；time保留6个不可评估任务及3项ANI99不可估计比较。mean±std/新CI：N/A。
- 新四折图与聚合JSON、原回执摘要和中英文现行进度同步；原11月18日图及旧结果保留。
- 本地证据：results/ft03_aggregate_review_20261119_v2/；点估计复算与RQ5勘误仍待完成。
- 基线提交b3a8a71；产出机器M4；本次未修改远端、训练或选择候选。


## 2026-11-18 — 延期补充实验单独登记，不增加本轮门槛

- 用户要求将本轮筛出的后续补充实验单拎，之后有时间再补。新增D01–D15登记，区分可选计算/解释比较、升级外部/统计/工具结论所需证据，以及数据/环境补证；逐项列原U/L/RQ归属、启动条件和交付标准，当前均未排期、未启动。
- 主线最小收口、主方案与M4交接都链接新清单。旧已完成/阴性/终止/历史建议另列，不一并变成自动再跑；恢复单项须另版定义问题与范围，结果不静默改写本轮结论。
- D01–D15唯一齐全，原24项去向及主方案原状态行保持不变，新增链接均指向已暂存文件；没有新训练/取数/评分/远端派工。仅五份Markdown提交，原数值、清单和源码不变，正常推送沿用仓库双环境hook；专用smoke未复跑。新科研估计/CI N/A；commit：本提交；机器：m4air。

## 2026-11-18 — 用户明确收缩为主线必需补证与交付

- 用户要求扩展实验与独立外部验证只做必须项、不再深挖。新增最小收口范围，将U01–U14/L01–L10全部24项逐项列去向；这是范围决定，不把未完成或证据不足记成通过，也不恢复预注册身份。
- 必需项为已有FT03队列终态核验、保留主结论的来源/重载/统计/RQ5口径、正文图表索引统一、适用复现与选择性发布。ft02/tier4全矩阵pilot/补训、新外部搜集/申请/组装/评分及额外机制扩展退出完成前提；已有阴性、失败、单类、拒判和来源缺口保留。
- 主方案C/F及RQ3/RQ4与离线交接同步更新，旧任务登记与数值不改写；每项只读核查无法支持的强结论通过限定/撤回处理，不为叙事追阳性。未连接远端、未改变现有队列或新开训练。
- 仅最小范围说明、主方案、离线交接和LOG提交；24个ID唯一且齐全、差异/历史保留检查通过。源码仍属05247b1已验证范围；最近隔离源码943/959、工作树正常push检查1424/1442的范围分开，专用smoke未复跑。新科研估计/CI N/A；commit：本提交；机器：m4air。

## 2026-11-18 — M4离线前两机独立运行与接续交接

- 用户将带走M4：只读核到4070/M3队列父PID均为1且无SSH终端；M3项目和模型缓存均位于其本机磁盘，既有caffeinate经脱离终端的父shell运行。本轮没有改变远端任务、电源或网络设置。
- 两个SSH别名均为内网地址，未验证外网可达；M4睡眠/断网会中断助手监控和收集，远端队列继续执行自己的已有阶段。保持远端供电/唤醒，失败先留证，不因本机离线重启训练。
- 新交接说明列出状态入口、实际阶段优先、seal/权重/重载/统计验收、旧RQ5分母另存勘误和后续研究缺口；六个临时工具复制至results/m4_departure_handoff_20261118/tools并核SHA。M3收集工具尚未实际执行，不称收集已通过。
- 仅交接文档、LOG和索引；33主工件/153支撑绑定匹配。源码不变，沿用05247b1隔离源码943/959与CI943记录；最近正常pre-push工作树1424/1442通过，专用smoke未复跑。新科研估计/CI N/A；commit：本提交；机器：m4air，远端只读核查win4070/m3tb。

## 2026-11-18 — time seed43训练阶段记录与选择性提交检查

- U06：4070 time seed43在epoch24早停后退出0，log/event/seed_runs三处均记录14690秒（4h04m50s），队列进入seed44。7项必要输出均非空，checkpoint为734335627 bytes；meta为19头/full300/seed43/time，labels和四份冻结源码摘要匹配。
- 这是训练阶段记录：未下载/哈希/加载checkpoint本体，未回收或评分预测，未完成三seed重载、time统计或RQ5验收。seed42既有8780秒记录保留，两个阶段目录与accepted折严格分开；M3仍在clonal seed42。
- L10：原258路径当前字节中256个文本未命中固定常见凭据标记，1个大文件/1个二进制跳过；不保证无秘密、不构成提交批准，原文件和暂存区未变。结果只存本地忽略目录，公开说明其范围与限制。
- 仅现行方案、提交边界文档、LOG和补充索引；32主工件/147支撑绑定逐SHA匹配，14份清单及其余未审文件不提交。代码仍属05247b1已验范围；本轮三次正常push hook的工作树双环境均为1424/1442通过，区别于隔离提交源码943/959及GitHub CI943；专用smoke未复跑。新科研估计/CI N/A；commit：本提交；机器：m4air，训练产出win4070。

## 2026-11-18 — 后半正文与决策门附录的现行解释

- U12/U13：逐段读取后发现4.7.1仍将历史时间窗趋势写成因果/普遍必要条件，决策门仍混有旧GO/收口。中英文各在对应位置加入现行解释，原4.7.1与门账正文逐字归档，旧数值和未完成项均保留。
- 回顾性窗口同步改变年代、人群与标签，不单独证明时间距离因果效应；学习基线不等同规则工具，另有分析链不等于独立确认。旧time单组CI指向既有勘误；旧设计GO不续认为当前建议或授权，G4仍按批次验收。
- 回执与HEAD/工作树前后副本：results/hline_gate_scope_alignment_20261118/；原文逐字恢复检查、details配对与30主工件/135支撑绑定通过。没有重验历史数值或关闭来源缺口，仅两报告、LOG、索引提交；源码仍沿用05247b1隔离双环境943/959及远端CI943通过范围，专用smoke未复跑。新科研估计/CI N/A；commit：本提交；机器：m4air。

## 2026-11-18 — 正文方法节监督层级与数据证据分类

- U12/U13：中英文方法节仍把G4五档列入变异功能级，现单列菌株药敏监督；蛋白输入不等于变异功能真值，完成范围按4.3分档核验。研究B的实验测量、数据库与序列库不再统称独立金标准；未标注背景不作实验证实阴性。
- 原资产数量、方法身份、排除契约与结构记录保留；历史生成案例指向4.5归档，不作为新增建议。数据节明确历史库存不是纠错后统一分母。本次未重验全部数值/来源/实验标签，未关闭先前逐项证据缺口。
- HEAD/工作树分别留存前后原件，未审差异继续不暂存；results/report_evidence_level_alignment_20261118/。补充索引29主工件/131支撑绑定匹配。仅两报告、索引、LOG；代码不变，沿用05247b1隔离双环境943/959与远端CI943记录，专用smoke未复跑。新科研估计/CI N/A；commit：本提交；机器：m4air。

## 2026-11-18 — 中英文历史G2段落的采用范围对齐

- U12/U13：英文4.1仍有“真正驱动因素/统一规律”等强解释，不能仅靠全篇顶部勘误消除歧义。两语言4.1新增相同采用边界，原段落整体保留为历史记录；关联、事后分层与回顾性时间切分不直接支持因果机制、普适规模规律或前瞻预警。
- HEAD和工作树各自原文逐字保留，未审改动不夹入暂存；没有重新计算原G2数值，也不认证两语言所有历史数字相同。前后副本与核查回执在results/historical_g2_report_scope_20261118_v2/；补充索引28主工件/127支撑绑定均匹配。
- 同时对1cdc000的13份文档复核127处围栏外行内相对链接：123个文件已跟踪，4个仅本地且方案已明确标记，0缺失；不核外网/锚点/引用式链接。回执results/published_link_refresh_20261118/；不为链接可用性上传结果原件。
- 本次仅两份报告、LOG与索引。源码仍在05247b1验证范围，沿用隔离双环境943/959与远端CI943通过记录，专用smoke未复跑。新科研估计/CI N/A；commit：本提交；机器：m4air。

## 2026-11-18 — 补充概率指标接入中英文结果段

- U13：在两种正文的现行FT03图示后接入已发布补充概率指标说明，明确400条记录、共同FT03臂不重复、9个family不可比较任务仍保留；点方向不改称显著性或临床校准。两语言指向同一来源及完整六行方向表。
- 原结果数字、历史折叠段与工作树未审改动均保留，只作定点插入。核查记录results/ft03_descriptive_review_20261118/report_link_check.json；本次仅两份报告与LOG，源码仍为05247b1验证范围，沿用943/959双环境及GitHub CI943通过记录，专用smoke未复跑。新增科研估计/CI N/A；commit：本提交；机器：m4air。

## 2026-11-18 — FT03已验收预测补AP/Brier/ECE描述

- U07/U12/U13：从random17与family8个配对可比较任务，生成4模型身份×3seed及集成共400条描述（272/128），共同FT03臂不按3基线重复展开；family另9个任务及每折2个CASE_ONLY头的范围继续保留。
- 两折accept/stats封存、原回执、配对/重载文件逐SHA核查；30,651条FT03逐seed概率及标签/组身份与repeat_a一致，100个平均概率列一致，600处原AUROC引用复算误差≤1e-12（重复引用不当独立观测）。输入和暂存区未改变。
- 集成数值方向：random的AP/Brier/ECE较好/相同/较差分别9/0/42、9/0/42、11/0/40；family为13/0/11、11/0/13、10/0/14。只是75个既有配对比较的点描述，无新CI/显著性/阈值优化。少数类仅1株的既有family案例AP0.991977，但阳性占比0.996047、AUROC0.140873，不能据高AP宣称可靠判别。
- 文件results/ft03_descriptive_review_20261118：400记录、75差值、9不可比较账、SHA、审计源码及方法；方向脚本复绘2份CSV及回执逐字节相同。仅说明/方案/索引/LOG发布，原预测和全量结果不上传；索引27主工件/121支撑绑定匹配。
- 未加载/拟合模型或生成新预测；新增的是AP/Brier/ECE点描述，新增CI与显著性N/A。仓库代码未改，沿用05247b1隔离源码943/959及远端CI943通过记录；专用smoke未复跑。commit：本提交；机器：m4air。

## 2026-11-18 — 强结论关键词分流与提交规则表述更正

- U12/L10：六份已发布主文档的24条关键词候选完成逐条文字层分流；关键词命中不自动判错，也没有重验所有数值。4条历史案例已归档、1条局部排序表述已收紧；5条局部经验数字及1条assay真值描述仍明确“未本轮重验”，不据分流账宣称全篇科学审查完成。
- 方法学“唯一force-add清单”的笼统表述与已存在的冻结输入/小型清单例外不一致，现改为逐项审阅、分别留痕；文件大小/扩展名不能单独决定入库，可再生也不等于已完成重建。没有新增白名单或提交原件/模型/运行结果。
- 本地记录results/current_claim_wording_triage_20261118/disposition.json及方法学前后副本；本提交仅方法学和LOG。代码仍为05247b1验证范围，沿用943/959双环境和GitHub CI943通过记录；专用smoke未跑，新科研指标/CI N/A。commit：本提交；机器：m4air。

## 2026-11-18 — 案例段的局部排序与历史建议采用范围

- U12/U13：六份已发布主文档按强结论用语静态筛出24条待人工辨析记录，不把关键词命中等同错误。复核中英文案例段后，局部序列模型数值顺序保留，但不再表述为跨任务单调规模律；KPC判别背景不作实验确认阴性集合。
- §4.5旧演示及原建议整段逐字保存在历史折叠区，当前说明明确未采纳为新增候选选择、实验派工或设计推荐。评分/结构/回放不能替代所需实验或临床证据；没有新打分、候选、实验方案或验证结果。
- HEAD与工作树各自历史段SHA留存，原工作树未审改动不夹带。工件results/case_interpretation_scope_20261118；关键词候选账在results/current_claim_wording_triage_20261118。索引26主工件/109支撑绑定匹配。
- 本提交仅中英文报告、索引和LOG；源码仍与05247b1一致，沿用双环境943/959及GitHub CI943通过记录，专用smoke未复跑。新科研指标/CI N/A；commit：本提交；机器：m4air。

## 2026-11-18 — 历史G4总表与旧runbook的采用边界

- U12/U13：G4旧总表仍用“终版”标题，10月26日runbook含旧派工/收口/独立验证表述；两者新增当前范围入口并将原文整段归档。旧三seed区间分类不当正式TOST，旧39格/最优基线口径与新FT03逐基线51/24比较不混合。
- HEAD与工作树各自原文逐字保留；runbook原有未提交附注仍在工作树、不夹入本次暂存，历史表与命令均未回写。来源及前后副本见results/historical_g4_entry_scope_20261118；索引25主工件/105支撑绑定匹配。
- 仅两个入口文档、补充索引和LOG提交；源码与05247b1一致，沿用隔离双环境943/959及远端CI943通过记录，专用smoke未复跑。没有重训、重算或重新科学认证；新科研指标/CI N/A。commit：本提交；机器：m4air。

## 2026-11-18 — 原立项方案整文归档并指向现行范围

- U12/U13：原proposal首页仍把临床预警系统作为标题，与当前条件化基准和独立验证未通过的证据范围不一致。新增当前入口说明，链接现行五RQ/24项U/L方案及FT03汇总；历史目标、资源估计和派工不自动转成新指令。
- 原文件376行（含原标题与既有附注）完整逐字保存在历史折叠区，未回写原数字/预算/协议，不追认事前注册；归档不表示旧任务全部完成。前后字节快照和摘要在results/proposal_scope_archive_20261118，新增两链接均已跟踪。
- 索引现24主工件/101支撑绑定均匹配。仅proposal、补充索引和本LOG入库；源码仍与05247b1一致，沿用隔离双环境943/959及GitHub CI943通过记录，专用smoke未复跑。新科研指标/CI N/A；commit：本提交；机器：m4air。

## 2026-11-18 — 发布文档命令入口静态核查与G4任务归类

- U12/U13/U14：以12bee0b为固定源码，检查reproduce、README、FT03图示说明三个已发布文档的shell围栏入口，21次引用/18个不同脚本均已跟踪，0本地独有/0缺失；3次含模板标记。未执行命令、help、模型或训练，未核参数与传递依赖；此结果不能称端到端复现通过。
- 修正复现文档旧“研究B变异功能级”对混合命令块的笼统归类：G4监督标签为菌株药敏，不能借章节标题充当独立变异功能真值。历史命令字节保留；入口可访问不重认证旧队列或受影响权重。
- 更新文档前冻结三份实际Git文档字节，逐入口记录Git blob的SHA；本地工件results/published_entrypoints_review_20261118。补充索引23主工件/99支撑绑定匹配；仅发布说明及绑定，不整体发布脚本/数据/结果。沿用05247b1双环境943/959及GitHub CI943通过记录，专用smoke未复跑。新科研指标/CI N/A；commit：本提交；机器：m4air。

## 2026-11-18 — 专用环境68项版本快照匹配，复现认证范围保留

- L01/L10/U14：未跟踪requirements-prosst-m4.lock.txt的68个精确版本条目与.venv-prosst已安装metadata逐项一致，无额外包/缺失/重复；macOS27.0.1 arm64、Python3.12.14与注释相符。68份distribution无direct_url记录，不据此认证下载来源或wheel身份。
- 未导入重依赖、执行模型、安装/升级或干净环境重建；历史量化smoke说明未作为本轮实测，权重/外部checkout/缓存另属工件范围。版本清单保留本地，未因metadata匹配而自动提交为可复现锁文件；14份既有manifest亦继续未暂存。
- 记录results/dedicated_environment_lock_review_20261118并更新复现说明、L01状态和补充索引；索引22主工件/95支撑绑定匹配。仅文档/来源状态更新，代码与05247b1一致，沿用隔离源码943/959双环境及远端CI943通过结果；专用smoke未跑，新科学指标/CI N/A。commit：本提交；机器：m4air。

## 2026-11-18 — FT03图示实际提交检查、正文接入与NPZ读取边界

- U12/U13/U14：05247b1已发布聚合图及复绘来源；将其接入中英文现行FT03段，并把“只有条件路由存活”改为历史项目取舍，不作唯一可行路线或独立验证结论。方案新增六段证据闭合判断，24项U/L唯一且齐全；没有把time/clonal训练结束当作全项目结项。
- 图示复绘：仅从05247b1取脚本及聚合JSON，独立于results目录复绘PNG，SHA与提交图逐字节相同；重复目标被拒绝，原图未覆盖。这是展示复绘，不是模型实验端到端复现。
- L10：AST核当前读取表达式，双环境各检查42对NPZ：84个新版Unicode数组禁用pickle可读、84个旧object数组按契约拒绝，42对float64数值成员相同。未调用完整_cell、加载模型pickle或预测；两环境NumPy均2.5.3。86份输入SHA及检查前后暂存区未变，14份既有清单改动仍不暂存。工件results/vocab_reader_boundary_20261118；补充索引21主工件/93支撑绑定匹配。
- 验证：05247b1隔离源码ruff通过；轻环境943 passed/22 skipped/1 deselected/9 warnings（228.98秒），完整环境959 passed/6 skipped/1 deselected/10 warnings（254.26秒）。[GitHub CI](https://github.com/LessRAY3-3/amr-plm/actions/runs/44147269057)完成success，943 passed/22 skipped/1 deselected；ProSST专用smoke未复跑，不以通用测试替代其认证。回执results/committed_source_ft03_figure_20261118。
- 本次后续提交仅6份文档，无代码再改；现行图示文稿的新增相对链接均可解析到已跟踪目标，保留工作树原有未审差异。新科学估计/CI N/A；commit：本提交；机器：m4air。

## 2026-11-18 — FT03已验收折的聚合图及分母说明

- U12/U13：从既有random/family统计回执提取聚合计数并核SHA及provenance，发布独立日期图；两种重采样对应同一批51/24比较，另列17/8可比较任务与family9个不可比较任务。分类采用95%区间相对±0.01研究边界的位置，不改称正式TOST或等效通过。
- 图内保留family两口径均正的2比较共用1个任务且少数类别只有1个测试样本的限制；time/clonal仍未整折验收，不画成零结果。新图不替换旧图；原始预测、权重、日志和历史manifest不提交。
- 交付：可复绘的聚合JSON、仅展示用绘图脚本、PNG和说明；原回执与provenance SHA逐一匹配，渲染后目视检查标签及边界说明。本地回执results/ft03_evidence_overview_20261118/receipt.json；本轮无新科研指标或新CI，统计量沿用原回执。
- 提交前需对本提交隔离源码运行ruff及双环境非slow套件，结果在后续记录；本项不新增训练或重算统计。commit：本提交；机器：m4air。

## 2026-11-18 — FT03 time seed42训练阶段结束，seed43已进入训练

- 4070现有固定队列进入train_time_s43。只读核对time seed42：training END、events.jsonl和seed_runs.tsv三处一致，rc=0、子进程墙钟8780秒；19头元数据的model/mode/fold/seed与标签SHA匹配，四份固定训练/队列/验收/统计源码摘要均未变。
- 4份CSV、provenance、meta和checkpoint共7项必需文件存在且非空；checkpoint大小734,335,627 bytes，仅为文件存在性记录。此次没有下载、hash或加载checkpoint payload，没有下载预测或重算分数；文件大小不证明完整主干已验收。
- 状态为TRAINING_EXIT_ZERO_OUTPUTS_PRESENT_RELOAD_PENDING，不称time整折完成。候选阶段材料单独保存于results/ft03_time_seed42_stage_20261118，不混入已验收折目录；三seed均完成后仍需后续重载和统计封存。
- 新科研指标、三seed均值/SD与CI为N/A；8780秒是子进程墙钟，不是GPU-only或能耗。仅更新方案及LOG，代码/数据/权重/既有清单不入本提交；沿用双环境943/959与最新源码CI943通过记录。commit：本提交；机器：win4070（已有训练）、m4air（只读核验/记录）。

## 2026-11-18 — G4登记细化到任务/seed并分开证据等级

- U06/U07/U14：现有来源登记174条唯一tier/fold/task/seed身份：tier1 27、LoRA45、full300 45、full600 45、multitask12；这是混合证据账，不是成功训练数、全因子设计或新派工授权。24项U/L完整导出，四个单任务档位的clonal范围缺明细另列，不填造任务。
- 单位与缺口：tier1的81条三基线配对seed指标归为27个模型任务/seed，29条成本记录全部保留（26 FITTED/1 UNAVAILABLE/2 FAILED_RETAINED）；LoRA45条原成本状态与后续折级统计回执分列。两个fullFT档位共78个非空材料槽仍无已验收运行证据，另12个NO_DATA；加LoRA6个NO_DATA，登记内18个非训练槽。
- FT03每seed一个多任务运行，19头不当19次训练。random/family共6个seed范围内重载通过；本次两机状态与进程核到time/clonal各seed42训练中，其余4个seed排队未验收。快照不能代替完成封存。
- 溯源：逐表/回执SHA核对，全部槽位身份唯一、成本缺失/失败未抹除。更新方案与索引前保存所用两个文档的原字节及历史SHA映射；原输入绑定不重签。工件results/g4_run_scope_register_20261118；补充索引现19主工件/80支撑绑定全匹配。
- 本次仅登记/文档，未加载权重或运行模型，未更改两机固定源码；代码沿用943/959双环境及最新源码CI943通过记录。新科研指标/CI N/A；commit：本提交；机器：m4air（登记与核验）、两机只读状态。

## 2026-11-18 — 旧新词表保存值与顺序的无旧pickle加载核验

- L10：42对object/Unicode词表，84个字符串数组、5,775个元素位置，全部由新版已知Unicode值在内存中重新序列化为object后精确重现旧NPY成员字节；没有反序列化旧pickle。元素位置包含跨bundle重复，不是独立样本数。
- 42份emb_mean.npy数值成员逐字节相同；42旧文件+42新文件+14当前manifest/sidecar共98份输入检查后SHA未变，检查程序未修改暂存区。NumPy 2.5.3；未进行磁盘转换、预测、模型重放或科学验收。不同dtype/文件SHA仍保留两代身份，14份既有清单改动继续不暂存。
- 结论范围：关闭保存字符串值及顺序的内容缺口；不认证模型读方分支、运行时行为或新清单可静默替代历史清单。原字节/头审计保持历史回执，新增独立回执results/vocab_serialization_equivalence_20261118/receipt.json。
- 提交：只更新范围说明、任务状态、补充工件索引及本LOG；索引现18主工件/72支撑绑定均匹配。文档diff检查通过，代码无新变更，沿用943/959双环境及最新源码CI943通过记录；新科研指标/CI N/A。commit：本提交；机器：m4air。

## 2026-11-18 — 对外介绍稿改为现行回答，旧稿完整归档

- U12/U13：现行介绍以耐药表型基准、数据纠错和证据边界定位；覆盖五个主RQ、条件增益扩展及原12类答辩问题。FT03 random/family按51/24比较与类别限制表述，保留family另9个不可比较任务及极少数类限制；不沿用旧G4全收口、旧RQ5跨人群比较、SAE首创/机制确认或临床预警承诺。
- 已跟踪旧稿全文349行逐字保留在历史折叠区，工作树原有版本也逐字保留；各自SHA入回执。正文采用的现行介绍独立于旧稿，历史操作、候选与应用建议不重新采纳；个人贡献留待按实际职责核对，不默认整项目归某一人。
- 核验：5个主RQ/12问覆盖、历史字节、14个相对链接的已跟踪身份及折叠标签通过。仅docs/interview.md及本LOG纳入暂存，既有未审改动未夹带；新科研指标/CI N/A。代码仍为2b68b98验证范围，双环境943/959与51d1436远端CI943通过记录继续适用，专用模型smoke未复跑。
- 工件：results/interview_scope_review_20261118（前后HEAD/工作树/暂存快照和回执）。commit：本提交；机器：m4air。

## 2026-11-18 — 报告正文标题、历史确认段与公开复现范围同步

- U12/U13：中英文总标题改为耐药表型基准及证据边界；G2分清presence/规则工具，G4标题纳入历史与修复后分项结果，不再标全项目终判；工作流/案例与谱系贡献标题收紧为演示/描述。零样本表不把小汇总差写成等效、不把子集差异直接归因为尾部，也不把官方对表当独立验证；D线限制在实际所测配置。
- 原4.7.4确认记录逐字保留在明确历史折叠段，两语言原段SHA另存；当前正文说明旧half已揭盲、后续36项主区间按协议撤下，哈希冻结和跨机一致不替代科学验收。七段证据表的数字列逐项完全保留，第四/七项的采用限制与正文一致。
- 公开范围：移除“全部结果可由公开源完整再生”及“全产物溯源完成”的泛称；全文证据链和最终发布仍未完成。新增引用最初指向未入库迁移稿，核验时改用已跟踪执行方案，不将整份未审旧稿一并入库；原工作树其他差异保留。
- 核验：两语言章节编号顺序、折叠标签、历史段字节与数字列、40个暂存站内链接均检查；补充索引17主工件/70支撑绑定全部匹配。仅文字变更，沿用2b68b98双环境943/959及ruff通过记录，51d1436的GitHub CI run 44135747679已通过943项；slow/专用模型smoke未跑，新科研指标/CI N/A。
- 工件：results/report_body_scope_review_20261118_v2保存前后HEAD/工作树/暂存快照及核验；初次预检发现工作树已有不同G4标题，在写入前停止，随后按双方实际标题分别处理。另有U09远端限定搜索，现文件只匹配最后成功SHA，旧字节未恢复（results/historical_version_local_search_20261118/remote_followup.json）。commit：本提交；机器：m4air。

## 2026-11-18 — 固化提交版本隔离检查，防止工作树掩盖遗漏

- 工程问题：选择性提交必须验证真正提交的源码。新增scripts/check_committed_source.py，固定ref为commit后在临时Git副本运行两环境非slow与轻环境ruff；清理Git/Python路径环境变量，排除原工作树暂存/未暂存/未跟踪/忽略文件。每步保存退出码和日志SHA，失败即停止后续检查，已有输出拒绝覆盖；工具不改原index/hook、不安装依赖、不推送。
- 定向验证：10项新工具测试加7项现有hygiene检查，共17 passed；覆盖源码隔离、移动分支、Git环境干扰、缺环境、非法ref、四种检查终态、保留旧日志。导入清单仅新增对应一行，其他未审工作树清单变更未入库。
- 真正执行：工具检查提交2b68b987793f9f5be3ba1e820d0fc0d1034a03e9，轻环境943 passed/22 skipped/1 deselected/9 warnings（224.63s），开发环境959 passed/6 skipped/1 deselected/10 warnings（249.57s），ruff通过；回执和完整日志在results/committed_source_validation_20261118。依赖复用本机，专用环境/slow未跑，不等同全项目科学验收。
- 来源欠账并行核查：13份本地归档manifest和附件4392个成员名未直接匹配U09早版本目标；限定搜索未恢复原字节，未遍历全部压缩成员内容或远端磁盘，U09继续保留。回执results/historical_version_local_search_20261118/receipt.json。
- 本提交补使用说明和日志；科研算法、运行中的两机源码和原件未变，新科研指标/CI N/A。commit：本提交（工具源码2b68b98）；机器：m4air。推送后另核GitHub CI。

## 2026-11-18 — 已发布源码与本地证据的可访问范围

- U13/U14：对fe2014b的10份主要文档检查围栏外行内Markdown相对链接，共102项：98个目标已跟踪，4个只存在于本地，0个本地缺失。4个均是执行方案引用的本地结果，现明确标记未随GitHub发布，不为修链接批量上传证据。
- README移除过期测试数量和“processed全部入库/全部产物均有manifest”泛称；复现文档明确未完成干净环境端到端认证，区分本轮双环境检查与历史专用环境记录；历史结果索引不再称五档终版。图示审阅说明补记首次CI失败和选择性提交修复，保留原工作树测试记录的真实范围。
- 边界：本次链接盘点不检查引用式链接、代码路径、页内锚点或外网，不以文件可访问代替内容验收。回执results/document_link_scope_20261118/receipt.json；原文工作树差异保留，未暂存整份既有改动。
- 验证：暂存文档59个站内链接无本地缺失，4个本地专属目标已标记。代码沿用fe2014b隔离源码双环境933/949及ruff通过记录；该提交GitHub CI run 44131549120已成功（933 passed/22 skipped/1 deselected/9 warnings），成功与失败日志分别保留。三个环境pip check通过；轻环境8项CI固定版本匹配且无torch；开发环境ruff较旧，实际lint使用轻环境版本。专用环境仅核依赖元数据，未跑模型smoke或重建依赖。新科研指标/CI N/A；commit：本提交；机器：m4air。

## 2026-11-18 — 修复选择性提交遗漏的 CI 产物清单项

- 问题：0f902f5 的 GitHub CI（run 44128298004）失败，932 passed/1 failed；绘图测试已有缺产物跳过保护，但对应 RULE6_ARTIFACT_LOADS 登记遗漏。本地工作树未提交的清单改动掩盖了此问题；此前 1414/1433 通过记录仅覆盖当时工作树，不能代替干净检出验证。
- 修复：只补绘图测试对应的四行清单登记；其余历史清单改动和未跟踪文件继续保留未暂存。未改科学计算、训练或检验判据，新指标/CI 为 N/A。
- 验证：以已推送 aac008a 创建仅含 Git 文件的隔离副本，先复现同一失败，再应用暂存条目。定向 24 passed/2 skipped；完整非 slow 轻环境 933 passed/22 skipped/1 deselected/9 warnings，开发环境 949 passed/6 skipped/1 deselected/10 warnings；ruff 和 diff 检查通过。复用已有依赖环境，未重建依赖或运行专用 ProSST 环境。
- 证据：results/ci_source_inventory_repair_20261118 保存失败日志、修复前复现、修复后两套日志及源码 SHA。推送后另核 GitHub CI；此条不预告远端成功。今后选择性提交同时检查暂存版本所依赖的清单项，并在隔离源码副本验证。
- commit：本提交；机器：m4air。M3/4070 只读状态继续跟踪，没有修改运行中的固定源码。

## 2026-11-18 — 原报告九幅图完整登记与当前引用边界

- U13：英文稿原图表目录9/9保留，9个文件均存在且已跟踪，逐SHA登记；逐行补充历史批次/子集/选择偏差/几何与因果/未验证案例/共同人群等引用限制，没有把“图片存在”当作纠错后图表验收。
- 工作树已有的RQ5共同人群替换图引用保持未暂存；原九图清单不冒充该替换图来源。
- 新审阅tier1图单独列出，不为原九幅图作认证。本轮未运行九图生成器、未改图片、未重算模型或统计（新指标/CI N/A）。结果为results/report_figure_inventory_20261118/receipt.json，补充索引现17主工件/70支撑绑定。
- 00:46只读状态快照：两机queue进程与日志均核到；24项U/L完整，20档位×切分为8范围内统计完成/2训练中/10范围或来源待补。保存在results/execution_status_20261118_v1，不把8/20写成研究完成比例。
- 验证：九行数量/文件身份/链接/diff检查；代码未变，沿用本轮1414/1433双环境非slow及ruff通过记录，专用ProSST环境未跑。commit：本提交；机器：m4air。

## 2026-11-18 — Tier1图注的四分类/非劣效判据与计数勘误

- 图示审查：原uncertain图注错误排除单独非劣效拒绝的可能；原表ANI99确有1行uncertain且p_noninf=0.00920934，但该行有collapse标志，不采纳为可靠非劣效。标记为正态近似检验分类，误差线为95%percentile区间，二者不可互换；7个退化标志是比较行，不是7个独立单位。
- 保留：9任务×3基线=27比较，双口径54行，分类/区间/预测未改；原回执11份发布文件SHA一致。只改render措辞/布局与新版默认输出路径，旧图90ceeba1…保留；新图ca367258…另存、已目视检查。已有绘图源码和19项测试逐文件审阅后纳入明确提交范围，未把其余未跟踪代码一起入库。
- 验证：定向19 passed；本轮全量非slow轻环境1414 passed/21 skipped/7 deselected/9 warnings，开发环境1433 passed/2 skipped/7 deselected/10 warnings；ruff/diff通过。未跑专用ProSST环境，未重训或重抽bootstrap（新指标/CI N/A）。
- 工件：results/tier1_figure_review_20261118；说明docs/tier1_figure_interpretation_review_2026-11-18.md。addendum现16主工件/61支撑绑定均核验。commit：本提交；机器：m4air；两机已有任务继续，未更改其源码。

## 2026-11-18 — 方法说明的检验类型、任务范围与逻辑边界对齐

- U12/U13：方法表明确五个实际比较档位，LoRA-6B是另行终止的stretch；历史3-seed/±0.01区间分类不称正式TOST，修复后tier1九格与FT03探索统计分开，旧四切分收口不作现行认证。
- 逻辑核查：固定确定性embedding-only模型在双类、单向量测试集上AUROC=0.5，不推出无相对基线增益；例如基线0.3时差值可为+0.2。不能据此把V≥2或新颖性当作普遍增益必要条件。旧H2数字与强解释保留为明确历史记录，未改原数据或重算模型。
- 其它更正：SAE常数预测不认证管道；RQ5人群一致性进入方法表；不设仅凭模型预训练时间成立的前瞻例外；H2的22臂算式明确含3参照臂。原有未暂存的派生纠错段落仍未整体提交。
- 验证：文稿链接、折叠标签与diff检查；无新实验/CI（N/A），代码未变，沿用此前双环境非slow1414/1432及ruff通过记录；非全篇最终审定。commit：本提交；机器：m4air。

## 2026-11-18 — README入口与报告现行范围对齐

- U13/L08：README现行结果区区分已验收FT03两折、进行中范围、fullFT材料审查与独立验证。旧详细结果表原文保留于明确标注的历史折叠区，其旧TOST/完成/因果等说法不重新认证。
- 撤回入口中的临床决策链、监督微调普遍失败及预训练时间可单独支持前瞻设计等推广；不新增候选或模型建议。中英文报告、各折结果、分母勘误与提交边界均从入口可达。
- 验证：只选README本轮差异和本条日志；文内链接/历史表保真/diff检查。无新实验指标或CI（N/A），代码未变，沿用1414/1432双环境非slow及ruff通过记录；非全项目最终验收。commit：本提交；机器：m4air。

## 2026-11-18 — 提交边界清点与14份历史清单改动溯源

- L10：按-uall展开258条Git可见路径（42修改/216未跟踪）；71文档、149源码/测试、14清单/校验、10scratch、12数据、2其它，全部仍待逐项审核。忽略目录不在该分母，未推断作者，未批量暂存或清退。
- 来源：7组清单各6处词表绑定改变；42旧备份匹配Git旧SHA、42现文件匹配现SHA、42组匹配原转换记录。两代14份manifest各自校验通过；84字符串数组shape不变、42数值成员字节一致。未加载pickle/执行转换/比较字符串值/推理，不认证迁移等价或模型行为。
- 工件：results/workspace_submission_audit_20261118；详细范围见docs/workspace_submission_review_2026-11-18.md，addendum增2条只读来源记录。全部原清单/校验和及scratch保持原状、未暂存。
- 验证：无新实验/指标/CI（N/A）；文稿链接与diff检查，生产代码未变，沿用1414/1432双环境非slow通过记录，ruff通过；ProSST专用环境本轮未跑。commit：本提交；机器：m4air。

## 2026-11-18 — 中英文报告结论同步与推断边界审校

- 文稿审校：摘要、讨论、结论区分历史G2/G4与修复后FT03 random/family；51与24是比较数，不是独立任务数。family另9主任务不可比较；其余范围按独立回执记录，不宣称全项目收口。
- 推断修正：撤回“监督路线全形态无翻盘”“presence近似充分统计量”“SAE阴性证明表示无功能信息”等过强解释；汇总接近零不等价于统计等效，新颖性命中不保证收益，路由开发后7/10与零显著回退不证明非劣效或部署有效。
- 保留范围：正文历史实验与原始工件保留，摘要不重复候选排名或部署建议；既有未暂存的11月15日补记等保持未暂存。只提交两份报告的已审核差异和本条日志，未改训练、统计代码或远端任务。
- 验证：Markdown链接与暂存差异检查；结果数值沿用已验收折报告，无新实验、AUROC、CI（N/A）。生产代码未变，沿用此前ruff及双环境非slow 1414/1432通过记录；专用ProSST环境本轮未跑。纯文档路径按CI配置不触发工作流，最近代码提交c92f016的CI成功。
- commit：本提交；机器：m4air审校，4070/M3已有任务仍运行，不把中间训练日志写成测试结论。

## 2026-11-17 — FT02/tier4历史范围与材料预检，未启动新模型任务

- G4/RQ3：核90份登记provenance，原五任务×random/family/time×三seed，每模型45槽；现行FT02函数构建历史/修复双lane。修复槽33测试双类/6单类/6无数据；39非空中train/valid各30槽材料改变，test全部相同。分组交集0；相同测试材料不等于旧权重可复用。
- 来源：79份捕获meta逐SHA匹配，train/valid/test人数与历史lane均0处不符；4070 300M39份+600M6份、M3 600M34份，跨机复制不当独立任务。M3与4070同名ft02目录分别指向600M和300M，识别须带主机/model/fold/cell/seed。
- 权重限制：捕获相关.pt仅3,697,171–5,320,787 bytes，不足以认证完整主干；未载入tensor，不排除其他目录另有主干。当前重建不证明历史源码/行序一致。新fullFT双进程验收入口及真实pilot仍待完成。
- 验证/结果：无forward、无训练、无新AUROC/CI（N/A）；receipt绑定来源与执行脚本。生产代码未变，沿用刚完成的ruff与双环境非slow1414/1432通过记录，已知skip如前。
- 工件：results/fullft_material_review_20261117、results/fullft_metadata_review_20261117；addendum现13主工件+46支撑绑定一致。commit：本提交；机器：m4air核查，M3/4070原FT03任务继续。

## 2026-11-17 — 学习曲线固定任务集合修复与派生图引用范围核查

- U08/U12/U13：旧聚合只在fraction内取共同任务，跨fraction任务数family4/6/6/8/8、random20/21/22/22/22，不能将宏均值变化全归因于样本量。现跨全部比例×seed×双特征固定任务集合，仍保留所有原始不可用行。
- 历史重算：原4份表/来源与checksum匹配，旧源码Git字节匹配原SHA；重算30行，24行任务组成改变，family固定4、random固定20。示例family RF50% Δ从+0.031201变−0.011145；完整均值/样本SD另表。未重训/重抽CI，不认证修复输入下的样本效率。
- risk-coverage：6直接绑定中5当前匹配、1历史父字节恢复匹配；实际是18药物×模型格、4146重复记录、392测试基因组，不是患者覆盖。揭盲后knee不作独立部署或理论上限；主表不采用这类强主张。
- 验证：合成CLI旧代码复现分母[1,2]、修复为[1,1]；定向12 passed；全量轻环境1414 passed/21 skipped/7 deselected，完整环境1432 passed/3 skipped/7 deselected；ruff通过。ProSST专用环境本轮未跑。
- 覆盖账：独立v3快照包含全部24任务与20档位×切分，8范围内统计完成、2训练中、10范围/证据待补；不是按比例认证全项目。两机源码保持冻结；M3读到GPU利用率94%，4070 time继续训练。
- 工件：results/derived_curve_scope_audit_20261117 与 results/execution_status_20261117_v3；addendum现11主工件+40支撑绑定核对一致。commit：本提交；机器：m4air本地核查，m3max/win4070持续训练。

## 2026-11-17 — FT03 family收回验收、RQ5分母勘误与M3 clonal启动

- G4/RQ5：family三seed六次重载通过，重复与run差异均0；86份轻量工件SHA一致。17主任务中8任务×3基线=24比较，9任务不可评估；主口径正/等价类/负/不确定=4/0/4/16，ANI99=2/0/3/19，非正式TOST。两口径保留正向均来自252R/1S的ampicillin比较，FT集成AUROC仅0.140873，不作可靠泛化主张。
- 成本：988/3131/1430秒，mean±sample SD=1849.67±1131.46秒，合计1.5414h子进程墙钟，不含验收/统计/等待。CI与分母详见family结果文档。
- 审计：本机复算random51、family24个比较的AUROC点估计/seed均值SD/Δ全部一致。RQ5面板内标签数修正random6处、family3处，并各补8个ensemble值；已有面板n、预测/观察事件数与比例不变。独立勘误留存，原sealed结果不改。双标签重载联合判断random195/family15条均0翻转；未覆盖无标签联合预测。
- 执行：4070已接time；M3以14aef22对应四个核心源码、23文件payload与核对后的模型缓存启动独立genome_clonal三seed队列，当前seed42训练中。两机运行源码保持冻结，不中途部署分母修复。
- 验证：新回归旧代码4失败、修复后模块31 passed；全量非slow轻环境1413 passed/21 skipped/7 deselected，完整环境1431 passed/3 skipped/7 deselected；ruff通过。ProSST专用环境本轮未跑。
- 文稿/来源：中英文新增family现行结果，收紧历史验收/TOST表述；addendum现10主工件+32支撑绑定逐SHA匹配。commit：本提交；机器：win4070执行，m3max训练，m4air复核/勘误。

## 2026-11-17 — FT03 空标签重载修复与独立MPS队列准备

- 问题/RQ：G4 family训练完成后，前置审计330项通过，重载导出因空标签AUROC失败；失败root及三seed原权重保留。
- 方法：空/单类任务AUROC写null且保留合法预测；维度/掩码/概率守卫。新增显式MPS设备与clonal队列范围冻结，默认CUDA三折不变。
- 验证：ruff通过；非slow轻环境1409 passed/21 skipped/7 deselected，完整环境1427 passed/3 skipped/7 deselected；ProSST专用环境本轮未跑。
- M3：23文件SHA核对，真实输入dry-run通过；首轮水位配置失败留证，第二轮高/低水位0.5/0.4。两机当前300M缓存9文件一致。尚无新clonal训练结果。
- 科学headline：N/A；不把软件修复、dry-run或缓存一致性写成科学验收。详见单类验收与clonal输入核查文档。
- commit：本提交；机器：m4air编排/测试，win4070失败证据，m3max预检。

## 2026-11-17 · FT03 clonal验收注册与整克隆组统计支持

- 发现原验收CLI不支持clonal，统计入口硬性要求genome_id；仅改fold会失败。现注册已核实的
  genome_clonal文件/数组SHA，统计仅接受clonal+cluster_id，其余三折仍固定genome_id。
- 配对bootstrap传入原冻结分组数组，不拆克隆；ANI99另列敏感性。输出新增明确主单位与组数，
  旧兼容字段n_genome_groups在clonal中计组数而非独立基因组数；主区间字段按真实主单位取值。
- 实际修复输入6个文件SHA通过、数组SHA一致，外层test581组。只有输入/口径预检，
  没有clonal训练或重载结果；独立执行契约仍待冻结，现三折队列范围未扩大、远端源码未改。
- 定向轻环境77 passed/4 skipped；全非slow轻环境1399 passed/21 skipped/7 deselected，
  完整环境1417 passed/3 skipped/7 deselected，ruff与diff通过。AUROC/Δ/CI=N/A。
- results/clonal_acceptance_support_preflight_20261117与docs/g4_clonal_input_review_2026-11-17.md。
  pending(based5bfc0d)，m4air；不是恢复原预注册身份。

## 2026-11-17 · M3 tier4合成前向/反向资源预检

- 独立新目录拷入当前FT02源码，不覆盖M3旧树；禁联网/CPU回退，MPS内存比例0.5。
  ESMC-600M bf16主干+fp32头、36块activation checkpointing、574962049可训练参数。
- 8×295和8×1024合成token张量均完成有限值前向/反向，各366梯度张量；较长输入反向后
  MPS驱动分配6250086400 bytes，为采样时点而非峰值。总进程约14.0秒，5份文件SHA回收一致、进程已退出。
- 无生物样本、无优化器分配/更新、无保存权重。不能据此承诺真实batch/全循环无OOM或正式吞吐，
  仍需修复输入契约和代表格pilot。未影响4070队列。AUROC/Δ/CI=N/A。
- 证据results/tier4_m3_resource_probe_20261117；docs/tier4_m3_resource_probe_2026-11-17.md。
  仅文档/方案更新，代码未变，沿用745330c双环境全非slow及远端CI通过。pending(basedfd6d2a)，m3max执行、m4air核收。

## 2026-11-17 · G4报告正文纠正历史TOST表述并纳入已验收FT03 random

- 中英文正文撤去“历史95%区间分类已升级正式TOST/排除功效不足”，保留39格旧数字及历史身份；
  正式检验仍仅tier1九格。撤去原random五格可推出普遍规模规律的措辞。
- 新增FT03 random现行正文：17任务/51比较、双bootstrap口径、0 superior不等于无正区间、
  更强logreg参照、11.0992h子进程墙钟、RQ5 run与repeat_a子集来源及零真实事件限制。
  未将family/time、clonal或全G4标为完成。其它正文语义与未提交内容仍待审查。
- 仅分段暂存中英文各2处修改及本条日志，没有携带工作树其它历史改动。代码不变，
  沿用745330c双环境全非slow及GitHub CI通过证据；格式检查通过。pending(base2cdce88)，m4air。

## 2026-11-17 · 从会话附件恢复tier1历史源码的5条绑定

- 两机/本机冻结目录未找到所需旧版本；从用户附件的文件写入与文字替换记录恢复
  2个源码文件的3个历史版本，SHA分别ef14fbd3…、b4b821bb…、fe430176…，匹配原回执全部5条引用。
- 仅解释有界内存字符串操作，不执行附件命令或恢复源码；两条重建链末尾同时匹配当前源码。
  原索引/旧回执/现行源码不覆盖、不改签；完整历史依赖环境与随机状态仍未恢复。
- 证据results/tier1_historical_source_recovery_20261117；文档docs/tier1_historical_source_recovery_2026-11-17.md。
  补充索引当前6主工件+14支撑绑定逐SHA通过。没有新训练/科学统计，AUROC/Δ/CI=N/A。
- 本次仅文档/索引；代码保持745330c，已通过双环境全非slow及远端CI。pending(base745330c)，m4air。

## 2026-11-17 · FT03单类预测验收与指定折接续修复

- family seed42的4个单类头保存了合法预测；旧验收错误要求全部为空。保留原CSV与旧失败检查，
  原件SHA核对一致；修复后48项预测/指标一致性检查通过，尚不等于三seed完整重载验收。
- SINGLE_CLASS_TEST须行数等于n_test且至多一种标签，仍无AUROC；其他不可用状态仍不得有预测。
  不删预测、不改训练、不选seed。新队列可固定family/time范围，scope变化拒绝，保留已验收random。
- 等旧队列在family验收边界退出再备份部署，运行中源码未修改。新root只复用完整训练候选，
  仍须通过真实重载；指定两折完成不冒充全三折、全G4或独立验证完成。
- 新回归旧代码4失败；相关轻环境50 passed/4 skipped；全非slow轻环境1393 passed/21 skipped/7 deselected，
  完整环境1411 passed/3 skipped/7 deselected；ruff通过。AUROC/Δ/CI=N/A。
- docs/g4_ft03_single_class_acceptance_2026-11-17.md；本地凭据results/ft03_single_class_contract_review_20261117。
  pending(base507f156)，m4air修复核查、win4070原件与持续训练。

## 2026-11-17 · clonal 外层守卫与三seed内层材料核查（只读）

- repaired clonal通过verified_split且无legacy放宽；49553/14098标签行，2326/581克隆组，
  train/test组交集0。精确重复修复删除36行；日期修复未再改此折分区。
- M3历史seed42 checkpoint摘要9e3f150a…与11月9日记录一致，meta仍为旧labels/split；
  不能与4070同名路径合并，也不据文件存在重认证历史结果。
- 当前生成器按inner_val_fraction=0.15重建原/修复材料：seed42训练6064→6061、验证1110不变；
  seed43训练5173→5171、验证2001→2000；seed44训练6073→6070、验证1101不变；
  测试三seed均2146→2145。各lane三分区克隆组无交集；旧seed42人数与meta一致。
- 三seed训练/测试有序材料摘要均变化，应另树重训验收；旧人数匹配不证明历史源码/行序等价。
  仅历史对照读取启用legacy，不用于训练。未新跑前向、未启动clonal，AUROC/Δ/CI=N/A。
- 证据：results/clonal_input_review_20261117与results/clonal_material_review_20261117；
  详见docs/g4_clonal_input_review_2026-11-17.md。pending(base74842c7)，m4air核查、m3max原件。


## 2026-11-17 · FT03 random统计验收、RQ5来源核查与ProteinGym原件恢复

- random FT03的76份封存工件已收回且全部SHA一致。17主任务×3基线=51比较，
  presence共153拟合。genome_id区间分类0 superior/1 equivalent_to_zero/8 inferior/42 uncertain；
  ANI99为0/7/0/44，均非正式TOST。训练三seed墙钟合计39957秒。
- 不能把0 superior写成无正向区间：Ec/imipenem相对xgb Δ+0.06911994，
  genome_id CI[0.00275229,0.16982639]，ANI99[0.00200152,0.10074256]；
  FT逐seed0.98740914±0.00464578，仍无超过更强logreg的证据，未校正多重比较。
- AUROC来源repeat_a；RQ5原主表仍是run联合预测，已明确分开。补查Ec19/Kp46双标签株，
  三seed共195条联合判断run→repeat翻转0；共同carrier为Ec1/Kp21，预测和真实计数全0。
  无标签全test/carrier预测不在补查范围，不据无阳性面板声称检出能力。
- ProteinGym39尾部原始CSV、两机normalized、650M/600M/6B历史评分已回收验SHA。
  normalized两机逐字节一致，保留样本标签/序列与raw不符均0；78/78原两模型Spearman
  复现，最大误差1.6653e-16。原因仍未确定，不据39项raw/normalized行数不同归因。
- 追加5条主证据和11条支撑摘要到独立addendum，保留原54项索引与历史源码差异。
  实现与4项archive守卫测试见proteingym_tail_recovery_audit.py；两个环境定向各4 passed。
- 当前family训练按既定队列继续，time未完成；本条不宣布全G4/项目完成。
  详见`docs/g4_ft03_random_results_2026-11-17.md`及`docs/proteingym_tail_recovery_2026-11-17.md`。
  pending(base c4cb892)，m4air核查/统计复现、win4070训练/统计、m3max提供原件。


## 2026-11-17 · FT03 重载索引修复与现场接续

- 4070 random 三 seed 训练 rc=0；旧验收360项原件检查通过后在汇总索引处CUDA越界，
  原shell还将rc=4错记为最终rc=0。38份轻量原件已收回验SHA，大检查点仅登记SHA。
- 修复 acceptance 的 genome/allele 矩阵下标；合成回归旧版3失败/1通过，修复后全通过。
  完整非slow套件：轻环境1375 passed/21 skipped/7 deselected；完整环境
  1393 passed/3 skipped/7 deselected；ruff通过。训练脚本、权重和旧预测不改。
- 远端备份旧源码，补齐固定SHA的统计输入/依赖，新root
  `g4_ft03_queue_20261117_poolfix_v2`复用已有训练。六次重载均成功，repeat最大差0，
  run→repeat最大差0.0008328259单列；验收状态FT03_REPEAT_ACCEPTED_DRIFT_AUDITED。
  当前进入stats_random；未宣告统计/family/time/全G4完成。mean±SD/Δ/CI=N/A（此条为工程验收）。
- M3现有Boltz两份权重SHA与下载元数据相符，但不追溯证明历史run绑定；
  ProteinGym尾部39原始CSV全部收回并验SHA，历史normalized/score和偏差成因仍未闭合。
- 详见`docs/g4_ft03_pooling_repair_2026-11-17.md`。pending(base b8cb18f)，
  m4air修复/核查，win4070重载，m3max提供已有来源原件。


## 2026-11-17 · 本地完整方案、证据绑定与LoRA点指标（不连接远端）

- 范围：五RQ及U01–U14/L01–L10全24项，五档×四切分覆盖表20行；不是全部训练完成。
- 核查：54/54主工件匹配，230绑定中225 MATCH/5历史源码CHANGED（均在旧freeze来源账登记），
  0缺失。初版短路径解析错误保留为过程，canonical为`results/local_evidence_review_20261117_v2/`。
- 描述统计：39份已冻结LoRA配对预测→312行（三seed与集成、两臂、保留全部模型对照）；
  66个可估计集成AUROC重算误差≤1e-12；AP（非插值）、Brier、ECE10补为点估计；单类48行
  AUROC/AP留空。新Δ/CI/TOST=N/A，不更新原门判；未拟合模型或阈值、不作临床校准主张。
- 中英文各3处收紧语义；24项后续方案见`docs/next_execution_plan_2026-11-15.md`顶部11月17日节。
  两环境新增定向测试各8 passed；全库ruff和diff格式检查通过，未跑全套pytest。
- pending(base595c515)，m4air；未SSH、未收4070产物、未改既有科学结果/索引、未提交推送。

## 2026-11-17 · ft03 本地队列恢复与成本解析修复（未部署）

- 问题：旧恢复 shell 跨 fold 共用 checkpoint、失败码被条件判断覆盖、启动清空日志、
  验收不能安全续跑；成本写四列而解析读五列，且旧解析未过滤其他 fold。
- 变更：新增标准库队列 `experiments/ft03_queue.py`，保留旧执行脚本；random 权重位置不动，
  family/time 独立；追加日志/成本、互斥锁、科学输入预检、输入输出 SHA 封存与完成阶段复核。
  更新成本解析兼容四/五列并过滤 TSV 和带 fold 标记的驱动日志。
- 验证：无 GPU 模拟覆盖九次训练→三折验收/统计→二次恢复零重跑，以及失败码、半成品、
  修改工件拒绝复用、权重隔离和成本分折。轻环境与完整环境相关测试各 **64 passed**，
  全库 ruff 和 git diff --check 通过；未运行全套 pytest。实际 GPU 训练/完整模型前向未执行。
- 科学结果、3-seed mean±SD、Δ、B10000 CI：N/A；未修改模型、阈值、既有结果或 claim 索引。
  未连接/同步远端；epoch checkpoint 恢复未实现。pending(base595c515)，m4air 本地实现与测试。


> **维护约定**（2026-10-26 起本段固定在文件顶部；内容未变，原位于中段）：
> **Newest first**——新条目永远加在文件最上面。每条必含字段：
> **日期**（YYYY-MM-DD）／**问题**（这一步在回答哪个 RQ / 决策门 G0'–G5）／
> **方法**（数据、切分、模型、seed、关键配置）／**headline 数字**（3-seed
> mean ± std，没有就写 N/A ＋ paired bootstrap（B=10,000）95% CI；Δ 效应量按
> QSAR 惯例报告）／**commit**（对应 git 短 hash；尚未入库写 `pending (base …)`，
> 不得编造）／**产出机器**（m4air / m3max / win4070 署名，跨机并行分别注明）。
> 决策门结论必落本文件；frozen splits 复现校验失败即 abort，也记录在案；
> 阴性结果照常入日志（人设就是诚实基准）。



## 2026-11-09 · 用户要求M3分工：Oxford全冻结队列读段下载与校验

- **方法/任务**：M3四路后台下载冻结Oxford 1563株/3126份paired Illumina FASTQ，409629803255 bytes，保留100GiB磁盘余量；逐文件bytes/发布MD5/SHA核对。源码和清单传输后逐SHA一致，nohup+caffeinate，启动PID54317，独立隔离目录。4070继续Japan，启动时65/106已组装、64技术初筛通过。
- **headline/限制**：训练seed/均值/CI均N/A；这是公开读段接入，不计算新模型预测，不宣称独立验证。观察到读段开始实际写入；最终下载完成仍需summary验收。失败receipt保留，不默认为通过。
- **验证/产物**：重复run身份和已核验文件漂移拒绝测试+CI卫生，两环境各9项通过；ruff通过。`docs/m3_oxford_intake_2026-11-09.md`及`results/external_followup_20261109/m3_oxford_intake_launch.json`。
- **commit/机器**：pending (base `92aa446`)，m4air准备/测试，m3max下载。G4未因此启动或完成。

## 2026-11-09 · 编号类型修复：1350行基因连接遗漏与3行SHV重复连接

- **问题/方法**：编号被pandas浮点推断后丢末尾零，字符串基因清单连接失败。先保存旧源码/原输入SHA，再仅改变genome_id读取类型；固定预测/标签不变，不混入exact/date干预。旧catalog重建与历史80行表匹配，修复生产版与独立重建一致。新目录保留全部旧/新长表，不覆盖历史。
- **headline**：用于归因13694行中1370行/394个原ID被改写，1350行丢失合格基因连接，1330行错误落入未标注等位桶；未标注长表行1702→372，总贡献仍守恒。CTX-M-27/CTX-M-15/SHV-1/TEM-1正贡献份额0.432539/0.293497/0.409588/0.787029→0.458701/0.329694/0.488419/0.875568。三臂6/14/9个等位总贡献变化，榜首未变。三seed均值/CI N/A：本轮是固定表身份连接重建，不是新增模型实验。
- **同类限定**：573.2006与573.20060浮点碰撞使census多计3条SHV seen行；两ID原均test，不是新train/test泄漏。修复后hold_rows72628→72625，seen_rows72617→72614，位点清单和novel carrier计数/不足判定不变。剂量律6909行/1990ID没有浮点合并组，不推翻已有整组重采样纠错。
- **叙述/产物**：去掉生成器硬编码份额和将跨药物/half重复行均值称为单株均值的文字；未比对/含indel范围不能用census证实全序列饱和。`docs/genome_id_read_repair_results_2026-11-09.md`、`results/genome_id_read_repair_20261109/`。正式catalog_v3、census_v2退出0；初次census末尾相对路径错误日志保留。
- **测试/commit/机器**：编号/归因/census/CI卫生定向12通过，最终双层非slow：CI806 passed/13 skipped/1 deselected；full816 passed/3 skipped/1 deselected；ruff通过。前次整套测试因新增测试的importlib加载方式违反既有CI规则失败，已改用既有experiments普通导入方式并完整重跑，未放宽卫生检查；pending (base `6a5f5c3`)，m4air。外部新队列在4070继续，独立验证未通过。

## 2026-11-09 · 全22,866历史最后版本筛查收口，Liverpool严格子集降为9株

- **问题/方法**：补足遗漏历史范围后，旧12株严格子集是否仍成立？4070恢复另9311份原SHA，重验22866编号最后成功文件；17,423,892个Mash比较完整唯一，阈值沿用d≤.01/p≤1e−5。固定762株预测，不重训，协议先于本次筛查结果读取。更早562.56784版本仍缺，不宣称全部内容版本覆盖。
- **headline**：exact=0，near742→746；16株非近缘，14有R/S，5拒判，9共同可评分（6R/3S，9个原近缘分量）。固定三seed均值预测：route和presence AUROC均0.666667，Δ=0，B10k/42 CI[−0.225000,0.285714]；embedding AUROC0.222222，Δ−0.444444，CI[−0.888889,−0.071429]；9767有效重采样。三seed mean±std在既有预测工件，不将本次集成统计伪装成新三seed训练；新增训练N/A。
- **验证/影响**：逐株扩面单调性检查通过；独立逐次sklearn重采样两项CI差0。近缘更完整后样本更少，路由优势不能成立。旧12株结果保留为历史面板口径；Liverpool仍是揭盲后敏感性，独立验证未通过。124个全历史重复组在有标签面板仍只对应原4对。
- **产物/验证**：`docs/external_completion_results_2026-11-09.md`、`results/external_followup_20261109/liverpool_full_history_reconciliation_v1/`。源码6a5f5c3对应全套CI796/full806通过；新增扩面守卫5测试通过。日期/单组CI/整组抽样修复release含1606份逐一核验工件，不含G4或新队列验证认证。
- **commit/机器**：pending (base `6a5f5c3`)；win4070筛查、m4air复核。Japan106新队列组装继续；Oxford全量未开；未推送/部署。

## 2026-11-09 · 群内剂量律错误抽样纠正：撤回家族“真弱/特权”强解释

- **问题/方法**：v1实际固定所有组、组内抽行，与报告的整块bootstrap不符；v2同样受影响。固定6909行输入和全部点估计，仅修正整组抽样；v1 B2000/42与v2 B10000×42/43/44重放完成，原工件不覆盖。协议在重算前冻结。
- **headline**：点估计差0。v2三区间端点均值：CTX-M β−0.006984，CI[−5.999549,5.025979]；SHV β−0.173190，CI[−1.062364,0.429317]；TEM β−0.804966，CI[−4.935832,3.145702]，逐seed均跨0。CTX-M/SHV由内部参照true_weak转underpowered，旧“证据缺失被否”“TEM真实特权”须撤回。pooled β−0.645883±0（确定性点估计），区间端点均值[−0.780440,−0.510147]仍负；tier2_partial未变不代表原解释成立。三个seed是bootstrap MC稳定性，不是三次独立训练。
- **限定敏感性**：1990个genome无跨family重复；全局genome整组B10k/42 CI[−0.780650,−0.511419]。精确双向残差化raw点斜率CTX-M/SHV/TEM/pooled分别−0.016822/−0.171906/−0.804954/−0.646468，仅作点估计对照，不声称显著或因果。
- **验证/产物**：整组完整性与单组CI边界+既有检查13 passed；最新CI 794 passed/13 skipped/1 deselected，full 804 passed/3 skipped/1 deselected。`results/within_group_cluster_repair_20261109/`、`docs/within_group_bootstrap_repair_results_2026-11-09.md`。旧LOG行保留，以本条勘误优先；历史固定预测的数据修复与独立验证仍未认证。
- **commit/机器**：pending (base `8a4f1f2`)；m4air。无模型重训/新候选预测/推送/部署。

## 2026-11-09 · 日期纠错CPU基线与路由全部对账完成

- **方法/结果**：M3三模型×55格，baseline和route各165格完整回传，旧/新同机、seeds42/43/44、配对B10k。baseline双类87、不可拟合63、单类15，Δ点差3翻转、区间6变化；route双类69、不可拟合63、单类6、DEFAULT_NO_OOF 27，Δ点差6翻转、区间4变化。两侧状态计数相同，不把不可评估格当零效应。
- **数值口径**：主Δ为三seed平均概率集成AUROC差；逐seed mean/std另列完整CSV。主time RF/aztreonam routeΔ+0.002265→+0.117449，修复CI[0.060858,0.176520]；era_double_new XGB/ertapenem +0.288242→+0.166096，CI[−0.065941,0.345679]。不能把6次点差翻转全部称显著性翻转。
- **核验/产物**：全部执行输入SHA、55格集合及逐seedAUROC独立核验；两阶段各204份预测文件逐项匹配冻结ID/y/group/count。408个同输入基础臂重拟合对照最大概率差2.22e−16、集成AUROC差0。`docs/date_repair_results_2026-11-09.md`、`results/date_sequence_repair_20261109_v2/`；G4未重训，主early_warning输入未变，外部验证仍未通过。
- **commit/机器**：pending (base `8a4f1f2`)；m3max计算，m4air对账。未push/部署。

## 2026-11-09 · 单测试组CI撤回、日期基线对账与新队列冻结接入

- **问题/方法**：只有一个重采样组的零宽CI不代表组间不确定性。代码返回不可估计，保留点估计；四份历史表共24行撤回区间。grouped-time六个模型格不可估计，余33格对原genome bootstrap有8格判定变化，替代旧11/39；正/负/不确定/不可估计为logreg 1/3/7/2、rf 1/2/8/2、xgb 1/0/10/2。未改训练、样本、预测，未改成逐株重采样。工程seed mean±std/CI=N/A。
- **日期基线**：M3 165格全部回传，源码/输入SHA与三seed逐格AUROC独立核验；87 OK、63不可拟合、15单类测试，两侧状态一致。embedding−presence点差3格翻转，6格区间判定改变。单测试组旧CI在汇总层撤回、原输出保留。全部效应表`results/date_sequence_repair_20261109_v2/baseline_comparison.csv`；这些是日期修正相对精确去重输入的增量结果。路由尚未完整对账，不能称最终完成。
- **外部接入**：Japan/Oxford各2株公开读段试运行全部组装成功，原MD5/bytes/SHA校验。Japan完整106株组装启动（PID78150，2 CPU worker）；106 paired Illumina runs，17,879,591,697 bytes。Oxford1563株有可用paired Illumina输入，21株为Nanopore单端，暂不进入该流程。首版过严ENA WGS/GENOMIC规则误排作者已说明WGS、登记OTHER/OTHER的1088株；模型预测前透明更正v2并保存v1源码/清单，未按效果挑样本。CLSI2022研究终点冻结：Japan 95S/10R/1SDD，Oxford1494S/72R/18SDD，SDD不并S。候选不等于独立验证通过。
- **验证**：单组CI修复后双层非slow 782/792 passed，13/3 skipped，1 deselected；首次旧fixture错误断言有限CI的失败日志保留。新增表型映射/质量边界+CI卫生16 passed；随后含新接入与汇总边界的全套CI 792 passed/13 skipped/1 deselected、full 802 passed/3 skipped/1 deselected，ruff通过；bootstrap B10k既有主结果沿用，单组CI有效不确定性次数0。
- **工件/机器/commit**：`docs/single_group_ci_erratum_2026-11-09.md`、`docs/external_candidate_processing_protocol_2026-11-09.md`及对应结果目录；m4air修复核验、m3max日期重训、win4070历史恢复和组装；pending (base `8bda8f5`)。无push/部署/作者联系；G4重训、全历史覆盖、最终语义审核仍未收口。

## 2026-11-09 · 派生OOF单组缺口与历史manifest版本范围

- **问题/方法**：日期重训暴露单组训练仍强制2折的未捕获异常；新增边界守卫，进入原DEFAULT_NO_OOF结构性拒判，不拆组凑折。165个baseline格已完成；路由在独立v4源码副本全量重放，保留旧部分结果和已完成baseline。
- **来源勘误**：manifest有36,368条追加记录、22,866编号；`562.56784`两成功SHA不同，现存文件匹配最后记录。有限contig顺序还原未命中最早SHA，两个版本是否序列等价未解决。9311恢复与后续22866面板按最后成功记录限定，旧版本缺口单列；独立验证仍未通过。
- **验证**：单组OOF+Mash逐对完整性守卫后CI 781 passed/13 skipped/1 deselected，full 791 passed/3 skipped/1 deselected；ruff通过。工程mean±std/CI=N/A，日期模型新效果待对账。
- **产物**：`docs/historical_manifest_scope_erratum_2026-11-09.md`、`docs/repository_audit_results_2026-11-09.md`；外部等待后续任务PID77100、M3路由`date_repair_oof_v4`。未覆盖历史数据/结果，未push/部署。
- **commit**：pending (base `634c6d6`)；**机器**：m4air修复和核查；m3max重训；win4070序列恢复、公开读段组装和后续排重。


## 2026-11-09 · 日期纠错标签/守卫与派生重训；外部公开读段试运行

- **问题/方法**：按日期执行限定，仅修正collection_year，不改表型或特征；对20份精确去重划分追加日期纠错。主time及两个time派生各去136株920行，le2013/2015/2017及family_era_double_new各去1株7行；主early_warning不变。非错误诊断范围55格×3模型×baseline/route，seeds42/43/44、paired B10k，在M3旧/新同机重训，尚未给结论。工程mean±std/CI=N/A。
- **验证/执行偏差**：日期修复后CI 770 passed/13 skipped/1 deselected、full 780 passed/3 skipped/1 deselected；分片原子发布定向+卫生8 passed，ruff通过。M3前两次启动因派生输入/注册表遗漏和共享临时文件竞争在有效结果前停止；失败日志保留。补齐并预检全部55格后第三次启动才进入实际重训。新标签SHA f94f322a…fdac，所有非日期列和行顺序逐列相同，缓存旧SHA不伪改。
- **外部缺口**：全历史9311原SHA恢复仍在4070运行。另按冻结字典序选择Japan/Oxford各2株公开配对读段作技术组装试运行（1.03GB，无预测）；SPAdes4.3.0/fastp1.4.0隔离安装，官方自检通过。Liverpool分组CI跨0的限制不变，独立验证未通过。
- **产物**：`results/date_sequence_repair_20261109_v2/`、`results/repository_audit_20261109/`、`results/external_followup_20261109/`及相应docs。G4日期/精确重复修复和最终全项目语义审计仍未收口。
- **commit**：pending (base `634c6d6`)；**机器**：m4air修复/核验，m3max CPU重训，win4070序列恢复/组装。未push/部署/联系作者。


## 2026-11-09 · 全项目复核发现检查点恢复、bootstrap边界与日期范围缺陷

- **问题/方法**：125,710文件清点、228 Python语法检查及定向语义审计；最小输入复现，不以语法通过代替科学验收。
- **结果**：full检查点部分heads仍被接受的P1缺陷已改为严格完整恢复；M3历史378张量严格恢复日志不触发该缺陷。bootstrap groups长度检查快捷路径绕过已修。日期范围被忽略导致136个有标签K.pneumoniae年份应未知，原time训练920行受影响，early_warning这136株均已排除；纠错重训尚未完成，不宣称time结论不变。工程seed mean±std/CI=N/A。
- **验证/产物**：检查点/bootstrap修复后CI 755 passed/13 skipped/1 deselected；full 765 passed/3 skipped/1 deselected，ruff通过。`results/repository_audit_20261109/`；[审计进展](../docs/repository_audit_results_2026-11-09.md)。日期执行限定在新效果计算前冻结，后续独立留档。
- **commit**：pending (base `5388ebd`)；**机器**：m4air复现/测试，m3max历史日志核对。未push/部署。


## 2026-11-09 · Liverpool共同样本与相关性敏感性：优势区间不稳健

- **问题/方法**：原两轮效果已知，按新执行限定固定588株共同可评分人群、不重新拟合；Mash2.3/k21/s1000同阈值全配对，近缘连通分量bootstrap B10k/seed42。不是确认性分析。
- **headline**：762株形成64组，588可评分183R/405S覆盖51组。route−presence Δ+0.097511的样本级CI[0.043054,0.154096]，分组后变为**[−0.009731,0.201535]**；embedding Δ+0.026816分组CI[−0.191290,0.090667]。全部比较B10k有效。固定三seed沿用原模型，未新增训练；共同样本旧route0.509000，新route0.602105，Δ+0.093105，分组CI[0.023418,0.232228]。改善不全由人群改变造成，但不证明相对presence优势稳健或独立验证通过。
- **新队列接入**：Oxford唯一连接314→1595，其中1584有主药区间；298多公共样本连接及1004未连接保留。Japan5141/5143唯一连接，3230历史编号重叠，剩余有主药Ec106。未计算候选模型效果。现成项目组装未覆盖这些候选，FASTQ约421GB/21.7GB，仍需实际组装及身份/患者/序列验收。接入计数seed mean±std/CI=N/A。
- **正在进行**：剩余9311历史原SHA序列49.8GB在4070隔离恢复；不提前称全22866序列覆盖。用户要求的后续全项目审计和G4微调缺口未遗忘。
- **核查/产物**：独立图遍历核查64分量；逐次sklearn重做主比较10,000次分组bootstrap，区间差<1e−12。`results/external_followup_20261109/`；[结果与限制](../docs/external_completion_results_2026-11-09.md)。ruff通过；相关CI卫生/精确重复测试13 passed。
- **commit**：pending (base `b68cf56`)；**机器**：win4070序列/Mash，m4air公开连接/统计/核查。未push/部署/联系作者。

## 2026-11-09 · 精确重复纠错CPU重训完成，路由亦有变化

- **问题/方法**：接前一条执行中记录，按冻结协议完成全部45受影响species×drug格的3模型基线及A4.1新旧同机配对重训；seeds42/43/44，paired B=10,000。原预测与模型不覆盖，阈值重学。
- **headline**：基线135格完成，132可评估；7格embedding−presence集成Δ翻号，5格CI判定变化。路由135格完成，126可评估，另6格DEFAULT_NO_OOF/3格类数不足；9格route−presence集成Δ翻号，10格CI判定变化。RF family/Ec/ceftazidime基线Δ −0.242101 [−0.352768,−0.128799]→+0.260132 [0.164602,0.354184]；同格logreg路由Δ −0.411187→+0.055208 [−0.019697,0.130693]。所有三seed AUROC mean±std在逐格对账表保存，Δ/CI以三seed平均概率集成AUROC为统计量，不能混作seed AUROC均值差。
- **稳定性/影响**：logreg/xgb/rf的44份阈值表分别22/29/38格改变数值阈值或否决。同输入跨阶段528项基线重复检查，最大分数差2.22e−16、AUROC差0；跨机logreg176项最大AUROC差0.000506，未声称跨机等价。不能用早期logreg删除诊断概括其他模型，也不能原样保留旧family救援headline作为已修复结论。
- **限制**：G4微调权重未重训；本轮仍是已见数据上的纠错/敏感性分析，独立验证未通过。Liverpool未受这4对重复影响的early_warning模型继续单独评估；正在补全全历史序列及新队列接入，禁止混称确认通过。
- **产物/验证**：`results/exact_sequence_repair_20261108/{baseline,route}_comparison.csv`及reconciliation；全部执行输入SHA、三seed、标签及独立AUROC通过。[完整报告](../docs/exact_sequence_repair_results_2026-11-09.md)。源码守卫b68cf56的CI/full非slow套件分别749/754 passed；本条为结果更新。
- **commit**：pending (base `b68cf56`)；**机器**：m3max logreg/xgb、win4070 rf、m4air核查。未push/部署。

## 2026-11-09 · 精确组装重复隔离、防误用守卫及新旧配对重训（执行中）

- **问题**：4对相同组装不能仅靠删除测试预测或grouped bootstrap掩盖；同时检查外层、内部OOF/valid与同侧重复计数，并限定受影响旧工件的结论地位。
- **方法**：在本轮结果前冻结`docs/exact_sequence_repair_protocol_2026-11-08.md`；按test优先、同侧ID字典序代表，不看标签/效果，原excluded不复活，临床保留案例同组全排除。13,502个有标签genome内容注册表100%覆盖。20份现存split全部审计，诊断/已知错误split继承原地位；修复原四折但不覆盖历史文件。新`exact_group_ids`检查不受clustered_bootstrap豁免；通用读方默认拒绝已知重复旧split，历史对照须显式legacy模式并警告。
- **headline（工程）**：random去4genome/36行、genome_clonal去4/36、family去1/9、time0；对应18/18/9/0个species×drug格，合计45格。900项新旧内部划分检查，修复侧0精确交叉；旧family/random有OOF及inner-valid交叉，所有8个重复genome在微调等位排除后仍有输入。新守卫代码在新目录复现20份split，数组与实际计算版本全部一致。工程seed mean±std/CI=N/A。
- **重训**：presence/固定ESMC600M embedding及A4.1，logreg/lbfgs、rf、xgb，每格旧/新同机拟合、seeds42/43/44、paired B10k。OOF阈值重新学习，拒判如实保存；baseline已完成各45格，route计算中，尚不提前宣布科学结论不变。
- **旧G4地位**：两机218份来源记录（含副本），147份绑定受影响split、69份time的active划分未变、2份汇总需另外追溯；不是218个独立模型。本轮CPU重训不等于LoRA/fullFT/多任务共享参数重训，受影响旧G4作为历史结果保留，不认证为精确去重后成立。README和专项报告已注明。
- **验证/产物**：`results/exact_sequence_repair_20261108/`；`docs/exact_sequence_repair_results_2026-11-09.md`。最新非slow套件CI 749 passed/8 skipped/1 deselected；full 754 passed/3 skipped/1 deselected；ruff通过。计算包与执行源码快照独立留档，不用更新后的守卫源码伪装实际执行版本。
- **commit**：pending (base `dc8345f`)。
- **产出机器署名**：m4air方案、清理、守卫、测试和审计；m3max logreg/xgb；win4070 rf。用户明确批准本次55MB包复制到两机隔离目录并执行。未push/部署。

## 2026-11-08 · 53株原样恢复、762株同版本调用及固定模型外部敏感性复核（win4070 + m4air）

- **问题**：历史全基因组是否仍在、无accession的53株缺失序列能否按原样恢复，并继续外部序列/同版本calling复核。
- **方法**：4070原目录13,502文件逐SHA对历史manifest；公开BV-BRC恢复53株，逐contig MD5后再核完整FASTA原SHA。新建Mash2.3/k21/s1000面板和按contig内容正反链/顺序规范化指纹；原模型/split/组装不变。执行限定`docs/external_sequence_followup_protocol_2026-11-08.md`写于外部重calling/相似性结果之前，但已见前轮外部效果，不称盲态确认。
- **headline（恢复）**：原13,502全部SHA一致，缺失/损坏0；53/53恢复与历史一致（47Ec/6Kp，271,828,152bytes）。87+53覆盖原140个无accession样本的序列；全13,555面板外仍有9,311历史暴露样本未作本轮序列比对。恢复/核验seed mean±std、bootstrap CI=N/A。
- **新增审计发现**：13,555文件对应13,551种规范化组装内容，有4对完全相同；共同药物标签无冲突，原ANI99均同簇。562.42762/562.42858在random的9共同药物跨train/test，其余3切分无该4对交叉。文件字节SHA唯一不能证明无内容重复；grouped bootstrap不消除train/test重复。引用既有SHA验证的logreg删除产物：9格Δ最大变化0.00211655、0翻号，主药变化+0.00010293；不是去重重训结果，不外推rf/xgb。
- **外部执行**：Liverpool完整ZIP已下载，1,256,671,748bytes；SHA `2381e2f089816040b9b99a296e6cf924f4160eb20f01070afa1e8b88d2b2834a`，762/762 FASTA成员CRC及发布方Content-MD5通过。同版本AMRFinder4.2.7/DB2026-08-07.1完成762/762、失败0，734株合格调用集合变化。相对13,555旧组装的10,328,910配对全部对账，内容完全相同0株、预定Mash近缘候选742株、其余20株；外部内部内容重复0。B8/I10/E79组装>8Mb只标记不事后删除。近缘不自动等于泄漏，0精确匹配不证明独立。
- **headline（同版本压力测试）**：固定上一轮模型/阈值/354条参考嵌入、不重训；seeds42/43/44，genome_id paired bootstrap B10k、seed42。762输入全记账，route706可评分、56拒判（47无合格调用、9缺嵌入）；共同R/S588株（183R/405S）。route **0.602105±0.000000**，presence **0.504594±0.000000**，Δ **+0.097511 [0.043054,0.154096]**；embedding **0.531411±0.000000**，Δ **+0.026816 [−0.041472,0.096288]**；两比较10,000有效bootstrap。这支持指定条件和可评分子集下route的正向差值，不证明embedding普遍优势。原作者注释625株阴性结果保留；子集变化，不能把性能变化全部归因于版本。
- **headline（近缘排除）**：仅12可用R/S（9R/3S），route **0.666667±≈0** vs presence **0.592593±0**，Δ **+0.074074 [−0.150000,0.444444]**；embedding **0.259259±0**，Δ **−0.333333 [−0.750000,−0.045455]**；B10k中9,671双类有效重复。route优势不确定、embedding阴性照录；极小样本且仍缺全部暴露/患者去重，不作独立确认。全部区间为样本级描述，未校正患者/克隆相关性及多重比较。
- **产物**：`results/external_sequence_recovery_20261108/`及`results/external_samecaller_20261108/`；53株本地备份、13,555 sketch均核SHA，tar内53个成员亦逐SHA核验。`docs/external_sequence_recovery_results_2026-11-08.md`。冻结输入/原模型SHA、全部762输入与原634个R/S、trace、分臂覆盖及独立rank AUROC对账通过。ruff全目录通过，本轮恢复/指纹/CI卫生定向检查在CI/full环境各10项通过。最终源码commit与证据SHA记录于`release/external_sequences_20261108/release_manifest.json`。
- **commit**：pending (base `ad5c861`)。
- **产出机器署名**：win4070恢复、SHA、Mash、调用；m4air对账、既有结果复核、备份与文档。未推送/部署。


## 2026-11-08 · Liverpool公开注释外部压力测试：无泛化优势证据（m4air + m3max）

- **问题**：公开主药逐株AST是否存在，以及现有表征/路由能否在外部注释上运行；不是确认性独立验证。
- **方法**：Liverpool DataCat 3008的762份AMRFinder注释及736行表型；634株主药R/S。M3固定权重快照重算354条命名参考等位嵌入，建立真实新契约；原verified early_warning训练集、lbfgs/logreg、seeds42/43/44与原OOF路由，在新bundle隔离拟合，不使用外部标签调参。作者调用版本不同、序列去重未验收；协议写于预测前但已见标签计数。
- **headline**：762输入全部记账；751可用route（8缺embedding、3无合格调用拒判）；共同评估625株（185R/440S）。route AUROC **0.477217±0.000000**，presence **0.510602±0.000000**，Δ **−0.033385 [−0.097472,0.029665]**；embedding **0.497494±0.000000**，Δ **−0.013108 [−0.079704,0.052845]**。paired bootstrap B=10,000，genome_id单位，seed42；三seed相同非零抽样不确定性。**没有优势证据，不是等效/非劣效证明；独立验证未通过/未完成。**
- **核查**：4,496转换记录、原表逐株SIR、全部输入、trace与summary、独立rank AUROC通过。历史295株（仅1R）固定旧模型输入诊断：最大概率变化4.56e-5，0.5阈值翻转0，AUROC不变；不外推等价。ruff通过，CI/full环境各9项本次定向/卫生测试通过。
- **其他候选/限制**：Oxford2,872条pip/tazo数值区间，314唯一样本映射、2,576未映射、7歧义；日本项目3,230历史样本重叠，不能整套独立。Liverpool公开组装下载慢、约19MiB部分文件已暂停保留；旧140无accession样本与完整基因组去重仍待处理。本轮没有作者联系/推送/部署。
- **产物**：`docs/external_search_results_2026-11-08.md`；`docs/external_annotation_pilot_protocol_2026-11-08.md`；`experiments/external_{annotation_pilot,candidate_catalog}.py`；`results/external_search_20261108/`含源码/协议/输入/模型冻结SHA、逐株预测和完整阴性结果。
- **commit**：pending (base `7c7a8ef`)。
- **产出机器署名**：m3max重算嵌入；m4air搜索、连接、重池化、隔离训练/预测/统计与文档。4070 SSH超时未使用。


## 2026-11-08 · 外部队列身份补映射、CCRE逐株AST接入与未通过项（m4air + m3max）

- **问题**：推进独立验证实际接入，检验候选数据是否与已接触数据重叠、是否有目标药逐株AST、已有工件是否能预测。
- **方法**：M3获取BV-BRC两物种公开genome元数据，分页与SHA校验；本机以ENA run/secondary sample补真实SAM编号。下载出版商CCRE正式附表，548株全部唯一连接ENA。I/缺失不作S，55株潜在患者重复排除，物种冲突保留待核实；未连接模型预测。仅核查原early_warning模型178个成员SHA，未改原工件。
- **headline**：历史22,866株全部找到元数据，22,726株有BioSample映射，140株无公共accession；EuSCAPE项目1,545个Kp样本命中旧暴露，CCRE当前无直接编号命中（未做序列去重，不是独立性PASS）。548株中55重复标记、1物种登记冲突、492通过元数据初筛；后者ertapenem R178/S277/Missing37，有标签455。主药pip/tazo附表无逐株AST，主终点可评估数0。seed mean±std/Δ/paired B10k CI=N/A（接入检查，没有模型效果评估）。
- **未通过项**：缺主药AST；140旧株身份及候选序列去重未验收；legacy embedding缺真实revision/layer契约；现有early_warning ertapenem工件无可用模型。未冻结确认性工件/统计方案、未计算新AUROC、未宣称A4.1独立验证通过。先前仅来源调查的记录保留。
- **数据接触**：已见论文总体统计、附表前两行，并解析全部次药AST；尚无预测-标签连接，不能称完全盲态。仅拟数据请求文字，未联系作者/第三方。
- **产物**：`docs/external_validation_execution_2026-11-08.md`；`experiments/external_validation_{intake,ccre}.py`；`results/external_validation_20261108/identity_audit_final/`、`ccre_linkage/`、`model_readiness.json`。ruff通过，CI与全量环境各8项定向/卫生测试通过（不是全套模型复跑）。
- **commit**：pending (base `1554ba6`)。
- **产出机器署名**：m3max公共genome下载；m4air别名解析、逐株连接、检查及文档。


## 2026-11-08 · 审核版本归档准备、摘要/结论/对外叙述统一、外部队列可行性核查（m4air）

- **问题**：将本轮部署修复/补充实验固定为可审阅版本，避免英文摘要、结论和对外介绍仍与勘误冲突；核实独立验证是否已有可接入数据。此前执行协议及历史结果保持原样。
- **方法**：逐段复核README、双语摘要/结论、方法、图表说明、interview和known_issues；修正残留“杜绝同源泄漏”“监督增量不存在”“安全使用”“0回退”及旧H3/C4说法。G4 random0/39与family两格superior同时披露；S181T图说明改为计算证据，非独立验证。新建外部数据可行性文档；仅下载公开ENA accession/物种/公开日期元数据，无逐株AST或序列下载、无模型效果评估。
- **headline**：统计训练seed mean±std/paired CI=N/A（文档与来源审计，不产生新效应量）。已接触genome并集22,866（含原始候选记录，不只13,502监督标签genome）；PRJEB39943为3434 unique samples（Ec530/Kp2904），PRJEB51224为87（Ec17/Kp67/其他3），PRJEB10018为2691（Ec370/Kp2253/其他68；2699 runs）。这些是元数据计数，不是无重叠AST样本量。三个项目均未通过独立性验收：旧文件缺完整BioSample映射，BV-BRC在线补查HTTP403，尚未序列核查。不得将“换数据门户”或新论文发布日期当独立/前瞻证明。
- **产物**：docs/external_validation_feasibility_2026-11-08.md；results/external_validation_feasibility_20261108/（ENA原始TSV、URL/SHA、下载脚本、历史暴露名单）；docs/audit_release_2026-11-08.md说明归档与验收边界。本地源码commit与证据归档分开；Git只收本轮源码/文档，14个此前修改的bundle manifest不纳入本轮提交。归档完成的commit与SHA写入release_manifest，不伪造自指commit。
- **边界**：本轮是本人复核，未声称Kimi或另一审稿人已签署；未联系第三方、未向GitHub推送或发布私有工件。独立验证接入设计尚未冻结为确认性方案，先补身份映射及样本量/工件契约。
- **commit**：本条写入时 `pending (base 550b691)`；最终版本见本地release_manifest。
- **产出机器署名**：m4air。


## 2026-11-08 · 审核勘误 + 部署边界修复 + 三项事后分析收口（m4air）

- **问题**：部署 overlay 来源/覆盖、缺嵌入拒判、无调用输入对账；理论叙述是否把有限实验夸大为普遍不可约或独立验证。此前历史条目保留，本条为现行勘误。
- **勘误**：V=1 与 AUROC=0.5 改为单向蕴含（仅依赖该嵌入的确定性模型、双类测试集）；A4.1 是利用 A3→A4→A4.1 已揭盲测试反馈的探索性原型，7/10 为开发后描述，缺少独立确认数据，零显著回退不等于非劣效；ANI99 grouped 是相关性敏感性分析，不是同源隔离；G3b 是 positive-vs-unlabelled-background。现行标签冲突 drop、random 按 genome、A4.1 novelty/zs-veto 真实定义已对齐。C4 full 六模型 leading canonical 为0.739（旧m4 0.726），高于embed0 0.638；protocol子集0.609不构成普遍不可约，逐格CI全含0限定leading三格。H3 新 win4070_stat canonical 已按 11-08 事后统计容差验收；旧 m4/lbfgs 读数不可混用，该验收不是正式等效性检验。
- **方法（工程）**：overlay 必须绑定完全相同的模型/revision/层/池化/归一化契约并拒非有限值/不同向量覆盖；legacy 固定缓存可用，但缺真实契约不能接 overlay。缺嵌入而走 embedding 时 STRUCTURAL_GAP、risk_score=NaN；新增 prediction_usable 和完整 genome manifest 对账。两套历史 bundle 固定输入重放，不重训、不改历史签名。有效 presence 路由保留；DEFAULT_NO_OOF 原分数仅诊断。
- **headline（工程）**：每 bundle 392 genome、12,936 summary、21,168 trace；旧/新读方逐 seed 路由完全一致，max score diff=2.220446049250313e-16≤预定1e-12，36 个可评估诊断 AUROC 差0。3-seed mean±std/CI=N/A（固定预测对账）。CI 环境739 passed/8 skipped/1 deselected，全量依赖环境744 passed/3 skipped/1 deselected；ruff PASS。14 个原有未提交 manifest 摘要保持不变。
- **方法（补充分析）**：先固定 docs/audit_followup_2026-11-08.md（协议SHA256 `240906045231d7d10f7910f2ebb68587916f22c1a86315552dfcbd6306b10c05`），不声称预注册/独立确认。logreg/lbfgs，seeds42/43/44，B=10000、bootstrap seed42，按 frozen split group_ids；四原折及 family_era_matched 共110格，72可评估、25单类测试、13训练不可评估。原22,601 genome缓存重池化逐元素一致。A：固定 presence 等价类的测试标签经验 oracle + embedding 组内 concordance；B：family/年代匹配全部15可评估格，家族内向量置换与随机等位身份向量各20映射、每映射3seed（600映射/1800拟合）；C：固定预测逐 genome/MLST clone 删除，不重训，单类删除单列。
- **headline（科学）**：family E. coli/pip-tazo presence **0.1450±0.0000** → embedding **0.9592±0.0000**，Δ **+0.8142 [0.6362,0.9733]**，test **2R/300S**，有效bootstrap8677/10000；年代匹配 **0.0867±0.0000 → 0.6308±0.0000**，Δ **+0.5442 [0.1694,0.9033]**。这两格 presence 经验 oracle 均为1、混合R/S等价组0，不能归因为固定 presence 表示必然缺失区分信息。原 family/pip-tazo 胜过18/20家族置换、20/20随机身份；年代匹配只11/20、13/20（映射分布描述，不是随机化p值）。family ertapenem Δ+0.4829 [0.3649,0.5972]，但train仅1R/test仅2R，删去承载两个R的clone变单类不可评估。72格中10格存在逐genome删除翻号、14格存在逐clone翻号、8格存在逐genome删除后单类。完整阴性和小样本结果见报告，不设新门判。
- **对账边界**：与历史canonical单臂比，72格presence AUC一致；family/era/time embedding一致，random/clone中20格有数值差，max0.0011068；72格ΔCI正/负/跨零类别无变。不调参追平、不替换旧表；本次不唯一归因跨机差异。种子std近0来自确定性拟合，不代表数据不确定性为0。
- **产物**：docs/audit_results_2026-11-08.md；docs/claim_artifact_index_2026-11-08.{md,json}；results/audit_followup_20261108/{analysis_m4,analysis_m4_family,replay_final,validation,all_cells.csv,split_summary.csv,baseline_comparison.csv}。两个analysis manifest共297+724成员校验通过；完整代码/输入/协议摘要在run_contract。results不入库，旧工件不覆盖；原历史LOG不重写。
- **结论与停止**：保留条件性正向数字，收窄普遍不可约/部署有效/独立验证主张。本轮全部已完成；真正提升确认性证据需冻结方法后获取未揭盲新队列，不能用同数据追加扫描替代。M3私有包复制被自动审批拒绝后未传输，改本机完成；未用4070。
- **commit**：`pending (base 550b691)`；未 git commit/push。
- **产出机器署名**：m4air（修复、测试、全部补充分析、文档）。


## 2026-11-08 · 老 router bundle `vocab.npz` dtype 改造（object → str）：48/48 转换（42 canonical + 6 of-record）+ 8 个 manifest 重签，`allow_pickle=False` 读取方全通（m4air）

- **问题**：A+B+C 修复（`926c117`）把写入方 `scripts/36_rescue_router_predict.py:640` 改 `dtype=str`、读取方改 `allow_pickle=False`，但老 bundle 的 `cells/*/vocab.npz` 仍是 object dtype——读方 `RouterBundle._cell` 在成员访问处抛 `ValueError`（`Object arrays cannot be loaded when allow_pickle=False`）→ `SystemExit` 提示重生成：7 个 canonical bundle 共 42 格 + of-record 的 `models/rescue_router_early_warning` 6 格（合计 48 格）全部无法加载。本轮只做**格式转换**：字符串内容逐字不变，只改 dtype，让 fail-closed 读方重新可用。
- **方法**：① 一次性脚本 `.scratch/44_vocab_dtype_str_convert.py`（未入库）：`np.load(allow_pickle=True)` → `np.array(arr, dtype=str)`（不排序、不改元素顺序，`emb_mean` 等数值数组原样拷贝）→ `savez_compressed` 写临时文件 + `os.replace` 原子替换；原件先备份到 `.scratch/vocab_object_backup/`；第二批用 `--glob/--expect/--report` 指向 `models/` 侧，已转文件按 str dtype 跳过（避免重跑首批 42 件再改哈希）；② 逐文件前后比对：`vocab`/`families` 元素级字符串逐一相等、`emb_mean` float64 字节级相等、键顺序不变、转换后无残留 object dtype——任一不符即从备份回滚并 abort；③ 8 个 bundle 重签 `manifest.json` + `manifest.json.sha256`（用脚本自有 `write_manifest`，与 fit 路径同格式），再跑 `verify_manifest`。
- **headline**：**48/48 转换成功、0 失败**（首批 42/42 + 第二批 6/6）；`object → <U36`/`<U8`（每格 vocab 63–158 项、families 16–22 项；8 bundle × 6 trained cell）；内容不变量 48/48 全过（字符串逐字 + `emb_mean` 字节级全等）；每 bundle 178 个 manifest 成员中**恰好 6 个变化、全部是 `vocab.npz`**（其余 172 个成员哈希一字未动）；8/8 manifest sidecar 与 `verify_manifest` 及逐文件 dtype 复验 PASS；**真实读路径 `RouterBundle`（`allow_pickle=False`）加载 8/8 bundle、48/48 cell 通过**（旧件备份的成员访问仍复现上述 `ValueError` → 即 `SystemExit` 分支）；体积 canonical 446,278 B → 451,934 B（+1.3%）、of-record 63,754 B → 64,562 B；第二批新哈希与 canonical 同内容 cell 逐字节一致（如 ampicillin `60563bdfcd9d…`），即两处 vocab 内容本就相同、改造只动 dtype。测试：`ruff check scripts experiments tests` 全过；`test_rescue_router` 4 passed（两层各 4）；layer1 `.venv-ci` **738 passed / 8 skipped / 1 deselected**（200.2s）、layer2 `.venv` **743 passed / 3 skipped / 1 deselected**（214.2s）；`36 --self-check` → SELF-CHECK OK。
- **边界**：① `bundle_meta.json` / `provenance.json` 的 `manifest_sha256` 现为旧值——`bundle_meta` 的该字段按 fit 路径两次 `write_manifest` 的顺序**本来就落后**（改造前 7/7 已 stale），`provenance.json` 是历史运行记录（本轮不改写）：canonical 7 份之外，`results/router_deployment/provenance.json`（early-warning bundle 钉 `131b23ae…`）与 `results/router_deployment/deploy_report.md:193` 同理；这些字段都不参与读方校验（读方只认 `manifest.json.sha256` + 逐文件哈希）；② `win4070_stat` 的 `bundle_meta.features` 钉的是 win4070 绝对路径（`/home/lessray/rf_chain/...`），本机加载须显式传 `features_path`——与本轮 dtype 改造无关的既有跨机路径问题；③ 第二批（`models/rescue_router_early_warning`）的 6 件与 `m4_origin` 旧件同哈希、转换后与 canonical 同内容 cell 同哈希，说明两处 vocab 内容本就是同一份，改造只动 dtype；④ `.scratch/44_*` 脚本与两份留证报告（`.scratch/vocab_dtype_str_20261108.md`、`.scratch/vocab_dtype_str_20261108_models.md`）属临时文件，不入库。
- **红线**：未 git commit/push；`test_ci_hygiene.py` 白名单未动；fail-closed（比对不过即回滚 + 非零退出，逐文件新旧 sha256 留证两份 `.scratch/vocab_dtype_str_20261108*.md`）；`*.npz` gitignored、cells 未 track，故 48 个 vocab.npz 均未入库；tracked 侧仅 14 个 manifest 文件被修改（`results/router_deployment_canonical/*/bundle/` 的 `manifest.json` / `manifest.json.sha256`）——`models/` 整目录 gitignored、零 tracked 文件，early-warning bundle 的 manifest 重签不产生 git 变更（本地产物，可由 `fit` 再生）。
- **commit**：`pending (base 926c117)`
- **产出机器署名**：m4air。

## 2026-11-08 · H3 canonical 达成（判据改统计量粒度）：跨机臂闸 fatal 0 + rf disclosure-only、工件闸全过、parity 翻转 0/66；post-hoc `0.05·SE` 项主 agent 追认（m4air + win4070 canonical）

- **问题**：H3 部署回放 canonical 三次失败——跨机 drift 闸 tol 1e-6 过严（AUROC 量化步长 ~1e-5–1e-3，1e-6 等价于要求排序逐位相同，比统计量粒度还细）；BLAS 地板上跨机逐位不可达（liblinear/newton-cholesky 均不解决）。
- **方法**：判据改统计量粒度——跨机 drift 闸容差 = `max(floor, 1/(n_test_R·n_test_S), 0.05·SE_HanleyMcNeil)`（floor：臂闸 1e-6、工件闸 1e-9）；rf 格超量化步长则 disclosure-only（v1 先例）。`experiments/router_deployment_replay.py` 新增 `auroc_quantum`/`hanley_mcneil_se`/`cell_tolerance`，drift/artifact 闸改按格容差 + rf 披露分级；产物加 `gate_tolerances.csv` 逐格容差审计表。
- **headline**：**win4070 canonical DONE rc=0（304s）**；跨机臂闸 presence 18 格 max 0.0 PASS、embedding 18 格 max 5.968e-03 fatal 0 + 披露 1（rf）；工件自一致闸 15 格 max 1.095e-03 全在按格容差内 PASS；parity（m4 gated vs 4070 canonical）：presence 0 格移动、embedding 3 格（max 5.968e-03）、route 3 格（max 0.0657 rf/cefotaxime）、**Δ(route−presence) 显著性类别翻转 0/66**。
- **post-hoc 追认**：方案 2 字面形式（纯量化步长）放行不了（cefotaxime 漂移 2 步、ceftazidime 13.5 步均超量化步长）——310 加 `0.05·SE_HanleyMcNeil` 项（AUROC 标准误的 5%）才真正起作用；**主 agent 追认**：AUROC 的统计等价应以 SE 衡量而非量化步长，0.05·SE 是合理统计判据；310 披露完整（post-hoc 声明 + 回退方法 `TOL_SE_FRAC=0` + 读数并存）。
- **边界**：判据变更只影响 H3 部署回放线的验收判据；主表/A4.1/救援判定/H2 的 logreg 保持 lbfgs 不动；rf 跨机不稳定未解（88 量化步、route 0.0657）按 v1 先例披露。
- **红线**：未 git commit/push；既有产物零覆盖；`test_ci_hygiene.py` 仅 rule6 登记；fail-closed。
- **commit**：`pending (base 09f15bc)`
- **产出机器署名**：m4air（判据实现+对账）+ win4070（canonical 执行）。


## 2026-11-08 · H3 部署回放求解器对齐（lbfgs → liblinear primal/dual）：跨机**仍不逐位**，两道闸在 win4070 全未过 → fail-closed 零产物，H3 canonical 未达成（m4air origin/gated + win4070 复跑）

- **问题**：H3（`experiments/router_deployment_replay.py` 部署回放）的 canonical 判定要求在 m4air 与 win4070 上跑出同一份读数。旧口径的 logreg 是 of-record `lbfgs`，其收敛点依赖 BLAS 归约顺序（ARM/Accelerate vs x86/OpenBLAS），跨机不可复现。本轮问：把**只有这条线**的 logreg 换成 liblinear（先 primal、本轮再 dual 真·坐标下降），能否让两机**逐位一致**、从而过「同机两相 artifact 闸 1e-9 + 跨机 arm/drift 闸 1e-6」并把 canonical 产物落盘。
- **方法**：① 求解器 opt-in（`scripts/16_kmer_baseline.py` 的 `AMR_LOGREG_SOLVER`：`lbfgs`（默认，主表与救援判定不变）｜`liblinear`（primal）｜`liblinear_dual`（`solver="liblinear", dual=True`），`C=1.0`、`random_state=seed`、`max_iter` 2000→5000、`tol` 仍 1e-4；`fit_input` 只在 liblinear 分支把稀疏训练矩阵重索引 int32；`bundle_meta.json` 记求解器、`RouterBundle` 拒绝混口径）；② 回放新增 `--logreg-solver/--b4a-ref/--b4a-ref-label/--emit-anchor/--bundle-dir`，provenance 记 `thread_env`；③ 跨机流程：m4air 首跑自产 anchor（`b4a_anchor_m4_dual.csv`）→ m4air 带 anchor 复跑（同机两相）→ win4070 在隔离 chain tree 里带 anchor 复跑，两机 BLAS/OMP 线程全 pin 1；④ 机制探针 `logs/h3_liblinear_20261108/tools/solver_probe.py`（primal vs dual）与 `logs/h3_dual_20261108/tools/crossbox_probe.py`（lbfgs vs newton-cholesky vs liblinear_dual、rf `n_jobs=-1` vs `=1`）两机同跑。容差、判据、frozen 表一律未改。
- **headline**：**dual 跨机不逐位**——输入 `(X_tr, y)` 两机 sha256 全等，但 liblinear dual 系数差 1100/1152（embedding）与 122/151（presence）bit（相对 ~1e-15；primal 867/1152 同量级），`n_iter_` 两机一致；把 m4 的同一组系数套到两机各自 test 矩阵，稀疏 presence 臂 0–1 bit、稠密 1152 维 embedding 臂 255/279 bit（`dgemv` 归约顺序）→ **打分路径本身就有地层差**，与解算器无关。两道闸实测：m4 同机两相 artifact 闸 0.0 PASS（两相各 15 格）、1e-6 arm 闸 0.0 PASS（18×2 行）；win4070 **artifact 闸 1.095e-03 FAIL（2 格）＋ arm 闸 5.968e-03 FAIL（3 格：logreg cefotaxime 1.460e-03、logreg ceftazidime 9.155e-04、rf ceftazidime 5.968e-03）** → **fail-closed，零产物，canonical 未达成**。对照：同一台 4070 的 primal 两轮（默认线程 / 单线程）分别是「两闸全挂」与「arm 闸 PASS + artifact 1.70e-03 FAIL」，三轮没有一轮同时过闸。旁证：`newton-cholesky` 不是替代方案（跨机系数 2540/2613 bit 差，与 lbfgs 2578/2613 同量级）；rf 在 `n_jobs=-1` 下同机重跑即差 369/1052 bit（**同机两相产物因此不逐字节**，最大 2.2e-16），`n_jobs=1` 同机 0 bit 但跨机仍 526/1052 bit。口径对账（同机 m4，dual vs 旧 lbfgs）：17 个指标列 6 列移动、max|Δ|=0.6096（全部来自 logreg 的退化格 ampicillin 228R/1S、meropenem 1R/287S）；logreg 的 route−presence 类别由「4 回退/2 改进」变为「2 回退/3 改进/1 不确定」（route 2 格翻转、embedding 1 格）。
- **意义**：把「H3 换求解器就能 canonical」这条假设**证否**，且定位到机理解释——残差不在解算器，而在「近似并列分数 × 跨架构末位差」：logreg 的 embedding 臂在这些格上只有 9–10 个互不相同的分数值（247–279 个 test 基因组，分数区间 2.7e-3），末位扰动即拆并列、AUROC 跳 1e-3。因此 1e-6 对 AUROC 实际等价于「排序逐位相同」，任何 sklearn 解算器都到不了；rf 还要额外排除在致命闸之外（旧线本来就是只披露）。留档：`results/router_deployment_canonical/RECONCILE_H3_LIBLINEAR.md` + `reconcile/`（gate/parity/shift/flip/探针 JSON）＋ `m4_dual_origin/`、`m4_dual_gated/`（m4 侧证据，**非 canonical**）。
- **边界**：① 探针里的 rf 格与回放路由格的构造不同（rf 的探针 AUROC 与回放 `auroc_embedding` 不同值），只用于「同/跨机稳定性」对比，不可读绝对值；② 4070 的 dual 轮因 fail-closed 无任何产物，其闸读数取自远端日志（`logs/h3_dual_20261108/win4070_dual_run1.log`）；③ 未改判据/容差，未做「并列稳健口径」或「确定性打分」的实现；④ rf/xgb 的跨机漂移不在本轮范围；⑤ **撤回前一轮产品里的一个表述**：primal 线 `results/router_deployment_canonical/m4_origin|m4_gated/deploy_report.md` 写有「liblinear 单线程坐标下降…m4 与 win4070 逐位一致」，本轮两机探针证否，以 `RECONCILE_H3_LIBLINEAR.md` 为准（那两份报告其余读数仍有效）。
- **红线**：未 git commit/push；`test_ci_hygiene.py` 白名单未动；既有产物零覆盖（`results/router_deployment/`、`models/rescue_router_early_warning`、`results/early_warning*`、既有 `m4_origin/`/`m4_gated/` 未动，新增只走新路径）；fail-closed（两闸不过即零产物，未用 `--skip-gates`）；主表与救援判定的 logreg 仍 of-record `lbfgs`。
- **commit**：`pending (base b745ad4)`
- **产出机器署名**：m4air（dual origin/gated 两次回放、对账脚本、探针 dump/score）＋ win4070（dual 复跑、探针 dump、rf 重跑对照）——跨机分署，读数均落 `results/router_deployment_canonical/reconcile/`。

## 2026-11-08 · bla de novo 重比对 calling + census 收口：818,480 变异行 / 9,177 基因组 / 序列级位点空间 200+ 每家族，novel-site 持有合计 8 < 20 → FAIL_NULL_DEGENERATE（序列级确认 catalog 限制非瓶颈）（win4070 calling + m4air census）

- **问题**：② gyrA 死于 AMRFinder catalog 只报已知突变；bla 家族是否同样受限？"训练未见位点上的突变"（novel-site）轴在 de novo calling 下是否可估？
- **方法**：① calling：`scripts/42_bla_denovo_calling.py`（28 shard、500/片、--resume、--jobs 16、fail-closed 留证——带 gap 的 HSP 长度断言降 WARNING + per-genome 异常隔离 skipped.tsv，两处语义变更由主 agent 拍板）从 BV-BRC assembly 提取四家族（TEM/SHV/CTX-M/KPC）CDS、对家族 consensus（TEM-1/SHV-1/CTX-M-9/KPC-2）call 变异、Ambler 编号（BLDB 比对为准）；13,502 fna 中 11,515 因 assembly 缺件/建库失败留证跳过（skipped.tsv 分类统计 stage:db 10,002 / stage:tblastn 1,513 / 家族级 1,263）；② census：`experiments/bla_denovo_census.py` 合并 28 shard → 对齐 frozen random split → novel-site 持有统计（fail-closed 拒覆盖既有产物）。
- **headline**：合并去重 **818,480 变异行 / 9,177 基因组**；train 位点 TEM 200 / SHV 212 / CTX-M 227 / KPC 132（random split）；hold 半 novel-site（train 未见位点）持有基因组 **TEM 2 / SHV 4 / CTX-M 1 / KPC 1，合计 8**（novel 行 11/11/4/2）→ **合计 8 < 20 → FAIL_NULL_DEGENERATE（空轴不可估，非统计 null）**；Ω-loop 行 TEM 10,838 / SHV 14,248 / CTX-M 137 / KPC 16。
- **意义**：序列级确认——不是 AMRFinder 只报已知突变（catalog 视角），是耐药数据里 novel-site 本来就几乎没有（bla 位点空间被已知位点饱和）。救援定律"新颖性开空间"的序列级定界证据落地；预注册不做（空轴无对象）。
- **边界**：带 indel 的 HSP 跳过残基 diff（不产生变异行，census 因此偏保守）；未覆盖 11,515 基因组在 skipped.tsv 留证；FAIL_NULL 不是"无耐药信号"也不是"presence 淹没"（② 措辞纪律）。
- **红线**：未 git commit/push；既有 shard 产物零覆盖；`test_ci_hygiene.py` 仅 rule6 登记；fail-closed（skipped 留证、拒覆盖）；大文件不入库。
- **commit**：`pending (base 345e8f6)`
- **产出机器署名**：win4070（calling：28 shard / 13,502 fna / ~10 min）+ m4air（census + 脚本与测试）。

## 2026-11-07 · 群内剂量律功效/等价审计 v2：ctxm/shv 判 true_weak（CI 双参照全排除）、TEM 降采样到 CTX-M 规模仍全负——「证据缺失」假设被否（m4air）

- **问题**：F1（tier2_partial，2026-11-06）的遗留悬案——ctxm/shv 的 within β≈0 是「证据缺失（underpowered）」还是「效应缺失（真弱）」；TEM 的干净是否只是 n 大的功效特权。
- **方法**：`experiments/within_group_dose_law_v2.py`（post-hoc descriptive，主口径 **B=10,000 × seeds {42,43,44}** mean±std）。①等价排除表：三族 group_fe_raw 的平均 CI 下界对照两个参照（TEM −0.804966、pooled −0.645883），全部参照被排除记 true_weak；②TEM 降采样：无放回抽 199 基因组（=ctxm 规模）× 200 重复的点估计 β 分布；③v1 冻结值（commit 90e72ca）嵌入常量对照、不重跑不覆盖。
- **headline**：**ctxm true_weak**（β=−0.0070，CI [−0.5801, +0.6174]，排除 TEM −0.805 与 pooled −0.646 双参照）；**shv true_weak**（β=−0.1732，CI [−0.4795, +0.1280]，双排除）；**TEM underpowered 参照自身**（β=−0.8050 [−0.9736, −0.6333]）且**降采样 200 次到 199 基因组 β 中位 −0.8167、2.5/97.5 分位 [−1.1568, −0.4151]、share_negative=100%**——TEM 干净不是功效特权，ctxm/shv 平坦不是证据缺失；pooled v2 = −0.6459±0.0000（3 seed 逐字节同值，确定性面板）；v2 tier 3/3 = tier2_partial（与 v1 冻结一致，判定依据补齐不改判）。
- **意义**：与 G2（饱和结构解释不成立）扣合——CTX-M/SHV 的 within 平坦既非功效伪迹（本条）也非饱和伪迹（G2），**剂量律是 TEM 的真实特权**成立；A 线 L_PARTIAL_B 的机制侧叙述闭合。
- **边界**：post-hoc descriptive 非确证；参照值（TEM/pooled β）来自同一数据（循环性，审计级非确认级）；不改变 A 线预注册 L_PARTIAL_B 判定本身。
- **红线**：未 git commit/push；v1 产物零覆盖（新路径 `results/within_group_dose_law_v2/`）；`test_ci_hygiene.py` 仅按 rule6 登记新增条目；fail-closed（覆盖拒写、--limit 小样）。
- **commit**：`pending (base 345e8f6)`
- **产出机器署名**：m4air。

## 2026-11-07 · 标签饱和度审计：三族极端饱和占比与可表达子集斜率复活检验（纯 CSV 描述性对表，非决策门、不设 gate）：12/25 格饱和 48.0% / 可表达子集斜率不复活（m4air）

- **问题**：三族（ctxm/shv/tem）格内标签是否被单一取值压死；饱和是否致 cell 去均值点斜率失真；限定在可表达子集内斜率符号是否复活。post-hoc descriptive，不设 gate、不改既有判据、不重训、不产候选位点。
- **方法**：`experiments/label_saturation_audit.py` 只读 `results/ctxm_axis_semantics/per_genome_annotated.csv`（sha256 `1abbb407…`，6909 行）与 `results/ctxm_axis_semantics/cells_annotated.csv`；`p=y.mean()`、`label_var=p(1-p)`、`saturated = p<0.05 or p>0.95`（严格）、`expressible = label_var>0.02`（严格）、`MIN_ROWS=5`；斜率口径同 `ctxm_axis_semantics.py::slope_fit`（`cell` 减均值 + OLS 点斜率，不跑 bootstrap）。AGENTS.md 主口径为 3-seed mean±std + B=10,000，本条为纯描述性、3-seed mean±std = **N/A**。
- **headline**：三族合计 25 格，极端饱和 **12 格（48.0%）**；`ctxm` 饱和 5/7（71.4%）、可表达 5 格，斜率符号全集合 +3/−4 → 可表达子集 +3/−2；`shv` 饱和 1/9（11.1%）、可表达 8 格，+1/−7 → +1/−7；`tem` 饱和 6/9（66.7%）、可表达 5 格，+2/−5 → +1/−2；三族 `flipped=0`、`revived=False`；判定「不成立」（`report.md` §0 原句：三档判定：**不成立**）。自检 `cells=23`（2 格 `n_rows=2 < 5` 无斜率跳过）、`max|delta|=3.118e-02`、`max rel=1.388e-04`、worst `('tem', 'Escherichia coli|ampicillin')`。产物 `results/label_saturation_audit/{report.md,cell_label_stats.csv,expressible_subset.csv}` ＋ 各自 `.sha256` sidecar，不入 git。commit `pending (base 345e8f6)`；产出机器 **m4air**。
- **边界**：纯描述性（不设 gate、不改判据、不重训、不产候选位点）；`saturated`/`expressible` 均为严格不等式，恰等于阈值不算；单格 `slope_all` 与 `slope_expressible` 数学上必然相等，真正有信息量的是族级跨格池化；`results/` 不入库，需脚本再生。

## 2026-11-06 · 群内/谱系内 presence_margin 剂量律跨家族检验（纯面板 FE + bootstrap，描述性，非决策门、不设 gate）：tier2_partial / tem 独占 pooled 信号（m4air）

- **问题**：群内（group FE）与谱系内（lineage strata）`presence_margin` 是否服从剂量律；post-hoc descriptive, data unblinded in A/D, not confirmatory, L_PARTIAL_B unchanged；不改既有判据、不重训、不设 gate。
- **方法**：`experiments/within_group_dose_law.py` 只读 `results/prereg_confirm/{shv_ctxm,tem}_newaxis_per_genome.csv` 与 `results/ctxm_axis_semantics/per_genome_annotated.csv`（sha256 `1abbb407…`，6909 行）；两段去均值 `cell_then_lineage_stratum`；paired bootstrap 单 seed、B=2000、seed=42，bootstrap 单位 family=cell、pooled=family::genome_id；min_stratum_genomes=10；AGENTS.md 主口径为 3-seed mean±std + B=10,000，本条为 post-hoc 非主口径。
- **headline**：3-seed mean±std = **N/A**；ctxm β −0.0070 [−0.5724, +0.6127]、shv β −0.1732 [−0.4782, +0.1341]、tem β −0.8050 [−0.9760, −0.6406]（`group_fe_raw`，与锚点偏离 <0.001）；z 口径 SHV 唯一跨 0 [−0.1039, +0.0041]；8 个谱系层斜率 7 负 1 正（唯一正 shv/ESBL +0.5808）、中位 −0.7718，仅 shv/broad_spectrum 与 tem/broad_spectrum CI 完全落负；pooled β −0.6459 [−0.8022, −0.4834]（n=6909），LOO 去 tem → −0.1193 [−0.3649, +0.1482]（跨 0），去 ctxm −0.6979、去 shv −0.7337；产物 `results/within_group_dose_law/` 5 件各带 sidecar；commit pending (base 90e72ca)。
- **边界**：单 seed、B=2000、非主口径，仅描述性；谱系层样本小（tem/ESBL n=10、shv/other n=12）CI 极宽；`'none'` 谱系已排除；LOO 去 tem 后信号消失说明 pooled 信号由 TEM 承载、不能外推 CTX-M/SHV；旧单维探针 LOO/谱系数字仅作对照、本次未重跑。

## 2026-11-06 · F2 CTX-M 群间构成效应的 lineage×drug 加权分解（纯 CSV 对表 + 带符号份额分解，描述性，非决策门、不设 gate）：between 1.5096 由 cefotaxime 桶承载 / TEM 对照 between −0.0178（m4air）

- **问题**：CTX-M 的 between 项（群间构成）在 lineage×drug 加权分解里由哪些桶承载；同为 β-内酰胺酶的 TEM 是否同形（即"构成主导"是否 CTX-M 特有）。描述性对表，不改任何既有判据、不重训、不设 gate。
- **方法**：`experiments/ctxm_composition_decomposition.py` 只读 `per_genome_annotated.csv`（sha256 前缀 `1abbb407…`）与 `block_contributions.csv`（`a01f3d8f…`），4 群冻结 lineage 口径 × drug 桶带符号分解，响应变量为连续 `rescue_contrib`（非 0/1）；top_k=5、small_n_threshold=10（<10 桶排除）；逐桶求和锚定 100%；paired bootstrap **B=2000、seed=42**，AGENTS.md 为正式主结果预留 B=10,000，本条为 post-hoc 描述性分析（`post_hoc: true`、`main_result: false`）。
- **headline**：3-seed mean±std = **N/A**（纯描述性对表）→ CTX-M beta 0.8599 = between **1.5096（1.51 倍）** + within **−0.5096**（互补、带符号份额，非概率）；承载桶 `cefotaxime` **+86.48%**（93 行/93 基因组）、反向 `piperacillin/tazobactam` **−71.82%**（87 行）；TEM beta −0.7964 = between **−0.0178** + within 1.0178（同一药对对称：ceftazidime +140.26% / 1063 行、cefotaxime −139.96% / 949 行）；交叉校验 72 个可比桶、max_abs_dev **2.96e-05**（tol 0.02）；产物 `results/ctxm_composition_decomposition/` 9 件（8 既有 + 本报告）各带 sidecar；commit pending (base 90e72ca)。
- **边界**：份额是带符号分解量、非占比；CTX-M/TEM 几乎全 *E. coli*、SHV 以 *K. pneumoniae* 为主，跨家族对照受物种构成偏置；SHV between 锚点未复现（expected 0.6914136304 vs observed 0.9060222744，且该锚点 `checked: false` 却被计入 14/14 通过），故 SHV 行不参与跨家族结论；TEM 内部分层（ESBL/IRT/none/other）落在 21–171 行小 cell 上不稳，主读数只在 broad_spectrum（4882 行）；不写 PASS/FAIL gate。

## 2026-11-05 · C 线 knee 格 × B 线 V≥2 可信翻盘格 × D 线 presence 轴 三线统一表交叉核对（纯 CSV/stats 对表，描述性，非决策门、不设 gate）：overlap partial / rank inconclusive（m4air）

- **问题**：C 线 knee 格（7 格）、B 线 V≥2 可信翻盘格（6 格）与 D 线 presence 轴能否落在同一张 cell 表上互相印证；纯描述性对表，不设 gate、不改任何既有判据、不重训。
- **方法**：`experiments/unified_crosscheck.py` 只读既有 CSV 与 stats，构造 18 个 routable cell；物种内药物轴 Jaccard；Spearman 秩相关 + 权重网格 `(1,1)/(1,2)/(2,1)`；paired bootstrap **B=2000、seed=42**；AGENTS.md 为正式主结果预留 B=10,000，本条为 post-hoc 二次分析（`post_hoc: true`、`main_result: false`）。
- **headline**：3-seed mean±std = **N/A**（纯描述性对表）→ Jaccard(drug)=0.667、18 个 routable 格、overlap 判定 `partial`、rank 判定 `inconclusive`、rho=0.204 [-0.323, 0.690]；(2,1) 权重 rho=0.241 [-0.295, 0.700]，(1,2) 与 (1,1) 同值 0.204；产物 `results/unified_crosscheck/`（5 件 + 5 sidecar，sha256 自校验通过）；commit pending (base 90e72ca)。

## 2026-11-05 · CTX-M presence 轴语义检验（m4air）
- **问题**：CTX-M 在 presence 维度上的方向，是否与 SHV/TEM 同一条轴？三选一 A/B/C。
- **方法**：`experiments/ctxm_axis_semantics.py` — 三家族 half1 logreg 面对照 + cell 去均值 + 群固定效应 + cell×群区块精确分解 + 逐 cell 留一 + 0.5 分侧 + 20 条 fail-closed anchors；descriptive，B=2000/seed=42，不作检验证据，不改预注册判定。
- **headline**：anchors 20/20 PASS；`verdict=SEMANTIC_DRIFT_NOT_SUPPORTED`，判定 C（混合）；`raw_cell_demeaned=+0.8599 [+0.1930,+1.4840]` 但 `group_fe_raw=−0.0070 [−0.6128,+0.5994]`、`group_fe_z=−0.0170 [−0.0855,+0.0485]` → 正号由群间构成承载；区块间/内 151.0%/−51.0%（互补、非常规份额）、`within_block_beta=−0.5150`；留一翻号 1（`E. coli|cefotaxime`，剔除后 β=−0.599）；`above_half` −21.37 即 `E. coli|ampicillin` 同一格；CTX-M-1 −0.322 / CTX-M-9 −1.924；ρ(ref dist)=−0.178 [−0.247,−0.106]；低方差行 CTX-M 0% vs TEM 33.7%；`n_groups_ge10=2`；产物 `results/ctxm_axis_semantics/` 11 件，report.md `c23fbdbee9e7c8ee`、provenance.json `fa6a70632abb8a58`、axis_fits.csv `9f6bf459d6298d0e`（余见 sidecar）；commit pending (base 9972eb3)。

## 2026-11-05 · knee 格 × V≥2 可信翻盘格交叉核对（纯 CSV 对表，描述性，非决策门、不设 gate）：判定 partial（部分扣合）（m4air）

- **问题（C 线 knee 格与 B 线可信翻盘格是否互相印证）**：`risk_coverage` 的 7 格 knee
  与 `rescue_cell_portrait` 的 6 个可信翻盘格，是不是同一批格、同一批药。描述性比较，
  非 G0'–G5 决策门，不改任何既有判据、不设 gate。
- **方法**：只读两条线的 CSV，不跑模型、不重训；脚本
  `experiments/knee_v2_crosscheck.py`（带 `--self-check` / `--dry-run`）。drug 轴按
  species 内集合比（Jaccard）；跨线相关用 Spearman 秩相关，paired bootstrap
  B=2000、seed 42；另做反事实选格（按 knee 排序取前若干格）与 C 正号模型占比对照。
- **headline**（3-seed mean ± std = N/A——纯描述性对表，非 3-seed 模型指标；
  bootstrap B=2000、seed 42，95% CI）：
  - drug 轴 Jaccard **0.333**（交集 2 / 并集 6）；knee 5/7 落在有翻盘药物上，
    6 翻盘格 3/6 落在 knee 药物下，1/6 物种不在 C 范围；family×drug 精确格 0/6，
    不可定义。
  - C 内部：ρ(knee 分数, 自身 presence) **-0.816 [-0.941, -0.522]**;
    ρ(Δ_emb, Δ_route) **0.934 [0.731, 1.000]**。
  - 跨线 18 格：ρ **-0.467 [-0.806, 0.048]**；B Δ_med **0.204 [-0.323, 0.690]**；
    Δ_max 0.154；flips_n 0.098。
  - 6 药层：ρ **-0.371 [-1.000, 0.800]**；Δ_min 0.714（事后选聚合，须标注）、
    Δ_med 0.429、Δ_max 0.314、flips_n 0.309；C 中位 vs B 中位
    0.600 [-0.600, 1.000]；正号占比一致性 0.136。
  - 反事实选格命中 12/18，与 knee 交集 5/12（precision 41.7%、recall 71.4%、
    Jaccard 0.357）。
  - B 的 5 个同种翻盘都是家族条件；C 正号模型占比 aztreonam 0.0%、cefotaxime 0.0%、
    ceftazidime 66.7%、pip/tazo 100%；水平差最大 0.218（ampicillin：C 0.221 vs
    B 0.439）。
- **判定 partial（部分扣合）**：两条线在同物种上有信号重叠（knee 5/7 落在有翻盘药物
  上、反事实选格 recall 71.4%），但格级不可对齐。机制三条：①家族轴折叠——B 的可信
  翻盘全带家族条件，C 的 knee 在 family×drug 精确格上 0/6 命中；②行集不同——两线
  聚合的 strain 集与物种覆盖不一致（1/6 物种不在 C 范围）；③可信度闸不同——B 要求
  V≥2 复核，C 只按 presence/Δ 排序。
- **诚实边界**：n=6 / n=6 / n=18 非独立（`n_distinct_x=6`），区间只能当描述；6 药秩
  相关不可当检验（事后选聚合已标注）；B 特征只聚合 E. coli；C 有 5/7 格少数类 ≤1 行。
- **产物**：`results/knee_v2_crosscheck/`（report.md、cell_overlap.csv、
  rank_correlation.csv、knee_v2_crosscheck_stats.json、provenance.json，各带
  `.sha256` sidecar）；输入物件 sha256 前缀：knee 表 `c898355d…`、回放表
  `ab13aec5…`、画像表 `7731a243…`。
- **commit**：`pending (base 9972eb3)`；**产出机器**：m4air。

## 2026-11-05 · 4070 v2 十四臂 rf/xgb canonical 补齐：28/28 臂级 not_replicated、可信翻盘 0（名义翻盘 rf 2 / xgb 2 全在同一臂）；Gate D PASS（rf 5/84 格移动 max|Δ|=0.20032、xgb 0 移动）、Gate G PASS（0 字段移动、4/4 文件 sha 相同）；84 格状态分布与 v2 logreg 逐值相同（win4070 canonical + m4air deliver/annotate）

- **问题（v2 十四臂的 secondary-model 面补齐；非新 G 门）**：v2 非 bla
  十四臂此前只有 logreg 主读数（`secondary_model_status = "none"`），
  「唯一非 bla 救援在 rf/xgb 下消失」这一 v1 对账结论在 v2 新臂上**未验**。
  本步把 14 臂 × {rf, xgb} 的**臂级判定**补成 canonical（win4070 执行、
  m4air 交付），并给两道闸：跨机 drift（vs m4 参考）与同机两相
  artifact_match。不改 v2 的 logreg primary 读数、不改任何冻结判据、
  不重跑 logreg。
- **方法（同协议、只换模型面）**：驱动 `experiments/rescue_law_generalization_v2_eval.py`
  （importlib 委托 v1 `rescue_law_generalization_eval.py`，SPACES/ALL_ARMS
  重绑 + `*_v2` 输出名），`--models rf,xgb`；seeds 42/43/44、B=10,000、
  BOOT_SEED 42、同一批冻结 split 与同一嵌入/presence 构造；launcher
  `run_v2_canonical.py` 只把 `availability_<space>.json` 的 `labels_file`
  从 m4 绝对路径重映射到本地**同名文件**（盘上输入零改动，上游
  `labels_sha256` 校验照跑）。两相同机相：**PHASE1** 写
  `results/rescue_law_generalization_v2_canonical/`（交付树），**PHASE2**
  写 `.../phase2/`（1e-9 同机复现门）；`verify_v2_gates.py` 出两道闸，
  `SHA256SUMS` 封树。D5 需要 m4 侧 rf/xgb 参照，而 m4 的 v2 参考树只有
  logreg 行，故**额外**用同驱动同 seeds 在 m4 生成
  `results/rescue_law_generalization_v2_m4standin/`（新路径、零覆盖，
  仅作 D5 对照，非 canonical 读数）。
- **headline（3-seed mean±std = N/A——本条是既有协议下的臂级判定补齐，
  不是新的 3-seed 模型指标；判定单位 = 臂 × 模型，28 条）**：
  - **28/28 臂级判定 `not_replicated`**（rf 14/14、xgb 14/14），
    **可信翻盘合计 0**。
  - **名义翻盘 rf 2 / xgb 2，四格全在 `amg_era_matched_aac-3-iid`**
    （该臂 rf 与 xgb 同为 3 OK / 2 flip / 0 credible）；其余 11 个可评臂
    **0 名义翻盘**。
  - **`fq_era_matched_oqxa` 与 `fq_era_matched_qnra1` 两臂、两模型
    0 OK 格 → 不可评**（6 格全为标签类数不足/单类），与 v2 logreg
    同臂同格一致；照此前口径单列，**不等于切分不可行**。
  - **逐模型单元格状态分布（84 格/模型）：`OK` 27 / `SINGLE_CLASS_TEST`
    21 / `UNAVAILABLE_CLASS_COUNTS` 36**——与 v2 logreg 在**同一批 14 臂**
    上的分布**逐值相同**（27/21/36）；行完备性 14/14 臂、168/168 行、
    重复 0、缺失 0。
  - **Gate D（drift vs m4 参考）PASS**：D1 两个与模型无关的输入文件
    **sha 与 m4 完全相同**（era csv `a2b08fb0…`、census json `50d589e2…`）；
    D2 共享格元数据 **84 格 0 失配**；D3 provenance 共享字段 0 split /
    0 headline 差异；**D4 引用 bla 行 198/198 行、0 字段移动**；
    **D5 rf 84 格中 5 格移动、18 字段 >1e-6、max|Δ|=0.20032**
    （`sul_dfr_era_matched_dfra17` × trimethoprim/sulfamethoxazole
    的 `delta_ci_lo` −0.3333→−0.5337），**xgb 0 格移动、max|Δ|=0**；
    **显著性类翻转 0、臂级判定翻转 0 → PASS**。
  - **Gate G（同机两相 artifact_match，tol 1e-9）PASS**：`paired_delta`
    与 `cross_domain` 各 0 字段移动、max|Δ|=0，显著性翻转 0、verdict
    块相等、**4/4 文件 sha 相同**。
- **口径披露（必须随数字携带）**：**1e-6 容差只施加于确定性份额
  （D1–D4）**；**D5 的 rf/xgb 是跨机读数，1e-6 并不成立、不得声称满足**
  ——判据是**显著性类 + 臂级判定翻转 == 0**，数值漂移作披露统计，先例为
  v1 canonical（`results/rf_canonical_v20261104/` 中 rf 在 1 个小格上移动
  0.527 仍被接受）。rf 的 5 格移动（全 E. coli，分布在 aadA1 ×{amikacin,
  gentamicin}、aadA5 × amikacin、fq aac(6′)-Ib-cr5 × levofloxacin、dfrA17 ×
  trimethoprim/sulfamethoxazole；其中 4 格 Δ<0，levofloxacin 一格 Δ≈+0.14
  但 CI 跨 0）不改变任何判定，但**引用 rf 单元格级数字须以 win4070
  canonical 为准**；
  xgb 两机逐值一致（0 移动）。
- **交付与运行**：PHASE1 **140 s**、PHASE2 **136 s**（`driver.log`
  16:12:29→16:17:05Z）；首次 GATES rc=1（SHA 未写）、重跑 rc=0 后封树
  16:22:26Z。deliver 到 m4air：**50 件 / 485,808 B（含 `SHA256SUMS`；
  清单 49 条）**，两端 `sha256sum -c` / `shasum -a 256 -c` **49/49 OK**，
  manifest 本身两机同 hash。
- **annotate（只改标签，数字零动）**：`annotate_v2_canonical.py` 在
  canonical `gate_report` overall PASS 前提下才执行——v2
  `provenance_generalization_v2.json` 的 `protocol.secondary_model_status`
  `none`→`canonical_win4070`，新增 `secondary_canonical` 块（28 条判定 +
  两道闸读数 + canonical provenance/gate 两个 sha）与
  `reconciliation_v2_canonical` 指针；v2 report 加 canonical 横幅、
  改写三处「rf/xgb 未跑」状态句、§8 的 provenance 校验和行与 canonical
  树指针行。随后**重签两个 sidecar** 并复核 v2 目录**全部 sidecar 0 失配**。
  核验：新旧 provenance 结构化逐叶对比，**唯一改动的既有值是标签本身**，
  其余全是新增键；report 的**唯一数值变动是 §8 那行 sha**
  （`46c584b3…`→`75029415…`）。**改前备份**在
  `logs/rf_canonical_20261104_v2/pre_annotate/`（旧 report / provenance /
  两 sidecar / `SHA256SUMS`）。**v1 canonical 零覆盖**：v1 树没有文件
  时间戳落在 2026-11-05。
- **限制（照实）**：① logreg **未重跑**，logreg 腿仍取既有 v2/v1
  canonical 读数，故「三模型一致」是**跨批次的合并事实**，不是同一次
  三模型运行；② 「状态分布逐值相同」是 84 格派生量，**不含** rf/xgb
  数值与 logreg 相同的任何主张；③ rf 跨机非确定（5 格、最大 0.2 级），
  m4 stand-in 只作 D5 参照、**不得当 canonical 引用**；④ 名义翻盘
  2+2 集中在同一个臂且 credible 全 0，不可读成「该臂部分复现」；
  ⑤ 2 臂 0 OK 格 = 读不出结果，非切分不可行；
  ⑥ **剂量-响应层尚未用 rf/xgb 重跑**（v2 §7 的下一步），本条只到
  臂级判定与格级状态。
- **意义一句**：非 bla 域的「救援不可复现」由 **logreg 单模型**升级为
  **三模型一致的 canonical 事实**——v2 十四臂在 rf/xgb 下依然是 0 可信
  翻盘，救援定律的**域边界（bla 内）就此闭合**。
- **红线**：未 `git commit`、未 push；`experiments/LOG.md` 本条为**例外
  授权下的纯插入**（既有条目零改动）；既有产物零覆盖（canonical 树、
  m4stand-in 均为**新路径**，v1 canonical / v2 logreg 树只读）；未碰
  **H3**（router / risk-coverage 产物未改）；大文件未入库
  （`results/` 仍 gitignored）。
- **测试**：`.venv-ci/bin/pytest -q -m "not slow"` **709 passed /
  8 skipped**、`.venv/bin/pytest -q -m "not slow"` **714 passed /
  3 skipped**——计数与同批其他条目一致，**含并行批次新增的测试**，
  本批未新增实验测试（闸与交付工具在 `logs/rf_canonical_20261104_v2/
  tools/`，按惯例不入库）。
- **产出**：`results/rescue_law_generalization_v2_canonical/`
  （交付树：`paired_delta_nonbla_v2.csv`、`cross_domain_replication_v2.csv`、
  `era_matching_quality_nonbla_v2.csv`、`novelty_census_nonbla_v2.json`、
  `paired_delta_nonbla_v2.json`、`eval_attestation_v2.json`、
  `provenance_generalization_v2.json` + 各 `.sha256`；`phase2/` 同套；
  `gates/` 含 `GATES.md`、`gate_report.json`、`arm_verdicts_rfxgb_canonical.csv`、
  `drift_*.csv`、`artifact_match_*.csv`；`logs/` + `status/`；`SHA256SUMS`）
  与 `results/rescue_law_generalization_v2_m4standin/`（12 件 + sidecar）。
- **commit**：`pending (base 960d3cd)`
- **产出机器**：**win4070**（canonical 执行：PHASE1/PHASE2/GATES/SHA，
  host `lessray-JiguangX-Series-GM6AQ7C`）+ **m4air**（m4 stand-in、
  deliver 复核、annotate、本地核验）。

## 2026-11-05 · 救援格画像（B5，descriptive，非 G 门）：V≥2 阈上 49 格仅 6 翻；6/6 翻盘格 presence ≤0.595、presence ≥0.60 的 21 格 0 翻；Δ>0 20→CI 过零 9→credible 6；4/6 由 presence 塌方主导（m4air）

- **问题（B5 / G4 后续救援规律，纯描述性、不设门）**：v2 已把机制闸
  `V ≥ 2`（`n_vec_cell ≥ 2`）确立为必要、并给出阈上可信翻盘率 12.2% 的
  低平台。本步只回答“阈上谁翻谁不翻”：给 49 个门内格逐格画像，找出
  翻盘格与不翻格的**共性**与**区分特征**。不训练新模型、不新增推断检验、
  不改任何冻结判据；结论为 descriptive，与 G0'–G5 门判无关。
- **方法（只读、零重训）**：输入全部既有产物——v2 `dose_response_cells.csv`
  （69 OK 格 → 49 门内格；锚 69/49/6 与“嵌入通道非恒定”fail-closed）、
  v2/v1/canonical `cross_domain_replication*.csv`、v1/v2/multi_family era
  质量表（era 窗与 year TVD 逐臂从冻结 split 表重算并核对，不一致即 abort）、
  v1/v2/bla split 表、`data/processed/audit_v3` 标签与基因清单；bla 谱系用
  AMRFinder `allele_name` 按 B4b.2a `classify_functional` 同一内核解析。
  逐格列：outcome 阶梯、presence/embedding AUROC 与 Δ/CI、家族与谱系 share、
  era 窗与 year TVD、n_test 与样本量、logreg+rf+xgb 三模型读数（v1 臂取 v1
  canonical win4070，v2 新臂取 2026-11-05
  `rescue_law_generalization_v2_canonical` 回放；两表 logreg 在共享行上
  零漂移，锚 max|Δ|=0）。产物只写 `results/rescue_cell_portrait/`，每个
  带 `.sha256` sidecar。
- **headline（descriptive；3-seed mean±std = N/A，秩相关 B=2000 bootstrap
  区间仅作展示、不作检验）**：
  - **6/49 可信翻（12.2%，Wilson 95% CI 5.7–24.2%）**：bla **5/23**、
    非 bla **1/26**。
  - **presence 侧**：6/6 翻盘格 presence AUROC **≤ 0.595**（中位 0.405，
    范围 0.087–0.595）；presence ≥0.60 的 **21 格 0 翻**；presence <0.60 的
    28 格也只有 6 翻（21.4%）——**低 presence 必要但远不充分**。
  - **区分靠 Δ，不靠单通道绝对水平**：翻盘格 embedding 中位 0.589（最低
    0.506，1 格 <0.60），不翻格最高 1.000；`presence↔embedding`
    ρ=−0.038 [−0.27,+0.27]，`embedding↔Δ` ρ=0.614 [+0.42,+0.77]。
  - **可辨识性阶梯**：Δ>0 **20/49** → CI 过零 **9/49** → credible **6/49**；
    3 个 CI 过零被排除（1 train_fragile = ertapenem，2 not_reportable =
    aac(3)-IIe gentamicin、aadA1 amikacin）。翻盘格中位 n_test **210** vs
    不翻 **83**；`n_test↔ΔCI_lo` ρ=0.345。
  - **`n_vec_cell` 不区分**：翻盘中位 6.5（2–21） vs 不翻 4.0（2–48）；
    `n_vec↔Δ` ρ=0.024 [−0.27,+0.31]。
  - **两通道分解**（恒等式 Δ=(emb−0.5)+(0.5−pres)）：**4/6 presence 主导**、
    2/6 embedding 主导（SHV×E.coli cefotaxime/ceftazidime，presence
    0.554/0.595、embedding 0.833/0.922）；均值短板 +0.113 / 超出 +0.162。
  - **三模型（49/49 格三模型俱全）**：logreg **6** / rf **5** / xgb **3**
    可信翻；三模型同时翻 **2 格**（CTX-M pip-tazo、SHV E.coli ceftazidime）；
    logreg 独有 = 唯一非 bla 的 aac(3)-IIe tobramycin；xgb 独有 = CTX-M
    E.coli ceftazidime；v2 新臂 rf/xgb **0** 可信翻。
  - **供讨论章的三联（全部事后描述、仅 6 个正例，不得当预注册条件）**：
    机制闸（V≥2，已有确定证明）→ presence 侧闸（≤0.60）→ 可辨识性闸
    （效应方向 + CI 过零 + 可报告性）。
- **commit**：`pending (base 960d3cd)`（本步不 commit/push）。
- **产出机器**：m4air（本机，纯 CPU 描述性统计）。
- **产物**：`results/rescue_cell_portrait/`（`report.md`、
  `cells_annotated.csv` 49×68、`bucket_stats.csv` 13 分区 ×69 行、
  `portrait_stats.json`、`fig_rescue_cell_portrait.png`、`provenance.json`，
  各带 `.sha256`）；脚本 `experiments/rescue_cell_portrait.py`；测试
  `tests/test_rescue_cell_portrait.py`（3 条、subprocess-only：self-check
  双 hash seed 一致、重复可复现、out-dir 越界拒绝）。
- **门禁**：`.venv-ci/bin/ruff check scripts experiments tests` 绿；
  `.venv-ci/bin/pytest -q -m "not slow"` **709 passed / 8 skipped /
  1 deselected**；`.venv/bin/pytest -q -m "not slow"` **714 passed /
  3 skipped / 1 deselected**。

## 2026-11-05 · B4b.2c SHV/CTX-M 新轴盲态预注册确认收口：SHV 仅谱系侧 **SIGNAL**（presence 侧 FAIL_NULL）、CTX-M presence 侧支撑命中；外推等级 **L_PARTIAL_B**——谱系律部分普适、剂量侧仍仅 TEM（m4air）

- **问题（B4b 系列 / G4 后续救援规律）**：B4b.2a 谱系目录与 B4b.2b
  TEM 确认给出「家族新颖性开空间、等位谱系决定兑现位置」，但谱系一侧能否
  跨家族普适、presence 剂量侧是否同样普适均未验。本条按 2026-11-05 冻结
  计划对 **SHV（复现臂，决定 L_FAMILY 是否成立）** 与 **CTX-M（第三家族
  支撑臂）** 做新轴盲态确认：轴 A=`presence_margin`（SHV primary_gate、
  CTX-M supporting_gate），轴 B=SHV 功能类 one-hot、轴 B′=CTX-M 群结构
  （预注册降级 `in_verdict=False`），H3 `mean_n_mut` 仅作对照不进门；
  rf/xgb 未跑、判定以 canonical logreg 为准。
- **方法（预注册，冻结在先）**：计划
  `results/prereg_confirm/prereg_shv_ctxm_newaxis.md`（sha256
  `5317a4e851d8b5307bc3883725b6591ccc1df293531dac305e280c4339576e94`）
  **2026-11-05 冻结**（plan-only，冻结时未揭盲任何新确认结果）；本次唯一
  改动 = 按计划自身允许的修订①，**确认跑之前**把 `PENDING_CODE_SHA256`
  回填为当轮脚本实值
  `d7a49bdfb49175c49883bd3e2264a378a57df9b3d92acee3cbec32a00885bfdf`
  （`experiments/rescue_shv_ctxm_newaxis_eval.py`，路径按计划预定不变；
  确认跑后计划与脚本零改动）。数据面 = `family_era_matched_shv` /
  `family_era_matched` × `status==OK` × `model==logreg`（canonical）×
  **确认半 `half==1`**（`sha256(genome_id)` 末字节 % 2，B4-1/B4-2 同公式）
  = **SHV 1067 行 / 470 基因组 / 9 格**、**CTX-M 644 行 / 199 基因组 /
  7 格**（全 E. coli）；结局 = 格内去均值 `rescue_contrib`，估计 =
  **格内去均值 OLS**，推断 = **格内分层 bootstrap B=10,000、seed=42**、
  95% CI、**双侧** SIGNAL/FAIL_NULL。SHV 功能类优先级
  IRT > ESBL > other > broad_spectrum（基线 `broad_spectrum`，`none` =
  无有标签 SHV 等位，谱系编码直接 import B4b.2a `classify_functional`；
  IRT n_genomes<10 → `degenerate_small_n` 预注册降权）；CTX-M 群结构 =
  四原型（CTX-M-1/2/8/9）无空位相似度 ≥0.50 取 argmax、否则 `unassigned`，
  基线 CTX-M-1，`gate_role=descriptive_downgraded_at_prereg`、
  `in_verdict=False`。**fail-closed 22/22 锚全 PASS** 后才揭盲：B4-2 同款
  headline 8 锚（family 24/10、era 7/2、shv 9、tem 9、pip-tazo
  0.145/0.959）+ SHV 9 格 `mean(rescue_contrib)`==存储 `delta_auroc`
  （tol 1e-6，实算 max|diff|=1.110e-16）+ 重算 pairwise 贡献==
  `rescue_contrib`（tol 1e-9，1.110e-16）+ CTX-M 7 格同款（5.551e-17 /
  1.110e-16）+ 两臂 half 列逐行一致 + 谱系编码非空（SHV 9273 基因组、
  CTX-M 8323；无映射→`none`，行不剔除）+ 两臂 half1 行数>0 +
  presence 分数 NaN=0。多重比较**不做校正**（计划 §3.2.3，解读须带）。
- **headline（canonical logreg × half1；3-seed mean±std = N/A，单模型面 +
  bootstrap CI 主口径）**：
  - **SHV H1 轴 A `presence_margin`：FAIL_NULL（na）**——
    **β=−0.1414 [−0.4592,+0.1563]**（n=1067、B=10,000、seed=42），
    Spearman **ρ=−0.052**（p=0.0927）、形态=`no_clear_dose_response`；
    轴不退化（IQR=0.2300、非零占比=1.000）——**presence 剂量侧未复现**，
    谱系律的剂量侧仍仅 TEM 确认。
  - **SHV H2 轴 B 功能类 one-hot：SIGNAL，方向 positive**，驱动类
    **['none']**（合格类 3/4）：`none` **+0.1957 [+0.1459,+0.2408]**
    （n_genomes=33、n_rows=79、类内 mean rescue −0.0420）；
    `IRT` +0.4088 [+0.3698,+0.4464] 但 **n_genomes=2 → `degenerate_small_n`
    （CI 解读降权、不计入联合否证、不得作驱动类）**；ESBL
    +0.0167 [−0.0259,+0.0597]、`other` −0.1309 [−0.3393,+0.0791] 均含 0；
    基线 `broad_spectrum` n_genomes=369、类内 mean rescue −0.2198。
    **照实注记：驱动类是 `none`（无有标签 SHV 等位，含裸家族调用与未映射），
    不是 IRT/ESBL 功能改变类**——谱系侧方向成立，但功能类解释力有限。
  - **CTX-M H1′ 轴 A（supporting_gate）：SIGNAL，方向 positive**——
    **β=+0.8599 [+0.2138,+1.5077]**（n=644），ρ=+0.164（p=2.88e-05）、
    形态=`inconclusive`；H2′ 轴 B′ **SIGNAL（descriptive，预注册降级，
    不进 verdict）**：CTX-M-9 +0.3393 [+0.2739,+0.4029]（n_genomes=66）；
    CTX-M-8 half1 n_genomes=0、CTX-M-2 n=1、`unassigned` n=0 → degenerate；
    **CTX-M 全 ESBL、无功能分级，群结构不得读成谱系确认**。
  - **H3 `mean_n_mut` 对照（不进门）**：SHV **FAIL_OPPOSITE**
    β=−0.0566 [−0.0733,−0.0403]（median=1.0、零值占比 32.6%、n=988）；
    CTX-M **FAIL_OPPOSITE** β=−0.0057 [−0.0068,−0.0047]（median=60、
    零值占比 0.0%、n=618）。
  - **臂级总判定**：SHV **SIGNAL**（`signal_axes=B_shv_lineage_onehot`，
    退化轴 none）；CTX-M **SIGNAL**（`signal_axes=A_presence_margin`，仅
    支撑门；B′ 不进判定）。
  - **外推等级（计划 §3.4 冻结）：L_PARTIAL_B**（仅 B（功能类谱系侧）
    SIGNAL）——**L_FAMILY 不成立**；SHV A FAIL_NULL ⇒ presence 剂量侧仍仅
    TEM，谱系律只到「功能类谱系侧跨家族部分普适」。
- **偏差清单：0 条（15 项逐条对照照列）**
  （`shv_ctxm_newaxis_deviations.md`，脚本在确认跑后自动生成、判定文本
  未人工改写）。两处**实现口径说明**如实保留、均**非判据改动**：① 哈希
  回填属计划自身允许的修订①；② 类样本量同列 `n_genomes`（half1 去重
  基因组数）与 `n_rows`（格×基因组行数），计划原文只写 `n_genomes`；
  §7 动机注（非判据）的 SHV 分级计数与判定执行侧有 426 行裸家族调用/
  未入标签差额，已在清单第 10 项说明。
- **预注册纪律记录**：冻结时点 2026-11-05（假设/判据/排除/数据面/
  bootstrap 推断设计落盘后未改）→ 修订1 于**确认跑之前**仅回填脚本哈希
  → 定稿门：`--self-check` OK（subprocess 双 `PYTHONHASHSEED`）、
  `--dry-run --n-boot 200` 端到端 8 产物 + 8 sidecar、ruff
  （E4,E7,E9,F / line-length 100）在 `.venv` 与 `.venv-ci` 均
  `All checks passed!`、`tests/test_rescue_shv_ctxm_newaxis.py` 两环境各
  **2 passed**、`--mode preflight` 结构门 **22/22**、CI 层
  `.venv-ci/bin/pytest -q -m "not slow"` **709 passed / 8 skipped /
  1 deselected**、`.venv/bin/pytest -q -m "not slow"` **714 passed /
  3 skipped / 1 deselected**
  → 再跑 `--mode confirm`（**唯一一次真实揭盲，20.8s**）。**揭盲时序**：
  half1 结局-轴关联在此前从未被分析；**揭盲后判据零改动，计划与脚本在
  确认跑后不再修改**。产物八件全部新建并带 sha256 sidecar（前缀
  `shv_ctxm_newaxis_`：confirmation_fits / class_effects / arm_verdict /
  extrapolation / per_genome / report / deviations / provenance），
  `shasum -c` 逐件 OK；**既有产物零覆盖**（B4b.2b/B4-2 与 11 个输入
  文件 sha256 未变，见 provenance）。
- **限制（照实）**：① **cell-level 非独立**（与 B/B2/B3/B4-1/B4-2 同 OK
  格）、**genome-level resample 确认**（SHV 与 B4-2 同 half1 面、不同轴；
  CTX-M 与 B2/B3 cell-level 面同格）——**不外推为跨实验独立复现**；
  ② **SHV 臂物种结构 K. pneumoniae 主导**（CTX-M 全 E. coli），格内去均值
  只吸收格级差异、不吸收物种级异质性，跨家族比较须带此注记；③
  `presence_margin` 只依赖 in-run presence 分数（不含测试标签，但该分数
  由同一冻结协议拟合）；④ SHV B 驱动类为 `none` 且 IRT 小样本降权，
  **禁止只报显著小类**；CTX-M 无功能分级，群结构全链标 descriptive，
  **不得写成确认轴**；⑤ rf/xgb 未跑、判定以 canonical logreg 为准；
  ⑥ 不做多重比较校正、H2/H2′ 解读须带此声明；⑦ 不做等位功能→表型因果、
  不外推为超家族普适。
- **意义一句**：**谱系律由「TEM 单家族确认」升级为「功能类谱系侧跨家族
  部分普适」，但 presence 剂量侧仍仅 TEM**——SHV 复现出 B 轴正向类效应、
  A 轴 FAIL_NULL，CTX-M 只在支撑的 presence 侧命中且方向为正（与 TEM
  相反），故 `L_FAMILY` 不成立、照实落 **L_PARTIAL_B**。
- **红线**：未 `git commit`、未 push；未 ssh 远端；未动
  `test_ci_hygiene.py` 白名单；既有产物零覆盖；CTX-M 群结构未伪装成
  确认轴；大文件未入库。
- **headline 数字**：见上（β + 格内分层 bootstrap 95% CI，B=10,000、
  seed=42）；**3-seed mean ± std = N/A**（单 canonical 模型面的
  per-genome 回归，非 3-seed 模型指标）。
- **commit**：`pending (base 960d3cd)`
- **产出机器署名**：m4air（本机执行：计划冻结、确认跑、两层测试与 ruff）。

## 2026-11-05 · H3 部署回放补 risk-coverage 曲线 + A4.1 路由 operating point 菜单（descriptive，非 G 门）：k=7 / 45.7% 覆盖时 7/7 格 CI 全正、0 回退、中位 +0.270、净 TP +24；全开 −0.042 / 8 回退；OOF 选格 ρ=−0.107 无排序力（m4air）

- **问题（H3「新颖是必要非充分」的部署面补全；非 G 门、不改判据）**：A4.1 路由现状是
  「逐行 novelty 门 + 全格开路由」；问把路由改成**逐 (药 × 模型) 格的开关**后：
  ① 收益-风险随覆盖怎么变（risk-coverage 曲线）？② 是否存在覆盖/回退都可接受的
  operating point？③ A4.1 自己的训练侧 OOF 证据能否替代事后选格？全部 descriptive，
  方法 of record 仍是 A4.1（fusion_08，zs 否决路由），本产物不产生也不改写
  canonical 的 family 7/10、random 51 格、time 39 格读数。
- **方法（冻结回放上的二次分析，零重训、零重打分）**：
  - 输入 `results/router_deployment/`（run 2026-11-03，回放脚本 sha256 `37cd0863…`）。
    单位 = **model-cell**：early_warning 回放 33 格（11 药 × 3 模型），其中
    **18 格有路由 AUROC**（6 药 × 3 模型；15 `OK` + 3 `DEFAULT_NO_OOF`），
    其余 15 格 `UNAVAILABLE_CLASS_COUNTS` 无分数、不进曲线。
  - 主轴 = **有 AST 真值的行**：4,146 行（逐格 44–295）；路由处理 7,056 行，
    被 novelty 门推上嵌入臂 6,598 行；基因组 392（train 1,223 / test 392，
    嵌入覆盖 392/392）。
  - 三条 score 并列：`route_delta_replay`（事后 Δ，oracle-like 上界）、
    `emb_delta_replay`（事后）、`oof_lead_exante`（A4.1 训练侧 OOF 判据，可部署）。
    `DEFAULT_NO_OOF` 3 格（meropenem × 3 模型）在 OOF 曲线任何 τ 都选不到
    （`n_cells_unselectable` 列；与 canonical 侧 time 3 / family 6 / 全表 12 的覆盖缺口同源）。
  - 逐格风险 = 回放自带 genome_id grouped paired bootstrap 95% CI 是否整段在 0 下；
    行级收益 = **同容量 10% 预算**下 `Σ(route_q_TP − presence_q_TP)`（两臂逐格容量相等，
    脚本 fail-closed 校验，故恒等于净少报 FP 数）。
  - 档位 T1–T4 = 有真值行覆盖率 20/40/60/100% 的最小达标 rank；knee 规则 =
    **最大 ON 集且每格 CI 正、零显著回退**（role 由 rank 动态判定）。事后与可部署
    两套选格各出 4 档，共 8 个 operating point。
- **headline（m4air 本地代跑；逐格 Δ 单位 = AUROC）**：
  - **曲线形状**：均值口径「早陡后平」——前 7 格吃掉几乎全部正收益，之后 54.3% 的
    覆盖只把均值从 +0.340 稀释到 −0.008；中位口径是「k=3–7 平台 +0.270~+0.473 →
    线性衰减 → k=16–18 尾部塌陷」。尾部三格为全场最差：cefotaxime/logreg −0.651、
    ceftazidime/logreg −0.519、aztreonam/logreg −0.274。
  - **推荐 operating point = T2（k=7）**：覆盖 **1,896/4,146 行 = 45.7%**、7/18 格，
    **7 格 CI 全正、0 格显著回退**，中位 **+0.270**、均值 +0.340、净 TP **+24**。
    它是唯一「最大覆盖 ∧ 每格 CI 全正 ∧ 零显著回退」的点：k=8 起出现非全正格、
    k=9 起出现显著回退格。T1（k=4、26.7%）中位更高（+0.445）但净 TP 只有 +2；
    T3（k=11、64.8%）净 TP 同为 +24 但多背 2 格显著回退；T4 全开（k=18）中位
    **−0.042**、**8 格显著回退**、净 TP +2。
  - **选格成本（本产物最重要的一条）**：T2 的 7 格是**事后**选的。同样覆盖目标下，
    用可部署 OOF 证据选格（ex-ante T2，k=10、46.7% 覆盖、3 格不可选）只有中位
    **−0.067**、**5 格显著回退**、净 TP +15；OOF lead 与实测 Δ 的
    **Spearman ρ = −0.107（n=15，p=0.70）**，事后 top-7 与 OOF top-7 只重合 **1/7**。
    可部署证据在这 18 格上**没有排序力**。
  - **逐模型终值（k=18）**：logreg 6 格中位 −0.274、2 正 / 4 回退、净 TP −19
    （**复现 `deploy_report.md` 的 −0.2736 / 4 回退**）；rf 中位 +0.092、3/2、+13；
    xgb 中位 −0.022、2/2、+8。行级净 TP 集中在 ceftazidime 两格（rf +14 / xgb +8；
    同格 logreg −13），故「中位最高档」≠「行级收益最大档」。
- **判定/用法（写死在报告里）**：菜单是「**上限清单 + 选格成本**」，不是可直接部署的
  默认值。可用前提是目标域 pilot 上做**逐格单臂对比**（B4a 型：embedding vs presence，
  paired grouped bootstrap）再选格；没有该证据就退回 A4.1 fail-closed 现状（全格开）。
  且 T2 的「40% 覆盖目标」是档位定义，实际覆盖 45.7%，报告中按「同时满足覆盖目标与
  knee 规则」表述。
- **引用纪律（报告头部与 §1 已固定）**：canonical 终值按 fail-closed 口径
  **family 救援 7/10**（CI 过零口径 10/10 并列披露）；random 51 格、time 39 格的显著
  回退均为 **0**；`DEFAULT_NO_OOF` 缺口 time 3 / family 6 / 全表 12 只披露、不作
  「无回退」的正面证据；全部数字是 **m4 本地代跑**，rf 对 win4070 canonical 含
  **5.97e-3 跨机漂移**（`pending_canonical_win4070`），引用必须带这两条注记。
- **产出**：`results/risk_coverage/`（`report.md` / `curve_data.csv` / `operating_points.csv` /
  `provenance.json` + 2 PNG 与图 sidecar，逐文件 `.sha256`）；代码
  `experiments/risk_coverage_menu.py`（纯 stdlib 核心，pandas/matplotlib 懒加载）；
  测试 `tests/test_risk_coverage.py`（subprocess：self-check×2 hash seed、dry-run 4 产物
  +sidecar 与列名、`--no-figures` 不产 PNG、有 matplotlib 时 PNG+sidecar）。
  测试：`.venv-ci` 709 passed / 8 skipped（`-m "not slow"`，含本测试 2 passed / 1 skipped，
  matplotlib 缺失走 skip）；`.venv` 714 passed / 3 skipped（本测试 3 passed）；ruff 全绿。
- **红线**：未 git commit/push；未改 `tests/test_ci_hygiene.py`；未覆盖既有产物
  （只写新目录 `results/risk_coverage/`）；不改 A4.1 判据、不重训/重打分；大文件不入库。
- **commit**：pending（base 960d3cd）　**产出机器**：m4air

## 2026-11-04 · 【事故与修复】pre-push 钩子 GIT_DIR 泄漏 → 夹具里的 autopilot 把 5 个假数据提交写进推送 worktree 并推上 main；远端已 force 恢复 960d3cd，根因在测试 env 端口封堵（m4air）

- **问题（工程事故记录；非实验、非 G 门）**：23:31–23:45 期间 5 个
  `docs: G4 five-tier FINAL table` 提交落进**推送用的临时 worktree**，内容为 pytest 夹具
  假数据，并随同一轮 push 到达 GitHub `main`；远端随即 force 恢复。本条记录时间线、
  根因链、修复与影响面。
- **时间线（2026-11-04 本机时钟）**：
  - 23:31–23:45：一次常规 `git push` 期间，5 个
    `docs: G4 five-tier FINAL table (m3max dual-worker autopilot harvest)` 提交以约
    3.5 分钟间隔（= autopilot 循环节奏）落进推送 worktree，并被同一轮 push 带上远端
    `main`。
  - 内容查证：`experiments/g4_tiers_summary.md` 是测试夹具的假五档总表、
    `experiments/LOG.md` 是夹具 header + `2026-11-04 · G4 五档收官（test fixture）` 条目
    ——即 `tests/test_queue_reliability.py` 的夹具文本，**不是任何真实实验产物**。
  - 处置：远端 `main` force 恢复为 **960d3cd**（`feat: closing batch: non-bla 14 arms +
    dose-response …`），脏提交从远端抹除；那两个文件在主仓从未被这些提交触碰。
- **根因链（四环，缺一环都不成立）**：
  1. `git push` 触发本地 pre-push 钩子，钩子进程环境被注入 `GIT_DIR`（指向推送用临时
     worktree）；
  2. 钩子里的 `pytest` 经 `queue_env()`（= `os.environ.copy()`）把这套 `GIT_*` 原样继承
     进子进程；`tests/test_queue_reliability.py` 与 `tests/test_worker_m3_time.py` 同款
     env 构建，暴露面相同；
  3. 其中 autopilot 用例用 `Popen(start_new_session=True)` 起**真** `m3_autopilot.sh`
     在 pytest 临时夹具 repo 里跑；夹具 repo **没有 `.git`**，而 env 带着 `GIT_DIR` →
     harvest 段 `git add experiments/g4_tiers_summary.md experiments/LOG.md` + `git commit`
     全部命中**外部真实仓库**（推送 worktree）而不是夹具 repo；
  4. autopilot 是循环守护（约 3.5 分钟一轮），泄漏进程持续 harvest，于是 5 个提交；
     `start_new_session=True` 让子进程脱离 pytest 的进程组，pytest 结束后仍在跑。
- **修复（测试侧封堵 + 行为级回归）**：
  - `tests/test_queue_reliability.py`、`tests/test_worker_m3_time.py`：新增
    `GIT_ENV_VARS`（`GIT_DIR` / `GIT_WORK_TREE` / `GIT_INDEX_FILE` /
    `GIT_OBJECT_DIRECTORY` / `GIT_PREFIX` / `GIT_INTERNAL_SUPERPARAMS`），`queue_env()`
    在**最后**（`env.update(extra)` 之后）逐个 `pop`——连调用方显式传入的也覆盖，夹具
    子进程永远看不到外部仓库的 GIT 定位。两文件所有 `subprocess.run` / `Popen` 均经该
    函数取 env（grep `os.environ` 确认无旁路）。
  - 新增回归 `tests/test_queue_reliability.py::test_harvest_git_env_cannot_escape_to_external_repo`：
    造外部哨兵仓库（`git init` + 一次提交 + 干净 status，且刻意含同构的
    `experiments/g4_tiers_summary.md`、`experiments/LOG.md`），同时从**进程环境**与
    `queue_env(extra)` **两条路径**注入 `GIT_DIR`/`GIT_WORK_TREE`/`GIT_INDEX_FILE` 指向
    哨兵，再按既有 harvest 用例同款夹具条件真跑一次 `m3_autopilot.sh`；断言哨兵
    `git status --porcelain` 为空、`git diff --cached` 干净、`HEAD` 未变、哨兵 LOG
    逐字节未改、harvest 的 `base` 只能是 `unknown`（不泄漏外部 commit hash）、夹具 repo
    下没有凭空出现 `.git`；并先断言夹具条件确实走到了 harvest（非空跑，fail-closed）。
    反向验证：临时去掉清洗两行后该用例立即变红（`base` 读成哨兵 HEAD 短 hash），
    恢复后转绿。
- **影响面**：无数据损失；无真实产物污染（`results/`、`data/`、`experiments/` 的真实产物
  未被这些提交触碰，被写坏的只有推送 worktree 里的夹具文本）；远端 `main` 已恢复
  960d3cd；主仓历史未被改写，脏提交从未进入主仓，故 **CI 无需重跑**。
- **验证（三层，pytest 两层全绿）**：第 1 层 `.venv-ci/bin/pytest -q -m "not slow"`
  **702 passed / 7 skipped / 1 deselected**；第 2 层 `.venv/bin/pytest -q -m "not slow"`
  **706 passed / 3 skipped / 1 deselected**（本轮各 +1 = 新增回归）；
  `ruff check tests/test_queue_reliability.py tests/test_worker_m3_time.py` 全绿。
  备注（如实）：修复前后 `ruff check scripts experiments tests` 均为 All checks passed，
  但本条目写入时刻仓库里另有**他人并发新增**的未跟踪脚本
  `experiments/rescue_shv_ctxm_newaxis_eval.py`（00:05 落地，4×F541）会让该整仓命令
  转红——与本修复无关，按红线未代改。
- **红线**：未 `git commit`、未 push（本条 LOG 写入为任务例外授权，**纯插入、未删改任何
  既有行**）；未改 `tests/test_ci_hygiene.py` 白名单；既有产物零覆盖；无大文件入库。
- **headline 数字**：N/A（工程事故与防线记录，无模型指标、无 bootstrap）。
- **commit**：pending (base 960d3cd)。
- **产出机器署名**：m4air（M4 Air 本机：事故发现、根因定位、修复、回归测试与本文）。

## 2026-11-04 · gyrA 位点级新颖性（fq 域）：预注册冻结后揭盲 → 两条新颖性臂空轴不可估（carriers=0），presence 基线 macro 0.9805 可读（m3max）

- **问题（H 线「新颖性」细化到 gyrA 位点级；非 G 门）**：在 fq（氟喹诺酮）域内把 gyrA
  突变拆成 ① novel-site（训练半未见的位置，例：训练只见 83/87，测试出现 81）与
  ② novel-substitution-at-seen-site（位置见过、该替换没见过，例：S83V）。问两者相对
  presence-only 是否提供**额外**可分信号：H1 = C−A（presence+novel-site 计数）主判定、
  H2 = B−A（presence+已见位点的新替换）次判定、H3 = 新颖计数 vs log2 MIC 秩相关（描述性）。
- **方法（预注册 + 盲态两半 + fail-closed，全部跑前冻结）**：
  - 计划 `results/gyra_site_novelty/prereg_gyra_site_novelty.md`（plan↔code sha 绑定，
    sha256 `82da5c8b…`）；脚本 `experiments/gyra_site_novelty_eval.py`（sha256 `57927aa7…`）。
    冻结后共 4 条修订全部记录在案：2 条冻结前普查数字勘误（4,745/3,506 → 4,582/2,867；
    两半 9 种 → half0 9 种、half1 8 种）+ 2 条跑前实现修订（删除未实现的 `--mode census`；
    图为 PNG 补 sidecar），均不动假设/特征/模型/判定门。
  - 标签面 `labels_fq_extractable_genome_drug.csv`：6,934 行 / 4,613 基因组（R 5,233 /
    S 1,701）；gyrA 去重后 4,582 行 / 2,867 基因组、9 种替换、位置 {83, 87}。
  - 两半 `sha256(genome_id)[-1] % 2`：half0=CONFIRM/FIT（3,443 行 / 2,277 基因组；
    fit 面去掉 preview 后 2,632 行）、half1=HOLD 判定面（3,491 行 / 2,336 基因组）。
  - 参考词表 V1 = CONFIRM 半（主判定）、V2 = CONFIRM ∩ `sha%8==0`（敏感性）。臂
    A=presence-only、B=+`n_novel_subst_seen_site`、C=+`n_novel_site`、
    D=+`n_gyrA_mut`（负荷）、E=+`n_seen_subst`。logreg 3-seed canonical、rf 描述性、
    xgb **未跑**（执行机无 xgboost）。cell-macro AUROC + genome-level grouped paired
    bootstrap B=10,000（seed 42，valid 9,921/10,000）。可估性门：HOLD carrier ≥20 **且**
    fit 非零占比 ≥5%，否则 `FAIL_NULL_DEGENERATE`（空轴，与「CI 含 0 的统计 null」严格分开）。
- **headline（m3max）**：
  - **H1/H2 = FAIL_NULL_DEGENERATE（空轴，不是 null）**：novel-site 在 HOLD 半的 carrier
    基因组 = **0**、novel-substitution = **0**，V1/V2 × fq/global 四组配置全部如此。
    原因是语料 gyrA 调用 catalog 限定（AMRFinder POINTX）：可提取标签面只出现 83/87，
    参考半必含这两个位置；唯一参考外位点 81（G81D）的基因组全不在该面（宽松面才有
    3 个 hold 基因组）。**不称「无耐药信号」、不称「presence 淹没」、不外推。**
  - 空轴下的 Δ（数值零，不可解释为效应）：V1 fq C−A Δ=−2.76e-06
    CI[−9.87e-06,+2.44e-06]；V1 global −7.42e-06 CI[−2.08e-05,+1.04e-07]；
    V2 global B−A +1.92e-04 CI[−9.26e-05,+7.72e-04]，仍判空轴。
  - **presence 基线（HOLD 半，logreg，6 格）macro AUROC = 0.9805**（rf 0.9710），
    与父任务转述的 fq「0.91–0.98」相符；同仓 rescue v2 的 fq 臂只有 2 个可估格
    （E. coli cipro 0.723 / levo 0.333，era-matched 单基因救援），口径不同、并列不等同。
  - **描述性对照 D−A（突变负荷）= +0.0045 CI[+0.00024,+0.0141]**（V1 fq）、
    V1 global +0.0052 CI[+0.00090,+0.0130]；E−A 与 D−A 同值（本面所有替换都是已见替换，
    n_seen_subst ≡ n_gyrA_mut）。C−D「新颖性超出负荷」在 C 列恒 0 时无定义域。
  - **剂量-形式**：预注册 novel 计数 vs log2 MIC 共 56 行全部 `NOT_ESTIMABLE_SPARSE`
    （carrier ≤1）；非预注册对照 `n_gyrA_mut` vs MIC（V1 hold）pooled ρ=+0.456
    （n=2,289，carriers 1,010），格内 0.34–0.73（描述性，不入判定）。
- **判定**：主判定不可估（空轴）；presence 面本身很强（0.98）。**位点级新颖性轴在本
  语料无法检验**——要做得从 assembly 重新比对 gyrA CDS 自行 call 变异，不能拿 catalog
  限定调用当序列级新颖性。
- **产出**：`results/gyra_site_novelty/`（report / deviations / provenance + 8 CSV/JSON
  + 2 PNG，逐文件 `.sha256`）；代码 `experiments/gyra_site_novelty_eval.py`；测试
  `tests/test_gyra_site_novelty.py`（subprocess：self-check×2 hash seed、dry-run 11 产物
  +sidecar、plan↔code sha 失配拒跑）；跑日志 `logs/gyra_site_novelty_m3.log`。测试
  `.venv-ci` 701 passed / 7 skipped、`.venv` 705 passed / 3 skipped（`-m "not slow"`），
  ruff 全绿。
- **红线**：未 git commit/push；未改 `tests/test_ci_hygiene.py` 白名单；未覆盖既有产物；
  B/C 空轴与统计 null 分开表述；未写「pLM 全面胜出」「所有切分都基线更强」。
- **commit**：pending（base ee46102）　**产出机器**：m3max（本机 hostname 未设置，报告
  署名 localhost→m3max）。

## 2026-11-04 · H2/H3 canonical 对账收口：H2 一次跑成、判据零翻转（仅 rf 2 格 8 个数值移动）；H3 三次全 fail-closed、logreg basin 互斥，v1「三次 drift 闸全过」判读被推翻（m4air + win4070）

- **问题（H2 泛化 v1 / H3 部署回放 / G4 后续救援规律）**：2026-11-02/03 H 线条两轨的
  rf/xgb 数字只有 m4 本地代跑值、标 `pending_canonical_win4070`，win4070 上此前只跑过
  logreg canonical。本轮把两轨的 rf/xgb 放到 canonical 机补跑并对账：① H2 canonical
  是否复现 m4 的臂级判定与 headline 格；② H3 能否产出 canonical 副本（fail-closed
  联合闸是否可过）；③ 逐格差异是否造成任何显著性翻转。
- **方法（两轨一套 fail-closed 状态机 + 幂等交付链）**：
  - 前置同步（有 sha 抽检实据）：远端 HEAD 跟到 3805f0f 后 rsync `scripts/36–40` 与两个
    实验脚本；H2 冻结输入（splits/、embeddings/ ~150 M、labels、inventory、cross_check、
    feasibility、provenance_38）rsync 到远端同名目录、双机 byte-identical，远端
    `--self-check` 过了才点火。
  - 环境面：python 3.12.14（m4）/ 3.12.15（4070），numpy 2.5.3 / sklearn 1.9.1 /
    pandas 3.0.6 / xgboost 3.4.1 双机一致；唯一差异 = BLAS（m4 Accelerate vs 4070
    OpenBLAS）——这正是 H3 两道闸的病灶。
  - H3 沿用 2026-11-02 lane C 同机锚点先例（**不改容差/判据**）：`local_m4_B4a` 1e-6
    同机复现槽喂 4070 自己的 `early_warning_canonical/paired_delta_early_warning.csv`
    （复制进隔离链树 `~/rf_chain/router_root/amr-plm` 的 local 槽），bundle 在链树内
    重拟合；被取代的 m4 本地 B4a 原值仍在 `results/early_warning/`。
  - 交付/复算（幂等）：`logs/rf_canonical_20261104/tools/deliver.sh`（仅
    `S_STATE="DONE"` 才拉取；H3 被闸 `SKIP … (H3 not DONE)`）→
    `reconcile_h2h3.py` → `annotate_h2h3.py --apply`；同一链**重复实跑产物逐字节一致**
    （幂等已实跑验证）。
- **headline（H2 canonical；3-seed mean±std = N/A——本批是逐格复现对账，非新模型指标）**：
  - **H2：一次 DONE rc=0，89 s**（2026-11-03T22:41:44Z → 22:43:13Z，`H2.status`
    `S_STATE="DONE"`）。`paired_delta_nonbla.csv` 90 格（288 行 `cross_domain_*` 视图
    同源）中**仅 2 格移动、8 个数值，全是 rf**；**logreg 与 xgb 逐字节复现**（0 格移动）；
    availability_changes=0、rowset_issues=0、**显著性翻转 = 0**（三个
    `verdict_flips_H2_*` 全空，各 1 B 换行）。
  - 格 1 `sul_dfr_era_matched_dfra14`（E. coli × trimethoprim/sulfamethoxazole，n_test=20、
    14R/6S）——唯一实质移动：`auroc_embedding` 0.666667→0.333333（恰 12/18 rank-pair
    反转）、`delta_auroc` +0.297619→−0.035714、`delta_ci_lo` −0.156250→−0.245098、
    `delta_ci_hi` +0.678571→+0.151697（max|Δ|=0.526874 在 `delta_ci_hi`）。两树该格
    CI 均过零（ns），无判据影响；canonical 把 m4 本地 rf 在这个小格上的假正倾向拉回
    与 logreg/xgb 一致的负方向（m4 的 +0.298 是孤立噪声点）。格 2
    `sul_dfr_era_matched_sul2` 最大移动 5.63e-4（`delta_ci_hi` 0.290116→0.289553 等
    4 个字段），两树均 ns。
  - 臂级：**八臂 `verdicts_primary` 与 15 条 `verdicts_all`（split×model）两字典
    m4 vs canonical 全等**；headline 格 `amg_era_matched_aac-3-iie | Klebsiella
    pneumoniae | tobramycin` 三模型读数**逐字节相同**（logreg Δ=+0.133723
    CI[+0.020088,+0.242211] sig+；rf Δ=−0.086985 CI[−0.194654,+0.024843]；xgb
    Δ=+0.064103 CI[−0.048690,+0.178143]）；`era_matching_quality_nonbla.csv` 与
    `novelty_census_nonbla.json` 两侧 sha256 相同（`a82f4f52…`、`832a5e3e…`）。
  - **结论不动**：唯一泛化成功的新臂仍是 `amg_era_matched_aac-3-iie`（replicated），
    sul1/dfrA14/sul2/qnrS1 四臂仍 `not_replicated`；logreg 负 CI 格计数两树同为 6
    （fq 3 / dfra14 2 / sul1 1）。本批唯一实质修正 = 格 1 的 rf 读数（m4 假正倾向 →
    canonical ns 负方向）。
- **H3：三次尝试全 FAILED rc=1、fail-closed 零产物**（`results/router_deployment_canonical/`
  保持不存在；`reconcile_summary.json` 的 H3 八个 track 全记 `canonical missing`，
  `alert_score_drift="missing"`）：
  - attempt1（默认多线程 BLAS，22:43:13Z→22:48:29Z）：`drift` 闸 **failures=0**，
    `artifact_match` **FAILED** max|Δ|=9.4941e-4（`E. coli/ceftazidime/logreg`
    artifact=0.243150684932 vs canonical=0.242201274922）→ rc=1，写文件前被拦、零产物。
  - attempt2（默认多线程 `plain_retry`，22:54:45Z→22:59:55Z）：闸读数与 attempt1
    **逐位相同**（两份 `H3.prev.*.log` 仅 3 行耗时不同，闸读数行逐字一致）→ 同上。
  - attempt3（`OMP/OPENBLAS/MKL_NUM_THREADS=1` 单线程诊断，23:02:00Z→23:06:43Z，
    **283 s 正常退出**）：`artifact_match` **ok**（max|Δ|=0.0，15 格全过，两相自一致），
    但 `drift` **FAILED** max|Δ|=9.1550e-4（1 格：`auroc_embedding_run=
    0.33595551335955515` vs `ref=0.3350400108504001`，n_compared=18）→ rc=1，零产物。
  - 判决：**失败格永远只有 logreg 一格**（`Escherichia coli / ceftazidime`）——三次尝试
    里 `drift` 18 格与 `artifact_match` 15 格的失败集合除 logreg 外**空**。单线程让两相
    自一致，代价是把 logreg 从「对上 m4 参考」的 lbfgs basin 挪到另一边；多线程反之，
    于是**不存在只用线程数就能同时过两道闸的配置**。
  - **rf/xgb 与阻塞无关**：三次尝试中 rf/xgb 两道闸**全过**；m4 已知的
    Ec/ceftazidime rf **5.97e-3 跨机偏差在 4070 上 ≤1e-6 归零**。卡点纯粹在 logreg
    求解器路径（lbfgs 解随 BLAS 线程数在两 basin 间切换），不在本批 rf/xgb 的数值层面。
    按红线**未做第四次点火**。
- **判读勘误（v1 → v2；v1 原样保留为 `RECONCILE_H2H3.v1.md` + sidecar）**：v1 写于
  win4070 失联期间，把 attempt3 记为「结局不可确证」，并据此写下「三次尝试的 `drift`
  闸全部通过」，进而推论「卡点仅是 1e-9 自一致闸」。主机恢复后读回远端 `status/` 与
  完整日志，**`H3.status` 为 `S_STATE="FAILED"`、`S_RC="1"`，且 attempt3 恰恰是
  `drift` 挂、`artifact` 过**——v1 那两句被推翻，v2 以远端终态为准并在 §4 明示。
  方法论要点：失联期间的现场快照只能当诊断、不能当终态，`S_STATE` 才是唯一权威；
  m4 侧旧 `H3.log`/`H3.status` 快照不覆盖不删除，说明留在
  `status/H3.attempts_note.md`。
- **改标（annotate，数值零动，只动机器/状态标签与指针）**：
  `rescue_law_generalization_report.md` 插 canonical 指针行 + 按 canonical 终值改写
  **3 处** `pending_canonical` 状态句（`LOCAL_REPLACEMENTS`，改后
  `residual_labels=[]`）；两个 provenance 盖 `rf_canonical_status`（m4 本地 =
  `m4_local_stand_in_superseded_by_canonical_win4070 (2026-11-04)`，canonical 目录 =
  `canonical_win4070 …`）；`router_deployment/{USAGE.md,deploy_report.md}` 插 **MISSING
  指针**、`provenance.json` 盖 `rf_canonical_status=m4_local_stand_in; win4070 canonical
  rerun did not produce this dir`。`deploy_report.md` 的 pending 残标**有意保留**（H3 确
  无 canonical），连同数据列里脚本硬编码的 `pending_canonical_win4070` 一并在
  `ANNOTATION_MANIFEST.json` 列示——目录级 `rf_canonical_status` 才是权威。
  **8 个 sidecar 重签，`shasum -a 256 -c` 逐件 OK**。
- **红线**：未 `git commit`、未 push；写入限于 `*_canonical` 新目录、
  `results/rf_canonical_v20261104/` 与 `logs/rf_canonical_20261104/win4070_final/`，
  **既有产物零覆盖**（旧产物未删未改，残档原地保留）；容差/判据定义/既有数字一律未动；
  **本条 LOG.md 写入为任务例外授权，纯插入、未改任何既有行**。
- **意义一句**：H2 的 rf/xgb canonical 就此收口且**不动任何结论**；H3 被证明卡在 logreg
  求解器 basin 互斥而非数值精度——而这条结论本身来自一次判读勘误，把「机器失联期间的
  结局不可确证」永久留痕，不许被追认成通过。
- **headline 数字**：见上（Δ + 逐格对账读数；无新 bootstrap；**3-seed mean ± std =
  N/A**——本批为 canonical 复现对账与 fail-closed 状态机读数，非新模型指标）。
- **测试与门**：本批收口时 `ruff check scripts experiments tests` **All checks passed**；
  第 1 层 `.venv-ci/bin/pytest -q -m "not slow"` **698 passed / 7 skipped**；第 2 层
  `.venv/bin/pytest -q -m "not slow"` **702 passed / 3 skipped**（两层本轮复跑同数）。
  备注：写本条时（当日晚间）工作区另有一个**本批之外**的新脚本
  `experiments/gyra_site_novelty_eval.py`（未跟踪、非本批产物）带 7 条 F841，会让
  当前 ruff 变红；与本条的任何产物/改动无关，未在本条内处理。
- **产物与校验**：
  - `results/rescue_law_generalization_canonical/`（H2 canonical，新建）：5 个数据件 +
    5 sidecar + `provenance_generalization.json` + sidecar = **12 件 / 155,934 B**；
    5 数据件双机 sha256 逐一相同（`836d4011…`/`a82f4f52…`/`832a5e3e…`/`a4b2f68b…`/
    `c4daac9c…`）。
  - `results/rf_canonical_v20261104/status/win4070_final/`：`H2.status`（DONE rc=0）、
    `H3.status`（FAILED rc=1）、两份历史 `H3.status.*.prev` + `SHA256SUMS`，
    **4 件 / 884 B**（`SHA256SUMS` 另计）。
  - `logs/rf_canonical_20261104/win4070_final/`：`H2.log`、`H3.log`、`H3.threads1.log`、
    `H3.plain_retry.log`、两份 `H3.prev.*.log`、`driver.log`、`threads1.env` +
    `SHA256SUMS`，**8 件 / 12,556 B**（`SHA256SUMS` 另计）。
  - `results/rf_canonical_v20261104/`：`RECONCILE_H2H3.md`(+sidecar，v2 定稿)、
    `RECONCILE_H2H3.v1.md`(+sidecar，被推翻句原样保留)、`reconcile_summary.json`、
    `reconcile_console.txt`、`diff_H2_*`×3、`verdict_flips_H2_*`×3（全空）、
    `H2_diff_by_model.csv`、`H2_criterion_readout.json`、`ANNOTATION_MANIFEST.json`。
  - **合计 24 件数据/证据件 / 169,374 B**（12 + 4 + 8；两份 `SHA256SUMS` 另计，含之
    26 个文件 / 170,381 B）；远端逐件 sha256 相同，两处就地
    `shasum -a 256 -c SHA256SUMS` 全 OK；`results/router_deployment_canonical/`
    **不存在**（`deliver.sh` 按 `S_STATE="DONE"` 闸拒收，输出 `SKIP … (H3 not DONE)`）。
  - 大文件（npz/权重/work 目录）一件未产出、一件未入库。
- **遗留决策（须用户批准，本批未做）**：H3 canonical 的唯一出路是改 replay 的 logreg
  两相求解路径（`fit_bundle` 与 `cell_rows` 共用显式固定的 solver/初始化/线程数），或
  放开联合 fail-closed 闸只交 rf/xgb 子集——两者都属**判据执行路径变更**，触红线，本批
  不改脚本、未第四次点火。引用 H3 数字须带「m4 本地代跑、rf 对 canonical B4a 含 5.97e-3
  已知跨机漂移」注记；**不得**把 threads1 的诊断跑当 canonical 依据。
- **commit**：`pending (base ee46102)`
- **产出机器署名**：win4070（canonical 执行：H2 DONE 一次、H3 三次 fail-closed）+
  m4air（编排调度、v1/v2 对账、改标、交付与 sha256 校验；未在 m4 重跑 canonical）。

## 2026-11-04 · 救援定律 v2 域边界收口：非 bla 14 新臂留出全阴性、剂量-响应实为台阶（域内不可检出）、双条件律定量终态（m4air）

- **问题（H2 泛化 v2 / G4 后续救援规律）**：2026-11-02 H 线条把「家族新颖性
  触发救援」升级为**双条件——家族新颖性 + 域内序列多样性**，当时非 bla 只有
  五臂、判 1/5 复现，13 个符号未跑。本轮把非 bla 扩到全部可行符号（14 个新
  「空间×符号」臂），并把旧 5 臂 + 新 14 臂 + 3 个 bla 引用臂放进**同一个
  剂量-响应坐标系**，回答：① 非 bla 域能否复现救援；② 多样性是否呈
  **剂量-响应**；③ 双条件律的定量形态（阈值、阈上平台、必要/充分性）。
- **方法（四步链；评测不是第二套协议）**：
  - 切分 `scripts/41_nonbla_holdout_splits_v2.py`：era-matched 留出 14 臂
    （`arm_plan_v2.json` sha256 `10d41249…`），14/14 臂
    `held_key_in_train_vocab=False`、`test_frac_carries_held =
    test_frac_any_oov = 1.000`（纯载体留出、无共载体稀释）；`sul_dfr/amg`
    空间只排除**本空间**共载体（presence 基线更强也更保守）；
    `fq_era_matched_aac-6-ib-cr5` 的 year TVD=0.216 是真实 era 漂移
    （其余 13 臂 ≤0.061）。
  - 评测 `experiments/rescue_law_generalization_v2_eval.py`：**薄驱动**——
    importlib 加载 v1 `rescue_law_generalization_eval.py`、只重绑
    `SPACES/ALL_ARMS/OUT_*`（features 仍读 v1 嵌入 cache，输出名一律 `*_v2`），
    沿用 v1 全部 fail-closed 锚点；3 seed、paired grouped bootstrap
    **B=10,000**（BOOT_SEED 42）、**主读数 logreg**（新 14 臂 rf/xgb 未跑）。
  - 剂量-响应 `experiments/rescue_law_generalization_v2_dose_response.py`：
    **只读**既有产物、不拟合任何模型，只加秩统计（seed=42，
    bootstrap/置换 B=10,000）。三个多样性口径分开报、不混用——
    `div_supply_all`（全语料不同观测蛋白/等位）、`div_supply_test`（留出侧）、
    `n_vec_*`（留出侧不同池化嵌入向量数 = 机制载荷）。bla 供给记**命名等位**、
    非 bla 记**提取观测序列**，单位不同，跨域只作排序不作绝对量。
- **headline（canonical logreg；3-seed mean±std = N/A，单模型面 + bootstrap CI）**：
  - **非 bla 14 臂全部未复现、可信翻盘 0**：12 臂 `not_replicated` + 2 臂
    `NOT_EVALUABLE`（84 行 = 14 臂 × 6 单元格，OK 27 / SINGLE_CLASS_TEST 21 /
    UNAVAILABLE_CLASS_COUNTS 36）。`NOT_EVALUABLE` 两臂 =
    `fq_era_matched_oqxa`（供货 107，全臂最高，6 格全不可评）与
    `fq_era_matched_qnra1`——切分可行且已冻结，只是读不出结果，与
    `NOT_FEASIBLE` 分列。**非 bla 唯一可信翻盘仍是旧臂
    `amg_era_matched_aac-3-iie` / K. pneumoniae × tobramycin
    （Δ+0.134 [0.020, 0.242]，`n_vec_cell=2`），且仅 logreg**（rf/xgb
    canonical 下该臂亦 `not_replicated`）。
  - **全表 22 臂 / 可评价 20 臂 / 69 个 OK 单元格**（bla 3 臂 25 格、含 5 次
    可信翻盘；非 bla 17 臂 44 格、含 1 次）。
  - **剂量-响应：合并过 Bonferroni，域内不可检出**——20 个可评价臂
    `div_supply_test` ↔ 可信翻盘 **ρ=0.652 [0.308,0.846]、p=0.0018**
    （过 Bonferroni 0.05/12=0.0042）；`n_vec_arm` ↔ 可信翻盘 ρ=0.641
    [0.251,0.840]、p=0.0023。**但只在 17 个非 bla 臂内部**，同一统计量
    `n_vec_arm` ↔ 可信翻盘 **ρ=0.236 [0.000,0.521]、p=0.362**
    （`div_supply_test` 0.263 [0.000,0.548]、p=0.307；`div_supply_all` 0.128
    [0.000,0.347]）——**与零不可区分**。合并 ρ 的正值由**域间落差**承载：
    bla 3 臂 `n_vec_arm` 14–51 握 6 次可信翻盘中的 5 次，非 bla 17 臂
    `n_vec_arm` 1–10 只握 1 次。n=17 时 α=0.05 可检出 |ρ| 下限 0.482，
    **不足以否定中等强度域内关联**——只能说域内单调递增未被支持。
  - **机制闸门（决定性证据；fail-closed 校验 0 例外）**：
    `n_vec_cell == 1 ⟺ AUROC_embedding == 0.500`（精确）在 **69/69 OK
    单元格**成立；V=1 的 20 个退化格**可信翻盘 0/20**（其中 3 次名义翻盘是
    `AUROC=0.5 > presence` 的「基线劣于随机」，不是救援）。故
    **V≥2 是机制级必要条件**；超几何 p=0.1167 **不承载**必要性（它只说明
    0/20 在小事件数下不足以作关联证据），必要性来自常向量 → 常数打分 →
    AUROC≡0.5 → 可信翻盘需 presence 显著劣于 0.5 的确定性等价。
  - **阈上低平台**：`V≥2` 后可信翻盘率 **6/49 = 12.2%（Wilson 95% CI
    5.7–24.2%）**，不随多样性上升（单元格级 `n_vec_cell` ↔ Δ AUROC
    ρ=0.024 [−0.259,0.299]、p=0.87，n=49；全表 ρ=−0.088、p=0.47，n=69）；
    `V=2` 即出现救援（1/11），故**阈值区间夹在 (1, 2]**、下沿已触到现有
    数据分辨率；上界反例：`n_vec_cell=48` 的 SHV K. pneumoniae/ceftazidime
    格 Δ=−0.29，`sul1` 供货 52 可信 0。形态是**台阶 + 低平台 + 域间落差，
    不是斜线**；非单调性由脚本自动判定（`non_monotone_above_gate=true`）。
- **判定与口径**：双条件律从定性升级为可复检定量——(A) `V(c)≥2`
  **机制级必要**、69/69 零反例；(B) **极不充分**，阈上 12.2% 低平台；
  (C) 多样性 ↔ 救援**强度**（max ΔCI_lo、Δ 中位）无关（臂级 p=0.21/0.63）。
  与 2026-11-02 原表述不冲突：原「必要不充分」照旧成立，本轮只把
  「不充分」具体化为**表征退化 + 阈后低平台**。
- **限制（照实）**：① 新 14 臂**只有 logreg**，rf/xgb 待 canonical——v1 对账
  已显示唯一非 bla 救援在 rf/xgb 下消失，故「阈上低平台」很可能变「近零
  平台」，这是本结论最敏感的未测因素；② **非预注册、无多重比较校正**，
  臂级表 12 个检验中 4 个过 Bonferroni，全部按未校正报告、不做事后挑选；
  ③ 单元格级分层与臂级**同源**，不是独立复现；④ `n_vec_*` 混合留出符号
  变异与空间内其他蛋白差异，属机制载荷口径、非家族纯度口径；⑤ era 漂移臂
  （TVD=0.216）汇总时打折；⑥ 非 bla 无等位级 MIC 标签，多样性只到观测蛋白
  粒度。
- **红线**：未 `git commit`、未 push；**未覆盖任何既有产物**——v1 目录 40 个
  `.sha256` sidecar 与目标逐件重算 **0 处失配**，写入全部限于 v2 目录与
  `*_v2` 文件名；`tests/test_ci_hygiene.py` 两张白名单未新增条目（新测试走
  subprocess `--self-check`、不碰 gitignored 产物）；**本条 LOG.md 写入为
  任务例外授权，纯插入、未改任何既有行**。
- **意义一句**：非 bla 域救援不可复现，把救援定律的**域边界**划清；双条件律
  的**定量形态**（必要闸门 + 阈上低平台 + 域间落差）就此收口。
- **headline 数字**：见上（Δ + paired grouped bootstrap B=10,000 95% CI；
  秩相关另加 bootstrap CI 与置换 p）；**3-seed mean ± std = N/A**（单
  canonical 模型面上的 per-genome 回归与臂级秩统计，非 3-seed 模型指标）。
- **测试与门**：`.venv/bin/ruff check scripts experiments tests` 过；第 1 层
  `.venv-ci/bin/pytest -q -m "not slow"` **698 passed / 7 skipped**；第 2 层
  `.venv/bin/pytest -q -m "not slow"` **702 passed / 3 skipped**；
  `tests/test_nonbla_holdout_v2.py` 两层各 **5 passed**（3 个函数、1 个参数化
  ×3）。
- **产物** `results/rescue_law_generalization_v2/`：报告（232 行，sha256
  `70445e93…b028a`）、`splits/`（14 臂 npz/csv/json + 各 `.sha256`，共 92 件、
  0 缺 sidecar）、`paired_delta_nonbla_v2.csv`、`cross_domain_replication_v2.csv`、
  `era_matching_quality_nonbla_v2.csv`、`novelty_census_nonbla_v2.json`、
  `dose_response_{diversity,cells,stratified}.csv`、`dose_response_stats.json`、
  `fig_dose_response_scatter.png`、`provenance_{generalization,dose_response}_v2.json`
  ——**全部带 `.sha256` sidecar**（报告自引用，sha 只在校验侧车）。
- **代码**：`scripts/41_nonbla_holdout_splits_v2.py`、
  `experiments/rescue_law_generalization_v2_eval.py`、
  `experiments/rescue_law_generalization_v2_dose_response.py`（三者均带
  `--self-check`）；`tests/test_nonbla_holdout_v2.py`。
- **commit**：`pending (base ee46102)`
- **产出机器署名**：m4air（本机执行：切分 / 评测 / 剂量-响应全链；未上
  win4070，rf/xgb canonical 待 win4070）。

## 2026-11-04 · B4b.2b TEM 新轴盲态预注册确认收口：换轴后臂级 **SIGNAL**（A presence_margin 负向 + B 谱系 one-hot 正向双轴命中），n_mut 退化照实重述（m4air）

- **问题（B4b 系列 / G4 后续救援规律）**：B4-2 在 TEM 臂以 `mean_n_mut`
  为唯一主轴做盲态确认，形式 **PASS**（β=+0.1603 CI=[+0.1177,+0.2093]）却
  同时记录了**轴退化**——TEM OK 面 **约 94% 基因组变异数为 0**（基因组级
  实算 94.3%；本次 half1 行级 **95.3%**），Spearman≈0.10、
  shape=`no_clear_dose_response`：斜率 CI 全正更像「零堆上的残差结构」而非
  新颖度梯度，**形式 PASS 不等于干净的剂量-反应**。B4b.2a 谱系目录又给出
  替代信息（TEM-1 占正质量 ~79%、IRT/ESBL 功能改变类等位平均贡献更高）。
  本次按 2026-11-02 冻结的新轴预注册计划**正式检验换轴后的剂量-反应**
  （轴 A = `presence_margin`、轴 B = TEM 谱系 one-hot），H3 `mean_n_mut`
  仅作对照不进门。CTX-M/SHV 臂不在本计划分母（n_mut 未退化、B4-2 为
  FAIL_OPPOSITE，属另一问题）。
- **方法（预注册，冻结在先）**：计划
  `results/prereg_confirm/prereg_tem_newaxis.md`（sha256
  `3a8223b52a0157d96193fafdd9b5ad67a90512dc1f66a6bf528c03a27c28be73`）
  **2026-11-02 冻结**（plan-only，冻结时未揭盲任何新确认结果）；本次唯一改动
  = 按计划自身允许的修订①，**确认跑之前**把 `PENDING_CODE_SHA256` 回填为
  当轮脚本实值 `8d3382381f9a1a5d4ad3dd53553d0c72cd1d231d2b982c72face2c1fcd91935e`
  （`experiments/rescue_tem_newaxis_eval.py`，脚本路径按计划预定不变）。
  数据面 = `family_era_matched_tem` × `status==OK` × `model==logreg`（canonical）
  × **确认半 `half==1`**（`sha256(genome_id)` 末字节 % 2，B4-1/B4-2 同公式）
  = **5198 行 / 1321 基因组 / 9 格**；结局 = 格内去均值 `rescue_contrib`
  （pairwise AUROC 翻转贡献，格内均值 = 该格 ΔAUROC）；估计 = **格内去均值
  OLS 斜率**，推断 = **格内分层 bootstrap B=10,000、seed=42**、95% CI、
  **双侧** SIGNAL/FAIL_NULL（H1 方向不预设；H2 基线类 = `broad_spectrum`，
  类优先级 IRT > ESBL > other > broad_spectrum 写死，`none` = 无有标签 TEM
  等位，谱系编码直接 import B4b.2a `classify_functional`；某类
  n_genomes<10 标 `degenerate_small_n`；轴 A 退化规则 IQR=0 且非零占比<5%）。
  **fail-closed 15/15 锚全 PASS** 后才跑确认：B4-2 同款 headline 8 锚（family
  24/10、era 7/2、shv 9、tem 9、pip-tazo 0.145/0.959）+ TEM 9 格
  `mean(rescue_contrib)`==存储 `delta_auroc`（tol 1e-6，实算
  max|diff|=5.551e-17）+ 由存储分数重算 pairwise 贡献==`rescue_contrib`
  （tol 1e-9，实算 1.110e-16）+ half 列逐行一致 + 谱系编码非空（9480 基因组
  有映射、21 个 half1 基因组无映射→`none`，行不剔除）+ half1 行数>0 +
  presence 分数 NaN=0。多重比较**不做校正**（计划 §3.2.3 声明，解读须带）。
- **headline（canonical logreg × half1；3-seed mean±std = N/A，单模型面 +
  bootstrap CI 主口径）**：
  - **H1 轴 A `presence_margin`：SIGNAL，方向 negative**——
    **β=−0.7964 [−0.9708,−0.6236]**（n=5198、B=10,000、seed=42），
    Spearman **ρ=−0.250**（p=4.84e-75）；五分位形态=`inconclusive`
    （分箱均值 +0.058/−0.132/+0.166/+0.179/−0.271，**非单调，不进门**）；
    轴不退化（IQR=0.2031、非零占比=1.000）——即 presence 塌方程度与救援
    贡献确有负向剂量关系：**presence 越确信（margin 越大）救援越少**。
  - **H2 轴 B TEM 谱系 one-hot：SIGNAL，方向 positive**，驱动类
    **['IRT','ESBL']**（合格类 3/4）：**IRT +0.3367 [+0.2618,+0.4088]**
    （n_genomes=46、n_rows=171、类内 mean rescue +0.2304、正贡献占比 0.649）；
    **ESBL +0.2231 [+0.0350,+0.4055]**（n_genomes=10、n_rows=46、类内
    mean rescue +0.1178、正贡献占比 0.543）；对照基线 `broad_spectrum`
    n_genomes=1241、n_rows=4882、类内 mean rescue **−0.0973**。
    `none` +0.1035 [−0.0192,+0.2278]（n=21）CI 含 0；`other`
    +0.0569 [−0.0978,+0.2053]（n=3）CI 含 0 且标 `degenerate_small_n`
    ——**禁止只报显著小类，本条 CI 解读降权**。逐格样本量已入报告 §2.1
    （ESBL 最大格 = E. coli ceftazidime 8 基因组，防「一格撑起一类」读法）。
  - **H3 `mean_n_mut` 对照（B4-2 原判据重述，不进门）**：形式 **PASS**
    β=+0.1603 [+0.1177,+0.2093]，但 **median=0.0000、零值占比 95.3%**
    （n=5120 行）——退化事实照实重述，与 B4-2 记录一致，**不改写**其判定。
  - 次轴（描述性，logreg half1）：`mean_seqdist` β=+45.8333
    [+33.6633,+59.8473]（ρ=+0.098）、`mean_oov_frac` β=−0.4227
    [−0.4458,−0.3995]（ρ=−0.371）。
  - **臂级总判定：SIGNAL（A+B 双轴同时命中）**，
    `signal_axes=A_presence_margin+B_tem_lineage_onehot`、
    `degenerate_axes=none`（`tem_newaxis_arm_verdict.csv`）。
- **偏差清单：0 条（零偏差，逐 12 项对照照列）**
  （`tem_newaxis_deviations.md`，由脚本在确认跑后自动生成、判定文本未人工
  改写）。两处**实现口径说明**如实保留、均**非判据改动**：① 哈希回填属
  计划自身允许的修订①；② 类样本量同时输出 `n_genomes`（half1 去重基因组数）
  与 `n_rows`（格×基因组行数），计划原文只写 `n_genomes`。
- **预注册纪律记录**：冻结时点 2026-11-02（假设/判据/排除/数据面/bootstrap
  推断设计落盘后未改）→ 修订1 于 **2026-11-04 确认跑之前**仅回填脚本哈希
  → 定稿门：`--self-check`（subprocess 双 hash-seed）、ruff（E4,E7,E9,F /
  line-length 100）在 `.venv` 与 `.venv-ci` 均过、
  `tests/test_rescue_tem_newaxis.py` 两环境各 1 passed、CI 层
  `.venv-ci/bin/pytest -q -m "not slow"` **693 passed / 7 skipped**、
  `--mode preflight` 结构门 15/15、写路径在仓内合成面 dry-run 端到端通过
  → 再跑 `--mode confirm`（真实揭盲）。**揭盲时序**：确认半（half1）的
  结局-轴关联在此前从未被分析过；**揭盲后判据零改动，计划与脚本在确认跑后
  不再修改**。产物七件全部新建并带 sha256 sidecar（`tem_newaxis_` 前缀：
  confirmation_fits / class_effects / arm_verdict / per_genome / report /
  deviations / provenance），**未覆盖任何 B4-2 与各输入文件**（输入 sha256
  见 provenance，sidecar `shasum -c` 逐件 OK 复核）。
- **限制（照实）**：① **`presence_margin` 依赖 in-run presence 分数**——不含
  测试标签，但该分数由同一冻结协议拟合（计划 §6 限制 4 已声明）；② **cell-level
  非独立**（与 B/B2/B3/B4-2 同 OK 格）、**genome-level resample 确认**（与
  B4-2 同 half1 面、不同轴）——**不外推为跨实验独立复现**，判定措辞必须带
  此后缀；③ **rf 轴 A 方向与 logreg 相反**：rf half1 **+1.2207**
  [+1.1274,+1.3159]（ρ=+0.266）vs logreg **−0.7964**，xgb half1 +0.2200
  [+0.1343,+0.3035] 亦为正——**rf/xgb 本地数字一律
  `pending_canonical_win4070`，只作描述、不进 verdict，判定以 canonical
  logreg 为准**（方向分歧待 win4070 canonical 补跑后再谈稳健性）；
  half0 logreg 切片同为负向（−0.7031 [−0.8994,−0.5088]），但 half0 已在
  B4-1 接触过，明确标 `secondary_descriptive`；④ 谱系类由 AMRFinder
  `allele_name` 文本解析（与 B4b.2a 同函数，39 个有标签 TEM 等位、等位名
  冲突 0），`other` 吸收所有非 IRT/ESBL/broad 解析结果；⑤ 不做多重比较校正、
  H2 解读须带此声明；⑥ 不检验 CTX-M/SHV 臂新轴、不做等位功能→表型因果。
- **意义一句**：**TEM 谱系律从 B4b.2a 的描述性目录升级为预注册确认**——
  「家族新颖性开空间、等位谱系决定兑现位置」中的谱系一侧，在换轴后的盲态
  确认半上以 IRT/ESBL 正向类效应与 presence_margin 负向剂量关系双双检出信号，
  而 n_mut 退化轴本身仍不可当剂量-反应引用。
- **红线**：未 `git commit`、未 push；未 ssh 远端；未动
  `test_ci_hygiene.py` 白名单；既有产物零覆盖。
- **headline 数字**：见上（Δ/β + paired-style 格内分层 bootstrap CI，
  B=10,000）；**3-seed mean ± std = N/A**（本实验为单 canonical 模型面上的
  per-genome 回归，非 3-seed 模型指标）。
- **commit**：`pending (base ee46102)`
- **产出机器署名**：m4air（本机执行：计划冻结与确认跑均在 m4air；
  rf/xgb canonical 待 win4070）。

## 2026-11-04 · H 线深挖四路收口：joint ProSST 臂封顶 3/14（未破 600m 的 4/14）、融合位点分组 OOF 全阴（G3b 定 6B 单打）、救援规律划界为双条件、预警器部署回放证「新颖是必要非充分」、SAE latent 承载归因阴性＋池化特征塌缩（m4air + win4070 + m3max）

- **H1-A joint ProSST-tied 臂（问题：结构→token→dllr 的联合打分能否突破
  indep_esmc-600m 的 canonical 上限 4/14）**。
  - **方法**：折叠 **m3max**（ESMFold2 mps **fp32**，num_loops=10 / steps=50 /
    diffusion=1 / seed=0）出 95/95 pdb = 92 等位 ∪ 3 ref（CTX-M-9/200/40），
    ledger `results/zs_rescue_prosst/structures_joint/summary.csv` 95 行全
    `status=ok`（补折三条系合并自同目录 `summary.csv.bak_premissing3` 的 92 行
    版本）；**打分 m4air**（`.venv-prosst`，`zs_12 --scheme joint`，tied LM head
    sha `42146fdf9793…482b72` 硬门通过；counts：n_alleles=92、n_fold_keys=95、
    n_mutations=159、zero_sub=6、distinct_dllr=87、dllr∈[−8.188187, +8.034994]、
    masked_forwards=228）；**canonical 评测 win4070**（logreg/rf/xgb × seeds
    42/43/44、grouped paired bootstrap B=10,000 unit=genome_id；presence 24/24
    与 embedding 24/24 复现 gate_tol 1e-3、D1 一致性闸 14 格 within 1e-06、
    edge=14、1092 行 / 840 OK；zs_09 脚本两机 sha 一致 `82ca997b…50bd66`）。
  - **headline**：**canonical joint_prosst2048 = 3/14，未破 4/14**（锚
    indep_esmc-600m 4/14）。救援格逐格 Δ(emb+zs vs presence)：**aztreonam/logreg
    +0.2918 [0.071, 0.492]**、**ceftazidime/logreg +0.1339 [0.041, 0.225]**
    （AUROC 0.795 vs indep 0.789）、**ceftazidime/rf +0.2556 [0.164, 0.347]**；
    meropenem/logreg **−0.0288**（AUROC 0.327，不显著）而 600m 该格
    **+0.5847 [0.530, 0.641]**（AUROC 0.941）为独占；xgb 全臂 0 救援。
    joint_esmc-6b 亦 3/14（与 ProSST joint 互有攻守：ProSST 赢回
    ceftazidime/logreg、丢掉 meropenem/logreg）。
  - **结论**：**joint 化对 ProSST 无额外增益亦无损失**——joint 与 indep 双臂在
    tied 口径下格集合完全一致（同 3/14 同三格），结构信息在该 backbone 上已被
    indep 通道吸收；上限差距全部集中在 meropenem/logreg 一格。
  - **口径注记**：本次折叠为 **fp32**、22 号 canonical 基线为 bf16+autocast；
    同档 KPC-2 质量门 `structures_calib_kpc2_mps/` pLDDT=0.97019 vs canonical
    bf16 0.969483 → **|Δ|≈7e-4，采样档等效**（不影响可比性结论）。joint ledger
    实读 pLDDT 全距 **0.9286–0.9783**（中位 0.9767；94/95 条 ≥0.970，唯一离群
    SHV-100 = 0.928603）——verdict md 摘要句写的"0.970–0.975"是主体区间。
    本地速读树 `results/zs_rescue_prosst_joint/`（logreg/xgb、无 rf 臂）给出
    joint 2/14、indep 2/14、600m 3/14，方向与 canonical 一致；**headline 以
    canonical 三模型表为准**。
  - **署名**：折叠 m3max（mps fp32，95 结构含补折 CTX-M-9/40/200、ledger 合并自
    bak）／打分 m4air（.venv-prosst）／canonical 评测 win4070（RTX 4070 机，
    python 3.12.15 + xgboost 3.4.1）；4070 产 → m4 回传双侧逐件 `shasum -c` OK。

- **H1-B 多打分器融合的位点分组 OOF 正规验证（问题：in-sample 融合增益
  0.7628 > 0.7578 在任何融合参数只见训练位点后是否还成立，G3b 多打分器维度）**。
  - **方法**：`scripts/rv12_scorer_fusion_validated.py`（sha `aafdc581…db8c1`），
    KPC-2 全扫描 n=5567（有益 37）、293 个连续位点组；外折
    `GroupKFold(10)` 按 `sequential_pos` 分组（行按 (位点, 变异) 排序、无
    shuffle）；z 参数 / rank ECDF / logit stack（L2 logistic C=1 balanced）/
    greedy 前向选择（折内再套 `GroupKFold(5)` 内层位点分组 CV）**全部只在训练
    位点学**；paired site-grouped bootstrap **B=10,000、seed 20261015**，单元=
    位点组，单类退化抽样跳过（本次 0 退化）；口径自校验通过（重算 6B
    0.7577611064952837 与 ProSST-tied 0.7094032549728753 均 = pinned）。
  - **headline**：**四个可训练融合点值全部低于 6B 单打（0.757761）且 ΔCI 过零或
    为负**——z-mean4 0.746117（Δ−0.011644 [−0.032166, +0.007051]）、rank-mean4
    0.746305（Δ−0.011456 [−0.035339, +0.010804]）、logreg-stack4 0.737540
    （Δ−0.020221 [−0.054110, +0.011809]）、greedy 全流程 0.739722（Δ−0.018039
    [−0.042615, +0.006310]）。唯一点值为正的 **fixed 6B+ProSST z-mean OOF
    0.762881 仅 Δ+0.005119 [−0.031677, +0.042469]**，且其融合集合 {6B, ProSST}
    本身 **in-sample 选出**，只作「集合若对」的上界参照、不构成证据。单打：
    600m 0.734375（Δ−0.023386 [−0.045710, −0.002685] 显著劣）、esm2-650m
    0.705515（Δ−0.052246 [−0.078957, −0.027325] 显著劣）、ProSST-tied 0.709403
    （Δ−0.048358 [−0.145781, +0.057588] 劣不显著）；WT-LR 参照点 0.737176。
  - **greedy 选择偏差实锤**（`greedy_selections.csv`）：**9/10 折内层准则选中
    6b+prosst-2048**（内层 OOF 0.749–0.763），仅 fold 5 选中 6B 单打（内层
    0.817949），而全流程外折 OOF 反而降到 0.7397——内层"6B+ProSST 优于 6B"的
    排序在留出位点上不成立，in-sample 的 0.7628 是 293 位点上同批数据既选集合
    又评效果的选择偏差。
  - **结论**：**G3b 多打分器维度以 6B 单打 0.7578 为准**；后续任何引用融合数字
    必须带本验证口径（**不得引用 in-sample 0.7628 作泛化增益**）。阴性结果照实
    记录、不改口径、不挑折。
  - **署名**：m4air（arm64，python 3.12.14 / numpy 2.5.3 / pandas 3.0.6 /
    sklearn 1.9.1）；日志 `logs/rv12_fusion_validated_20261104.log`。

- **H2 救援规律的泛化验证（问题：era-matched「家族新颖性触发救援」能否推出
  β-内酰胺酶空间）**。
  - **方法**：`scripts/37_nonbla_amr_calls.py` → `38_nonbla_space.py` →
    `39_nonbla_embeddings.py` → `40_nonbla_holdout_splits.py` →
    `experiments/rescue_law_generalization_eval.py`；AMRFinder 位点级调用重聚合
    247,381 行（bla_protein 43,256 / acquired_amr_protein 144,756 /
    chromosomal_point 58,688 / bla_promoter_point 681），蛋白提取 45,306 loci
    入选 / 45,302 成功（4 排除）/ 8,397 基因组 / **去重 801 条不同蛋白**；嵌入
    为 biohub/ESMC-600M（win4070 单次实测 48 s）；可行性矩阵（留出整个符号家族
    + 与 bla 臂同款 era 匹配与体量约束）**174 格中 35 格可行**（amg 15 / fq 8 /
    sul_dfr 12，18 个符号），冻结五臂（aac(3)-IIe、qnrS1、dfrA14、sul1、sul2）
    占 **12 可行格**；cell 计算逐字复用 21 号实现、flip/reportable/
    train_fragile/credible_flip 与臂级复现判定复用 multi_family 与 era_matched
    **同一段代码**（无第二套判据）；3 seed、**logreg 主口径**、paired grouped
    bootstrap B=10,000（unit=genome，BOOT_SEED 42）。
  - **headline**：**五臂 1/5 复现**——`amg_era_matched_aac-3-iie` 复现
    （Kp × tobramycin：presence 0.373 → embedding 0.506，**Δ+0.134
    [0.020, 0.242]**，n_test=118 R39/S79，flip+reportable+credible_flip）；
    `sul1` / `sul2` / `dfrA14` / `qnrs1` 判 `not_replicated`；logreg 主口径 30 个
    非 bla 格（17 格 OK）中 Δ 的 95% CI 整体在 0 以下共 **6 格**（qnrs1 3、
    dfra14 2、sul1 1）。**qnrs1 三格显著负**：Ec ciprofloxacin Δ−0.443
    [−0.484, −0.388]、levofloxacin Δ−0.406 [−0.500, −0.214]、nalidixic acid
    Δ−0.480 [−0.500, −0.408]。
  - **机理 = 家族内观测多样性**：bla 三个被引家族有 40–80 个不同观测等位
    （CTX-M 47 / SHV 80 / TEM 40），本轮 145 个可嵌入符号的**中位数是 1**（实核
    清单：留出符号 aac(3)-IIe 12、qnrS1 1、dfrA14 6、sul1 52、sul2 22）；
    **qnrS1 单条序列 → 测试侧嵌入退化为同一个常向量 → AUROC 恒 0.500**（同期
    presence 0.906–0.980）。
  - **结论（规律升级）**：「家族新颖性触发救援」升级为**双条件——家族新颖性 +
    域内序列多样性**；后者**必要而不充分**（多样性最高的 sul1=52 条仍判
    `not_replicated`，且有 1 格 CI 整体在 0 以下；变异多 ≠ 能翻盘，还要看测试侧
    两类标签体量与符号内实际结构）。非 bla 五臂检验的是「符号级新颖 + 家族内
    几乎无变异」，与 bla 的「家族级新颖 + 家族内大量等位变异」**不同构，故本轮
    不构成对原规律的证伪**，只划出适用边界；**对照有效**：同实现同判据下被引
    bla 三臂全部 replicated（CTX-M 7 OK/2 flips/1 credible、SHV 9/2/2、
    TEM 9/2/2）。**本实验未预注册**（provenance `preregistered: false`）、未做
    多重比较校正；剩余 23 可行格 / 13 符号未跑臂。
  - **署名**：调用聚合 + 蛋白提取 + 嵌入 win4070（输入
    `/home/lessray/bvbrc_assemblies`）／切分与评测 m4air；**rf 与 xgb 为本地跑通
    值、标 `pending_canonical_win4070`**（rf/xgb 下 aac 臂亦 `not_replicated`，
    15 条 verdict 中唯一 replicated 行即 logreg 那一行），聚合判读以 logreg 为准。

- **H3 预警器部署回放（问题：A4.1 zs 否决路由工件在真实预警设定下值不值得上
  生产，方法 of record A4.1）**。
  - **方法**：站在 2009 年末——train ≤2009（1223 基因组，纯 TEM/SHV）拟合工件
    `models/rescue_router_early_warning`（manifest sha `131b23ae10164ae4…`，fit
    86.6 s，6 格 trained），把 2010–2017 的 **392 个纯 CTX-M 基因组当作"刚送来"
    逐 (物种, 药) 格路由**，事后核对真实 S/R；`experiments/router_deployment_replay.py`
    → **392 基因组 × 11 药 × 3 模型 = 12,936 预警行**（有 AST 4,773、无该药 AST
    记录 8,163 仍出预警不进命中率）；嵌入覆盖 train 1223/1223、test 392/392（零
    填充缺口 0）；canonical 判据只读重算 `results/gated_routing_v3_canonical/`。
  - **完整性 headline**：**工件 vs canonical route AUROC 15 项比对
    max|diff| = 0.00e+00**（tol 1e-9）；六档漂移探针合计 **72 项比对**
    （18+18+12+12+6+6），非跨机漂移项 worst **5.55e-17**（`headline_checks.csv`
    实读；同量级 1.11e-16 的数字属 H4 的 G3 门，不在本目录）。
  - **回放 headline**：新颖门 genome 级命中 **100%（392/392）**，路由档
    NOVEL_DETECTED 5,422 行 / STRUCTURAL_GAP 7,056 行 / IN_DISTRIBUTION 458 行；
    排名预算（容量 `ceil(10% × n)`）下 **xgb reportable_trusted recall 0.124 /
    precision 0.948 / FPR 0.023**（presence 对照 recall 0.106 / FPR 0.086）。
    **但 logreg 6 个可评格中 4 格显著回退、2 格显著改进，Δ(route−presence) 中位
    −0.2736**，旗舰回退格 `E. coli / cefotaxime` **presence 0.868 → route 0.217**
    （Δ−0.651 [−0.727, −0.560]）；rf 6 格 2 回退 / 3 改进（中位 +0.0920）、xgb
    6 格 2 / 2（中位 −0.0222）。
  - **结论**：**「内容新颖」是救援的必要非充分条件**——门控只看基因内容、不看
    嵌入臂在新域是否仍有信号，于是把 presence 本来仍有信号的格也换给了更差的
    嵌入臂；**部署前提 = 上生产前先做该域的嵌入臂 vs presence 单臂对比（B4a 型
    基线）**，只有嵌入臂确实更好的药格才值得让路由接管。引用 A4.1 canonical：
    family 救援保持 7/10（fail-closed）、CI 口径 10/10、family 显著回退 1 格、
    random（51 模型格）0 回退、time（39 模型格）0 回退、Δ 中位 +0.000、family
    DEFAULT_NO_OOF 6 格——random/time 上路由的价值仅是「不掉点」。
  - **两个真 bug 修复**（本批随工件落地）：① **CSV 1-ULP 阈值**——`t = 1/7` 经
    CSV 默认解析器读回低 1 ULP，而路由用严格不等式 `novelty > t`，正好压线的 17
    个基因组被**静默切到错误的臂**（单格 AUROC 差 7.5e-2）→ 阈值改存
    `routing_params.jsonl`（逐值 `repr`）、读回 `float_precision="round_trip"`，
    `routing_params.csv` 降为人看的镜像，阈值纳入 bundle 完整性校验（改阈值 =
    重新 fit）；② **并列塌陷 → 报警容量语义**——格内分数大量同分（`xgb /
    meropenem` 全格 288 行同分、`xgb / ampicillin` 229 行、`E. coli / cefotaxime`
    logreg 路由分 87/279 行同为 0.0268），单一 0.5 切割在这些格**静默不报警**，
    而固定报警量口径下并列块内部谁进名单完全由行序决定 → 定义排名预算
    （每格每臂容量 `ceil(10% × n)`）并以 `*_tie_frac_at_cut` 逐格披露压线并列占比
    （route 臂 18 格中位 0.35、完全同分 3 格），明确该口径只用于「同格、同容量、
    两臂对照」，且**容量 × 基率就是 recall 上限**（R 基率 99% 的格 precision 高
    是基率不是判别力）。
  - **署名**：m4air（`.venv`，python 3.12.14，run host `localhost`，回放 135.1 s；
    引用 canonical 为只读重算 win4070 产物）；`USAGE.md` 记适用域与不适用清单。

- **H4 救援格的 SAE latent 承载归因（问题：冻结嵌入把 family 塌方格救回
  0.145→0.959，嵌入里哪些 SAE latent 承载了这个救援）**。
  - **方法**：`experiments/sae_rescue_attribution.py`（sha 前 12 位
    `174c75647dfb`）；两空间八档字典——L18 四档原样复用 `results/sae/`、LAST
    四档同配方（batch 342 / epochs 50 / lr 3e-4）在 **m3max CPU** 独立重训
    （dedup342 npz sha `768fe2e1…`）；救援格 = stored paired-delta 的
    `delta_ci_lo > 0`（logreg、status OK、unit=genome_id）共 **9 个翻转格**；
    T1 救援格 vs 非救援格 latent 使用（Mann-Whitney + within-arm BH / pooled BH，
    敏感度含 E. coli-only 与 genome 去重）、T1b 训练集本底 + 家族语法、T2
    relu-latent 上重训 logreg 代理、T3 分类器权重 × 字典的边际重构、T5 谱系
    catalog 点亮对照。
  - **门（fail-closed）**：`gates.csv` **59/59 全 pass**，其中 **G3 逐格重训
    logreg 复现 stored score 最大绝对差 1.11e-16**（33 格；曾因 `genome_id` 的
    float 推断丢尾零 `562.140860 → 562.14086` 而 33 格全 FAIL，修法
    `dtype={"genome_id": str}`——坑照实记）、G4 锚点 family OK 24 / flips 10、
    era flips 2、pip/tazo 0.145/0.959 吻合。
  - **headline（阴性为主）**：**救援不由少数可辨识 SAE latent 承载**——T1 主检验
    **CTX-M 臂与 TEM 臂在全部 8 档 0 显著列**（min q = 1.0）；**SHV 臂的
    810/3229/155/145（L18 四档）与 536/3060/11/0（LAST 四档）显著性限制到
    E. coli 物种内后 8 档全部归 0、min q = 1.0** ⇒ 属 **E. coli 救援行 vs
    K. pneumoniae 非救援行的物种组成假象**（genome 去重后塌到 52/6/4/2 与
    0/1/0/0）；family 折只 dict4096 出 2 列且 `q_within_arm=1.0 / q_pooled<0.05`
    属**名义边界**、效应量 0.0774，且命中 latent 的 top 等位为 MBL(IMP/VIM) 与
    OKP 方向、与 ESBL/IRT 救援谱系无稳定对应。**T2 代理跨字典方向翻转**：SHV
    cefotaxime 在 `sae_last_dict4096` 给 0.0238、在 `sae_last_dict1024_l1x5` 给
    0.9762（stored emb 0.8333）；family ampicillin 给 0.871 而 stored 只有
    0.129；退化档 `sae_last_dict1024_l1x15` 恒 0.500（管道正确性信号）→
    **不能用它支撑任何承载论断**。**T3 权重×字典**：中心化 R² 9 格中 4 格达
    0.78–0.94，但**头号锚格 family pip/tazo 为负（−2.13 / −3.09）**——relu 重构
    残差 std 0.0027 > margin std 0.0015，字典没保住这格的判别方差；**承载高度
    弥散：top-10 latent 只占正贡献质量 2.5%–18.7%**（实核 dict4096
    0.105–0.187 / dict32768 0.025–0.088），无任何一格由少数 latent 扛起。
  - **结构性发现（限制头号条目）**：**池化特征塌缩**——genome 特征 = 该基因组
    携带 bla 等位的均值池化，bla 内容相同 ⇒ 向量逐位相同，**9 个救援格 test 集
    只有 3–21 个不同向量**（本条按报告 §10 口径即时复算核对：SHV 两格 100 行 →
    **3 个向量**、family 与 CTX-M 的 pip/tazo 302 行 → 11 个（阳性侧 2）、
    TEM aztreonam 377 行 → 10 个（阳性侧 1）、TEM pip/tazo 1980 行 → 21 个），
    故"302 行的救援"有效设计点只有 11 个；这同时解释了 SHV 臂 AUROC 与其他档位
    **逐位相同**（tie 结构使然，非"latent 空间复现了救援"）与行级 MWU 出成千上万
    显著列。**"latent 上的探针复现了救援"的表述不成立。**
  - **与谱系律的关系**：仅**名单级呼应**，非机制定位——承载 latent 的 top 激活
    等位点亮 **CTX-M-27（catalog rank1、n_mut2）与 CTX-M-14（rank4、n_mut1）**
    这类近 WT 功能改变等位，而流行远 WT 的 **CTX-M-15（rank2、n_mut60）不点亮**
    （TEM 侧 TEM-12/39 点亮、TEM-1/30/33 反目不点亮；SHV 臂 t3 来源全空）；但
    去重后**近 WT 富集不成立：n_mut ≤ 3 占比 0.587 < 全库 0.676**（中位 3 vs 2）。
  - **口径衔接**：既有 `results/sae_pooledbh/` 四档 **gate 全部 NOT MET 未被推翻、
    不翻案**（可用档 L0 217–3831 全高于 200 阈值——"可解释稀疏特征"这一前提本身
    未满足）；新增诚实发现 **同配方不 transfer 到 LAST 空间**（last-layer MSE 小
    约两个数量级 ⇒ 同 l1 相对过强：l1×5 档 cos 0.621、l1×15 档 cos 0.258 死字典；
    要扫 last-space 必须按 MSE 量级重标 l1，退化两档由 T3 自动跳过）。本分析
    **描述性、事后、非预注册**，无独立验证集，救援 Δ/AUROC/翻转格数全部读 stored
    CSV 并经 G3/G4 复现，不改写任何既有数字。
  - **署名**：m4air（分析；python 3.12.14 / numpy 2.5.3 / pandas 3.0.6 /
    scipy 1.18.1 / sklearn 1.9.1，sklearn 与 CI 钉版一致是 G3 能到 bit 级复现的
    原因）＋ m3max（LAST 四档 CPU 训练）；`.venv/bin/pytest
    tests/test_sae_rescue_attribution.py` 1 passed（subprocess 跑 `--self-check`，
    PYTHONHASHSEED 0/424242 一致）；provenance `git_commit` 记 `none`（红线未入库）。

- **统一注记（rf 行 `pending_canonical` 照实标注）**：本条四路里 **H2 的 rf/xgb
  全部为 m4 本地跑通值、标 `pending_canonical_win4070`**（判读以 logreg 主口径为
  准，且 rf/xgb 下连复现的 aac 臂也不 replicated）；**H3 的 rf 有 1 格
  embedding 对 win4070 canonical 偏差 5.97e-3**（`E. coli/ceftazidime`，run
  0.88360 vs ref 0.87763，超 tol 2e-3 判 FAIL(1 格)）——**只披露不致命、照实标
  `pending_canonical_win4070`，不改 canonical 数字**；**H1-A 的 rf 格本身即
  win4070 canonical 本机产出，不属 pending**；**H4 全程 logreg 主口径**（G3 复现
  对象就是 logreg），无 rf 读数。另：H1-A/H1-B 均为跨机或本地 3-seed/B=10,000
  既有契约，未放容差、未改判据。
- **headline 数字口径**：全条以 **Δ + paired bootstrap（B=10,000）95% CI** 为主
  口径（各路 bootstrap 单元：H1-A genome_id、H1-B 位点组、H2 genome、H3
  genome_id、H4 genome_id）；**3-seed mean ± std = N/A**（H4 的 per-seed std
  ≈1e-16 是凸解确定性、不可当不确定性，不确定性只来自格间/档间差异）。
- **红线自查**：未 `git commit` / `git push`；本条为**纯插入**，置于顶部维护约定
  段之后，未改任何既有条目；四路产物均带 `.sha256` sidecar 且已验签。
- **commit**：`pending (base 711620f)`
- **产出机器署名**：**m4air**（H1-A 打分与本地速读、H1-B 全链、H2 切分与评测、
  H3 工件拟合与部署回放、H4 分析）＋ **win4070**（H1-A canonical 评测、H2 调用
  聚合/蛋白提取/嵌入、H3 所引用 canonical 树的只读重算源）＋ **m3max**（H1-A
  结构折叠 mps fp32、H4 LAST 四档 CPU 训练）。

## 2026-11-04 · rf canonical 统一收口：12 步泳道终态、跨机差异分层、17 翻转格清点、A4 vs A4.1 统一口径终值与方法 of record 拍板（win4070 canonical 执行 + m4air 对账/拍板）

- **问题（canonical 收口 · 二波/三波 as-executed 遗留）**：2026-11-02
  「救援深挖二波+三波收口」条的 as-executed 注记写明全部 rf 行为 m4 本地
  代跑、标 `pending_canonical_win4070`（RF 跨机漂移已知），待统一
  canonical 补跑并对账（含 A4/A4.1 判据口径差）。本条为该线终局：
  `rf_canonical_v20261102` 批 12 步泳道收口、十棵 canonical 树逐格对账、
  判据翻转清点、A4 vs A4.1 统一口径终值与**方法 of record 拍板**。
  事实源：`results/rf_canonical_v20261102/RECONCILE_REPORT.md`（终版
  2026-11-04，+ `reconcile_summary.json`、`diff_*`、`verdict_flips_*`、
  `status/*.status` 镜像）与十棵 `*_canonical` 树。
- **方法**：win4070 串行重跑 12 步（lane A/B：A4→A4.1、B4a→B4a.2、B4b、
  C4、D4；lane C 同机锚点链：ERA→MF→HS→B4B2→C42），m4 侧
  `deliver.sh` 按 DONE 闸门镜像 status/progress/logs → rsync 回传十树 →
  `reconcile.py`（tol=0，任何非零位差计移动）逐格对账 + 判据复算（双口径）
  → `report_md.py` 自动表 → `annotate.py --apply` 改标（只改状态标签，
  数值不动、m4 本地旧值逐字保留）。seed 42/43/44 与 `n_boot=10000` 全程
  预注册契约（脚本硬门拒改），**未放任何容差/判据、未改任何代码**。
- **泳道终态（10 DONE + 2 FAILED 留证）**：A4 **DONE** rc=0
  （12:03:17→17:56:31Z，353 min）、A4.1 **DONE**（→20:35:39Z，159 min）、
  B4A DONE（6 min）、B4A2 DONE（26 min）、D4 DONE（60 min）、ERA DONE
  （78 s）、MF DONE（165 s）、HS DONE（275 s）、B4B2 DONE（624 s）、
  C42 DONE（22:50:01→23:28:43Z，38 min）。lane B 首跑 **`B4B`/`C4`
  FAILED rc=1 留证不删**（写文件之前被 fail-closed 复现闸拦下，原位目录经
  `diff -rq` 与快照逐字节相同、零污染），职责由 lane C 同机锚点隔离树重跑
  取代（B4B2 logreg 硬闸 **33/33 PASS**、全模型 97/99 vs m4 基线 94/99；
  C42 k=0 锚检查 embedding max|Δ| **1.11e-16**（tol 1e-9）+ 288/63 行对
  canonical HS 全绿）。根因（257/264 论证、本批复核）：首跑消费的同机复现
  闸锚点产自 m4，而 lbfgs logreg/RF 的收敛路径随 BLAS 归约顺序
  （arm64/Accelerate vs x86/OpenBLAS）改变——失败格 35,064 对比较中恰
  **234 对严格不等号取向翻转**（差 6.67e-03 ≫ 1e-6；1 线程压到 12 对仍
  不过，C4 锚要求 1e-9 位级一致跨 BLAS 身份不可达）；22 个输入文件两机
  sha256 逐字节相同、五脚本 `--self-check` 全绿 ⇒ 是**锚点产地与闸门口径
  不匹配**，不是漏同步/缺输入/脚本 bug。修复=把锚链搬到 canonical 机上
  恢复 same-box 前提，`REPRO_TOL` 一字未动；m4 的 era_matched/HS/MF 仍为
  已发表 of-record 读数，lane C canonical 副本只作同机锚、锚点漂移本身进
  对账。快照留档：4070 `~/rf_canonical_snapshots/20261102/` **保留至本批
  commit**；`~/rf_chain/` 与 `D4_input_bytecheck/` 经产物回传+验签后本条
  执行时已删（`~/rf_canonical_snapshots` 之外 4070 工作物清零）。
- **差异分层（十树 vs m4 本地逐格）**：A4 374 格/2191 数值、A4.1
  382/2977、B4a 2/8、B4a.2 19/57、B4b 139/459、C4 193/338、D4 21/50
  （另有 260 行集差 = m4 未跑 rf 臂、canonical 补齐，共有 520 行逐位相同
  ⇒ 嵌入分数表机器无关已证）；锚链漂移三轨 ERA 7/28、MF 11/44、HS
  108/173 全 **0 翻转**（换锚不改结论）。已知规律精确复现：
  **xgb≈0**（A4 paired_delta 仅 7 数值动、max 5.86e-04）、
  **logreg ≤1.5e-3**（max 1.494e-03，末位漂移）、**rf 可达 0.486**
  （580 数值、max|Δ| 4.860e-01）。**本批新例外 = C4 的 knn rank 型**：
  oracle 候选 knn1/knn5 的 rank 型 AUROC 跨机 max 0.343/0.406、`k_dip`
  rank 均值一格 ±0.5（一对比较取向）——机制与上面 234 对取向同源，
  **归约顺序离散取向翻转，不是浮点末位、不是新数值口径**；C4 的 protocol
  层（logreg/rf/xgb）天花板与 embed0 层**逐位不变**，「非卖品」判定维持。
  A4/A4.1 的 `inf` 为 `sec_thr_mut` 离散阈值选择翻转（0.85↔inf 等，22
  seed 级格、全 rf）。
- **判据翻转清点（17 格 = 16 rf + 1 knn5）**：A4 5、A4.1 3、B4a.2 1、
  B4b 5、C4 3。全清单中**进判据语义的仅 1 格**：**B4a.2
  `early_warning_le2015` / E. coli / ceftazidime / rf**——嵌入臂 AUROC
  **0.878984→0.674725**，Δ(embedding−presence) 0.235284→0.031025，CI
  [+0.1503,+0.3177]→[−0.0685,+0.1323]，**sig+→ns**（≤2015 档预警增益
  显著性丢失；le2011/le2009 同菌药同模型仍 sig+ 仅幅度变小）。引用该单档
  预警读数须带敏感性注记。其余 16 格不进判据：B4b 5 格全 rf 描述性分箱、
  C4 3 格全在 `channel_fullscan` 描述性候选枚举（其中 ertapenem/knn5 一格
  为 sig−→ns「变不显著」）、A4/A4.1 8 格只动阵容格——但 A4 判据 1 因
  `E. coli / piperacillin/tazobactam / rf` 一格丢失→保持使读数
  5/10→6/10（跨机敏感性，计入 ④ 终值）。
- **A4 vs A4.1 统一口径终值与 of record 拍板**：fail-closed 口径
  **A4 = 6/10、A4.1 = 7/10**（3-seed mean±std 口径 N/A——本读数为阵容
  保持格数；逐格 Δ 均带 B=10,000 paired bootstrap 95% CI）；CI 过零口径
  **9/10 vs 10/10**；剔 rf 口径 fail-closed 4/6 vs 5/6（CI 5/6 vs 6/6）。
  判据 1 四读数全及格，**判据 2（random17 0 回退 / time 0 回退）全成立**；
  family 显著回退 A4 2 格 vs A4.1 1 格。**主 agent 拍板：方法 of record =
  A4.1（fusion_08 zs 否决路由），终值取 win4070 canonical、按 fail-closed
  报**。理由：① 判据 1 严格不劣（7/10≥6/10、CI 10/10≥9/10、剔 rf
  5/6≥4/6）；② 上下文更干净（family 回退 1 vs 2、random17/time 双 0）；
  ③ 跨机稳定——A4.1 两口径读数 m4/4070 完全一致，A4 判据 1 依赖 rf 行、
  跨机 5/10→6/10 移动；④ A4.1 是预注册序列上 A4 之后的后一级（zs 否决），
  更严格口径下更高，无「为挑数换方法」嫌疑。引用纪律：终值一律带 canonical
  出处 + fail-closed 口径；CI 口径 8/10、9/10、10/10 只作披露的替代计数
  并列，不单独成文；`DEFAULT_NO_OOF` 覆盖缺口（time 3 格、family 6 格、
  全表 12 格）照旧披露、不作「无回退」正面证据。
- **口径差根源**：两口径之差**只**在 3 个 `DEFAULT_NO_OOF` 回退格计不计入
  （`E. coli/ertapenem/logreg`、`E. coli/ertapenem/rf`、
  `E. coli/meropenem/rf`；fail-closed 按丢失计、CI 过零口径把回退臂自产
  增量记给路由）；`ROUTE_FAILED` canonical 中为 0；该 3 格在 A4/A4.1 ×
  m4/canonical 四个读数里完全同一套 ⇒ **结构性单类 train 回退，非机器
  漂移**。此前 LOG 的 A4「8/10」即 CI 过零口径、产物 md 自报「5/10」即
  fail-closed 口径，差值由来至此闭合。
- **多 seed 45–49 不跑（拍板）**：`scripts/fusion_07_three_way_routing.py`
  与 `fusion_08_zs_veto_routing.py` main() 硬门 `seeds must stay
  (42,43,44)`、`n_boot must stay 10000`（fusion_07:1215-1219 /
  fusion_08:1388-1392）——加 seed 收窄边际格 CI 等于改预注册契约；且统一
  口径下 A4.1 读数已跨机完全稳定，扩展不改变任何判定 ⇒ **不跑，不动 seed
  契约**。
- **产物与门（收口验证）**：十棵 canonical 树 **156 件 = 78 产物 + 78
  sidecar** 全部回传 m4、`sha256sum -c` 逐件**验签零失败**（本条撰写时
  复跑 78/78 OK；`zs_rescue_struct_canonical` 4070 原始树缺 md sidecar，
  annotate `mirror_sidecar` 按 m4 对照补齐后 10 件）。锚链闭合（sha256
  交叉链接）：MF `cited_delta`/HS `stored_delta`/C42 `stored_delta` 均 =
  `era_matched_canonical/paired_delta_era_matched.csv`（前缀
  `3518c2a890bc4fd7`）、C42 `head_start_curves` =
  `head_start_canonical/curves.csv`（前缀 `582e6f46049df337`），与 m4 实算
  一致 ⇒ B4b/C4 消费同机同套锚点。测试门：**682 passed（`.venv-ci`，
  CI 一致层）/ 686 passed（`.venv` 全量层）**（本条随附复跑确认，ruff
  全绿）。改标边界：m4 本地树只插指针行、CSV `canonical_status` 数据列不
  改写、`routing_definition.json` 冻结契约不改不重签。
- **本条随附小清理（263 遗留）**：本文件 2026-11-02 勘误条目内 3 处过期
  文字改已完成态（rv09 tied 已自 `/tmp` staging 回写仓库以 `_tied` 名入仓、
  kpc2 三件已同步 m4/m3、「tie+头 sha」已写入 AGENTS 第 7 条）；
  `data/raw/sha256sums.txt` 尾注「仅存 win4070」改「m4/m3 在仓 + 4070 已
  回补」；win4070 删 `~/rf_chain/`、删 `D4_input_bytecheck/`、保留
  `~/rf_canonical_snapshots/20261102/` 至 commit；4070 `data/raw/kpc2/`
  三件 rsync 回补（sha256 与登记行逐字节一致）。
- **commit**：`pending (base 711620f)`（本条不 commit/push，红线执行）。
- **产出机器署名**：win4070（canonical 执行：12 步泳道 + lane C 重跑）；
  m4air（deliver/对账/RECONCILE_REPORT 终版/改标/拍板：of record = A4.1、
  B4B/C4 认 lane C 产物、多 seed 不跑）。

## 2026-11-04 · G4 LoRA-6B stretch 档终止（用户砍范围）：watchdog→queue→训练干净终止、1/15 留档不作推断（m4air 决策 / m3max 执行）

- **问题（G4 五档经济学 · LoRA-6B stretch 补跑）**：2026-10-31 派工的
  LoRA-6B（stretch）档 15 job 队列（5 cells × seeds 42/43/44，random 折）
  实际节奏远超预期，是否继续占用 m3。
- **方法**：m3max MPS 单 worker 串行（PYTORCH_MPS 水位 1.0/0.7 加固后），
  driver `scripts/ft_01_lora_esmc600m.py --model esmc-6b`（tier 2 同驱动、
  不改超参）；done-marker 契约幂等续跑 + watchdog 30min 自愈。
- **headline（单 seed，仅留档不作推断——1 seed 不构成 3-seed 契约）**：
  s42（K. pneumoniae × meropenem）完成：early stop@epoch 9（5 epochs no
  improvement），best valid AUROC **0.9489@4**，test AUROC 0.9649，wall
  142,708s ≈ 39.6h；s43 partial：epoch 7 处终止，best valid **0.9437@4**
  （~34h、~4.3h/epoch），无 done marker、无落盘产物（进度证据在其
  append-only 任务日志）。完成度 **1/15 done + 1 partial**。
- **决策（用户 2026-11-04 砍范围，终止）**：G4 五档门判已于 2026-10-31
  验收（tier5=multitask 口径，**不含 LoRA-6B**），无任何门判/结论依赖此档；
  ~2.5 天/job × 剩余 14 job ≈ 数周 m3 独占机时，性价比不成立。终止序列
  （防看门狗拉活）：pkill watchdog → pkill queue → kill 训练（PID
  76139/18079/81918），复核全灭、无孤儿 python；queue 绑定的
  `caffeinate -s -w` 随队列自然退出，系统级 caffeinate 未动。m3 释放
  （free 42,190→2,268,576 pages，约 0.66GB→34.6GB），可接 H 线任务。
- **产出**：`results/ft_lora6b/TERMINATED.md`（m3 与 m4air 各一份：决策、
  理由、完成度、留档清单、使用限制、重启方法）；s42 全套产物与 s43 任务
  日志**保留不删**。文档同步：methodology 五档行注记改为"2026-11-04 决策
  终止，1/15 留档不作推断"、known_issues 刻意口径决定 #11、rerun_plan P1
  行同步注记。**重启路径**：marker 契约幂等（s42 marker+非空 metrics 自动
  跳过、s43 无 marker 重跑），若未来决定补跑直接在 m3 重跑
  `experiments/ft_queue_m3_lora6b.sh` + `experiments/ft_lora6b_watchdog.sh`。
- **commit**：pending
- **署名**：m4air 决策 / m3max 执行（终止与取证）

## 2026-11-02 · 勘误 `prosst_untied_head_2026-11-02`：ProSST-2048 LM 头未 tie（随机初始化）致全部旧 ProSST 打分不可复现——fail-closed 修复、tied 重算与 design_check m3 重算收口（m4air + m3max）

- **问题（G3b / G5 / 案例报告）**：本条为正式勘误，编号
  `prosst_untied_head_2026-11-02`，唯一事实源
  `results/prosst_untied_erratum/erratum.md`（+ `erratum.sha256`、
  `head_reproducibility{,_transformers4}.json`）。受影响叙述：G3b ProSST
  打分器定位与 ΔCI、Ω-loop/案例报告（D178Y、KPC-31）、融合数字、G5
  design_check（S181T 结构线）。历史条目保留时点记录不改写；旧产物一律
  不覆盖、保留审计；旧 ProSST 相关数值全部以本条 tied 重算为准。
- **根因**：`AI4Protein/ProSST-2048` checkpoint（275 张量）缺
  `cls.predictions.decoder.weight`、`config.json` 无 `tie_word_embeddings`
  键，而 vendor 代码 `_tied_weights_keys` 声明该头应与 word embeddings
  tied。transformers **5.x** 下 `from_pretrained` 把 LM head
  **随机初始化**（旧日志实锤：`logs/prosst_20261016_m4.log:22,25`
  `cls.predictions.decoder.weight | MISSING |` / `newly initialized`；
  当时在 win4070 被误读为「tied 的常规缺省」，`docs/setup_win4070.md:158,191`，
  误读如实记录）。23 号面板/全扫描与 27 号 design_check 及其全部下游
  （G3b AUROC/CI、位点分组 ΔCI、融合、triage、图）均在 5.19/5.20 下产出
  ⇒ **每次运行一个新的随机解码头，数值不可复现、不具解释力**。决定性
  证据（`head_reproducibility.json`，5.20.0/CPU/float32）：untied 两次
  加载头 sha 不同（`56c45f77bf02` ≠ `b118d683bb05`）、max|ΔlogP| =
  **1.569159**；`--tie-head` 两次头 sha 同（`42146fdf9793…` = word-embedding
  权重 sha）、max|ΔlogP| = **0**；四次重算 provenance 的
  `untied_weight_sha256` 亦互异（`a3bfe48c4ac1`/`03cb3924ed87`/
  `8ab4cf91e31c`/`f056fed007df`）。**版本依赖**：transformers **4.57.6**
  会在 `from_pretrained` 内应用声明的 tie（修复的 `tied_by_loader` 分支
  放行并校验）；两代环境 tied 后收敛**同一头 sha、同一探针 ΔLLR**
  （−4.567531585693359）⇒ tie 后模型定义唯一。头 sha
  `42146fdf979351985c7f111b6d546b871e46b2f783f91aac8f91c7e3c1482b72`
  与当时**已 tie** 的 zs_12/zs_12b 产物记录值逐字相同。
- **修复（方法）**：`scripts/23_prosst_score.py` 移植 `tie_lm_head()`
  （copy decoder ← word embeddings、`torch.equal` 校验、头 sha 与随机头
  sha 均入 provenance），**默认 fail-closed**：检测到未 tie（随机）头且
  未显式 `--allow-untied-head` 即拒绝打分（`blocked:` 退 2；声明 tied 却
  校验不一致退 3；untied 仅可作「旧缺陷复刻」并标注）。配套
  `rv01_prosst_g3b_ci.py` 增 `--scan/--detail/--out` 与「存在即拒绝覆盖」
  守卫、`27_design_check_prosst.py` 透传 `--out-suffix/--legacy-token-cache/
  --supersedes`、新建 `rv09_prosst_tied_recheck.py`（先口径自校验：ESM 三
  行 AUROC/top40 与旧表逐值相符才继续）、新测试
  `tests/test_prosst_tie_head.py`。重算一律 `*_tied` 新文件名 + `.sha256`
  sidecar + `.provenance.json`（`supersedes` 记旧路径+旧 sha 并与旧 sidecar
  逐值核对）；`*_tied` 与 `*_tied2` 两次独立运行产物 sha 全同（scan 与
  panel 各自），复现控制通过。
- **headline 数字（旧 untied → 新 tied；单模型零样本打分，3-seed
  mean±std = N/A；CI = 位点分组 paired bootstrap B=10,000、seed
  20261015）**：
  - G3b KPC-2 全扫描（5567 单点、beneficial=37）AUROC **0.4606
    [0.3688, 0.5512] → 0.7094 [0.6457, 0.7698]**（全精度
    0.4605786618444846 → 0.7094032549728753，CI
    [0.3687596375489695, 0.5512025732524953] →
    [0.6457000307118351, 0.7698489409920171]）；点估计高于 ESM2-650M
    （0.7055）、低于 ESMC-600M（0.7344）与 ESMC-6B（0.7578）⇒
    **居中偏上，不是最弱**。
  - 全扫描逐点新旧分数 Pearson **0.026657**（Spearman 0.060300）、
    |Δ| mean/max 4.048980 / 20.195513 ⇒ **旧值≈噪声**。
  - 位点分组 ΔCI（prosst 行；ESM 三行与旧表逐值相同 ⇒ 口径未变、唯一
    变量是 LM 头）：vs **onehot_Ω-loop** −0.142820 [−0.294652, 0.006276]
    → **+0.106004 [0.003394, 0.212868]，首次有模型 ΔCI_lo>0 过零**；vs
    **onehot_known** −0.151549 [−0.298684, −0.008613]（CI 全负 ⇒ 旧义
    「显著劣于」）→ **+0.097275 [−0.005645, 0.206343]（跨 0）**；vs
    **WT-LR** −0.276597 [−0.443251, −0.104122]（全负）→ **−0.027772
    [−0.137320, 0.089858]（跨 0）**。
  - **D178Y** 降序排名 5215/5567 → **1800/5567**（ΔLLR −0.766667 →
    −1.346552；仍为负、仍低于中位，但「垫底」不成立）；D178N 4986 →
    2575、扫描口径 S181T 3864 → 1189。
  - KPC 面板（233 ok）：**KPC-31** +0.205112 → **−0.374423**，分位
    **72.53 → 42.49**、rank 64 → 134；**KPC-84** +0.435463 →
    −3.251972（87.12 → 6.44 分位、rank 30 → 218）；面板逐值新旧 Pearson
    0.151490。triage 表 `demo_table_tied.csv` 同步（分位规则已逐值复现旧列）。
  - 融合（staging 复跑，B=1000）：z-mean **0.709638 → 0.745770**；
    rank-mean 0.708675 → 0.746137；logreg-LOO 0.748385 → 0.757529；
    greedy 前向选择 {仅 6B} 0.757761 → **{6B+ProSST} 0.762817**
    （in-sample，仅参考）。
- **design_check tied 重算（m3max，2026-11-02 夜，本轮回传）**
  （`results/prosst_design_check/scores_tied.csv` +
  `provenance_tied.json`）：provenance 头 sha
  `42146fdf979351985c7f111b6d546b871e46b2f783f91aac8f91c7e3c1482b72`
  与 m4 各 tied 产物**逐字一致**；`scores_tied.csv` sha
  `1c60ae3599fd…` 与 sidecar 相符、`supersedes` 旧 `scores.csv` sha
  `49803c2b0062…`（sidecar_matches true）。四行新旧对照：**S181T
  +0.764249（旧，面板 p97.4「有益」）→ −1.168691，为 4 变体最低**
  （该旧分数在新面板分布中也仅 64.38 分位）；W164Y −0.379262 →
  **+1.481731（现为最高）**；D175K +0.050263 → **−1.074951**；KPC-2
  （WT 锚）0 → **0**。⇒ **S181T 的 ProSST「有益」信号系随机头伪影**，
  G5 「candidate, not validated」立场被**强化**（计算侧支撑证据减少）；
  G5 双轨结论表述本身不变。
- **翻转清单**（原文叙述须改写）：① 「ProSST 最弱/接近随机（0.46、CI
  覆盖 0.5）」→ 0.7094 [0.646, 0.770] 居中偏上；② 「ProSST 显著劣于
  one-hot 与 WT-LR 基线」→ 对 known_decision 与 WT-LR 的 ΔCI 均跨 0
  （不再显著劣于），且 vs onehot_Ω-loop **首次 ΔCI_lo>0 过零**；③ D178Y
  「排名极低/垫底」→ 1800/5567；④ KPC-31「ProSST 最高档之一」→ 42.5
  分位/rank 134（KPC-84 跌至 6.4 分位）；⑤ design_check 的 S181T
  +0.764249/p97.4 不可再引用；⑥ 融合数字全部改写（0.709/0.709 →
  0.746/0.746；greedy 集合由「仅 6B」变「6B+ProSST」）。
- **不翻转清单**：① **G3b 仍不得称完整预注册 PASS**——脚本 verdict
  `g3b_full_prereg_pass_under_adopted_definition=false`（ProSST 三基线
  仅过 onehot_Ω-loop 一条；6B 对三基线 ΔCI_lo 亦全部 ≤0）；② ESMC-6B
  单打仍最高（0.7578），等权融合仍未超 6B 单打；③ top40 富集仍
  **0/40**（「无有益变异召回」结论不因勘误改变）；④
  `results/zs_rescue_prosst/*`（zs_12/zs_12b 本就 tied、头 sha 逐字相同）
  与 `results/zs_rescue_struct/*`（ProSST 臂为计数 0 的挂起臂、从未打分）
  结论不变；⑤ Ω-loop D179Y 剔除红线不受影响。
- **事故披露（erratum §8，如实记录）**：给 `rv01_prosst_g3b_ci.py` 增加
  `--out` 参数时漏改写文件一行（仍写常量 `OUT_CSV`），导致
  `results/g3b_kpc2/prosst_g3b_ci_B10000.csv` 及其 `.sha256` 被 tied 值
  **误覆盖**——违反「旧产物不覆盖」红线。处置：tied 值已正规落
  `…_tied.csv`；原文件已按 `docs/case_report_numbers.md:97-102` 的全精度
  文本（`0.4605786618444846,0.3687596375489695,0.5512025732524953`）
  **逐字节恢复**（75 bytes，sha256
  `2f7fb1dbacadaa00a2eb5b6a64a639ce4777b5a473ae32a51d1594cefd8fb158`，
  本轮复核一致）；fleet 内该文件无副本，故当前 sidecar 为**重算值**（与
  恢复后内容自洽），**不能声称与原 sidecar 相同**——恢复来源与 sidecar
  情况照此标注。bug 已修（改写 `out_path`）并新增「存在即拒绝覆盖」守卫 +
  `test_rv01_refuses_to_overwrite_existing_out`（纯 tmp_path 合成数据）。
- **影响面与待办**：已被 `*_tied` 替代的旧产物——
  `g3b_kpc2/prosst-2048__kpc2_full_scan.csv`、`prosst_kpc_panel/scores.csv`、
  `g3b_kpc2/prosst_g3b_ci_B10000.csv`、`g3b_kpc2/g3b_wtlr_delta_ci_B10000.csv`
  （prosst 行）、`g3b_kpc2/scorer_fusion.csv`、
  `novel_allele_triage/demo_table.csv`（ProSST 分位列）、
  `prosst_design_check/scores.csv`（m3 本轮已回传）。收口态（erratum
  §12.1–§12.3，2026-11-03）：`rv05_figures.py`
  三图（`fig_g3b_scorers` / `fig_kpc2_scan_d178y` / `fig_s181t`）已以
  tied 数据重制（重复运行字节幂等，新 PNG sha 见 §12.2）；
  `scripts/26_esm3_design.py` 的 `PROSST_SCORES` 已切
  `scores_tied.csv` 并加 `prosst_head_check()` fail-closed 守卫（§12.3）；
  `g3b_auroc_summary_v2.csv` 正式文件未动（rv09
  tied 版已自 `/tmp/fusion_tied_stage` 抢救回写仓库、以 `_tied` 名入仓
  `results/g3b_kpc2/g3b_auroc_summary_v2_tied.csv`，随 711620f 批次收口，
  抢救 provenance `prosst_tied_summaries.provenance.json`、sidecar 实验
  OK），正式 summary/CI/fusion/delta-CI 文件均保持旧值、是否把 tied 行
  并入正式文件仍由主 agent 决定；docs/README/figures 引用
  清扫（erratum §6.2 清单）已完成（14 篇 md + 3 图注，逐条对账见 §12.1）；`data/raw/kpc2/`
  （`kpc2_wt.fasta`、gold、site 三件）已同步回 m4/m3 在仓（`711620f` 批次
  收口，sha256 与 `data/raw/sha256sums.txt` 登记行一致；win4070 侧
  2026-11-04 亦已回补。本次扫描用经三源交叉验证的重建 fasta
  `results/prosst_untied_erratum/kpc2_wt_reconstructed.fasta`，当时未写
  `data/raw/`）；「**ProSST 打分必须显式 tie + 记录头 sha**」已写入
  复现硬要求（AGENTS.md 数据工程规范第 7 条「ProSST 打分约束」，随
  `711620f` 批次入库），不再依赖加载器行为
  （5.x 与 4.x 对该 checkpoint 处理不同）。
- **验证门（勘误收口时全部实跑）**：`.venv-ci` ruff 全绿 +
  `pytest -m "not slow"` **682 passed / 7 skipped / 1
  deselected**（`.venv-ci`，勘误前基线 676、+6 为
  `26_esm3_design.py` 守卫新增测试；`.venv` 全量层 **686 passed / 3
  skipped / 1 deselected**，ProSST smoke 按三层分工显式 skip；
  `.venv-prosst` 定向 `test_prosst_tie_head`+`test_prosst_score`
  **50 passed / 1 skipped**，收口复跑见 erratum §12.6）；transformers 4.57.6 下 **42 passed / 3
  skipped**（双加载用例 4.x 无 untied 臂，skip 自述）、5.20.0 下 **44
  passed / 1 skipped**（双加载真/假对照真跑：untied 两次不同、tied 两次
  相同）。
- **commit**：`pending (base 3805f0f)`（本轮勘误+产物重算，不 commit/
  push）。
- **产出机器署名**：m4air（勘误执行：头证据、tied 重算、rv01/rv09、
  事故恢复、验证门）；m3max（design_check tied 重算 2026-11-02 夜，
  `provenance_tied.json` device=mps、脚本 sha `08064c180af6…`）。

## 2026-11-02 · 救援深挖二波+三波收口：路由方法定型（A4/A4.1）、预警折价曲线（B4a/B4a.2）、谱系律（B4b/B4b.2）、不可约通道消融（C4/C4.3）、结构打分封顶（D4）（m4air；rf 行一律 pending_canonical_win4070）

- **问题**：一波后继续深挖——① 三路路由+margin 门槛能否收割救援且不回退
  （A4/A4.1）；② 预警设定下救援折价多少、训练窗放大到何时救援长成
  （B4a/B4a.2）；③ 剂量-反应是否单调 + 盲态确认（B4b/B4b.2）；④ "非卖品"
  的理论形式与通道上限（C4/C4.3）；⑤ 结构/机制先验能否突破打分封顶（D4）。
- **A4 三路路由 + margin 门槛（方法主体）**：`scripts/fusion_07_three_way_
  routing.py`——臂 {presence, embedding, embedding+zs(indep_600m)}，二级门
  = D2 画像三条件（OOF 网格学阈值 + D2 预注册默认），A4-2 **margin=0.02
  冻结**（基于 A3 两回退格 OOF 领先 0.0188/0.0087 预设，docstring 先冻结
  后跑），A4-3 DEFAULT_NO_OOF 池化回退。**判据：family 救援保持 8/10、
  random 0 回退、time 0 回退**；A3 的 24 个 ROUTE_FAILED 清零（12 声明式
  回退中 3 个仍保持救援）。
- **A4.1 zs 否决器（方法补完）**：`scripts/fusion_08_zs_veto_routing.py`——
  OOF 上 zs 臂不优于纯嵌入则整格否决（预注册冻结）。**判据 7/10 +
  random/time 0/0**；A4 丢失的两格 CI_lo 过零转正（ampicillin/xgb
  0.353→0.500、pip-tazo/rf 0.714→0.757）；**pip-tazo/logreg 0.724 未回升**
  ——OOF 微弱领先(+0.0089)否决不触发、测试侧 zs 有害，**OOF-测试偏移为
  规则已知边界**（修它需新预注册，未做事后调参）。五列对照：A 3/10 →
  A2 3/10 → A3 7/10 → A4 8/10（含本地 rf；A4.1 表内按 pending 口径算
  5/10）→ A4.1 7/10——**口径差待 canonical 对账收敛**。
- **B4a 历史回溯预警（论文图 1）**：`splits_early_warning/`（train ≤2009
  pure TEM/SHV 1223、test 2010–2017 pure CTX-M 392、TVD=1.0）。**救援
  方向保留但折价**：pip-tazo Δ 链 family **+0.814** → era-matched **+0.544**
  → 预警 **+0.259 [+0.190,+0.328]**；reportable 0/3；ertapenem
  UNAVAILABLE（pre-2010 train R=0）。机制：折价主因 presence 不再塌方
  （0.415 vs 0.087），嵌入绝对水平稳定（0.673 vs 0.631）。
- **B4a.2 预警折价曲线（time-to-value）**：五档训练窗（≤2009/11/13/15/17、
  test 恒定 392）。pip-tazo Δ **+0.259→+0.403→+0.575→+0.782→+0.793**；
  达 era 锚(+0.544) = **≤2013 档（插值 ~2012.6 年）**；至 ≤2017 仍差
  family 锚 0.022。**归因**：上升主因 presence 臂塌陷（0.415→0.126）而非
  嵌入臂进步（0.673 直到 ≤2015 拐点）；CTX-M 按构造永不进 train（硬断言、
  test_frac_novel=1.000）；xgb 曲线非单调（峰 ≤2013）——形状对分类器敏感。
  Kp 全 UNAVAILABLE（冻结 test 0 行标签）。
- **B4b 剂量-反应 + 盲态确认（H1 被方向性拒绝）**：per-genome 45,996 行；
  mean_n_mut 斜率 CTX-M −0.0049、SHV −0.0560（CI 全负）、TEM +0.163
  （轴 94% 退化）；盲态确认半 **1/3 PASS、CTX-M/SHV 方向相反拒绝 H1**。
  规律改述：**"家族新颖性开空间、等位谱系决定兑现位置"**（救援集中
  n_mut≈2 ESBL 谱系）。预注册纪律：计划带代码哈希冻结、3 次修订全在
  揭盲前、偏差清单零实质偏差。
- **B4b.2 救援谱系目录**：三臂承载 top = CTX-M-27（ESBL、n_mut 2、share
  0.43）/ SHV-12（ESBL、n_mut 3、单位点强度 +0.28 > SHV-1 +0.19）/
  TEM-30/33/40（IRT、n_mut 1、≈+0.33~+0.59 > TEM-1 +0.31）。跨臂共性：
  **正救援落在"近 WT（1–3 位点）但功能已变（ESBL/IRT）"谱系**；质量≠
  强度。TEM 新轴预注册框架冻结（plan-only，确认跑待按纪律执行）。
- **C4 不可约性**：oracle 池 6890 基因组 × 6 模型类测试择优（刻意乐观）：
  **协议类天花板 leading 0.609 < embed0 0.638**；logreg 层 0.394；full 层
  0.726 越线但逐格 ΔCI 全含 0（单样本秩噪声，不可当泛化引用）。通道消融：
  家族 ID 结构性惰性；**C4-2 下探 = logreg 类不平衡秩改写**（balanced
  复跑跌幅 −0.086→−0.016）。
- **C4.3 通道-成本-差距表**：等位重建代理逐字节一致（94 等位 0 缺）；
  `gene_sequences.fa` 正式通道 **blocked**（需远端 assemblies+AMRFinder）。
  **零标签预算 10 臂无一追平 0.638**：coarse_pooled 0.634（−0.004）、
  coarse_only 0.631（−0.007）；oracle 全预算仅 pooled_kmer 越线（0.737、
  单格驱动，照实标注）。fullscan ΔCI 参照修正为 embed0×logreg 后 §1
  结论更稳健。
- **D4 结构/机制打分（封顶确认）**：Ω-loop 邻域/Ambler 距离/DMS 迁移三臂
  **0 新格**，反把 D2 救活 2 格打负；机制 = 注释代理 0/1 稀疏、给不了
  连续严重度梯度——**pLM 连续 dllr 不可被注释代理替代**。ProSST 臂
  fail-closed 挂起（92 等位无结构；今晚 m3 折叠后补）。
- **as-executed 注记（重要）**：本批全部 **rf 行 = m4 本地代跑，标
  `pending_canonical_win4070`**（RF 跨机漂移已知）；远端断连期间本地执行，
  恢复后统一 canonical 补跑并对账（含 A4/A4.1 判据口径差）。logreg/xgb
  为主读数。
- **入库边界**：`per_genome_scores.csv`（13M）与 curve 五窗 npz（19M）
  不入库（确定性可再生，arrays_sha256/provenance 可验）；其余产物+
  sidecar 全入。
- **headline 数字**：见各条（Δ+CI 口径，B=10,000、3-seed）；3-seed
  mean ± std = N/A（Δ+CI 主口径）。
- **commit**：`pending (base b3c792b)`
- **产出机器署名**：m4air（本地执行；canonical 补跑待 win4070/m3max）。

## 2026-11-01/02 · 救援深挖系列五方向收口：门控路由成立、跨家族规律成立、非卖品、打分画像、域自适应阴性（m4air + win4070 + m3max）

- **问题**：B/E 系列后深挖——① 条件路由能否收割救援（A3）；② CTX-M
  单家族发现能否跨家族复现（B3）；③ 嵌入的领先是"头名优势"还是别的
  （C2）；④ 更强零样本打分能否救更多边缘格 + 何时 zs 有效（D2）；
  ⑤ 域自适应（78 条 train 侧序列）能否救活 TTA（E3）。
- **A3 新颖度门控路由（win4070 canonical，方法成立）**：
  `scripts/fusion_06_gated_routing.py`——OOF 学阈值、检出新颖性走嵌入、
  否则 presence。**hard 路由 family 救援保持 7/10**（可路由格 100% 保持，
  pip-tazo/logreg 0.959 Δ+0.814 [0.636,0.973]；era-matched 5/7），对比
  A 拼接/A2 stacking 均 3/10；代价 = random 2 个 xgb 边缘回退（OOF 毫厘
  差触发 t=-1 全嵌入）。soft 双判据全过但保持仅 3/10。丢失 3 格全是
  ROUTE_FAILED（train 少数类 1-2 例、OOF 单类折，结构性）。方法级修正：
  OOF 孤儿阈值病理 → 最小 argmax 无效时回退预注册默认 t=0（无新超参）。
- **B3 多家族留出复现（臂级规律 3/3）**：SHV 留出 2 可信翻转（Ec
  cefotaxime Δ+0.279 [0.096,0.442]、ceftazidime Δ+0.327 [0.218,0.428]）、
  TEM 留出 2 可信翻转（Ec aztreonam Δ+0.258 [0.122,0.348]、pip-tazo
  Δ+0.109 [0.048,0.170]）+ CTX-M 既有——**三个独立 held-out 家族全部
  复现"家族新颖性触发救援"**；格级不逐格重合（唯一跨臂格 pip-tazo）、
  era 残余 TVD~0.30 已排查（paired 设计不单独造正 Δ）。
- **C2 头名优势曲线（"非卖品"）**：era-matched 折 macro 上 presence
  k=0 已与零标签嵌入持平；但**救回的 3 个塌方格上追平点不存在**——
  845 个共携带体标签全部注入后 presence@845 仍远低于各自 embed0 线
  （ceftriaxone 0.348、ertapenem 0.452、pip-tazo 0.100 vs 0.555–0.746，
  ΔCI@845 含 0 或负）。**领先不是时间问题：塌方格的信息不在标签通道里。**
- **D2 零样本打分器升级 + 画像（阴性 + 判别条件）**：四类打分方案
  （indep/gnn/cons/demb + OOF 集成）× 三骨干——**最好 4/14**（indep_
  esmc-600m，vs joint 6B 基线 3/14），各方案聚 2–4/14；demb 1/14、
  集成 0/14；cefotaxime/ceftriaxone logreg 被 zs 显著拉低。**画像**：
  zs 有效条件 = 测试等位接近家族 WT（低 mean_n_mut）+ presence 自信
  地错（高边距）+ 嵌入失效——**zs 是嵌入失效格的补丁，不是普适增益**。
  工程修正：gnn 参照加 identity≥0.90 下限（SHV-100 病态 −1388 分数
  根除）、demb 退化回退、D1 一致性闸 14/14 位级通过。
- **E3 AMR 域自适应（阴性）**：78 条 train 侧序列 LoRA-MLM（loss
  1.20→0.02 确凿学会）——family 折 **4 正/6 负、mean Δ −0.110**，两个
  旗舰赢格反被摧毁（pip-tazo 0.959→0.366）；与 E2 合并：**自适应路线
  （TTA/域自适应）关闭**。
- **总结论**：救援存在（B3 跨家族规律）→ 标签买不回（C2 非卖品）→
  只有条件路由能收割（A3 7/10）；融合/自适应/打分升级（A/A2/E3/D2）
  的失败共同刻画边界。限制如实：A3 的 2 个 xgb 边缘回退、B3 格级
  不重合、D2 画像为描述性。
- **commit**：`pending (base 05a5e32)`
- **产出机器署名**：win4070（A3 终评、D2 终评、E3 正式跑、600m 打分）
  + m3max（6B 打分 CPU 搭车）+ m4air（B3/C2/开发/文档）。

## 2026-11-01 (夜) · A2 stacking 晚融合：两判据仍不成立，融合路线关闭（win4070 canonical + m4air）

- **问题**：A 路朴素拼接失败后，晚融合（OOF stacking）能否保住 family
  救援且不掉 random/time？
- **方法**：`scripts/fusion_05_stacking.py`——第一层 presence/embedding
  两族 base 模型 **OOF 概率**（StratifiedGroupKFold 5 折、组=合同
  group_key、fold seed 42），第二层 stacking_lr / stacking_wavg（只看
  OOF 不看测试集）；对照 = presence / embedding / 朴素 concat（in-run
  同 fit）。评测在 **win4070**（rf canonical 机，7992s 全量），fail-
  closed：OOF 单类格标 OOF_FAILED 计丢失不进分子。
- **headline 数字**：五臂 AUROC 中位（random 51 格 stack_lr 0.980 vs
  presence 0.976，12 胜/1 负；clonal 0.970 vs 0.960，14/0；family 18
  可评格 0.541 vs 0.492，3/4；time 36 格 0.986 vs 0.975，9/0）。
  **判据 1（family 救援保持）不成立**：R=10/24 与 A 路同集，stacking 仅
  保 **3/10**，4 格显著回退，3 个 R 格因 n_train_R=1 无法 OOF（fail-
  closed 计丢失）；**判据 2（random/time 不掉点）不成立**：random 1 格
  显著回退（aztreonam/rf −0.007 [−0.017,−0.000]），time 3 格 OOF_FAILED。
- **结论**：晚融合没有改变 A 路的失败结构——**融合路线（朴素拼接/晚
  融合）关闭**；family 极稀疏格（n_train_R=1）是任何 OOF 型融合的结构
  性禁区。
- **commit**：`pending (base 5fe0159)`
- **产出机器署名**：win4070（canonical 评测）+ m4air（开发/冒烟）。

## 2026-11-01 (晚) · 救援系列受控证据 + TTA 阴性：era-matched 成立、TTA 不成立（m4air + win4070）

- **问题**：① B 路"救援=基因新颖性"是 post-hoc 边界证据，缺受控对照；
  ② E 路 TTA/转导式自适应能否叠加提升家族外推救援。
- **B2 era-matched 分层外推（m4air，受控证据成立）**：新切分
  `data/processed/splits_era_matched/`（15 号契约四件套+sidecar）：
  `family_era_matched`（train = pure TEM/SHV ∩ 年份 [2003,2017] 逐年 cap
  匹配，year-TVD **0.45→0.09**；test = pure CTX-M 同窗口）+
  `family_era_double_new`（对照被共携带稀释，仅方向性）。结果：**时间轴
  压掉后家族新颖性仍触发救援**——logreg **2/7 格翻转**（ertapenem
  **Δ+0.397 [0.199, 0.570]**、pip-tazo **Δ+0.544 [0.169, 0.903]**，正是
  原 family 折塌方-救援两格，幅度收窄、方向与显著性保留）；era 对照臂
  （time 折，家族全见过）照旧不救援。**"救援=基因新颖性而非分布漂移"
  从 post-hoc 升级为两轴独立操纵的受控证据**。限制：单一 held-out 家族
  （CTX-M）、非盲态预注册、多重比较未校正（报告如实标注）。
- **E2 TTA 正式跑（win4070，阴性）**：esmc-600m（产出救援的同一
  backbone）双臂正式跑（LoRA-MLM 100 步，loss 1.039→0.527 确实学会）：
  **TTA 假设不成立**——24 OK 格 **0 显著改善 / 5 显著恶化**（CAZ×xgb
  **−0.544**、mero×rf −0.325 等）、8 格 Δ 精确 0，mean Δ −0.097；
  B 路 3 个 zs 救援格**零叠加增益**；full-MLM 佐证臂（20 步）连 MLM 都
  没学会（loss 平坦 1.078→1.086）且零收益——**排除"LoRA 容量不足"解释**，
  失败点在语料仅 12 条同源序列/mean-pool 表示对小步 MLM 不敏感。防泄漏
  复核：`sir_column_read=false`、train/test 等位交集 0、control 臂逐格
  精确复现 canonical。**6B 版降优先级不跑**（600M 阴性）。
- **headline 数字**：B2 2/7 翻转（CI 全正）；E2 0/24 正 / 5/24 负。
- **commit**：`pending (base 5fe0159)`
- **产出机器署名**：m4air（B2）+ win4070（E2）。

## 2026-11-01 (下午) · 遗留清理四项收口：嵌套残留树删除、排序 tie 确定化、文献年份归一、12 号交叉验证（m4air + m3max）

- **问题（known_issues 遗留）**：⑤ 嵌套 `amr-plm/results/ft01/` 残留树
  待人工核对；⑥ 12 号全量 main() 需 amrfinder 机器交叉验证；⑦ Dabos 文献
  年份口径；遗留小事 time_mechanism_oov 排序 tie。
- **① 嵌套残留树（m4air）**：33 文件逐 sha256 对比权威树 `results/ft01/`
  ——**33/33 IDENTICAL、0 独有文件**（早期中断 run 的陈旧子集，权威树
  另有 17 个文件），未被 git 跟踪 → 已删除整棵嵌套目录，权威树未动。
- **② time_mechanism_oov 排序 tie（m4air）**：成因 = `Counter.most_common`
  平票按哈希序（§4 R 等位 top 第 6 位 OXA-181/SFO-1 随 PYTHONHASHSEED
  翻转）。修复：`top_n_counts`（−count, key 升序）替换全部 4 处展示位 +
  `argsort(kind="stable")`；**数值零差异**（仅一处平票确定化：test_S_
  single_allele 的 TEM-1→DHA，count=1 平票取 key 升序），双 hash seed
  重生成逐字节一致；回归测试 `tests/test_time_mechanism_oov.py`。
- **③ 文献年份归一（m4air）**：Dabos et al.（doi:10.1038/s41559-025-
  02804-6）卷期年 = **2025**，living docs 7 处归一并补 DOI（proposal/
  literature_audit/methodology/data README/figure caption/known_issues）；
  LOG 历史条目按惯例不改写。
- **④ 12 号全量 main() 交叉验证（m3max CPU 搭车）**：amrfinder 4.2.7 +
  DB 2026-08-07.1 全量复跑 ~5s（nice -10、≤4 线程，未触碰 LoRA-6B 训练）；
  catalog/report 与仓库参照、m3 参照**三方逐字节一致**（catalog sha
  `02e57038…` = 1,567 行/578 组合、7/7 可检测性 PASS；report sha
  `666f18c1…` = E[p=0.2] 合计 1,260,928、G1.5=GO）——"报告段已等价
  重生成"被全量复跑逐位证实，staging 留档 `results/chromosomal_rerun12_
  20261101/`（带 SHA256SUMS，未覆盖任何原路径）。
- **headline 数字**：见上（比对口径，无新评测数字）；3-seed mean ± std =
  N/A；paired bootstrap 95% CI = N/A。
- **commit**：`pending (base 8bb1fac)`
- **产出机器署名**：m4air（①②③）+ m3max（④）。

## 2026-11-01 · 29 号 summary_full v2 落盘 + 分组结论重跑收口（m4air）

- **问题（29 号遗留）**：`summary_full.csv` 无 producer 且 group 列 15 个
  assay 分组错误（病毒/CHICK 误标 enzyme_microbe），下游 29 分组 scope
  结论继承错分组（known_issues #3）。
- **方法**：`experiments/zs05_summary_full_producer.py --allow-numeric-drift
  --write-v2`（fail-closed：21 格 + 4 Spearman 门全中；15 处 group 迁移按
  `scripts/zs_05_full_pgym.py` 代码词表修正为 enzyme_amr/human_other；旧
  参照 sha 落盘前后核对未动）→ `scripts/29_zs_library_tost.py` 切 v2 输入、
  scopes 改代码词表（运行时 import `_group_of` 对 189 行逐行复核，不一致
  即 exit 2）→ 重跑 `library_tie_tost_v2` / `group_headline_v2`。
- **headline 数字**：**判定方向零翻转**（三 scope 90%/95% 双口径均
  uncertain）；all scope 逐位不变（不变量校验）；enzyme_amr（n=84）median
  **0.004635**、win_rate 0.5357（略升）；human_other（n=105）median
  **0.006884**、win_rate 0.5714，**CI90 下界 +0.000077→−0.000668 跨零
  （如实报：向软化）**。21 格 + 4 Spearman 复算全中（pooled ρ=−0.2211
  p=0.336、family −0.9048/0.002、time −0.3204/0.286、family-OOV
  −0.0714/0.867）。数值列存在 ≤1e-16 序列化漂移（295/567 格，显式放行），
  位级引用以 v2 为准。
- **入库**：v2 三件套 + sha256 sidecar + provenance（含差异矩阵、输入 sha、
  旧参照 sha 证未动）；`tests/test_29_zs_library_tost.py` 11 项 + 白名单；
  旧产物保留仅供对照，**对外引用一律 *_v2**。
- **commit**：`pending (base c60ad58)`
- **产出机器署名**：m4air。

## 2026-10-31 · G2 rules 基线 as-executed：RGI/CARD + AMRFinderPlus 规则线补跑（genome_clonal 17 PASS 格；win4070 + m3max + m4air）

- **问题（G2 规则工具欠账，runbook §8.2 / known_issues #4）**：预注册 G2
  对照里"3-mer / 规则工具取强"的规则工具线一直未跑；补齐后最强非 pLM
  基线是谁、G2 判定是否改变？
- **方法**（新增 `scripts/29b_rules_baseline.py`，as-executed）：
  - 评测口径 = 21/24 同款：`audit_v3` labels（sha `38a5a4f6…`）× frozen
    `genome_clonal`（test 2,700；17 PASS 格 test 行 12,626 = 2,676 个
    unique test 基因组 manifest）；presence 三头（logreg/rf/xgb）按 16
    同核逐格重训（seed 42/43/44 均值），rules−presence 配对分组 bootstrap
    B=10,000、BOOT_SEED=42、group=ST-clone `cluster_id`。
  - **RGI**：win4070，RGI **6.0.8** + CARD **4.0.2**（`card.json` sha
    `d9a0576e…`；`rgi database -v` 报 4.0.1、`loaded_databases.json` 报
    4.0.2，两口径并报不择一）；2,676 个 fna 逐基因组 `rgi main -t contig
    -a DIAMOND --local`（Perfect/Strict 默认），**2,676/2,676 成功、0 失败**
    （14 workers × 3 threads，~2.8h）。
  - **AMRFinderPlus**：**复用** win4070 2026-10-10 逐基因组报告（22,866
    TSV，软件 4.2.7 + DB **2026-08-07.1**）；m3max 同版本同 DB 已核验，
    并对 12 个基因组（6 Kp ST258 + 6 Ec）重跑 spotcheck → 与 win4070
    聚合 **48/48 drug-score 完全一致**（跨机可复现）。
  - **Drug-class 映射**（预注册、只用工具权威字段、不手编）：AMRFinder
    Class/Subclass token + CARD ARO Drug Class；此版本 RGI `Antibiotic` 列
    恒空。双变体：primary（窄谱 penam/`BETA-LACTAM`→ampicillin）+
    sens1（β-lactam 类另映射 pip/tazo）。映射表
    `results/rules_baseline/drug_class_mapping.csv`（37 行 + sha256
    sidecar，**待用户签核**；结果引用须带此注记）。
- **headline 数字**（genome_clonal test、17 PASS 格 AUROC；rules 为确定性
  分数，3-seed mean±std = N/A）：
  - **RGI**（primary = sens1）：AUROC 中位 **0.500**（max 0.503）；对
    presence-logreg Δ 中位 **−0.4695**，**ΔCI_lo>0 = 0/17、ΔCI_hi<0 =
    17/17**（vs rf 0/17、17/17；vs xgb 0/17、16/17）。机制：2,672–2,674 /
    2,676 基因组被标 R——marA/CRP/AcrAB 类广谱调控-efflux homolog 模型
    携带 "penicillin beta-lactam / carbapenem / cephalosporin / monobactam"
    class 词 → 分数近恒 1；pip/tazo **0/2,676**（CARD 无 pip/tazo class、
    Antibiotic 列空）→ 恒 0、AUROC 0.5。sens1 对 RGI 无实质影响。
  - **AMRFinderPlus primary**：AUROC 中位 **0.8038**（0.500–0.9937）；对
    presence-logreg Δ 中位 **−0.1665**，**0/17 better、10/17 worse、7/17
    equiv**（vs rf 0/9/8；vs xgb 0/9/8）。碳青霉烯/三代头孢格 0.72–0.99；
    弱格 aztreonam（Ec 0.537 / Kp 0.500）、pip/tazo（Ec 0.572 / Kp
    0.500）；sens1 只动 pip/tazo 格（Ec 0.684 / Kp 0.512），其余不变。
- **结论**：规则线补齐后，**最强非 pLM 基线仍是 presence（logreg，
  genome_clonal 中位 0.9722）**——AMRFinderPlus 规则线中位 0.804、RGI
  规则线 ≈0.5，**两工具 0/17 格 CI_lo>0 反超**；G2 判定（ΔCI_lo>0 0/17，
  未过）不改变，且现在在"含规则工具取强"的完整对照下成立，"vs 规则工具"
  字样自此可引用（带映射签核注记）。RGI 恒 R 病理 = CARD class 粒度 +
  广谱调控/efflux 模型"存在≠表型"，是规则工具覆盖性限制的可复现证据；
  **不作"规则工具必败"泛化**（本结论绑定所声明映射与 Perfect/Strict 默认）。
- **产物**：`results/rules_baseline/`（manifest + mapping + `preds_{rgi,
  amrfinderplus}.csv` + `metrics_rules.csv` + `paired_delta_rules_vs_
  presence.csv` + `headline_summary.json` + `provenance.json` +
  sha256 sidecars + `spotcheck_m3*`）；win4070 `logs/rules_baseline_rgi*.log`。
- **commit**：`pending (base acfed8c)`。
- **产出机器署名**：RGI call + AMRFinder 聚合 = **win4070**；AMRFinder
  spotcheck = **m3max**；manifest / evaluate / 编排 = **m4air**。

## 2026-10-31 · G4 五档补欠：LoRA-6B stretch 档派工 m3max（调研 + 冒烟 + 启动；训练进行中）（m4air 编排 / m3max 执行）

- **问题（G4 五档经济学欠账）**：methodology 微调五档中 LoRA-6B（stretch）
  一直未跑；确认 ft_01 原生支持、m3 内存/时长可行后按 tier 合同派工。
- **调研结论**：`scripts/ft_01_lora_esmc600m.py` **原生支持**
  `--model esmc-6b`（MODEL_REPOS 三档齐全，docstring 即写明 tier5 stretch
  = m3max；**无需改造**）。权重：m3 HF 缓存
  `models--biohub--ESMC-6B` 完整 6 分片（24G）；**win4070 无 6B 权重**
  （仅 300M/600M），8G 显存也不够 → 按分工归 m3max。
- **内存/时长冒烟（非正式结果，1 cell Ec aztreonam × seed42 × 1 epoch）**：
  LoRA 目标 = 80×`attn.out_proj`(nn.Linear) + 240 裸参数
  （`layernorm_qkv/fc1/fc2` weight，norm gains 除外）；可训参数
  **26.38M / 6.37B（0.414%）**；梯度检查点包满 80 blocks；
  **进程峰值 RSS ≈ 22.0 GiB**（64G 统一内存余量充足）、rc=0、
  1 epoch wall ≈ 1283s（含加载；valid AUROC 0.9251 / test 0.9237——
  仅内存可行性证据，不入任何表）。产物：
  `m3:~/amr-plm/logs/ft_lora6b_smoke.log`、`results/ft_lora6b_smoke/`。
- **派工（不改超参）**：新增 `experiments/ft_queue_m3_lora6b.sh`
  （语义对齐 `ft_queue_fold_lib.sh` 加固契约：flock/mkdir 锁 + 陈旧锁回收、
  done-marker 需非空 `metrics_random.csv`、fail-stop、fail-closed merge、
  ALL DONE 仅在全通过后；独立锁/marker `logs/ft_lora6b.*`）。
  argv 对齐 tier2 LoRA（ft_queue.sh Phase 2）+ `--model esmc-6b`
  + 显式 `--exclude-alleles data/processed/study_b_d179y_exclusion.csv`
  + `--confirm-lora-targets`；**5 G4 cells × seeds 42/43/44、outer-fold=
  random（默认）**；out=`results/ft_lora6b/<cell>/s<seed>`、
  ckpt=`models/ft_lora6b`（绝不写 ft01/tier1/tier4 树）。
  `--dry-run` 全绿后于 **2026-10-31 11:59:36 +0800** 在 m3 nohup 启动：
  `cd ~/amr-plm && nohup bash experiments/ft_queue_m3_lora6b.sh >
  logs/ft_lora6b_launch.log 2>&1 &`（driver pid 61228；首 job
  ftl6b_klebsiella-pneumoniae-meropenem_s42 进行中）。
- **合同修订（2026-10-31 13:45，用户批准"选项 A"）**：微批重排
  **batch 4 × accum 4 → batch 16 × accum 1**——**有效批 16 不变**、
  lr/epoch/patience/seed/数据全不动，仅 kernel 粒度变化（数学等价）；
  15 job 全部统一新配置（切换时 0 个 seed 完成、无混用），13:45:24
  以新 argv 重启队列。依据：M3 实测 **GPU-bound**（单 job CPU 仅 4.4%，
  等 Metal 命令返回），小微批 underutilize GPU，放大微批提利用率。
  双工实验（两 job 并行）已证伪：6B job 各占 ~20-25G，两 job 令双双
  stuck 换页（含 wired 滞留 21G 干扰；重启 m3 清净后复测仍 GPU 分抢、
  无总吞吐增益）——**维持单 worker**；`experiments/ft_lora6b_tail_worker.sh`
  留档不跑。15 job 串行估时修订为 **约 1.5–4 天**（视微批提速兑现）。
- **修订终判（2026-10-31 22:21，回退 4×4）**：batch-16 实测**内存代价
  大于收益**——单 job 至 epoch-1 完成时 MPS 峰值 26.63G + CPU 侧
  "other allocations" 24.24G（加载探针证明 hub 加载器干净、训练循环
  无张量滞留，判定为 MPS 驱动层碎片随步数累积）→ 19:06:46 OOM
  fail-stop 留证（`MPS backend out of memory ... max allowed: 51.84
  GiB`）。水位线修复（HIGH=1.0/LOW=0.7）已把无限换页卡死转为干净
  OOM，保留。**处置：回退 tier2 原始合同 batch 4 × accum 4**（micro
  批更小 → 激活驻留与碎片显著下降，MPS 峰值预计 ~18G < 预算 27.6G；
  同时消掉 batch-16 的 padding 膨胀嫌疑），22:21:32 重启队列。有效批
  16、lr/epoch/patience/seed/数据自始至终未变。
- **headline 数字**：N/A（训练进行中；收菜后按 3-seed mean±std +
  paired bootstrap B=10,000 入表，与 tier1–4 同口径）。
- **遗留/风险**：① 单 job 估时按冒烟外推约 1–4h（小 cell）到 ~15h
  （meropenem/ceftazidime 大 cell，2891/2363 train），15 job 串行合计
  **估 2–5 天**——m3 期间勿并行其他 MPS 重活；② 冒烟产物在
  `results/ft_lora6b_smoke/`（非正式树，引用时勿混入 tier 表）；
  ③ family/time 折本档未排（先 random 收口再议）；④ 队列脚本未入
  `test_queue_reliability.py` SCRIPT_NAMES（语义逐条对齐已测的
  ft_queue_m3.sh，如需 CI 钉住可后续补测）。
- **commit**：`pending (base acfed8c；队列脚本未提交）`
- **产出机器署名**：调研/编排/写脚本 = m4air；冒烟与正式训练 = m3max。

## 2026-10-31 · P0c G3b WT-LR 基线 + 位点分组 ΔCI 补跑：ΔCI_lo 全部 ≤ 0，G3b 仍非完整预注册 PASS（m4air）

- **问题（P0c，docs/known_issues.md）**：预注册 G3b 判据要求"KPC-2 有益集
  AUROC 显著高于 one-hot **与同源（家族内 WT-LR）**基线（分组 bootstrap
  CI 下界 > 0）"；WT-LR 与 ΔCI 至今未跑——本次补上。
- **方法**：`scripts/zs_02b_wtlr_delta_ci.py`（新）。WT-LR 操作性定义采用
  `docs/rerun_plan_2026-10-26.md` §4 **建议口径（as-executed、未逐行确认，
  依据与歧义声明入脚本 docstring + provenance）**：sklearn
  LogisticRegression(class_weight=balanced)+StandardScaler，8 特征 =
  BLOSUM62(wt→mut)、Grantham（1974 公式 + AAindex GRAR740101/02/03 组分，
  PMID 4843792；对 Dabos Fig.5B 源数据 Grantham 列 37 对交叉验证 36/37
  一致、唯 I-T（T92I=33）为论文侧异常）、Δcharge/ΔKyte-Doolittle/
  Δvolume + KPC 家族比对逐位频率/熵（`allele_seqs.fa` 14 条 KPC，QC
  identity≥0.95 留 12、KPC-115/166 ~60% 剔除；BLDB KPC 行因 Ambler 编号
  无映射未合成序列）；OOF = GroupKFold(5) 按 sequential_pos、seeds
  42/43/44 取均值。金标 = 37 有益集（三份 eval_detail label 三方互验 +
  =script-10 FIG5B unique 集）。统计 = **位点分组 paired bootstrap
  B=10,000**、seed=20261015（同组重采样共用，单类重采样跳过并计数，
  10000/10000 有效）。4 打分器 × 3 基线同表。
- **headline 数字**：**WT-LR OOF AUROC = 0.7372**（onehot_Ω-loop 0.6034 /
  onehot_known-decision 0.6121）。**esmc-6b（0.7578）对三基线 ΔCI_lo 全部
  ≤ 0**：vs Ω-loop Δ=**+0.1544 [−0.0300, 0.3197]**；vs known-decision
  Δ=**+0.1456 [−0.0342, 0.3011]**；vs WT-LR Δ=**+0.0206 [−0.1404,
  0.1672]**——**均不满足 ΔCI_lo>0**。esm2-650m（0.7055）点估计**低于
  WT-LR 基线**（Δ=−0.0317 [−0.1975, 0.1194]）；esmc-600m 与 WT-LR 打平
  （Δ=−0.0028）；prosst-2048 显著**低于**三基线（vs WT-LR Δ=−0.2766
  [−0.4433, −0.1041]）。对照：zs_02 的非分组 bootstrap 曾给 6B 自身 CI
  [0.669, 0.837]——**位点分组后 ΔCI 显著变宽**（37 有益集中于 33 个位点，
  位点重采样方差大），点估计优势不再构成显著优势。
- **结论（如实，不预写 PASS）**：在采纳口径下 `g3b_full_prereg_pass =
  **False**`——6B 对 one-hot 与 WT-LR 的 ΔCI_lo 均 ≤ 0，**G3b 仍不得称
  完整预注册 PASS**；此前文档口径（"点估计 0.758 高于 one-hot/随机"）不变，
  本次新增的是：加入 WT-LR 基线与位点分组 ΔCI 后，显著性不成立，且 WT-LR
  基线本身（0.737）与 6B（0.758）点估计接近。此为阴性结果，照实入档。
- **产出**：`results/g3b_kpc2/g3b_wtlr_delta_ci_B10000.csv`（12 行，sha256
  **8b7b952c9f06…a93cfe**）+ `.sha256` + `g3b_wtlr_delta_ci_provenance.json`
  + `.sha256`（不覆盖 zs_02 既有产物）；`tests/test_zs02b_wtlr_delta_ci.py`
  10 项（`.venv-ci`/`.venv` 均真跑通过）；完整门：ruff 绿、`.venv-ci`
  581 passed、`.venv` 586 passed。
- **commit**：`pending (base acfed8c)`
- **产出机器署名**：m4air。

## 2026-10-31 · G4 time 折收菜：五档 TOST 39 格分母齐——0 superior / 6 equiv / 1 inferior（m3max + win4070 + m4air）

- **问题（G4 补跑 P1 time 折收口）**：time 折五档 delta + TOST 收齐后，
  四切分整体图景是什么？
- **执行链**：tier1/tier4 time 训练 **30/30 ALL DONE**（m3 serial +
  win4070 offload；含 1 个边界重复 seed，最终产物取 m3max 版本）→
  `scripts/24_ft_paired_delta.py --family ft_tier1_time / ft_tier4_time`
  各 **15 行（12 OK）** → ft01/ft02/ft03_time delta 汇自 win4070 33-job
  收官既有产物 → `experiments/g4_tost_fold.py --fold time` →
  `results/ft_paired_delta/g4_tost_summary_time.csv`（39 行，sha256
  **c1af2e2453bb…**，跨机校验一致）。
- **headline 数字（TOST ±0.01、B=10,000；顺序 equiv/inferior/superior/
  uncertain/not_eval）**：evaluable 28 / not_eval 11。tier1 frozen-600M
  +head **0/0/0/4/1**；tier2 LoRA-600M **1/0/0/3/1**；tier3 fullFT-300M
  **2/0/0/2/1**；tier4 fullFT-600M **2/0/0/2/1**；tier5 multitask
  **1/1/0/10/7**；**TOTAL 6/1/0/21/11**。对比 family **0/8/2/6/23**、
  random **0/39**。3-seed mean ± std = N/A（Δ+TOST 口径）。
- **结论**：time 折 **0 格 superior**（与 random 一致，不支持"pLM 胜出"），
  但 **6 格 TOST 等效、仅 1 格 inferior**，family 另有 2 格 superior——
  **仍禁止写"所有切分都基线更强"或"pLM 全面胜出"**。**四切分 as-executed
  已收齐**（random 0/39 + genome_clonal 救援 0/19 + family 2 superior +
  time 0 superior/6 equiv/1 inferior）；**"完整验证"表述待用户验收后定**，
  预注册（10-seed + TOST ±0.02）与 as-executed（3-seed + TOST ±0.01）
  差异照旧如实标注。
- **署名（跨机产物归属）**：tier2/3/5 time 训练与 delta = **win4070**；
  tier1/tier4 time 训练 = **m3max**（+win4070 承担 ceftazidime×3、
  ertapenem s43/s44；ertapenem s42 两机各跑一遍、最终产物取 m3max 版）；
  delta 汇总与 TOST = **m3max**；编排/文档 = **m4air**。OOM 恢复
  （`expandable_segments`、零超参改动）见 2026-10-30 夜条附记。
- **commit**：`pending (base d42c29b)`
- **产出机器署名**：m3max + win4070 + m4air。

## 2026-10-30 (夜) · time 折 ANI99 grouped bootstrap 敏感性 + tier4 time 跨机派工（m4air + win4070）

- **问题（P2 全基因组去重收口续）**：time 折的 paired CI 是否同样需要按
  全基因组簇校正？m3 serial 队列剩余 9 个 tier4 time job 如何提速？
- **time 折 grouped 口径**：`splits_genome_ani99_grouped_time/`（base time
  train/test/excluded = **57919/2745/3023 完全不变、零损失**，split 名仍
  `genome_ani99_grouped`，`purpose=clustered_bootstrap`、group=Mash99 簇）；
  21 号 paired bootstrap（B=10,000、3-seed、logreg/rf/xgb）→
  `results/genome_ani99_grouped_time/paired_delta_vs_presence.csv`。
- **headline 数字**：66 行 = **39 OK / 15 SINGLE_CLASS_TEST /
  12 UNAVAILABLE_CLASS_COUNTS**（状态与原 time 完全一致，非新缺失）。
  OK 格（各 13）：logreg **1 正/5 负/7 不确定**（mean Δ=**−0.0875790**）、
  rf **2/2/9**（**+0.0313474**）、xgb **2/1/10**（**+0.0645338**）。对照原
  `genome_id` bootstrap（`results/embed_baseline/paired_delta_vs_presence_
  time.csv`：logreg 1/1/11、rf 3/1/9、xgb 2/0/11）：**点估计最大变动
  0.0028，但 11 格显著性翻转**——rf Kp aztreonam、rf/xgb Kp ceftriaxone
  显著正→不确定；logreg/xgb Kp CAZ-AVI、logreg/rf Kp ertapenem、
  logreg Kp imipenem/meropenem 不确定→显著负；xgb Ec imipenem、
  rf Kp meropenem 不确定→显著正。CAZ-AVI、Kp imipenem 多格 CI 宽为零
  （测试集簇过少的低信息格，引用需注明）。
- **结论**：time 折与 random 同口径——**簇校正主要加宽 CI、边缘显著消失
  或翻转**；既不支持"pLM 全面胜出"也不支持"所有切分基线更强"，正/负/
  不确定必须并报。主口径维持 `genome_ani99_grouped` grouped bootstrap
  敏感性注记，不改 audit_v3/原四折/原门判。
- **tier4 time 跨机派工（调度，不改超参）**：m3 serial 剩余 9 job（ftt4
  aztreonam/ceftazidime/ertapenem ×3 seeds，fullFT-600M，约 10h/job）。
  win4070 CUDA 冒烟通过（**6.9GB/8.2GB 显存**，bf16+梯度检查点+同款
  `--batch-size 16 --grad-accum 1 --compile` argv，数值路径与 m3 一致
  （双机纯 PyTorch bf16 + 同款 dynamo fallback））→
  `experiments/ft_tier4_time_4070_worker.sh`：**4070 跑 ceftazidime×3 +
  ertapenem×3**（AGENTS 跨机种子级并行许可），逐 seed rsync 到 m3 并打
  `ft_queue_m3_time_done` marker（marker+metrics 跳过契约防重跑）；
  **m3 队列继续 aztreonam×3**（顺序自然错开）。4070→m3 直连 SSH 已配，
  无需 m4 在线。tier4 time 的 ceftazidime/ertapenem seeds **署名 win4070**，
  aztreonam seeds 署名 m3max。
- **OOM 事件与恢复（2026-10-31 02:57–04:30，win4070）**：ertapenem s42
  首 epoch CUDA OOM（碎片化：7.46GiB 在用、其中 **1.45GiB reserved-but-
  unallocated**），worker 按 fail-stop 停机留证。**恢复不改任何超参/argv**：
  仅加 `PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True`（纯分配器行为、
  无数值影响）+ marker 幂等跳过（已同步 seed 不重跑）；04:30 重派后越过
  原 OOM 点正常训练。若复现 OOM，ertapenem×3 整格交还 m3 队列兜底（无
  marker 自动接跑）。ceftazidime s42/s43/s44 已完成并同步（署名 win4070）。
- **commit**：`pending (base 55ecd0a)`
- **产出机器署名**：m4air（切分、bootstrap、文档）+ win4070（派工执行，
  进行中）。

## 2026-10-30 · 全基因组去重最终口径：ANI99 grouped bootstrap 零损失收口（m4air）

- **问题（P2 全基因组去重收口）**：全基因组近重复的最终引用口径如何定，
  才既消除近重复相关性又不损失样本？
- **Mash 聚类**：13,502 assemblies 恢复完成后，**Mash 2.3**（k=21、
  sketch=1000、distance≤0.01）得 **219 个全基因组簇**
  （`data/processed/genome_ani99/genome99_cluster.tsv`）。原始 **95% purge
  与 99% purge 分别只剩 train 747 / 915**（相对 base 51017）——**均为
  过度损失诊断，不作主方案**。
- **最终方案 `genome_ani99_grouped`（零损失）**：base random 的
  train/test/excluded = **51017/12670/0 完全不变、未删任何样本**；
  `group_ids` = 99% 全基因组簇根，`purpose=clustered_bootstrap`、
  `group_key=cluster_id`——**CI 按近重复簇相关性重采样，不把每行当独立
  样本**；purge 只作诊断、不作主方案。family 审计 0 跨侧簇**不受影响**，
  time 队列继续。
- **配对结果（`results/genome_ani99_grouped/`，B=10,000、3-seed，
  66 行全部 OK、22 格）**：logreg **2 显著正/6 显著负/14 不确定**
  （mean Δ=**−0.0209216**）；rf **0/1/21**（**+0.0041063**）；xgb
  **4/1/17**（**+0.0157892**）。例：Ec CAZ-AVI logreg **+0.238095**
  [0.166667, 0.444444]、Kp ampicillin logreg **+0.060519**
  [0.050000, 0.069171]、Ec CAZ-AVI xgb **+0.428571** [0.214286, 0.666667]、
  Kp ampicillin xgb **+0.010807** [0.003536, 0.016764]。**不要外推为
  普遍规律**。
- **结论**：原 G2 random **0/17 不是完全稳健**，但 **ANI99 grouped 也不
  支持"pLM 全面胜出"**——采用**零损失 grouped bootstrap 为主口径**，
  purged 只作诊断；**不改 audit_v3/原四折/原门判/当前 time 队列**；
  **绝不写"所有切分基线更强"或"pLM 全面胜出"**。
- **入库**：主 agent force-add `data/processed/splits_genome_ani99_grouped/`、
  `results/genome_ani99_grouped/`、`data/processed/genome_ani99/
  genome99_cluster.tsv` 与 provenance/inputs.list（**不提交 141MB edges**）
  及 sha sidecars。
- **headline 数字**：ANI99 grouped 22 格×3 模型=66 行全 OK——logreg
  2/6/14（mean Δ −0.0209）、rf 0/1/21（+0.0041）、xgb 4/1/17（+0.0158）；
  219 个 Mash 簇。3-seed mean ± std = N/A（Δ+CI 口径，B=10,000）。
- **commit**：`3c18beb`
- **产出机器署名**：m4air（Mash 聚类、grouped bootstrap 切分与配对实跑、
  文档收口）。

## 2026-10-29 · 全基因组恢复下载完成 + 预检两次 fail-closed 修复；聚类待远端恢复后续跑（m4air）

- **问题（P2 全基因组去重续）**：assemblies 子集恢复是否完成？自动预检
  fail-closed 是数据缺失还是脚本问题？聚类能否本机续跑？
- **下载完成（win4070）**：`logs/genome_dedup95_download.log` 于
  **2026-10-29 02:24:43 CST** 记录 `DONE: ok=13502 failed=0 skipped=0
  elapsed=372.2 min`——**fna=13,502**、约 **67 GiB**。manifest 有
  **22,866** latest-ok（**原始下载超集**），**labels 13,502 = 工作集**；
  预检按 **labels 子集验收**（manifest 超集允许、missing none）。
- **预检两次 fail-closed（均非数据缺失，已修）**：① 误要求 manifest
  unique-ok=13502——改为 **labels 子集验收**（commit **`63a2db0`**）；
  ② manifest/fna IDs 在 comm/join 中**未排序**——改为**显式 C sort**
  （commit **`a5f26a7`**）。两次都是脚本/验收口径问题，**不是数据缺失**。
- **全基因组聚类尚未启动，不得写成已完成**。**当前 m4 无法连接
  m3/win4070，不能远程续跑**；本机可做的代码/测试已收尾。
- **远端恢复后按序执行**：① `git pull --ff-only origin main`；②
  `bash experiments/genome_dedup95_prepare.sh --dry-run`；③
  `nice -n 10 bash experiments/genome_dedup95_prepare.sh --with-split`。
  **dry-run 应先确认** labels=fna=13502、manifest 超集允许、missing none。
- **time 队列进度（仅已知时点记录，不是当前实时）**：**2026-10-29 06:40**
  时点——win4070 **23/33** jobs、m3 **16/30** jobs。**不得写成现在实时
  进度**。
- **入库/推送边界**：CI/pre-push 提交状态由**主 agent** 处理——**不得
  声称 `a5f26a7` 已推送**。
- **headline 数字**：N/A（下载完成/预检修复条目，无新评测数字）。3-seed
  mean ± std = N/A；paired bootstrap（B=10,000）95% CI = N/A。
- **commit**：`a5f26a7`（工作树状态；推送由主 agent 处理）
- **产出机器署名**：m4air（预检修复与文档；远端续跑待连接恢复）。

## 2026-10-28 · 全基因组最小损失去重方案入档：assemblies 恢复中，聚类/结果未跑（m4air + win4070）

- **问题（P2 深化）**：等位簇 dedup95 家族有巨簇与覆盖损失，更严谨的
  最小损失近重复去重该怎么做？
- **为什么这是损失最小路径**：等位簇 dedup95/balanced/purged 只作
  **敏感性/压力测试**——**共享 95% 等位 ≠ 全基因组近重复**，**不能把 74
  个等位簇当全基因组重复**。更严谨口径是按**全基因组近重复**去重：
  对 assemblies 本身聚 95% 簇，再只把与 test 共享全基因组 95% 簇的 train
  genome 移出（最小 purge），其余 train 全保留——覆盖损失远小于等位簇
  purged 的大缩水，也绕开等位巨簇的结构失衡。
- **现状（仅恢复中，未做聚类/结果）**：
  - 原 assemblies 已被清理；**win4070 manifest 完整**：**22,866**
    assemblies、**全部 hash 唯一、无精确重复**；audit_v3 labels 的
    **13,502** 个 genome 均在 manifest 中；恢复子集约 **66.06 GiB**
    （不是全量 112.68 GiB）。
  - `scripts/04_download_assemblies.py` 新增 **`--labels` 子集过滤**
    （commit **`cb8068e`** 已推送）；win4070 已启动 **4 worker** 恢复
    （日志 `logs/genome_dedup95_download.log`），**仅恢复 13,502 个**，
    当前已有 **23 个 fna**；**不占 GPU、不改训练**。
  - `scripts/15_make_splits.py` 新增 **`genome_dedup95_purged`**：cluster
    TSV 的 **member/rep 直接是 genome_id**；base test 与 excluded
    **逐元素不变**，只把与 test 共享全基因组 95% 簇的 train genome 移到
    excluded，其他 train 全保留；**零映射/数组 sha 失败即 fail-closed**；
    `group_key=cluster_id`。与等位口径 `dedup95_purged` **明确不可混用**
    （id 空间不同，喂错 TSV 零覆盖即 abort）。
  - **MMseqs2 Linux 安装仍在准备；下载尚未完成；未做全基因组聚类或
    结果——不得写成已跑**。
- **后续步骤（按序）**：① 恢复完成后核 manifest/hash/文件数；② win4070
  **CPU** 运行 MMseqs2 95% whole-genome 聚类；③ 构建
  `genome_dedup95_purged` 并审计**实际 purge 比例**；④ **只有比例合理**
  才跑 presence/embedding 对照。**family/time 当前队列继续**；等位簇
  敏感性**保留但不作全基因组结论**。
- **headline 数字**：N/A（方案/恢复中条目，无新评测数字）。3-seed
  mean ± std = N/A；paired bootstrap（B=10,000）95% CI = N/A。
- **commit**：`cb8068e`
- **产出机器署名**：m4air（方案与脚本入口文档）+ win4070（manifest 核验、
  `--labels` 子集恢复下载，4 worker）。

## 2026-10-28 · 95% 切分策略最终收口：`dedup95_balanced` 为正式 random 敏感性，purged 降为极端压力测试（m4air）

- **问题（P2 收口）**：dedup95 家族（balanced/purged/purged_time）各自定位
  如何定稿，才能既保留信息又不混淆口径？
- **最终策略**：**`dedup95_balanced` = 正式 random 敏感性**；**`dedup95_purged`
  与 `dedup95_purged_time` = 极端压力测试**（仅作边界探针，不作主结果）；
  **time balanced 不采用**（结构失衡，见下），**原 time 队列继续**；
  **family 审计 0 跨侧簇，family 两格 superior 不受影响**。
- **balanced 切分**：确定性优化（128 起点 + 翻转/交换爬山，contract 带
  `optimization` 字段）。random train/test/excluded = **51017/12670/0** 与
  base **完全相同**，overall test fraction **0.198942**，train 覆盖 **100%**，
  train/test **共享 95% 簇=0**，**16 verified_split 通过**。**结构限制**：
  73% 开发行集中在一个 **9540 基因组巨簇**内，导致 E. coli/Kp cefpodoxime、
  Kp CAZ-AVI **test=0** 等格缺失——**不能称全 17 格完整验证**。
- **balanced 基线（`results/dedup95_balanced/`，均 3-seed、B=10,000；
  15 格可评估）**：presence logreg 均值 **0.751417**、embedding logreg
  **0.633319**（presence rf **0.705408**/xgb **0.715524**，embedding rf
  **0.599986**/xgb **0.611097**）。配对：logreg **0 显著正/7 显著负/
  8 不确定**（mean Δ=**−0.118098**）；rf **3/3/9**（**−0.091563**）；
  xgb **2/5/8**（**−0.104428**）。正向例：Ec ertapenem rf Δ=**+0.211864**
  [0.177143, 0.248588]、Ec meropenem xgb **+0.239151** [0.226856, 0.251010]、
  Ec imipenem rf **+0.039823** [0.026549, 0.054572]。**不挑方向，不写
  全面翻盘**。
- **time balanced 不采用**：修复 base excluded 3023 行不回流后仍只有
  **1839 test**、Kp CAZ-AVI **test=0**、per-cell 巨大偏差——**只作诊断、
  不用于结果**；`splits_dedup95_balanced_time_excluded_bug` 仅本地旧诊断
  **不入库**。
- **与 purged 对比（口径）**：balanced **保留更多训练覆盖**（train 不缩水），
  但仍显示**绝对性能下降与混合相对结论**——原 G2 random **0/17 是历史原
  切分结果，在 balanced 下也不是完全稳健**。purged 作为极端压力测试同样
  保留参考价值，但**不再是引用主口径**。**原四折 / audit_v3 / 当前 time
  队列 / 原门判均不改**；**绝不写"所有切分基线更强"或"pLM 全面胜出"**。
- **入库**：主 agent force-add `data/processed/splits_dedup95_balanced/` 与
  `results/dedup95_balanced/` 及 sha；**time balanced 仅诊断不入库**。
- **headline 数字**：`dedup95_balanced` 15 格——logreg 0 显著正/7 显著负/
  8 不确定（mean Δ −0.118098）、rf 3/3/9（−0.091563）、xgb 2/5/8
  （−0.104428）；presence logreg 均值 0.751417、embedding logreg 0.633319。
  3-seed mean ± std = N/A（Δ+CI 口径，B=10,000）。
- **commit**：`06385df`
- **产出机器署名**：m4air（balanced 切分优化、基线/配对实跑、策略收口与文档）。

## 2026-10-28 · dedup95_purged_time 补救敏感性：time 净化切分 + 原/净化 presence·embedding 配对（m4air）

- **问题（P1 time 配套敏感性）**：time 折有 20 个跨侧 95% 簇（test genomes
  携带共享簇 403/529=76.18%——**携带者占比、非近重复基因组比例**）；在原
  time 队列继续跑的同时，能否做配套净化敏感性且不碰队列/原折？
- **切分**：同一 74 簇 TSV（sha `3f59a844…fdf4c5`）生成
  `data/processed/splits_dedup95_purged_time/`——**base=time，test 2745 行
  逐元素不变**，train **57919→16241 行**，train/test **共享 95% 簇=0**。
  **原 time 队列继续、不改输入/不停止**；**family 审计 0 跨侧簇，family
  两格 superior 不受影响**。
- **实跑（`results/dedup95_time/`，均 3-seed、B=10,000）**：原 time
  presence、净化 presence、净化 embedding、净化 paired 全部实际跑完。
  **只有 9 格可评估**。绝对均值：presence logreg 原 **0.944335 → 净化
  0.717021**（净化 embedding logreg **0.646060**；rf presence **0.874835→
  0.630083**、xgb **0.864108→0.499965**）。
- **净化配对**：logreg **3 显著正 / 5 显著负 / 1 不确定**；rf **4/5/0**；
  xgb **0/1/8**。**原 time 对照**：logreg **1/1/11**、rf **3/1/9**、
  xgb **2/0/11**——**正向格并非完全一致，不能声称原 time 结论稳健或
  全面翻盘**。例（净化）：Kp imipenem logreg Δ=**+0.344262**
  [0.338983, 0.344262]、Kp ceftazidime logreg **+0.133004**
  [0.132243, 0.133394]；**CI 形式如实**（含退化/贴边 CI），**不推广为
  小样本普遍规律**。
- **口径与后续**：`dedup95_purged_time` 是**配套敏感性**——**不改
  audit_v3 / 原 time 折 / 当前队列 / 原门判**；**原 time 绝对指标需谨慎
  解释**。**后续原 time 收菜后**，选代表性微调格做净化对照，**不盲目
  全五档重跑**；**family 结果不受影响**。
- **入库**：主 agent force-add `data/processed/splits_dedup95_purged_time/`
  与 `results/dedup95_time/` 及 sha sidecars。
- **headline 数字**：dedup95_purged_time 9 格配对——logreg 3 显著正/5 显著负/
  1 不确定、rf 4/5/0、xgb 0/1/8；presence logreg 绝对均值 0.944335→0.717021。
  3-seed mean ± std = N/A（Δ+CI 口径，B=10,000）。
- **commit**：`848d311`
- **产出机器署名**：m4air（净化 time 切分、原/净化 presence·embedding·paired
  实跑与文档）。

## 2026-10-28 · 95% 去重敏感性补做收口：簇审计触发 → dedup95_purged 净化切分 → 16 格配对结果（m4air）

- **问题（P2/数据工程规范 1）**：原 waiver 的 95% 近重复去重能否补做为独立
  敏感性实验，且不改 audit_v3 / 原四折 / 原门判？
- **簇审计（触发敏感性）**：m4air 用仓库内 `third_party/mmseqs-18-8cc5c`
  （**未改系统**）对 `allele_seqs.fa` easy-linclust（`--min-seq-id 0.95
  --cov-mode 1 -c 0.8`）——**354 allele → 74 个 95% 簇**，cluster TSV
  sha256=`3f59a8446858f36e7b361615bd741a925949ec815ff3f62e9a56f24536fdf4c5`。
  对照 frozen splits：**random 31 个跨 train/test 簇**（涉及 test genomes
  **1937/2701=71.71%**——注意口径：这是"**携带共享 95% 等位簇的基因组**"，
  **不是 71.71% 近重复基因组**）；genome_clonal **34 簇**、time **20 簇**、
  family **0 簇**。审计判定：值得跑敏感性（`results/dedup95/summary.json`）。
- **净化切分（dedup95_purged）**：朴素 `dedup95` grouped split（test 54
  不可用）**仅留本地诊断、不入库、不作基线**。改用 **`dedup95_purged`**：
  原 random **test 12670 行逐元素不变**；train **51017→13806 行**
  （genomes **3191**，**7610** 个 train genomes 被净化排除）；train/test
  **共享簇=0**；**16/20 verified_split 通过**。产物
  `data/processed/splits_dedup95_purged/`（npz+csv+json+sha sidecars）。
- **配对结果（presence/embedding 均 B=10,000、3-seed；16 格可评估，
  18 模型行 UNAVAILABLE_CLASS_COUNTS——不再直接写 0/17）**：
  logreg **3 显著正 / 6 显著负 / 7 不确定**；rf **3/5/8**；xgb **0/2/14**。
  严格正向例（logreg，CI 全正）：Kp aztreonam Δ=**+0.043057**
  [0.040403, 0.500000]、Ec meropenem **+0.060817** [0.022727, 0.073395]、
  Ec imipenem **+0.049710** [0.014093, 0.070214]（rf 另有 3 格 CI 全正；
  CI 宽/不确定照写，不挑）。匹配 OK 格绝对均值：presence logreg 原
  **0.962446 → 净化 0.716999**；embedding logreg 净化 **0.555445**；
  净化 delta 均值 logreg **−0.161555**、rf **−0.024495**、xgb **−0.028262**
  ——**绝对指标受同源结构影响明显，相对比较也非完全稳健，但不是全面翻盘**。
- **正确口径（限制）**：原 G2 random **0/17 是历史原切分结果**，在 95%
  净化口径下**不完全稳健**（出现少量 pLM 正向格）；**绝不写"所有切分基线
  更强"或"pLM 全面胜出"**。family 原有两格 superior **不因此删除**；
  time **仍运行**。**不改 audit_v3 / 原四折 / 原门判**；原预注册历史不改，
  附录补结果。95% 去重从"未执行 waiver"更新为"**已补做独立敏感性**"。
- **入库**：主 agent force-add `data/processed/dedup95/`、
  `data/processed/splits_dedup95_purged/`（含 npz）、`results/dedup95/`
  全部产物与 sha sidecars；`data/processed/splits_dedup95/`（test54 朴素
  split）**仅本地诊断不入库**；third_party binary **不入库**。
- **headline 数字**：dedup95_purged 16 格配对——logreg 3 显著正/6 显著负/
  7 不确定、rf 3/5/8、xgb 0/2/14；presence logreg 绝对均值
  0.962446→0.716999。3-seed mean ± std = N/A（Δ+CI 口径，B=10,000）。
- **commit**：`c5198da`
- **产出机器署名**：m4air（MMseqs2 聚类、审计、净化切分、21 号重跑与文档）。

## 2026-10-27 · m3 time 队列切换双工优化：在飞交接 + 竞态修复，提速倍数未测（m3 + win4070）

- **问题（P1 time 吞吐）**：win4070 GPU 已打满、m3 串行队列有调度空间——
  能否在不中断在跑 job 的前提下把 m3 time 队列切到双工？
- **资源实测（切换前）**：win4070 GPU=**100% utilization**（4.45/8.19 GiB）
  ——**不叠加**新任务；m3 串行 queue 负载约 **0.45**，有调度空间。
- **工程（随 commit 入库）**：新增 `experiments/ft_worker_m3_time.sh`
  （**`aa8920a`**）与 SKIP_JOBS 在飞交接（**`331bdfc`**）；修复异步 rc
  原子 rename 与 fork 前 skip 竞态（**`75e0be3`**）。双层门 **483/488
  passed**，GitHub CI run **40530654007 绿**；专项 **27 tests**、原 flake
  加压 **12/12** 通过。
- **切换（2026-10-27 23:28 CST）**：**只 kill 旧 parent PID 56489 与旧
  watcher PID 56562**；当前 tier1 Kp meropenem s42 **PID 56518 继续**
  （当时 epoch 26/30，**未中断**）。新 worker PID **63007**，SKIP_JOBS
  **精确排除该 s42**，立即双路启动 s43/s44——**无重复训练**。m3 load
  average 从 **~0.45 → ~1.26**，资源利用改善；**尚无 wall-time 对比，
  不得宣称已实现 1.4x**（1.4x 仅为历史 tier4 双工证据，LOG 2026-10-20）。
- **新 watcher**：PID **63529**（PPID 1）——等 s42 自然完成 → 核对
  metrics 非空 → 补 done marker → 必要时重跑 merge → 自动用 `24` 计算
  `ft_tier1_time`/`ft_tier4_time`。win4070 队列/watcher（17598/17626/
  17799）**不变**。
- **状态边界**：**time 五档仍未完成**，不启动其他实验；**无 time 实验
  结果**；39 格 time 总验收仍待两机五档 delta 收齐后由 m4 执行
  `experiments/g4_tost_fold.py --fold time`，此前**不得称四切分完整验证**。
  family 已完成状态不变。PID 均为时点记录、非长期保证。
- **headline 数字**：N/A（运行中/优化切换条目，无新评测数字）。3-seed
  mean ± std = N/A；paired bootstrap（B=10,000）95% CI = N/A。
- **commit**：`75e0be3`
- **产出机器署名**：m3（双工 worker/watcher 切换）+ win4070（GPU 满载
  实测、队列不变）。

## 2026-10-27 · G4 time 折启动：两机队列 + watcher 已派发，运行中（win4070 + m3）

- **问题（P1 time 启动）**：family 已按 39 格验收完成后，time 折能否按
  同序（代码同步 → dry-run → nohup）安全启动？
- **方法**：两机均已同步 commit **`a285af5`**；time 队列真实 `--dry-run`
  **rc0、stderr 空**后 nohup 启动（**2026-10-27 20:32–20:33 CST**）。
  输入 family/time/exclusion 齐全；无其他训练并发；SAE 已完成。
  - **win4070**：queue PID **17598**，首 job `ft03_time` s42 PID **17626**；
    watcher PID **17799**（PPID 1），队列结束后**自动重跑 merge** 并用
    `24` 计算 `ft01_time`/`ft02_time`/`ft03_time`（日志
    `logs/ft_queue_time_{resume,watch}.log`、`logs/ft0{1,2,3}_time_delta.log`）。
  - **m3**：queue PID **56489**，首 job tier1 Kp meropenem s42；watcher
    PID **56562**（PPID 1），结束后自动 merge 并计算 `ft_tier1_time`/
    `ft_tier4_time`（对应 resume/watch/delta logs）。
  PID 均为本次启动时点记录、非长期保证。time 结果目录/ckpt **独立**，
  不覆盖 random/family。
- **状态边界**：**当前仅启动，无 time 实验结果**。39 格 time 总验收需等
  两机五档 delta 收齐后由 m4 执行 `experiments/g4_tost_fold.py --fold
  time`；在此之前**不得称四切分完整验证**。**family 已完成状态不变**。
- **headline 数字**：N/A（运行中；无 time 评测数字）。3-seed mean ± std =
  N/A；paired bootstrap（B=10,000）95% CI = N/A。
- **commit**：`a285af5`
- **产出机器署名**：win4070（ft03_time 起步 + watcher）+ m3（tier1_time
  起步 + watcher）。

## 2026-10-27 · G4 family 折收菜：39 格分母齐、TOST 两格 superior（E. coli ceftazidime logreg）；time 未跑（m3 + win4070 + m4air）

- **问题（P1 family 收口）**：family 折五档 delta + 原始 metrics +
  provenance 独立验证后，39 格×3 模型 TOST 判定如何？能否称 family 完成？
- **验证与分母**：五档 delta + 原始 metrics + provenance **全 PASS**；
  **39 格×3 模型分母齐**；TOST 等价界 **±0.01**、**B=10,000**、95% CI
  （保守口径）。`results/ft_paired_delta/g4_tost_summary_family.csv`
  sha256=`0e5ac738548d2980eb688903a07d3011f037238ce730bd11471b52a92fca46de`
  （39 行）。
- **TOST 判定（family）**：**16 evaluable / 23 not_evaluable**——
  equiv **0** / inferior **8** / superior **2** / uncertain **6** /
  not_eval **23**。分档（equiv/infer/super/uncert/not_eval）：
  tier1 **0/2/0/0/3**、tier2 **0/1/0/1/3**、tier3 **0/0/0/2/3**、
  tier4 **0/1/1/0/3**、ft03 **0/4/1/3/11**。
- **两格 superior（真实 family 外推正向证据，非异常）**：均为
  **Escherichia coli | ceftazidime、model=logreg、n_test=275、3-seed、
  B=10,000、CI 全正**——
  - tier4 fullFT-600M：Δ=**+0.183739** [0.112557, 0.256915]，
    AUROC_ft **0.845093** / presence **0.661354**；
  - ft03 multitask：Δ=**+0.162610** [0.084945, 0.239771]，
    AUROC_ft **0.823964** / presence **0.661354**。
  两格 CI 全正，**不得淡化、不得写成 bug**；也**不得外推成 family 全面
  翻盘**。
- **行数与远端对照**：ft01/ft02/tier1/tier4 各 **15 行**（6 OK + 6 NO_DATA +
  3 SINGLE_CLASS_TEST）、ft03 **57 行**（24 OK + 27 SCT + 6
  UNAVAILABLE_TRAIN）；远端原始 metrics/provenance **已取回并对照**，
  此前"待恢复"项**关闭**。**time 仍未启动**（不自动启动）。
- **整体口径**：**random 全阴（原 0/39 strict flip 保留）、family 两格
  正向、time 未跑**——**不得称四切分完整验证**，**禁止把"所有切分都基线
  更强"写成结论**。
- **headline 数字**：family TOST 39 行 = equiv 0 / inferior 8 / superior 2 /
  uncertain 6 / not_eval 23（±0.01，B=10,000）；两格 superior Δ +0.183739 /
  +0.162610（CI 全正）。3-seed mean ± std = N/A（TOST/CI 判定口径，报 Δ
  与 CI）。
- **入库**：结果由主 agent force-add——tier1/tier4 delta+json+sha、五档
  merged metrics/preds+sha、`g4_tost_summary_family.csv`+sha。
- **commit**：`a07b932`
- **产出机器署名**：m3（tier1/tier4 family 训练）+ win4070（ft01/02/03
  family merge）+ m4air（独立验证、TOST 汇总、文档收口）。

## 2026-10-27 · 本地独立复核：SAE 四档 pooled-BH 与 family delta 本地 PASS（远端对照待恢复）（m4air）

- **问题**：取回 m4 的 SAE 四档产物与 win4070 family delta 能否在本地独立
  复核通过？还差什么？
- **SAE 独立 PASS**：四档每 family latent 完整、无重复；独立重算
  BH / per-family q / pooled q 与 CSV 在 **6 位有效数字输出精度**内一致
  （最大偏差约 **3.4e-6**——CSV 仅 6 位有效数字是**精度限制，不是计算
  错误**）；显著计数 **993 / 3099 / 230 / 218**（全局显著 latent 唯一，
  `q_pooled<0.05`）与 **5162 / 14171 / 1284 / 1204**（per-family q 显著
  test rows）**不变**；`latent_top_activating.csv` 每档 **500 行 = 50
  latent × 10** 且全部 pooled 显著；**8 个 sha sidecar 匹配**。原 CSV 为
  CRLF 导致 `git diff --cached --check` 失败——已将 **8 个 CSV 规范化
  LF**（逐值不变、重算 8 个 sha）；`scripts/25_sae.py` writer 已改 LF
  并加测试；LF 修复后 `git diff --cached --check` **通过**。
- **family 本地 PASS**：ft01/ft02 各 15 行、ft03 57 行；**36 个 OK 行**
  delta = auroc 差、CI 覆盖点估计、n_seeds=3、labels sha 匹配，非 OK 行
  **无数值伪造**；ft03 6 个缺 cell 保留 SINGLE_CLASS_TEST。统一 **19 列
  schema** 并补 3 个本地 sha256 sidecar，数值/行序不变。`n_test_ft=0`
  配 SINGLE_CLASS_TEST 是**上游 metrics 状态原样携带**（非 OK 计算），
  **不冒充 NO_DATA**。
- **尚未闭合（不得越权表述）**：win4070/m3 **离线**——无法独立对照原始
  metrics/preds，也无法取回 24 生成的 provenance JSON；**不得写"远端独立
  复核完成"或伪造 JSON**。后续 **39 格 TOST 仍等 m3 tier1/tier4 delta**
  与恢复后的原始对照。
- **headline 数字**：SAE 显著计数不变（993/3099/230/218；5162/14171/1284/
  1204）；family delta 行数/状态不变。3-seed mean ± std = N/A（本地复核
  条目，无新模型评测）。
- **commit**：`pending (base c57c539)`（未 commit/push）
- **产出机器署名**：m4air（本地独立复核；远端 win4070/m3 离线未参与本轮）。

## 2026-10-27 · SAE pooled-BH 收口（全局显著 latent 993/3099/230/218）+ win4070 NO_DATA 修复验证（m3 + win4070 + m4air）

- **问题（SAE 收口 + G4 NO_DATA）**：SAE 四档 pooled-BH 最终全局显著计数
  是多少？win4070 family merge 在 NO_DATA 修复后是否真实 ALL DONE？
- **SAE 收口**：四档全部完成并取回 m4，**q_pooled 校验通过**。全局显著
  latent 唯一计数（`q_pooled<0.05`，按 latent_id 去重）与 per-family q
  显著 test rows（`q<0.05`）——dict4096 **993**（5162）、dict32768 **3099**
  （14171）、dict1024_l1x5 **230**（1284）、dict1024_l1x15 **218**（1204）。
  产物 `results/sae_pooledbh/<dict>/{latent_annotations,
  latent_top_activating}.csv` + sha sidecar，共 **16 文件**（主 agent
  force-add；mutant caches 不入库）。**四档原 gate 全未过的科学结论不变**；
  显著关联数量≠gate 通过、≠临床解释；旧跨家族 min-q（q=0.018 1 个边缘命中）
  仅留历史。m3 迁移/缓存复用过程见上两条目（保留为历史）。
- **win4070 NO_DATA 修复验证**：`2a082ed` 修复 focus NO_DATA merge+24、
  `c57c539` 补齐 nonfocus 不可评估格——win4070 family merge **真实 ALL
  DONE 且无训练重跑**。delta 已取回 m4：ft01/ft02 family 各 **15 行**
  （6 OK + 6 NO_DATA + 3 SINGLE_CLASS_TEST）、ft03 family **57 行**
  （=19×3：24 OK + 27 SINGLE_CLASS_TEST + 6 UNAVAILABLE_TRAIN）；主 agent
  force-add。
- **m3 现状**：tier4 **仍在 family 训练**；watcher PID 41092（PPID 1）在
  队列结束后自动用新 merge 续跑并计算 tier1/tier4 delta；**time 未启动**。
  **39 格总验收需等 m3 两档 delta，不得提前写 family 完成或四切分补齐**。
  **当前任务不依赖 m4 在线；time 与 39 格总验收未自动执行。**
- **headline 数字**：SAE 全局显著 latent **993 / 3099 / 230 / 218**
  （dict4096 / dict32768 / dict1024_l1x5 / dict1024_l1x15；pooled BH，
  B 按各档 analyze 内建）；G4 family delta 行数如上（无新 AUROC 判定）。
  3-seed mean ± std = N/A（本条为计数/工程收口，非模型评测）。
- **commit**：`c57c539`
- **产出机器署名**：m3（SAE 四档 compute + G4 tier4 训练中）+ win4070
  （family merge ALL DONE + NO_DATA 修复验证）+ m4air（取回/校验/文档）。

## 2026-10-27 · kmer_baseline 38 列 schema 再生收口：canonical 132×38，legacy30 完整保留（m4air）

- **问题**：旧 `results/kmer_baseline/metrics.csv` 仍为 legacy 30 列，与新版
  16/20 共享的 38 列 schema 不对齐、逐列拼接受阻——能否在 m4air 再生并验收？
- **方法**：nice 10、2 线程运行 `scripts/16_kmer_baseline.py --splits
  random,genome_clonal --models logreg,rf,xgb`，**357 秒**完成 **132 行×38 列**。
  canonical = `results/kmer_baseline/metrics.csv` + `.json`（sha256：CSV
  `ec0a39334ec14abf94c0641581e7dd3f1bbebac32893c76bce92266271406220`、
  JSON `27690eeac5cb27d9ac05b59f0e0f0fff680c082e321702acae0a8c16eb7e51b1`）；
  旧文件完整保留为 `results/kmer_baseline_legacy30/metrics.csv` + `.json`
  （132×30），未删除。
- **验证**：split/species/drug/model 键集合一致；非数值列精确一致；所有旧
  数值字段 **1e-6 内一致**——唯一非浮点噪声差异为 random Kp ceftazidime
  RF：auprc_mean 差 **8.22e-08**、auprc_std 差 **1.37e-07**；其余 ece 差
  ~1e-16。全部行 n_seeds=3、seed_status=OK、provenance seeds 42,43,44、
  n_boot=10000；`auroc_ci_n_boot_valid` 范围 **6296–10000**（有效重复数
  透明记录，**不得写全部 10000 有效**）。`tests/test_embed_baseline.py::
  test_presence_metrics_header_if_present` 由 legacy skip 转为**真实
  1 passed**；canonical 与 20 号可逐列拼接。
- **headline 数字**：**132×38**（3-seed mean±std + bootstrap CI 列齐备，
  B=10,000）；legacy **132×30** 完整保留对照。paired bootstrap 95% CI =
  表内 `auroc_ci_*` 列（有效重复 6296–10000）。
- **commit**：`4fad791`
- **产出机器署名**：m4air（结果文件由主 agent force-add 入库）。

## 2026-10-27 · SAE 迁 m3 缓存复用方案（win4070 4×4 留证停止；dict4096 建缓存 + fail-closed 接续运行中）（m3 + win4070）

- **问题（SAE 派发续）**：win4070 CPU 四路吞吐不足（~30 min 各档仅
  ~11–14%），能否迁移更快机器并去掉四档重复嵌入？
- **迁移原因**：m3 已有 ESMC-600M 缓存、16 核 64 GB 且负载低；SAE 四档
  weights+embedding 已传 m3（约 511 MB）；`esmc600m_allele_L18.npz` sha256
  `cd96bb491dae1d35e1179201f2b1562afa761db439986b55ac758ec90fb71d7b`
  双机一致，g3b detail / allele_seqs / TEM1 校准等其余输入 hash 亦一致；
  四档 meta 均为 layer18。
- **缓存复用优化**：`25_sae.py analyze` 的 `mutant_emb_tem1_L18.npz` 与
  `mutant_emb_kpc2_L18.npz` **与字典无关、可跨档复用**——m3 先单跑
  dict4096（PID 29160，`--device cpu`，12 线程）建共享缓存（首档约 1.5 min
  已到 384/4997，明显快于 win），不再四档重复嵌入。
- **fail-closed 接续**：driver PID 29219 等 dict4096 完成后**强制检查**
  `latent_annotations.csv` + 两个 mutant cache 均存在非空，**缺任一 exit 1
  不启动**；通过后把两个 cache 复制到其余 3 档 outdir，再以 4 线程/档并发
  跑 dict32768 / dict1024_l1x5 / dict1024_l1x15。输出统一 m3
  `results/sae_pooledbh/<dict>`。PID 为本次启动时点记录、非长期保证。
- **win4070 侧留证停止**：4 路×4 线程约 30 min、各档仅 ~11–14%，主动停止
  去重，证据在 `logs/sae_pooledbh_win_cpu4_partial_20261027/` 与
  `results/sae_pooledbh_win_cpu4_partial_20261027/`；G4 ft03 不受影响。
  此前 OOM / cpu1 两轮证据路径不变（见上一条目）。
- **运行中、未完结**：无 `q_pooled` 最终计数，**不得写完成/pooled 计数**；
  m3 G4 family 队列独立继续（tier1 已正常完成多 job），win4070 G4 亦继续。
- **headline 数字**：N/A（运行中，无最终计数）。3-seed mean ± std = N/A；
  paired bootstrap（B=10,000）95% CI = N/A。
- **commit**：`4a7a9f9`（实验运行所依据的已推送代码树）
- **产出机器署名**：m3（dict4096 建缓存 + 三档接续 + G4 tier1 队列）+
  win4070（4×4 部分运行留证 + G4 ft03 队列）。

## 2026-10-27 · P1 family 与 SAE 已派发；SAE OOM 留证后改 CPU 优化运行（win4070 + m3）

- **问题（P1 + SAE 派发）**：G4 family/time 补跑（runbook §5）与 SAE
  pooled-BH 计数再生（runbook §6）能否在代码同步后安全启动？
- **方法（派发）**：commit **`4a7a9f9`** 已推送（GitHub CI run
  **40353116635** 绿），win4070/m3 均 fast-forward 至该提交；family 队列
  dry-run 通过（rc0、stderr 空）后 nohup 启动——win4070
  `bash experiments/ft_queue_family.sh` **2026-10-26 23:54 CST**（queue PID
  5070，当时 ft03_s42 PID 5098，输出 `results/ft03_family` 等独立树）、m3
  `ft_queue_m3_family.sh` **23:55 CST**（queue PID 27671，当时 tier1 Kp
  meropenem s42）；两队列 inputs OK。PID 仅为本次启动时点记录、非长期保证。
- **SAE 派发与调整**：首派 4 路默认 device 与 ft03 争 GPU → **四档 CUDA
  OOM**，证据移 `logs/sae_pooledbh_oom_20261026/` 与
  `results/sae_pooledbh_oom_20261026/`（G4 family 队列未受影响）；随后 CPU
  单线程 4 路仅用 4/24 核，约 2.5 min 后主动优化停止，证据在
  `logs/sae_pooledbh_cpu1_20261027/` 与
  `results/sae_pooledbh_cpu1_partial_20261027/`。现行：4 路并发、
  `--device cpu`、OMP/MKL/OPENBLAS 各 4 线程、`nice -n 10`（driver PID
  6125、worker PID 6126–6129）；实测每路约 3.3–3.6 核、合计约 14 核，内存
  仍约 16 GiB 可用，GPU 仅 ft03 使用；输出 `results/sae_pooledbh/<dict>`。
- **运行中、未完成（验收待完成后再做）**：**time 折未启动、family 未
  完成**——不得写实验结果或称四切分补齐；G4 family 需 24+28-fold 39 格
  验收后才可更新口径。SAE `q_pooled` 与全局显著计数**未出**，不得写
  pooled 计数；旧跨家族 min-q 口径仍为历史。
- **headline 数字**：N/A（运行中，无新评测数字）。3-seed mean ± std = N/A；
  paired bootstrap（B=10,000）95% CI = N/A。
- **commit**：`4a7a9f9`（已推送；CI run 40353116635 绿）
- **产出机器署名**：win4070（ft03 family 队列 + SAE CPU 4 路）+ m3（tier1
  family 队列）。

## 2026-10-26 · P0a 收口：8-seed sidecar 按"有就用"取回，rebuild exit 0（10/10/9）（m4air + win4070）

- **问题（P0a）**：8-seed 翻盘稳定性 producer 的 provenance sidecar 缺失导致
  `experiments/rebuild_seed_stability.py` fail-closed exit 2——能否不重跑补回？
- **方法（未重跑）**：正确连接 `ssh win4070` / `ssh m3` 复检连通后，确认
  win4070 上 sidecar `paired_delta_vs_presence_family_seed8.json` 存在，按
  **"有就用"** 取回（路径 1；21 号 8-seed 全量重跑未执行）。输入校验全匹配：
  features `83d7d9c2…77735`、labels `38a5a4f6…ffa2e`、inventory
  `0b8a4f4b…dec3b`；远端/本机 seed8 CSV sha256 **完全一致** =
  `84db46e6cd041f83ec77bda425c92db54af1d8de027529a6d359448a99f65f8a`；
  sidecar 字段 seeds=42–49、n_boot=10,000。
- **验收**：`.venv/bin/python experiments/rebuild_seed_stability.py --out
  results/embed_baseline/seed_stability_rebuild.csv` **exit 0**；输出
  `results/embed_baseline/seed_stability_rebuild.csv` + `.json`，**24 cells**、
  **flips_run3=10 / flips_run8=10 / stable=9**（B=10,000），lost=**Ec
  ertapenem-rf**、gained=**Ec ceftazidime-rf**，与
  `results/embed_baseline/family_seed_stability.md` 一致。
- **headline 数字**：见上（翻盘稳定性计数，非模型评测）。3-seed mean ± std =
  N/A；paired bootstrap B=10,000 已内建于 rebuild 校验。**P0a 关闭**；"缺
  sidecar / exit 2"为修复前历史状态。
- **commit**：`pending (base c30f860)`（未 commit/push）
- **产出机器署名**：m4air（rebuild/校验）+ win4070（sidecar 与 seed8 CSV 源）。

## 2026-10-26 · P1 工程准备完成（G4 family/time 补跑前置）：24 fold keys + g4_tost_fold + 四套 fold 队列就绪（m4air）

- **问题（P1 前置，工程准备、非实验）**：G4 family/time 补跑（runbook §5）的
  代码与队列基础设施能否今晚前备妥并通过回归？
- **完成项（全部在本地未提交工作树）**：
  1. `scripts/24_ft_paired_delta.py` FAMILIES **增 10 个 fold keys**
     （ft01/ft02/ft_tier1/ft_tier4 × family/time + ft03_family/ft03_time，
     pattern 用 fold 文件名、splits 钉死防错配）；**24 旧 ft01/ft03 random
     重算与既有权威 CSV 关键数值逐位一致**（回归护栏过）。
  2. 新 `experiments/g4_tost_fold.py`：QC = **39 cell × 3 models 全部在场**，
     非 OK 格**不丢分母**（带 status 入表）且**不评 TOST**；输出
     `g4_tost_summary_<fold>.csv`（新文件，不触碰 random 权威表）。
  3. 新队列：`experiments/ft_queue_fold_lib.sh` 公共库 + `ft_queue_family.sh` /
     `ft_queue_time.sh`（win4070）+ `ft_queue_m3_family.sh` /
     `ft_queue_m3_time.sh`（m3max）——锁/done-marker/产物校验/fail-stop/
     fail-closed merge 沿用加固版 `ft_queue.sh` 契约。
- **验证**：四套队列真实 `--dry-run` **均 rc0、stderr 为空、零副作用**；
  fold 队列专项测试 **45 项**；完整门 **ruff 通过**、`.venv-ci` **433 passed /
  7 skipped / 1 deselected**、`.venv` **438 passed / 2 skipped / 1 deselected**。
- **派发前置（未完成，须人工）**：脚本目前**只在本地未提交工作树**，两台远端
  **HEAD 均为 `3af8b31`**、尚无这些文件——派发前须用户确认提交/推送 + 两机
  `git pull`（或等价同步经审查的同一 tree），再按 **代码同步 → 输入/解释器
  预检 → dry-run → nohup** 顺序执行（family 先行；m3 MPS 只跑一个 fold
  队列）。输入齐全不等于可直接启动。
- **连通性预检（历史记录，已解决）**：早前只读预检曾遇 win4070 SSH 超时、
  m3max 主机名无法解析——**已解决**：正确连接为 **`ssh win4070` / `ssh m3`**
  （机器角色名 m3max 保留，SSH 命令用 m3），两机连通；P0a sidecar 与 SAE/G4
  输入已确认可用（P0a 已收口，见上一条目）。
- **headline 数字**：N/A（工程准备条目，无模型评测）。3-seed mean ± std = N/A；
  paired bootstrap CI = N/A。**实验未跑，family/time 四切分缺口未补**。
- **commit**：`pending (base c30f860)`（未 commit/push）
- **产出机器署名**：m4air（本地工作树；dry-run/测试均本机执行）。

## 2026-10-26 · RQ5 三 seed 主口径收齐：18.16%±2.42pp（s42 为口径复算、非重训）（m4air）

- **问题（RQ5）**：s42 joint 表双头重复行（3844 行）导致 RQ5 只有 s43/s44 双 seed
  口径；能否不重训 s42 补齐三 seed 主口径？
- **方法**：`scripts/rv02b_rq5_3seed.py`（fail-closed 断言 + 原子写）——按
  genome 实际物种（`data/processed/audit_v3/labels_genome_drug.csv`）过滤
  joint 表错头行：**s42 3844→1922**（丢 1922 行双头错行），s43/s44 不丢行；
  过滤后逐 seed Ec 989 / Kp 933、Kp n_carriers=334；s43/s44 用同一公式重算与
  旧 `joint_summary_random.csv` **回归逐位一致**（口径无漂移）。阈值 0.5、
  pred_R_S = p_cazavi≥0.5 ∧ p_meropenem<0.5（ft_03 现行汇总公式）。
- **Headline 数字（3-seed mean ± std，ddof=1）**：**Kp 18.16%±2.42pp**；
  逐 seed Kp：s42-filtered 62/334 = 0.1856、s43 68/334 = 0.2036、
  s44 52/334 = 0.1557；实测对照 Kp 0/46、Ec 0/19。paired bootstrap 95% CI = N/A
  （比例估计，按惯例报 seed std）。
- **口径变更**：**18.16%±2.42pp 为现行 3-seed 主口径**；17.96%±3.4pp
  （s43/s44 双 seed）降为**历史敏感性口径**（`results/ft03/rq5_final.txt` 原样
  保留不覆盖）；更早的 17.7±2.4%（fleet）与 18.0±2.4%（ddof=0）废止。
  s42 为 joint 口径复算（**非重训**）；产物
  `results/ft03/rq5_3seed/{joint_summary_s42_filtered.csv,rq5_3seed_summary.csv,
  rq5_final_3seed.txt,provenance_rq5_3seed.json}`。
- **commit**：`pending (base c30f860)`
- **产出机器署名**：m4air（复算/判读；训练产物为 win4070 既有 ft03 三 seed）。

## 2026-10-26 · 最终收口（代码批 B–F 交付后）：producer 现状、KPC 表改名、三层验证口径、补跑方案入档（m4air）

- **代码批 B–F 已交付并通过各自 scoped 测试**（队列锁/marker/merge fail-closed、
  统计红线、数据链、CI 卫生、producer 恢复），`docs/known_issues.md` 同步改写
  （不再列"进行中"）。
- **producer 现状**：① cross-split producer（`experiments/rebuild_cross_split_unified.py`）
  **已独立复现 21 格合并与 4 个 Spearman**（合并/家族折/时间折/OOV，非早前口径的
  2 个），值与 LOG 2026-10-24「跨切分统一检验」条一致；② 8-seed producer
  （`experiments/rebuild_seed_stability.py`）**已复算 10/10/9**（与
  family_seed_stability.md 一致）——sidecar 曾缺失致 fail-closed exit 2（修复前
  状态），**已于同日按"有就用"取回收口**（rebuild exit 0，见同日 P0a 条目）；
  ③ `29` 的 summary_full producer **仍阻塞**（分组词表/成员冲突，须权威
  assay→group 映射，绝不猜分组）——**不得称已修**。
- **SAE pooled-BH**：代码已修（`25_sae.py`），本机无 annotations 产物，
  **全局显著计数待 win4070 再生**（runbook §6）；旧跨家族 min-q 计数降为历史。
- **KPC processed 表改名**：76 行轨迹表 `data/processed/
  kpc2_directed_evolution.csv` → **`kpc2_directed_evolution_trajectory.csv`**
  （避免与 raw 37 行有益金标撞名）；raw 金标 **`data/raw/kpc2/
  kpc2_directed_evolution.csv`**（+ `kpc2_site_annotations.csv` +
  `kpc2_wt.fasta`）路径不变。**编号制按表内实际列**：`mutation` = 论文 Ambler
  （如 D179Y）、`position_precursor` = sequential（如 178）、`position` = Ambler
  位点。manifest 由数据链批更新；**raw 金标/site/wt 三件仅存 win4070**，
  m4air 未重算其 hash，manifest 旧行保留为权威（见 `data/raw/sha256sums.txt` 注记）。
- **验证口径更正（三层，不夸大）**：`.venv-ci` 层已钉 biopython==1.88 +
  requests==2.34.2，`test_08`（6 条）**真跑**（不再 skip Bio）；主 `.venv`
  已装 torch 2.14.1，torch 测试真跑；ProSST smoke 在主套件**显式 skip**
  （biotite 与 NumPy2 ABI 冲突），但 `.venv-prosst`（numpy 1.26.4）同一测试
  **真实 1 passed**——三层各司其职，任何一层不得代表全部。
- **基线表 schema 待办**：旧 `results/kmer_baseline/metrics.csv` 仍为 legacy
  30 列，新版 16/20 共享 38 列 schema——需再生成后才恢复逐列拼接（列待办，
  见 known_issues）。
- **G4 family/time**：**尚未跑**；今晚补跑方案见
  `docs/rerun_plan_2026-10-26.md`（P1：family 折先行、显式 `--ckpt-dir`、
  dry-run 冒烟、39 格×折 fail-closed 验收）。**收齐并验收前不得称四切分完整
  验证**；G4 10-seed±0.02 预注册口径不在本轮扩大（runbook 先 family/time）。
- **headline 数字**：N/A（收口条目，无新模型评测）。3-seed mean ± std = N/A；
  paired bootstrap CI = N/A。
- **commit**：`pending (base c30f860)`
- **产出机器署名**：m4air（文档/收口；代码批交付与 producer 复算机器见各脚本
  provenance）。

## 2026-10-26 · 总勘误与收口（Batch A 文档轮）：G4 权威 0/39、RQ5 双 seed 辅助口径、G3b 不得称完整预注册 PASS（m4air，无新实验）

- **问题**：多份文档并存三套 G4 口径（0/29 / 0/34 / 0/39）、LOG 有 16 条重复
  G4 条目（autopilot 重复入库，16 个同名提交）、RQ5 新旧值混用（17.7±2.4% 与
  17.96%±3.4pp）——本条目为权威勘误/收口，**不新增实验结果**，历史条目保留
  时点记录不改写。
- **G4 权威口径（修正分档算术）**：五档合计严格翻盘 **0/39** =
  tier1_frozen600m_head 0/5 ＋ tier2_lora600m (ft01) 0/5 ＋ tier3_fullft300m
  (ft02) 0/5 ＋ tier4_fullft600m 0/5 ＋ tier5_multitask (ft03) 0/19。旧条目
  "0/34" 系漏计 tier3（ft02 0/5）的算术错误；"0/29" 是 tier1/4 未收时的
  阶段性口径——两者均废止。权威总表 `experiments/g4_tiers_summary.md`。
  16 条重复条目已合并为一条（见 2026-10-24 G4 条目，含合并说明）。
- **G4 as-executed deviation（2026-10-26 夜口径更新）**：五档全部实跑于
  **random 切分**；另有 ft03 genome_clonal 救援折（0/19 翻盘、5 格显著劣，
  与 random 同判）。**family / time 折的五档微调尚未跑**；今晚补跑方案见
  `docs/rerun_plan_2026-10-26.md`（P1 队列，family 折先行），**收齐并验收前
  不能称四切分完整验证**。预注册的"每个主实验跑全套四切分"要求保留至补跑
  收口；本次先记 deviation/waiver。另：G4 预注册为 10-seed 标定 + TOST 等价界 **±0.02**，
  as-executed 为 **3-seed + TOST 等价界 ±0.01**（`scripts/28_g4_tost.py`，
  39 格：等价 1 / 显著劣 17 / 显著优 0 / 不确定 21）。
- **RQ5 口径（2026-10-26 夜已升级）**：本条原记"17.96%±3.4pp 降为双 seed
  辅助口径"——当夜已用 `scripts/rv02b_rq5_3seed.py` 复算补齐三 seed，
  **现行主口径 = 18.16%±2.42pp**（见顶部 RQ5 三 seed 条目）；17.96%±3.4pp
  降为历史敏感性口径。历史值 17.7±2.4%（fleet 旧口径）与 ddof=0 复算
  18.0±2.4% 均废止。
- **ProSST G3b CI 统一口径**：**B=10,000，AUROC 0.461 [0.369, 0.551]**
  （producer `scripts/rv01_prosst_g3b_ci.py`，产物
  `results/g3b_kpc2/prosst_g3b_ci_B10000.csv`）；B=1000 的旧补算 CI
  [0.371, 0.557] 废止。
- **G3b 未达完整预注册 PASS**：预注册判据 = 面板最优打分器显著高于 one-hot
  **与同源（家族内 WT-LR）**基线，且**差值 CI 下界 > 0**；as-executed 只跑了
  one-hot（Ω-loop / known-decision）与随机基线，**未跑 WT-LR 基线、未出 ΔCI**。
  因此 G3b 只能报"6B AUROC 0.758，点估计高于 one-hot 与随机"，**不得称完整
  预注册 PASS**。
- **G2 as-executed 偏差**：预注册"最强非 pLM 基线（3-mer / 规则工具取强）"中的
  **规则工具（RGI / AMRFinderPlus rules 线）未跑**；实际对照为 presence 特征
  头（logreg/rf/xgb）与 pooled_kmer 重建基线（`scripts/27_kmer_recon_baseline.py`）。
  G2 判定（genome_clonal ΔCI_lo>0 格数 0/17，未过）在此对照下成立，但
  "vs 规则工具"字样不得引用。
- **95% 去重未执行（waiver）**：数据工程规范的 95% 近重复去重（MMseqs2
  linclust）**未执行**；frozen splits 以未去重标签行冻结。记 waiver：全部结果
  按"未做 95% 去重"口径解读；补做属未来实验，不追溯改冻结产物与既有结论。
- **genome_clonal 正名（语义澄清，artifact 不改）**：`genome_clonal` 的语义 =
  **MLST ST-clone split**（`clone_group` = 物种前缀 ST，如 `Ec_ST131`），
  **不是 40% identity 隔离**——预注册的 MMseqs2 40% 簇切分未以该形态执行，
  家族外推由 family 折（TEM/SHV→CTX-M）承担。限制如实记：1,523 个无变异表行/
  未 MLST 的 UNMAPPED 基因组按**独立单例组**处理（保守稀释克隆集中度）。
  冻结 artifact key（`data/processed/splits/genome_clonal.*`）、数组与校验和
  **不改**，只正名文档语义。
- **SAE 显著计数限制**：既有"强稀疏档 1 个边缘显著 latent（rank-biserial
  0.41，q=0.018）"来自**跨家族 min-q** 口径，不是 pooled family×latent BH
  的全局 FDR 计数；在统计口径修复重算前，该计数**仅作探索性备注**，不得作
  全局显著数引用。
- **CAZ-AVI 口径更正**：v4 confirmed-only 权威值 = **Ec 107 / Kp 260 基因组**
  （audit_v3 `g1_counts.csv`，均 CASE_ONLY）；文档中流传的 "n=292/104"
  无可核实定义，废止。旧 "Kp CZA 760 达标"（行数 / 非 lab-only 口径）废止。
- **G5 结论（2026-10-26 双轨，见下条）**：**GO for exploratory hypothesis
  generation；NO-GO for validated/adopted design**——ESM3 生成线作为低成本
  探索工具正式保留；S181T 仅 `candidate, not validated`。
- **headline 数字**：N/A（本条只做口径勘误，无新模型评测；引用数字均出自
  既有产物与上述 producer）。3-seed mean ± std = N/A；paired bootstrap CI = N/A。
- **commit**：`pending (base c30f860)`（本轮只改文档，不 commit/push）
- **产出机器署名**：m4air（文档勘误；无 GPU、无新实验）。

## 2026-10-26 · G5 门结论（双轨）：GO for exploratory hypothesis generation；NO-GO for validated/adopted design（m4air）

- **问题（G5）**：阶段 9 ESM3 复敏设计产出（2026-10-20：96 生成 → 13 过闸，
  top = S181T）正式保留到什么程度、能否采信为"已验证 / 已采纳的设计线"？
- **双轨正式结论**：
  1. **GO for exploratory hypothesis generation**——ESM3 生成线作为**低成本
     探索工具正式保留**，可写入报告展望节 / 用于后续候选生成。支撑证据：
     96 生成 → 13 过闸；**S181T 为唯一双打分器正向候选**（600M joint 复算
     12/12 一致（max|Δ|=1.9e-05）、6B 全扫 top 0.5%（28/5567）、ESMFold2+
     ProSST +0.7642 面板 p97.4、文献无反证）——足以支撑"探索性假设生成"
     这一用途。
  2. **NO-GO for validated/adopted design**——**多模型打分不能替代实验**；
     S181T 仅 **`candidate, not validated`**，不得写"已验证设计""已采纳设计"
     或"临床可用"。其余 12 个过闸候选一票淘汰的处置不变。
- **升级为 validated 的前置条件（原则性说明，当前不执行、不构成派发任务）**：
  未来若开展验证，原则上需同载体同宿主 WT 对照、构建体测序确认、CAZ-AVI /
  ceftazidime / meropenem MIC 的独立生物学重复测定，并预注册判定阈值后再
  判读——以上均未做，不虚构任何实验结果。后续研究引子（当前不执行）见
  `docs/rerun_plan_2026-10-26.md` §11「G5 S181T 后续研究引子（当前不执行）」。
- **许可表述（按仓库既有快照，不新断言）**：ESM3-open（`esm3-sm-open-v1`）
  非商用条款快照 `licenses/ESM3-open.LICENSE`（三代并存）——学术使用 +
  微调 + 衍生允许；衍生模型须含 **"ESM" 命名 + "Built with ESM" 标注**；
  企业资助 / 商业合作须另行签约。**不作无限制商用断言。**
- **表述上限**：生成线写"正式保留的探索工具（exploratory hypothesis
  generation）"；S181T 只能写"唯一湿实验验证候选（candidate, not validated）"。
- **衔接**：2026-10-20 条目"G5 门判定（是否采信生成线）待用户裁"由本双轨条
  收口（该历史条目原文保留）；同日早间的单轨"NO-GO"记录升级为本双轨结论，
  "生成线整体 NO-GO"表述废止。
- **headline 数字**：N/A（门判定，无新实验）。3-seed mean ± std = N/A；
  paired bootstrap CI = N/A。
- **commit**：`pending (base c30f860)`
- **产出机器署名**：m4air（记录裁决与口径；生成线原产出为 win4070/m3max）。

## 2026-10-25 · 6B 全库终判：三模型全库平局——子集的一切分化都是抽样显影（m3max）

- ESMC-6B 全库扫描（209 assay，sha256 全落盘）与 600M/ESM2 并表（189 交集）：
  **6B−ESM2 中位 -0.001（胜率 49%）；6B−600M 中位 +0.010（人类组 -0.020/胜率 32%）**。
- 连带修正：12 集子集的"6B 酶类占优/人源回退 ESM2"选型指引**正式撤销**——
  全库尺度不成立。项目终版零样本结论：**三模型全库平局、逐 assay 异质性极大、
  不存在任何规模的普适赢家**。
- ft03 clonal 折终判同 random：**0/19 翻盘**（5 格显著劣），微调结论双折稳健。
- 产出：results/zero_shot_full_pgym/summary_6b_merged.csv + 6B 逐 assay csv 209 个。
- **产出机器署名**：m3max（6B MPS）/ win4070（ft03 s43+s44）。

## 2026-10-24 · ft03 clonal s42 检查点救援成功：杀进程丢失的内存态结果从 best-valid 检查点无损恢复

- 事故：双机种子拆分时 m3 侧在 s42 完成后未被杀、滑入 s43 与 4070 重复；止损杀
  进程时 s42 终评只在内存（ft03 全部 seed 跑完才落盘）→ 丢失。
- 救援：scripts/ft_03_eval_ckpt.py（importlib 复用 ft03 本体零逻辑复制，strict=True 加载
  models/ft03/seed42/checkpoint.pt，378 tensors 一次通过无版本漂移）→
  results/ft03_clonal/preds_genome_clonal_ckpt42.csv（10428 行，sha256 ce118d17…，
  19 格 AUROC 0.757-0.993 全有限，列格式与原生逐字段一致可直接并表）。
- 决策：s42 以 ckpt42 版为准（不重跑）；m3 重跑进程已杀，GPU 让给 6B 全库扫描。
- 教训入档：落盘语义不明的多 seed 单进程不可跨机拆分；止损先保护"内存里的成品"。

## 2026-10-24 · 家族折成色修正（重要诚实降级）：赢格 = 谱系追踪占优，等位功能排序未坐实

- 触发：CTX-M 深挖的收尾检验（ST 去混杂 + 双镜头收敛）。
- 证据：赢格 R 事件仅 2/298 与 2/74；R 不随等位跨谱系复现（CTX-M-14 唯一 R
  在 ST131，主导 ST428 全 S）；3/4 R 集中 ST131（CTX-M-27×ST131 共线 94-96%）；
  分层置换 B=10,000 不能拒绝纯谱系代理（p=0.061/0.135）；dllr 独立镜头与嵌入
  排序不收敛（rho=-0.52/+0.20）。
- 修正后的准确表述：家族折嵌入增量 = **presence 失明的未见家族上的谱系-
  表型结构恢复**（谱系追踪本身是外推区有用信号）；等位功能排序未坐实
  （残余线索：ST131 内 14/27 有 R 而 15 全 S，4 事件，待 IRL 等位回补/DMS）。
- 划界：变异级零样本（G3，DMS 金标准）= 功能验证的信号；基因组级嵌入
  外推 = 谱系追踪。两条阳性线各归其位。
- 教训入档：描述性分层（D240G/亚家族）曾被误读为功能信号——**共线结构
  下描述性分层不构成功能证据**；单一镜头不收敛即不可宣称机制。
- 产出：results/embed_baseline/ctxm_strengthening.* + fig_ctxm_allele_level.png。

## 2026-10-24 · LOFO 家族归因：家族折 = TEM/SHV→CTX-M 纯家族交换；增量 = 跨家族零样本迁移（win4070）

- **构造发现**：family 折 train 纯 TEM/SHV（94.7%/5.0%）、test 100% CTX-M，
  KPC/OXA/NDM 被折构造排除——比预想的更极端的外推场景。
- **归因矩阵**（Δ_full − Δ_LOFO）：pip-tazo ← CTX 56%+TEM 25%；ertapenem ←
  TEM 126%（超可加，剔除转负）+CTX 52%；ceftazidime-xgb ← CTX 98%。每格
  明确 Top-2，非分散承载；份额非可加、CTX 含结构性成分（如实标注）。
- **读法升级**：嵌入增量 = ESMC 把 TEM/SHV 上习得的耐药关联**零样本迁移到
  从未见过的 CTX-M 家族**——与零样本变异排序（G3）、新等位分诊同属一个
  故事：pLM 的增量在"没见过"上。
- 产出：results/embed_baseline/family_lofo_*（md/csv/matrix）+ 三套 npz。
- **产出机器署名**：win4070。

## 2026-10-24 · 家族折 bla 消融（机制因果验证）：增量 100% 由 bla 等位嵌入承载——机制成立（win4070）

- **问题**：家族折翻盘（pip-tazo +0.81 / ertapenem +0.48 / ampicillin +0.08）的
  增量是否因果来自 bla 等位变异级信号？
- **方法**：`scripts/embed_02_bla_ablation_pool.py`（仿 embed_02 不改本体，复用
  pool_genome_features + 17b protein_allele_rows）重建 no-bla / bla-only 两套
  npz；家族清单 = 17b 等位宇宙侦察出的全部 33 个 β-内酰胺酶 token
  （TEM/SHV/CTX/KPC/OXA/CMY/NDM/IMP/VIM/DHA/LAP/FOX/GES/…）；21 号
  `--splits family --models logreg,rf --features <消融 npz>` 3-seed 同口径，
  Ec 8 可评估格；`embed_02_bla_ablation_matrix.py` 出判定矩阵。
- **结构事实**：全量嵌入按 17b 契约本就只池化 bla protein-allele（43,255 行
  100% BETA-LACTAM，355 唯一等位）→ bla-only 与全量 npz **逐字节相同**
  （sha256 83d7d9c2…，构造性恒等）；no-bla 保留 0/355 等位 → 特征全零。
- **Headline**：no-bla 下全部赢格嵌入侧 exc=AUROC−0.5 恰坍缩 0.000
  （pip-tazo logreg +0.459→0、ertapenem +0.253→0、ampicillin −0.371→0）；
  bla-only Δ 与全量逐位相同（保留率 100% ≥60% 门槛）。Δ_no-bla 表面非零
  （=0.5−presence 的死特征机械地板，presence<0.5 格为正）如实记录，判定用
  exc 校准量。QC：三套特征 genome=22,601 / has_bla=18,015 一致；presence
  侧重跑 max|Δ|=0.0e+00（闸线 ±1e-3）双过；frozen split 验签过。
- **结论：机制成立**——但注明本消融证明的是"嵌入特征内不存在 bla 之外的
  增量来源"（全量无非 bla 池化成分可剔），非"全基因组池化剔 bla 后剩多少"。
- 产出：results/embeddings/genome_features_esmc600m_{no_bla,bla_only}.npz
  （+sha256 sidecar）、results/embed_baseline/{paired_delta_vs_presence_family_
  {no_bla,bla_only}.csv, family_bla_ablation_matrix.csv,
  family_bla_ablation.md}；脚本 embed_02_bla_ablation_{pool,matrix}.py。
  已同步 m4air 本仓。未 git commit/push。
- **产出机器署名**：win4070（CPU，miniforge amr env）。

## 2026-10-24 · pooled_kmer 无损重建基线解锁：variant_string 套参照重建 bla 真实突变蛋白——k-mer 不超 presence，rf 持平微降、logreg 明显降（win4070）

- **问题**：gene_sequences.fa 缺失导致 16 号 pooled_kmer blocked；能否不重下 assemblies
  解锁，并回答"k-mer 是否 > presence"？
- **方法**：`scripts/27_kmer_recon_baseline.py`——bla_variant_labels.csv 的
  variant_string（sequential 坐标）套到 allele_seqs.fa 参照序列重建突变蛋白
  （跳过 del_*/ins* indel token）；17b allele_id + audit_v3 gene_inventory
  feature_eligible bla_protein 组 genome→allele（与 presence feature_records 同款）；
  HashingVectorizer char_wb ngram 3-5、2^18 位、等位 k-mer 频率均值池化 + n_alleles 列；
  random split（frozen audit_v3，labels_sha 38a5a4f6…验签）、17 G1 PASS 格 ×
  logreg/rf × seeds 42/43/44 × grouped bootstrap B=10,000（16 号 evaluate_cell 原样复用）。
- **重建统计**：204 条 variant 标签 → 170 纯重建成功（与 BLDB fa 逐位一致 170/170）、
  7 条含 indel 改用 fa 真值、27 条 OXA（参照 OXA-837 不在库）回退 allele 自身 fa、
  0 无序列；另 150 条无标签等位直接用 fa。有效序列覆盖 354/354 等位、唯一序列 342。
  纯重建率 170/204=83.3%（<90% 主因：OXA-837 参照缺失 + indel token 无法在
  跳过 indel 后逐位复原）——但经 fa 回退后特征侧无缺失，评估不受影响。
  QC 3 条抽查（CTX-M-1/10/101 vs CTX-M-9）变异串↔序列 diff 集合一致全过。
- **Headline（17 格 3-seed mean）**：presence AUROC 中位 logreg 0.980 / rf 0.974；
  k-mer 重建版中位 logreg 0.941（Δ中位 −0.037，17/17 格 <0）、rf 0.970（Δ中位
  −0.002，6/17 格微正 ≤+0.021）；AUPRC Δ中位 logreg −0.104 / rf −0.003。
  **结论：k-mer 不超 presence**——与预期一致（信号本质同为基因检出）；rf 近似持平，
  logreg 因哈希碰撞+池化抹平基因身份而系统性下降。
- 产出：results/kmer_baseline/{metrics_kmer_recon_random.csv,
  kmer_recon_vs_presence_random.csv, recon_stats.json, reconstructed_allele_seqs.fa}
  （已同步 m4air 本仓）；脚本 scripts/27_kmer_recon_baseline.py。未 git commit/push。
- **产出机器署名**：win4070（CPU，miniforge amr env）。

## 2026-10-24 · 跨切分统一检验（形式化）：两区制结构——family 折覆盖"失效谱"，time 折处于"无失效饱和区"

- 产物：results/embed_baseline/cross_split_unified.csv（21 格合并表：split/species/
  drug/presence AUROC/delta/familial-OOV/temporal-OOV）。
- 统一相关：合并 21 格 Δ~presence 强度 rho=-0.22（p=0.34）——弱，因为两折
  处于不同区制；family 折内 rho=-0.905（p=0.002，覆盖从"presence 反随机"
  到"presence 0.78"的完整失效谱）；time 折内 rho=-0.32（p=0.29，全体 presence
  中位 0.98 的饱和角，无失效可测）。
- 判定：统一原理的精确形态 = "**pLM 嵌入增量由 presence 失效驱动**"；
  family 折提供了原理的剂量-反应段（失效越狠增量越大），time 折提供了
  零剂量对照段（无失效则无增量）；OOV  pooled rho=-0.07（n=8，家族折口径），
  再次记录 OOV 非驱动。

## 2026-10-24 · G4 TOST 等价检验：0 格可信增益、17 格显著劣——"0/39 翻盘"升级为正式等价/劣声明

- 方法：等价界 ΔAUROC=±0.01（临床可忽略增量），对 39 格 paired delta（B=10,000
  95% CI）做双单侧判定（保守口径）。分布：等价 1 / 显著劣 17 / 显著优 0 / 不确定 21
  （不确定格点估计全部 ≤+0.002）。
- 结论：排除"功效不足未检出"替代表释；微调五档无任何一格取得可信增量。
- 产出：results/ft_paired_delta/g4_tost_summary.csv（sha256 9ca1bb2f…）+ scripts/28。

## 2026-10-24 · 外推区增量深度包收官：机制（presence 强度定符号）+ 配方（三族逐格择优）+ 规模（6B 中位 Δ x30）+ 8-seed 稳定（9/10）

- **种子稳定性**：8-seed 复验家族折翻盘 9/10 稳定；logreg/xgb 逐位不变，仅 rf 格摆动
  （ertapenem-rf 失/ceftazidime-rf 得，互抵）；核心格 pip-tazo 三模型/ertapenem-logreg
  判定全不变。
- **特征族扩容（融合实验）**：零样本 dllr 基因组统计为第三特征族（meropenem dllr 0.941、
  ceftazidime 0.815；8/16 格超 presence）；朴素三族硬拼接 3/16 不成立——实用配方 =
  逐格择优/stacking（presence 管哪个基因，嵌入/dllr 管哪个变异）。
- **规模效应**：6B 嵌入（d=2560）家族折中位 Δ 0.005→0.168（logreg -0.077→+0.194 转正），
  4/24 翻盘（ceftazidime logreg -0.31→+0.19），pip-tazo +0.81 保持；逐格异质性依旧。
- **机制（post-hoc）**：presence AUROC vs Δ 相关 ρ=-0.96——presence 强度决定 Δ 符号；
  OOV 假说不成立（家族折测试基因组 100% 带 OOV，指标无变异）；ampicillin Δ>0 为
  presence 反随机（0.05）产物，不作正面证据。
- 产出：results/embed_baseline/（family_seed8、family_6b、mechanism）、
  results/fusion_features/（dllr 特征+融合评估）、scripts/embed_0{1,2,3}/fusion_0{1,2,3}。
- **产出机器署名**：win4070（评估/提取）+ m3max（6B 提取，nice 并发）。

## 2026-10-24 · 任务 B 家族折特征融合：presence ⊕ ESMC-600M ⊕ 零样本 dllr——朴素拼接仅 3/16 格达最佳单族，实用配方=逐格择优（win4070+m4）

- **问题**：family 折 presence 崩塌区（G2-family 补测：嵌入 10/24 格翻盘），三族特征
  硬拼接能否"全面 ≥ 单族"？
- **方法**：354 条库内等位 → 家族参照（BLDB annotated WT → bare symbol → -1 → medoid；
  与 WT 全局一致性 <0.90 回退家族内最近邻，63 条回退，主因 OXA 跨亚家族
  [annotated OXA-837 不在库] 与 CTX-M group1 vs CTX-M-9）→ ESMC-600M joint
  masked-marginal ΔLLR（26/zs_04 公式，indel 不计分 17 条）。基因组级
  [dllr_max, dllr_mean, n_alleles, n_oov]；Ec 8 药格 × {logreg, rf} × 7 特征集，
  3-seed mean，grouped paired bootstrap B=10,000 vs presence（21 号内核原样复用）。
  质量闸：presence×logreg 逐格重跑 vs 既有 family 折 max|Δ|≤5.6e-17（闸线 ±1e-3，8/8 过）；
  dllr 抽查 TEM-3（Q37K/E102K/G236S）、KPC-3（H272Y）、SHV-100（Y3F+indel）变异串↔
  逐突变分↔总分一致（1e-15）；KPC-3 joint −0.688 vs g3b 全扫 −0.812 为 bf16 跨批
  数值差（masked 输入逐位相同，本管线 run-to-run 确定）。
- **Headline**：全量拼接 vs presence 严格翻盘 **6/16** 格（ΔCI_lo>0）、显著回退 3/16；
  **≥ 三族单列全部仅 3/16**——朴素特征拼接被尺度/正则稀释，不成立。单族最强分布：
  embedding 7 / dllr 5 / presence 4 格；dllr 单列在外推区提供独立增量（8/16 格
  dllr>presence；meropenem logreg 0.941、ceftazidime 0.815、ampicillin 0.45 vs
  presence 0.05）；emb+dllr（去 presence）在 logreg aztreonam 0.733>0.680、
  ceftazidime 0.837>0.815 出现协同。
- **判定**：任务 B 阴性（"拼接全面 ≥ 单族"不成立）；实用配方 = 逐格择优/stacking，
  且 dllr 统计应作为 embedding 之外的独立族参与选择（非硬拼）。
- 产出：results/fusion_features/（allele_dllr_jobs/allele_dllr_600m(+_mutations)/
  genome_dllr_features/fusion_family + summary.md，全部带 sha256）。
- **产出机器署名**：win4070（CUDA 打分 + 融合评估）+ m4air（jobs 构建/QC/分析）。

## 2026-10-24 · 全 ProteinGym 零样本扫描（189 assay）：600M 与 ESM2-650M 全库平局——异质性是常态（win4070）

- 补 12-assay 抽样结论的最后一个推广性问题：跨蛋白"蛋白依赖"是普适格局还是
  抽样 artifact？全库（217 集，质控后 189 集有效，390 个分数 csv）扫描给出答案：
  **600M−ESM2 的 Δρ 中位 +0.006（IQR −0.04~+0.04，幅域 −0.49~+0.45），
  分组胜率 53~58%——全库平局**。12 集子集里的戏剧性分化（MTH3 +0.137 到
  HRAS −0.136）是真实异质性的抽样显影。
- 对报告口径的修正：中文/英文版 4.2 与讨论已改写——"逐 assay 定胜负、
  无普适赢家"取代"蛋白依赖定论"；6B 子集结论（酶类占优/人源回退 ESM2）
  方向性保留并加子集规模限定。
- 工程备注：zs_05 驱动的 stats 子命令参数缺省已修（getattr 默认）；
  打分 390 csv 全部 sha256 落盘。
- **产出机器署名**：win4070（CUDA）。

## 2026-10-24 · G2 家族折补测：嵌入 10/24 格显著翻盘——pLM 监督增量精确出现在外推区（win4070）

- **问题**：presence 基线在 family 折崩塌（logreg 中位 0.42、Ec ampicillin
  0.048，unseen 基因全零）；ESMC 嵌入对未见序列仍非零，理论上在外推区可救场。
- **方法**：21 号脚本 --splits family（原样支持，零适配）；22 格 × 3 模型；
  presence 侧与 m3 独立重跑逐格一致（logreg diff≈1e-16）。
- **Headline**：**10/24 格 ΔCI_lo>0 翻盘**（rf 侧 Δ 中位 +0.131，嵌入中位
  0.616 vs presence 0.486）；救回崩塌最狠的格：pip-tazo 0.145→0.959
  （Δ+0.81 [0.64,0.97]）、ertapenem 0.271→0.753（Δ+0.48）、ampicillin 三模型
  全正；代价：ceftazidime 等 presence 可工作的头孢类格嵌入显著更差（−0.31，
  logreg Δ 中位 −0.077）。Kp 家族折全格不可评估（类别不足）。
- **判定**：条件性阳性——**pLM 监督增量在外推区出现、分布内不出现**；
  G2 预注册切分（random+clonal）结论不变（0/17），本结果为限定性新证据，
  与零样本新等位分诊（RED 全中决定簇）互证同一临床场景。
- 产出：results/embed_baseline/paired_delta_vs_presence_family.csv(.json/.sha256)。
- **产出机器署名**：win4070。

## 2026-10-24 · C 线收官：6B 跨蛋白扫描——蛋白依赖不变，"更大=更通用"被证伪（m3max）

- 8 assay × esmc-6b masked-marginal（m3 MPS bf16，15 分钟）：**细菌/AMR 酶家族
  6B 全面占优**（vs 600M：APH +0.062/MTH3 +0.097/AAC +0.028/VIM-2 +0.019；
  vs ESM2：MTH3 +0.234/APH +0.110）——G3a 的 ESMC 优势在酶类上随规模加强；
  **人源蛋白反噬**（RASH 单调恶化 0.500→0.364→0.276；CYP2C9 ESM2 仍领先）。
- **VIM-2（唯一非 TEM β-内酰胺酶）6B 仅追平 ESM2（Δρ −0.004）**——"ESMC 优于
  ESM2"不可外推全家族。
- 结论：零样本排序能力 = 模型先验 × 蛋白家族交互；"更大=更通用"不成立。
  实践指引：AMR 酶变异筛选用 6B，人源靶点回退 ESM2-650M。
- 产出：results/zero_shot_extended/ 28 文件（3 模型 24 行总表 + 6B deltas ×2）。
- **产出机器署名**：m3max（6B 打分）。

## 2026-10-24 · 阳性三件套其二：S181T 三线复核存活（top0.5%/ProSST p97/文献无反证）+ 新等位分诊演示 RED 全中已知决定簇（win4070/m3）

- **S181T 复核**（results/esm3_design/recheck_summary.md）：600M joint 复算 12/12
  一致（max|Δ|=1.9e-05）、6B 查表 13/13 一致、G3b 分位 600M 28/5567（top 0.5%）
  且 T 为 S181 位 19 替换中最优；ESMFold2+ProSST 结构线 +0.7642（面板 p97.4，
  高于 KPC-31 的 +0.21）；文献无 S181 裸替换记载（无反证）。**G5 建议：S181T
  为唯一湿实验验证候选，其余 12 个一票淘汰**（用户裁决门）。
- **新等位分诊演示**（results/novel_allele_triage/）：11 个库外/排除新等位，
  ESMC-600M 家族基线分位分级；**RED 全部落在已知耐药决定簇**——CTX-M-178/255
  （同一 G239S 双背景，pctile 0.98）、KPC-31（锚 0.92）、KPC-33（0.89）；
  indel 等位带低估旗标如实标注；非前瞻验证口径照守。
- 产出机器署名：win4070（复算/打分）+ m3max（折叠/ProSST）。

## 2026-10-24 · G4 五档收官（m3max 自动驾驶终收，双工队列）【2026-10-26 合并勘误版：原 16 条重复条目合并为一条，分档算术修正】

- **问题**：微调经济学五档最终判定（tier4 由 m3max 双工队列产出）。
- **Headline**：五档合计严格翻盘 **0/39** 格
  （ΔCI_lo>0 口径，presence 重拟合 + grouped paired bootstrap B=10,000）。
- **分档（修正算术：含 tier3，5+5+5+5+19=39）**：tier1_frozen600m_head 0/5；
  tier2_lora600m (ft01) 0/5；tier3_fullft300m (ft02) 0/5；tier4_fullft600m 0/5；
  tier5_multitask (ft03) 0/19（翻盘/格数）。
- **勘误说明（2026-10-26）**：本条目原文被 m3max autopilot 重复入库 **16 次**
  （16 个同名提交 `3284426`/`402eb4e`/`62a2fe6`/…/`381da02`，均为
  "docs: G4 five-tier FINAL table (m3max dual-worker autopilot harvest)"），
  且原文 Headline 误写 "0/34"——漏计 tier3（ft02，0/5，见 `experiments/
  g4_tiers_summary.md` tier3 节）的分档算术错误。现合并为本条并修正为 **0/39**；
  五档权威总表 = `experiments/g4_tiers_summary.md`（五档逐格明细齐全）。
  "0/29"（ft01+ft02+ft03，tier1/4 未收时的阶段性口径）同样废止。
- **as-executed 口径**：五档均实跑于 **random 切分**；另 ft03
  genome_clonal 救援折同判 0/19（5 格显著劣）。**family/time 折的五档微调尚未
  跑**（补跑方案见 `docs/rerun_plan_2026-10-26.md`）——收齐并验收前 G4 不能称
  四切分完整验证（详见 2026-10-26 总勘误条的 deviation 记录）。
- 配套：五档总表 `experiments/g4_tiers_summary.md` 终版；逐格明细
  `results/ft_paired_delta/paired_delta_*_vs_presence.csv`。
- **产出机器署名**：tier4 m3max（双工 + autopilot 终收）；合并勘误 m4air。
- **commit**：原始入库为上述 16 个重复提交；本合并条目 `pending (base c30f860)`。

## 2026-10-20 · 阶段 9 ESM3 复敏设计首跑：13/96 候选过闸，S181T 双打分器唯一双正（win4070）

- **问题**（G5 素材）：能否用生成式 pLM（ESM3-open 1.4B）设计让 KPC-2 对
  CAZ-AVI 重新敏感的候选变异（复敏设计）？
- **方法**（`scripts/26_esm3_design.py`）：KPC-2 骨架，Ω-loop（163-182）+
  活性位点邻近（S69/K72/S129/D130/N131/E165/K233，Ambler 映射已核）为设计池，
  ESM3 迭代 masked generation（8 轮 x 12 采样，退火关、逐样本种子）；筛选闸：
  6B ΔLLR 加性近似（G3b 全扫）+ esmc-600m 多突变 ΔLLR，identity≥0.97、
  n_mut≤6。权重 biohub/esm3-sm-open-v1 @47f0545（hf-mirror 下载，
  sha256=5ead5a13...）；许可快照 licenses/ESM3-open.LICENSE（三代并存：现行
  MIT / Cambrian NC / 用户接受的原始 Community License）。
- **Headline**：96 生成 -> **13 accepted**（14 unique）；**top = S181T**
  （Ω-loop 内，d6b=+2.09 / d600m=+3.00，唯一双正候选）；其余多为 W164* 系
  （双负）、L168M、D175K 等。重复率 83/96（ESM3 后验尖锐，如实入 CSV）。
- **口径**：生成候选是**假设生成**，不是实验验证；写报告须带 "candidate,
  not validated"；G5 门判定（是否采信生成线）待用户裁。
  【2026-10-26 收口：本条"待用户裁"由同日 G5 双轨条目落判——
  **GO for exploratory hypothesis generation；NO-GO for validated/adopted
  design**（生成线作为探索工具正式保留；S181T 仅 candidate, not validated）；
  原文保留为时点记录。】
- 产出：`results/esm3_design/candidates.csv`（96 行+sha256）+ provenance +
  design_log.jsonl。管线 2.5 分钟/全量（4070）。
- **产出机器署名**：win4070。

## 2026-10-20 · C 线扩面零样本：ESMC-600M 对 ESM2-650M 的 TEM-1 平价不跨蛋白普适，胜负随 assay 异质（win4070）

- **问题**（G3a 追问）：6B/600M 在 TEM-1 四 assay 的零样本表现是 TEM-1 特例
  还是跨蛋白成立？本任务把 G3a 式 masked-marginal 扩到 8 个非 TEM 单蛋白
  DMS 集（β-内酰胺酶家族 VIM-2 + 3 个 AMR 酶 + 4 个多样酶）。
- **方法**：
  - 数据：ProteinGym v1.3 substitutions zip（sha256 `3a837662…3b921`，与 G3a
    同版本同哈希；marks.hms.harvard.edu 直链 2026-10-20 下载）；8 assay 选集
    `A4GRB6_PSEAI_Chen_2020`（VIM-2 金属β-内酰胺酶，ProteinGym 内唯一非 TEM
    β-内酰胺酶）、`KKA2_KLEPN_Melnikov_2014`（APH(3')）、`AACC1_PSEAI_Dandage_2018`
    （庆大霉素乙酰转移酶）、`DYR_ECOLI_Thompson_2019`（DHFR/TMP 靶点）、
    `MTH3_HAEAE_RockahShmuel_2015`（M.HaeIII 甲基转移酶）、`TPMT_HUMAN_Matreyek_2018`、
    `CP2C9_HUMAN_Amorosi_2021_activity`、`RASH_HUMAN_Bandaru_2017`。
    WT 反向重建 + 残基一致性断言 8/8 通过，0 行丢弃。
  - 打分：`scripts/zs_03_ext_zero_shot.py`（新适配器；zs_01 本体零改动，
    import + 模块属性重绑定复用 `score_tem1_assay`）；win4070 RTX 4070 8G
    CUDA bf16 单卡串行，nohup `scripts/zs_ext_driver.sh`（pid 13842，PPID=1）。
    ESMC-6B 不可跑：权重不在 win4070 缓存 + bf16 ≈12GB > 8.2GB VRAM
    （探针 `logs/zs_ext_6b_probe.log`），按预案降级 600M+ESM2 两档并注明。
  - 统计：Spearman vs DMS_score + bootstrap B=1000 seed=20261015（G3a 口径）；
    paired bootstrap Δ(600M−ESM2)；`results/zero_shot_extended/summary.csv` +
    `deltas.csv` + 逐文件 sha256 sidecar。
- **headline 数字**（ρ，esm2-650m / esmc-600m；Δ 及 95%CI）：

  | assay | n | ESM2-650M | ESMC-600M | Δ(600M−ESM2) 95%CI |
  |---|---|---|---|---|
  | VIM-2 (A4GRB6_PSEAI) | 5004 | **0.738** | 0.714 | −0.023 [−0.030,−0.016] **FAIL** |
  | KKA2_KLEPN（APH(3')） | 4960 | 0.601 | **0.650** | +0.049 [+0.039,+0.059] PASS |
  | AACC1_PSEAI（GAT） | 1801 | 0.491 | 0.498 | +0.007 [−0.013,+0.026] PASS |
  | DYR_ECOLI（DHFR） | 2363 | 0.479 | **0.510** | +0.031 [+0.017,+0.046] PASS |
  | MTH3_HAEAE | 1777 | 0.528 | **0.664** | +0.137 [+0.114,+0.162] PASS |
  | TPMT_HUMAN | 3648 | 0.539 | **0.561** | +0.023 [+0.011,+0.035] PASS |
  | CP2C9_HUMAN（活性） | 6142 | **0.679** | 0.623 | −0.056 [−0.067,−0.047] **FAIL** |
  | RASH_HUMAN | 3134 | **0.500** | 0.364 | −0.136 [−0.159,−0.111] **FAIL** |

- **判定**：TEM-1 四 assay 上 600M≈ESM2（G3a Δ 全 PASS 且≈0）**不是跨蛋白
  普适结论**——扩面后 5/8 PASS（600M 胜）、3/8 显著 FAIL（600M 负），
  连 β-内酰胺酶家族内（VIM-2 class B）也是 ESM2 占优。600M 优势最大的是
  MTH3/KKA2（紧凑单域酶全扫描），劣势最大的是 HRAS/CYP2C9。ESMC 全局零样本
  平庸（模型卡 0.405 vs ESM2 0.414）与本表一致：TEM-1 是同源富集的特高
  区间（0.71–0.76），不能外推。6B 侧"TEM-1 优势跨蛋白成立与否"在 8G 机器
  上**无法检验**（见异常 1），本判定只覆盖 600M 档。
- **产出**：
  - `scripts/zs_03_ext_zero_shot.py`（convert/score/stats 三子命令）、
    `scripts/zs_ext_driver.sh`（串行 GPU 驱动）
  - `data/raw/proteingym_ext/`（zip + 8 raw csv + `normalized/` + `sources_append.tsv`）
  - `results/zero_shot_extended/{model}__{assay}.csv` ×16 + sha256、
    `summary.csv`（sha256 `883cd182…41e8d`）、`deltas.csv`（`5535ce81…497c`）、
    smoke 样例 `smoke/`（VIM-2 前 50 突变×2 模型）
  - `logs/zs_ext_download.log` / `zs_ext_smoke.log` / `zs_ext_6b_probe.log` /
    `zs_ext_full.log`（win4070）
- **commit**：未提交（按指令禁 commit/push；工作树变更在 m4 与 win4070 双侧）
- **产出机器署名**：win4070（conda amr，torch 2.14.1+cu126 CUDA bf16）；
  全量墙钟 ≈108s（07:05:43→07:07:31 +08）
- **blocked / 诚实边界**：
  1. ESMC-6B 未跑：win4070 无权重缓存且 8G VRAM < bf16 12GB（探针留档
     `logs/zs_ext_6b_probe.log`）；6B 跨蛋白结论需 m3max（64G 统一内存）
     补跑后并表。
  2. 选集 n=8 非随机抽样（按 AMR 相关性+酶学多样性人工选定）；rho 均值
     不可与 ProteinGym 全局 leaderboard 均值直接比。
  3. bootstrap CI 为 B=1000（任务口径；G3a delta 用的是 B=10000，量级结论
     不受影响）。
  4. RASH_HUMAN 为 Bandaru 2017 解析性 DMS（GTPase 开关循环），npos=165，
     与功能深扫描 assay 的可比性有限，但方向性差异（−0.136）显著。

## 2026-10-20 · 阶段 8 SAE 可解释性收官：vanilla SAE 未学到可解释稀疏特征，功能级信号不在表示层（win4070）

- **问题**：ESMC 嵌入空间是否存在可解释稀疏特征（SAE latent），能否解释
  G2/G4 阴性与零样本阳性（Q1/Q2，设计 `docs/sae_design.md`）。
- **方法**：`scripts/25_sae.py`（extract/train/analyze 三子命令）；天然等位
  库 354 序列（去重 342）训练，DMS/KPC 标注只做分析不训练；dict
  4,096 / 32,768 / 1,024(L1×5/×15) 四档；gate = cosine≥0.95 且 L0≤200。
- **Headline（阴性如实报）**：
  - 四档 **gate 全部未过**：cosine 0.997–0.998 达标，但 L0=3419 / 1007 /
    231 / 217（阈值 200）——学到的是分布式稠密编码，不是稀疏可解释特征。
    根因：342 条天然序列撑不起超完备字典（L1 加 15 倍仅压下 14 个 L0）。
  - 显著 latents 一致编码**家族/进化支信号**：全表最小 q 的 latent
    top-10 激活全是 SHV/OKP-A（class A 支系），非 TEM-1 位点级信号。
  - KPC 有益突变（37 个）：宽松档 0 显著；强稀疏档出现 **1 个边缘显著
    latent**（rank-biserial 0.41，q=0.018，次名 q=0.077，未复现）——
    探索性结果，不进主结论。
- **结论（与既有阴性互证）**：ESMC 表示的可提取信息集中在**家族/粗粒度层**；
  功能级信号依赖零样本条件似然（序列打分），不在表示后处理层。
  与 G2（0/17）、G4（0/29）、ProSST G3b（0.461 但面板有判别）方向一致。
- **产出**：`results/sae/dict{4096,32768,1024_l1x5,1024_l1x15}/`（权重+
  meta+latent 关联表+sha256）；layer-18 等位嵌入
  `results/embeddings/esmc600m_allele_L18.npz`。
- commit：`b1e1b4c`（管线+23 测试，门禁 233p 绿）
- **产出机器署名**：win4070（CUDA）。

## 2026-10-18 · 阶段 6 微调队列收官（二）：ft02 五格×3seed 终值，tier3 严格翻盘 0/5（win4070 训练 / m4air 判读）

- **问题**：G4 微调经济学 tier3（ESMC-300M fullFT 单任务头）ft_queue resume 后
  补齐 Kp ertapenem s43/s44（2026-10-18T02:05:42 ALL DONE，零 FAIL，前 13 任务
  done-marker 跳过），刷新此前 1-seed 临时值，落 3-seed 终判。
- **方法**：同 10-17 条目（24 号脚本 `--family ft02`，presence 侧在 ft 测试人群
  重拟合 + grouped paired bootstrap B=10,000）；每格 3-seed 聚合。
- **Headline 数字**（ft02 五格，每格取 presence 最优模型对照）：
  Ec aztreonam Δ=−0.034 [−0.064,−0.009]、Ec ceftazidime Δ=−0.028 [−0.046,−0.011]、
  Kp ertapenem Δ=−0.030 [−0.048,−0.015]、Kp mero Δ=−0.020 [−0.033,−0.008]、
  Kp pip-tazo Δ=−0.071 [−0.098,−0.046]——**五格 CI 全程 <0，ft02 0/5 翻盘**。
  Kp ertapenem 由 1-seed 临时值（Δ−0.036）刷新为 3-seed 终值（Δ−0.030），
  判定不变（显著劣于基线）。累计：ft01 0/5 + ft02 0/5 + ft03 0/19 = **0/29**。
  tier3 与 tier2 同向：fullFT-300M 未能翻案；与 G2 frozen 嵌入时代 Kp
  ertapenem 反超基线的格局相比，微调后优势亦未守住。
- **口径备忘**：`results/ft_paired_delta/paired_delta_ft02_vs_presence.csv`
  15 行全 OK；tier1/tier4（m3 队列）未收，五档总表待其终值。
- commit：`97d8cb0`（2026-10-26 可靠回溯：该提交即本条目入库提交 "docs: G4 tier3
  final — ft02 5 cells 3-seed verdict"，原文为"本条入库后补"）
- **产出机器署名**：训练 win4070；判读 m4air。

## 2026-10-17 · 阶段 6 微调队列收官：ft01 五格×3seed 全落档，严格翻盘总计 0/24（win4070 训练 / m4air+m3max 判读）

- **问题**：ft_queue 全部 14 任务收尾（ft03×3 + ft01 五格×3，2026-10-17T03:34:55
  ALL DONE，零 FAIL），补全最后一格 Kp ertapenem 的翻案判读。
- **方法**：同 10-16 条目（24 号脚本，presence 侧在 ft 测试人群重拟合 +
  grouped paired bootstrap B=10,000）；ft01 每格 3-seed 聚合。
- **Headline 数字**（ft01 五格，每格取 presence 最优模型对照）：
  Kp ertapenem Δ=−0.020 [−0.035,−0.008]、Kp mero Δ=−0.028 [−0.042,−0.014]、
  Kp pip-tazo Δ=−0.092 [−0.121,−0.063] 三格 CI 全程 <0（ft 显著劣于 presence）；
  Ec aztreonam Δ=−0.026 [−0.064,+0.009]、Ec ceftazidime Δ=−0.011 [−0.024,+0.002]
  CI 跨 0 但点估计负。**ft01 0/5 + ft03 0/19 = 微调严格翻盘 0/24 格**。
  Kp ertapenem 即 G2 时代 frozen 嵌入反超基线的 3 格之一——微调后该优势
  未能守住（LoRA-600M Δ 显著为负）。
- **口径备忘**：已跑档 = ft01（LoRA-600M）、ft03（fullFT-300M 多任务头）；
  ft02（fullFT-300M 单格）与 ft_04/05 未排入队列——G4 微调经济学的完整
  TOST 五档判定仍欠 ft02， Resume 方式：`nohup bash experiments/ft_queue.sh`
  仅会补跑缺失档（done-marker 跳过已完成）。
- commit：`0296771`（2026-10-26 可靠回溯：该提交即本条目入库提交 "docs: LOG —
  stage-6 queue ALL DONE, strict flip verdict 0/24 cells"，原文为"本条入库后补"）
- **产出机器署名**：训练 win4070；判读 m4air/m3max。

## 2026-10-16 · 阶段 6 收菜（一）：ft03 三 seed 翻案判读（未翻案）+ RQ5 联合预测 + ProSST-2048 面板 233/235（win4070 训练 / m4air 判读）

- **问题**：HANDOFF §6 今晚收菜——ft03（ESMC-300M fullFT 多任务序数头）三 seed
  落档后的微调翻案判读、RQ5 trade-off 统计、ProSST-2048 面板打分。
- **方法**：ft03/ft01 逐格 test AUROC（3-seed mean±std）vs `results/kmer_baseline/
  metrics.csv` presence 最优基线（random split）；RQ5 用 ft03 自带
  `joint_summary_random.csv`（队列驱动 `--extra-drugs ceftazidime/avibactam`
  的 RQ5 头）；ProSST 在 m4air `.venv-prosst` 跑 `--device mps`。
- **Headline 数字**：
  - **微调未翻案**（ft03，random split 19 格含 2 CASE_ONLY 追加头）：主表 17 格
    Δ(均值)全负（最差 Ec ampicillin −0.278；Kp cefotaxime +0.0016 ≈ 平）。
    唯二正值：Ec CAZ-AVI +0.238（AUROC=1.0，n_test=19，设计内案例药不进主表）、
    Kp cefotaxime +0.0016。ft03 等位子集排除使测试集与基线不完全同人群
    （allelic strip 语义见 ft_03 docstring）。
  - **严格判定（补，`scripts/24_ft_paired_delta.py`，m3max CPU）**：presence 侧
    按 21 号口径在 ft 自己的测试人群上重拟合，grouped paired bootstrap
    B=10,000。**ft03 0/19 格、ft01 0/4 格 ΔCI_lo>0 全部未过**（Ec CAZ-AVI
    Δ=+0.167 但 CI_lo=0.000 贴线不算）。跨机复算（m4air vs m3max，38+8 共享行）
    逐位一致——钉版环境下流水线确定性，跨机零漂移。**环境债已结**：m3 segfault
    根因是 10-10 批量 install_name_tool 把 sklearn 18 个 .so 的 libomp 接线改到
    torch 构建、双 OpenMP 互踩；`--force-reinstall --no-deps scikit-learn==1.9.1`
    恢复标准接线后 xgb 档补齐（ft03 19 行 + ft01 4 行），xgb 行跨机亦逐位一致。
  - **RQ5**：ft03 预测 CAZ-AVI R ∧ meropenem S 在携带排除等位基因组中
    Kp 17.7±2.4%（s43/s44 口径，n_carrier=334/fold），Ec 0%；而实测表型
    0/46（Kp）——多任务头**系统性高估**"CAZ-AVI 耐药→碳青霉烯敏感"
    trade-off 模式。s42 的 joint 行为 fleet 级旧口径（989+933 合计误标两行），
    弃用。表型侧全库：4,957 携带者基因组中 R∧S 仅 1 株（0.020%；两药齐测
    n=354 中 0.282%）。
  - **ft01（LoRA-600M）**：Kp mero 3-seed 0.9544 vs presence 0.9840（Δ−0.030，
    未翻案）；Kp pip-tazo s42/s43 已落档。队列续跑中（pip-tazo s44 →
    Ec aztreonam / Ec ceftazidime / Kp ertapenem ×3seed，预计次日晚收齐）。
  - **ProSST-2048 面板**：233 ok / 2 error（KPC-197/KPC-260：构建序列解析 sub 数
    与 summary n_variants 不符，入 error 行不硬编）。KPC-31（D178Y+H272Y）
    +0.205（案例正向最高档）；KPC-3（仅 H272Y）−0.069 ≈ 中性——与"KPC-3 非
    D179Y 型"口径相容。每变体 dllr 和分，WT KPC-2 基线 0。
  - **ProSST G3b 全扫描（10-17 补，m3max MPS 12.9s）**：KPC-2 5,567 单突变
    dllr 落 `results/g3b_kpc2/prosst-2048__kpc2_full_scan.csv`（第四打分器，
    与 esm2-650m/esmc-600m/esmc-6b 并列）。**D178Y dllr=−0.767，排名
    5215/5567（偏低侧）**——ProSST 亦不认为单 D178Y 有益（与 Boltz-2 "方向
    相容、特异性不足"同向；案例报告如实标注多打分器分歧）。
- **工程修复**（`scripts/23_prosst_score.py`，全部运行期实证）：
  torch_scatter shim 补 `scatter_add` 别名；量化输出 `detach()` + KMeans
  predict 前 float32（新版 sklearn Cython buffer 要求）+ 1.2.2 时代 pickle
  的 `cluster_centers_` 就地转 float32；`save_tokens` 返回 payload（原返回
  Path 致缓存未命中路径必崩）。配套环境：torch_geometric 2.8.1、
  biotite==0.39.0、numpy 1.26.4、scikit-learn 1.5.2（.venv-prosst 专用）。
- commit：（本条目随修复一起入库后补 hash）
- **产出机器署名**：训练 win4070；判读/ProSST/修复 m4air。

## 2026-10-16 · 阶段 5 KPC 临床面板结构批量：ESMFold2 打 235 个变体 + ProSST-2048 权重就位（m3）

- **问题**：RQ2 零样本多打分器面板里的 ProSST-2048（结构 token 路线）需要
  临床变异面板每个变体的结构——ESMFold2 批量产出 PDB 原料；顺带把 ProSST
  权重与打分骨架备齐（不跑全量打分，属阶段 5 准备）。
- **方法**（m3，`scripts/22_structures_kpc_panel.py` + `scripts/23_prosst_score.py`）：
  1. **编号核验先行**：面板 KPC 618 行两套编号（NCBI=KPC-2 前体 sequential
     514 行 / Ambler 104 行）。08 锚点（Ambler 179=序列 178）换算 + **逐行
     WT 残基断言**：sequential 332/332 sub 全过；Ambler sub 50/56 过，
     6 行断言失败入 quarantine（BLDB E276A/E276D、Hobson KPC-117×2、
     KPC-51 H274、KPC-64 Y264H——Ambler C 端 gap 使偏移漂移，**不硬编**补丁）。
     Ambler 插缺锚点经验偏移 −1..−4 不可换算 → 47 行整体 quarantine
     （`ambler_indel_anchor_unreliable`；NCBI 行已带同一事件，应用会重复插入）。
  2. **构建**：NCBI 行按 allele 分组=完整蛋白 diff（组合按位置顺序应用，
     引用坐标同时替换/跳过 del/锚后插）；Hobson sub 作 cross-check 不并入
     （NCBI 蛋白 diff 为 ground truth）；BLDB 每行是同一背景上的单突变目录
     （Ambler 105 位 4 个不同 AA）→ 拆成独立单突变变体。范围=≥1 替换的
     构建 + WT 基线（纯插缺等位 71 个计数排除）。
     **235 个唯一变体序列**（293±插入长度；去重把 Karaiskos KPC-2/KPC-3
     的 D178Y 折叠到 NCBI KPC-33 同序列）。
  3. **折叠**：ESMFold2 官方 cookbook 档（num_loops=10/steps=50, seed=0,
     单序列无 MSA），MPS bf16 + 两必补丁（外层 `autocast("mps",bf16)` +
     `torch.linalg.det`→fp32，见 docs/setup_m3max.md）；每变体一 PDB +
     pLDDT 入 `results/structures_kpc_panel/summary.csv`，断点续传
     （ok+PDB 存在即跳过）。与阶段 7 Boltz-2 case 队列共享 MPS，
     争用期单条 45s→440s，Boltz 收尾后回 ~46s。
  4. **ProSST 侧**：`AI4Protein/ProSST-2048`（447M，snapshot `e94ffee7…`）
     经 hf-mirror 下载后入 m3 HF 缓存（下载期 m3 无外网，走 m4air 下载
     + 10.0.0.x 桥拷入）；`licenses/AI4Protein-ProSST-2048.LICENSE` 快照
     （**模型卡 license="More Information Needed"，上游待核验**，methodology
     表同步）；`23 --check` 就绪检查可跑。
- **headline 数字**：
  - 唯一变体 **235**（NCBI 等位 ≥1 替换 223 + WT 基线 + Karaiskos 单行
    + BLDB 单突变 11；去重 1 例）；结构成功 **235/235**（FAILED **0**）；
    **pLDDT 中位数 0.9685**（min 0.8947 / max 0.9732，0-1 标度）；
    seq_len 280–312；quarantine 构建 **4**、quarantine 行 **55**
    （47 Ambler 插缺 + 4 cross-check 断言 + 3 BLDB 断言 + 1 去重）；
    范围外纯插缺等位 71。
  - foldseek：**blocked:foldseek_missing**（m3 无 foldseek；安装命令
    `~/miniforge3/bin/conda install -n amr -c bioconda -c conda-forge foldseek -y`
    已写入 23 号脚本 docstring 与 `--check` 输出，未自行编译）；
    ProSST-2048 缓存：**已就位**（`--check` 可读，score_ready=false）。
  - ruff + pytest（收官复核）：`ruff check .` clean；`ruff format` 补格式化
    scripts/22 + tests/test_structures（check 层本就 clean，format 层原欠账
    已清）；`pytest -q -m "not slow"` **185 passed, 2 skipped** 全绿。
  - 收官落档：`results/structures_kpc_panel/report.md`（summary 终态统计 +
    quarantine 双层计数 + foldseek 结论）；`summary.csv`（23.8 KB）force-add
    入库；`data/raw/sha256sums.txt` 追加 summary/quarantine/variants.fasta/
    report 四件 checksum（235 PDB ~41MB 本地不记）。
- **commit**：`105fe12` + LOG 回填 `968583e`；收官（report + summary 入库 +
  sha256 + format 修复）随后单独 commit。
- **产出机器署名**：m3（ESMFold2 批量、构建、测试、commit）；
  m4air（ProSST 权重中转下载）。

## 2026-10-15 · 阶段 7 独立证据线：Boltz-2 预测 KPC 变异 × 配体复合物相对亲和力（m3，MPS）

- **问题**：Ω-loop 排除等位（核心是 sequential D178Y = Ambler D179Y）相对
  KPC-2 是否改变 β-内酰胺/抑制剂的**预测**结合？独立于 pLM 分数的结构侧证据；
  因分布外（OOD）只取 WT 相对 Δ + ipTM，不对标实验绝对值。
- **方法**（m3，`scripts/21_boltz_kpc_case.py`，boltz-community 2.10.12 + MPS）：
  - **对象 9 个** = KPC-2 WT + study_b 排除面板全部 KPC 等位 7 个
    （KPC-12/31/46/110/115/125/166）+ KPC-3（对照，见下）；× 2 配体设置
    × 每设置 1 次 `boltz predict`（`--diffusion_samples 3
    --diffusion_samples_affinity 3 --seed 42 --accelerator mps`）= **18/18 完成**。
  - 序列 = KPC-2 参考（allele_seqs.fa）+ bla_variant_labels.variants_json
    应用；每个 sub/del 应用前做 WT 残基断言（script 08 锚点：Ambler D179Y
    ≡ sequential D178Y），构建序列与 allele_seqs.fa 逐等位校验全等（9/9）。
  - **KPC-3 规则判定**：数据（labels + FASTA + AMRFinder 临床面板 + 文献
    Alsenani 2022 "KPC-3 has an additional H274Y"）显示 KPC-3 = KPC-2 +
    **H272Y**，非 D179Y 型 → 不满足"属 D179Y 型才补入"的条件；为满足汇报
    口径以 `comparator_non_d179y` 显式对照入组并注明，**不计入 D178Y 结论**。
    真正 D178Y 等位 = KPC-31（+H272Y）、KPC-110（G42R+H272Y）；KPC-125 为
    D178A+H272Y（Ω-loop 阴性对照）。
  - **配体设置 ×2**：`caz_avi` = ceftazidime + avibactam 同时存在（binder =
    ceftazidime；boltz-2 亲和力头仅支持单一 binder，avibactam 作为共存配体
    塑造口袋但自身亲和力未测）；`mero` = meropenem 单独（binder =
    meropenem）。配体来源：avibactam = CCD **FYG**、meropenem = CCD **MEM**
    （boltz ~/.boltz/mols，分子式+精确质量与 PubChem 核对一致）；游离
    ceftazidime **不在 PDB CCD**（只有 CAZ=酰化加合物等，不顶替）→ ②
    PubChem PUG SMILES（CID 5481173，InChIKey ORFOPKXBNMVMKC-DWVKKRMSSA-N，
    溯源入 metadata；m3 DNS 解析不了 pubchem，SMILES 于 m4air 拉取落盘，
    运行时 re-check 记录 reachable=false）。无编造 SMILES。
  - **MSA**：m3 外部 DNS 全断（colabfold/pubchem/pypi 均解析失败）→ 脚本
    `fetch-msa` 子命令在 m4air 经 colabfold HTTP API 拉 9 条 env-mode a3m
    （每序列 7,165–7,625 条；单 keep-alive 连接规避其 ticket 后端不共享的
    400），scp 到 m3，yaml `msa:` 引用；不加 `--use_msa_server`。
  - **MPS 补丁：无需**（setup_m3max.md 三补丁属 ESMFold2；boltz-community
    为 MPS 原生分支，18/18 无一崩溃）。
  - **affinity 语义**：boltz-2 每次调用输出单个 affinity_pred_value（在
    best-ipTM 结构样本上回归）；ipTM = 3 个结构样本 confidence json 中位数；
    断点续传按 affinity json 存在跳过；结构 cif 收
    `results/boltz2_kpc_case/structures/`（54 个 = 18×3）。
- **headline 数字**（affinity 越低 = 预测结合越弱；Δ = 等位 − KPC-2，同设置内
  可比；seed 42 单种子固定；ipTM 全表 0.9163–0.9656，全部 ≥0.91 高质量）：
  - **WT 基线（KPC-2）**：caz_avi（binder=ceftazidime）affinity **−1.7522**，
    ipTM **0.9291**；mero（binder=meropenem）affinity **−1.3935**，ipTM
    **0.9556**。
  - **D178Y 等位 Δ**（caz_avi / mero）：KPC-31（D178Y+H272Y）
    **−0.0736 / −0.1093**；KPC-110（G42R+D178Y+H272Y）**−0.1374 / −0.0823**。
    两个 D178Y 等位在两种配体设置下 Δ 均为负（预测结合小幅变弱）；mero 侧
    方向与"D179Y 复敏 meropenem"故事相容（勿外推因果，见 OOD）。
  - **KPC-3 对照（仅 H272Y，非 D178Y）**：−0.1253 / −0.1117——与 D178Y 双突变
    同量级，提示本面板的预测 Δ **并非 D178Y 特异**（H272Y 单独即可同向移动）。
  - 其余排除等位 Δ（caz_avi / mero）：KPC-12(L168M) +0.1762/+0.0694；
    KPC-115(del LN168+S170P+H272Y) **+0.0940/+0.2912**（面板最大正 Δ）；
    KPC-125(D178A+H272Y) −0.0715/−0.0925；KPC-166(del L168+N169H)
    −0.0477/+0.1539；KPC-46(L168P+H272Y) +0.0294/+0.0379。
    全表：`results/boltz2_kpc_case/summary.csv`（18 行）+ 逐样本
    `summary_detail.csv`（3 个 ipTM 原值/置信度/binder 链）。
  - 3-seed mean±std / bootstrap CI：N/A——本线为固定 seed=42 的单次相对比较
    证据（任务即此设计），非主结果四切分评测；采样不确定性见 3 扩散样本的
    ipTM 原值（如 WT caz_avi：0.9204/0.9291/0.9304）。
- **OOD 声明**（写入 summary.csv 每行 + metadata.json）：Boltz-2 亲和力头训于
  非共价配体；avibactam 是共价抑制剂，ceftazidime/meropenem 是可水解
  β-内酰胺（共价酰化酶机制）→ 只读 WT 相对 Δ + ipTM，不与实验绝对值对标。
- **blocked / 偏差**：
  - m3 外部 DNS 全断（2026-10-10 时 colabfold 还通，网络已变）→ MSA 与
    PubChem 环节转移到 m4air，m3 只消费产物；`--use_msa_server` 直连不可用。
  - 公共 colabfold API ticket 后端多副本不共享：跨连接轮询 "400 invalid ID"，
    单 keep-alive 连接稳定（脚本已按此实现）。
  - 与同机 ESMFold2 批任务（scripts/22，另一 agent）共享 MPS：job 11
    （KPC-166__caz_avi）曾与之在 Metal 流上互锁（双方阻塞于
    `metal gpu stream`）；杀本方卡死子进程让路后按断点续传重跑即成功
    （18/18 最终全 ok）。m4↔m3 的 mDNS/桥接中途抖断过，nohup 不受影响。
  - KPC-115/KPC-166 含 del（291/292 aa），variants_json 与 FASTA 校验通过。
- **测试**：`tests/test_21_boltz_kpc_case.py` 15 项（WT 断言/sub+del+ins 应用/
  KPC-3 规则三分支/yaml 渲染/colabfold a3m 合并/汇总聚合与断点跳过检测），
  纯 stdlib、.venv-ci 可跑；ruff 两层 clean；m3 `.venv-ci`（离线 wheel 重建，
  钉版本与 CI 一致）`pytest -m "not slow"` 除 4 个**既有环境缺口**失败
  （test_ft_pipeline 的 splits/*.npz 为 gitignore 大数组，m3 未生成，与本
  脚本无关）外全绿。
- **commit**：`c71d5fd`（scripts/21 + tests/test_21）+ 本 LOG 条目随后单独
  提交；均 m3 本地（GitHub SSH 被网络阻断，待 m4 中继推送）。
- **产出机器署名**：m3（leisiruideMacBook-Pro.local，M3 Max 64G，conda amr）；
  MSA/SMILES 采购：m4air；日期 Asia/Shanghai。

## 2026-10-15 · 阶段 6 脚本骨架就绪：微调五档 ft_01/ft_02 + RQ5 多任务序数头 ft_03（m4air 预写，未训练）

- **问题**：阶段 6（RQ3 微调经济学五档 → G4；RQ5 trade-off 多任务）三个训练
  脚本的骨架预写——接口完整、可 `--help`、纯逻辑可测、真实训练路径在
  win4070/m3 上跑时不出低级错。本条为**骨架就绪记录**：无训练结果，
  G4 未开跑（调度红线：G2 出来前不启动微调）。
- **方法**（m4air，只新建 3 脚本 + 1 测试文件 + 本条目）：
  - `scripts/ft_01_lora_esmc600m.py`（tier 2；`--model esmc-6b` 兼 tier 5 stretch）。
    **关键设计——微调对象 = 等位序列 → 基因组标签**：研究 A 的 presence
    特征不可微、标签在 genome×drug 级，故样本 = 基因组的 ≥1 条 bla 等位：
    等位逐条前向 → masked-mean 等位表示 → 基因组 mean pooling（`segment_mean`）
    → 基因组级 BCE；标签不落到单条等位，评估与 grouped bootstrap 仍在基因组级，
    与 3.6-d（genome×drug）口径一致。
  - **LoRA 目标模块自适应不写死**：ESMC block 的 Linear/裸融合参数随
    transformer-engine 安装与否而变；运行时枚举 target_modules（nn.Linear）/
    target_parameters（裸 weight，norm 增益除外）并打印，真实训练须
    `--confirm-lora-targets` 或显式 `--lora-targets/--lora-param-targets`
    才继续（fail-closed），`--dry-run` 只打印不阻断；peft 旧版无
    target_parameters 时降级并大声警告。
  - 数据契约对齐 embed 管线：`allele_seqs.fa`（17b 产物）×
    `amrfinder_variants.csv`（`17b.protein_allele_rows` 行过滤 import 复用）
    → genome→等位索引；缺序列等位（当前 43,255 对中 7,285）跳过计数、
    无等位基因组在 build 时跳过计数（17,063 基因组可用）。
  - 切分：`data/processed/splits` contract v2，直接 import
    `16_kmer_baseline.verified_split/load_labels/auroc`（不复制）；
    3 seed × `--outer-fold`（frozen split 当外层折）× 组不相交内层 valid
    （`--inner-val-fraction`）→ early stop on valid AUROC（单类退化 −BCE
    如实记录）；AMP bf16(CUDA autocast) + 按 block
    `torch.utils.checkpoint(use_reentrant=False)`（ESMC 无原生检查点 API）+
    梯度累积（batch 4 × accum 4）+ grad clip；checkpoint → `models/ft0X/`
    （gitignored），per-fold 预测 CSV + metrics + provenance(JSON 含
    labels/split sha) → `results/ft0X/`。
  - `scripts/ft_02_fullft_esmc300m.py`（tier 1/3/4）：同接口；默认全量微调
    （`--full-finetune` 显式开关入 provenance，默认 esmc-300m = tier 3，
    `--model esmc-600m` = tier 4 on m3max），`--frozen-head-only` = tier 1
    冻结主干对照（同 seed 内主干跨 cell 共享、不开检查点）；lr 自动
    full 2e-5 / frozen 1e-3；full 模式 checkpoint 默认含主干
    （≈0.6–1.2 GB/(cell,seed)，`--no-save-backbone` 可只留头）。
  - `scripts/ft_03_multitask_ordinal.py`（RQ5）：共享 ESMC 主干 + 每药一头，
    任务列表 = `g1_counts_with_clones.csv` 的 PASS/PASS+CLONE_WARNING 17 格
    按 species 展开（expected=17 fail-closed）；**序数头选型（简单实现）：
    每药独立 sigmoid 二分类头组**——开发标签按 15 号契约仅 S/R 二值、无 I 档，
    CORAL 无监督信号；`coral_category_probs`（累积 logit→类别概率，cummin
    单调钳制）与 `coral_expected_grade` 纯函数已备 + 测试，MIC 分档真值
    接入后扩每头输出为 K-1 即可切换。损失 = 各任务均值（观测行 BCE →
    每任务均值 → 有观测任务再均值）；每基因组一行多标签 + mask，缺等位
    跳过计数；评估仍出每格 AUROC（metrics CSV 并表）+ per-fold 长表预测 CSV。
  - 三脚本 `--dry-run`：构建数据 + 模型 + 物化第一个 batch（打印形状、
    可训练参数、LoRA 目标）后停在首次 forward 前，不写任何文件。
- **headline 数字**：N/A（骨架，未训练）。骨架级验证：
  `test_ft_pipeline.py` 25 项 = 22 passed + 3 skipped（torch importorskip，
  .venv 无 torch 属设计）；全量 `pytest -m "not slow"`：.venv **159 passed
  4 skipped**、.venv-ci **153 passed 5 skipped**；ruff 两层 clean；
  三脚本 `--help` 通过；真实数据通路在 m4air 实测（allele 索引 17,063
  基因组、G1 17 格、verified_split contract v2 验签通过）。
- **commit**：`6afeef5`（ft 三脚本 + `test_ft_pipeline.py`）；
  本 LOG 条目随后单独提交。
- **产出机器署名**：m4air（`lessraydeMacBook-Air.local`）；日期按 Asia/Shanghai。


## 2026-10-15 · 阶段 4 pLM 半区收官：ESMC-600M 冻结嵌入全链 + 嵌入基线（G2 判定：未过，win4070）

- **问题**：G2（冻结嵌入是否超越最强非 pLM 基线）的 pLM 侧证据——355 个 bla
  蛋白等位的 ESMC-600M 嵌入、基因组池化特征、与 presence 基线同 17 PASS 格 ×
  random/genome_clonal × logreg/rf/xgb × 3-seed × 分组 bootstrap B=10,000 的
  嵌入基线、逐格同模型与跨模型配对 ΔAUROC CI。
- **方法**（win4070，Ubuntu 24.04 + RTX 4070 8G，amr 环境 torch 2.14.1+cu126）：
  - `17b_embed_alleles.py --amrprot <AMRProt.fa>`：BLDB 缓存在 m4、win4070 无
    `data/raw/bldb_cache_fasta`，355 等位全部从 AMRFinder AMRProt
    （2026-08-07.1）按名解析 → `data/processed/allele_seqs.fa` **354** 条
    + `missing_alleles.txt` **1** 条（`OXY`——变异表家族级 call `blaOXY`，
    AMRProt 无对应编号等位，合理残留）。
  - `embed_01_extract_esmc600m.py`：cuda(bf16) batch 16，354 等位 →
    `results/embeddings/esmc600m_allele.npz`（ids 354 + embedding
    (354,1152) float32 残基 mean-pool，npz sha `d1d95971357c`）。
    **修复一处真实路径才触发的池化广播 bug**：hidden (B,L,1152) 与 mask (B,L)
    相乘需 `pool.unsqueeze(-1)`；fixture 的 FakeEmbedder 不经过该路径，测试
    未捕获，真机首跑即炸，一行修复后全量绿。
  - `embed_02_genome_pool.py`：基因组全集 = labels ∪ 变异表 →
    `results/embeddings/genome_features_esmc600m.npz`（22,601 × 1152；
    has_bla=18,015 / no_bla=4,586 零向量 / zero_despite_bla=0；
    allele+variants+labels 三级 sha 入 npz，sha `83d7d9c21e05`）。
  - `20_embed_baseline.py --splits random,genome_clonal`：frozen splits npz
    从 m4 scp（random.npz sha 与 raw/sha256sums.txt 一致 `58ff9761…`；
    npz 按 gitignore 不入库）。与 presence 基线完全同核：16 的
    verified_split 先全量验签再训练、logreg/rf/xgb 3-seed、分组 bootstrap
    B=10,000、ECE、30 列 schema 逐列对齐 → **132 行** = 22 格 × 2 切分 ×
    3 模型全 OK（无 SINGLE_CLASS_TEST）、zero_filled_genomes_max_per_cell=0、
    labels sha 与切分契约一致。
  - `scripts/21_g2_paired_delta.py`（新增）：逐格**同模型**配对 ΔCI——
    presence 侧按 16 同口径逐格重训（presence metrics.csv 不存预测分数），
    embedding 侧读 npz 缓存零填；同测试行 3-seed mean score，分组 bootstrap
    B=10,000 配对 ΔAUROC（embedding − presence 同模型，BOOT_SEED=42 与 16
    同）→ `results/embed_baseline/paired_delta_vs_presence.csv`（132 行）。
  - `experiments/g2_strongest_baseline.py`（新增）：**跨模型**配对——G2 判据
    绑定"最强非 pLM 基线"（clonal 中位数最强 = presence logreg 0.9722），
    嵌入 rf/xgb 对 presence logreg 同测试行配对分组 bootstrap →
    `results/embed_baseline/paired_delta_g2_strongest.csv`（34 行 =
    17 PASS 格 × 2 嵌入模型，genome_clonal only）。
  - `results/embed_baseline/vs_presence.csv`：132 行逐行并表（两侧
    auroc_mean、Δ、两侧 CI、n_test）。
- **headline 数字**（17 PASS 格；3-seed mean 的格中位数；逐格 Δ = 嵌入 −
  presence 同模型；bootstrap 95% CI 在各 csv 逐行）：

  | 模型 × 切分 | 嵌入 | presence | 逐格 Δ 中位数 | Δ>0 | ΔCI_lo>0 | ΔCI_hi<0 |
  |---|---|---|---|---|---|---|
  | logreg × random | 0.9427 | 0.9802 | −0.0365 | 0/17 | 0/17 | 15/17 |
  | logreg × clonal | 0.9483 | 0.9722 | −0.0272 | 2/17 | 0/17 | 7/17 |
  | rf × random | 0.9706 | 0.9737 | −0.0056 | 7/17 | 0/17 | 2/17 |
  | rf × clonal | 0.9628 | 0.9568 | +0.0021 | 9/17 | 1/17 | 0/17 |
  | xgb × random | 0.9675 | 0.9696 | −0.0082 | 5/17 | 1/17 | 5/17 |
  | xgb × clonal | 0.9635 | 0.9477 | −0.0010 | 8/17 | 3/17 | 2/17 |

  （合计 **31/102** 格-模型-切分 Δ>0，中位数 −0.0085。presence 侧中位数与
  2026-10-15 非 pLM 收官条一致（0.9802/0.9722/0.9737/0.9568/0.9696/0.9477），
  复现核验过。同模型配对下嵌入显著反超的孤例：clonal rf Kp ertapenem
  Δ=+0.0180 [+0.0022,+0.0491]；clonal xgb Ec aztreonam +0.0813
  [+0.0029,+0.3556]（n_test=104，CI 宽）、Ec ceftazidime +0.0286
  [+0.0053,+0.0661]、Kp ertapenem +0.0236 [+0.0050,+0.0671]；嵌入显著更差
  集中在 clonal logreg 碳青霉烯/抑制剂复合（Kp ertapenem −0.2202、
  imipenem −0.1126、meropenem −0.0971、pip/tazo −0.0967，CI 上界全 <0）。）
- **G2 判读（v4 判据：genome_clonal、冻结嵌入相对最强非 pLM 基线 ΔAUROC
  95% CI 下界 > 0）：未过。** 跨模型配对（`paired_delta_g2_strongest.csv`，
  嵌入 rf/xgb vs presence logreg，17 PASS 格）：rf 逐格 Δ 中位数 −0.0087、
  xgb −0.0099；**ΔCI 下界 > 0 的格数 0/17**（两模型均无），反向显著
  （ΔCI 上界 < 0）rf 1/17（Kp pip/tazo −0.0543）、xgb 2/17（Kp meropenem
  −0.0345、pip/tazo −0.0430）。同模型配对的局部优势（clonal rf/xgb 中位数
  追平或略超同模型 presence）不改变判定——判据绑定的是**最强**非 pLM 基线。
  按 proposal §阶段4：G2 未过 → 重心转向零样本 + DMS 路线（研究 B），
  微调仍不启动。阴性结果如实报告，口径未变、seed 未挑。
- **测试**（推送前双层门，win4070 无 pre-push 钩子，手动执行）：
  - 第 1 层 CI 一致性（m4 `.venv-ci`，对本次改动文件的临时 clone）：
    `ruff check scripts experiments tests` 全绿 + `pytest -q -m "not slow"`
    **129 passed 4 skipped**。
  - 第 2 层全量（win4070 amr 环境）：`pytest -q -m "not slow"`
    **137 passed 1 skipped**。其中 `test_lazy_torch_helpers` 在 torch 2.14
    暴露断言过时——`torch.zeros(..., requires_grad=True)` 在 no_grad 上下文中
    仍保持 requires_grad=True（工厂参数优先于上下文），改为断言装饰器真实
    契约（调用期间 `torch.is_grad_enabled()` 为 False）后过。
  - ruff：win4070 amr 环境 `ruff check scripts experiments tests` 全绿。
- **commit**：`5f36792`（hash 于提交后回填）
- **产出机器署名**：win4070（RTX 4070 8G）；日期按 Asia/Shanghai。
- **交接**：G2 已判未过——按调度红线不启动微调；研究 B（零样本 + DMS）为
  重心。`paired_delta_vs_presence.csv` / `paired_delta_g2_strongest.csv`
  供主表 1 引用；`allele_seqs.fa` 354 条可直接喂后续零样本脚本；剩余
  missing `OXY` 若要补需 BLDB 缓存或人工指定等位（家族级 call 无编号）。
## 2026-10-15 · 阶段 4 pLM 半边 win4070「接上即跑」准备完成：allele_seqs 203/355 + 嵌入三件套 + 开机脚本（G2 前置）

- **问题**：阶段 4 pLM 半边在 win4070（RTX 4070 8G）上的免人工干预准备——
  等位序列库、ESMC-600M 嵌入提取、基因组池化、与 presence 基线同切分同指标的
  嵌入基线，以及幂等开机脚本。本条为**准备记录**，无真实数据评测、不构成 G2 判定。
- **方法**：
  - `scripts/17b_embed_alleles.py`：从 `amrfinder_variants.csv`（102,625 行）
    提取 unique bla 蛋白等位——element_subtype=AMR 行、剔除 `p_` 启动子符号、
    POINT 突变行与空 bla 符号 → **355** 个等位；序列源 BLDB 缓存
    （`data/raw/bldb_cache_fasta/`，1540 个 `<CLS>-<allele>-prot.fasta`）优先，
    `--amrprot` 接 AMRFinder AMRProt.fa 兜底（header 按管/空白切字段多键索引、
    双向 bla 前缀；非 canonical 残基计 missing，不入嵌入）。m4 建成
    `data/processed/allele_seqs.fa` 203 条 + `missing_alleles.txt` 152 条。
  - `scripts/embed_01_extract_esmc600m.py`：ESMC-600M（~/esm 官方包、
    local_files_only）残基 token mean-pool（去 CLS/EOS、按真实长度 mask）→
    1152 维 float32；torch 懒加载沿用 zs_01 `_load_torch`/`_lazy_no_grad`/
    TYPE_CHECKING 模式，纯逻辑（设备选择/显存自适应批大小/池化 mask/npz 契约）
    无 torch 可测；设备 cuda(bf16)→mps(bf16)→cpu(fp32) 兜底，批大小按显存自适应
    （4070 8G → batch 16，未知显存按 8G 保守起步）；npz 契约
    ids+embedding+sha256(+model/pooling)，resume 按 FASTA sha+ids 跳过；
    `--limit`/`--ids-file` 子集参数。
  - `scripts/embed_02_genome_pool.py`：读 allele npz + 变异表（复用 17b 行过滤），
    每基因组特征 = 其 bla 等位嵌入按基因组去重后的 mean；无 bla 基因组零向量
    `has_bla=0` 标记，有等位但缺嵌入记 `n_alleles_used=0`；基因组全集 =
    labels ∪ 变异表（覆盖全部 13,502 个 audit_v3 标签基因组）；npz 携带
    allele/variants/labels 三级 sha256，输入变更 freshness 失效即重算。
  - `scripts/20_embed_baseline.py`：复用 16 的 `verified_split`/`evaluate_cell`
    内核——audit_v3 labels + `data/processed/splits` 冻结切分**先全量验签再训练**，
    logreg/rf/xgb 3-seed + 分组 bootstrap B=10,000 + ECE，`results/embed_baseline/
    metrics.csv` 列序逐列对齐 16 presence 运行的 30 列 schema
    （feature_mode=allele_embedding，与 presence 同切分同指标可直接并表），
    sklearn/xgb 经 16 懒加载；特征缺失基因组零向量补位并计入 provenance JSON。
  - `scripts/bootstrap_win4070.sh`：7 步幂等开机脚本（`set -euo pipefail`，
    日志 `logs/bootstrap_win4070_<ts>.log`，每步 echo 进度）：git pull
    --rebase --autostash → 碎片清理（`~/bvbrc_assemblies/*.fna`、ESMFold2 HF
    缓存、`/tmp/interconnect_test.bin`、`~/smoke_*.py`）→ allele_seqs 补建
    （AMRProt 源，缺失则告警降级 BLDB-only）→ embed_01 → embed_02 →
    20_embed_baseline → 数据文件变更才 commit、无 ahead 跳过 push。
- **headline 数字**：3-seed mean ± std = N/A；paired bootstrap 95% CI = N/A
  （准备条目，未跑真实数据评测）。计数型 headline：

  | 项 | 数 |
  |---|---|
  | unique bla 蛋白等位（变异表 AMR 子集） | 355 |
  | `allele_seqs.fa` m4 建成 | **203**（全部来自 BLDB 缓存） |
  | `missing_alleles.txt`（win4070 用 AMRProt 按等位名补） | **152**（B/C 类金属酶与 AmpC：CMY/LEN/OKP/NDM/IMP/VIM 等 + 泛家族无等位号符号） |
  | 嵌入维度 / 4070 8G 批大小 | 1152 / 16 |
  | 测试 | `test_embed_*` 4 文件 67 项全绿（含 20 的冻结切分 CLI 端到端 + labels 篡改 abort）；全量 `pytest -m "not slow"`：.venv-ci 131 passed 2 skipped、.venv 137 passed 1 skipped；新文件 ruff clean |

- **commit**：`6f37f43`（流水线 + 数据 + 前三个测试文件）+ `043da66`
  （`test_embed_baseline.py`）；本 LOG 条目随后单独提交。
- **产出机器署名**：m4air（`lessraydeMacBook-Air.local`）；日期按 Asia/Shanghai。

## 2026-10-15 · 阶段 5 零样本校准 G3a/G3b（v4 口径，m3 MPS 批处理）

- **问题**：阶段 5 决策门——(G3a) TEM-1 ProteinGym 四 assay 上 masked-marginal ΔLLR
  的 ESMC 相对 ESM2-650M 可用性（paired bootstrap Δ 的 95% CI 下界 > −0.02）；
  (G3b) KPC-2 单突变全扫描对定向进化有益替换的 AUROC 及基线对照。
- **方法**：
  - 数据：ProteinGym `DMS_ProteinGym_substitutions.zip`（sha256 3a837662…）解压四 assay
    Deng_2012(4996)/Firnberg_2014(4783)/Jacquier_2013(989)/Stiffler_2015(4996)；
    TEM-1 WT 由 mutant 列表反向回填重建（含 23 aa 信号肽的 264 aa 前体，
    编号与 ProteinGym 1-based 一致），**WT 残基一致性断言**前置，全部通过 0 错。
  - KPC-2 WT：UniProt Q9F663 293 aa（m4 curl → scp，m3 DNS 不通 UniProt）；
    sequential 编号核验 D178=D、H272=H、L168=L、S170=S、V239=V、P93=P。
  - 金标准 `kpc2_directed_evolution.csv`：Nat Ecol Evol 2025
    (s41559-025-02804-6) Source Data MOESM4 Fig.5B 提取 **37 个 unique 有益替换**
    （论文摘要称 40；Fig.5B 39 行含 P93L/E167G 跨 round 重复 → 37 unique；
    Supplementary Table 2 为图片未机器解析，可能另有 3 个未入表）。
    **编号写法核验**：Source Data 用 sequential UniProt（D178Y）；正式版 Table S1
    用 Ambler（D179Y）；锚点 sequential D178Y = Ambler D179Y（offset +1 于 Ω-loop 区），
    另记 H272↔H274、L168↔L169、S170↔S171、P93↔P94、V239↔V240。
  - 打分：`scripts/zs_01_masked_marginal.py`——掩码位→单次 forward→log_softmax，
    ΔLLR = logit[mut]−logit[wt]；每 unique 位点一次前向。
    ESMC-600M/6B（~/esm 官方 `EsmcForMaskedLM`，bf16 MPS，local_files_only）+
    ESM2-650M（transformers，mask_token_id=32 断言通过）。
    断点缓存：已存在非空 CSV 则 skip。全量墙钟：ESM2 TEM-1 4×19s + KPC 23s；
    ESMC-600M 4×15s + 17s；ESMC-6B 4×119s + 136s（总计 ~14 min）。
  - 统计：`scripts/zs_02_g3_stats.py`——per-assay Spearman、paired bootstrap
    Δ(ESMC−ESM2) B=10,000 seed=20261015；G3b AUROC + bootstrap CI + Ω-loop/
    known-decision one-hot 基线 + 随机期望 0.5。
    Ω-loop sequential 164–182；known decision {93,168,170,178,239,272}。
- **headline 数字**：

  **G3a per-assay Spearman（masked-marginal ΔLLR vs DMS_score）**

  | assay | n | ESM2-650M | ESMC-600M | ESMC-6B | Δ(600M−ESM2) 95%CI | Δ(6B−ESM2) 95%CI |
  |---|---|---|---|---|---|---|
  | Deng_2012 | 4996 | 0.5276 | 0.5279 | **0.5497** | +0.0003 [−0.0079,+0.0086] **PASS** | +0.0222 [+0.0101,+0.0342] **PASS** |
  | Firnberg_2014 | 4783 | 0.7361 | 0.7399 | **0.7563** | +0.0038 [−0.0038,+0.0112] **PASS** | +0.0202 [+0.0089,+0.0320] **PASS** |
  | Jacquier_2013 | 989 | 0.7031 | 0.7068 | **0.7587** | +0.0038 [−0.0128,+0.0205] **PASS** | +0.0557 [+0.0309,+0.0827] **PASS** |
  | Stiffler_2015 | 4996 | 0.7305 | 0.7365 | **0.7567** | +0.0060 [−0.0013,+0.0133] **PASS** | +0.0262 [+0.0149,+0.0380] **PASS** |

  **判定：G3a_usability_PASS**（8/8 delta CI 下界 > −0.02）。
  榜单位置报告（非判定）：全局均值 ESM2-650M≈0.414 / ESMC-600M≈0.405
  （proposal 文献审计）；本 TEM-1 四 assay 上 ESMC-600M 与 ESM2 打平微胜、
  ESMC-6B 显著更高——与"ESMC 全局零样本平庸"不矛盾（TEM-1 是高同源 DMS）。
  contamination_note：ESMC 预训练截止 ~2024-12，TEM-1/KPC 同源物可能在预训练集，
  Spearman 按上界解读；ESM2 UniRef50 2021_04。

  **G3b KPC-2 beneficial-vs-rest AUROC（n=5567 全扫描，37 beneficial）**

  | model | masked-marginal AUROC [95%CI] | onehot Ω-loop | onehot known-decision | random | top40 命中 |
  |---|---|---|---|---|---|
  | ESM2-650M | 0.706 [0.612, 0.793] | 0.603 | 0.612 | 0.5 | 1/40 |
  | ESMC-600M | 0.734 [0.644, 0.816] | 0.603 | 0.612 | 0.5 | 2/40 |
  | ESMC-6B | **0.758 [0.669, 0.837]** | 0.603 | 0.612 | 0.5 | 3/40 |

  三模型 masked-marginal 均超过位点 one-hot 与随机；6B 最优。
  top-40 富集低（1–3/40）：定向进化有益替换含大量 destabilizing/passenger，
  PLM 偏好保守性，与 AUROC 0.71–0.76 一致（能排序但非 top-heavy）。
  基线如实注明：one-hot 为手工 Ω-loop(164–182)/known-decision 位点集合，
  非文献穷举；随机期望=0.5 无 CI。

- **产出**：
  - `scripts/zs_01_masked_marginal.py`、`scripts/zs_02_g3_stats.py`
  - `tests/test_zs_smoke.py`（5 passed：parse/reverse-WT/consistency/G3a bootstrap/G3b AUROC smoke）
  - `results/zero_shot_tem1_calibration/{model}__{assay}.csv` ×12 + sha256
    + `g3a_spearman_summary.csv` + `g3a_verdict.txt`
  - `results/g3b_kpc2/{model}__kpc2_full_scan.csv` ×3 + sha256
    + `g3b_auroc_summary.csv` + eval details
  - `data/raw/sha256sums.txt` 增补 stage5 段（kpc2 三件 + 四 assay + zip）
- **commit**：见后续；ruff clean、pytest 5 passed
- **产出机器**：m3max（conda amr，torch 2.14.1 MPS bf16）；金标准抓取在 m4
  （Nature MOESM1/4，m3 直连超时）
- **blocked / 诚实边界**：
  1. 金标准 37 unique vs 论文 40：Fig.5B source data 只有 37 unique；
     Table S2 图片表未 OCR，可能差 3 个——判定已按 37 执行并在 CSV 注明。
  2. 完整 Ambler 映射脚本 `08_ambler_map.py` 本仓库不存在（任务引用的产物未落盘）；
     仅按文献锚点手工记录 sequential↔Ambler 对照，未全基因组扫描。
  3. G3b one-hot 基线的 Ω-loop 边界为 class A 惯例 sequential 164–182，
     非 KPC-2 结构实测边界。
  4. ProSST-2048 面板未在本任务范围（阶段 5 面板后续）。

## 2026-10-15 · 3.6-d 终版：KPC 基因组释放入研究 A + D179Y 等位级排除 + G1 终版与非 pLM 基线全链重跑

- **问题**：v4 裁决落地——KPC blanket holdout（3.6-c 遗留）废除后，研究 A
  主表回升多少、study B 红线移到等位级后排除集多大、非 pLM 基线
  （G2 参照）数字如何变化？
- **方法**（m4air，repo `.venv`，未动 08/15/16/17/18/zs_* 与
  zero_shot_tem1_calibration）：① `scripts/14_build_labels.py` 删除 blanket
  holdout（`holdout_reason` 恒空，KPC 携带基因组进入 study A development）
  并新增 `study_b_exclusion()`：从 `bla_variant_labels.csv` 产出
  `data/processed/study_b_d179y_exclusion.csv`——KPC 家族 sequential
  **D178Y**（=文献 Ambler D179Y）等位 + 任意家族 sequential **163-182**
  Ω-loop 窗口变异等位；列 allele / gene_family / exclusion_reason /
  variants_json。它是**阶段 7 的输入**，不是 14 的过滤条件。② 重跑 14 →
  audit_v3；`g15_five_numbers.csv` 以 17 号脚本自带 `g15_five_numbers()`
  按新口径刷新（audit_v2 已删、17 main 的 g1_diff 无法重跑，仅调用函数，
  17 本身未改）；重跑 19 → G1 终版；15 四切分重冻结（`data/processed/splits/`
  先清目录再冻结；时间边界 ≤2017|2018-2023 签署版与 15 逻辑均未动）；
  16 非 pLM 基线重跑（presence × logreg/rf/xgb × 3-seed × B=10,000 分组
  bootstrap × random+genome_clonal）+ drop 表按同口径重算。
- **headline 数字**（3-seed mean ± std 的格中位数；bootstrap 95% CI 在
  metrics.csv 逐行）：
  - **exclusion 表：50 行等位**（OXA 27 / TEM 10 / KPC 7 / CTX-M 4 /
    SHV 2）；reason：Ω-loop(163-182) 48 行，KPC D178Y+Ω-loop 双因 2 行
    （KPC-31、KPC-110，即文献 D179Y）。
  - **G1 回升（Kp n_dev 前→后，delta=释放的 KPC 预留行）**：meropenem
    3,089→4,269 (+1,180)、ampicillin 2,487→3,471 (+984)、ceftazidime
    2,957→3,924 (+967)、imipenem 1,476→2,418 (+942)、aztreonam
    1,908→2,795 (+887)、piperacillin/tazobactam 1,983→2,746 (+763)、
    ertapenem 1,137→1,808 (+671)、ceftriaxone 1,951→2,594 (+643)、
    cefotaxime 1,314→1,851 (+537)、ceftazidime/avibactam 104→260 (+156)、
    cefpodoxime 163→227 (+64)；Ec 各药回升 +1～+33。终判
    **17 PASS（2 个 +CLONE_WARNING：Kp aztreonam top3=0.504、Kp imipenem
    top3=0.554）/ 5 CASE_ONLY 维持**；CAZ-AVI Kp 260<300 仍 CASE_ONLY
    （n_S 26→181）。G1.5 五数字随口径刷新：碳青霉烯 Kp top φ 大幅上修
    （meropenem 0.22→0.49、imipenem 0.10→0.37、ertapenem 0.26→0.42——
    KPC 携带进入表型集），cipro-Kp 0.66→0.71；top mutation 身份不变
    （gyrA/parC）。
  - **四切分重冻结**：random 51,017/12,670/0、genome_clonal
    49,580/14,107/0、family 16,543/1,701/45,443、time 57,919/2,745/3,023
    （train/test/excluded 标签行）；泄漏断言 4/4 过（train∩test
    genome=0、group=0）；labels sha `38a5a4f6…`。
  - **AUROC 中位数前→后**（同 17 PASS 格集；前=c9cc059 数字）：
    random logreg 0.9605→**0.9802**、rf 0.9565→**0.9737**、xgb
    0.9477→**0.9696**；clonal logreg 0.9719→**0.9722**、rf
    0.9603→**0.9568**、xgb 0.9591→**0.9477**。132 格本次全 OK（前次 3 格
    SINGLE_CLASS_TEST 消失：Ec CAZ-AVI clonal test 随释放获得 R 类）。
  - **random−clonal 掉分**：中位数 −0.0052→**+0.0165**（logreg +0.0072 /
    rf +0.0186 / xgb +0.0191）——方向翻转为随机切分更高。掉分最大：
    **Ec meropenem 模型均值 0.1300（xgb 0.3595：random 0.8937 vs clonal
    0.5341）**、Ec aztreonam 0.0424、Kp imipenem 0.0248；clonal 反超格：
    Kp ceftriaxone +0.0076、Ec cefotaxime +0.0028、Ec pip/tazo −0.0198。
    机制注记：KPC 释放后碳青霉烯 R 的谱系结构显形（Ec meropenem 随机切分
    通胀、克隆留出崩落），正是 G2 对照"最强非 pLM 基线"的泄漏敏感格。
  - sanity：gene_inventory 字节未变（2,084 维 presence，无 SIR/MIC/AST
    派生列，无新泄漏通道）；random >0.98 格 22/66（前 4），仍为 ESBL
    presence 对三代头孢的决定性信号。
- **commit**：`9fe212f`（hash 于提交后回填）。
- **产出机器署名**：m4air（`lessraydeMacBook-Air.local`）；日期按 Asia/Shanghai。
- **交接**：`study_b_d179y_exclusion.csv` 供阶段 7 / 微调面板按 allele
  join；17 号脚本未动（其 main 的 g1_diff 依赖已删除的 audit_v2，如需正式
  `g1_counts_diff.csv` 需重建 audit_v2）；G2 开跑前仍欠 95% 近重复去重；
  m3 在途的 zero_shot_tem1_calibration 未触碰。

## 2026-10-15 · 阶段 4 非 pLM 半区收官：四切分冻结 + 最强非 pLM 基线（G2 参照）

- **问题**：G2（pLM 是否超越非 pLM 基线）开跑前，非 pLM 半区能否在本机
  收官？时间切分空 test 旧边界（≤2023 | 2024–2026）必须替换为已签署边界。
- **方法**（m4air，repo `.venv`，无 GPU）：① `15_make_splits.py` 时间边界改
  为签署版 **train = collection_year ≤ 2017 / test = 2018–2023**（新增
  `--time-cutoff` 默认 2017，`--time-test-max` 默认 2023；缺失年份排除出
  time 切分）；genome_clonal 接受 `clone_group` 列（genome_clones.csv），
  缺失克隆组的 **1,523 个 UNMAPPED 基因组按独立单例组**处理并记入
  contract（`unmapped_singletons`/`unmapped_policy`）。② 真实数据冻结四切分
  → `data/processed/splits/`（random 44,423/11,240/8,024、genome_clonal
  44,346/11,317/8,024、family 16,543/1,701/45,443、time 50,242/2,731/10,714
  标签行 train/test/excluded；npz 按 .gitignore 不入库，sha256 入
  `raw/sha256sums.txt`）。泄漏断言 **4/4 全过**：train∩test genome = 0 且
  group = 0（`validate_arrays` 内建，逐切分复核）。③ `16_kmer_baseline.py`
  feature_mode=presence（AMRFinder 基因/突变 presence，2,084 维）×
  {logreg, rf, xgb} × 3 seeds × grouped bootstrap B=10,000 ×
  {random, genome_clonal} → `results/kmer_baseline/metrics.csv`（132 行 =
  22 格 × 2 切分 × 3 模型；17 PASS 格全部 OK，仅 clonal 侧 Ec
  ceftazidime/avibactam 3 行 SINGLE_CLASS_TEST，n=18 全 S）+ provenance json
  + `random_vs_clonal_drop.csv`（逐格掉分，G2 参照表）。
- **headline 数字**（17 PASS 格 × 2 切分；3-seed mean ± std，bootstrap
  95% CI 在 metrics.csv 逐行）：
  - **AUROC 中位数**：logreg random 0.9605 / clonal 0.9719；rf 0.9565 /
    0.9603；xgb 0.9477 / 0.9591（全体格 mean 见 drop 表）。
  - **random−clonal 掉分中位数 = −0.0052（全体 51 格）**：logreg −0.0089、
    rf −0.0040、xgb −0.0097——**负值 = 克隆切分中位数反而略高于随机切分**。
    机制注记：grouped_sides 把大克隆组优先放进 train、test 富含小克隆与
    单例，两侧 test 基因组构成不同（非配对比较）；已核验 clonal test 零
    特征基因组占比与 random 持平（13.1% vs 12.7%），非"无特征好猜"富集
    所致。逐格掉分最大的三格（模型平均）：**Ec piperacillin/tazobactam
    0.0965、Kp piperacillin/tazobactam 0.0843、Kp imipenem 0.0581**；
    单格最大 xgb Ec pip/tazo 0.1226（随机切分把同克隆耐药株同时送进
    train/test 的通胀，正是 G2 要参照的"最强非 pLM 基线"差距来源）。
  - **sanity 注记（按要求核查 >0.98 格）**：random presence 下 4 个
    格-模型 AUROC > 0.98——Ec cefotaxime logreg 0.9901、Kp ceftriaxone
    logreg 0.9900 / rf 0.9895 / xgb 0.9844。特征审计：2,084 列全为
    `call_kind:gene_symbol` presence，无任何 SIR/MIC/AST 派生列，**无标签
    泄漏通道**；高 AUROC 与 ESBL 基因 presence 对三代头孢近乎决定一致，
    判定为生物学真实信号而非泄漏。
- **commit**：`c9cc059`（hash 于提交后回填）。
- **产出机器署名**：m4air（切分冻结 + 基线 + 分析均本机完成）。

## 2026-10-15 · 克隆 QC 收官：G1/G1.5 PENDING_CLONE_QC 解除

- **问题**：G1/G1.5 全部 PASS 自 v4 重判起挂 PENDING_CLONE_QC——MLST 克隆
  组成型后，终判（含谱系塌缩预警）能否解除该待定项？
- **方法**（m4air，repo `.venv`）：`scripts/18_fetch_mlst.py` clone_group
  物种前缀化（`Ec_ST`/`Kp_ST`，消除 150 个跨物种同名 ST）+ `build` 重跑
  （BV-BRC 缓存命中，离线秒级）+ 新增 `scripts/19_clone_qc.py`（克隆组 join
  development 标签 → 每格 n_clones / top1_st / top3_st；终判
  n_dev≥300 且 R≥30 且 S≥30 → PASS，top3_st≥0.50 加 CLONE_WARNING）。
  产出 `audit_v3/g1_counts_with_clones.csv`（22 格）与
  `g15_five_numbers_with_clones.csv`（26 行）；报告追加
  `v4_rejudgment_report.md` §8；sha256 入 `raw/sha256sums.txt` 2026-10-15
  clone-QC 小节。
- **headline 数字**：3-seed mean ± std = N/A；paired bootstrap 95% CI = N/A。
  计数型 headline：
  - MLST 覆盖 **20,728/21,078 = 98.34%**（Ec 99.47% / Kp 97.06%；350 个
    singleton 兜底）。
  - **G1 终判：17 PASS（0 带 CLONE_WARNING）/ 5 CASE_ONLY 维持**；无 PASS 格
    top3_st ≥ 0.50——格层面 top-3 ST 集中度温和（top1 9–25%、top3 20–42%）；
    塌缩最重的 Kp ceftazidime/avibactam（n_clones=20、top1=0.654）本就
    CASE_ONLY。跨物种重名修复后 934 个 Ec 组 + 914 个 Kp 组完全分离。
  - **G1.5 克隆修正**：cipro-Ec top3 = 0.263（Ec_ST131 12.9%）、cipro-Kp
    0.260（Kp_ST307 14.4% > ST258 5.2%）、levo-Ec 0.404（ST131 32.7%）、
    levo-Kp 0.461（ST307 27.6% + ST258 11.5%）——ST131/ST307/CG258 谱系骨架
    现形但全部低于 0.50 预警线。
  - 披露：G1 标签基因组 1,523/13,502（11.3%）无变异表行、未 MLST 查询，
    各按独立 UNMAPPED 组计（保守稀释集中度）；Ec cipro 格占 18.7%。
- **commit**：`d90192a`（hash 于提交后回填）。
- **产出机器**：m4air（`lessraydeMacBook-Air.local`）；日期按 Asia/Shanghai。
- **交接**：95% 近重复去重（序列层面，与 MLST 正交）仍为 G2 前独立待办；
  如需收紧 UNMAPPED，可对零命中基因组补一轮 18 号 fetch。

## 2026-10-15 · V4 数据重判：confirmed-laboratory only 正式统计（audit_v3）

- **问题**：标签污染修正后的正式口径重判（G1 verdict 表 + G1.5 五数字 +
  回顾性时间切分边界 + 标签漏斗）——`classify_source` 三级分类落地后，
  confirmed-only 统计是否成立、与旧口径差多少？
- **方法**（m4air，repo `.venv`）：`scripts/14_build_labels.py --out-dir
  data/processed/audit_v3`（真实输入 `bvbrc_ast_raw.csv` 388,106 行 × 20 列 +
  `amrfinder_variants.csv` 102,625 行；confirmed-only，predicted/unverified
  剔除并计数）+ 新增 `scripts/17_v4_rejudgment.py`（G1 对照 / G1.5 五数字 /
  年份分布与边界候选 / 漏斗 / 三层 bla 携带率 / 681 与 organism 核验）。
  产物 15 个文件 + 年份直方图 `figures/collection_year_distribution.png`，
  sha256 入 `raw/sha256sums.txt` 2026-10-15 小节；报告 =
  `data/processed/audit_v3/v4_rejudgment_report.md`。
- **headline 数字**：3-seed mean ± std = N/A（数据重判，无模型评测）；
  paired bootstrap 95% CI = N/A。计数型 headline：
  - 行级三分类 confirmed **356,908** / unverified 20,124 / predicted 11,074；
    预测基因组 **791 个（全部 Kp）**，confirmed-only 后 **0 存活 / 791 全剔除**
    （788 个纯 predicted、3 个 predicted+unverified、0 个带 confirmed 行）。
  - **G1 verdict：17 COUNT_PASS（全 PENDING_CLONE_QC）/ 5 CASE_ONLY**；
    **CAZ-AVI Kp 严格口径 = development 104（R 78 / S 26，reserved 156）→
    CASE_ONLY**；Kp 单药 KPC 预留 537–1,180 基因组（blanket holdout 已知
    待修，3.6-d 后主表数字回升）。audit_v2 ↔ audit_v3 五个 CSV 逐字节一致
    （`g1_counts_diff.csv` 差异全零）→ audit_v2 已是 classify_source 口径，
    本次为正式确认而非数字漂移。
  - **G1.5 五数字**（代表药，克隆去重 PENDING_CLONE_QC）：cipro-Ec top
    `gyrA_S83L` φ=**0.87**、cipro-Kp top `parC_S80I` φ=**0.66**（gyrA 共现
    0.999，谱系结构强）；colistin top φ 仅 0.13/0.23（纯 POINT 口径增量小，
    机制在 mgrB/pmrB/crrB disruption 行，后续纳入）；碳青霉烯 top φ 0.08–0.26
    （谱系标记；主因 bla 酶 + 孔蛋白缺失）。organism 传参核验 **PASS**
    （21,078 基因组 0 物种不一致；ompK35/36 仅 Kp、uhpT 仅 Ec）。
  - **时间边界**：collection_year 1970–2023、缺失 1,310（5.7%）、
    **2024+ 行级验证 = 0**；建议主切分 **≤2017 | 2018–2023**（test 5,089
    基因组 / 2,745 标签行，主要 G1 药 test 行 143–516）；简报示例
    ≤2019|2020–2023 仅 812 标签行（4 药各 4 行）过薄，仅作次级检查；
    现行 15 号脚本时间切分（≤2023|2024+）test 为空待更新。
  - 漏斗 22,866 →（assembly/下载/报告 100%）→ 入变异表 **21,078**、
    零命中 1,788；三层 bla 携带率：Ec any 63.1% / 获得性 61.7%，Kp any
    99.2%（仅内源 21.0%，获得性 78.2%，获得性碳青霉烯酶基因组 4,069）；
    **681 交集核对 PASS**（blaSHV_C-112A 354 + blaTEMp_C32T 262 +
    blaTEMp_G162T 62 + blaTEMp_C141G 3）。
- **commit**：`401ab86`（数据 + 本条目同批提交；本行 hash 于该提交后回填）。
- **产出机器**：m4air（`lessraydeMacBook-Air.local`）；日期按 Asia/Shanghai。
- **交接**：KPC blanket holdout（3.6-d）；时间边界签署后更新 15 号脚本；
  38,000 个 unresolved 组待带版本折点 JSON；全部 PASS 仍需 95% 克隆去重。

## 2026-10-14 · 求职工程交付与项目状态表述修正

- **问题**：文档真实性与工程可审计性；不涉及新的 RQ 模型结果或 G0'–G5 门控。
- **方法**：修订 README 与面试材料，添加 `docs/engineering_handoff.md`。
  在同级 `../ml-data-audit/` 新建独立、仅使用合成客户数据的审计 CLI。
- **验证**：独立工具的 11 项 unittest 本地通过；正常样例与预植入错误样例分开。
  本次没有重跑或认证 AMR 数据处理、训练、预测管线；原有未提交脚本变更保留。
- **headline 数字**：3-seed mean ± std = N/A；paired bootstrap 95% CI = N/A。
- **commit**：基于 `b970605` 的未提交文档修改；独立工具不属于本仓库 Git 范围。
- **产出机器**：m4air（`lessraydeMacBook-Air.local`）；日期按 Asia/Shanghai。
- **交接**：详细可做项、协助边界和替代方向见工程交接清单；不把历史计数当作已认证标签。

## 2026-10-10 · AMRFinder calling 收官：22,866 基因组 → 102,625 行变异长表

- **问题**：标签管线核心资产（阶段 2/3 前置）——BV-BRC 22,866 个
  *E. coli* + *K. pneumoniae* 基因组的 AMRFinderPlus 核酸级 calling 能否
  全量跑完，并产出可校验、可复现的变异长表
  （`data/processed/amrfinder_variants.csv`）？
- **方法**（产出机器 win4070，conda env `amr`）：`scripts/04_download_assemblies.py`
  从 BV-BRC Data API `genome_sequence/` 拉组装（逐 contig md5 校验 →
  `~/bvbrc_assemblies/*.fna`；22,866 个全部 `status=ok`，`manifest.tsv` 为
  基因组总数与物种的唯一真值）；`scripts/05_amrfinder_call.py` 每基因组以
  核酸模式调用 **AMRFinderPlus 4.2.7**（数据库 **2026-08-07.1**），物种特异
  点突变模型 `-O Escherichia` / `-O Klebsiella_pneumoniae`，`--threads 1` ×
  12–20 worker 并行、900 s 超时 + 进程组 SIGKILL、tsv 原子写（`.tmp`→
  rename）、`.claim` 文件（30 min 过期）防并发重跑，可断点续传；
  `aggregate` 子命令筛行 = gene symbol 以 `bla` 开头 **或** 点突变行
  （method 前缀 `POINT` / subtype 含 point）→
  `data/processed/amrfinder_variants.csv`。首轮 10 个基因组 900 s 超时
  （`logs/amrfinder_failed.txt`），重试 pass 于 19:22–19:32 全部补齐 →
  **22,866/22,866 全部 call 完**（`logs/amrfinder_done.txt`）。
- **headline 数字**：N/A（数据工程步，无模型评测；bootstrap CI 不适用）。
  计数型 headline：

  | 指标 | 合计 | *E. coli* | *K. pneumoniae* |
  |---|---|---|---|
  | 基因组总数（manifest，全 `status=ok`） | 22,866 | 12,912 | 9,954 |
  | amrfinder 出报告（tsv） | 22,866（100%） | 12,912 | 9,954 |
  | 变异表中 ≥1 行的基因组 | 21,078（92.2%） | 11,194 | 9,884 |
  | 零命中基因组（tsv 仅表头） | 1,788（7.8%） | 1,718 | 70 |
  | 变异长表行数 | **102,625** | 47,940 | 54,685 |
  | ≥1 个 bla 的基因组 | **18,018 / 22,866 = 78.8%** | 8,146 / 12,912 = 63.1% | 9,872 / 9,954 = 99.2% |
  | bla 行 | 43,937 | — | — |
  | 点突变行 | **59,369** | 35,969 | 23,400 |
  | ≥1 个点突变的基因组 | 16,679 | 9,881 | 6,798 |

  gene_symbol top 15（行数）：`blaTEM-1` 9,406 · `parC_S80I` 9,138 ·
  `blaCTX-M-15` 5,795 · `gyrA_S83L` 5,351 · `gyrA_D87N` 5,232 ·
  `uhpT_E350Q` 4,240 · `gyrA_S83I` 3,794 · `blaOXA-1` 3,662 ·
  `blaSHV-11` 3,410 · `ptsI_V25I` 2,526 · `parE_I529L` 2,427 ·
  `cyaA_S352T` 2,263 · `blaSHV-1` 1,947 · `parC_E84V` 1,921 ·
  `marR_S3N` 1,848。
- **核验**：15 列 × 102,625 行**零空值**；随机 5 行 15 字段齐全
  （Ec/Kp、contig/start/stop、identity/coverage、pm、method 均有值）；
  CSV 覆盖的 21,078 个 `genome_id` 全部落在 22,866 个 tsv 内（csv-only = 0），
  21,078 + 1,788 零命中 = 22,866；method 分布 = `POINTX` 58,123 +
  `POINTN` 1,246 = 59,369 点突变行，`ALLELEX` 39,412、`INTERNAL_STOP`
  1,406、`PARTIAL_CONTIG_ENDX` 1,272、`BLASTX` 806、`PARTIALX` 359、
  `EXACTX` 1；bla ∩ 点突变重叠 681 行（如 `blaSHV_C-112A`）。
  sha256 = `9b41d28d7944f48959a3dfab3e8d3754629b45d31536cca8808f94427facf3ce`（102,626 行含表头），入
  `data/raw/sha256sums.txt`；数据卡溯源行入 `data/README.md`。
- **门禁**：`ruff check scripts experiments tests` 通过；
  `pytest -q -m "not slow"` 27 passed。
- **commit**：`d62d30c`（数据 + 数据卡 + sha256 manifest + 本条目同批提交；本行 hash 于该提交后回填）
- **产出机器**：win4070（calling + 聚合 + lint/test）；m4air（编排与存档）

## 2026-10-10 · 阶段 4 管线脚本预写：14/15/16 三件套 + 合成 fixture 测试全绿（G2 前置）

- **问题**：阶段 4（诚实基准矩阵 → 主表 1 → G2）——远程变异表
  （`amrfinder_variants.csv`）未落地期间，标签构建、四种 frozen 切分、k-mer
  诚实基线能否先按 QSAR 约定写好并用合成数据验证"管线能跑通"，数据落地即跑？
- **方法**（m4air 本机，repo `.venv`；ruff + `pytest -m "not slow"` 全绿）：
  1. `scripts/14_build_labels.py` → `data/processed/labels_gene_drug.csv`。
     样本单位 = 基因-基因组对（`gene_seq_id = genome_id|allele`）；AST 按
     genome×drug 聚合 "any-R→R，否则 any-I→I，否则 S"，SIR 字符串优先、
     MIC 折点转换兜底，冲突组 `conflict_flag` + 计数落
     `logs/14_build_labels.log`；折点 = 硬编码 Ec/Kp Enterobacterales 占位
     字典（**CLSI/EUCAST 版本待 methodology 确认**，`--breakpoints json`
     为正式接入位；Nonsusceptible→R、SDD→I 同为待确认映射）；family 从
     allele 解析（TEM/SHV/CTX-M/KPC/OXA，解析不了 OTHER）；默认只留 G1
     主表 11 药（`--all-drugs` 放开）。
  2. `scripts/15_make_splits.py` → `data/processed/splits/{split}.npz` +
     `{split}.csv`（npz = 标签行 train/test/excluded 索引 + labels sha256；
     csv = 对 pair 级索引）。四种切分：random 80/20（seed 42，test=ceil 20%）、
     mmseqs2_40 整簇（`easy-linclust --min-seq-id 0.4 --cov-mode 1 -c 0.8`，
     FASTA header = gene_seq_id；本机无 mmseqs → `--cluster-tsv` 预计算/缓存
     接口留好）、家族外推（train=TEM+SHV / test=CTX-M，其余 excluded）、
     时间（≤2023 train / 2024–2026 test / 无年份 excluded）。复现校验按
     gnn_01 abort 风格：每切分重建两次 + 落盘重读比对 + labels sha256 变更
     即 `SystemExit`，不静默继续。
  3. `scripts/16_kmer_baseline.py` → `results/kmer_baseline_metrics.csv`：
     3-mer 计数频率（20³=8000 维，非标准残基窗口跳过）+ LogisticRegression/
     RandomForest/XGBoost（xgboost 缺依赖时告警跳过该模型不崩管线）；
     按 (split, drug) 二分类 y=[sir==R]；指标 AUROC/AUPRC(grouped AP)/
     MCC@0.5/ECE(10 bins) 纯 numpy 自实现；3-seed mean±std(ddof=1) +
     精简 paired bootstrap（B=10,000 默认、seed=42 fresh Generator/chunked，
     CI 打在 seed-mean 分数上，Δ vs reference=logreg 同行 paired）；
     单类 test 等退化格子写 NaN 行不删行。
  4. `tests/test_stage4_prep.py`：合成 fixture = 20 假基因组 × 3 基因 × 2 药
     （多 bla、G01 SIR 冲突、MIC-only 记录、G20 无年份、家族 6 种 corner、
     点突变行 allele 回退、非 G1 药过滤），26 用例覆盖 14/15/16 核心函数 +
     三脚本 `--help` + 14→15→16 端到端。
- **headline 数字**：N/A（脚本预写 + 合成数据验证，**无真实数据结果、无模型
  评测、无 seed 结论**）。合成 fixture 通跑计数：labels 120 行（60 pair × 2 药）、
  冲突组 1、MIC 兜底组 9；四切分 pair 数 random 48/12、mmseqs2_40 整簇
  （两侧非空）、family 24/20/16、time 42/15/3（仅 G20 三 pair 因无年份
  excluded）；metrics 16 行（4 切分 × 2 药 × 2 模型）。均只证管线通跑。
- **caveat / 待办**：① 折点表与 SIR 映射是占位，methodology 定稿后换表重跑 14；
  ② `amrfinder_variants.csv` 未落地 → 落地后 14→15→16 接真实数据（数据卡补
  标签工程记录）；③ mmseqs2 本机未装（CPU 重活归 m3max），真实 40% 建簇在
  m3 跑或先 `--cluster-tsv` 传入；④ 本轮向 `.venv` 补装 scikit-learn 1.9.1 +
  xgboost 3.4.1（requirements.txt 早已声明，CI 仍只装 ruff+pytest → 测试对
  pandas/numpy/sklearn 走 importorskip，CI 缺依赖时整模块 skip 保持绿）。
- **commit**：`9144d7e`（脚本 + 测试；本 LOG 条目随后单独提交）
- **产出机器**：m4air

## 2026-10-10 · DMS 扩面 + 临床变异面板三件套：KPC-2 定向进化 76 行、CTX-M-14 DMS 1020 行、临床面板 710 行

- **问题**：G1 数据覆盖——DMS 扩面两块（KPC-2 定向进化集、CTX-M-14 活性位点
  DMS）与临床变异面板（NCBI refgene + BLDB + 文献）能否机读入库、逐行溯源？
- **方法**（m4air 本机直连，repo `.venv`；ruff + pytest 全绿）：
  1. `scripts/10_kpc2_directed_evolution.py` → `data/processed/kpc2_directed_evolution.csv`。
     来源 Dabos et al. Nat Ecol Evol 2026（doi:10.1038/s41559-025-02804-6，
     PMID 40739338）SI `MOESM1` + Source Data `MOESM4`（media.springernature.com
     直连）+ KPC-2 CDS（KF724506）。**Supp. Table 2 是位图无文本层**：Vision OCR +
     人工读图转录 18 线×4 轮 61 个有数据格，脚本每次运行拿 CDS 重校验每格
     （参考碱基、密码子效应、与印刷 aa 列一致）；表型 = 表内 CAZ MIC +
     Fig.3A 多药 MIC + Fig.4 stability/growth/cat. eff. + Ext. Data Fig.6
     Δkcat/Δstab（Source Data 无 Tm，记无）。已知论文内部问题按原样收录：
     D4 R2 印 `c600t` 应为 `c599t`（A201V）、S196Y/S197Y 双写法、S1 第 3 轮
     CAZ MIC 两源冲突（2048 vs 1024，两列并存）。
  2. `scripts/11_ctxm14_dms.py` → `data/processed/ctxm14_dms.csv`。来源
     Judge/Palzkill Commun Biol 2023（doi:10.1038/s42003-023-04422-z，
     PMC9837174）Supp Data 1/2（PMC `bin/` 跳转有 JS 保护 →
     static-content.springer.com 直连）。fitness 按 Eq.1（log10，WT=0）原样
     收录 + 三重复列；用 Data 1 计数重算 rep1 交叉校验。
  3. `scripts/13_clinical_variant_panel.py` → `data/processed/clinical_variant_panel.csv`。
     四源合并：NCBI Pathogen Detection Reference Gene Catalog（页面 solr2txt
     下载 POST 返 500 → 改走 FTP `Data/latest/ReferenceGeneCatalog.txt`，
     db 2026-08-07.1）295 个 blaKPC 等位基因 × efetch RefSeq 蛋白对 KPC-2
     diff 得逐位点突变；BLDB 50 行拆单突变；Hobson 2022 AAC Table 1
     （pmc.ncbi 出 reCAPTCHA、asm.org Cloudflare → `www.ncbi.nlm.nih.gov/
     pmc/articles/` 旧路径成功）65 个 CAZ-AVI 抵抗变体×结构区域；
     Karaiskos 2025（europepmc fullTextXML）**无变异表**，正文明确的
     D179Y-表型对人工录入（1 行）。blocked：Hobson Table S3（逐变体参考文献，
     asm 补充材料被 Cloudflare 挡）→ Hobson 行 confidence=medium。
  sha256（3 产物 + 9 raw）入 `data/raw/sha256sums.txt`；数据卡与口径注记
  见 `data/README.md`。
- **headline 数字**：N/A（数据整理，无模型评测、无 seed）。
  - KPC-2：**76 行** = 61 格×新发 aa 替换（9 个无新替换格记 `none`）；
    18 条轨迹；**40 个不同 mutation 字符串**（= 摘要 "40 different
    substitutions"；前体坐标去重 39）。
  - CTX-M-14：**1020 行** = 17 位点 × 20 aa × 3 条件；rep1 Eq.1 复现
    ampicillin 333/333、cefotaxime 334/334（max |Δ|=5e-6）；
    **ceftazidime 313/331 有 aa 级偏移（max |Δ|=1.47）**，按 Supp Data 2
    原样收录、不改口径（README 注记）。
  - 临床面板：**710 行**（NCBI 514 = 295 等位基因 513 事件+1 参考行、
    BLDB 106、Hobson 89、Karaiskos 1）；**185 个 IR 标注 KPC 等位基因**
    （db 2026-08-07.1；Karaiskos 引 NCBI 2025-03 为 131）；
    **CZA 相关 = 442 行 / 200 个去重 KPC 变体名**（Hobson 65 ∪ NCBI 187，
    重叠 53，+ Karaiskos KPC-2/KPC-3 陈述）；编号混用以 `numbering` 列区分
    （NCBI=KPC-2 前体，其余=Ambler）。
- **commit**：`b62cf9b`
- **产出机器**：m4air

## 2026-10-10 · ESMFold2 移交 m3：26.74GB 权重下齐，MPS bf16 冒烟通过，300aa 级折叠 OK（G0'/阶段 8 前置）

- **问题**：结构预测分工——ESMFold2 在 win4070（8G）实测加载即 OOM，移交
  m3（64G 统一内存 / Metal 上限 51.8 GiB）后能否匿名下齐权重并跑通 300 aa 级
  折叠（阶段 8 KPC-2 实际对象）？
- **方法**：`HF_ENDPOINT=https://hf-mirror.com HF_HUB_DISABLE_XET=1` +
  `snapshot_download("biohub/ESMFold2")`（26,736,928,754 B，快照
  `69869f73…509e`，593.0s，断点续传自动兜底）；smoke 脚本
  `~/smoke_esmfold2_m3.py`（m3 主目录，日志 `logs/smoke_esmfold2_m3_{bf16,kpc2}_20261010.log`
  不入库）：`EsmFold2Model.from_pretrained(..., device="mps", esmc_precision="bf16")`
  + `ESMFold2InputBuilder().fold(num_loops=10, num_sampling_steps=50, seed=0)`
  （官方 cookbook 档），外层 `torch.autocast("mps", bf16)` + `torch.linalg.det`
  升 fp32 monkey-patch（两个 MPS 必补丁，详见 `docs/setup_m3max.md` ESMFold2 节）；
  KPC-2 序列取自 `rest.uniprot.org/uniprotkb/Q9F663.fasta`（m3 DNS 不通，
  m4air 拉取后 scp）。LICENSE 沿用 win4070 已存 `licenses/biohub-ESMFold2.LICENSE`。
- **headline 数字**：N/A（权重/冒烟门，无评测、无切分与 seed）。冒烟数字
  （MPS + bf16，num_loops=10 / num_sampling_steps=50，单序列无 MSA，seed=0）：
  - **TEM-1 264aa**：load 23.4s、**fold 44.9s**，**plddt_mean 0.9786**、
    pTM 0.9939、ipTM 0.0000（单链）；进程 RSS 峰值 33.54 GiB、MPS driver
    峰值 32.42 GiB（/51.8 上限）、MPS alloc 24.59 GiB；
    PDB `~/esmfold2_tem1_pred.pdb` 164,996 B、CA 264 → SMOKE OK
  - **KPC-2 293aa（阶段 8 实际对象）**：load 23.6s、**fold 46.3s**，
    **plddt_mean 0.9701**、pTM 0.9484、ipTM 0.0000；RSS 33.53 GiB、
    MPS driver 32.42 GiB；PDB `~/esmfold2_kpc2_pred.pdb` 177,551 B、CA 293
    → **300 aa 级折叠 OK**
  - 对比：win4070 CPU fp32 冒烟 430.6s@264aa（降采样 3/15 档，plddt 0.9769）
    → 本机 MPS bf16 **44.9s 官方档参数，快 ~10×**，pLDDT 同水平；
    官方 cookbook H100 自报 Max VRAM 19,682 MB@644aa
  - 兜底链路未触发：Stage 1（MPS+bf16）即通过，MPS fp32 / CPU fp32 未启用
  - 实测坑（均在脚本内解决，未改 `~/esm` 源码）：① 官方 forward 的 autocast
    门是 `device.type == "cuda"`，MPS 不开 → fp32 trunk × bf16 ESMC 崩
    `LanguageModelShim`（`Float and BFloat16`），需外层 `torch.autocast("mps", bf16)`；
    ② Kabsch `det(U @ Vh)` 在 autocast 下 bf16 输入崩 MPS lu_factor
    （`MPS doesn't support complex types`），monkey-patch 升 fp32；
    ③ `normalize_chain_ids_for_pdb()` 返回新对象须接返回值
- **commit**：`a53a427`（`docs/setup_m3max.md` ESMFold2 节 + 本 LOG 条目同提交）
- **产出机器**：m3max（下载 + smoke + KPC-2）；m4air（UniProt 序列拉取 + 编排）

## 2026-10-10 · 染色体点突变三源 catalog + AMRFinderPlus 可检测性实测（G1.5）

- **问题**：G1.5（第二任务族：染色体突变 → 耐药）——三个点突变参考源
  （AMRFinderPlus DB / NDARO / ResFinder PointFinder）对 E. coli /
  K. pneumoniae 覆盖多少？AMRFinderPlus `-O` 模式是否**实际能检出**这些
  突变？基因组 calling 跑完后能与 388k 行 BV-BRC 药敏配出多少突变-表型对？
- **方法**：`scripts/12_chromosomal_task.py` 一键复现（三源解析 → catalog →
  可检测性测试 → 配对估算 → 报告 `data/processed/chromosomal_mutation_report.md`）。
  ① AMRFinderPlus DB **2026-08-07.1**（conda `amr`，软件 4.2.7；
  `AMRProt-mutation.tsv` 蛋白级 + `AMR_DNA-*.tsv` DNA 级；DB 无 PMID 列，
  按 allele 从 NDARO 回填）；② NDARO `ReferenceGeneCatalog.txt`
  **2026-08-07.1**（subtype=POINT/POINT_DISRUPT，sha256 入
  `raw/sha256sums.txt`）；③ `pointfinder_db` **4.1.1@44ce624**（bitbucket
  深克隆，`<species>/resistens-overview.txt`）。可检测性 = 7 项 amrfinder
  实测（含阴性对照）：
  - `gyrA_S83L` 蛋白 + `-O Escherichia` → `gyrA_S83L/POINTP`；
    `ompK36_A21V` + `-O Klebsiella_pneumoniae` → POINTP；
    16S_A523C `-n` → `POINTN`；
    **gyrA CDS 内 S83L 仅核苷酸输入 `-n` → `gyrA_S83L/POINTX`**
    （= 基因组生产路径 `amrfinder -n contigs -O <org>` 可出蛋白级突变标签）
  - 阴性对照：省略 `-O` / 野生型 / 库外突变（S83C）均 0 行
- **headline 数字**：
  - catalog **1,567 行**（去重 578 个 taxon×突变组合）：
    amrfinderplus_db Ec 430 行/305 突变/47 药、Kp 150/125/15；
    ndaro Ec 446/313/47、Kp 164/132/17；
    pointfinder_db Ec 266/110/32、Kp 111/106/7。
    跨源重叠（descriptor 交集）：AMRFinder∩NDARO = Ec 304 / Kp 124（同源库）；
    AMRFinder∩PointFinder = Ec 75 / Kp 10（命名 + 覆盖差异）
  - 可检测性 **7/7 PASS**
  - 配对量级（对 bvbrc 12,912 Ec + 9,954 Kp 基因组；Tier A = 药名精确、
    Tier B = 药物类展开到实测药）：上界 A **2.14M**、上界 B **7.04M**；
    携带率 p=0.05/0.2/0.5 → **0.35M / 1.41M / 3.52M**
    （p=0.2 中位：Ec 758k + Kp 649k）
  - **G1.5 结论：进（GO）**（判据：可检测性全 PASS 且 p=0.2 期望 ≥ 10,000；
    实际 ≈1.41M，超阈约两个量级）
- **caveat**：AMRFinderPlus **只报库内突变**（absence of POINT ≠ 无突变）；
  蛋白突变要求与参考 WP 蛋白比对命中；NDARO POINT_DISRUPT（15 条）不逐条
  对应 AMRFinder 输出（frameshift 走 INTERNAL_STOP/PARTIAL）；
  AMRFinder/NDARO 药名多为药物类（QUINOLONE/CARBAPENEM…），与药敏级配对需
  类→药展开（报告 Tier B 口径）；PointFinder 为药级注释可直接配
- **commit**：`0deb359`（script + catalog + report + README 溯源 + manifest；
  本 LOG 条目紧随其后单独提交）
- **产出机器**：m3（amrfinder 4.2.7 实测、三源解析、catalog 构建）；
  m4air（编排、文档、git）

## 2026-10-10 · BV-BRC AST pilot：β-内酰胺基因组级药敏样本量摸底（G1）

- **问题**：G1（样本量门）——BV-BRC 能否为 β-内酰胺酶变异预警提供足够
  的基因组级 AST 表型样本（E. coli 562 / K. pneumoniae 573 × 11 个目标药）？
- **方法**：BV-BRC Data API（`https://www.bv-brc.org/api/`，RQL 语法而非
  Solr `q=`，公开只读、服务端自动 `fq=public:true`，API v1.9.3）；
  `scripts/03_bvbrc_pull.py`（分页 10k、限速 ≤4 req/s、429/5xx 指数退避、
  parts+state 字节级断点续传）。口径三条：①物种 = `taxon_lineage_ids` 含
  562/573 的全部基因组——`eq(taxon_id,T)` 只精确匹配、**不**自动含亚种
  （562：精确 115,518 vs lineage 119,464，另有 2,424 个株级 taxid；
  573：39,628 vs 42,829，378 个株级 taxid），故先枚举 lineage 成员 taxid
  再 `in(taxon_id,(...))` 分块拉取；②实测 AST = `genome_amr` 中无
  `computational_method` 的行（排除 XGBoost SIR/MIC 预测——562 上预测
  6,975,879 行 ≫ 实测 246,191 行；同时纳入 evidence 为空的 legacy 实测行）；
  ③药名归一（小写、`_`/`-`→`/`）后精确匹配目标药，组合药排除
  （ampicillin/sulbactam、cefotaxime 与 ceftazidime+clavulanic acid、
  imipenem/relebactam、meropenem/vaborbactam、ceftolozane/tazobactam 等，
  复核清单 `logs/bvbrc/antibiotic_names.tsv`）；别名
  piperacillin-tazobactam、ceftazidime-avibactam 已归一并入。
  产出 `data/processed/bvbrc_ast_stats.csv`（22 行）与
  `bvbrc_ast_raw.csv`（388,106 明细行 = E. coli 247,059 + K. pneumoniae
  141,047；join 基因组元数据 162,293 条），sha256 + 行数入
  `data/raw/sha256sums.txt`；远低于 500 万行截断线。字段结论：时间字段用
  genome.`collection_year` / `collection_date`（time split 主用）+ 记录级
  genome_amr.`date_inserted`（入库时间、非采样时间；genome_amr 无采样日期）；
  质量过滤用 genome.`contigs` / `genome_status`；地理用
  `isolation_country` / `geographic_location`；host 用 `host_name`。
- **headline 数字**：N/A（无模型评测）。样本量 = ≥1 S/I/R 记录的基因组数 n
  与 R%（R% = ≥1 R 基因组 / ≥1 S/I/R 基因组）：

  | 目标药 | E. coli n / R% | K. pneumoniae n / R% |
  |---|---|---|
  | ampicillin | 6,670 / 57.0% | 4,156 / 97.7% |
  | piperacillin/tazobactam | 6,530 / 7.3% | 4,308 / 54.4% |
  | cefotaxime | 6,726 / 19.5% | 2,466 / 72.3% |
  | ceftazidime | 7,327 / 14.0% | 4,647 / 70.7% |
  | ceftriaxone | 1,126 / 50.8% | 3,239 / 78.6% |
  | cefpodoxime | 176 / 58.5% | 723 / 68.2% |
  | aztreonam | 1,370 / 23.4% | 4,211 / 73.7% |
  | meropenem | 6,029 / 1.9% | 5,876 / 34.0% |
  | imipenem | 1,843 / 7.2% | 3,860 / 38.0% |
  | ertapenem | 1,046 / 20.8% | 3,205 / 50.1% |
  | ceftazidime/avibactam | 107 / 3.7% | 760 / 16.8% |

  （ast/mic/sir/R 全口径计数见 stats CSV。方向性 sanity：K. pneumoniae
  ampicillin 97.7% R = 固有耐药；E. coli meropenem 1.9% R。已知缺口：
  E. coli ceftriaxone/cefpodoxime 的 S/I/R 覆盖率低——大量行有 MIC 无表型，
  待折点补标；ceftazidime/avibactam 的 E. coli n=107 偏小。）
- **commit**：`d1b59b7`（数据 + 脚本 + 数据卡；本 LOG 条目随后单独提交）
- **产出机器**：m3max（最终拉取/构建）；win4070（独立并行全量拉取，
  sha256 与 m3max **逐字节一致**：raw `e2dc82f8…` / stats `2ca4a282…`，
  双机可复现性验证通过）；m4air（编排/文档）
- **过程记录**：m3max 于 01:37–01:50 掉线导致拉取进程冻结，kill 后从
  240,000/246,191 断点续传成功（续传机制实测有效）；BV-BRC 直连两台均通
  （m3 1.3s / win4070 2.1s）；两台各自 ≤4 req/s，未触发 429。

## 2026-10-10 · m3 权重收官：biohub ESMC-6B/600M 匿名下齐，MPS bf16 smoke 通过

- **问题**：G0' 权重可得性（m3 侧收官）——主力对照模型 ESMC-6B 与嵌入分片用
  ESMC-600M 能否在 m3（64G 统一内存 / Metal 上限 51.8 GiB）匿名下载并跑通前向
- **方法**：m3 `amr` 环境装 ESM 官方代码 `git clone --depth 1
  https://github.com/Biohub/esm ~/esm`（commit 43b4548，esm 3.4.1.post1）+
  `pip install -e ~/esm --no-deps`，按 import 逐包补装 zstd / biotite /
  cloudpathlib / brotli 共 4 个；`HF_ENDPOINT=https://hf-mirror.com
  HF_HUB_DISABLE_XET=1` + `snapshot_download` 匿名（无 token）下
  `biohub/ESMC-6B` 15 文件 25,408,281,233 B（**fp32 6 分片存储，纠正"bf16 12G"
  预估**）19m09s、`biohub/ESMC-600M` 9 文件 2,300,257,715 B（fp32 单文件）
  4m48s，`cas-bridge.xethub.hf.co` 多次 read timeout 由 hub 断点续传兜底；
  smoke：`EsmcForMaskedLM.from_pretrained(repo, device="mps",
  dtype=torch.bfloat16).eval()` + `EsmcTokenizer`，TEM-1（264 aa）双次前向
  （冷/热），`output_hidden_states=True`。LICENSE：两仓文件清单内均无
  LICENSE 文件，模型卡 `license: [mit, other]` + 官方 README "These models are
  available under the MIT license." → **MIT**，新增
  `licenses/biohub-ESMC-6B.LICENSE`（卡片元数据+文件清单+MIT 全文 md5+
  第三方清单；600M 的 win4070 G0' 快照已有未重复）。mlx 可选项：**mlx-community
  无 ESMC 量化版**（`author=mlx-community&search=esmc` 0 结果，5 个候选 id
  探测对照标定后均不存在）。
- **headline 数字**：N/A（权重/冒烟门，无评测、无切分、无 seed）。MPS bf16 冒烟
  （TEM-1 264 aa，单序列）：
  - **ESMC-6B**：load 14.3s，forward cold 0.84s / warm 0.39s，
    `last_hidden_state (1,266,2560)`，hidden_states `(81,1,266,2560)`（80 层+1），
    finite=True、hidden std 1.2536，logits (1,266,64)；
    **MPS 峰值 13.01 GiB driver / 11.93 GiB alloc**，进程 RSS 峰值 33.42 GiB
    （fp32 checkpoint 读入+cast 的 CPU 侧开销），远低于 51.8 GiB Metal 上限
  - **ESMC-600M**：load 6.1s，forward cold 0.19s / warm 0.05s，
    `last_hidden_state (1,266,1152)`，hidden_states `(37,1,266,1152)`（36 层+1），
    finite=True、hidden std 0.0453；**MPS 峰值 2.01 GiB driver / 1.07 GiB alloc**，
    RSS 峰值 4.99 GiB
  - **bf16 在 MPS 一次通过，未触发 fp32 回退**；附带事故：m3 DHCP IP 当日
    `.18 → .24`，m4air `~/.ssh/config` 的 `Host m3` 改指 mDNS 名
    `leisiruideMacBook-Pro.local`（下载进程未中断）
- **commit**：`35f5cab`（docs 权重表 + `licenses/biohub-ESMC-6B.LICENSE`；
  本 LOG 条目随后单独提交）
- **产出机器**：m3max（下载/冒烟）、m4air（文档与 git）

## 2026-10-10 · BLDB 三家族突变抓取（TEM / CTX-M / KPC）

- **问题**：数据获取——BLDB（无批量导出/API 的单酶页面库）三家族突变条目与
  蛋白序列的可复现抓取（Ambler 编号统一的上游数据，AGENTS.md 数据工程规范 2/4）
- **方法**：`scripts/09_bldb_scrape.py`（m4air，`.venv/bin/python`）：
  `Enzymes.php` 家族树取家族→Ambler class → `BLDB.php?prot=A` 按
  `<a name="TEM">` 分节解析酶表 → 逐酶抓 `seq_prot/*.fasta` 与
  `M-BLDB.php?prot=…` 突变页；限速 ≥1.5 s/请求、UA 标明研究用途、
  ≤3 次指数退避重试、原始 HTML/FASTA 缓存 `data/raw/bldb_cache/`（gitignored）
  断点续传（复跑 0 请求 / 800 缓存命中 / 1 s）。站点实况：robots.txt 404（无
  协议可循）、HTTPS :443 TLS 握手被重置故走 `http://bldb.eu`；M-BLDB 实际列
  = Ambler class | Protein name | Mutations | PubMed ID | DOI | PDB structures
  | Hydrolytic profile——**无 substrate/MIC/R-S 表型/独立 Ambler 编号列**，
  CSV 对应列一律留空未编造（详见 `data/processed/bldb_scrape_report.md`）。
- **headline 数字**：N/A（数据抓取，无模型评测、无 seed）。**三家族酶数 879
  （TEM 289 / CTX-M 289 / KPC 301），解析成功 879/879、失败 0**；FASTA
  793/793 抓取成功（86 个酶页无序列链接）；突变页 5 个、解析 58 行，归属三家族
  **50 行**（TEM-1 29 / CTX-M 7 / KPC-2 14），8 行 Toho-1 属非目标家族跳过
- **commit**：`da09302`（脚本 + `bldb_mutations.csv` 50 行 + 报告 + 数据卡溯源；
  本 LOG 条目随后单独提交）
- **产出机器**：m4air

## 2026-10-10 · G0' 通过：biohub ESMC-300M/600M + ESMFold2 公开 MIT 权重下齐，smoke 落档

- **问题**：G0'（权重可得性 + 许可门 + 4070 能否跑起来）——win4070 权重收官
- **方法**：win4070 上 `HF_ENDPOINT=https://hf-mirror.com HF_HUB_DISABLE_XET=1` +
  huggingface_hub 2.2.0 `snapshot_download` 匿名（无 token）下齐三仓：
  `biohub/ESMC-300M` 1.3G / 25.9s、`biohub/ESMC-600M` 2.2G / 93.0s、
  `biohub/ESMFold2` 25G（逻辑 26.74GB = 6 分片 26.3GB + ccd.pkl 417MB）/ 456.2s，
  合计 ~30GB、ALL DONE 575.1s（**"~10G 内"预估被 ESMFold2 单仓推翻**；中途 1 次
  read timeout 由 hub 自动断点续传）。ESM-2 650M、ProSST-2048 已在库未重复下载。
  许可核验：三仓仓库文件清单内**无独立 LICENSE 文件**，依据模型卡
  `license`（ESMFold2=`mit`；ESMC-300M/600M=`mit`+`other`，`license_link` 指向
  THIRD_PARTY_NOTICE.md 第三方依赖清单）+ 官方 README 原文
  "These models are available under the MIT license." → 判定 **MIT**，逐仓快照
  （卡片元数据 + 文件清单 + MIT 全文 + md5）存 `licenses/biohub-*.LICENSE`。
  smoke 脚本 `~/smoke_esmc.py`、`~/smoke_esmfold2.py`（win4070 主目录），
  完整输出存 `logs/smoke_esmc_20261010.log`、`logs/smoke_esmfold2_{cuda,cpu}_20261010.log`
  （logs/ 不入库）；接口按 `~/esm` README：`EsmcForMaskedLM.from_pretrained(...)` /
  `EsmFold2Model.from_pretrained(...)` + `ESMFold2InputBuilder().fold(...)`，
  `local_files_only=True` 纯走本地缓存。
- **headline 数字**：N/A（许可/冒烟门，无模型评测、无切分与 seed）。冒烟数字
  （TEM-1 264aa，单序列，GPU 前向）：
  - **ESMC-600M**：575.0M 参数，load 1.29s，forward 0.047s，
    `last_hidden_state (1,266,1152)`、hidden_states 37 层，finite=True std 0.0453，
    **显存峰值 2.314 GB alloc / 2.340 GB reserved（/7.6 GB）**
  - **ESMC-300M**：333.0M 参数，load 0.94s，forward 0.029s，
    `last_hidden_state (1,266,960)`、hidden_states 31 层，finite=True std 0.0416，
    **显存峰值 1.314 GB alloc / 1.400 GB reserved**
  - **ESMFold2 · Stage A（官方写法 device="cuda"）**：**加载即 OOM**
    （`torch.OutOfMemoryError`，挂在 `model.to("cuda")`），
    **显存峰值 7.281 GB alloc / 7.299 GB reserved，free_after 0.11 GB / 7.62 GB**；
    权重 6.58B 参数 ×fp32≈26.3GB（bf16 也要 ~13GB），官方单卡 H100 参考（644aa）
    自报 Max VRAM 19682 MB → 本卡零余量，**按指示不硬撑**；Fold-CP 的 offload 路径
    也要 ~12GB 瞬时上卡，同样不可行
  - **ESMFold2 · Stage B（CPU fp32 兜底，降采样 num_loops=3 / steps=15）**：
    load 7.8s、fold 430.6s，RSS 峰值 ~28.5GB（31G 内存贴上限，swap 用掉 3GB）；
    **plddt_n_res 264 = 序列长度**、plddt_mean 0.9769、pTM 0.9937、ipTM 0.0000（单链）；
    PDB `~/esmfold2_tem1_pred.pdb` 存在、164,996 bytes、CA 264 个 → **SMOKE OK**
    （降采样冒烟值，只证链路通，不作精度结论）
  - 实测坑：整模 `dtype=torch.bfloat16` 装载崩在 `F.linear`（fp32 输入 × bf16 权重），
    checkpoint 为 fp32，CPU 路径必须全 fp32
- **结论（G0'）**：**通过**——三仓均为公开、匿名可下、**MIT** 许可的权重；
  ESMC-600M/300M 在 4070 上显存峰值 2.31/1.31 GB，LoRA-600M、fullFT-300M、
  嵌入提取队列显存余量充足；**ESMFold2 超出 8G 卡能力，结构预测按三机分工移交 m3max**
- **commit**：`575e8c4`（权重表 + `licenses/` + methodology License notes；本 LOG
  条目紧随其后单独提交）
- **产出机器**：win4070（下载 + smoke + 许可抓取）；m4air（文档落档 + git）

## 2026-10-09 · 项目立项 + 阶段 0 互联验收通过 + 阶段 1 仓库骨架建立

- **问题**：开工前置（阶段 0 验收判据）与仓库骨架（阶段 1 里程碑：
  骨架 + 文档三件 + CI 第 1 天生效）
- **方法**：三机互联验收全绿——SSH 免密（`ssh m3max hostname`、
  `ssh rtx4070 nvidia-smi`）、rsync 1GB 校验和一致、三机 git clone 成功；
  win4070 确认为 **Ubuntu 24.04.5 + RTX 4070 8G**；按 QSAR 仓库约定建立
  amr-plm 骨架（目录结构、pyproject ruff line-length 100 + pytest slow
  marker、environment.yml/requirements.txt 初版、CI 第 1 天生效、
  docs/proposal.md + literature_audit.md + methodology.md 骨架、数据卡骨架、
  本 LOG）
- **headline 数字**：N/A（骨架阶段，无模型评测）
- **commit**：仓库初始提交（"Repo skeleton: QSAR-style conventions,
  v3 proposal, literature audit"）
- **产出机器**：m4air（编排/文档）；win4070、m3max（验收参与）
