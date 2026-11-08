# Liverpool公开注释外部压力测试：执行前限定（2026-11-08）

本协议写于外部预测和性能计算之前，已经查看来源说明、逐株表型及类别计数，不是未揭盲预注册。目的为回答“现有计算流程能否处理真正外部的已发布注释，以及表现如何”；**不作为已完成的独立验证/部署验证，不替代全基因组去重、同版本calling和患者独立性核查**。

固定来源：Liverpool DataCat 3008，`meta_data_tidy.txt`、`annots.zip`及PRJNA1297298。全部762个公开样本保留输入账；736有表型行，pip/tazo主药R191/S443/I31/NA71，另26无表型行。选择此来源基于主药逐株表型、注释和组装可公开获取，未依据模型效果。作者按耐药表型富集，不估计常规临床PPV或患病率。

1. 任务固定 E. coli/piperacillin-tazobactam，R=1、S=0，I/NA/无表型行不进入AUROC。只使用作者给出的EUCAST纸片法SIR，不创造MIC或改折点。`genome_name`里的ESBL+/CARB+标签不进入特征。
2. 762株均与ENA sample_alias一对一连接（761精确；K28与ENA k28经唯一性检查后仅大小写规范化，原别名留档）；与已有22,726个BioSample/其run别名做直接重叠筛查。尚有140个旧样本未映射、全基因组重叠未验收，所以本测试一律`independent_validation_passed=false`。
3. 使用作者AMRFinderPlus 3.11.14 / DB 2023-07-13.2公开注释。规范转换为原脚本14的inventory输入，保留原bla/point筛选与90%coverage规则。与旧训练使用4.2.7 / DB 2026-08-07.1的差异明确披露；不能称同版本calling结果。
4. 表征采用与旧工程相同的“命名bla等位参考序列均值”，不是逐株全长变异蛋白。M3已在固定ESMC权重快照`fcc9d36f5fff97d9bb69a36e3252de61cc78c968`下重算旧354条参考序列，记录权重与实现SHA、MPS/bfloat16、batch16、末层去CLS/EOS残基均值，无额外归一化。用本次重算缓存重池化全部旧genome，建立真实新契约；不将历史缓存事后标成已知来源。
5. 新建隔离bundle，只用原verified early_warning训练切分，固定logreg/lbfgs、seeds42/43/44和原A4.1路由/OOF规则；不改标签、切分或历史bundle。不从外部结果选模型、阈值、solver、seed。zs历史lookup作为固定开发工件保留，其路径/SHA记录；若主药任一种子需要外部不可用zs则该路拒判，不补造。
6. 外部pool与训练同一重算缓存：命名bla等位任一不能解析时该genome不给embedding向量，不对部分子集平均。原RouterBundle的缺嵌入拒判/合法presence路由照常工作；空调用、无合格特征等保留拒判。所有输入有summary记录。
7. 主比较route vs presence；补充embedding vs presence。只在对应两臂均可用、标签R/S且路由可用的共同子集做配对，另列762输入、634有标签、各臂覆盖数及拒判原因。报告每seed AUROC及3-seed mean±std；主要区间为3-seed平均分数的paired bootstrap B=10000，单位genome_id，seed42。患者/全基因组克隆分组尚无，区间只作为本次样本级描述，不当临床确认。若少于2类则不计算。两种比较均报，不做非劣效/等效性宣称、不挑显著结果。
8. 独立进行历史embedding分数敏感性检查：固定旧模型，仅替换输入重算向量，记录差异。这是诊断，不绕过生产bundle的输入哈希约束、不写回旧模型。

本轮原始source、协议、代码和生成产物SHA均留档。正式独立验证仍需全基因组与患者关系核查、同版本重calling、完整特征来源与评估模型冻结；本压力测试结果不能替代这些步骤。
