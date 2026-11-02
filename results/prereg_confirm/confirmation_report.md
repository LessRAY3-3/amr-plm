# B4-2 盲态预注册确认（2026-11-02，m4air 本地）

> 计划先行、代码哈希冻结后才跑确认；本报告与计划的偏差清单见 `deviations.md`。确认数据面 = genome half1（resample 确认，**cell-level 与 B/B2/B3 非独立**，genome-level 未在 B/B2/B3 分析过）。

## 0. fail-closed 自洽

| check | expected | actual | pass |
|---|---|---|---|
| family_ok_rows | 24 | 24 | PASS |
| family_flips | 10 | 10 | PASS |
| era_ok_rows | 7 | 7 | PASS |
| era_flips | 2 | 2 | PASS |
| shv_ok_rows | 9 | 9 | PASS |
| tem_ok_rows | 9 | 9 | PASS |
| pip_tazo_presence | 0.145 | 0.145 | PASS |
| pip_tazo_embedding | 0.959 | 0.959 | PASS |

复现闸：logreg 33/33 PASS（硬门）；全部 33/33 PASS。

## 1. 确认判据（冻结于计划）

- 主轴：`mean_n_mut`；主模型：logreg；结局：格内去均值 `rescue_contrib` OLS 斜率；
- 推断：格内分层 bootstrap B=10000 95% CI；
- **PASS** = CI_lo > 0（新颖度越高、救援贡献越大）；
- **FAIL_OPPOSITE** = CI_hi < 0；**FAIL_INCONCLUSIVE** = CI 跨零；
- 次轴（mean_seqdist / mean_oov_frac）与 rf/xgb 只作描述，不进门。

## 2. 臂级确认判定

| arm | verdict | slope | CI | n |
|---|---|---|---|---|
| family | **FAIL_OPPOSITE** | -0.0063 | [-0.0072,-0.0053] | 752 |
| family_era_matched | **FAIL_OPPOSITE** | -0.0057 | [-0.0068,-0.0047] | 618 |
| family_era_matched_shv | **FAIL_OPPOSITE** | -0.0566 | [-0.0733,-0.0403] | 988 |
| family_era_matched_tem | **PASS** | +0.1603 | [+0.1177,+0.2093] | 5120 |

## 3. 全拟合（含次轴，描述性）

| arm | model | axis | n | slope | CI | shape | verdict |
|---|---|---|---|---|---|---|---|
| family | logreg | mean_n_mut | 752 | -0.0063 | [-0.0072,-0.0053] | inconclusive | FAIL_OPPOSITE |
| family | logreg | mean_seqdist | 752 | -1.8203 | [-2.0873,-1.5529] | inconclusive | secondary_descriptive |
| family | logreg | mean_oov_frac | 785 | -0.1825 | [-0.3076,-0.0674] | inconclusive | secondary_descriptive |
| family_era_matched | logreg | mean_n_mut | 618 | -0.0057 | [-0.0068,-0.0047] | inconclusive | FAIL_OPPOSITE |
| family_era_matched | logreg | mean_seqdist | 618 | -1.6722 | [-1.9836,-1.3544] | inconclusive | secondary_descriptive |
| family_era_matched | logreg | mean_oov_frac | 644 | -0.6193 | [-0.7865,-0.4578] | inconclusive | secondary_descriptive |
| family_era_matched_shv | logreg | mean_n_mut | 988 | -0.0566 | [-0.0733,-0.0403] | inconclusive | FAIL_OPPOSITE |
| family_era_matched_shv | logreg | mean_seqdist | 958 | -15.3900 | [-20.3405,-10.6760] | inconclusive | secondary_descriptive |
| family_era_matched_shv | logreg | mean_oov_frac | 1052 | +0.1019 | [+0.0255,+0.1774] | inconclusive | secondary_descriptive |
| family_era_matched_tem | logreg | mean_n_mut | 5120 | +0.1603 | [+0.1177,+0.2093] | inconclusive | PASS |
| family_era_matched_tem | logreg | mean_seqdist | 5120 | +45.8333 | [+33.6633,+59.8473] | inconclusive | secondary_descriptive |
| family_era_matched_tem | logreg | mean_oov_frac | 5183 | -0.4227 | [-0.4458,-0.3995] | inconclusive | secondary_descriptive |

## 4. 总判定

确认半上 1/4 个臂的主判据 PASS（logreg × mean_n_mut × CI_lo>0）。

解读约束：这是 **resample 确认**（同格、半基因组），cell-level 非独立于 B/B2/B3；PASS 只支持「新颖度→救援贡献」在同格内的剂量-反应方向可复现，不外推为跨实验独立复现。

rf/xgb 本地数字 pending canonical；聚合与判定以 logreg 为准。

产物 sha256 sidecar 与 provenance 见本目录；未做 git commit。
