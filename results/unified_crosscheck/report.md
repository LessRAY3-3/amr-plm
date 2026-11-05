# Unified-scope crosscheck: C router ranking vs B family-flip portrait

Generated: 2026-11-05T02:36:49Z  
Script: `experiments/unified_crosscheck.py`  
Artifacts: `unified_cell_overlap.csv`, `rank_correlation.csv`, `provenance.json`, `overlap_stats.json`, `report.md` (each with a `.sha256` sidecar).

## 0. Scope and honesty boundaries

- Post-hoc: the composite score was built after the B portrait results were known. A positive rank correlation is a candidate signal only and requires an independent pilot before it is treated as a routing rule. C and E verdicts are unchanged; the family axis does not exist on the C side, so an exact cell hit is reported as n/a rather than imputed.
- C cell = (species, drug, model) with the family axis collapsed on an early_warning time split; B cell = (holdout_family, species, drug) on family_era_matched / amg / sul_dfr era-matched slices. Units are not directly comparable.
- C and E verdicts are untouched; this is a supplementary view only.
- The family axis has no C-side counterpart, so the exact cell hit is `n/a`.
- Bootstrap is B=2000, seed=42: a secondary analysis, **not** the 10,000-resample main-result budget required by AGENTS.md.

## 1. Drug axis and exact-cell overlap

- C drug set (18 routable cells): ampicillin, aztreonam, cefotaxime, ceftazidime, meropenem, piperacillin/tazobactam
- B drug set (>=1 gated credible flip, `b_flips_n_v2 > 0`): aztreonam, cefotaxime, ceftazidime, piperacillin/tazobactam
- Drug-axis Jaccard: **0.667**
- Replay status breakdown: UNAVAILABLE_CLASS_COUNTS: 48, OK: 15, DEFAULT_NO_OOF: 3
- Routable status breakdown: OK: 15, DEFAULT_NO_OOF: 3
- B cells (V>=2 gate, 2): 49; B portrait has 49 cells; every row satisfies n_vec_cell >= 2, so the V>=2 gate removes nothing on the B side
- Exact cell hit: `n/a_c_has_no_family_axis` — C cells are (species, drug, model) with the family axis collapsed; B cells are (holdout_family, species, drug). No family is recoverable on the C side, so no exact hit is computed and none is imputed.
- Presence transmission (n=6 drugs): rho=-0.600 [-1.000, 0.806]
- Delta transmission (n=6 drugs): rho=0.200 [-1.000, 1.000]
- Three-tier verdict: **partial**

Criteria status:

- `jaccard_ge_linked`: True
- `jaccard_le_not_linked`: False
- `presence_ci_excludes_zero`: False
- `presence_direction_ok`: True
- `delta_ci_excludes_zero`: False
- `delta_direction_ok`: True
- `abs_presence_rho_lt_weak`: False
- `abs_delta_rho_lt_weak`: False

E baseline (reference, not recomputed here): verdict `partial`, drug-axis intersection 2/4, Jaccard 0.333, presence rho -0.467 [-0.806, 0.048], delta rho 0.204 [-0.323, 0.69].

## 2. The 18 routable C cells, unfolded onto B families

| # | drug | model | knee | c_delta_route | B families | B gated | B flips | B gated flips |
|---|---|---|---|---|---|---|---|---|
| 1 | ampicillin | logreg | yes | 0.561 | 2 | 2 | 0 | 0 |
| 2 | piperacillin/tazobactam | rf | yes | 0.473 | 3 | 3 | 2 | 2 |
| 3 | piperacillin/tazobactam | xgb | yes | 0.417 | 3 | 3 | 2 | 2 |
| 4 | meropenem | rf | yes | 0.270 | 1 | 1 | 0 | 0 |
| 5 | piperacillin/tazobactam | logreg | yes | 0.259 | 3 | 3 | 2 | 2 |
| 6 | ceftazidime | rf | yes | 0.223 | 3 | 3 | 1 | 1 |
| 7 | ceftazidime | xgb | yes | 0.180 | 3 | 3 | 1 | 1 |
| 8 | meropenem | xgb | no | 0.000 | 1 | 1 | 0 | 0 |
| 9 | ampicillin | rf | no | -0.039 | 2 | 2 | 0 | 0 |
| 10 | aztreonam | xgb | no | -0.044 | 3 | 3 | 1 | 1 |
| 11 | ampicillin | xgb | no | -0.090 | 2 | 2 | 0 | 0 |
| 12 | aztreonam | rf | no | -0.162 | 3 | 3 | 1 | 1 |
| 13 | cefotaxime | rf | no | -0.194 | 3 | 3 | 1 | 1 |
| 14 | cefotaxime | xgb | no | -0.270 | 3 | 3 | 1 | 1 |
| 15 | meropenem | logreg | no | -0.274 | 1 | 1 | 0 | 0 |
| 16 | aztreonam | logreg | no | -0.274 | 3 | 3 | 1 | 1 |
| 17 | ceftazidime | logreg | no | -0.519 | 3 | 3 | 1 | 1 |
| 18 | cefotaxime | logreg | no | -0.651 | 3 | 3 | 1 | 1 |

Family-level rows (one per cell x B family x model) are in `unified_cell_overlap.csv` under `record_type == 'family'`.

## 3. Composite portrait score vs realised replay gain

| w_presence | w_delta | n_cells | n_distinct_x | n_distinct_y | rho | 95% CI | verdict |
|---|---|---|---|---|---|---|---|
| 1 | 1 | 18 | 6 | 18 | 0.204 | [-0.323, 0.690] | inconclusive |
| 1 | 2 | 18 | 6 | 18 | 0.204 | [-0.323, 0.690] | inconclusive |
| 2 | 1 | 18 | 6 | 18 | 0.241 | [-0.295, 0.700] | inconclusive |

Overall rank verdict: **inconclusive** (`rescued_candidate` requires all three weightings to have a 95% CI strictly above zero; no weighting is cherry-picked).

- The composite score's B features are inherited per drug, so the x axis has far fewer distinct values than 18 cells (presence side: 6 at most). Effective n is the number of distinct x values, not the cell count.
- C reference rho = -0.107 with n = 15: reference only, not locally reproducible from the tracked artifacts (the per-cell `oof_lead_exante` column is not persisted), so it is quoted, not re-derived.

## 4. Caveats

- Post-hoc construction: a positive rho is a candidate signal, not a validated rule.
- The B presence/delta features are inherited per drug, so the effective sample size on the x axis is the number of distinct values, not 18.
- The B strata mix era-matched slices (family_era_matched / amg / sul_dfr) that C never separates; the drug axis is the only comparable axis.
- B=2000 bootstrap resamples: secondary analysis only.
