# v2 rf/xgb canonical — two-gate readout

- canonical: `/home/lessray/amr-plm/results/rescue_law_generalization_v2_canonical`
- m4 reference: `/home/lessray/amr-plm/results/rescue_law_generalization_v2_ref`  ·  m4 rf/xgb stand-in: `/home/lessray/amr-plm/results/rescue_law_generalization_v2_m4standin`

## Row completeness
- arms 14/14 · rows 168/168 · duplicates 0 · incomplete 0 → PASS

## Gate D — drift vs m4 reference (tol 1e-6, deterministic share)
- D1 model-independent artifacts: equal (era csv, census json)
- D2 shared cell metadata: 0 mismatches over 84 cells → PASS
- D3 provenance shared fields: 0 split / 0 headline diffs → PASS
- D4 cited bla rows: 0 moved fields → PASS
- D5 rf: max|Δ| 2.003e-01 · rows moved 5 · fields >1e-6 18
- D5 xgb: max|Δ| 0.000e+00 · rows moved 0 · fields >1e-6 0
- D5 significance flips 0 · arm-verdict flips 0 → PASS
- **Gate D: PASS**

## Gate G — artifact_match, same box, two phases (tol 1e-9)
- paired_delta moved fields 0 · max|Δ| 0.000e+00
- cross_domain moved fields 0 · max|Δ| 0.000e+00
- significance flips 0 · verdict blocks equal · file sha equality 4/4
- **Gate G: PASS**

## Arm-level verdicts (rf/xgb, canonical)
- rf: amg_aac-3-iid not_replicated 3OK/2F/0C · amg_aac-6-ib not_replicated 2OK/0F/0C · amg_aac-6-ib-cr5 not_replicated 3OK/0F/0C · amg_aada1 not_replicated 3OK/0F/0C · amg_aada2 not_replicated 4OK/0F/0C · amg_aada5 not_replicated 2OK/0F/0C · amg_ant-2-ia not_replicated 1OK/0F/0C · fq_aac-6-ib-cr5 not_replicated 2OK/0F/0C · fq_oqxa not_replicated 0OK/0F/0C · fq_qnra1 not_replicated 0OK/0F/0C · sul_dfr_dfra1 not_replicated 3OK/0F/0C · sul_dfr_dfra17 not_replicated 1OK/0F/0C · sul_dfr_dfra5 not_replicated 1OK/0F/0C · sul_dfr_sul3 not_replicated 2OK/0F/0C
- xgb: amg_aac-3-iid not_replicated 3OK/2F/0C · amg_aac-6-ib not_replicated 2OK/0F/0C · amg_aac-6-ib-cr5 not_replicated 3OK/0F/0C · amg_aada1 not_replicated 3OK/0F/0C · amg_aada2 not_replicated 4OK/0F/0C · amg_aada5 not_replicated 2OK/0F/0C · amg_ant-2-ia not_replicated 1OK/0F/0C · fq_aac-6-ib-cr5 not_replicated 2OK/0F/0C · fq_oqxa not_replicated 0OK/0F/0C · fq_qnra1 not_replicated 0OK/0F/0C · sul_dfr_dfra1 not_replicated 3OK/0F/0C · sul_dfr_dfra17 not_replicated 1OK/0F/0C · sul_dfr_dfra5 not_replicated 1OK/0F/0C · sul_dfr_sul3 not_replicated 2OK/0F/0C

**Overall: PASS**

## How to read the run logs (important)
- `logs/PHASE1.log` ends with lines like `arm <name>: 0 OK / 0 flips / 0 credible -> not_replicated`. Those are the v2 driver's *primary-model* perception block (its `arm_verdict` default filters `model == logreg`), and logreg was deliberately not rerun. They are NOT the rf/xgb verdicts and must never be quoted as such.
- The authoritative rf/xgb arm verdicts are `arm_verdicts_rfxgb_canonical.csv` and the canonical provenance's `verdicts_all_models` (28 entries), recomputed end-to-end by `verdict_recompute` above.
