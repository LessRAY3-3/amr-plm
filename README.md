# AMR-pLM: Protein Language Model Benchmarks and Evidence Limits

> **2026-11-18 FT03 snapshot:** Random and family have scoped reload/statistics acceptance; time and genome_clonal remain pending. The [aggregate figure and denominator notes](docs/ft03_evidence_overview_2026-11-18.md) show 51 and 24 comparisons, respectively, with exploratory interval categories and the family minority-class limitation. These are not independent tasks or a complete G4 conclusion.

![FT03 accepted-fold interval counts](figures/ft03_evidence_overview_20261118.png)

![CI](https://github.com/LessRAY3-3/amr-plm/actions/workflows/ci.yml/badge.svg)

> **2026-11-09 lineage identity correction:** Numeric genome-ID parsing lost 1,350 eligible gene-inventory joins and changed allele attribution shares. The corrected catalog preserves string IDs and replaces stale hardcoded mechanism prose; frozen model scores are unchanged by this identity-only repair. See the [result and scope](docs/genome_id_read_repair_results_2026-11-09.md).

> **2026-11-09 mechanism correction:** The within-group dose-law code resampled rows within each group while claiming whole-cluster bootstrap. Corrected replay leaves all point estimates unchanged but makes all three family-level intervals cross zero. The strong CTX-M/SHV “true weakness” and TEM-specific significance claims are withdrawn; the pooled negative descriptive slope remains. See the [correction and limitations](docs/within_group_bootstrap_repair_results_2026-11-09.md).

> **2026-11-09 interval correction:** Six historical grouped-time model cells have only one test cluster. Their point estimates remain, but cluster-bootstrap intervals and significance claims are withdrawn. The remaining 33 interval-comparable cells show 8 classification changes versus genome bootstrap, superseding the earlier 11/39 statement. This is separate from the completed CPU date refits; see the [single-cluster erratum](docs/single_group_ci_erratum_2026-11-09.md).

> **2026-11-09 external evidence and date audit:** Independent validation has **not** passed. On 588 common Liverpool genomes, using the training-version calling pipeline improves route AUROC versus the prior annotation, but route versus presence has a near-relative-component bootstrap interval crossing zero (Δ +0.097511, 95% CI [−0.009731, 0.201535]). The remaining 9,311 historical latest-version files have now been recovered and the complete 22,866-ID panel screened. The strictly near-excluded scored subset is only 9 genomes (6R/3S): route−presence Δ=0, 95% CI [−0.225000, 0.285714]. One earlier file version and patient independence remain unresolved; new public-cohort processing is ongoing. Separately, 136 K. pneumoniae genomes have ambiguous dates incorrectly accepted by the old parser; all 165 baseline and 165 route CPU refit cells are now reconciled, with some effect directions and interval classifications changing. Main early_warning inputs are unchanged; G4 retraining remains incomplete. See [date repair](docs/date_repair_results_2026-11-09.md), [external evidence](docs/external_completion_results_2026-11-09.md) and [repository audit](docs/repository_audit_results_2026-11-09.md).

> **2026-11-09 exact-assembly correction:** Four exact assembly-content duplicate pairs were found; one crosses the historical random train/test split, and some pairs also cross inner validation folds. Corrected partitions and default rejection of affected legacy splits are implemented; 135 matched baseline and 135 A4.1 routing model-cell refits are complete, with some effect directions and interval classifications changing. The historical G2/G4/routing numbers below are **not automatically certified on exact-deduplicated data**. Affected fine-tuned checkpoints require separate retraining before making that claim; their prior figures remain historical results. See [scope, evidence, and current status](docs/exact_sequence_repair_results_2026-11-09.md). This correction does not establish external/patient independence.

AMR-pLM studies how protein language model results change across recorded antimicrobial-resistance
phenotype tasks, model adaptations and evaluation splits. The project emphasizes data provenance,
matched comparisons, failed and unevaluable tasks, and the limits of retrospective evidence.
It does not establish clinical early-warning effectiveness or validate proposed biological designs.
Report drafts: [docs/report_draft.md](docs/report_draft.md) (中文) /
[docs/report_draft_en.md](docs/report_draft_en.md) (EN, submission-shaped); case
study: [docs/case_report_kpc_cazavi.md](docs/case_report_kpc_cazavi.md);
reproduction: [docs/reproduce.md](docs/reproduce.md); methodology:
[docs/methodology.md](docs/methodology.md); proposal:
[docs/proposal.md](docs/proposal.md); literature audit:
[docs/literature_audit.md](docs/literature_audit.md); pending rerun plan:
[docs/rerun_plan_2026-10-26.md](docs/rerun_plan_2026-10-26.md).

> **2026-11-08 interpretation correction:** A4.1 is an exploratory prototype developed using feedback from already inspected test sets; 7/10 is a post-development description, not independent confirmation. No significant regression does not establish non-inferiority. ANI99 grouped bootstrap accounts for dependence but does not remove train/test homology sharing. V=1 implies AUC=0.5 only for a deterministic embedding-only predictor on a two-class test set; the converse is false. “Irreducibility” is limited to the tested representations, model classes and label budgets. G3b compares known beneficial variants with an unlabelled scan background, not experimentally confirmed negatives or clinical outcomes. H3 `win4070_stat` was accepted on November 8 under a post-hoc statistical-granularity tolerance and liblinear_dual (see LOG); older m4/lbfgs replay numbers below remain historical and must not be mixed with that run. See the [execution protocol](docs/audit_followup_2026-11-08.md).

> **Audit follow-up completed:** 110 cells checked (72 evaluable), fixed-bundle parity preserved, and all 600 negative-control mappings retained. The flagship family pip-tazo gain reproduces, but has only two resistant test genomes; its fixed-presence empirical oracle is 1, and mapping-control advantages weaken after era matching. See [results](docs/audit_results_2026-11-08.md) and [claim-to-artifact index](docs/claim_artifact_index_2026-11-08.md).

Local audit archive and external-data readiness: [release record](docs/audit_release_2026-11-08.md), [candidate assessment](docs/external_validation_feasibility_2026-11-08.md).

## Results

**Current scope — November 18, 2026.** This is an unfinished benchmark and evidence audit.
Training completion, artifact acceptance, statistical interpretation and independent validation
are separate milestones. The bilingual reports now distinguish historical batches from repaired results.

| Evidence | Current interpretation | Record |
|---|---|---|
| Repaired FT03 random | 17 tasks × 3 baselines = 51 comparisons; scoped reload and statistics accepted. Exploratory interval categories are not formal TOST. | [Random results](docs/g4_ft03_random_results_2026-11-17.md) |
| Repaired FT03 family | 8 comparable tasks × 3 baselines = 24 comparisons; 9 additional main tasks unevaluable. Relative gains coexist with poor absolute discrimination and scarce minority-class support. | [Family results](docs/g4_ft03_family_results_2026-11-17.md) |
| Remaining G4 work | Time/clonal were still running at this update. FT02/tier4 material review does not certify full checkpoints or completed experiments. Other tiers retain their own accepted scopes. | [Execution plan](docs/next_execution_plan_2026-11-15.md), [fullFT evidence](docs/g4_fullft_material_review_2026-11-17.md) |
| Independent validation | Not established. Descriptive results and engineering replay do not establish external or clinical effectiveness. | [Report](docs/report_draft_en.md), [evidence limits](docs/external_completion_results_2026-11-09.md) |
| Reporting and provenance | Joint-phenotype denominators corrected; learning-curve cohort composition and historical source versions audited. Remaining document and publication scopes stay open. | [RQ5 erratum](docs/g4_ft03_rq5_denominator_erratum_2026-11-17.md), [derived figures](docs/derived_curve_scope_audit_2026-11-17.md), [submission review](docs/workspace_submission_review_2026-11-18.md) |

Tier1 visualization: [reviewed figure](figures/g4_tier1_formal_statistics_reviewed_20261118.png) and [interpretation limits](docs/tier1_figure_interpretation_review_2026-11-18.md). Its test categories and percentile confidence intervals use different methods; flagged comparisons do not establish reliable non-inferiority.

These observations do not establish universal model superiority or inferiority, a unique biological
mechanism, or a deployable clinical workflow. Finite negative probes do not prove absence of
functional information, and no significant regression does not establish non-inferiority.

<details>
<summary>Historical results table — retained for traceability, not current certification</summary>

The table below records earlier execution batches and historical terminology. Its acceptance labels,
“TOST” labels, causal interpretations and clinical recommendations are not renewed by keeping this
record. Read the dated corrections and current fold-specific reports before citing any value.
In particular, old G4 closure and unmatched-population RQ5 comparisons are superseded for current claims.


Headline numbers (3-seed mean ± std + grouped paired bootstrap 95% CI; per
`experiments/LOG.md` conventions; full draft report:
[docs/report_draft.md](docs/report_draft.md)):

| Line | Finding |
|---|---|
| Study A baseline (G2) | presence rules already reach AUROC 0.96–0.98 on 17 G1 cells; frozen ESMC-600M embeddings flip **0/17** cells → G2 failed, main line moved to Study B; **dedup95 final strategy (2026-10-28/30)**: allele-level official random sensitivity is `dedup95_balanced` (15 cells; logreg 0/7/8); **whole-genome final caliber = `genome_ani99_grouped` ANI99 grouped bootstrap, zero loss** — Mash 2.3 (k=21, sketch 1000, d≤0.01) yields 219 genome clusters; train/test/excluded stay 51017/12670/0 (no samples removed), CIs resample by ANI99 cluster (`purpose=clustered_bootstrap`). Of 22 cells × 3 models = 66 rows all OK (B=10,000, 3-seed): logreg 2 significant-positive / 6 negative / 14 uncertain (mean Δ −0.0209), rf 0/1/21, xgb 4/1/17; 95%/99% purges left only train 747/915 — kept as excessive-loss diagnostics, not the main path. Time fold, same caliber (57919/2745/3023 unchanged): of 39 OK cells logreg 1 positive / 5 negative / 7 uncertain (mean Δ −0.0876), rf 2/2/9 (+0.0313), xgb 2/1/10 (+0.0645); vs the genome_id bootstrap 11 cells flip significance (cluster correction widens CIs) — 15 SINGLE_CLASS_TEST / 12 UNAVAILABLE_CLASS_COUNTS cells match the original time run exactly. The historical 0/17 is **not fully robust** under balanced or ANI99 grouped, but ANI99 grouped also **does not support "pLM wins everywhere"** — neither "baseline stronger everywhere" nor a pLM sweep; original splits/gates/time queue unchanged. The pre-registered rules-tool comparison (RGI + AMRFinderPlus, 2,676 genomes, B=10,000 paired vs presence logreg) completed 2026-10-31: RGI median AUROC 0.500 (max 0.503; 0 positive / 17 significantly negative), AMRFinderPlus median 0.804 (0 positive / 10 negative / 7 equivalent) — **rules tools do not beat the learned presence logreg baseline on the 17 G1 cells** (this is not a pLM win; frozen embeddings also flipped 0/17) |
| Zero-shot (G3a/G3b) | ESMC-6B significantly beats ESM2-650M on 4 TEM-1 DMS assays (n = 989–4,996/assay; ΔSpearman +0.020~+0.056, CI_lo > 0); KPC-2 full-scan AUROC 0.758 (ESMC-600M 0.734, ProSST-2048 **0.709 [0.646, 0.770]**, ESM2 0.706; B=10,000) — erratum `prosst_untied_head_2026-11-02`: the legacy ProSST value 0.461 [0.369, 0.551] came from a **randomly initialized LM head** (checkpoint lacks the decoder head; transformers 5.x initializes it randomly) and is **retired / irreproducible** — kept only as an audit trail; with the tied LM head ProSST moves from "weakest/near-random" to mid-upper (>ESM2 0.706, <ESMC-600M 0.734, <6B 0.758), and its vs-onehot_Ω-loop ΔCI_lo passes >0 for the first time (+0.106 [0.003, 0.213]) while the known-decision and WT-LR CIs cross 0 (no longer "significantly worse") — see `results/prosst_untied_erratum/erratum.md`; G3b still **not a full pre-registered PASS** (verdict `g3b_full_prereg_pass=False`): WT-LR baseline + paired ΔCI completed 2026-10-31 (negative) — 6B vs WT-LR (OOF AUROC 0.737) Δ=+0.021 [−0.140, 0.167], ΔCI_lo ≤ 0 vs all three baselines (two one-hot + WT-LR); baselines complete, verdict failed (no longer "baseline missing") |
| Fine-tuning (G4) | random fold: strict flip count **0/39** cells across five tiers (frozen-600M head 0/5, LoRA-600M 0/5, fullFT-300M 0/5, fullFT-600M 0/5 all significantly worse than baseline, multitask 0/19); **family fold run & accepted 2026-10-27**: 39-cell denominator complete, TOST ±0.01 B=10,000 → 0 equivalent / 8 inferior / **2 superior** / 6 uncertain / 23 not-evaluable — both superior cells are E. coli ceftazidime (logreg, n_test=275): tier4 fullFT-600M Δ=+0.1837 [0.1126, 0.2569], ft03 multitask Δ=+0.1626 [0.0849, 0.2398] (real family-extrapolation positive evidence, not a bug; not a family-wide flip); **time fold collected 2026-10-31** (companion `dedup95_purged_time` purged sensitivity completed): 39-cell TOST ±0.01 B=10,000 → **6 equivalent / 1 inferior / 0 superior** / 21 uncertain / 11 not-evaluable — overall: random all-negative, family two positive cells, time 0 superior/6 equiv/1 inferior; **accepted 2026-10-31: four-split as-executed closure** (random 0/39, genome_clonal rescue 0/19, family TOST 0/8/2/6/23, time 6/1/0/21/11; pre-registered 10-seed + TOST ±0.02 vs as-executed 3-seed + TOST ±0.01) ([docs/rerun_plan_2026-10-26.md](docs/rerun_plan_2026-10-26.md)) |
| Trade-off (RQ5) | multitask head over-predicts the "CAZ-AVI R ∧ meropenem S" pattern **18.16%±2.42pp** (3-seed mean±std, s42-filtered/s43/s44, ddof=1, n_carrier=334/fold) vs 0/46 observed — a clinically dangerous false coupling (historical dual-seed figure 17.96%±3.4pp, retired) |
| Case study | no scorer scores isolated D178Y as beneficial (erratum `prosst_untied_head_2026-11-02`: the legacy claim "KPC-31 tops the ProSST panel at +0.205" is retired — it came from the random-LM-head run; tied ProSST scores KPC-31 at −0.374, 42.5 pct, rank 134/233, so the epistasis reading now rests on the dllr/clinical evidence lines, not on ProSST panel "top tier"; still negative and below median but the "dead-last" narrative is retired too); Boltz-2 Δ "direction-compatible, not mutation-specific"; rules (0.968) beat the fine-tuned head (0.912) on the CAZ-AVI case cell; G5 dual verdict: **GO for exploratory hypothesis generation** (ESM3 generative line retained as a low-cost exploratory tool) but **NO-GO for validated/adopted design** — S181T stays `candidate, not validated`, and multi-model scoring does not replace experiments |
| Rescue law (H line) | extrapolation rescue is **real but conditional, not consistently reproduced by tested alternatives, and requiring per-cell validation** (second/third-wave + H line, 2026-11-04): the family fold flips **10/24** cells (pip-tazo presence 0.145 → embedding 0.959, Δ **+0.814 [0.636, 0.973]**), replicated **3/3** across held-out families (5 cells, no cell-level overlap, pip-tazo the only cross-arm cell); the double condition is **arm novelty ∧ ≥ 2 distinct test-set embeddings (V)** — `V == 1 ⇒ AUROC ≡ 0.500` holds **69/69 with no counterexample**, yet credible flips above the gate are only **6/49 = 12.2%** (non-bla arm-level dose-response ρ = 0.236, indistinguishable from zero); **not consistently reproduced within the tested scope**: the tested logreg curve with 845 co-carrier labels does not recover the lead (presence 0.348/0.452/0.100 against embed0 lines of 0.529/0.753/0.631) and a protocol-class leading oracle reaches **0.609 < 0.638**; the broader six-model test-selected scan reaches **0.739 > 0.638**, so neither scan establishes universal irreducibility. Artifacts: `results/rescue_law_generalization_v2/`, `results/early_warning/`, `results/rescue_lineage/`, `results/irreducibility/`, `results/prereg_confirm/`; narrative: report §4.7 / Appendix C |
| Routing & deployment (H3) | **conditional routing A4.1 is the method of record**: `fusion_08` + zs-veto routing, canonical win4070 **fail-closed 7/10** (**CI-crosses-zero 10/10**; A4 comparison 6/10 / 9/10; 5/6 without rf), **zero significant regressions on the 17 random cells and the 39 time-fold model cells in the development data** — naive concatenation 3/16, A2 late fusion 3/10 and A3 hard routing 7/10 are rejected; **deployment needs per-cell validation**: a 2009-vantage replay matches canonical route AUROC on all 15 items (**max\|Δ\| = 0.00e+00**, tol 1e-9) and detects genome-level novelty **100% (392/392)**, yet logreg regresses on **4/6** evaluable cells (median Δ −0.2736; flagship Ec/cefotaxime 0.868 → 0.217) — **novelty is necessary, not sufficient**; structural-gap cells get no trusted score and time-type drift is not detectable. **Historical m4/lbfgs H3 replay** (new canonical accepted 2026-11-08 under a different tolerance/solver) (m4-local run; rf carries a known 5.97e-3 cross-machine drift). Artifacts: `results/router_deployment/`, `results/rf_canonical_v20261102/RECONCILE_REPORT.md` |


</details>

**Evaluation scope:** recorded labels, sample identities and split versions must remain bound to
results. Counts of label rows are not counts of independent genomes or patients. A retrospective
time split is not prospective validation, and a model pretraining cutoff alone cannot establish
that study design. See [methodology](docs/methodology.md) and the dated report corrections.

## Reproduce

Environment per `docs/setup_*.md` (three-machine fleet: M4 Air orchestrator,
M3 Max CPU/MPS heavy lifting, RTX 4070 GPU serial queue). Data per
`data/README.md`; tracked frozen splits carry contract checksums.
Result provenance must be checked against each batch receipt; this is not a complete
clean-machine reproduction certificate. Pipeline entry points: `scripts/`
(numbered by stage, e.g. `16_kmer_baseline.py`, `21_g2_paired_delta.py`,
`23_prosst_score.py` — since erratum `prosst_untied_head_2026-11-02` it ties the LM
head to the word embeddings and is fail-closed against untied (random) heads; ProSST
headline numbers cite the `*_tied` artifacts, see `results/prosst_untied_erratum/erratum.md`,
`24_ft_paired_delta.py`). Experiment log: [experiments/LOG.md](experiments/LOG.md). Local checks use two environments;
GitHub CI runs the lightweight dependency set (ruff + `pytest -m "not slow"`).
Test counts depend on the source checkout, installed dependencies and available artifacts;
passing workspace tests alone does not certify the selectively committed source.

## Data

Data cards, provenance (source / download date / version) and the sha256
manifest convention: [data/README.md](data/README.md). Raw files are not
committed. Only explicitly tracked processed files are available in a fresh checkout;
local arrays, checkpoints and most result receipts remain outside Git. A documented local
path or hash is not a public download. The reproduction guide records these limits.

## Method

Splits, models, statistics, license notes: [docs/methodology.md](docs/methodology.md).

## Structure

- `scripts/` — data acquisition, featurization, training (stage 2+)
- `experiments/LOG.md` — experiment log, newest first, machine-signed
- `docs/` — proposal v4, methodology, literature audit, case report, draft report, handoff
- `data/` — `raw/` (gitignored) + selected tracked `processed/` files; see `data/README.md`
- `tests/`, `.github/workflows/` — CI (ruff line-length 100, `pytest -m "not slow"`)
- `figures/`, `results/`, `models/`, `logs/`, `notebooks/`, `release/` — outputs (mostly gitignored)

Deep detail: [docs/methodology.md](docs/methodology.md).
