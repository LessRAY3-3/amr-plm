# Protein Language Models on Antimicrobial-Resistance Phenotype Benchmarks: Data Corrections, Generalization and Evidence Limits

## Current evidence summary

As of 24 November 2026, the original 159 FT03 comparisons against three baselines remain separate from the 52 D08 matched-condition ensemble comparisons. D07 provides 318 post-hoc test rows and descriptive BH adjustment within separate families; those tests do not apply to D08. D08 has 156 per-seed rows; its 48 legacy missing baseline slots represent 16 task-by-fold units. Sparse-group and degeneracy diagnostics limit inference. Neither the Colombia nor Uganda screening established an eligible independent confirmation panel. See the [six-item review and evidence register](six_item_review_2026-11-24.md).

Dated sections below retain historical batch status. Their earlier pending statements do not supersede this update; a submission-level rewrite of every historical section is not claimed.

> **2026-11-20 statistical supplement:** A descriptive analysis of sealed per-seed metrics now covers all four folds. No training, new intervals, multiplicity adjustment or independent validation was performed. See [seed stability](seed_stability_2026-11-20.md).

> **2026-11-19 evidence alignment:** Comparison conditions, 159 interval classifications and eligibility of six existing external sources are incorporated below. No new training or independent validation was started. See the [evidence audit](followup_evidence_audit_2026-11-19.md).

> **2026-11-19 mainline review:** All four FT03 folds have scoped checks. No additional deferred experiment is restarted. See the [claim, deferred-item and release review](mainline_review_and_deferred_decisions_2026-11-19.md).


> **2026-11-18 conclusion alignment:** The abstract, discussion and conclusion distinguish historical batches from accepted scopes. For FT03 random/family, use the November 17 fold receipts and denominator erratum; historical status labels do not certify completion of all tiers.

> **2026-11-09 lineage identity correction:** Numeric parsing of genome IDs dropped trailing zeros, losing 1,350 eligible gene-inventory joins. Corrected CTX-M-27/CTX-M-15/SHV-1/TEM-1 positive contribution shares are 0.458701/0.329694/0.488419/0.875568. Historical lineage intensity prose below is superseded; these are repeated genome–drug/half attribution rows, not independent per-genome causal effects. See the [correction](genome_id_read_repair_results_2026-11-09.md).


> **2026-11-09 current corrections:** Date-repair CPU refits are complete and change some effect directions and interval classifications. Correct whole-cluster bootstrap makes all three family-level dose-law intervals cross zero; the strong CTX-M/SHV weakness and TEM-specific significance claims are withdrawn, while the pooled negative descriptive slope remains. See the [date results](date_repair_results_2026-11-09.md) and [mechanism erratum](within_group_bootstrap_repair_results_2026-11-09.md). Historical figures below do not certify repaired G4 weights or independent external validation.


> **2026-11-09 single-cluster interval correction:** Six grouped-time rows have only one test cluster and no estimable CI. Positive/negative/uncertain/unestimable counts are 1/3/7/2 (logreg), 1/2/8/2 (rf), and 1/0/10/2 (xgb). Eight of the remaining 33 comparable intervals change classification versus genome bootstrap; the prior 11-flip statement is superseded. Point estimates are unchanged; date-corrected refits are separate. [Evidence](single_group_ci_erratum_2026-11-09.md).


> **2026-11-09 exact-assembly correction supersedes historical acceptance labels below:** Four exact assembly duplicate pairs were found, including one across random train/test and overlaps in some inner validation folds. Matched refits of 135 baseline model cells show directional changes in some RF/XGBoost results; 135 routing cells are also complete, with 9 delta sign changes and 10 interval-classification changes. The prior G2/G4/A4.1 figures remain historical. Affected fine-tuned checkpoints have not been retrained by this CPU exercise and are not certified on exact-deduplicated data. Cite the [correction and limitations](exact_sequence_repair_results_2026-11-09.md); independent validation has not passed.

> **Follow-up completed:** 110 cells checked (72 evaluable); all 600 control mappings retained. The family pip-tazo gain reproduces with only two resistant test genomes, its fixed-presence empirical oracle is 1, and control advantages weaken after era matching. See the [audit results](audit_results_2026-11-08.md) and [artifact index](claim_artifact_index_2026-11-08.md).

> **2026-11-08 interpretation correction:** A4.1 is an exploratory prototype developed using feedback from already inspected test sets; 7/10 is a post-development description, not independent confirmation. No significant regression does not establish non-inferiority. ANI99 grouped bootstrap accounts for dependence but does not remove train/test homology sharing. V=1 implies AUC=0.5 only for a deterministic embedding-only predictor on a two-class test set; the converse is false. “Irreducibility” is limited to the tested representations, model classes and label budgets. G3b compares known beneficial variants with an unlabelled scan background, not experimentally confirmed negatives or clinical outcomes. H3 `win4070_stat` was accepted on November 8 under a post-hoc statistical-granularity tolerance and liblinear_dual (see LOG); older m4/lbfgs replay numbers below remain historical and must not be mixed with that run. See the [execution protocol](audit_followup_2026-11-08.md).

**AMR-pLM: a working draft under continuing review; historical batches and current scopes are separate.**
Numbers and status labels require the corresponding batch receipts, experiment log and corrections.
The full evidence-chain review remains incomplete. Most results, source artifacts and weights
remain local; a path or hash does not mean a file has been published on GitHub.

## Abstract

This study evaluates protein language models on existing antimicrobial-resistance phenotype benchmarks while disclosing execution deviations, sample dependence and residual sharing. The evidence has five components:

1. **Historical comparisons and repaired results are distinct.** Original G2 did not establish an increment on 17 main tasks; historical G4 random 0/39 does not establish universal fine-tuning failure. Repaired FT03 now has scoped queue acceptance and statistical checks for random/family/time/clonal: 17/8/11/17 comparable tasks × 3 baselines = 51/24/33/51 comparisons. Nine family and six time main tasks remain unevaluable. This closes the existing FT03 scope, not every G4 tier or independent external validation.
2. **Relative gains do not establish useful discrimination.** FT03 random has positive/equivalence-category/negative/uncertain interval counts of 0/1/8/42. Family has 4/0/4/16 under the primary grouping and 2/0/3/19 under ANI99 sensitivity. These are exploratory interval-position categories, not formal TOST, and are not multiplicity-adjusted. The two family positive comparisons retained under both groupings come from one task with only one minority-class test sample and ensemble AUROC 0.140873. They do not establish reliable extrapolation. See the [random](g4_ft03_random_results_2026-11-17.md) and [family](g4_ft03_family_results_2026-11-17.md) results.
3. **Mechanistic and cross-task interpretations remain limited.** Existing scoring benchmarks show task heterogeneity without consistent library-wide dominance; near-zero aggregate differences do not establish statistical equivalence. The tested SAE configurations did not establish stable functional attribution, which does not show that representations lack functional information. Joint-phenotype comparisons require matched populations and label coverage; denominator corrections are recorded in the [RQ5 erratum](g4_ft03_rq5_denominator_erratum_2026-11-17.md).
4. **Cases and workflows are research demonstrations.** Computational scoring, annotations, structures and historical candidates do not establish experimental confirmation or clinical effectiveness. Historical details and corrections remain in the body, without a deployment or candidate-adoption recommendation.
5. **Conditional gains require independent confirmation.** A4.1 was developed using feedback from inspected test sets, so its historical 7/10 is descriptive after development. Zero significant regression does not establish non-inferiority, and failure of finite model and budget scans to reproduce a gain does not prove universal irreducibility. Small samples, dependent resampling units, abstention scope and test feedback limit generalization.

The evidence audit additionally finds interval-category changes under the two resampling units in 42 of 159 comparisons, while none of the six existing external sources establishes eligibility for new independent confirmation. Category changes are not effect-sign reversals; see the [evidence audit](followup_evidence_audit_2026-11-19.md).

**Statistical interpretation audit (2026-11-21):** The 17 tasks across four folds define 204 comparison slots: 159 evaluable and 45 retained as unavailable. Current categories use strict research bounds of ±0.01. Twenty-six primary intervals exclude zero but remain uncertain under that rule; uncertain must not be read as always crossing zero. Arithmetic and labels in the 54-row historical tier1 formal-test table reconcile, without certifying its assumptions or replacing formal FT03 inference or multiplicity control. See the [statistical and independence review](evidence_closeout_review_2026-11-21.md).

**Current conclusion:** traceable scoped results and negative evidence exist, but they do not establish project-wide completion, universal model superiority, successful independent validation or clinical effectiveness.

## 1. Background

This project has documented label-source, cross-split sharing and date-processing issues; see the [data repair](exact_sequence_repair_results_2026-11-09.md) and [date repair](date_repair_results_2026-11-09.md). These findings concern project data and execution records, rather than the entire AMR-ML literature or the current contents of BV-BRC. Evaluation conventions include
frozen four-way splits (random / genome_clonal — an **MLST ST-clone split**,
not 40%-identity isolation / family / time ≤2017|2018–2023),
contract checks, grouped bootstrap, and negative results published as results.
Clinical anchor: KPC β-lactamase under ceftazidime-avibactam (CAZ-AVI)
pressure; Ambler D179Y ≡ sequential D178Y (offset empirically anchored).

## 2. Data

The counts below retain the historical asset inventory; they are not a common denominator
for corrected tasks. Current comparisons require their batch-specific receipts. Resource attribution is to BV-BRC (Olson et al., 2023), AMRFinderPlus (Feldgarden et al., 2021) and ProteinGym (Notin et al., 2023); see [references R06–R08 and version limits](reference_register_2026-11-19.md).

BV-BRC: 22,866 genomes / 388,106 AST rows after three-level source auditing
(17 G1 PASS + 5 CASE_ONLY cells). AMRFinderPlus: 102,625 variant rows; MLST
clone coverage 98.3%. Study-B assay evidence and reference resources, with distinct evidence levels:
KPC-2 directed evolution (5,567 single mutants, 37 beneficial),
four TEM-1 DMS assays, eight ProteinGym extension assays (VIM-2, AAC, APH,
DHFR, MTH3, TPMT, CYP2C9, HRAS), BLDB 879 enzymes, a 354/355-allele bla
sequence library. Assay measurements, database annotations and sequence resources are
not interchangeable independent functional gold standards; predicted structures do not
provide experimental functional labels. Known-positive versus unlabelled-background
comparisons are not positive-versus-experimentally-confirmed-negative comparisons.
This edit corrects evidence classification without revalidating all sources, historical
counts or assay labels.

Structures: ESMFold2 monomers for 235 KPC variants
(median plDDT 0.969); Boltz-2 complexes 18/18. Red line: 50 D179Y/Ω-loop
alleles excluded from supervised training by allele-subset stripping.

## 3. Methods and supervision levels

Model attribution follows the [reference register](reference_register_2026-11-19.md): ESMC (R01/R11), ESM-2 and original ESMFold (R02), and ProSST (R04); historical ESM3, Boltz-2 and ESMFold2 use R03, R05 and R11, respectively. Original ESMFold and ESMFold2 are distinct. Bibliographic attribution does not replace execution-version provenance.

**Batch-specific labels:** Main training labels retain source-reported S/I/R with MIC conversion disabled; historical external candidates have separate research-endpoint conversion records. This is not a claim that no breakpoint was ever used anywhere in the project, nor a signed CLSI/EUCAST edition for the main training labels. See the [batch boundary](followup_evidence_audit_2026-11-19.md).

**FT03 comparison scope:** All four provenance records state that presence baselines use all outer-training rows whereas FT03 uses inner-fit rows. Pairing on the same test set does not equalize training populations or compute budgets. These are executed-pipeline comparisons, not isolated effects of model or representation choice. Bootstrap conditions on fitted three-seed ensembles without resampling training seeds; ANI99 resampling does not remove cross-split sharing.

**Comparison-condition audit (2026-11-21):** Recorded presence training counts exceed FT03 counts in all 159 task-by-seed checks; these are distinct from the 159 task-by-baseline performance comparisons. For each of 12 FT03 seeds, selection fields across 19 heads agree with its metadata, without establishing matched selection budgets or absence of earlier tuning. Successful training wall times reconcile, but comparable baseline costs are missing, so no efficiency advantage is inferred. See the [comparison conditions and record limits](comparison_conditions_2026-11-21.md).

**Study A (genome × drug):** presence features (DictVectorizer) + logreg/rf/xgb;
frozen ESMC-600M allele embeddings + identical-protocol heads; 3-seed mean ± std
with grouped paired bootstrap (B=10,000).

**Study B (variant-level evaluation):** historical zero-shot scorer panel (ESM2-650M,
ESMC-600M, ESMC-6B masked-marginal ΔLLR; ProSST-2048 structural-token ΔLLR).
Labels, backgrounds and independence must be specified for each evaluation.

**G4 adaptation comparisons (strain-susceptibility supervision):** frozen-600M+head,
LoRA-600M, fullFT-300M, fullFT-600M and multitask ordinal heads, retaining each
batch's allele-exclusion contract. Protein-sequence inputs do not turn the supervised
labels into independent variant-functional ground truth. Section 4.3 records current
acceptance scopes; completion of one tier does not certify the others.

**Historical interpretation and case work:** SAE analyses are probes. ESM3-open
generative cases and their licensing record remain in the historical archive in 4.5;
they are not new design recommendations or validated functional results.

**Structure line:** Boltz-2 complexes (caz_avi / mero ligand settings; relative
Δ + ipTM only, OOD declaration); ESMFold2 + ProSST panel scoring.

## 4. Results

### 4.1 Historical G2 comparisons: presence baselines, rules tools and frozen embeddings

**Current adoption boundary (November 18, 2026).** This section retains the historical G2
comparisons, including their original numbers and interpretations, below. They are not pooled
with repaired FT03 results as one execution batch. Associations with strain susceptibility,
cross-task correlations and post-hoc strata do not by themselves identify causal drivers,
a universal biological principle or a general model-scaling effect. A retrospective time split
is not prospective early-warning validation. Historical per-cell selection, distribution-shift
explanations and deployment suggestions are not re-certified here. See the
[exact-duplicate repair](exact_sequence_repair_results_2026-11-09.md),
[date repair](date_repair_results_2026-11-09.md), section 4.3 for accepted FT03 scopes, and the
[current plan](next_execution_plan_2026-11-15.md). This edit changes adoption boundaries only;
it does not recompute G2 numbers or supply new mechanistic evidence.

<details>
<summary>Original historical G2 paragraphs (numbers and interpretations preserved, not re-certified)</summary>

Presence logreg reaches AUROC 0.96–0.98 on 17 cells (ECE 0.039); frozen ESMC-600M
embeddings flip 0/17 on the pre-registered splits → G2 failed; main line moved
to Study B. The pre-registered rules-tool comparison (RGI + AMRFinderPlus;
2,676 genomes; B=10,000 paired vs presence logreg) was completed 2026-10-31:
RGI median AUROC 0.500 (0 positive / 17 significantly negative), AMRFinderPlus
median 0.804 (0 positive / 10 negative / 7 equivalent) — **rules tools do not
beat the learned presence logreg baseline on the 17 G1 cells** (not a pLM
win; embeddings also flipped 0/17). **dedup95 final strategy (2026-10-28):** a 95%-allele-cluster
audit found 31 clusters shared across train/test on the original random split
(1937/2701 = 71.71% of test genomes *carry* a shared cluster — carrier
fraction, not a near-duplicate-genome fraction). The **official random
sensitivity is `dedup95_balanced`**: a deterministic 128-restart flip/swap
climb keeps train/test/excluded at 51017/12670/0 (identical to base; test
fraction 0.198942; shared clusters = 0). Of 15 evaluable cells (B=10,000,
3-seed), logreg gives 0 significant-positive / 7 significant-negative /
8 uncertain (mean Δ −0.118098; rf 3/3/9; xgb 2/5/8); presence logreg mean
0.751417 vs embedding 0.633319. Structural limit: 73% of development rows sit
in one 9,540-genome cluster (E. coli/Kp cefpodoxime and Kp CAZ-AVI have
test = 0), so this is **not a full 17-cell validation**. The historical 0/17
is **not fully robust** under balanced either (a few pLM-positive cells
appear, e.g. Ec meropenem xgb +0.239 [0.227, 0.251]) — neither "baseline
stronger everywhere" nor a pLM sweep; original splits and gates are unchanged.
The earlier `dedup95_purged` / `_time` splits (16 and 9 evaluable cells) are
retained only as **extreme stress tests**, not the citation caliber. A
time-fold **balanced** variant was **not adopted** (structural imbalance:
only 1,839 test rows after excluding the 3,023-row holdout, Kp CAZ-AVI
test = 0); the original time queue keeps running, and original time absolute
metrics need cautious interpretation.

**Whole-genome final caliber (2026-10-30):** after the assemblies recovery
(fna = 13,502), **Mash 2.3** (k=21, sketch 1000, d ≤ 0.01) yields **219
whole-genome clusters**. The 95% and 99% **purge diagnostics leave only
train 747 / 915 rows — both are excessive-loss diagnostics, not the main
path**. The adopted main caliber is **`genome_ani99_grouped`: ANI99
grouped bootstrap, zero loss** — base random train/test/excluded stay
**51017/12670/0 with no samples removed**; `group_ids` are ANI99 cluster
roots and `purpose=clustered_bootstrap`, so CIs resample by near-duplicate
cluster instead of treating every row as independent. Paired results
(B=10,000, 3-seed; all 66 rows OK, 22 cells): logreg **2 significant-positive
/ 6 negative / 14 uncertain** (mean Δ −0.0209216), rf **0/1/21**
(+0.0041063), xgb **4/1/17** (+0.0157892). Time fold, same caliber (zero loss, 57919/2745/3023
unchanged): of 39 OK cells logreg 1 positive / 5 negative / 7 uncertain
(mean Δ −0.0875790), rf 2/2/9 (+0.0313474), xgb 2/1/10 (+0.0645338), with
**11 cells flipping significance** vs the genome_id bootstrap (cluster
correction widens CIs). The historical 0/17 is **not
fully robust**, but ANI99 grouped also **does not support "pLM wins
everywhere"** — original splits/gates are unchanged.

**Family-extrapolation fold (added 2026-10-24):** the presence
baseline collapses (logreg median 0.42; Ec ampicillin 0.048 — unseen genes are
all-zero out of vocabulary), while frozen ESMC embeddings **flip 10/24 cells**
(ΔCI_lo>0; rf median Δ +0.131), rescuing the worst collapses (pip-tazo
0.145→0.959, Δ+0.81; ertapenem 0.271→0.753; ampicillin positive across all
three models) but significantly losing where presence still works (ceftazidime
−0.31). The increment is conditional: it rescues under extrapolation and adds
nothing in-distribution. Seed stability (8-seed re-run): 9/10 flips are stable — logreg/xgb verdicts
are bit-identical across seeds (convex/deterministic); only rf cells swing
(ertapenem-rf lost, ceftazidime-rf gained, cancelling out); the core positive
cells (pip-tazo all three models, ertapenem-logreg) are unchanged.
**Feature-family extension (fusion experiment):** zero-shot dllr genome
statistics form a third feature family (meropenem dllr 0.941, ceftazidime dllr
0.815; beats presence in 8/16 cells); naive three-way concatenation does not
dominate (3/16) — the practical recipe is **per-cell selection (or stacking)
among presence / embedding / dllr families**: presence covers "which gene",
embeddings and dllr cover "which variant". **Complete four-split cross-check (time fold added):** on the time fold,
embeddings flip 6/39 cells (all K. pneumoniae, median Δ +0.0003, two
significantly negative) — presence stays at median 0.975 there, leaving no
room; against the family fold (10/24, median +0.005), the increment
concentrates on family extrapolation, not temporal extrapolation (G2 verdict
on the pre-registered random/clonal folds unchanged at 0/17).
**Time-fold mechanism (post-hoc):** the temporal-OOV hypothesis is
**falsified** (Kp temporal-OOV is 3.7%, significantly *below* Ec's 19.0% —
the "Kp churns more" premise is rejected); the real driver is **era-driven
resistance-mechanism composition drift** — train-R vs test-R allele-spectrum
TVD correlates negatively with Δ (ρ=−0.72, p=0.006). The extreme case,
Ec imipenem (Δ=−0.80): a KPC-era train set (24 R) vs an all-NDM test era
(69 R); the 1152-dim embedding head overfits the train-era composition and
**inverts** (0.199) while presence one-hots hold at 1.0 — embeddings are not
robust to mechanism-era switching, recorded as a boundary of the embedding
increment.
**Unifying principle (cross-split synthesis):** the pLM embedding increment
appears **wherever the gene-presence assumption fails** — family-specific
association inversion on the family fold (presence-strength rule, ρ=−0.96)
and mechanism-era switching on the time fold (TVD rule, ρ=−0.72); **it has nothing to do with out-of-vocabulary genes** (both OOV variants
falsified or degenerate). A merged cross-split test (21 cells,
`results/embed_baseline/cross_split_unified.csv`) reveals a clean **two-regime
structure**: the family fold spans the dose-response segment of the principle
(presence from anti-random to 0.78, Δ from +0.81 to −0.31), while the time
fold is the zero-dose control corner (presence saturated at median 0.98, Δ
pinned at zero) — the pooled correlation is diluted by the two regimes
(ρ=−0.22), and the per-split views are the full exposure of the principle. **Scale effect (6B, both extrapolation folds):** on the family fold, 6B
allele embeddings (d=2560) raise the median Δ from 0.005 to **0.168** (logreg
median turns positive, −0.077→+0.194; 4/24 flips, strongest ceftazidime
logreg −0.31→+0.19, pip-tazo holds +0.81); on the time fold the amplification
**does not replicate** (median 0.0003→0.0043) — 6B merely pulls catastrophic
cells back to par (Ec imipenem −0.80→0.00). This is consistent with the
two-regime principle: **model scale amplifies the increment only where
presence fails; in the saturated regime, scale does nothing**. **Family-fold construction (clarified by LOFO reconnaissance):** the fold
is an extreme family swap — train is pure TEM/SHV (94.7%/5.0%), test is
**100% CTX-M**; KPC/OXA/NDM are excluded by construction. The increment
therefore has a stronger reading: **ESMC zero-shot transfers resistance
associations learned on TEM/SHV to a never-seen family (CTX-M)** — genomes
carrying unseen-family alleles still land at meaningful rank positions.
**LOFO family attribution** (clear Top-2 per cell, not dispersed): pip-tazo
← CTX 56% + TEM 25% (partially matching the class-A inhibitor-resistance
biology; the SHV leg is untestable at 5% train coverage); ertapenem ← TEM
126% (super-additive: removing TEM flips Δ negative) + CTX 52% (the KPC leg
is not testable in this fold); ceftazidime-xgb ← CTX 98%. Shares are
non-additive and CTX carries a structural component (test features vanish
without CTX), noted as caveats. **Within-family alignment (underpowered, reported as such):** all CTX-M
alleles carried by the 421 test genomes are tazobactam-susceptible 2be ESBLs
(**zero variance on the inhibitor axis**; published IRL alleles CTX-M-178/255/
190/199 are all absent from this fold) — inhibitor-phenotype alignment is not
testable and is deferred to DMS/allele supplementation. Structural insight: on
pure-CTX-M test genomes the genome score is a **constant function of the
carried allele** (302 genomes → 11 distinct scores, bit-identical feature
vectors within allele groups) — the family-fold increment reduces entirely to
**ranking ~11 unseen alleles**; descriptively the ranking stratifies by the
D240G lineage and BLDB subfamily (not the inhibitor axis). CTX-M-189 (S130G,
a BBLI-resistance hotspot) is the sole potential IRL candidate but carries no
winning-cell label. **Embedding geometry (UMAP + family-centroid distances):** ESMC allele
embeddings cluster by family (intra-family distances ~6× tighter than
inter-family); CTX-M's nearest family centroid is KPC (0.258), not TEM/SHV
(0.37/0.39) — the family fold's TEM/SHV→CTX-M transfer **crosses a real
family gap**. Combined with the calibration correction, the direction that
holds across the gap is **more likely a lineage/subfamily direction than a
functional one** (D240G lineage, BLDB subfamily and ST are collinear); the
existence of a variant-level functional direction is independently supported
by G3 (DMS truth). (figures/fig_allele_embedding_space.png) Post-hoc mechanism analysis
(descriptive, n=8):
**presence strength determines the sign of Δ (ρ=−0.96)** — cephalosporin
resistance is presence-type signal (which gene), whereas pip-tazo/ertapenem
resistance is allele/variant-level (inhibitor resistance depends on specific
bla variants), where one-hot features are blind and embeddings provide genuine
absolute signal (pip-tazo 0.959, ertapenem 0.753). The out-of-vocabulary-gene
hypothesis is not supported (every test genome carries OOV genes under family
holdout; the metric has no variance). Caveat: the ampicillin Δ>0 is an artifact
of presence being anti-random (0.05); embedding absolute AUROC is only
0.13–0.50 there and is not counted as positive evidence. Limitations: n=8,
three winning cells, post-hoc analysis.

**Pointer to the rescue line:** in-distribution splits show no embedding
increment, yet under extrapolation (family holdout, held-out families, temporal
early warning), historical analyses show exploratory conditional gains.
Affected cells require exact-duplicate/date-corrected verification. Fixed-bundle
replay agreement does not establish external effectiveness or clinical deployment
validity; see **4.7** and the current correction reports.


</details>

### 4.2 Historical zero-shot benchmarks and task heterogeneity
| Evidence | Number |
|---|---|
| TEM-1 assays (ΔSpearman, 6B−ESM2) | +0.020/+0.020/+0.056/+0.026, all CI_lo > 0 (G3a 8/8) |
| KPC-2 full-scan AUROC (37 beneficial) | 6B **0.758** > 600M 0.734 > ProSST **0.709 [0.646, 0.770]** (tied) > ESM2 0.706 — erratum `prosst_untied_head_2026-11-02`: legacy ProSST 0.461 [0.369, 0.551] came from a randomly initialized LM head and is retired; ProSST moves from "weakest / near-random" to **mid-upper** |
| Cross-protein subset (12 assays, incl. 6B) | AMR enzymes: 6B dominant; human: reversal (HRAS 0.500→0.364→0.276) — this subset does not establish a general size–performance relationship |
| Full-library scan (189 assays, 600M vs ESM2) | **Small descriptive median difference, slightly positive**: median Δ +0.006 (TOST equivalence not established, 90% CI [−0.001,+0.011] marginally crosses the bound), win rate 53–58%, range −0.49~+0.45; the human_viral group CI leans positive — the subset and full-library descriptions differ; this alone does not attribute the difference to distribution tails or establish a species interaction |
| Comparison with official summaries (not independent validation) | 189/189 assays matched to the official ProteinGym v1.3 leaderboard: Spearman 0.88 (ESM2) / 0.81 (600M), median bias ≈0.0005, 65% of assays within \|Δρ\|≤0.01; small aggregate differences also occur in the official comparison, without establishing statistical equivalence (Δ correlation 0.84, sign agreement 90.5%); official library mean for ESMC is 0.405 — identical to our pipeline |
| Interpretation | Results vary across the tested tasks; they do not establish a causal factorization of capability or an out-of-task scaling rule. For VIM-2 in the stated subset, 6B and ESM2 had similar observed scores; this does not establish equivalence. |

**Historical D-line configuration comparison (2026-11-02/04):** the tested additional
channels produce no newly rescued cells; the best of 14 edge cells is
**4/14** (`indep_esmc-600m`, canonical same-denominator); `joint_esmc-6b` is
**3/14**, **joint ProSST-tied is 3/14** (the same three cells as
`indep_prosst2048`, **short of 4/14**), and `indep_prosst2048` is **3/14**. The
structural/mechanistic arms `indep_ambloop` (2/14) and
`indep_ctxm14dms`/`indep_ambdist` (1/14) add **no new cells** — every cell they
rescue already sits inside the 600M four — and xgb rescues **0**. These tested configurations add no new rescued cells. This does not establish
that the indep channel has absorbed structural information, or rule out gains
under other configurations. Scorer fusion (`results/scorer_fusion_validated/`) is negative in the
same direction: z-mean4 0.746117 (Δ −0.011644 [−0.032166, +0.007051]),
rank-mean4 0.746305, logreg-stack4 0.737540, greedy full procedure 0.739722
(greedy selects 6B+ProSST in 9/10 inner folds and still loses in the outer
folds); the in-sample fixed 6B+ProSST 0.762881 carries only Δ +0.005119
[−0.031677, +0.042469], and the combination itself was chosen in-sample, so it
is **not evidence of a generalization gain**. **The multi-scorer dimension of
G3b stays at the 6B-only 0.7578** (WT-LR reference 0.737176); the in-sample
0.7628 must not be cited as a generalization result.

### 4.3 Historical G4 comparisons and scoped repaired results

Audit: [time/clonal point estimates and label denominators](ft03_point_reconciliation_2026-11-19.md).

**2026-11-19 update:** time/clonal queues and seals are complete; interval categories and denominators are checked, with point estimates reproduced and the RQ5 label-denominator erratum checked; confidence intervals were not recomputed. See the [four-fold summary](ft03_fourfold_overview_2026-11-19.md); this does not certify all G4 tiers or independent external validation.

| Tier | Flips | Note |
|---|---|---|
| frozen-600M+head | 0/5 | frozen backbone also non-positive |
| LoRA-600M | 0/5 | 3/5 significantly worse |
| fullFT-300M | 0/5 | all 5 significantly worse |
| **fullFT-600M** | **0/5** | **all 5 significantly worse in the original random-fold comparison (Δ −0.016~−0.078); no general scaling conclusion, and affected weights require repaired-input acceptance** |
| multitask ordinal | 0/19 | 13/19 significantly worse (31/39 across all tiers, best-baseline口径) |
| **Total** | **0/39** | paired bootstrap B=10,000; presence re-fit on each ft test population |

The historical 39-cell table classifies 95% intervals relative to the ±0.01 research
margin: **0 achieve a credible gain ≥+0.01, 17 are classified inferior, 1 falls
within the near-zero bounds, and 21 remain uncertain**. These are interval
classifications for historical weights, not completed formal TOST. They do not
rule out inadequate power, and near-zero point estimates do not establish equivalence.
Formal TOST currently covers only the separate nine repaired tier1 cells; see
[the documented scope and method](next_execution_plan_2026-11-15.md).

**Repaired FT03 random (2026-11-17; separate from the historical table):** complete
ESMC-300M full multitask checkpoints passed two-process deterministic reloads for
all three seeds. There are 17 graded tasks × 3 presence baselines = 51 comparisons;
the two CASE_ONLY heads do not enlarge that denominator. Using repeat_a predictions,
genome_id interval classifications are 0 superior / 1 equivalent_to_zero / 8 inferior /
42 uncertain; ANI99 gives 0/7/0/44. Neither is formal TOST. Zero superior classifications
does not mean no positive interval: Ec/imipenem versus xgb has Δ=+0.06912,
95% CI [0.00275,0.16983], but no advantage over the stronger logreg baseline was
established; multiplicity remains uncorrected. Training wall time totals 11.0992 hours,
not GPU energy. The main RQ5 table still uses run predictions. Among 21 Kp carriers
with both labels, the repeat_a subset audit finds zero predicted and observed target
events for each seed, which cannot establish detection ability. Current family results follow;
other tiers, clonal and independent external validation are not certified by these results.
See [FT03 random results and provenance limits](g4_ft03_random_results_2026-11-17.md).

**Repaired FT03 family (2026-11-17):** complete checkpoints and six reloads passed,
with zero repeat differences and zero drift from run predictions. Eight of 17 graded
tasks support three baseline comparisons (24 comparisons); nine unevaluable tasks
remain in the denominator. The genome_id classifications are 4 positive / 0 equivalence-category /
4 negative / 16 uncertain; ANI99 gives 2/0/3/19. These are not formal TOST results.
Both positive comparisons retained under ANI99 are ampicillin versus logreg/rf, but
this task has 252R/1S and FT ensemble AUROC is only 0.140873. Relative improvement
therefore does not establish useful generalization. The positive genome_id comparison
for Ec/ceftazidime versus xgb becomes uncertain under ANI99. Training wall time totals
1.5414 hours. RQ5 has only five both-labelled Ec genomes and no such Kp genome;
detection ability is unestablished. A separate panel-label-count erratum leaves AUROC
and event counts unchanged. Time/clonal queues and seals are complete; interval categories and denominators are checked, with point estimates reproduced and the RQ5 label-denominator erratum checked; confidence intervals were not recomputed.
See [family results](g4_ft03_family_results_2026-11-17.md) and
[the RQ5 denominator erratum](g4_ft03_rq5_denominator_erratum_2026-11-17.md).

![FT03 four-fold interval categories](../figures/ft03_fourfold_overview_20261119.png)

Figure: the four folds have 51/24/33/51 comparisons. Clonal uses cluster_id as its primary unit; the others use genome_id. Time retains six unevaluable tasks and three unestimable ANI99 comparisons. Resampling views must not be added; interval-inside-margin is not formal equivalence. See [the four-fold summary and audit limits](ft03_fourfold_overview_2026-11-19.md).

**Comparison-level resampling audit (November 19, 2026):** The table compares categories of existing sealed intervals; no models were run and no intervals were recomputed.

| Fold | Comparisons | Same category | Changed category |
|---|---:|---:|---:|
| random | 51 | 37 | 14 |
| family | 24 | 19 | 5 |
| time | 33 | 21 | 12 |
| genome_clonal | 51 | 40 | 11 |

Categories agree in 117/159 comparisons and change in 42/159. Category changes are not effect-sign reversals, and comparison rows are not independent studies to pool into a confirmatory test. Three rows are positive under both units; they are not three independent tasks. See the [evidence audit](followup_evidence_audit_2026-11-19.md) for the full category transitions and limits.

**FT03 seed variability (2026-11-20; post-hoc description):** Across 477 sealed seed-level metrics for 159 comparisons, 49 comparisons have positive differences for all three seeds, 95 have negative differences for all three, 13 change sign across seeds, and two mix negative and zero differences. Each difference subtracts presence AUROC from FT AUROC for the same numeric seed ID. In 47 comparisons the seed range exceeds 0.02, the width of the existing research margin. The mean seed-level difference and probability-ensemble difference have different signs in five comparisons; they are distinct estimands, and the original ensemble result is retained. All three seed differences exceed 0.01 in each of the seven already positive primary-interval comparisons, but this selected-subset description provides no new confirmatory test. Seeds are not independent validation cohorts; comparison rows cannot be pooled as independent observations. Training-condition, missing-task and multiplicity limitations remain. See the [methods and fold-level summaries](seed_stability_2026-11-20.md).

**Seed interpretation addendum (2026-11-21):** Clonal training/validation counts are 6061/1110, 5171/2000 and 6070/1101 across the three seeds. Observed variability therefore also includes partition changes and cannot be attributed solely to optimizer randomness. Equal counts in other folds do not establish identical membership; matching numeric seed IDs does not imply identical perturbations across methods. This audit neither decomposes these contributions nor changes the original statistics.

Only the sealed, pairwise-comparable random/family subsets support the 400 seed/ensemble descriptions
of AP, Brier score and ECE10 reported here; time/clonal are not covered. The common FT03 arm is not repeated per baseline.
Nine unevaluable family tasks remain explicit. High AP requires prevalence context;
numerical directions establish neither significance nor clinical calibration. See
[the supplementary probability metrics](ft03_descriptive_metrics_2026-11-18.md).


**Adjacent lines closed (2026-11-01/04):** all three side routes that tried to
found a separate main line instead of presence were closed in that historical programme.
Conditional routing was retained for further exploration; this decision does not establish
that it is the only viable approach or provide independent validation. (i) **LoRA-6B adaptive line**: terminated by
decision on 2026-11-04; its **1/15 artifact is retained for the record only, no
inference is drawn**, and the G4 verdict does not depend on it. (ii) **E-line
(LoRA-MLM self-supervised adaptation)**: E3 ran LoRA-MLM on 78 train-side
sequences (loss 1.20 → 0.02) and the family fold returned **4 positive / 6
negative cells, mean Δ −0.110**, with pip-tazo 0.959 → **0.366** — the E3/E2
adaptive routes are **closed**. (iii) **Fusion**: naive concatenation 3/16, A2
late fusion 3/10 (both criteria fail), A3 hard routing 7/10 (with 2 marginal xgb
regressions on random); only **A4.1 (`fusion_08` + zs-veto routing)** is
installed as the method of record at fail-closed 7/10 (see 4.7.6). Known
boundary: under A4.1, pip-tazo/logreg stays at 0.724 — the OOF lead of +0.0089
never triggers the veto while the test-side zs hurts, an OOF-to-test shift that
was **not** patched post hoc.

RQ5: the multitask head predicts the CAZ-AVI-R ∧ meropenem-S pattern in 18.16%±2.42pp
of exclusion-allele-carrying genomes (3-seed mean±std, s42-filtered/s43/s44,
ddof=1, n_carrier=334/fold; per-seed 0.1856/0.2036/0.1557; s42 recovered by
joint-caliber re-derivation with species filtering, not retraining). The old **0/46 observed**
count concerns all jointly labelled Kp test genomes, a different population. Among the
same 21 jointly labelled carriers, predictions are 1/0/0 and observations 0/21; among
all 46 jointly labelled genomes, predictions are 2/0/0 and observations 0/46.
Unlabelled outcomes cannot be counted as false positives. Claims of systematic false
coupling or a clinical risk multiplier are withdrawn. These remain historical-weight
diagnostics. Repaired random/family results are reported above; time/clonal queues and seals are complete; interval categories and denominators are checked, with point estimates reproduced and the RQ5 label-denominator erratum checked; confidence intervals were not recomputed.
The earlier dual-seed figure 17.96%±3.4pp remains historical only.
Source: `results/m4_continuation_20261109/rq5_matched/`.
**Historical G4 record before input repair; not current certification:** all five tiers were run on the random fold (plus an ft03
genome_clonal rescue fold, same 0/19 verdict). **Family fold collected and
recorded 2026-10-27**: 39 historical slots, interval boundary ±0.01 / B=10,000 /
conservative 95% CI → 0 equivalent / 8 inferior / **2 superior** / 6
uncertain / 23 not-evaluable. Both superior cells are E. coli ceftazidime
(logreg, n_test=275, 3-seed, CI entirely positive): tier4 fullFT-600M
Δ=+0.183739 [0.112557, 0.256915] (AUROC_ft 0.845093 vs presence 0.661354);
ft03 multitask Δ=+0.162610 [0.084945, 0.239771] (0.823964 vs 0.661354) —
historical intervals from the old weights and inputs. Exact-duplicate/date repair
prevents treating these as currently certified family-extrapolation gains or a
family-wide improvement. The random-fold 0/39 is retained. **The time fold was
collected on 2026-10-31: 39-slot historical interval classification 6/1/0/21/11 (0 superior, 6 equivalent,
1 inferior)** (m3 duplex; companion `dedup95_purged_time` purged sensitivity
completed, 9 evaluable cells — original time absolute metrics need cautious
interpretation). Overall: random all-negative, family two positive cells, time
0 superior / 6 equivalent / 1 inferior — **historical status dated 2026-10-31, not current re-certification** (random 0/39, genome_clonal rescue 0/19, family interval classification 0/8/2/6/23, time 6/1/0/21/11; pre-registered 10-seed + TOST ±0.02 vs as-executed 3-seed interval classification ±0.01); and "the baseline is stronger on
every split" must not be stated as a conclusion. Historical interval classifications
used three seeds and ±0.01; they did not implement the planned ten-seed formal TOST
with ±0.02. Historical “accepted/closure/TOST” labels below or in archived tables do
not supersede the repaired-input results and their explicit certification scope.

### 4.4 Mechanistic interpretation — the KPC × CAZ-AVI case study
- **Combination-background case observation** (computational scores alone do not
  establish functional epistasis experimentally): isolated D178Y ranks low in every sequence scorer
  and in tied ProSST (6B rank 4,840/5,567; ProSST tied rank 1,800/5,567 — the
  legacy 5,215/5,567 came from the random LM head and its "dead-last" wording is
  retired, the direction is unchanged), while combination allele KPC-31 (D178Y +
  H272Y) sits at only −0.374 / 42.5 pct / rank 134 in the ProSST panel and KPC-3
  (H272Y only) at −0.914 / 30.0 pct (erratum `prosst_untied_head_2026-11-02`:
  the legacy "+0.205 top of the panel" is retired; KPC-31 still outranks KPC-3,
  but the panel-level "case discrimination" claim no longer holds — the
  combination-background reading rests on clinical literature, KPC-31 being a
  documented CAZ-AVI escape allele, and on the dllr evidence line). These computational cases do not establish the effective unit of clinical early warning or functional validation.
- The historical case cell gives learned presence-logreg 0.968 versus the
  fine-tuned head 0.912. This is not an RGI/AMRFinderPlus rules-tool comparison
  and has not been re-certified by the current local review.
- Boltz-2: 18/18 ipTM ≥0.91; D178Y-carrying alleles show negative Δ, but the
  KPC-3 control is of the same magnitude — "direction-compatible, not
  mutation-specific".
- The listed historical sequence-model comparison has the numerical ordering
  6B > 600M > ESM2; this local ordering does not establish a monotonic scaling
  law across tasks. The KPC discrimination background is not an experimentally
  confirmed negative set. The structural-token route (ProSST) reaches AUROC 0.709 on the tied definition — mid-upper, above
  ESM2 0.706 and below 600M/6B, no longer "near-random" (erratum
  `prosst_untied_head_2026-11-02`; the legacy clause "yet discriminative on the
  clinical allele panel" is retired along with the KPC-31 top-tier claim) —
  reported side by side, not reconciled.

### 4.5 Historical workflows and computational case demonstrations

This section retains historical demonstrations and the decisions made at that time.
Agreement between scores, predicted structures or retrospective matches does not
replace independent experimental or clinical evidence. The old candidate selections
and experimental suggestions are not adopted as new tasks or current design recommendations.
The present conclusion is limited to the lack of the required validation; these cases
do not establish clinical utility or a functional mechanism.

<details>
<summary>Historical demonstrations and original suggestions (not adopted as current recommendations)</summary>

**Novel-allele triage demo** (`results/novel_allele_triage/`): 11 bla alleles
outside the rule library / training set, ranked within-family; all RED alerts
land on known resistance determinants (CTX-M-178/255, the same G239S in two
backgrounds, percentile 0.98; KPC-31 anchor 0.92; KPC-33 0.89 — the primary
triage criterion is the dllr family percentile, unaffected by erratum
`prosst_untied_head_2026-11-02`; only the in-table ProSST percentile column is
superseded by `results/novel_allele_triage/demo_table_tied.csv`); indel alleles
carry underestimation flags; explicitly not a prospective validation.

**ESM3 generative design (G5 dual verdict: GO for exploratory hypothesis
generation; NO-GO for validated/adopted design):**
96 generated → 13 passed gates; **S181T** survives independent recheck — 12/12 score
recomputation agreement (1e-5), top-0.5% on the 6B scan (28/5,567; T is the
best of 19 substitutions at S181); the structural axis has **flipped** — the
legacy "ESMFold2+ProSST +0.7642 (panel p97.4, above KPC-31)" was a random-LM-head
artifact, and the tied rerun on m3 (`results/prosst_design_check/scores_tied.csv`,
head sha `42146fdf9793…`, byte-identical to the m4 tied artifacts) puts S181T at
**−1.168691**: below the WT anchor (0) and only **25.8 pct / rank 174/233** in the
tied clinical panel, the lowest of the four folded variants (W164Y −0.379262 →
**+1.481731**, 73.4 pct, now the highest; D175K +0.050263 → **−1.074951**, 27.5
pct). The "triple independent verification" claim therefore reduces to **two
axes plus the absence of literature counter-evidence**, and the positive
structural support is gone — which if anything **strengthens** the adopted-design
NO-GO: S181T's only structural endorsement was an artifact (erratum
`prosst_untied_head_2026-11-02`).
**Exploratory GO:** the generative line is formally retained as a low-cost
exploratory tool for outlook sections and future candidate generation
(96→13 gate passage and the sole dual-scorer-positive S181T support this use).
**Adopted-design NO-GO:** multi-model scoring does not replace experiments —
S181T is a follow-up experimental hypothesis only, the sole wet-lab candidate
(**candidate, not validated**), never to be reported as validated, adopted, or
clinically usable. Upgrading to validated requires same-vector/same-host WT
controls, construct sequencing confirmation, CAZ-AVI/ceftazidime/meropenem MIC
with at least 3 independent biological replicates, and pre-registered decision
thresholds (none done; no experimental results are fabricated). License is
stated per the `licenses/ESM3-open.LICENSE` snapshot: non-commercial terms with
"ESM" naming + "Built with ESM" attribution for derivatives; commercial use
requires a separate agreement — no unrestricted-commercial claim is made.


</details>

### 4.6 Representation-level boundary (negative results for tested SAE configurations)
Four SAE configurations on 342 natural alleles all fail the sparsity gate
(L0 exceeds threshold 5–17×); significant latents encode family/clade signal;
KPC beneficial discrimination yields one marginal hit (q=0.018, not
replicated; historical statistic). These failures limit the tested probes and configurations. They do not establish that functional information is absent from representations or restricted to conditional likelihood.

**H4: SAE load-bearing attribution on the rescue cells (negative, 2026-11-04):**
across the nine rescue cells, T1's primary test finds **0 significant columns for
CTX-M/TEM at all eight dictionary sizes** (min q = 1.0); SHV is broadly
significant (810/3229/155/145 and LAST 536/3060/11/0), but **within E. coli the
last eight sizes are all 0** (min q = 1.0), and genome de-duplication leaves only
52/6/4/2 and 0/1/0/0. This sensitivity is compatible with composition and
reduced sample-size effects; it does not by itself identify their causal contribution. The family fold yields
two columns at dict4096 only, with q_within_arm = 1.0 and an effect size of
0.0774, and the hit latents point toward MBL/OKP directions. T2 probes **flip
direction across dictionary sizes** (SHV cefotaxime 0.0238 vs 0.9762; family
ampicillin 0.871 vs stored 0.129) and cannot support a load-bearing claim;
degenerate sizes sit at exactly 0.500, which is compatible with constant predictions
and is not sufficient to certify pipeline correctness. T3's
weight × dictionary-centered R² reaches 0.78–0.94 on 4/9 cells, but the
**headline anchor cell, family pip-tazo, is negative** (−2.13/−3.09), and the
top-10 latents carry only 2.5%–18.7% of the positive-contribution mass
(dict4096 0.105–0.187 / dict32768 0.025–0.088) — **highly diffuse**. Lineage
echoes appear only at the roster level (CTX-M-27/14 light up, CTX-M-15 does not;
TEM-12/39 light up, TEM-1/30/33 do not; SHV t3 empty), and after de-duplication
the "near-WT enrichment" does not hold (n_mut ≤ 3 share 0.587 < 0.676
library-wide; median 3 vs 2). **All four SAE gates remain NOT MET; nothing is
overturned**, and the recipe does not transfer to the LAST space (cos 0.621 /
0.258, dead dictionaries; scanning last-space would require re-scaling l1 by
MSE). Conditional-likelihood scores, lineage associations and representation probes address different questions; these observations do not establish a unique causal mechanism.

### 4.7 Conditional gains — conditional observations and limits to generalization (H-line record)

**Definitions** (used throughout this section): Δ = AUROC(embedding arm) −
AUROC(presence arm) within a cell and model class; **flip** = positive point
estimate; **credible flip** = flip ∧ reportable (ΔCI_lo > 0) ∧ non-fragile on
the train side (too few training positives marks the cell fragile, and it then
does not count as credible). The routing **method of record is A4.1**
(`fusion_08` fusion + zs-veto routing); canonical readouts are the **win4070
canonical** values, with the fail-closed and CI-crosses-zero calibers reported
side by side. The embedding arm is ESMC-600M and the primary readout is
**logreg** unless noted.

#### 4.7.1 Existence (second wave: family fold and cross-family replication)


**Current interpretation.** The historical family comparisons and retrospective windows below
are not new independent confirmation or prospective early-warning validation. The windows
also vary training era, cohort composition and available labels; their trend alone does not
identify a causal effect of temporal distance. Weak comparator performance in selected tasks
does not establish that comparator collapse is universally necessary for a gain. Learned
presence baselines must remain distinct from rules tools. Adoption under corrected inputs
follows the [current plan](next_execution_plan_2026-11-15.md); this edit neither revalidates the
numbers below nor restores independence.

<details>
<summary>Original historical 4.7.1 record (numbers, independence and causal wording not re-certified)</summary>

- The family fold flips **10 of 24 cells** (logreg), spanning three species and
  several drug cells; the two strongest are pip-tazo (presence 0.145 →
  embedding **0.959**, Δ **+0.814** [0.636, 0.973]) and ertapenem (0.271 →
  **0.753**). Presence sits at a median of only **0.42** on the same fold (Ec
  ampicillin 0.048) — **room appears exactly where the rule is weak**.
- Cross-family replication is **3/3** (`results/multi_family_holdout/`): CTX-M
  one credible flip (pip-tazo +0.544 [0.169, 0.903]), SHV two (Ec cefotaxime
  +0.279 [0.096, 0.442], ceftazidime +0.327 [0.218, 0.428]), TEM two (Ec
  aztreonam +0.258 [0.122, 0.348], pip-tazo +0.109 [0.048, 0.170]). **The cell
  sets do not overlap; pip-tazo is the only cross-arm cell**; the new arms' year
  TVD is 0.299/0.313 vs CTX-M's 0.089 (a disclosed split-quality gap).
- The temporal chain degrades the same effect (`results/early_warning/`):
  **+0.814 (family) → +0.544 (era-matched) → +0.259 [0.190, 0.328] (early
  warning)**, with reportable **0/3** and both flip cells **degenerate** in the
  warning fold (pip-tazo 1R/294S, ampicillin 228R/1S); ertapenem has 0 training
  positives in the warning fold and is **UNAVAILABLE**. The discount is driven
  not by weaker embeddings (absolute level 0.673 ≈ 0.631) but by **presence no
  longer collapsing** (0.415 vs 0.087). **Caliber note:** this is an
  era-matched family-swap design (train ≤2009 pure TEM/SHV → test 2010–2017 pure
  CTX-M) and is *not* the ≤2017|2018–2023 time fold of 4.1 — there presence is
  saturated (median 0.975) and the median Δ is +0.0003. The two do not
  contradict: **no presence collapse, no rescue room.**
- Dose-response in time-to-value (B4a.2): pip-tazo Δ over the five windows
  ≤2009/11/13/15/17 is **+0.259/+0.403/+0.575/+0.782/+0.793**, and the era
  anchor of +0.544 is reached between the ≤2011 and ≤2013 windows (interpolated
  ≈ 2012.6) — **the effect is released monotonically with distance from the test
  era**.


</details>

#### 4.7.2 Descriptive lineage distributions and contributions

- Lineage attribution is corrected for string genome identity; see the [erratum](genome_id_read_repair_results_2026-11-09.md). CTX-M-27/CTX-M-15 positive contribution shares are 0.458701/0.329694; the latter retains a negative all-row mean. SHV-1/TEM-1 shares are 0.488419/0.875568. Across all IRT-annotated TEM alleles, the mean among positive attribution rows is 0.490536 (176 rows), versus 0.305544 (3,566 rows) for TEM-1.
- **Contribution shares and row means are distinct statistics.** A genome can contribute rows across drugs/halves, and conditioning on positive contribution changes the population. These are descriptive carrier distributions; they do not establish that allele function determines rescue or independently validate a mechanism.
- **H2 v1 follow-up analysis (historical)** (`results/rescue_law_generalization/`): only **1 of
  5 arms replicates** — aac(3)-IIe (Kp × tobramycin, Δ +0.134 [0.020, 0.242]);
  qnrS1 has a single sequence and becomes a constant vector, **AUROC ≡ 0.500**;
  all three bla control arms replicate (7/2/1, 9/2/2, 9/2/2). Of 174 cells, 35
  are feasible and 18 carry a sign.
- **H2 v2 extension:** all **14/14 new arms are not_replicated** (2
  NOT_EVALUABLE), for 22 arms in total, 20 evaluable arms, and **69 OK cells**.

#### 4.7.3 Logical limits of degenerate predictions and historical observations

For a fixed, deterministic predictor using only the embedding, one distinct input vector gives identical scores and AUROC=0.5 on a two-class test set. The converse is false. This limits absolute discrimination, not the difference from a comparator: against a baseline AUROC of 0.3, a constant predictor still has a +0.2 difference. Thus V≥2 or novelty is not a universal necessary condition for outperforming any baseline. Sparse correlations or non-significance do not establish a mechanism, plateau or step law.

<details>
<summary>Historical observations and superseded interpretations</summary>

The original figures and strong interpretations below are retained as historical records, not current correlation intervals, universal necessary conditions or mechanism claims. Correction and migration status must follow the [current task register](next_execution_plan_2026-11-15.md).

- **Mechanism gate (necessary):** `n_vec_cell == 1 ⇒ AUROC_embedding == 0.500`,
  **69/69 with no counterexample** — with one distinct embedding vector in the
  test set, the embedding arm cannot structurally beat chance.
- **Not sufficient:** above the gate (V ≥ 2), credible flips are **6/49 = 12.2%**
  (Wilson CI 5.7–24.2%); the degenerate layer yields **0/20** credible flips
  (the three nominal flips there have max ΔCI_lo of exactly 0.500, the constant
  vector signature).
- **Dose-response holds only at arm level:** above the gate (n = 49) the cell
  level gives **ρ = 0.024 [−0.259, 0.299]** (p = 0.87); on the n_vec_arm axis,
  pooling 20 arms gives **ρ = 0.641 [0.251, 0.840]** (p = 0.0023, below the
  Bonferroni threshold of 0.0042), but **within the non-bla domain the same axis
  over 17 arms gives ρ = 0.236 [0.000, 0.521]** (p = 0.362, indistinguishable
  from zero) — the arm-level dose-response is carried by the **between-domain
  step** from the 3 bla anchors to the non-bla arms (a step, not a slope), and
  **must not be extrapolated to "more novelty is better"**.
- Threshold interval **(1, 2]**; three counterexamples: sul1 (supply 52, n_vec
  9→0), SHV Kp/ceftazidime (n_vec_cell 48 → Δ −0.29), oqxA (supply 107 → 0
  evaluable cells). The sole non-bla rescue, aac(3)-IIe, has n_vec_cell = 2 (the
  lowest rung above the gate), and after canonical three-model reconciliation it
  replicates **under logreg only** (rf −0.087, xgb +0.064, neither replicated) —
  **the only non-bla rescue is logreg-specific**.

</details>

- The historical H4 design has limited distinct inputs (§2): the nine
  rescue cells hold only **3–21 distinct embedding vectors** in their test sets
  (SHV cells 100 rows → 3; family/CTX-M pip-tazo 302 rows → 11 with 2 on the
  positive side; TEM aztreonam 377 rows → 10 with 1; TEM pip-tazo 1980 rows →
  21). Few distinct inputs limit the design; they do not identify a unique mechanism for the gains.

#### 4.7.4 Historical confirmation designs and current adoption limits

Core migration does not renew the confirmatory status of the old new-axis/half analyses. The old half has been inspected; primary intervals for 36 later composite-estimator analyses were withheld under the recorded protocol, with conditional intervals retained only as sensitivity analyses. Frozen hashes and cross-machine agreement do not establish blinding, an adequate sampling design or acceptance under repaired inputs. See the [migration scope and limitations](next_execution_plan_2026-11-15.md).

<details>
<summary>Original B4-2/TEM new-axis execution record (historical; old significance not renewed)</summary>

- **B4-2 blind confirmation: 1/4 PASS.** The family, era and SHV arms are
  **FAIL_OPPOSITE** (−0.0063 / −0.0057 / −0.0566, CI entirely negative); TEM
  **PASSes at +0.1603**; the n_mut axis is 94–95.3% zeros (degenerate). Plan and
  code hashes were frozen first, with **zero substantive deviation** — an honest
  partial failure, not a procedural defect.
- **TEM new axis** (`results/prereg_confirm/tem_newaxis_report.md`; n = 5198 /
  1321 genomes / 9 cells; fail-closed 15/15 PASS, zero deviation): H1
  presence_margin **β = −0.7964 [−0.9708, −0.6236]** (SIGNAL, negative,
  **non-monotone**); H2 lineage one-hot against the broad_spectrum baseline gives
  **IRT +0.3367 [+0.2618, +0.4088]** and **ESBL +0.2231 [+0.0350, +0.4055]**
  (other, n=3, downweighted); H3 n_mut PASSes at +0.1603 [+0.1177, +0.2093] but
  is 95.3% zeros and serves as a control only. Arm-level verdict: SIGNAL (A+B).
- Caliber limits: **cell-level dependence** with genome-level resampling (same
  surface as half1, a different axis).
- The H2 canonical reconciliation
  (`results/rf_canonical_v20261104/RECONCILE_H2H3.md`) moves only 2 of 90 cells
  (both rf, max 0.5269, both ns→ns); logreg/xgb show **zero drift**, 0 flips, and
  all 8 arm-level primaries plus 15 verdicts are identical; the headline cell is
  byte-identical across the three models.

</details>

#### 4.7.5 Boundaries of the tested label budgets, models and channels

- **Co-carrier label injection** (`results/irreducibility/head_start`): feeding
  the target-family labels of the three leading cells in increasing k leaves
  presence at only **0.348 / 0.452 / 0.100** at k = 845, against **0.529 / 0.753
  / 0.631** for the embed0 lines of the same three cells — **no catch-up point was observed within the tested budgets** (logreg primary readout; leading-set AUC 0.889 on the log-normalized
  axis; macro leading embed0 line 0.638; macro presence 0.454 at k = 0).
- **Tested protocol classes (C4):** the protocol-class leading oracle reaches
  **0.609 < 0.638** (embed0); the logreg layer gets 0.394; the full six-model
  class reaches canonical **0.739** (historical m4: 0.726; point estimate past the line, but **all three leading-cell ΔCIs
  include 0** — compatible with small-sample ranking uncertainty, not proof of no gain); the fullscan maximum of 0.851 is the
  same story (`coarse_pooled_fampost`; the disclosure owed is that
  `coarse_only`/`pooled_kmer`/`coarse_fampost` do have winning cells with ΔCI
  excluding 0).
- **Tested channels (C4.3):** family ID is constant within a cell
  (structural inertia); the best arm in the annotation cost class, `coarse_only`,
  reaches leading@k0 = **0.631 (−0.007)**, and adding allele-sequence context
  (`coarse_pooled`) only reaches **0.634 (−0.004)** — neither crosses 0.638;
  with the full oracle budget only `pooled_kmer` crosses at 0.737 (single-cell
  driven); the official `gene_sequences` channel gives macro 0.439 < 0.638
  (direction unchanged).
- Conclusion: the tested alternatives do not consistently reproduce some embedding gains. A finite model scan is not an upper bound over all predictors. The injected labels come from co-carriers whereas the test set contains pure CTX-M carriers; this distribution difference also limits the interpretation. Neither universal irreducibility nor deployment validity follows.

#### 4.7.6 Harvesting (method of record A4.1; three dead ends)

- **Method of record = A4.1** (`fusion_08` fusion + zs-veto routing;
  `results/rf_canonical_v20261102/RECONCILE_REPORT.md`). Canonical win4070
  values: **fail-closed 7/10, CI-crosses-zero 10/10, 5/6 with rf removed**;
  **one significant family regression, zero significant regressions on the 17 random cells,
  zero on the 39 time-fold model cells**; median Δ(route − presence)
  **+0.000**. The A4 comparison is **6/10 (CI 9/10)**, 4/6 without rf, with two
  family regressions — **the caliber gap is the 3 DEFAULT_NO_OOF structural
  single-class cells** (E. coli ertapenem logreg/rf, meropenem rf).
- Coverage gaps are disclosed, not smoothed: 3 time cells, 6 family cells, 12
  cells of the full table are not covered.
- **Citation discipline:** every final value carries its canonical source and the
  **fail-closed** caliber, with the CI-crosses-zero caliber reported alongside;
  **never report 10/10 alone**.
- The three rejected fusion/routing designs: naive concatenation **3/16**; A2
  late fusion **3/10** (both criteria fail); A3 hard routing **7/10** but with 2
  marginal xgb regressions on random — none is the method of record. Known
  boundary: under A4.1, pip-tazo/logreg stays at 0.724 (see 4.3, adjacent lines).

#### 4.7.7 Replay boundary (H3: novelty detection does not guarantee a gain)

- **Replay setup:** a late-2009 vantage — train ≤2009 = 1223 genomes (pure
  TEM/SHV), test 2010–2017 = 392 genomes (pure CTX-M); 12,936 warning rows
  (4,773 with AST, 8,163 without); embedding coverage 1223/1223 and 392/392.
- **Artifact fidelity:** **artifact vs canonical route AUROC on all 15 items,
  max|Δ| = 0.00e+00** (tol 1e-9); of 72 six-tier drift probes, the worst
  non-cross-machine deviation is 5.55e-17.
- **Novelty detection in this replay:** routing tiers NOVEL_DETECTED 5,422 / STRUCTURAL_GAP
  7,056 / IN_DISTRIBUTION 458; **genome-level novelty detection 100%
  (392/392)**.
- **Detected ≠ trustworthy:** logreg **regresses on 4 of 6 evaluable cells and
  improves on 2 (median Δ −0.2736)** — the flagship regression is Ec/cefotaxime,
  presence 0.868 → route **0.217** (Δ −0.651 [−0.727, −0.560]); rf regresses
  2/improves 3 (median +0.0920), xgb 2/2 (−0.0222). For xgb's
  reportable_trusted set the rank-budget operating point gives recall 0.124 /
  precision 0.948 / FPR 0.023 (presence 0.106 / 0.086).
- **Replay limits:** per-cell comparisons remain research evaluations and do not independently establish deployment effectiveness. This detector did not identify time-type drift, which does not establish that such drift is universally undetectable. Structural-gap cells were excluded from hit-rate aggregation under the recorded protocol, and this abstention scope must be disclosed.
- **Two real bugs (fixed, retained in the record):** (i) CSV parsing of `t=1/7`
  lost 1 ULP and the strict inequality `novelty > t` then **silently routed 17
  genomes to the wrong arm** (a 7.5e-2 single-cell AUROC gap) — thresholds now
  live in `routing_params.jsonl` (repr) with `float_precision="round_trip"` and
  are covered by bundle integrity checks; (ii) heavy score ties made a fixed 0.5
  cut silently non-alarming — hence the **rank budget** (per-cell capacity
  `ceil(10%×n)` per arm) plus `*_tie_frac_at_cut` disclosure (route arm median
  0.35 across 18 cells, 3 fully tied cells); this caliber is only for comparing
  two arms of the same cell and capacity.
- **Canonical accepted (2026-11-08):** win4070_stat uses liblinear_dual and a post-hoc statistical-granularity tolerance; the m4/lbfgs replay numbers above remain historical. Acceptance is not a pre-specified equivalence test; do not mix versions.

**Conclusion of the seven-stage record:** historical analyses found selected conditional gains while controls and replay exposed limits across data scopes. Novelty, lineage associations and finite probe results do not establish a universal mechanism. A4.1's 7/10 and zero significant regressions are post-development descriptions, not evidence of non-inferiority or deployment effectiveness. Each result must retain its historical batch and correction status.

**Citation discipline for this section:** every number carries its caliber —
fail-closed vs CI-crosses-zero, canonical source, logreg as primary readout
(rf/xgb do not reach the same verdict), historical m4/lbfgs H3 versus the new win4070_stat canonical, and
cell-level dependence for H2 (genome-level resampling). **This section must not
be read as "pLM wins everywhere" or as "the baseline is stronger on every
split."**

## 5. Discussion

**Conclusions must match their evidence scope.** Original G2, historical G4 and repaired tier-specific runs are different execution batches. They cannot be combined into a claim that all supervised approaches failed, nor can finite comparisons establish that presence features are sufficient statistics. Completed FT03 random and family results require separate citations; time/clonal queues and seals are complete; interval categories and denominators are checked, with point estimates reproduced and the RQ5 label-denominator erratum checked; confidence intervals were not recomputed. Historical details remain in the results section, and unfinished scopes are not assigned success or failure.

**Near-zero aggregates do not establish model equivalence.** Cross-task scores are heterogeneous. Subset observations do not establish a universal scaling rule or an out-of-task model-selection recommendation. Individual differences, aggregate distributions and equivalence tests answer different questions; a small median difference is not a library-wide tie without the corresponding evidence.

**Evaluation completeness limits interpretation.** Task denominators, evaluability, class support, dependent group counts, abstention coverage, comparators and cost definitions must accompany results. Relative improvement in one task need not imply useful absolute performance. Routing replay after test feedback does not replace independent validation. Changes in interval classifications across resampling units must be disclosed together rather than selecting the favorable grouping.

**Research demonstrations do not establish deployment effectiveness.** Workflows, cases and interpretive analyses do not validate clinical use, and a per-task baseline comparison is not a sufficient deployment condition. Negative SAE findings limit the tested probes and configurations; associations do not identify a unique mechanism, and an absence of significant regression does not establish non-inferiority.

**Eligibility limits of existing external evidence.** The review of Oxford, Japan, Liverpool, HAI-Seq, CUH/BSAC and CCRE did not establish a panel eligible for new independent confirmation: the strict Oxford panel contains 8 S and 0 R; HAI-Seq and CUH/BSAC have zero strict candidates; CCRE lacks per-isolate primary-endpoint labels. Japan has an already disclosed related secondary evaluation, while Liverpool remains a post-hoc sensitivity analysis. Technical completion, an external institutional source or another evaluation of the same data does not establish independent confirmation. This conclusion concerns these six sources only, not the feasibility of other sources. See the [eligibility record and stopping conditions](followup_evidence_audit_2026-11-19.md).

## 6. Limitations

This study has not established an independent prospective validation window; the time split is retrospective. This does not assert that the current BV-BRC lacks records from 2024 onward. ESMC homologs may occur in pretraining corpora (G3a read as
upper bound). CAZ-AVI case cell n=49, excluded from the fine-tuning main table
by design. ProSST G3b CI is reported at B=10,000 on the tied LM head (0.709
[0.646, 0.770]; erratum `prosst_untied_head_2026-11-02` retires the legacy
untied-head value 0.461 [0.369, 0.551] as irreproducible); historical mean ECE 0.039 for presence logreg is descriptive and does not establish validated calibration. Boltz-2 affinity
heads are OOD for covalent/hydrolysable ligands. The SAE result is negative for the tested configurations
at 342 training sequences, not evidence that functional information is absent. Novel-allele triage is a workflow demonstration, not
prospective validation. S181T is a computational candidate without wet-lab data.
On the rescue side: H3 win4070_stat was accepted on November 8 with a post-hoc statistical-granularity tolerance and liblinear_dual; older m4/lbfgs numbers are historical, not the new canonical values; the 14 H2 v2 arms were extended **under logreg only** (rf/xgb arm-level
verdicts pending, and the sole non-bla rescue is logreg-specific); rescue cells
carry only **3–21 distinct test embeddings**, so single-cell Δ estimates are
noise-sensitive; the TEM new axis is **cell-level dependent** (genome-level
resampling) and supports an arm-level signal only; the early-warning evidence
covers a **single family and a single direction** with reportable 0/3; and the
LoRA-6B 1/15 artifact is retained **for the record only**, with the E-line and
fusion lines closed.

## 7. Conclusion

AMR-pLM has produced traceable scoped benchmark results and shown that data corrections, evaluation denominators, class scarcity and resampling units affect interpretation. The original G2 comparison did not establish an increment. Historical G4 random 0/39 and two positive family cells do not represent the repaired project as a whole. FT03 random and family have completed scoped acceptance, with mixed directions and sample limitations documented in their fold reports. Time/clonal queues and seals are complete; interval categories and denominators are checked, with point estimates reproduced and the RQ5 label-denominator erratum checked; confidence intervals were not recomputed; other tiers are recorded against their own receipts.

Selected historical tasks show conditional gains, but finite scans do not establish universal irreducibility, and negative SAE findings do not establish absence of functional information in representations. A4.1's historical 7/10 describes performance after development rather than independent confirmation. Cases, structures and workflows remain research demonstrations. The evidence does not establish universal model superiority or inferiority, clinical effectiveness or completion of the entire study.

## Appendix: decision gates

**Current reading.** Each gate belongs to a specific batch and scope; old PASS, GO and closure
records do not automatically become current completion. G3b did not achieve a full
pre-registered PASS. Repaired FT03 random/family have scoped acceptance; time/clonal have sealed queue outputs and checked interval categories; point estimates and the RQ5 label-denominator erratum have been checked
without recomputing confidence intervals, and the other G4 tiers retain separate records. The historical generative
GO is not a current design recommendation or task authorization. The H line is an additional
analysis, not independent confirmation merely because it forms another analysis chain.
Historical time-fold single-group intervals and change counts are superseded by the
[single-group CI erratum](single_group_ci_erratum_2026-11-09.md). The original ledger remains
below for traceability; no blanket gate re-certification occurs here. See the
[current plan](next_execution_plan_2026-11-15.md) for the complete adopted scope.

<details>
<summary>Original historical gate ledger and notes (including dated updates, not current acceptance)</summary>

G0' weights/license PASS (biohub MIT; ESM3-open license snapshotted) · G1 data
card 17 PASS / 5 CASE_ONLY · G2 embedding increment FAILED (0/17 on the
original splits; **dedup95/ANI99 final strategy 2026-10-28/30**: allele
sensitivity = `dedup95_balanced`; **whole-genome final = `genome_ani99_grouped`
ANI99 grouped bootstrap zero loss** (219 Mash clusters, 22 cells → logreg
2/6/14; time fold, zero loss: 39 OK cells → logreg 1/5/7, rf 2/2/9,
xgb 2/1/10, 11 significance flips vs genome_id bootstrap) — 0/17 not fully robust, but ANI99 grouped does not support a pLM
sweep; gates unchanged) · G3a zero-shot
calibration PASS (8/8, protein-context limited) · G3b KPC-2 scan: 6B 0.758,
**not a full pre-registered PASS** (WT-LR baseline and difference CI completed
2026-10-31, negative: 6B vs WT-LR OOF 0.737, Δ=+0.021 [−0.140, 0.167],
ΔCI_lo ≤ 0 vs all three baselines, `g3b_full_prereg_pass=False` — baselines
complete, verdict failed) · **Current G4 scope:** repaired FT03 random/family accepted; time/clonal queues and seals are complete; interval categories and denominators are checked, with point estimates reproduced and the RQ5 label-denominator erratum checked; confidence intervals were not recomputed. Random has 51 comparisons and family 24, with the denominator and sensitivity limits in §4.3. Full G4 remains incomplete. Historical fine-tuning economics **random 0/39 five
tiers** (final 2026-10-24; plus ft03 genome_clonal rescue) **+ family fold
2026-10-27: two superior cells** (E. coli ceftazidime, logreg, CI entirely
positive; 39-slot historical interval classification 0/8/2/6/23); **time fold collected on 2026-10-31: 39-slot historical interval classification 6/1/0/21/11 (0 superior, 6 equivalent, 1 inferior)** (m3 duplex; companion
`dedup95_purged_time` purged sensitivity completed, 9 evaluable cells) — overall
random all-negative / family two positive cells / time 0 superior / 6 equivalent / 1 inferior; **historical status dated 2026-10-31, not current re-certification** (random 0/39, genome_clonal rescue 0/19, family interval classification 0/8/2/6/23, time 6/1/0/21/11; pre-registered 10-seed + TOST ±0.02 vs as-executed 3-seed interval classification ±0.01) (docs/rerun_plan_2026-10-26.md) ·
G5 generative design **dual verdict: GO for exploratory hypothesis generation;
NO-GO for validated/adopted design** (S181T candidate, not validated;
multi-model scoring does not replace experiments) · SAE negative (reported as such) · case report complete.

**Footnote: the H line (second/third wave, H1–H4) is not a decision gate** — it is
the independent evidence chain of 4.7 and of the rescue-law appendix below, and
changes none of the verdicts above.
**G3b's multi-scorer dimension stays at the 6B-only 0.7578** (the in-sample
0.7628 is not a generalization result); the **D line is capped** (joint
ProSST-tied 3/14, short of indep 4/14); the **E line and LoRA-6B are closed /
terminated** (the latter's 1/15 artifact is retained without inference).


</details>

## Appendix: historical conditional-gain evidence chain (seven stages)

| Stage | Primary artifacts | Key numbers | Caliber and limits |
|---|---|---|---|
| ① Existence | `results/multi_family_holdout/`, `results/early_warning/` | the family fold flips 10 of 24 cells (pip-tazo 0.145→0.959, Δ +0.814 [0.636, 0.973]); cross-family 3/3 (5 cells, no cell-level overlap); early-warning fold Δ +0.259 [0.190, 0.328], reportable 0/3 | embedding arm ESMC-600M, logreg main read; two flip cells degenerate in the warning fold, ertapenem UNAVAILABLE |
| ② Control | `results/rescue_lineage/`, `results/rescue_law_generalization/` | CTX-M-27 n_mut=2 / share 0.459, CTX-M-15 n_mut=60 but a negative mean; IRT positive-attribution row mean 0.490536 (genomes may repeat); H2 v1 five arms 1/5 replicated (aac(3)-IIe +0.134 [0.020, 0.242]) | shares differ from row means; descriptive carrier distributions do not establish functional causation |
| ③ Historical double-condition observations (interpretation limited in §4.7.3) | `results/rescue_law_generalization_v2/` | `n_vec_cell == 1 ⇒ AUROC == 0.500` 69/69; credible flips above the gate 6/49 = 12.2% (Wilson 5.7–24.2%); cell-level ρ = 0.024 [−0.259, 0.299] (n = 49); arm-level ρ = 0.641 [0.251, 0.840] (p = 0.0023); non-bla, same axis, 17 arms ρ = 0.236 [0.000, 0.521] | Old correlation intervals are not current evidence; universal necessary conditions do not follow, and two unevaluable arms are not negative results |
| ④ Historical confirmation design (limits in §4.7.4) | `results/prereg_confirm/tem_newaxis_report.md`, `RECONCILE_H2H3.md` | B4-2 1/4 PASS (family / era-matched / SHV FAIL_OPPOSITE: −0.0063 / −0.0057 / −0.0566; TEM +0.1603); TEM new axis H1 β = −0.7964, H2 IRT +0.3367 / ESBL +0.2231, H3 +0.1603 (95.3% zeros); of the canonical 90 cells only 2 move, 0 flips | the original record reports frozen plan/code and zero deviation; cell-level non-independence (genome-level resampling); core migration does not renew old significance |
| ⑤ Tested-scope limitation | `results/irreducibility/` | with a head start of k = 845 presence still reaches 0.348 / 0.452 / 0.100 (embed0 lines 0.529 / 0.753 / 0.631), no catching-up point observed within tested budgets; C4 protocol oracle 0.609 < 0.638; C4.3 `coarse_only` 0.631, `coarse_pooled` 0.634, `gene_sequences` 0.439 | full / fullscan point estimates cross the line in the stated leading subset, but those per-cell ΔCIs include 0 (compatible with small-sample ranking uncertainty, not proof of no gain); winning cells whose ΔCI excludes 0 must be disclosed |
| ⑥ Harvesting | `results/rf_canonical_v20261102/RECONCILE_REPORT.md`, `results/router_deployment/` | A4.1 canonical **fail-closed 7/10** (CI-crosses-zero 10/10, without rf 5/6); 0 significant regressions on the 17 random development cells and the 39 time-fold model cells; median Δ +0.000; A4 comparison 6/10 (CI 9/10) | the two conventions differ by 3 DEFAULT_NO_OOF single-class regression cells; coverage gaps time 3 / family 6 / table 12; naive concat 3/16, A2 3/10, A3 7/10 |
| ⑦ Historical replay scope | `results/router_deployment/deploy_report.md` | artifact vs canonical route AUROC over 15 items: max\|Δ\| = **0.00e+00**; novelty hit 100% (392/392); logreg 4 regressions / 2 improvements, median −0.2736 (flagship 0.868→0.217); xgb recall 0.124 / precision 0.948 | **Historical m4/lbfgs H3 replay** (new canonical accepted 2026-11-08 under a different tolerance/solver) (m4-local run, rf carries a 5.97e-3 cross-machine drift); this detector did not identify time-type drift in the recorded replay; structural-gap cells get no trusted score |

**Reading discipline for this appendix.** Any number leaving this table must
carry its source (canonical / m4-local), its convention (fail-closed or
CI-crosses-zero), its model (logreg is the main read) and its limits
(cell-level non-independence; historical H3 values and new canonical must remain separate). **This table must not
be used to support "pLM wins everywhere" or "the baseline is stronger on every
split".**

---

## Data and code availability

- Code repository: [AMR-pLM](https://github.com/LessRAY3-3/amr-plm). Only reviewed, tracked files are included in Git.
- Selected processed files, frozen splits, license snapshots and the experiment log are tracked. Most results, raw inputs, arrays and weights remain local; their paths and hashes are provenance references, not public download links.
- A clean checkout does not reproduce all historical or current results. Versioned inputs, compatible dependencies and batch-specific receipts are still required. See the [reproduction scope](reproduce.md) and [submission review](workspace_submission_review_2026-11-18.md).
- Full headline-to-artifact review and final release remain incomplete. Existing historical identities are retained rather than reassigned to newer files.

## Figures

The nine original entries are retained below as a completeness register. All nine files exist and
are tracked, but file existence does not certify corrected inputs or current conclusions. None is
newly adopted as a current main-result figure by this inventory; no generator was run and no image
was changed. The read-only filename/SHA inventory is recorded separately in the claim addendum.

| # | File | Historical content | Current-use limit |
|---|---|---|---|
| 1 | fig_g4_forest.png | Random-fold five-tier comparison: 39 paired ΔAUROC entries with 95% CI; see family/time tables separately | Historical 39-comparison batch; does not represent the repaired FT03 51/24 comparisons or full G4 completion. |
| 2 | fig_crossprotein.png | 12-assay subset scan: ESM2-650M / ESMC-600M / ESMC-6B Spearman | Subset-only evidence; cannot substitute for the 189-assay library or establish a universal scaling rule. |
| 3 | fig_g3b_scorers.png | KPC-2 full-scan scorer comparison (AUROC + CI, four scorers) | Historical scorer figure; confirm exact input/head version before reuse. It does not establish a full G3b PASS. |
| 4 | fig_kpc2_scan_d178y.png | D178Y in the KPC-2 full-scan distributions (6B + ProSST panels) | Historical case illustration; score distributions do not establish experimental or clinical validation. |
| 5 | fig_extrapolation_dumbbell.png | Family-fold winning cells: presence vs 600M vs 6B, with the presence-strength mechanism panel | Selected winning cells; selection and all non-winning/unevaluable tasks must accompany interpretation. Not an unbiased task-wide summary. |
| 6 | fig_allele_embedding_space.png | Allele embedding geometry: family clustering and the CTX-M gap | Descriptive geometry; clustering does not establish functional attribution or a causal mechanism. |
| 7 | fig_s181t.png | S181T across three computational evidence axes; candidate remains unvalidated | Historical, unvalidated computational case; not adopted as evidence supporting a biological design. |
| 8 | fig_imipenem_era.png | The imipenem era-switch case (KPC-era train vs NDM-era test) | Retrospective case; calendar and lineage associations do not isolate a causal era effect. |
| 9 | fig_rq5_tradeoff.png | RQ5: predicted vs observed trade-off rates | Do not adopt the old unmatched-population comparison. Current claims require the same population and label coverage; see the RQ5 erratum. |

The separately reviewed [tier1 figure](../figures/g4_tier1_formal_statistics_reviewed_20261118.png)
and its [interpretation audit](tier1_figure_interpretation_review_2026-11-18.md) retain the original
statistics while correcting annotation semantics. This review does not certify the nine figures above.

## Author information

[To be completed at submission: corresponding author, ORCID, affiliations.]

## References

The shared [reference register](reference_register_2026-11-19.md) identifies
11 sources and their permitted citation roles, distinguishing ESMFold from ESMFold2
and metadata verification from full-text review. CLSI/EUCAST is not cited as an
implemented breakpoint version: the executed labels use reported SIR with MIC
conversion disabled. The unresolved “Han 2024” placeholder and other historical
sources remain explicitly recorded; this is not a complete sentence-level citation audit.
The [delivery inventory](delivery_inventory_2026-11-19.md) separates the reviewed
aggregate/document set from a full model reproduction package and a submission-ready manuscript.
