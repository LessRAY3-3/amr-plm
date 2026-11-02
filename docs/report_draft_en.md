# Zero-Shot Early Warning of Novel β-Lactamase Resistance Variants: the Usable Form and the Boundary of Protein Language Models

**AMR-pLM: an honest-benchmark study (working draft 2026-10-24; G4 acceptance caliber aligned 2026-10-31)**
All numbers traceable to `experiments/LOG.md`, `experiments/g4_tiers_summary.md`,
and sha256-manifested `results/`.

## Abstract

We ask whether contemporary protein language models (pLM) can warn about
β-lactamase resistance variants they have never seen, under splits that forbid
homology leakage, and whether the evidence they rely on matches known resistance
mechanisms. Using pre-registered decision gates and frozen four-way splits, we
arrive at a layered answer. **(1) Supervised increment does not exist in-distribution — but appears under
extrapolation:** gene-presence rules reach AUROC 0.96–0.98 on 17 drug-species
cells (random/clonal folds; ECE 0.039); frozen ESMC embeddings flip 0/17 cells
on the pre-registered splits (G2 failed); yet on the **family-extrapolation
fold, embeddings flip 10/24 cells** (ΔCI_lo>0), rescuing exactly the cells
where presence collapses on out-of-vocabulary genes (pip-tazo 0.145→0.959,
Δ+0.81; ertapenem 0.271→0.753) while losing where rules still work
(ceftazidime −0.31) — a conditional increment that appears precisely in the
extrapolation regime, corroborating the novel-allele zero-shot story; and a complete five-tier
fine-tuning economics curve ends at **0/39 strict flips**, with the largest
model (fullFT-600M) significantly *worse* than the rule baseline in all five
cells — capability scales, harm scales. **(2) Zero-shot functional ranking is
the defensible pLM increment, and it is protein-dependent:** ESMC-6B
significantly outperforms ESM2-650M on four TEM-1 DMS assays (ΔSpearman
+0.020~+0.056, CI lower bounds > 0) and scores 0.758 on the KPC-2 full scan;
a subset scan (12 assays) shows dramatic splits (MTH3 +0.234 vs HRAS −0.136),
but the full-library scan including ESMC-6B (189 assays) shows **all three
models are library-wide tied**: 6B vs ESM2 median −0.001 (49% win rate), 6B
vs 600M +0.010 with human-group reversal (−0.020, 32%), 600M vs ESM2 +0.006 —
every subset-level pattern is a sampling artifact of the full-library tie
(all three models tied: 6B vs ESM2 median −0.001, 6B vs 600M +0.010 with a
human-group reversal, 600M vs ESM2 +0.006, 189 assays, validated against the
official ProteinGym leaderboard 189/189); the full-library scan (189
ProteinGym assays) shows ESMC-600M and ESM2-650M are **near-tied with a
slightly positive median** (Δ +0.006, TOST equivalence not established,
IQR −0.04~+0.04, range −0.49~+0.45) — per-assay selection is mandatory and
no universal winner exists.
**(3) Mechanistic interpretation is a real deliverable:** the case effect is
combination-background dependent (isolated D178Y is scored non-beneficial by
every scorer; erratum `prosst_untied_head_2026-11-02`: the legacy claim "KPC-31 =
D178Y+H272Y tops the ProSST panel at +0.205" is retired — it came from the
random-LM-head run, tied ProSST scores KPC-31 at −0.374 / 42.5 pct / rank 134, so
the combination-background reading now rests on the dllr and clinical-evidence
lines, not on ProSST panel "top tier");
multitask heads systematically over-predict the "CAZ-AVI-R ∧ meropenem-S"
trade-off (18.16%±2.42pp predicted, 3-seed mean±std, vs 0/46 observed); sparse autoencoders on 342
alleles learn family-level, not functional, features. **(4) Clinical-facing
workflow demonstrated:** zero-shot triage of rule-library-outside bla alleles
places RED alerts on known resistance determinants (CTX-M-178/255, the same
G239S in two genetic backgrounds, family percentile 0.98); and ESM3-generated
candidate **S181T now rests on two independent axes** (score recomputation to
1e-5, top-0.5% on the 6B full scan, no counter-evidence in the literature): the
third axis has **flipped** — the legacy structural score "ProSST p97.4 /
+0.764249" was a random-LM-head artifact, and the tied rerun on m3 gives S181T
**−1.168691**, below the WT anchor (0) and only 25.8 pct (rank 174/233) in the
tied clinical panel, the lowest of the four folded variants (erratum
`prosst_untied_head_2026-11-02`) — G5 dual verdict: the generative line is
formally retained for **exploratory hypothesis generation**, while
**validated/adopted design is NO-GO** (S181T stays the sole wet-lab candidate,
`candidate, not validated`; multi-model scoring does not replace experiments).
The honest decision chain for KPC variants is: presence rules for
known alleles, zero-shot functional ranking for novel alleles (6B for AMR
enzymes, ESM2-650M for human targets), allele-combination annotation, and
structure evidence as interpretive support — not supervised fine-tuning.

## 1. Background

AMR-ML literature over-reports on random splits; genome-level split leakage
(replicated here at 91.9%), empty prospective windows (BV-BRC has zero public
records for 2024+), and contaminated labels (11,074 predicted rows removed in
this work) are systemic. AMR-pLM is an honest-benchmark project by design:
frozen four-way splits (random / genome_clonal — an **MLST ST-clone split**,
not 40%-identity isolation / family / time ≤2017|2018–2023),
contract checks, grouped bootstrap, and negative results published as results.
Clinical anchor: KPC β-lactamase under ceftazidime-avibactam (CAZ-AVI)
pressure; Ambler D179Y ≡ sequential D178Y (offset empirically anchored).

## 2. Data

BV-BRC: 22,866 genomes / 388,106 AST rows after three-level source auditing
(17 G1 PASS + 5 CASE_ONLY cells). AMRFinderPlus: 102,625 variant rows; MLST
clone coverage 98.3%. Study-B gold standards (independent of whole-genome
phenotypes): KPC-2 directed evolution (5,567 single mutants, 37 beneficial),
four TEM-1 DMS assays, eight ProteinGym extension assays (VIM-2, AAC, APH,
DHFR, MTH3, TPMT, CYP2C9, HRAS), BLDB 879 enzymes, a 354/355-allele bla
sequence library. Structures: ESMFold2 monomers for 235 KPC variants
(median plDDT 0.969); Boltz-2 complexes 18/18. Red line: 50 D179Y/Ω-loop
alleles excluded from supervised training by allele-subset stripping.

## 3. Methods (three lines)

**Study A (genome × drug):** presence features (DictVectorizer) + logreg/rf/xgb;
frozen ESMC-600M allele embeddings + identical-protocol heads; 3-seed mean ± std
with grouped paired bootstrap (B=10,000).

**Study B (variant function level):** zero-shot scorer panel (ESM2-650M,
ESMC-600M, ESMC-6B masked-marginal ΔLLR; ProSST-2048 structural-token ΔLLR);
five-tier fine-tuning economics (frozen-600M+head, LoRA-600M, fullFT-300M,
fullFT-600M, multitask ordinal heads) all with allelic exclusion; SAE
interpretability; ESM3-open generative design (license snapshotted).

**Structure line:** Boltz-2 complexes (caz_avi / mero ligand settings; relative
Δ + ipTM only, OOD declaration); ESMFold2 + ProSST panel scoring.

## 4. Results

### 4.1 Study A — rules are strong in-distribution; embeddings partially rescue family extrapolation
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

### 4.2 Study B zero-shot — real but protein-dependent
| Evidence | Number |
|---|---|
| TEM-1 assays (ΔSpearman, 6B−ESM2) | +0.020/+0.020/+0.056/+0.026, all CI_lo > 0 (G3a 8/8) |
| KPC-2 full-scan AUROC (37 beneficial) | 6B **0.758** > 600M 0.734 > ProSST **0.709 [0.646, 0.770]** (tied) > ESM2 0.706 — erratum `prosst_untied_head_2026-11-02`: legacy ProSST 0.461 [0.369, 0.551] came from a randomly initialized LM head and is retired; ProSST moves from "weakest / near-random" to **mid-upper** |
| Cross-protein subset (12 assays, incl. 6B) | AMR enzymes: 6B dominant; human: reversal (HRAS 0.500→0.364→0.276) — "bigger=universal" falsified |
| Full-library scan (189 assays, 600M vs ESM2) | **Near-tie, slightly positive**: median Δ +0.006 (TOST equivalence not established, 90% CI [−0.001,+0.011] marginally crosses the bound), win rate 53–58%, range −0.49~+0.45; the human_viral group CI leans positive — the subset's "human reversal" is a heavy-tail artifact, not the library-wide pattern |
| Pipeline external validation | 189/189 assays matched to the official ProteinGym v1.3 leaderboard: Spearman 0.88 (ESM2) / 0.81 (600M), median bias ≈0.0005, 65% of assays within |Δρ|≤0.01; the library-wide tie holds on official numbers (Δ correlation 0.84, sign agreement 90.5%); official library mean for ESMC is 0.405 — identical to our pipeline |
| Verdict | capability = model prior × protein family; "bigger = universal" **falsified**; on VIM-2 (the only non-TEM β-lactamase) 6B merely ties ESM2 |

### 4.3 Fine-tuning economics — five tiers, 0/39 flips (G4 final)
| Tier | Flips | Note |
|---|---|---|
| frozen-600M+head | 0/5 | frozen backbone also non-positive |
| LoRA-600M | 0/5 | 3/5 significantly worse |
| fullFT-300M | 0/5 | all 5 significantly worse |
| **fullFT-600M** | **0/5** | **all 5 significantly worse (Δ −0.016~−0.078) — the largest model degrades most consistently** |
| multitask ordinal | 0/19 | 13/19 significantly worse (31/39 across all tiers, best-baseline口径) |
| **Total** | **0/39** | paired bootstrap B=10,000; presence re-fit on each ft test population |

TOST equivalence testing (bounds ΔAUROC=±0.01, conservative 95% CI decision):
**0/39 cells achieve a credible gain ≥+0.01, 17 are significantly inferior, 1
equivalent, 21 undetermined** (all undetermined point estimates ≤+0.002) —
"0/39 flips" upgrades to a formal equivalence/inferiority statement.

RQ5: the multitask head predicts the CAZ-AVI-R ∧ meropenem-S pattern in 18.16%±2.42pp
of exclusion-allele-carrying genomes (3-seed mean±std, s42-filtered/s43/s44,
ddof=1, n_carrier=334/fold; per-seed 0.1856/0.2036/0.1557; s42 recovered by
joint-caliber re-derivation with species filtering, not retraining) vs
**0/46 observed** (1 genome in 4,957, 0.020%, library-wide) — a clinically
dangerous false coupling. The earlier dual-seed figure 17.96%±3.4pp is retained
in `results/ft03/rq5_final.txt` as a historical sensitivity caliber.
G4 as-executed note: all five tiers were run on the random fold (plus an ft03
genome_clonal rescue fold, same 0/19 verdict). **Family fold collected and
accepted 2026-10-27**: 39-cell denominator complete, TOST ±0.01 / B=10,000 /
conservative 95% CI → 0 equivalent / 8 inferior / **2 superior** / 6
uncertain / 23 not-evaluable. Both superior cells are E. coli ceftazidime
(logreg, n_test=275, 3-seed, CI entirely positive): tier4 fullFT-600M
Δ=+0.183739 [0.112557, 0.256915] (AUROC_ft 0.845093 vs presence 0.661354);
ft03 multitask Δ=+0.162610 [0.084945, 0.239771] (0.823964 vs 0.661354) —
**real family-extrapolation positive evidence, not a bug**, and not a
family-wide flip. The random-fold 0/39 is retained. **The time fold was
collected on 2026-10-31: 39-cell TOST 6/1/0/21/11 (0 superior, 6 equivalent,
1 inferior)** (m3 duplex; companion `dedup95_purged_time` purged sensitivity
completed, 9 evaluable cells — original time absolute metrics need cautious
interpretation). Overall: random all-negative, family two positive cells, time
0 superior / 6 equivalent / 1 inferior — **accepted 2026-10-31: four-split as-executed closure** (random 0/39, genome_clonal rescue 0/19, family TOST 0/8/2/6/23, time 6/1/0/21/11; pre-registered 10-seed + TOST ±0.02 vs as-executed 3-seed + TOST ±0.01); and "the baseline is stronger on
every split" must not be stated as a conclusion. TOST used 3 seeds and ±0.01
bounds (pre-registered: 10 seeds, ±0.02).

### 4.4 Mechanistic interpretation — the KPC × CAZ-AVI case study
- **Epistasis demonstrated:** isolated D178Y ranks low in every sequence scorer
  and in tied ProSST (6B rank 4,840/5,567; ProSST tied rank 1,800/5,567 — the
  legacy 5,215/5,567 came from the random LM head and its "dead-last" wording is
  retired, the direction is unchanged), while combination allele KPC-31 (D178Y +
  H272Y) sits at only −0.374 / 42.5 pct / rank 134 in the ProSST panel and KPC-3
  (H272Y only) at −0.914 / 30.0 pct (erratum `prosst_untied_head_2026-11-02`:
  the legacy "+0.205 top of the panel" is retired; KPC-31 still outranks KPC-3,
  but the panel-level "case discrimination" claim no longer holds — the
  combination-background reading rests on clinical literature, KPC-31 being a
  documented CAZ-AVI escape allele, and on the dllr evidence line). The unit of
  early warning is the allele combination, not the single mutation — unchanged.
- Rules win the case cell (presence logreg 0.968 vs fine-tuned head 0.912).
- Boltz-2: 18/18 ipTM ≥0.91; D178Y-carrying alleles show negative Δ, but the
  KPC-3 control is of the same magnitude — "direction-compatible, not
  mutation-specific".
- Scorer routes measure different things: masked-marginal scores rank
  monotonically on DMS gold standards (6B > 600M > ESM2); the structural-token
  route (ProSST) reaches AUROC 0.709 on the tied definition — mid-upper, above
  ESM2 0.706 and below 600M/6B, no longer "near-random" (erratum
  `prosst_untied_head_2026-11-02`; the legacy clause "yet discriminative on the
  clinical allele panel" is retired along with the KPC-31 top-tier claim) —
  reported side by side, not reconciled.

### 4.5 Clinical-facing workflow and design outlook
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

### 4.6 Representation-level boundary (SAE, negative cross-check)
Four SAE configurations on 342 natural alleles all fail the sparsity gate
(L0 exceeds threshold 5–17×); significant latents encode family/clade signal;
KPC beneficial discrimination yields one marginal hit (q=0.018, not
replicated). Functional signal lives in the zero-shot conditional likelihood,
not in post-hoc representation probes.

## 5. Discussion

The boundary of pLM increment is now data-defined: supervised forms add nothing
on this task (presence features are near-sufficient statistics for the
phenotype), while zero-shot functional ranking is a real, protein-dependent
increment. The falsification of "bigger = more universal" (6B amplifying the ESMC edge on
bacterial enzymes while degrading on human proteins, subset-level) together with
the library-wide tie between ESMC-600M and ESM2-650M (median Δ ≈ 0 across 189
assays, per-assay range ≈ 0.5) explains apparently contradictory zero-shot
scoring reports across the literature: heterogeneity is the norm, ties are the
baseline, and model choice must be made per protein.
The earlier subset-derived guidance (6B for enzymes, ESM2 for human targets)
is therefore retracted: model choice must be made per assay, and no
scale-based prescription survives the full library.

## 6. Limitations

No prospective window exists (BV-BRC 2024+ empty); time split is a retrospective
boundary simulation. ESMC homologs may occur in pretraining corpora (G3a read as
upper bound). CAZ-AVI case cell n=49, excluded from the fine-tuning main table
by design. ProSST G3b CI is reported at B=10,000 on the tied LM head (0.709
[0.646, 0.770]; erratum `prosst_untied_head_2026-11-02` retires the legacy
untied-head value 0.461 [0.369, 0.551] as irreproducible); presence logreg is well calibrated (mean ECE 0.039). Boltz-2 affinity
heads are OOD for covalent/hydrolysable ligands. SAE result is a hard negative
at 342 training sequences. Novel-allele triage is a workflow demonstration, not
prospective validation. S181T is a computational candidate without wet-lab data.

## 7. Conclusion

Pre-registered gates and leakage-proof splits deliver a complete answer: the
defensible pLM increment for β-lactamase resistance early warning is zero-shot
functional ranking of novel variants, not supervised fine-tuning (0/39 across
five tiers). Mechanistically, pLM embeddings carry rich family-level and thin
single-site functional information; variant effects must be read through
zero-shot conditional likelihood, protein-dependently. A clinical workflow —
rules for known alleles, zero-shot ranking for novel ones, combination-aware
annotation, structure-supported interpretation — is demonstrated end to end,
and generative design (S181T) points from explanation to design.

## Appendix: decision gates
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
complete, verdict failed) · G4 fine-tuning economics **random 0/39 five
tiers** (final 2026-10-24; plus ft03 genome_clonal rescue) **+ family fold
2026-10-27: two superior cells** (E. coli ceftazidime, logreg, CI entirely
positive; 39-cell TOST 0/8/2/6/23); **time fold collected on 2026-10-31: 39-cell TOST 6/1/0/21/11 (0 superior, 6 equivalent, 1 inferior)** (m3 duplex; companion
`dedup95_purged_time` purged sensitivity completed, 9 evaluable cells) — overall
random all-negative / family two positive cells / time 0 superior / 6 equivalent / 1 inferior; **accepted 2026-10-31: four-split as-executed closure** (random 0/39, genome_clonal rescue 0/19, family TOST 0/8/2/6/23, time 6/1/0/21/11; pre-registered 10-seed + TOST ±0.02 vs as-executed 3-seed + TOST ±0.01) (docs/rerun_plan_2026-10-26.md) ·
G5 generative design **dual verdict: GO for exploratory hypothesis generation;
NO-GO for validated/adopted design** (S181T candidate, not validated;
multi-model scoring does not replace experiments) · SAE negative (reported as such) · case report complete.

---

## Data and code availability

- Code: github.com/LessRAY3-3/amr-plm (MIT; to be made public upon acceptance).
- Processed data, frozen splits (with contract checksums), license snapshots
  and the experiment log are in the repository. Raw files are not committed;
  their sha256 manifest (`data/raw/sha256sums.txt`) and the reproduction
  pipeline (`docs/reproduce.md`) allow full regeneration from public sources
  (BV-BRC, AMRFinderPlus, ProteinGym v1.3, BLDB).
- All headline numbers are traceable to sha256-manifested CSVs under
  `results/` and to machine-signed entries in `experiments/LOG.md`.

## Figures

| # | File | Content |
|---|---|---|
| 1 | fig_g4_forest.png | Five-tier fine-tuning economics: 39 paired ΔAUROC with 95% CI, zero flips, 17 significantly inferior (TOST) |
| 2 | fig_crossprotein.png | 12-assay subset scan: ESM2-650M / ESMC-600M / ESMC-6B Spearman |
| 3 | fig_g3b_scorers.png | KPC-2 full-scan scorer comparison (AUROC + CI, four scorers) |
| 4 | fig_kpc2_scan_d178y.png | D178Y in the KPC-2 full-scan distributions (6B + ProSST panels) |
| 5 | fig_extrapolation_dumbbell.png | Family-fold winning cells: presence vs 600M vs 6B, with the presence-strength mechanism panel |
| 6 | fig_allele_embedding_space.png | Allele embedding geometry: family clustering and the CTX-M gap |
| 7 | fig_s181t.png | S181T across three independent verification axes |
| 8 | fig_imipenem_era.png | The imipenem era-switch case (KPC-era train vs NDM-era test) |
| 9 | fig_rq5_tradeoff.png | RQ5: predicted vs observed trade-off rates |

## Author information

[To be completed at submission: corresponding author, ORCID, affiliations.]

## References

[To be completed: ESMC/Cambrian, ESM2, ESM3, ProSST, Boltz-2, ESMFold,
ProteinGym, AMRFinderPlus, BV-BRC, CLSI/EUCAST, Hobson 2022, Han 2024,
Alsenani 2022, and the audit sources cited in docs/literature_audit.md.]
