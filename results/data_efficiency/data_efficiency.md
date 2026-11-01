# Data-efficiency learning curves (Task C)

RQ: does the frozen ESMC-600M embedding advantage over the presence
baseline grow as labelled training data shrinks?

## Protocol

- Splits: family,random (frozen, verified; family = primary).
- Fractions: 0.05,0.1,0.25,0.5,1 × seeds 42,43,44; stratified nested subsample per cell/seed; test set frozen, never subsampled.
- Features: presence (DictVectorizer fit on each subsample) vs allele_embedding (ESMC-600M mean-pool, dim 1152, zero-fill).
- Models: logreg,rf,xgb. Uncertainty = 3-seed mean ± std of the complete-case cell-macro AUROC/Δ (no bootstrap in this sweep).

## Learning-curve summary (macro over complete-case cells)

| split | model | fraction | n_cells | auroc_presence_mean | auroc_presence_std | auroc_embedding_mean | auroc_embedding_std | delta_mean | delta_std |
|---|---|---|---|---|---|---|---|---|---|
| family | logreg | 0.0500 | 4 | 0.3813 | 0.0303 | 0.3483 | 0.0547 | -0.0331 | 0.0739 |
| family | logreg | 0.1000 | 6 | 0.4301 | 0.0636 | 0.4073 | 0.0036 | -0.0229 | 0.0607 |
| family | logreg | 0.2500 | 6 | 0.4533 | 0.0656 | 0.4226 | 0.0551 | -0.0307 | 0.0940 |
| family | logreg | 0.5000 | 8 | 0.4425 | 0.0183 | 0.4454 | 0.0376 | 0.0029 | 0.0555 |
| family | logreg | 1.0000 | 8 | 0.4344 | 0.0000 | 0.4786 | 0.0000 | 0.0443 | 0.0000 |
| family | rf | 0.0500 | 4 | 0.4241 | 0.1276 | 0.5795 | 0.1726 | 0.1554 | 0.1778 |
| family | rf | 0.1000 | 6 | 0.4765 | 0.0175 | 0.5620 | 0.0746 | 0.0855 | 0.0795 |
| family | rf | 0.2500 | 6 | 0.4641 | 0.0730 | 0.5307 | 0.0192 | 0.0666 | 0.0745 |
| family | rf | 0.5000 | 8 | 0.4595 | 0.0255 | 0.4907 | 0.0085 | 0.0312 | 0.0205 |
| family | rf | 1.0000 | 8 | 0.4490 | 0.0206 | 0.5559 | 0.0545 | 0.1069 | 0.0719 |
| family | xgb | 0.0500 | 4 | 0.4472 | 0.0757 | 0.5000 | 0.0000 | 0.0528 | 0.0757 |
| family | xgb | 0.1000 | 6 | 0.4486 | 0.0583 | 0.5399 | 0.0382 | 0.0913 | 0.0939 |
| family | xgb | 0.2500 | 6 | 0.5138 | 0.0143 | 0.5661 | 0.0918 | 0.0523 | 0.0962 |
| family | xgb | 0.5000 | 8 | 0.5110 | 0.0323 | 0.5584 | 0.0306 | 0.0474 | 0.0539 |
| family | xgb | 1.0000 | 8 | 0.5039 | 0.0000 | 0.5914 | 0.0000 | 0.0875 | 0.0000 |
| random | logreg | 0.0500 | 20 | 0.9124 | 0.0052 | 0.8897 | 0.0090 | -0.0227 | 0.0123 |
| random | logreg | 0.1000 | 21 | 0.9267 | 0.0117 | 0.9043 | 0.0007 | -0.0224 | 0.0115 |
| random | logreg | 0.2500 | 22 | 0.9165 | 0.0099 | 0.9140 | 0.0067 | -0.0025 | 0.0033 |
| random | logreg | 0.5000 | 22 | 0.9373 | 0.0158 | 0.9124 | 0.0186 | -0.0249 | 0.0287 |
| random | logreg | 1.0000 | 22 | 0.9512 | 0.0000 | 0.9302 | 0.0000 | -0.0209 | 0.0000 |
| random | rf | 0.0500 | 20 | 0.9025 | 0.0065 | 0.9314 | 0.0041 | 0.0289 | 0.0024 |
| random | rf | 0.1000 | 21 | 0.9013 | 0.0145 | 0.9129 | 0.0010 | 0.0117 | 0.0154 |
| random | rf | 0.2500 | 22 | 0.8899 | 0.0061 | 0.9254 | 0.0011 | 0.0355 | 0.0062 |
| random | rf | 0.5000 | 22 | 0.9053 | 0.0131 | 0.9292 | 0.0026 | 0.0239 | 0.0147 |
| random | rf | 1.0000 | 22 | 0.9133 | 0.0150 | 0.9319 | 0.0002 | 0.0186 | 0.0151 |
| random | xgb | 0.0500 | 20 | 0.8129 | 0.0127 | 0.8486 | 0.0109 | 0.0357 | 0.0079 |
| random | xgb | 0.1000 | 21 | 0.8712 | 0.0074 | 0.9052 | 0.0067 | 0.0341 | 0.0030 |
| random | xgb | 0.2500 | 22 | 0.8844 | 0.0037 | 0.9016 | 0.0042 | 0.0173 | 0.0075 |
| random | xgb | 0.5000 | 22 | 0.9132 | 0.0047 | 0.9152 | 0.0092 | 0.0020 | 0.0083 |
| random | xgb | 1.0000 | 22 | 0.9298 | 0.0000 | 0.9456 | 0.0000 | 0.0158 | 0.0000 |

## Δ (embedding − presence) trend

- **family** (logreg): 0.05: -0.0331±0.0739, 0.1: -0.0229±0.0607, 0.25: -0.0307±0.0940, 0.5: +0.0029±0.0555, 1.0: +0.0443±0.0000 — Δ(lowest)−Δ(full) = -0.0773; monotone growth toward less data: no.
- **random** (logreg): 0.05: -0.0227±0.0123, 0.1: -0.0224±0.0115, 0.25: -0.0025±0.0033, 0.5: -0.0249±0.0287, 1.0: -0.0209±0.0000 — Δ(lowest)−Δ(full) = -0.0018; monotone growth toward less data: no.

## Notes

- Small fractions carry large subsample variance; read 5%/10% rows with their 3-seed std, not as point estimates.
- fraction=1.0 reproduces the standard 3-seed protocol (full train, original order); per-cell paired bootstrap CIs at 100% live in `results/embed_baseline/paired_delta_vs_presence_*.csv`.
- Cells whose subsample loses a class are UNAVAILABLE_SUBSAMPLE and excluded from that (fraction, seed) macro; the complete-case cell set keeps cell composition constant across fractions within each row.

![learning curves](learning_curve.png)

## Conclusion (added post-run; tables above are script-generated)

**Judgment: "样本越少 pLM 优势越大" is NOT supported.** Per (fraction, feature,
model, seed) AUROC is in `curves.csv`; the core Δ (embedding − presence, paired
on the identical subsample) is in `delta_curves.csv`; the 3-seed mean ± std of
the complete-case cell-macro values is above.

- **logreg (primary)** — family: Δ goes from **+0.044** at 100% data down to
  **−0.033 ± 0.074** at 5% (Δ(low)−Δ(full) = −0.077; sign flip, not growth):
  in the low-data family-extrapolation regime the embedding is if anything
  *worse* than presence. random: Δ ≈ **−0.02 at every fraction**
  (Δ(low)−Δ(full) = −0.002, flat): presence keeps a small edge regardless of
  data size. Both splits contradict the low-data-advantage hypothesis.
- **rf / xgb (secondary)** — random: embedding edge is modestly positive at
  all fractions (rf +0.012…+0.036, xgb +0.002…+0.036), with 5–10% only
  marginally above 100% and non-monotone across fractions. family: rf Δ@5% =
  +0.155 ± 0.178 (std ≥ mean, n_cells = 4) — directionally positive but far
  from separable from noise; xgb family Δ is non-monotone (+0.053 at 5% vs
  +0.088 at 100%). At most a small (≤ 0.04 macro on random), non-monotone
  tree-model edge — not a robust low-data pLM advantage.
- **Anchors.** The 100% rows reproduce the existing full-data results:
  family logreg macro Δ = +0.0443 equals the mean of the 8 OK cells in
  `results/embed_baseline/paired_delta_vs_presence_family.csv`; random logreg
  macro presence AUROC = 0.9512 equals the 22-OK-cell mean of
  `results/kmer_baseline/metrics.csv`.
- **Confidence.** Low-data rows rest on few cells and 3 subsample seeds:
  family complete-case n_cells = 4/6/6/8/8 (5%/10%/25%/50%/100%) and every
  ≤25% family cell has 3-seed std ≥ 0.06 on Δ; random n_cells = 20/21/22 is
  healthier but Δ differences across fractions (≤ 0.03) sit inside the seed
  spread at 5–50%. logreg Δ@100% has std = 0 because lbfgs is deterministic —
  the seeds only vary the subsample, not the full-train fit. Treat the sweep
  as directional evidence, not a gated result; per-cell paired bootstrap CIs
  exist only at fraction = 1.0 (see `results/embed_baseline/`).
- **Residuals.** (i) cross-fraction cell composition on family shifts with the
  complete-case rule (4→8 cells), so the family Δ slope mixes data-size and
  cell-set effects; a fixed 8-cell subset analysis would need those cells to
  survive 5% stratification, which they do not. (ii) No genome_clonal/time
  splits here (out of scope for Task C). (iii) Subsample is label-stratified;
  an unstratified draw would add single-class failures at 5% without changing
  the test set.

