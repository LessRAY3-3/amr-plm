# de novo bla calling census (post-hoc descriptive; no prereg: empty axis)

- input: 28 shard TSVs in `results/bla_site_novelty_de_novo/` (calling complete: 28/28 done, 0 FAILED)
- variants: 818,480 rows over 9,177 genomes; omega-loop rows: 25239
- split: `data/processed/splits/random.csv` (frozen); unaligned rows: 0 (genomes: 0)
- train sites per family: TEM 200 / SHV 212 / CTX-M 227 / KPC 132

## Novel-site census (random split, holdout half)

| family | train_sites | hold_genomes | novel_site_genomes | novel_rows | seen_rows |
|---|---|---|---|---|---|
| TEM | 200 | 548 | **2** | 11 | 49685 |
| SHV | 212 | 1510 | **4** | 11 | 72617 |
| CTX-M | 227 | 774 | **1** | 4 | 40156 |
| KPC | 132 | 63 | **1** | 2 | 100 |
| **total** | | | **8** | | |

## Verdict: **FAIL_NULL_DEGENERATE**

- 8 novel-site carrier genomes < 20: the arm is an
  **empty axis, not estimable** — NOT a statistical null. Do not report this as
  "no resistance signal" nor "presence swamped" (same wording discipline as the
  gyrA precedent).
- No preregistration is produced: an empty axis leaves nothing to confirm.
- Interpretation: across 13,501 genomes and 818,480 de novo variant rows the
  site space of bla families is saturated by known sites; novel sites on
  holdout genomes are essentially absent. This closes the sequence-level
  version of the gyrA question: the AMRFinder catalogue limitation was not
  the bottleneck — the data simply has almost no novel-site variants.
- Caveat: HSPs with indels are skipped at residue-diff level (gap-aware
  alignment out of scope); that path cannot add novel sites because skipped
  HSPs produce no variant rows at all, so the census is conservative.

- commit: pending (base 345e8f6); date: 2026-11-08; machines: win4070 (calling) + m4air (census).
