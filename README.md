# AMR-pLM: Clinically-Oriented Early Warning of β-Lactamase Resistance Variants with Protein Language Models

![CI](https://github.com/LessRAY3-3/amr-plm/actions/workflows/ci.yml/badge.svg)

AMR-pLM asks whether contemporary protein language models can warn about
resistance variants they have never seen, under splits that forbid homology
leakage, and whether the evidence they rely on matches known resistance
mechanisms. It is an honest-benchmark project by design: the AMR literature
scores high on random splits, so every headline number here is reported on
frozen homology-cluster, family-holdout, and time splits, and negative
results are published as results. The clinical anchor is KPC β-lactamase
variants under ceftazidime-avibactam pressure — a model only counts as
useful if it predicts the resistance/susceptibility trade-off (e.g. D179Y:
CAZ-AVI resistance with carbapenem re-sensitization) rather than a single
label. The deliverable is a calibrated answer to "how far is zero-shot
screening from clinical early warning?", not a leaderboard win. Deep detail:
[docs/methodology.md](docs/methodology.md); full proposal:
[docs/proposal.md](docs/proposal.md); literature audit:
[docs/literature_audit.md](docs/literature_audit.md).

## Results

Pending stage 4 (honest baseline matrix). Placeholder:

| Task | Split | Model | AUROC | AUPRC | MCC | Status |
|---|---|---|---|---|---|---|
| β-lactamase variant resistance | MMseqs2 40% cluster | frozen ESMC-600M + head | TBD | TBD | TBD | pending stage 4 |
| β-lactamase variant resistance | time (≤2023 → 2024–2026) | zero-shot scorer panel | TBD | TBD | TBD | pending stage 5 |

All cells are **待阶段 4 填充** —3-seed mean ± std plus paired bootstrap
95% CI, per `experiments/LOG.md` conventions.

## Reproduce

Pending stages 2–4. Planned: `conda env create -f environment.yml` (env
name `amr`), download data per `data/README.md`, regenerate frozen splits,
then run the evaluation pipeline. Until then this repository is the
stage-1 skeleton; CI (ruff + pytest) is live from day 1.

## Data

Data cards, provenance (source / download date / version) and the sha256
manifest convention: [data/README.md](data/README.md). Raw files are not
committed; processed files are.

## Method

Splits, models, statistics, license notes: [docs/methodology.md](docs/methodology.md).

## Structure

- `scripts/` — data acquisition, featurization, training (stage 2+)
- `experiments/LOG.md` — experiment log, newest first, machine-signed
- `docs/` — proposal v3, literature audit, methodology, interview prep
- `data/` — `raw/` (gitignored) + `processed/` (committed); see `data/README.md`
- `tests/`, `.github/workflows/` — CI (ruff line-length 100, `pytest -m "not slow"`)
- `figures/`, `results/`, `models/`, `logs/`, `notebooks/`, `release/` — outputs (mostly gitignored)

Deep detail: [docs/methodology.md](docs/methodology.md).
