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

**v4 口径声明**：监督标签仅来自 BV-BRC 来源三级分类中的 `confirmed_laboratory`
实测行，`predicted`/`unverified` 已剔除并在 `audit_v3` 留痕；行数 ≠ 独立样本量，
样本量一律按基因组/克隆分组口径报 `n_genomes` 与克隆去重后 n，评估亦按基因组/克隆
分组，不做行级论证；时间切分（`collection_year` ≤2023 → 2024–2026）是回顾性边界
模拟而非前瞻验证。细节见 [docs/methodology.md](docs/methodology.md)。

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
