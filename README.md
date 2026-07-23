# Crucian carp potential umami peptide random forest analysis

This repository contains the datasets, feature definitions, model configuration, analysis code, and numerical outputs associated with the manuscript:

> High-confidence discovery of potential umami peptides from crucian carp (*Carassius auratus*) muscle proteins using an integrated peptidomics–bioinformatics framework

## Analysis overview

The sequence-feature random forest analysis uses:

- 101 curated positive umami peptide sequences;
- 41 negative or control sequences;
- 150 sequence-derived composition, positional, terminal, taste-related, and physicochemical features;
- 300 decision trees with balanced class weights;
- three repeats of five-fold stratified cross-validation;
- a fixed random seed of 42.

The 126 external positive reference peptides and 50 crucian carp candidate peptides are excluded from training. Their reported probabilities are the arithmetic mean of predictions from the 15 cross-validation estimators. Feature importance is calculated from a random forest fitted to all 142 training peptides.

## Reproducible results

Using the pinned environment, the analysis produces the following mean ± population standard deviation across 15 held-out test folds:

| Metric | Result |
|---|---:|
| ROC-AUC | 0.949 ± 0.039 |
| Accuracy | 0.896 ± 0.055 |
| Precision | 0.929 ± 0.049 |
| Recall | 0.927 ± 0.044 |
| Specificity | 0.819 ± 0.128 |
| F1 score | 0.927 ± 0.038 |

External assessment results:

- 114 of 126 external positive reference peptides were classified as positive (90.5%; mean probability 0.854).
- 47 of 50 crucian carp candidate peptides were classified as positive (94.0%; mean probability 0.840).

Full-precision outputs are provided in `results/`.

## Repository structure

```text
config/     model configuration
data/       training, reference, candidate, and feature-schema tables
docs/       feature definitions and reproducibility notes
results/    complete numerical outputs
src/        feature extraction and model-analysis code
tests/      data-integrity and reproducibility tests
```

## Installation

### Conda

```bash
conda env create -f environment.yml
conda activate crucian-carp-umami-ml
python -m pip install -e .
```

### pip

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pip install -e .
```

On Windows, activate the environment with `.venv\Scripts\activate`.

## Run the analysis

```bash
python run_analysis.py --data-dir data --output-dir outputs
```

The command writes:

- fold-level and summary cross-validation metrics;
- external-reference and candidate predictions;
- full and top-20 feature-importance tables;
- the 142 × 150 training feature matrix;
- an analysis summary in JSON format;
- a fitted full-training random forest artifact.

The generated tables can be compared directly with the files in `results/`.

## Tests

```bash
python -m pip install -r requirements-dev.txt
python -m pip install -e .
pytest -q
```

## Reproducibility

The model and cross-validation splitter both use `random_state=42`. Exact dependency versions are pinned in `environment.yml` and `requirements.txt`. The reported values are deterministic under the specified environment. Small numerical differences may occur with different dependency versions or computational platforms.

## Interpretation

The training dataset is modest in size and includes both reported negative peptides and designed control sequences. Model outputs are used as sequence-feature support for candidate prioritization and should not be interpreted as direct evidence of sensory activity. Experimental synthesis and sensory validation remain necessary.
