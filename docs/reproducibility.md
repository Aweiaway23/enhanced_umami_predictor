# Reproducibility specification

## Training and assessment sets

The binary training set contains 101 positive and 41 negative/control peptide sequences. The 126 external positive reference peptides and 50 crucian carp candidates are excluded from every training fold.

## Cross-validation

Performance is evaluated using `RepeatedStratifiedKFold` with five folds, three repeats, and `random_state=42`. Metrics are calculated independently for each of the 15 held-out test folds. Reported standard deviations are population standard deviations (`ddof=0`) across the 15 values.

## External and candidate probabilities

Each cross-validation estimator predicts the 126 external positive reference peptides and 50 crucian carp candidates. The reported probability for each sequence is the arithmetic mean of the 15 probabilities. A mean probability of at least 0.5 is classified as positive.

## Feature importance and model artifact

After cross-validation, a random forest with the same hyperparameters is fitted to all 142 training peptides. This full-training model is used to calculate the feature-importance ranking and is saved as `sequence_feature_random_forest.joblib` when the analysis is run.

## Software environment

The release environment is pinned to Python 3.13.5, NumPy 2.3.5, pandas 2.2.3, scikit-learn 1.8.0, and joblib 1.5.3.
