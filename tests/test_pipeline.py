from pathlib import Path

import pandas as pd
import pytest

from umami_rf.features import build_feature_names, extract_feature_matrix
from umami_rf.pipeline import AnalysisConfig, run_analysis

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"


def test_dataset_counts_and_overlap() -> None:
    training = pd.read_csv(DATA / "training_set_142.csv")
    external = pd.read_csv(DATA / "external_positive_reference_126.csv")
    candidates = pd.read_csv(DATA / "crucian_carp_candidates_50.csv")

    assert len(training) == 142
    assert int((training["Label"] == 1).sum()) == 101
    assert int((training["Label"] == 0).sum()) == 41
    assert len(external) == 126
    assert len(candidates) == 50

    for table in (training, external, candidates):
        assert not table["Sequence"].duplicated().any()

    training_sequences = set(training["Sequence"])
    external_sequences = set(external["Sequence"])
    candidate_sequences = set(candidates["Sequence"])
    assert training_sequences.isdisjoint(external_sequences)
    assert training_sequences.isdisjoint(candidate_sequences)
    assert external_sequences.isdisjoint(candidate_sequences)


def test_feature_schema() -> None:
    training = pd.read_csv(DATA / "training_set_142.csv")
    feature_names = build_feature_names(training["Sequence"])
    matrix = extract_feature_matrix(training["Sequence"], feature_names)
    schema = pd.read_csv(DATA / "feature_schema_150.csv")
    assert matrix.shape == (142, 150)
    assert matrix.isna().sum().sum() == 0
    assert feature_names == schema["Feature"].tolist()


def test_reproducible_analysis_outputs(tmp_path: Path) -> None:
    report = run_analysis(
        training_path=DATA / "training_set_142.csv",
        external_positive_path=DATA / "external_positive_reference_126.csv",
        candidate_path=DATA / "crucian_carp_candidates_50.csv",
        output_dir=tmp_path,
        config=AnalysisConfig(),
    )

    assert report["feature_count"] == 150
    assert report["external_positive_reference"]["n"] == 126
    assert report["external_positive_reference"]["predicted_positive"] == 114
    assert report["external_positive_reference"]["mean_probability"] == pytest.approx(
        0.8541410934744267, abs=1e-12
    )
    assert report["crucian_carp_candidates"]["n"] == 50
    assert report["crucian_carp_candidates"]["predicted_positive"] == 47
    assert report["crucian_carp_candidates"]["mean_probability"] == pytest.approx(
        0.8395688888888888, abs=1e-12
    )

    expected = {
        "ROC-AUC": (0.9487929894179892, 0.039137995164339835),
        "Accuracy": (0.8963875205254513, 0.054584797912285994),
        "Precision": (0.9287476266423635, 0.049349537452577544),
        "Recall": (0.9271428571428572, 0.044482410088216164),
        "Specificity": (0.8194444444444444, 0.12769723709673567),
        "F1": (0.9271728625634947, 0.03832559555608914),
    }
    for metric, (mean, sd) in expected.items():
        assert report["cross_validation"][metric]["mean"] == pytest.approx(mean, abs=1e-12)
        assert report["cross_validation"][metric]["population_sd"] == pytest.approx(
            sd, abs=1e-12
        )

    expected_files = {
        "cross_validation_folds_15.csv",
        "cross_validation_performance.csv",
        "external_positive_predictions_126.csv",
        "candidate_predictions_50.csv",
        "feature_importance_150.csv",
        "feature_importance_top20.csv",
        "training_feature_matrix_142x150.csv",
        "analysis_summary.json",
        "sequence_feature_random_forest.joblib",
    }
    assert expected_files.issubset({path.name for path in tmp_path.iterdir()})
