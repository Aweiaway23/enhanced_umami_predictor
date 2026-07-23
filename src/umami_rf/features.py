from __future__ import annotations

from collections.abc import Iterable

import numpy as np
import pandas as pd

AA_PROPERTIES = {
    "A": {"mw": 89.09, "hydrophobicity": 1.8},
    "R": {"mw": 174.20, "hydrophobicity": -4.5},
    "N": {"mw": 132.12, "hydrophobicity": -3.5},
    "D": {"mw": 133.10, "hydrophobicity": -3.5},
    "C": {"mw": 121.16, "hydrophobicity": 2.5},
    "Q": {"mw": 146.15, "hydrophobicity": -3.5},
    "E": {"mw": 147.13, "hydrophobicity": -3.5},
    "G": {"mw": 75.07, "hydrophobicity": -0.4},
    "H": {"mw": 155.16, "hydrophobicity": -3.2},
    "I": {"mw": 131.18, "hydrophobicity": 4.5},
    "L": {"mw": 131.18, "hydrophobicity": 3.8},
    "K": {"mw": 146.19, "hydrophobicity": -3.9},
    "M": {"mw": 149.21, "hydrophobicity": 1.9},
    "F": {"mw": 165.19, "hydrophobicity": 2.8},
    "P": {"mw": 115.13, "hydrophobicity": -1.6},
    "S": {"mw": 105.09, "hydrophobicity": -0.8},
    "T": {"mw": 119.12, "hydrophobicity": -0.7},
    "W": {"mw": 204.23, "hydrophobicity": -0.9},
    "Y": {"mw": 181.19, "hydrophobicity": -1.3},
    "V": {"mw": 117.15, "hydrophobicity": 4.2},
}

AA_CLASSES = [
    ("acidic", set("DE")),
    ("basic", set("RKH")),
    ("polar_uncharged", set("NQST")),
    ("polar_aromatic", {"Y"}),
    ("nonpolar_aromatic", set("FW")),
    ("nonpolar_aliphatic", set("AILMV")),
    ("special", set("CGP")),
    ("bitter", set("FYW LIVP".replace(" ", ""))),
]

UMAMI_DIPEPTIDES = [
    "EE", "ED", "DE", "DD", "EG", "GE", "EA", "AE",
    "EK", "KE", "ES", "SE", "EP", "PE", "EV", "VE",
]
BITTER_DIPEPTIDES = [
    "FF", "LL", "VV", "II", "PP", "FL", "LF", "FP", "PF",
    "YF", "FY", "YW", "WY", "LP", "PL", "IP", "PI",
]
EPSILON = 1e-6


def normalize_sequence(sequence: str) -> str:
    seq = str(sequence).strip().upper()
    if not seq:
        raise ValueError("Peptide sequence is empty.")
    invalid = sorted(set(seq) - set(AA_PROPERTIES))
    if invalid:
        raise ValueError(f"Invalid amino-acid symbols in {seq!r}: {', '.join(invalid)}")
    return seq


def _terminal_class(residue: str) -> str:
    for class_name, residues in AA_CLASSES:
        if residue in residues:
            return class_name
    return "other"


def _hydrophobic_moment(values: list[float]) -> float:
    if len(values) < 2:
        return 0.0
    angles = np.arange(0.0, 2.0 * np.pi, 2.0 * np.pi / len(values))
    x_component = sum(value * np.cos(angle) for value, angle in zip(values, angles))
    y_component = sum(value * np.sin(angle) for value, angle in zip(values, angles))
    return float(np.hypot(x_component, y_component) / len(values))


def _estimated_isoelectric_point(sequence: str) -> float:
    acidic = sequence.count("D") + sequence.count("E")
    basic = sequence.count("R") + sequence.count("K") + sequence.count("H")
    if acidic > basic:
        return 3.5 + 2.0 * acidic / len(sequence)
    if basic > acidic:
        return 9.5 - 2.0 * basic / len(sequence)
    return 6.0


def extract_sequence_features(sequence: str) -> tuple[dict[str, float], str, str, str]:
    seq = normalize_sequence(sequence)
    length = len(seq)
    features: dict[str, float] = {"length": float(length)}

    for residue in AA_PROPERTIES:
        features[f"freq_{residue}"] = seq.count(residue) / length

    acidic_count = seq.count("D") + seq.count("E")
    positive_count = seq.count("R") + seq.count("K") + seq.count("H")
    features["acidic_frequency"] = acidic_count / length
    features["acidic_count"] = float(acidic_count)

    n_terminal = seq[0]
    c_terminal = seq[-1]
    n_class = _terminal_class(n_terminal)
    c_class = _terminal_class(c_terminal)
    for class_name, _ in AA_CLASSES:
        features[f"n_term_{class_name}"] = float(n_class == class_name)
        features[f"c_term_{class_name}"] = float(c_class == class_name)
    features["n_term_acidic"] = float(n_terminal in {"D", "E"})
    features["c_term_acidic"] = float(c_terminal in {"D", "E"})

    net_charge = positive_count - acidic_count
    features["net_charge"] = float(net_charge)
    features["charge_density"] = net_charge / length
    features["charge_balance"] = net_charge / (positive_count + acidic_count + EPSILON)

    hydrophobicity = [AA_PROPERTIES[residue]["hydrophobicity"] for residue in seq]
    features["avg_hydrophobicity"] = float(np.mean(hydrophobicity))
    features["hydrophobicity_std"] = float(np.std(hydrophobicity, ddof=0)) if length > 1 else 0.0
    features["hydro_N_term"] = hydrophobicity[0]
    features["hydro_C_term"] = hydrophobicity[-1]
    features["hydro_moment"] = _hydrophobic_moment(hydrophobicity)

    umami_score = 0.0
    for dipeptide in UMAMI_DIPEPTIDES:
        count = seq.count(dipeptide)
        features[f"umami_di_{dipeptide}_count"] = float(count)
        features[f"umami_di_{dipeptide}_freq"] = count / max(1, length - 1)
        if dipeptide in {"EE", "ED", "DE"}:
            umami_score += 2.0 * count
        elif dipeptide in {"DD", "EG", "GE"}:
            umami_score += 1.5 * count
        else:
            umami_score += count
    features["umami_dipeptide_score"] = umami_score

    bitter_score = 0.0
    for dipeptide in BITTER_DIPEPTIDES:
        count = seq.count(dipeptide)
        features[f"bitter_di_{dipeptide}_count"] = float(count)
        bitter_score += count
    features["bitter_dipeptide_score"] = bitter_score
    features["umami_bitter_ratio"] = (umami_score + EPSILON) / (bitter_score + EPSILON)

    aromatic_count = sum(seq.count(residue) for residue in "FWY")
    features["aromatic_frequency"] = aromatic_count / length
    features["aromatic_count"] = float(aromatic_count)

    current_streak = 0
    maximum_streak = 0
    for residue in seq:
        if residue in {"D", "E"}:
            current_streak += 1
            maximum_streak = max(maximum_streak, current_streak)
        else:
            current_streak = 0
    features["max_acidic_streak"] = float(maximum_streak)

    position_score = 0.0
    for position, residue in enumerate(seq):
        if residue not in {"D", "E"}:
            continue
        if position == 0:
            position_score += 3.0
        elif position == length - 1:
            position_score += 2.0
        elif position < 3:
            position_score += 1.5
        elif position > length - 4:
            position_score += 1.2
        else:
            position_score += 1.0
    features["acidic_position_score"] = position_score

    features["molecular_weight"] = (
        sum(AA_PROPERTIES[residue]["mw"] for residue in seq) - 18.02 * (length - 1)
    )
    features["estimated_pI"] = _estimated_isoelectric_point(seq)
    features["aa_diversity"] = len(set(seq)) / length
    features["bitter_aa_frequency"] = sum(seq.count(residue) for residue in "FYW LIVP".replace(" ", "")) / length
    features["gly_pro_frequency"] = (seq.count("G") + seq.count("P")) / length

    length_category = "short" if length <= 5 else ("medium" if length <= 10 else "long")
    return features, n_terminal, c_terminal, length_category


def build_feature_names(training_sequences: Iterable[str]) -> list[str]:
    sequences = [normalize_sequence(sequence) for sequence in training_sequences]
    if not sequences:
        raise ValueError("At least one training sequence is required.")

    base_features = list(extract_sequence_features(sequences[0])[0].keys())
    n_terminal_residues = sorted({sequence[0] for sequence in sequences})
    c_terminal_residues = sorted({sequence[-1] for sequence in sequences})
    length_categories = sorted(
        {"short" if len(sequence) <= 5 else ("medium" if len(sequence) <= 10 else "long") for sequence in sequences}
    )
    feature_names = (
        base_features
        + [f"n_term_aa_{residue}" for residue in n_terminal_residues]
        + [f"c_term_aa_{residue}" for residue in c_terminal_residues]
        + [f"length_category_{category}" for category in length_categories]
    )
    if len(feature_names) != 150:
        raise RuntimeError(f"Expected 150 features, obtained {len(feature_names)}.")
    return feature_names


def extract_feature_matrix(sequences: Iterable[str], feature_names: list[str]) -> pd.DataFrame:
    normalized = [normalize_sequence(sequence) for sequence in sequences]
    rows: list[list[float]] = []
    for sequence in normalized:
        features, n_terminal, c_terminal, length_category = extract_sequence_features(sequence)
        features[f"n_term_aa_{n_terminal}"] = 1.0
        features[f"c_term_aa_{c_terminal}"] = 1.0
        features[f"length_category_{length_category}"] = 1.0
        rows.append([float(features.get(name, 0.0)) for name in feature_names])
    return pd.DataFrame(rows, index=normalized, columns=feature_names)
