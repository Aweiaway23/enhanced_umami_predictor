from __future__ import annotations

import argparse
import json
from pathlib import Path

from umami_rf.pipeline import AnalysisConfig, run_analysis


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run the sequence-feature random forest analysis for crucian-carp candidate peptides."
    )
    parser.add_argument("--data-dir", type=Path, default=Path("data"))
    parser.add_argument("--output-dir", type=Path, default=Path("outputs"))
    return parser.parse_args()


def main() -> None:
    args = parse_arguments()
    report = run_analysis(
        training_path=args.data_dir / "training_set_142.csv",
        external_positive_path=args.data_dir / "external_positive_reference_126.csv",
        candidate_path=args.data_dir / "crucian_carp_candidates_50.csv",
        output_dir=args.output_dir,
        config=AnalysisConfig(),
    )
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
