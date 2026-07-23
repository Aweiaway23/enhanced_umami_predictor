#!/usr/bin/env bash
set -euo pipefail
python -m pip install -e .
python run_analysis.py --data-dir data --output-dir outputs
