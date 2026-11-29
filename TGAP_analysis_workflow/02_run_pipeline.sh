#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
CONFIG="${1:-config.json}"
python scripts/check_inputs.py --config "$CONFIG"
python scripts/tgap_pipeline.py --config "$CONFIG"
