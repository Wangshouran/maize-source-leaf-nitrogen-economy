#!/usr/bin/env bash
set -euo pipefail
CONFIG="${CONFIG:-config.json}"
PYTHON="${PYTHON:-python}"
"$PYTHON" plantcre_pipeline.py select --config "$CONFIG"
"$PYTHON" plantcre_pipeline.py extract --config "$CONFIG"
"$PYTHON" plantcre_pipeline.py fimo --config "$CONFIG"
"$PYTHON" plantcre_pipeline.py scan --config "$CONFIG"
"$PYTHON" plantcre_pipeline.py summarize --config "$CONFIG"
echo "PlantCRE workflow completed."
