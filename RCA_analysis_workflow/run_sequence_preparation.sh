#!/usr/bin/env bash
set -euo pipefail

# Run from the RCA_analysis_workflow directory.
python scripts/02_generate_rca_variants.py --config rca_config.json

echo
echo "WT and mutant FASTA files have been generated in results/AF2_inputs/."
echo "Submit those FASTA files to the AlphaFold2 platform, then save the PDBs"
echo "under results/structures/ using the file names listed in README_RCA.md."
echo
echo "After all PDBs are available, run:"
echo "python scripts/03_evaluate_rca_structures.py --config rca_config.json --structures-dir results/structures --outdir results/structure_metrics --usalign USalign"
