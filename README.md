# Maize analysis workflows

This repository contains three independent analysis-code workflows:

- `TGAP_analysis_workflow/`: genotype processing, haplotype association,
  favorable-allele classification, hybrid scoring, and marker selection.
- `PlantCRE_reproducible_workflow/`: transcript/promoter processing, motif
  scanning, sequence-variant scoring, expression estimation, and uORF analysis.
- `RCA_analysis_workflow/`: cross-species residue mapping, variant-sequence
  generation, and structural-metric evaluation.

Only analysis scripts, configuration examples, and generic input templates are
included. Study-specific gene lists, marker tables, candidate sites, raw genotype
and phenotype data, RNA-seq data, reference files, model weights, protein
sequences, and structure files are not distributed.

See the README in each workflow directory for input formats and commands.
