# TGAP analysis workflow

This directory contains the code for genotype processing, CDS variant assignment,
haplotype construction, phenotype association, favorable-allele classification,
pairwise hybrid scoring, and diagnostic marker selection.

## Analysis procedure

1. Read a user-supplied gene library and assign each gene to a functional module.
2. Map annotated CDS intervals from the reference GFF3.
3. Extract biallelic SNP genotypes from the VCF and normalize REF/ALT against the
   reference genome; invert genotype allele indices when REF/ALT is swapped.
4. Retain the VCF-native variant order when constructing exact genotype patterns
   and gene haplotypes.
5. Define common haplotypes using the frequency and sample-count
   thresholds defined in the pipeline script.
6. Match genotype samples to phenotype records using the sample-audit table.
7. Perform one-way ANOVA for each eligible haplotype-trait comparison and apply
   global Benjamini-Hochberg FDR correction across association records.
8. Define favorable haplotypes by the OR rule: any positive effect passing the
   global FDR threshold is sufficient. Negative significant effects are retained
   as trade-offs and do not veto favorable status.
9. Construct F/N/U/NO_QC functional-allele matrices and calculate pairwise TGAP
   scores using `0.60*Q + 0.25*G + 0.15*D`.
10. Search minimum one-, two-, then three-marker combinations for full
    discrimination where the candidate set is within the pipeline search limit.

The six module labels used by this analysis are `ETC`, `PS-LH`, `Carbon`,
`N_recycling`, `AA`, and `TOR_SnRK1`. Module membership is read from the input
gene library; no gene list or module counts are bundled.

## Files

- `scripts/tgap_pipeline.py`: analysis pipeline.
- `scripts/check_inputs.py`: input-file check.
- `input/templates/`: header-only input templates.
- `config.json`: local input/output path configuration.
- `config.cluster.example.json`: generic cluster path example.

## Inputs

Prepare the files listed in `input/README_INPUTS.md`, then update `config.json`.
The gene library must contain `Gene_ID` and `Module`; use the six module labels
listed above. Other input schemas are described in the input guide.

## Run

```bash
python -m pip install -r requirements.txt
bash 01_check_inputs.sh
bash 02_run_pipeline.sh
```

Or provide another configuration file:

```bash
bash 02_run_pipeline.sh config.cluster.example.json
```

Outputs are written to the configured output directory. The pipeline does not
overwrite a non-empty output directory.

## Notes

- Input sample counts and gene-library size are read from the supplied files.
- The association procedure does not correct for population structure or kinship.
- Genes with more informative candidate loci than the configured search limit are
  flagged rather than exhaustively enumerated by the one-to-three-marker search.
- Full runs require the user's own genotype, phenotype, reference, and annotation
  files. They are not distributed in this repository.
