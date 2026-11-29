# TGAP input files

The repository contains header-only templates. Add your own input data and set
their paths in `config.json`. No gene list, genotype data, phenotype data, or
reference files are distributed here.

| Config key | Expected input | Required fields / format |
|---|---|---|
| `gene_library` | Tab-separated gene library | `Gene_ID`, `Module` |
| `gff3` | Reference GFF3 annotation | Standard 9-column GFF3 |
| `reference_fasta` | Matching reference genome FASTA | FASTA |
| `reference_fai` | FASTA index | Matching `.fai`; may be generated separately |
| `raw_vcf` | Genotype VCF | bgzip-compressed VCF with `GT` FORMAT values |
| `phenotype_file` | Phenotype table | `VCF_ID` plus one or more numeric trait columns |
| `sample_audit_file` | Sample-ID mapping table | `VCF_ID`, `Normalized_ID`, `Status` |

## Gene library

Use `templates/gene_library.template.tsv` as the header template. The required
module labels are:

- `ETC`
- `PS-LH`
- `Carbon`
- `N_recycling`
- `AA`
- `TOR_SnRK1`

Each `Gene_ID` should occur once. The reference FASTA and GFF3 must use the same
genome assembly. The FASTA index must match the FASTA.

## Phenotype and sample audit

The phenotype table must have one row per VCF sample identifier in `VCF_ID` and
may contain multiple numeric traits. The sample-audit table maps VCF sample IDs
to phenotype accession IDs; set `Status` to `MATCHED` for records to be included.

The number of genes and samples is inferred from the supplied files. No fixed
cohort size or candidate-gene list is embedded in the public workflow.
