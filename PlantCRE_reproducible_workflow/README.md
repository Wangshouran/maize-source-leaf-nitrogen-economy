# PlantCRE analysis workflow

This directory contains code for transcript selection, promoter/model-input
preparation, motif scanning, sequence-variant scoring, score-scaled expression
estimation, and 5′ UTR uORF identification. Target genes and candidate sites are
provided by the user through input manifests; no study-specific gene list or
regulatory-site sequence is included.

## Input templates

- `input/gene_manifest.template.tsv`: gene name, gene ID, and expected major
  transcript ID. Leave the transcript ID blank if it should be selected from
  the supplied expression quantifications.
- `input/hotspots.template.tsv`: target gene, gene ID, motif/site label,
  promoter-relative start/end, WT sequence, scan mode, mutation limit, and
  deletion-scan flag.
- `input/quant_samples.template.tsv`: sample IDs and Salmon `quant.sf` paths.
- `input/fastq_samples.template.tsv`: sample IDs and FASTQ paths for optional
  Salmon quantification.
- `input/uorf_gene_manifest.template.tsv`: transcript list for uORF analysis.

Copy the templates to the filenames referenced in the configuration files and
fill them with the inputs for the analysis. Reference genome, annotation, cDNA,
motif database, and model weights are external resources and are not included.

## Main analysis

Edit `config.json`, then run:

```bash
pip install -r requirements.txt
bash 02_run_pipeline.sh
```

The pipeline runs the following stages: `select`, `extract`, `fimo`, `scan`,
and `summarize`. Individual stages can also be run with `plantcre_pipeline.py`.

The transcript-selection stage calculates mean TPM across the samples in the
quantification manifest and checks a supplied expected transcript ID when one
is provided. Promoter extraction and model-input construction follow the
coordinates and segment lengths implemented in the script. FIMO scans the
user-supplied motif database. The variant scan uses the supplied hotspot
manifest and configured model.

## uORF analysis

Populate `input/uorf_gene_manifest.tsv` and edit `uorf_config.json`, then run:

```bash
python uorf_analysis.py --config uorf_config.json
```

The script maps the CDS start to spliced transcript coordinates, extracts the
5′ UTR, and identifies ATG-initiated ORFs with in-frame stop codons fully
contained in that UTR.

## Scope

The repository provides analysis algorithms and generic input schemas. It does
not distribute biological datasets, gene lists, motif-site sequences, model
weights, or analysis result tables.
