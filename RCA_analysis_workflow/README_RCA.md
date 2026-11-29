# RCA sequence and structure analysis workflow

This workflow provides three analysis steps: cross-species residue mapping,
WT/mutant sequence generation, and structural-metric evaluation. Target
isoforms, candidate substitutions, source-species residue positions, and protein
sequences are supplied by the user. No study-specific IDs or candidate sites
are included.

## Input templates

- `inputs/isoforms.template.tsv`: isoform label, gene name, gene ID, protein ID, and
  expected protein length (optional; leave blank to use the FASTA sequence length).
- `inputs/candidate_variants.template.tsv`: target protein, amino-acid substitution,
  residue position, and optional evidence annotations.
- `inputs/source_sites_for_alignment.template.tsv`: source-species and target-species
  residue positions for alignment-based mapping checks.
- `inputs/proteins.fa`: user-provided target protein sequences.
- `inputs/reference_proteins.fa`: user-provided source-species reference sequences.

Copy the templates to the filenames configured in `rca_config.json`, then fill
them with the target-specific entries. FASTA headers must match the protein IDs
in the corresponding TSV files.

## Step 1. Cross-species residue mapping

```bash
python scripts/01_map_cross_species_sites.py \
  --maize-fasta inputs/proteins.fa \
  --reference-fasta inputs/reference_proteins.fa \
  --sites-tsv inputs/source_sites_for_alignment.tsv \
  --outdir results/alignment_mapping \
  --mafft mafft
```

The script checks source and target WT residues and compares the MAFFT-aligned
position with the curated target position.

## Step 2. Generate WT and mutant sequences

Edit `rca_config.json`, then run:

```bash
python scripts/02_generate_rca_variants.py --config rca_config.json
```

The script validates each target WT residue before applying a single amino-acid
substitution and writes WT/mutant FASTA files for downstream structure prediction.

## Step 3. Evaluate structures

Provide matching WT and mutant PDB files under the configured structure directory,
then run:

```bash
python scripts/03_evaluate_rca_structures.py --config rca_config.json
```

The script reports site/window pLDDT, local Cα RMSD after global Cα fitting,
and the full-length US-align TM-score. The reported TM-score is not a core-only
TM-score. AlphaFold2 structure prediction is an external step; its model settings
are not inferred or fabricated by these scripts.

## Software

Python 3.9+, NumPy, Biopython, MAFFT, and US-align. See `requirements.txt`.
