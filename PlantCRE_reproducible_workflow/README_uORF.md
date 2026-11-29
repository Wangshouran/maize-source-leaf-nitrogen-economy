# uORF analysis

Populate `input/uorf_gene_manifest.tsv` using
`input/uorf_gene_manifest.template.tsv`, then set the reference GFF3, transcript
cDNA FASTA, and output directory in `uorf_config.json`.

Run:

```bash
python uorf_analysis.py --config uorf_config.json
```

The algorithm maps the first CDS nucleotide to spliced transcript coordinates,
extracts the mature 5′ UTR, and identifies ATG-initiated ORFs with the first
in-frame stop codon fully contained within the 5′ UTR. Coordinates are reported
relative to the 5′ UTR.
