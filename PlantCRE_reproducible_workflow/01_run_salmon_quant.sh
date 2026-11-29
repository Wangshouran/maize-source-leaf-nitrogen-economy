#!/usr/bin/env bash
set -euo pipefail
TRANSCRIPTOME="${TRANSCRIPTOME:-data/transcripts.fa}"
FASTQ_MANIFEST="${FASTQ_MANIFEST:-input/fastq_samples.tsv}"
INDEX="${INDEX:-results/salmon_index}"
OUTDIR="${OUTDIR:-results/salmon}"
QUANT_MANIFEST="${QUANT_MANIFEST:-input/quant_samples.tsv}"
THREADS="${THREADS:-12}"
command -v salmon >/dev/null
[[ -s "$TRANSCRIPTOME" && -s "$FASTQ_MANIFEST" ]]
mkdir -p "$(dirname "$INDEX")" "$OUTDIR" "$(dirname "$QUANT_MANIFEST")"
[[ -s "${INDEX}/versionInfo.json" ]] || salmon index -t "$TRANSCRIPTOME" -i "$INDEX"
printf "sample_id\tquant_sf\n" > "$QUANT_MANIFEST"
while IFS=$'\t' read -r sample_id r1 r2; do
  [[ -z "${sample_id:-}" || "$sample_id" == "sample_id" ]] && continue
  sample_out="${OUTDIR}/${sample_id}"
  mkdir -p "$sample_out"
  if [[ -n "${r2:-}" && "$r2" != "NA" ]]; then
    salmon quant -i "$INDEX" -l A -1 "$r1" -2 "$r2" -p "$THREADS" -o "$sample_out"
  else
    salmon quant -i "$INDEX" -l A -r "$r1" -p "$THREADS" -o "$sample_out"
  fi
  printf "%s\t%s\n" "$sample_id" "${sample_out}/quant.sf" >> "$QUANT_MANIFEST"
done < "$FASTQ_MANIFEST"
echo "Salmon quantification complete: $QUANT_MANIFEST"
