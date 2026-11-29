#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Validate mapped maize RCA sites and generate WT/mutant FASTA inputs for AlphaFold2."""

import argparse
import csv
import json
import re
from pathlib import Path


def read_fasta(path):
    records = {}
    name = None
    chunks = []
    def save():
        if name is not None:
            if name in records:
                raise ValueError(f"Duplicate FASTA ID: {name}")
            records[name] = "".join(chunks).replace(" ", "").upper()
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                save()
                name = line[1:].split()[0]
                chunks = []
            else:
                if name is None:
                    raise ValueError("Sequence before FASTA header")
                chunks.append(line)
    save()
    return records


def write_fasta(path, name, seq):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        fh.write(f">{name}\n")
        for i in range(0, len(seq), 60):
            fh.write(seq[i:i+60] + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--protein-fasta", default=None)
    ap.add_argument("--variants", default=None)
    ap.add_argument("--outdir", default=None)
    args = ap.parse_args()

    config_path = Path(args.config).resolve()
    config = json.loads(config_path.read_text(encoding="utf-8"))
    base = config_path.parent

    def resolve(v):
        p = Path(v)
        return p if p.is_absolute() else base / p

    protein_fasta = Path(args.protein_fasta).resolve() if args.protein_fasta else resolve(config["protein_fasta"])
    variants_tsv = Path(args.variants).resolve() if args.variants else resolve(config["variants_tsv"])
    outdir = Path(args.outdir).resolve() if args.outdir else resolve(config["af2_input_dir"])
    outdir.mkdir(parents=True, exist_ok=True)

    proteins = read_fasta(protein_fasta)
    isoforms_path = resolve(config["isoforms_tsv"])
    with isoforms_path.open(newline="", encoding="utf-8") as fh:
        isoform_rows = list(csv.DictReader(fh, delimiter="\t"))
    if not isoform_rows:
        raise ValueError("Isoform template is empty. Add isoform rows before generating variants.")
    isoforms = {x["protein_id"]: x for x in isoform_rows}

    with open(variants_tsv, newline="", encoding="utf-8") as fh:
        variants = list(csv.DictReader(fh, delimiter="\t"))

    if not variants:
        raise ValueError("Candidate-variant table is empty. Add variant rows before generating mutant sequences.")

    # Export WT sequences first and retain a manifest.
    manifest = []
    for protein_id, iso in isoforms.items():
        if protein_id not in proteins:
            raise KeyError(f"Protein ID not found in target protein FASTA: {protein_id}")
        seq = proteins[protein_id]
        expected_len = int(iso["expected_length_aa"]) if iso.get("expected_length_aa", "").strip() else len(seq)
        if len(seq) != expected_len:
            raise ValueError(
                f"{iso['gene_name']} ({protein_id}) length={len(seq)}, "
                f"expected={expected_len}. Check the supplied protein FASTA."
            )
        write_fasta(outdir / f"{iso['label']}_WT.fa", f"{iso['label']}_WT", seq)
        manifest.append({
            "Gene_name": iso["gene_name"],
            "Gene_ID": iso["gene_id"],
            "Protein_ID": protein_id,
            "Model_name": f"{iso['label']}_WT",
            "Variant": "WT",
            "Position_1based": "",
            "WT_AA": "",
            "Mutant_AA": "",
            "Sequence_length_aa": len(seq),
            "FASTA_file": str(outdir / f"{iso['label']}_WT.fa"),
            "Status": "PASS"
        })

    for row in variants:
        protein_id = row["Protein_ID"]
        if protein_id not in proteins:
            raise KeyError(f"Variant target protein missing: {protein_id}")
        if protein_id not in isoforms:
            raise ValueError(f"Variant protein not listed in config isoforms: {protein_id}")

        seq = proteins[protein_id]
        pos = int(row["Position_1based"])
        wt = row["WT_AA"].upper()
        alt = row["Mutant_AA"].upper()
        variant = row["Variant"].strip()

        match = re.fullmatch(r"([A-Z])(\d+)([A-Z])", variant)
        if not match:
            raise ValueError(f"Invalid variant notation: {variant}")
        v_wt, v_pos, v_alt = match.groups()
        if (v_wt, int(v_pos), v_alt) != (wt, pos, alt):
            raise ValueError(f"Variant string and columns disagree: {variant}")
        if not (1 <= pos <= len(seq)):
            raise ValueError(f"{variant}: position outside protein sequence")
        observed = seq[pos-1]
        if observed != wt:
            raise ValueError(
                f"{row['Gene_name']} {variant}: expected WT {wt} at {pos}, "
                f"but target protein has {observed}. No mutant sequence was generated."
            )
        if alt == wt:
            raise ValueError(f"{variant}: mutant residue equals WT residue")

        mutant_seq = seq[:pos-1] + alt + seq[pos:]
        iso = isoforms[protein_id]
        model_name = f"{iso['label']}_{variant}"
        fasta_path = outdir / f"{model_name}.fa"
        write_fasta(fasta_path, model_name, mutant_seq)

        manifest.append({
            "Gene_name": row["Gene_name"],
            "Gene_ID": row["Gene_ID"],
            "Protein_ID": protein_id,
            "Model_name": model_name,
            "Variant": variant,
            "Position_1based": pos,
            "WT_AA": wt,
            "Mutant_AA": alt,
            "Sequence_length_aa": len(mutant_seq),
            "FASTA_file": str(fasta_path),
            "Status": "PASS"
        })

    combined = outdir / "all_RCA_WT_and_mutant_sequences.fa"
    with combined.open("w", encoding="utf-8") as out:
        for row in manifest:
            seq = read_fasta(row["FASTA_file"])
            name, sequence = next(iter(seq.items()))
            out.write(f">{name}\n")
            for i in range(0, len(sequence), 60):
                out.write(sequence[i:i+60] + "\n")

    report = outdir / "RCA_variant_sequence_manifest.tsv"
    with report.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(manifest[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(manifest)

    print(f"Generated {len(manifest)} WT/mutant FASTA files in {outdir}")
    print(f"Combined FASTA: {combined}")
    print(f"Validation manifest: {report}")
    print("All target WT residues and protein lengths passed validation.")


if __name__ == "__main__":
    main()
