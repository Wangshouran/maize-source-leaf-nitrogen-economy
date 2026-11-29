#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Pairwise MAFFT mapping of literature-derived RCA residues to maize RCA proteins."""

import argparse
import csv
import shutil
import subprocess
import tempfile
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


def write_fasta(path, records):
    with open(path, "w", encoding="utf-8") as fh:
        for name, seq in records.items():
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i+60] + "\n")


def residue_column(aligned_sequence, position):
    count = 0
    for col, aa in enumerate(aligned_sequence):
        if aa != "-":
            count += 1
            if count == position:
                return col
    raise IndexError(f"Position {position} exceeds sequence length")


def mapped_position(aligned_sequence, column):
    return sum(1 for aa in aligned_sequence[:column+1] if aa != "-")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--maize-fasta", required=True)
    ap.add_argument("--reference-fasta", required=True)
    ap.add_argument("--sites-tsv", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--mafft", default="mafft")
    args = ap.parse_args()

    if shutil.which(args.mafft) is None:
        raise SystemExit(f"MAFFT executable not found: {args.mafft}")

    maize = read_fasta(args.maize_fasta)
    refs = read_fasta(args.reference_fasta)
    outdir = Path(args.outdir)
    aln_dir = outdir / "pairwise_alignments"
    aln_dir.mkdir(parents=True, exist_ok=True)

    output = []
    with open(args.sites_tsv, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    if not rows:
        raise ValueError("Site-mapping table is empty. Add rows before running the alignment audit.")

    for row in rows:
        gene = row["Target_gene"]
        maize_id = row["Maize_protein_ID"]
        ref_id = row["Source_FASTA_ID"]
        if maize_id not in maize:
            raise KeyError(f"Maize protein not found in FASTA: {maize_id}")
        if ref_id not in refs:
            raise KeyError(
                f"Reference protein {ref_id} not found. "
                "FASTA header first token must match Source_FASTA_ID."
            )

        mseq, rseq = maize[maize_id], refs[ref_id]
        m_expected_pos = int(row["Maize_expected_position"])
        r_pos = int(row["Source_position"])
        m_expected_aa = row["Maize_expected_WT"].upper()
        r_expected_aa = row["Source_expected_WT"].upper()

        if not (1 <= m_expected_pos <= len(mseq)):
            raise ValueError(f"{gene}: maize position outside sequence: {m_expected_pos}")
        if not (1 <= r_pos <= len(rseq)):
            raise ValueError(f"{gene}: source position outside sequence: {r_pos}")

        r_observed = rseq[r_pos-1]
        m_observed_direct = mseq[m_expected_pos-1]
        status = "PASS"
        mapped_pos = ""
        mapped_aa = ""

        if r_observed != r_expected_aa:
            status = "SOURCE_WT_MISMATCH"
        elif m_observed_direct != m_expected_aa:
            status = "MAIZE_WT_MISMATCH"

        safe = f"{gene}_{ref_id}_{r_pos}".replace("/", "_")
        pair_fa = aln_dir / f"{safe}.input.fa"
        pair_aln = aln_dir / f"{safe}.aligned.fa"
        write_fasta(pair_fa, {maize_id: mseq, ref_id: rseq})

        proc = subprocess.run(
            [args.mafft, "--auto", "--quiet", str(pair_fa)],
            check=True, capture_output=True, text=True
        )
        pair_aln.write_text(proc.stdout, encoding="utf-8")
        aligned = read_fasta(pair_aln)
        am, ar = aligned[maize_id], aligned[ref_id]

        col = residue_column(ar, r_pos)
        mapped_aa = am[col]
        if mapped_aa == "-":
            status = "MAIZE_GAP_AT_HOMOLOGOUS_SITE"
        else:
            mapped_pos = mapped_position(am, col)
            if mapped_aa != m_expected_aa or mapped_pos != m_expected_pos:
                status = "ALIGNMENT_DOES_NOT_MATCH_CURATED_MAPPING"
            elif status == "PASS":
                status = "PASS"

        output.append({
            "Target_gene": gene,
            "Maize_protein_ID": maize_id,
            "Maize_expected_position": m_expected_pos,
            "Maize_expected_WT": m_expected_aa,
            "Source_species": row["Source_species"],
            "Source_FASTA_ID": ref_id,
            "Source_position": r_pos,
            "Source_expected_WT": r_expected_aa,
            "Source_observed_WT": r_observed,
            "Alignment_mapped_maize_position": mapped_pos,
            "Alignment_mapped_maize_AA": mapped_aa,
            "Status": status,
            "Alignment_file": str(pair_aln),
            "Evidence_note": row.get("Evidence_note", "")
        })

    out_tsv = outdir / "RCA_cross_species_site_mapping_audit.tsv"
    with out_tsv.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(output[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(output)

    print(f"Mapping audit written: {out_tsv}")
    failed = [x for x in output if x["Status"] != "PASS"]
    print(f"Sites: {len(output)}; PASS: {len(output)-len(failed)}; non-PASS: {len(failed)}")
    if failed:
        print("Review non-PASS rows before accepting residue transfer.")


if __name__ == "__main__":
    main()
