#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
uORF analysis for user-specified transcripts.

Input:
  - reference transcript cDNA FASTA
  - Corresponding GFF3 annotation containing transcript, exon and CDS features

Core workflow:
  1. Retrieve the selected major transcript sequence.
  2. Map the first CDS nucleotide to spliced transcript coordinates using
     exon coordinates and transcript strand.
  3. Extract the mature 5' UTR from the cDNA sequence.
  4. Identify every ATG-initiated ORF with the first in-frame stop codon
     (TAA/TAG/TGA) fully contained within the 5' UTR.
  5. Report 1-based inclusive coordinates relative to the 5' UTR.

No Biopython dependency is required.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote

START_CODON = "ATG"
STOP_CODONS = {"TAA", "TAG", "TGA"}
TRANSCRIPT_FEATURES = {
    "mrna", "transcript", "primary_transcript", "rna"
}
EXON_FEATURES = {"exon"}
UTR5_FEATURES = {
    "five_prime_utr", "5_prime_utr", "5'utr", "5′utr"
}
CDS_FEATURES = {"cds"}


def log(message: str) -> None:
    print(message, flush=True)


def normalize_id(value: str | None) -> str | None:
    """Normalize common GFF3/cDNA transcript ID prefixes."""
    if value is None:
        return None
    value = unquote(str(value)).strip().strip('"')
    for prefix in (
        "transcript:", "transcript-", "rna:", "rna-",
        "mRNA:", "mRNA-", "gene:"
    ):
        if value.startswith(prefix):
            value = value[len(prefix):]
    return value or None


def versionless_id(value: str | None) -> str | None:
    """Remove a terminal .<integer> version suffix for unique fallback matching."""
    value = normalize_id(value)
    if value is None:
        return None
    return re.sub(r"\.\d+$", "", value)


def parse_attributes(text: str) -> dict[str, str]:
    """Parse both GFF3 key=value and common GTF-style key "value" attributes."""
    result = {}
    for item in text.strip().strip(";").split(";"):
        item = item.strip()
        if not item:
            continue
        if "=" in item:
            key, value = item.split("=", 1)
            result[key.strip()] = unquote(value.strip().strip('"'))
        elif " " in item:
            key, value = item.split(" ", 1)
            result[key.strip()] = value.strip().strip('"')
    return result


def parse_parent_ids(attributes: dict[str, str]) -> list[str]:
    """Return transcript-level identifiers for a feature."""
    candidates = []

    # transcript_id is often present in GTF-derived or Gramene annotations.
    if attributes.get("transcript_id"):
        candidates.append(attributes["transcript_id"])

    # Standard GFF3 exon/CDS parent is normally the transcript feature ID.
    if attributes.get("Parent"):
        candidates.extend(attributes["Parent"].split(","))

    if attributes.get("transcript"):
        candidates.append(attributes["transcript"])

    cleaned = []
    for item in candidates:
        item = normalize_id(item)
        if item and item not in cleaned:
            cleaned.append(item)
    return cleaned


def read_gff3(path: Path):
    """
    Parse transcript, exon, 5'UTR and CDS records.

    Returns dictionaries keyed by normalized transcript ID.
    """
    transcripts = {}
    exons = defaultdict(list)
    cds_features = defaultdict(list)
    utr5_features = defaultdict(list)

    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                continue

            seqid, source, feature, start, end, score, strand, phase, attr_text = fields
            feature_lower = feature.lower()
            attributes = parse_attributes(attr_text)

            try:
                start_i, end_i = int(start), int(end)
            except ValueError:
                raise ValueError(
                    f"Invalid GFF3 coordinates at line {line_number}: {line.rstrip()}"
                )

            if start_i < 1 or end_i < start_i:
                raise ValueError(
                    f"Invalid GFF3 interval at line {line_number}: {start_i}-{end_i}"
                )

            if feature_lower in TRANSCRIPT_FEATURES:
                raw_tid = (
                    attributes.get("transcript_id")
                    or attributes.get("ID")
                    or attributes.get("Name")
                )
                tid = normalize_id(raw_tid)
                if not tid:
                    continue

                parent = attributes.get("Parent", "")
                gene_id = attributes.get("gene_id")
                if not gene_id and parent:
                    gene_id = parent.split(",")[0]
                gene_id = normalize_id(gene_id)

                transcripts[tid] = {
                    "transcript_id": tid,
                    "gene_id": gene_id or "",
                    "seqid": seqid,
                    "start": start_i,
                    "end": end_i,
                    "strand": strand,
                    "source": "transcript_feature"
                }
                continue

            if feature_lower not in EXON_FEATURES | CDS_FEATURES | UTR5_FEATURES:
                continue

            parents = parse_parent_ids(attributes)
            if not parents:
                # Some annotations include a transcript_id as an alternative
                # attribute name; parse_parent_ids handles it above.
                continue

            record = {
                "seqid": seqid,
                "start": start_i,
                "end": end_i,
                "strand": strand,
                "phase": phase,
                "feature": feature
            }

            target = (
                exons if feature_lower in EXON_FEATURES
                else cds_features if feature_lower in CDS_FEATURES
                else utr5_features
            )
            for tid in parents:
                target[tid].append(record)

    if not cds_features:
        raise RuntimeError(
            "No CDS features linked to transcript IDs were found in the GFF3. "
            "Check whether CDS Parent/transcript_id attributes identify transcripts."
        )

    return transcripts, exons, cds_features, utr5_features


def read_fasta(path: Path):
    """Read FASTA records using the first whitespace-delimited header token as ID."""
    records = {}
    original_headers = {}
    header = None
    sequence_parts = []

    def save_record():
        if header is None:
            return
        seq = "".join(sequence_parts).upper().replace("U", "T")
        if not seq:
            raise ValueError(f"Empty FASTA sequence for record {header}")
        if header in records:
            raise ValueError(f"Duplicate FASTA identifier: {header}")
        records[header] = seq
        original_headers[header] = header

    with path.open(encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                save_record()
                full_header = line[1:].strip()
                first_token = full_header.split()[0]
                header = normalize_id(first_token)
                sequence_parts = []
            else:
                if header is None:
                    raise ValueError("FASTA sequence encountered before first header")
                sequence_parts.append(line)

    save_record()
    return records, original_headers


def build_id_index(ids):
    """Build exact and versionless indices, rejecting ambiguous aliases."""
    exact = {}
    versionless = defaultdict(list)
    for item in ids:
        norm = normalize_id(item)
        exact[norm] = item
        versionless[versionless_id(norm)].append(item)
    return exact, versionless


def resolve_id(target, exact_index, versionless_index, label):
    target = normalize_id(target)
    if target in exact_index:
        return exact_index[target]

    alias = versionless_id(target)
    hits = versionless_index.get(alias, [])
    if len(hits) == 1:
        log(
            f"WARNING: {label} ID matched by versionless alias: "
            f"{target} -> {hits[0]}"
        )
        return hits[0]
    if len(hits) > 1:
        raise ValueError(
            f"Ambiguous {label} ID {target}; versionless matches: {hits}"
        )
    raise KeyError(f"{label} ID not found: {target}")


def deduplicate_intervals(records):
    seen = set()
    result = []
    for r in records:
        key = (r["start"], r["end"], r["strand"], r["seqid"])
        if key not in seen:
            seen.add(key)
            result.append(r)
    return result


def map_cds_start_to_cdna(
    transcript_id: str,
    transcript_record: dict,
    exon_records: list[dict],
    cds_records: list[dict],
    utr5_records: list[dict],
    cdna_length: int
):
    """
    Map the first translated CDS nucleotide to a 0-based offset in spliced cDNA.

    For + strand, translation begins at the lowest genomic CDS coordinate.
    For - strand, translation begins at the highest genomic CDS coordinate.

    Exons are ordered in transcript 5' -> 3' orientation before calculating
    the spliced transcript offset.
    """
    cds_records = deduplicate_intervals(cds_records)
    exon_records = deduplicate_intervals(exon_records)
    utr5_records = deduplicate_intervals(utr5_records)

    if not cds_records:
        raise ValueError(f"{transcript_id}: no CDS records")

    strands = {
        r["strand"] for r in cds_records + exon_records
        if r.get("strand") in {"+", "-"}
    }
    if transcript_record and transcript_record.get("strand") in {"+", "-"}:
        strand = transcript_record["strand"]
    elif len(strands) == 1:
        strand = next(iter(strands))
    else:
        raise ValueError(
            f"{transcript_id}: cannot determine a unique transcript strand: {strands}"
        )

    seqids = {
        r["seqid"] for r in cds_records + exon_records
        if r.get("seqid")
    }
    if len(seqids) > 1:
        raise ValueError(f"{transcript_id}: features span multiple contigs: {seqids}")

    if strand == "+":
        cds_start_genomic = min(r["start"] for r in cds_records)
    else:
        cds_start_genomic = max(r["end"] for r in cds_records)

    if exon_records:
        # Confirm the CDS initiation coordinate belongs to an annotated exon.
        containing = [
            e for e in exon_records
            if e["start"] <= cds_start_genomic <= e["end"]
        ]
        if not containing:
            raise ValueError(
                f"{transcript_id}: first CDS base {cds_start_genomic} "
                "is not contained in an annotated exon."
            )

        if strand == "+":
            preceding_exons = [
                e for e in exon_records if e["end"] < cds_start_genomic
            ]
            exon = containing[0]
            offset = (
                sum(e["end"] - e["start"] + 1 for e in preceding_exons)
                + cds_start_genomic - exon["start"]
            )
        else:
            preceding_exons = [
                e for e in exon_records if e["start"] > cds_start_genomic
            ]
            exon = containing[0]
            offset = (
                sum(e["end"] - e["start"] + 1 for e in preceding_exons)
                + exon["end"] - cds_start_genomic
            )

        source = "exon_coordinate_mapping"
        exon_total = sum(e["end"] - e["start"] + 1 for e in exon_records)

        if exon_total != cdna_length:
            log(
                f"WARNING: {transcript_id}: summed exon length={exon_total}, "
                f"cDNA FASTA length={cdna_length}. Check annotation/FASTA versions."
            )

        utr5_length_annotated = sum(
            r["end"] - r["start"] + 1 for r in utr5_records
        )
        if utr5_records and utr5_length_annotated != offset:
            log(
                f"WARNING: {transcript_id}: exon-mapped 5'UTR length={offset}, "
                f"GFF3 five_prime_UTR feature length={utr5_length_annotated}. "
                "The exon-mapped CDS offset is retained."
            )

    elif utr5_records:
        # Fallback only when exon features are absent: the spliced 5'UTR
        # annotation directly gives the number of nucleotides before CDS.
        offset = sum(
            r["end"] - r["start"] + 1 for r in utr5_records
        )
        source = "five_prime_UTR_feature_fallback"
        log(
            f"WARNING: {transcript_id}: no exon features found; "
            "5'UTR length was inferred from GFF3 five_prime_UTR features."
        )
    else:
        raise ValueError(
            f"{transcript_id}: neither exon nor five_prime_UTR features are "
            "available to map the CDS start into spliced cDNA."
        )

    if offset < 0 or offset > cdna_length:
        raise ValueError(
            f"{transcript_id}: mapped CDS offset {offset} is outside "
            f"cDNA length {cdna_length}."
        )

    if offset == 0:
        log(
            f"WARNING: {transcript_id}: CDS begins at the first cDNA base; "
            "the annotated 5'UTR is empty."
        )

    return offset, strand, cds_start_genomic, source


def scan_complete_uorfs(utr_sequence: str):
    """
    Scan every ATG and report its first in-frame stop codon.

    ORFs can overlap or be nested. Each ATG is evaluated independently.
    Start and stop codons must both be entirely inside the 5'UTR.
    """
    sequence = utr_sequence.upper()
    complete = []
    incomplete = []

    for start0 in range(0, len(sequence) - 2):
        if sequence[start0:start0 + 3] != START_CODON:
            continue

        stop0 = None
        stop_codon = None

        for pos in range(start0 + 3, len(sequence) - 2, 3):
            codon = sequence[pos:pos + 3]
            if codon in STOP_CODONS:
                stop0 = pos
                stop_codon = codon
                break

        if stop0 is None:
            incomplete.append({
                "uORF_start": start0 + 1,
                "Start_codon": START_CODON,
                "Remaining_UTR_length": len(sequence) - start0,
                "Partial_sequence": sequence[start0:]
            })
            continue

        # 1-based inclusive coordinates, including the complete stop codon.
        start_1 = start0 + 1
        stop_1 = stop0 + 3
        nt_length = stop_1 - start_1 + 1
        orf_sequence = sequence[start0:stop0 + 3]
        peptide_length = (stop0 - start0) // 3

        complete.append({
            "uORF_start": start_1,
            "uORF_stop": stop_1,
            "uORF_length_nt": nt_length,
            "Predicted_peptide_length_aa": peptide_length,
            "uORF_sequence": orf_sequence,
            "Start_codon": START_CODON,
            "Stop_codon": stop_codon
        })

    complete.sort(key=lambda x: (x["uORF_start"], x["uORF_stop"]))
    incomplete.sort(key=lambda x: x["uORF_start"])
    return complete, incomplete


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str]):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore",
            restval=""
        )
        writer.writeheader()
        writer.writerows(rows)


def run(config_path: Path):
    config_path = config_path.resolve()
    config = json.loads(config_path.read_text(encoding="utf-8"))
    config_dir = config_path.parent

    def resolve_path(value):
        p = Path(value)
        return p if p.is_absolute() else config_dir / p

    gff_path = resolve_path(config["gff3"])
    cdna_path = resolve_path(config["cdna_fasta"])
    gene_manifest_path = resolve_path(config["gene_manifest"])
    out_dir = resolve_path(config["output_dir"])
    with gene_manifest_path.open(newline="", encoding="utf-8-sig") as handle:
        genes = list(csv.DictReader(handle, delimiter="\t"))
    if not genes:
        raise ValueError("Gene manifest is empty. Add gene_name, gene_id, transcript_id and optional group rows.")
    required_gene_fields = {"gene_name", "gene_id", "transcript_id"}
    if not required_gene_fields.issubset(genes[0]):
        raise ValueError(f"Gene manifest must contain columns: {sorted(required_gene_fields)}")
    out_dir.mkdir(parents=True, exist_ok=True)

    if not gff_path.is_file():
        raise FileNotFoundError(f"GFF3 file not found: {gff_path}")
    if not cdna_path.is_file():
        raise FileNotFoundError(f"cDNA FASTA not found: {cdna_path}")

    log("[1/4] Reading GFF3 annotation...")
    transcripts, exons, cds_features, utr5_features = read_gff3(gff_path)

    log("[2/4] Reading cDNA FASTA...")
    cdna_records, _ = read_fasta(cdna_path)
    gff_exact, gff_alias = build_id_index(transcripts.keys())
    cdna_exact, cdna_alias = build_id_index(cdna_records.keys())

    all_candidates = []
    all_incomplete = []
    summary_rows = []
    audit_rows = []
    fasta_utr_path = out_dir / "all_5UTR_sequences.fa"
    fasta_uorf_path = out_dir / "all_complete_uORF_sequences.fa"

    with fasta_utr_path.open("w", encoding="utf-8") as utr_fa, \
         fasta_uorf_path.open("w", encoding="utf-8") as uorf_fa:

        for gene in genes:
            gene_name = gene["gene_name"]
            gene_id = gene["gene_id"]
            requested_tid = gene["transcript_id"]
            group = gene.get("group", "")

            log(f"\nProcessing {gene_name} ({requested_tid})")

            gff_tid = resolve_id(
                requested_tid, gff_exact, gff_alias, "GFF3 transcript"
            )
            fasta_tid = resolve_id(
                requested_tid, cdna_exact, cdna_alias, "cDNA FASTA transcript"
            )

            if gff_tid not in cds_features:
                raise KeyError(
                    f"{gene_name}: no CDS features linked to GFF3 transcript {gff_tid}"
                )
            if gff_tid not in exons and gff_tid not in utr5_features:
                raise KeyError(
                    f"{gene_name}: no exon or 5'UTR annotation linked to {gff_tid}"
                )

            transcript_sequence = cdna_records[fasta_tid]
            transcript_record = transcripts.get(gff_tid)

            offset, strand, cds_start_genomic, mapping_source = map_cds_start_to_cdna(
                gff_tid,
                transcript_record,
                exons.get(gff_tid, []),
                cds_features.get(gff_tid, []),
                utr5_features.get(gff_tid, []),
                len(transcript_sequence)
            )

            utr = transcript_sequence[:offset]
            if len(utr) != offset:
                raise RuntimeError(
                    f"{gene_name}: extracted 5'UTR length does not match CDS offset"
                )

            complete, incomplete = scan_complete_uorfs(utr)

            utr_fa.write(
                f">{gene_name}|{gene_id}|{requested_tid}|"
                f"strand={strand}|5UTR_length={len(utr)}\n"
            )
            for i in range(0, len(utr), 60):
                utr_fa.write(utr[i:i + 60] + "\n")

            for index, candidate in enumerate(complete, 1):
                row = {
                    "Gene_name": gene_name,
                    "Gene_ID": gene_id,
                    "Transcript_ID": requested_tid,
                    "5_prime_UTR_length": len(utr),
                    "uORF_index": index,
                    **candidate,
                    "Status": "Complete_uORF"
                }
                all_candidates.append(row)

                uorf_fa.write(
                    f">{gene_name}|{requested_tid}|uORF{index}|"
                    f"start={candidate['uORF_start']}|"
                    f"stop={candidate['uORF_stop']}|"
                    f"peptide_aa={candidate['Predicted_peptide_length_aa']}\n"
                )
                seq = candidate["uORF_sequence"]
                for i in range(0, len(seq), 60):
                    uorf_fa.write(seq[i:i + 60] + "\n")

            for item in incomplete:
                all_incomplete.append({
                    "Gene_name": gene_name,
                    "Gene_ID": gene_id,
                    "Transcript_ID": requested_tid,
                    "5_prime_UTR_length": len(utr),
                    **item,
                    "Status": "ATG_without_in_frame_stop_in_5UTR"
                })

            summary_rows.append({
                "Gene_name": gene_name,
                "Gene_ID": gene_id,
                "Transcript_ID": requested_tid,
                "Group": group,
                "Strand": strand,
                "CDS_start_genomic": cds_start_genomic,
                "CDS_start_cdna_0based": offset,
                "5_prime_UTR_length": len(utr),
                "Complete_uORF_count": len(complete),
                "Incomplete_ATG_count": len(incomplete),
                "uORF_status": (
                    "Complete_uORF_detected" if complete
                    else "No_complete_uORF_detected"
                )
            })

            audit_rows.append({
                "Gene_name": gene_name,
                "Gene_ID_config": gene_id,
                "Transcript_ID_requested": requested_tid,
                "Transcript_ID_GFF3": gff_tid,
                "Transcript_ID_cDNA": fasta_tid,
                "cDNA_length": len(transcript_sequence),
                "GFF3_strand": strand,
                "CDS_start_genomic": cds_start_genomic,
                "CDS_start_cdna_0based": offset,
                "5_prime_UTR_length": len(utr),
                "CDS_offset_mapping_method": mapping_source,
                "Exon_feature_count": len(exons.get(gff_tid, [])),
                "CDS_feature_count": len(cds_features.get(gff_tid, [])),
                "5_prime_UTR_feature_count": len(utr5_features.get(gff_tid, []))
            })

            log(
                f"  strand={strand}; cDNA={len(transcript_sequence)} nt; "
                f"5'UTR={len(utr)} nt; complete uORFs={len(complete)}; "
                f"incomplete ATGs={len(incomplete)}"
            )

    candidate_fields = [
        "Gene_name", "Gene_ID", "Transcript_ID", "5_prime_UTR_length",
        "uORF_index", "uORF_start", "uORF_stop", "uORF_length_nt",
        "Predicted_peptide_length_aa", "uORF_sequence",
        "Start_codon", "Stop_codon", "Status"
    ]
    incomplete_fields = [
        "Gene_name", "Gene_ID", "Transcript_ID", "5_prime_UTR_length",
        "uORF_start", "Start_codon", "Remaining_UTR_length",
        "Partial_sequence", "Status"
    ]
    summary_fields = [
        "Gene_name", "Gene_ID", "Transcript_ID", "Group", "Strand",
        "CDS_start_genomic", "CDS_start_cdna_0based", "5_prime_UTR_length",
        "Complete_uORF_count", "Incomplete_ATG_count", "uORF_status"
    ]
    audit_fields = [
        "Gene_name", "Gene_ID_config", "Transcript_ID_requested",
        "Transcript_ID_GFF3", "Transcript_ID_cDNA", "cDNA_length",
        "GFF3_strand", "CDS_start_genomic", "CDS_start_cdna_0based",
        "5_prime_UTR_length", "CDS_offset_mapping_method",
        "Exon_feature_count", "CDS_feature_count", "5_prime_UTR_feature_count"
    ]

    write_tsv(out_dir / "all_complete_uORFs.tsv", all_candidates, candidate_fields)
    write_tsv(out_dir / "ATG_without_in_frame_stop.tsv", all_incomplete, incomplete_fields)
    write_tsv(out_dir / "uORF_summary.tsv", summary_rows, summary_fields)
    write_tsv(out_dir / "transcript_CDS_mapping_audit.tsv", audit_rows, audit_fields)

    group_values = sorted({r.get("Group", "") for r in summary_rows if r.get("Group", "")})
    for group in group_values:
        safe_group = re.sub(r"[^A-Za-z0-9_.-]+", "_", group)
        group_rows = [r for r in summary_rows if r.get("Group", "") == group]
        write_tsv(
            out_dir / f"uORF_summary_{safe_group}.tsv",
            group_rows,
            summary_fields
        )

    log("\nAnalysis completed.")
    log(f"Output directory: {out_dir}")
    log("Main outputs:")
    for filename in (
        "uORF_summary.tsv",
        "transcript_CDS_mapping_audit.tsv",
        "all_5UTR_sequences.fa",
        "all_complete_uORF_sequences.fa"
    ):
        log(f"  {out_dir / filename}")


def main():
    parser = argparse.ArgumentParser(
        description="Extract 5'UTRs and identify complete ATG-initiated uORFs."
    )
    parser.add_argument(
        "--config",
        default="uorf_config.json",
        help="JSON configuration file (default: uorf_config.json)"
    )
    args = parser.parse_args()
    run(Path(args.config))


if __name__ == "__main__":
    main()
