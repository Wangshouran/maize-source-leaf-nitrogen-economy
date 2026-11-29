#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Evaluate AlphaFold2 RCA WT/mutant PDBs using pLDDT, local RMSD and US-align."""

import argparse
import csv
import json
import math
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa


def parse_first_chain(pdb_path):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure(Path(pdb_path).stem, str(pdb_path))
    model = next(structure.get_models())
    chains = []
    for chain in model:
        residues = []
        for residue in chain:
            if not is_aa(residue, standard=True) or not residue.has_id("CA"):
                continue
            ca = residue["CA"]
            residues.append({
                "residue_id": residue.id[1],
                "resname": residue.resname,
                "coord": np.asarray(ca.coord, dtype=float),
                "bfactor": float(ca.bfactor)
            })
        if residues:
            chains.append((chain.id, residues))
    if not chains:
        raise ValueError(f"No protein C-alpha atoms found in {pdb_path}")
    return max(chains, key=lambda x: len(x[1]))


def kabsch_align(moving, fixed):
    """Return moving coordinates optimally superimposed onto fixed coordinates."""
    p = np.asarray(moving, dtype=float)
    q = np.asarray(fixed, dtype=float)
    p_center = p.mean(axis=0)
    q_center = q.mean(axis=0)
    p0 = p - p_center
    q0 = q - q_center
    covariance = p0.T @ q0
    u, s, vt = np.linalg.svd(covariance)
    d = np.linalg.det(u @ vt)
    correction = np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0])
    rotation = u @ correction @ vt
    return (p0 @ rotation) + q_center


def parse_tmscore(text):
    matches = re.findall(r"TM-score\s*=\s*([0-9]*\.?[0-9]+)", text)
    if not matches:
        return ""
    # US-align commonly prints two normalizations; retain the first value.
    return float(matches[0])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--structures-dir", default=None)
    ap.add_argument("--outdir", default=None)
    ap.add_argument("--usalign", default=None)
    args = ap.parse_args()

    config_path = Path(args.config).resolve()
    config = json.loads(config_path.read_text(encoding="utf-8"))
    base = config_path.parent

    def resolve(v):
        p = Path(v)
        return p if p.is_absolute() else base / p

    structures_dir = Path(args.structures_dir).resolve() if args.structures_dir else resolve(config["structures_dir"])
    outdir = Path(args.outdir).resolve() if args.outdir else resolve(config["results_dir"]) / "structure_metrics"
    outdir.mkdir(parents=True, exist_ok=True)
    usalign = args.usalign or config.get("usalign_executable", "USalign")
    usalign_path = shutil.which(usalign)

    window = int(config.get("local_rmsd_window", 5))
    variants_path = resolve(config["variants_tsv"])
    with variants_path.open(newline="", encoding="utf-8") as fh:
        variants = list(csv.DictReader(fh, delimiter="\t"))
    isoforms_path = resolve(config["isoforms_tsv"])
    with isoforms_path.open(newline="", encoding="utf-8") as fh:
        isoforms = list(csv.DictReader(fh, delimiter="\t"))
    if not isoforms:
        raise ValueError("Isoform template is empty. Add isoform rows before structure evaluation.")
    if not variants:
        raise ValueError("Candidate-variant table is empty. Add variant rows before structure evaluation.")

    results = []
    for iso in isoforms:
        label = iso["label"]
        protein_id = iso["protein_id"]
        wt_pdb = structures_dir / f"{label}_WT.pdb"

        if not wt_pdb.is_file():
            print(f"WARNING: missing WT PDB: {wt_pdb}")
            continue

        wt_chain, wt_residues = parse_first_chain(wt_pdb)
        wt_by_index = {i+1: r for i, r in enumerate(wt_residues)}

        gene_variants = [r for r in variants if r["Protein_ID"] == protein_id]
        for row in gene_variants:
            variant = row["Variant"]
            pos = int(row["Position_1based"])
            model_name = f"{label}_{variant}"
            mutant_pdb = structures_dir / f"{model_name}.pdb"

            if not mutant_pdb.is_file():
                print(f"WARNING: missing mutant PDB: {mutant_pdb}")
                results.append({
                    "Gene_name": row["Gene_name"],
                    "Protein_ID": protein_id,
                    "Variant": variant,
                    "WT_pLDDT_site": "",
                    "Mutant_pLDDT_site": "",
                    "WT_pLDDT_pm5_mean": "",
                    "Mutant_pLDDT_pm5_mean": "",
                    "Local_RMSD_pm5_A_after_global_CA_fit": "",
                    "USalign_TMscore_full_length": "",
                    "WT_PDB": str(wt_pdb),
                    "Mutant_PDB": str(mutant_pdb),
                    "Status": "MISSING_MUTANT_PDB"
                })
                continue

            mut_chain, mut_residues = parse_first_chain(mutant_pdb)
            mut_by_index = {i+1: r for i, r in enumerate(mut_residues)}

            if len(wt_residues) != len(mut_residues):
                status = "RESIDUE_COUNT_MISMATCH"
                local_rmsd = ""
            elif pos not in wt_by_index or pos not in mut_by_index:
                status = "TARGET_POSITION_NOT_IN_PDB"
                local_rmsd = ""
            else:
                common = sorted(set(wt_by_index) & set(mut_by_index))
                fixed = np.array([wt_by_index[i]["coord"] for i in common])
                moving = np.array([mut_by_index[i]["coord"] for i in common])
                moved_aligned = kabsch_align(moving, fixed)
                aligned_lookup = {idx: moved_aligned[j] for j, idx in enumerate(common)}
                lo = max(1, pos-window)
                hi = min(len(common), pos+window)
                selected = [i for i in range(lo, hi+1) if i in aligned_lookup]
                squared = [
                    np.sum((aligned_lookup[i] - wt_by_index[i]["coord"])**2)
                    for i in selected
                ]
                local_rmsd = math.sqrt(float(np.mean(squared))) if squared else ""
                status = "PASS"

            lo = max(1, pos-window)
            hi = min(len(wt_residues), pos+window)
            window_indices = list(range(lo, hi+1))
            wt_site = wt_by_index.get(pos, {}).get("bfactor", "")
            mut_site = mut_by_index.get(pos, {}).get("bfactor", "")
            wt_window = [wt_by_index[i]["bfactor"] for i in window_indices if i in wt_by_index]
            mut_window = [mut_by_index[i]["bfactor"] for i in window_indices if i in mut_by_index]
            wt_mean = float(np.mean(wt_window)) if wt_window else ""
            mut_mean = float(np.mean(mut_window)) if mut_window else ""

            tm = ""
            if usalign_path:
                proc = subprocess.run(
                    [usalign_path, str(wt_pdb), str(mutant_pdb), "-mol", "prot"],
                    capture_output=True, text=True
                )
                if proc.returncode == 0:
                    try:
                        tm = parse_tmscore(proc.stdout + "\n" + proc.stderr)
                    except Exception:
                        tm = ""
                else:
                    status = status + ";USALIGN_FAILED"
            else:
                status = status + ";USALIGN_NOT_FOUND"

            results.append({
                "Gene_name": row["Gene_name"],
                "Protein_ID": protein_id,
                "Variant": variant,
                "WT_pLDDT_site": wt_site,
                "Mutant_pLDDT_site": mut_site,
                "WT_pLDDT_pm5_mean": wt_mean,
                "Mutant_pLDDT_pm5_mean": mut_mean,
                "Local_RMSD_pm5_A_after_global_CA_fit": local_rmsd,
                "USalign_TMscore_full_length": tm,
                "WT_PDB": str(wt_pdb),
                "Mutant_PDB": str(mutant_pdb),
                "Status": status
            })

    out_tsv = outdir / "RCA_WT_mutant_structural_metrics.tsv"
    fields = [
        "Gene_name","Protein_ID","Variant","WT_pLDDT_site","Mutant_pLDDT_site",
        "WT_pLDDT_pm5_mean","Mutant_pLDDT_pm5_mean",
        "Local_RMSD_pm5_A_after_global_CA_fit",
        "USalign_TMscore_full_length","WT_PDB","Mutant_PDB","Status"
    ]
    with out_tsv.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(results)

    print(f"Structural metrics written: {out_tsv}")
    print(f"Evaluated variants: {len(results)}")
    print("Note: TM-score here is full-length US-align TM-score, not a core-trimmed score.")


if __name__ == "__main__":
    main()
