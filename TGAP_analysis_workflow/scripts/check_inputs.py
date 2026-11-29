#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Check all configured TGAP input paths before starting the full analysis."""

import argparse
import json
from pathlib import Path
import sys


def resolve(value, root):
    p = Path(str(value)).expanduser()
    return p.resolve() if p.is_absolute() else (root / p).resolve()


def main():
    parser = argparse.ArgumentParser(description="Check TGAP input files")
    parser.add_argument("--config", default=str(Path(__file__).resolve().parent.parent / "config.json"))
    args = parser.parse_args()

    config_path = Path(args.config).expanduser().resolve()
    if not config_path.is_file():
        print(f"[MISSING] config: {config_path}")
        return 2

    cfg = json.loads(config_path.read_text(encoding="utf-8"))
    base = config_path.parent
    root = resolve(cfg.get("project_root", "."), base)
    inp = cfg.get("inputs", {})
    keys = [
        ("gene_library", "gene library"),
        ("gff3", "reference GFF3"),
        ("reference_fasta", "reference genome FASTA"),
        ("raw_vcf", "genotype VCF"),
        ("phenotype_file", "matched phenotype table"),
        ("sample_audit_file", "sample ID audit table")
    ]
    missing = []
    print(f"Config: {config_path}")
    print(f"Project root: {root}")
    for key, label in keys:
        value = inp.get(key)
        if not value:
            print(f"[MISSING] {label}: config key '{key}' is empty")
            missing.append(label)
            continue
        path = resolve(value, root)
        if path.is_file():
            print(f"[OK] {label}: {path} ({path.stat().st_size:,} bytes)")
        else:
            print(f"[MISSING] {label}: {path}")
            missing.append(label)

    fai_value = inp.get("reference_fai") or (
        str(resolve(inp.get("reference_fasta", ""), root)) + ".fai"
    )
    fai_path = resolve(fai_value, root)
    if fai_path.is_file():
        print(f"[OK] reference FASTA index: {fai_path} ({fai_path.stat().st_size:,} bytes)")
    else:
        print(f"[MISSING] reference FASTA index: {fai_path}")
        missing.append("reference FASTA index")

    out = resolve(cfg.get("output_dir", "results/tgap_analysis"), root)
    print(f"Output directory: {out}")
    if out.exists() and any(out.iterdir()):
        print("[WARNING] Output directory is non-empty; pipeline will refuse to overwrite it.")
    elif out.exists():
        print("[OK] Output directory exists and is empty.")
    else:
        print("[OK] Output directory will be created.")

    if missing:
        print(f"\nInput check FAILED: {len(missing)} required file(s) missing.")
        return 1
    print("\nInput check PASSED. You can start the pipeline.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
