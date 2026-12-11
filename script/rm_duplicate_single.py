#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
remove_duplicate_sequence_fasta_single.py

Usage:
  python remove_duplicate_sequence_fasta_single.py \
      --input_fa input.fa \
      --output_fa output.fa

Description:
  Remove duplicate sequences from a single FASTA file:
    - Detect duplicated sequences (based on sequence content).
    - Keep only the first copy per unique sequence.
    - Write the cleaned FASTA to output_fa.
  Print summary to console.
"""

import argparse
from pathlib import Path


def parse_fasta(fa_path):
    """Parse FASTA file into list of (header, sequence)."""
    records = []
    header, seq = None, []
    with open(fa_path, "r", encoding="ascii", errors="ignore") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header:
                    records.append((header, "".join(seq)))
                header = line[1:]
                seq = []
            else:
                seq.append(line)
        if header:
            records.append((header, "".join(seq)))
    return records


def remove_duplicates(input_fa, output_fa):
    """Remove duplicate sequences from a single FASTA file."""
    records = parse_fasta(input_fa)
    total = len(records)

    seen_seqs = {}
    for header, seq in records:
        if seq not in seen_seqs:
            seen_seqs[seq] = header  # keep first occurrence

    unique = len(seen_seqs)
    removed = total - unique

    with open(output_fa, "w", encoding="ascii", errors="ignore") as f:
        for seq, header in seen_seqs.items():
            f.write(f">{header}\n{seq}\n")

    print(f"\n{Path(input_fa).name}: {total} -> {unique} unique sequences ({removed} removed)")
    print(f"Cleaned FASTA written to: {output_fa}")


def main():
    parser = argparse.ArgumentParser(description="Remove duplicate sequences from a single FASTA file.")
    parser.add_argument("--input_fa", required=True, help="Path to input FASTA file")
    parser.add_argument("--output_fa", required=True, help="Path to output FASTA file")
    args = parser.parse_args()

    remove_duplicates(args.input_fa, args.output_fa)


if __name__ == "__main__":
    main()
