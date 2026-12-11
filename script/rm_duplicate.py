#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
remove_duplicate_sequence_fasta.py

Usage:
  python remove_duplicate_sequence_fasta.py \
      --input_dir /path/to/fasta_dir \
      --output_dir /path/to/output_dir [--n_cpu 8]

Description:
  For each .fa file in input_dir:
    - Detect duplicated sequences (based on sequence itself).
    - Keep only the first copy per unique sequence.
    - Write a new .fa with the same filename to output_dir.
  A summary log (summary.log) is written to output_dir.
"""

import argparse
from pathlib import Path
from multiprocessing import Pool, cpu_count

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

def process_fasta(fa_path, output_dir):
    """Remove duplicate sequences from a single FASTA file."""
    records = parse_fasta(fa_path)
    total = len(records)

    seen_seqs = {}
    for header, seq in records:
        if seq not in seen_seqs:
            seen_seqs[seq] = header  # Keep first occurrence

    unique = len(seen_seqs)
    removed = total - unique

    # Write cleaned FASTA
    out_path = Path(output_dir) / fa_path.name
    with open(out_path, "w", encoding="ascii", errors="ignore") as f:
        for seq, header in seen_seqs.items():
            f.write(f">{header}\n{seq}\n")

    return f"{fa_path.name}: {total} -> {unique} unique sequences ({removed} removed)", removed

def main(input_dir, output_dir, n_cpu):
    input_dir = Path(input_dir)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    fa_files = sorted(input_dir.glob("*.fa"))
    if not fa_files:
        print(f"No .fa files found in {input_dir}")
        return

    print(f"Found {len(fa_files)} FASTA files, using {n_cpu} CPUs...\n")

    # Parallel processing
    with Pool(processes=n_cpu) as pool:
        results = pool.starmap(process_fasta, [(fa, output_dir) for fa in fa_files])

    # Write summary log
    log_lines = [r[0] for r in results]
    total_removed = sum(r[1] for r in results)
    log_path = output_dir / "summary.log"
    with open(log_path, "w", encoding="ascii", errors="ignore") as f:
        f.write("\n".join(log_lines))
        f.write("\n\nProcessed {} FASTA files, total {} sequences removed.\n".format(len(fa_files), total_removed))

    # Print summary
    for line in log_lines:
        print(line)
    print("\nProcessed {} FASTA files, total {} sequences removed.".format(len(fa_files), total_removed))
    print(f"Summary log written to: {log_path}")
    print("All tasks completed.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Remove duplicate sequences from FASTA files.")
    parser.add_argument("--input_dir", required=True, help="Directory containing input .fa files")
    parser.add_argument("--output_dir", required=True, help="Directory to save cleaned FASTA files")
    parser.add_argument("--n_cpu", type=int, default=cpu_count(), help="Number of CPU cores to use (default: all available)")
    args = parser.parse_args()

    main(args.input_dir, args.output_dir, args.n_cpu)
