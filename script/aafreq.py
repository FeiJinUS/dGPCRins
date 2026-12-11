#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
aa_positional_freq_parallel_en.py

Compute position-wise amino acid frequencies from aligned sequences using multiple CPUs.

Usage:
    python aa_positional_freq_parallel_en.py input.fa [--out output.tsv] [--cpu N]

Description:
    - Input: aligned FASTA file (all sequences must be equal length)
    - Output: position-wise amino acid frequency matrix
    - Supports parallel computation using multiple CPUs
"""

import argparse
from collections import Counter
from Bio import SeqIO
from multiprocessing import Pool, cpu_count

def count_chunk(seq_chunk, seq_len):
    """Count amino acid occurrences per position for a chunk of sequences"""
    pos_counts = [Counter() for _ in range(seq_len)]
    for seq in seq_chunk:
        for i, aa in enumerate(seq.upper()):
            pos_counts[i][aa] += 1
    return pos_counts

def merge_counts(counts_list, seq_len):
    """Merge counts from multiple processes"""
    merged = [Counter() for _ in range(seq_len)]
    for pos_counts in counts_list:
        for i in range(seq_len):
            merged[i].update(pos_counts[i])
    return merged

def compute_positional_freq_parallel(fasta_file, n_cpu=None):
    """Compute position-wise amino acid frequency matrix in parallel"""
    sequences = [str(rec.seq).upper() for rec in SeqIO.parse(fasta_file, "fasta")]
    if not sequences:
        raise ValueError("No sequences found in FASTA file.")
    seq_len = len(sequences[0])
    for s in sequences:
        if len(s) != seq_len:
            raise ValueError("All sequences must have the same length.")

    if n_cpu is None:
        n_cpu = cpu_count()

    # Split sequences into chunks for parallel processing
    chunk_size = (len(sequences) + n_cpu - 1) // n_cpu
    chunks = [sequences[i:i+chunk_size] for i in range(0, len(sequences), chunk_size)]

    # Parallel counting
    with Pool(processes=n_cpu) as pool:
        results = pool.starmap(count_chunk, [(chunk, seq_len) for chunk in chunks])

    # Merge results from all processes
    merged_counts = merge_counts(results, seq_len)

    # Get all amino acids appearing in the sequences
    aa_set = sorted(set("".join(sequences)))
    num_seq = len(sequences)

    # Convert counts to frequency matrix
    freq_matrix = []
    for i, counter in enumerate(merged_counts, start=1):
        row = {"pos": i}
        for aa in aa_set:
            row[aa] = counter[aa] / num_seq
        freq_matrix.append(row)

    return freq_matrix, aa_set, num_seq, seq_len

def main():
    parser = argparse.ArgumentParser(description="Compute position-wise amino acid frequencies with parallelization.")
    parser.add_argument("fasta", help="Input aligned FASTA file (.fa/.fasta)")
    parser.add_argument("--out", help="Output TSV file (optional)", default=None)
    parser.add_argument("--cpu", type=int, help="Number of CPUs to use (default=all)", default=None)
    args = parser.parse_args()

    freq_matrix, aa_set, num_seq, seq_len = compute_positional_freq_parallel(args.fasta, args.cpu)
    header = ["pos"] + aa_set

    # Print summary
    print(f"# Number of sequences: {num_seq}")
    print(f"# Sequence length: {seq_len}\n")
    print("\t".join(header))
    for row in freq_matrix:
        print("\t".join([f"{row.get(col, 0.0):.4f}" for col in header]))

    # Save to file if requested
    if args.out:
        with open(args.out, "w") as f:
            f.write("\t".join(header) + "\n")
            for row in freq_matrix:
                f.write("\t".join([f"{row.get(col, 0.0):.4f}" for col in header]) + "\n")
        print(f"\nSaved position-wise frequencies to {args.out}")

if __name__ == "__main__":
    main()
