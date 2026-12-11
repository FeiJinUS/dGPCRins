#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
generate_mutation_combinations.py

This script takes a FASTA file containing equal-length protein sequences
and a list of mutation sites (e.g., "S58 S61 T67 ...").
It generates all possible combinations (2^n) of restoring or not restoring
the specified mutations for each sequence, including the original one.

Output sequences are written to a FASTA file, named as:
  >basename_0   # original sequence
  >basename_1~n # mutation combinations

Parallelized over all available CPU cores by default.
"""

import os
import argparse
from itertools import product
from Bio import SeqIO
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing


def parse_mutations(mutation_list):
    """
    Parse mutations like ["S58", "S61", "T67"] into [(58, 'S'), (61, 'S'), (67, 'T')].
    Positions are 1-based (biological numbering).
    """
    parsed = []
    for m in mutation_list:
        aa = m[0]
        pos = int(m[1:])
        parsed.append((pos, aa))
    return parsed


def generate_combinations(seq, mutations):
    """
    Generate all 2^n combinations of restoring or not restoring the given mutations.
    mutations: [(58, 'S'), (61, 'S'), ...]
    Returns: [(index, sequence_string), ...]
    """
    seq_list = list(seq)
    n = len(mutations)
    combinations = []

    # 2^n binary combinations: 0 = unchanged, 1 = restored
    for i, bits in enumerate(product([0, 1], repeat=n)):
        new_seq = seq_list[:]
        for (bit, (pos, aa)) in zip(bits, mutations):
            if bit == 1:  # restore mutation
                new_seq[pos - 1] = aa
        combinations.append((i, "".join(new_seq)))
    return combinations


def process_record(record, mutations):
    """
    Process a single FASTA record.
    Generate all mutation combinations for the given sequence.
    """
    seq = str(record.seq)
    header = record.id.split()[0]
    combos = generate_combinations(seq, mutations)
    return [(header, idx, seq_str) for idx, seq_str in combos]


def main():
    parser = argparse.ArgumentParser(
        description="Generate all combinations of restored mutations in a FASTA file (parallelized)."
    )
    parser.add_argument("--input", "-i", required=True, help="Input FASTA file")
    parser.add_argument("--output", "-o", required=True, help="Output FASTA file")
    parser.add_argument(
        "--mutations", "-m", nargs="+", required=True,
        help="Mutation sites to restore, e.g. S58 S61 T67 ..."
    )
    parser.add_argument(
        "--threads", "-t", type=int, default=multiprocessing.cpu_count(),
        help="Number of CPU cores to use (default: all available)"
    )
    args = parser.parse_args()

    mutations = parse_mutations(args.mutations)
    records = list(SeqIO.parse(args.input, "fasta"))

    print(f"[INFO] Using {args.threads} CPU cores")
    print(f"[INFO] Generating {2 ** len(mutations)} combinations per sequence")

    all_results = []

    # Parallel processing of sequences
    with ProcessPoolExecutor(max_workers=args.threads) as executor:
        futures = {executor.submit(process_record, r, mutations): r.id for r in records}
        for future in as_completed(futures):
            all_results.extend(future.result())

    # Write all generated sequences to output FASTA
    with open(args.output, "w") as out_f:
        for header, idx, seq_str in all_results:
            out_f.write(f">{header}_{idx}\n{seq_str}\n")

    print(f"[INFO] Done. Output written to: {args.output}")


if __name__ == "__main__":
    main()
