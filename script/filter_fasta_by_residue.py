#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import argparse
from multiprocessing import Pool, cpu_count


def parse_fasta(fp):
    header, seq = None, []
    for line in fp:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header:
                yield header, "".join(seq)
            header, seq = line, []
        else:
            seq.append(line)
    if header:
        yield header, "".join(seq)


def check_sequence(seq, chain_idx, positions, aa_types):
    chains = seq.split(":")
    if chain_idx >= len(chains):
        return False

    chain = chains[chain_idx]

    for pos, aa in zip(positions, aa_types):
        if pos - 1 >= len(chain):
            return False
        if chain[pos - 1] != aa:
            return False
    return True


def process_one(args):
    in_file, out_file, chain_idx, positions, aa_types = args

    kept, total = 0, 0

    with open(in_file) as f, open(out_file, "w") as out:
        for header, seq in parse_fasta(f):
            total += 1
            if check_sequence(seq, chain_idx, positions, aa_types):
                out.write(header + "\n")
                out.write(seq + "\n")
                kept += 1

    return f"{os.path.basename(in_file)}: {kept}/{total}"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input_dir", required=True)
    parser.add_argument("--out_dir", required=True)
    parser.add_argument("--chain", type=int, required=True)
    parser.add_argument("--positions", required=True)
    parser.add_argument("--types", required=True)
    parser.add_argument("--nproc", type=int, default=cpu_count())

    args = parser.parse_args()

    positions = list(map(int, args.positions.split(",")))
    aa_types = args.types.split(",")

    os.makedirs(args.out_dir, exist_ok=True)

    fa_files = [f for f in os.listdir(args.input_dir) if f.endswith(".fa")]

    jobs = []
    for fa in fa_files:
        jobs.append((
            os.path.join(args.input_dir, fa),
            os.path.join(args.out_dir, fa),
            args.chain,
            positions,
            aa_types
        ))

    print(f"Using {args.nproc} CPUs for {len(jobs)} files")

    with Pool(args.nproc) as p:
        results = p.map(process_one, jobs)

    for r in results:
        print(r)


if __name__ == "__main__":
    main()
    