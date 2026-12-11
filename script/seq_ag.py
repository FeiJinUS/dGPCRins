#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import argparse
from multiprocessing import Pool

def parse_fasta(file_path):
    """Yield (header, seq) pairs."""
    header = None
    seq_lines = []
    with open(file_path, "r") as f:
        for line in f:
            line = line.rstrip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq_lines)
                header = line
                seq_lines = []
            else:
                seq_lines.append(line)
        if header is not None:
            yield header, "".join(seq_lines)


def freq_A_G(seq):
    seq = seq.upper()
    length = len(seq)
    if length == 0:
        return 1.0, 1.0
    A_freq = seq.count("A") / length
    G_freq = seq.count("G") / length
    return A_freq, G_freq


def process_file(args):
    infile, outdir, A_cut, G_cut = args
    basename = os.path.basename(infile)
    outfile = os.path.join(outdir, basename.replace(".fa", "_ag.fa"))

    kept = []
    for header, seq in parse_fasta(infile):
        # 直接用整条序列进行检查
        A_freq, G_freq = freq_A_G(seq)
        if A_freq < A_cut and G_freq < G_cut:
            kept.append((header, seq))

    if kept:
        with open(outfile, "w") as out:
            for h, s in kept:
                out.write(f"{h}\n{s}\n")
        print(f"[OK] {outfile} (kept {len(kept)})")
    else:
        print(f"[SKIP] {basename} no sequences passed.")


def main():
    parser = argparse.ArgumentParser(description="Filter FASTA by A/G frequency.")
    parser.add_argument("input_dir", help="Directory with .fa files")
    parser.add_argument("outdir", help="Output directory")
    parser.add_argument("--A", type=float, default=0.05, help="Maximum A frequency")
    parser.add_argument("--G", type=float, default=0.05, help="Maximum G frequency")
    parser.add_argument("--nproc", type=int, default=os.cpu_count(),
                        help="Number of processes (default: all CPUs)")

    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    tasks = []
    for fname in os.listdir(args.input_dir):
        if fname.endswith(".fa"):
            tasks.append((
                os.path.join(args.input_dir, fname),
                args.outdir,
                args.A,
                args.G
            ))

    print(f"[INFO] Using {args.nproc} processes")

    with Pool(args.nproc) as pool:
        pool.map(process_file, tasks)


if __name__ == "__main__":
    main()
