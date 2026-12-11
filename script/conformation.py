#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
calc_CA_distance.py

Usage:
  python calc_CA_distance.py \
      --input_dir /path/to/structures \
      --output_dir /path/to/output \
      --respair R205 R41

Description:
  For each .pdb or .cif file in input_dir:
    - Parse chain and residue numbers from input like "R205" and "R41".
    - Compute CA-CA distance between the two specified residues.
    - Classify as:
        active   : distance > 15 ?
        inactive : distance <= 15 ?
    - Output summary.csv and create symlinks (pointing to the real target files)
      in corresponding subfolders.
"""

import os
import re
import math
import argparse
import pandas as pd
import multiprocessing as mp
from Bio.PDB import MMCIFParser, PDBParser


def parse_chain_res(value):
    """
    Parse residue identifier like 'R205' -> ('R', 205)
    """
    match = re.match(r"^([A-Za-z])(\d+)$", value)
    if not match:
        raise ValueError(f"Invalid residue format: {value}. Expected like R205 or A2.")
    return match.group(1), int(match.group(2))


def get_ca_distance(args):
    filepath, chain1, res1, chain2, res2 = args
    try:
        parser = MMCIFParser(QUIET=True) if filepath.endswith(".cif") else PDBParser(QUIET=True)
        structure = parser.get_structure("s", filepath)

        ca1 = structure[0][chain1][res1]["CA"]
        ca2 = structure[0][chain2][res2]["CA"]

        diff = ca1.coord - ca2.coord
        distance = math.sqrt((diff * diff).sum())
        return os.path.basename(filepath), distance
    except Exception:
        return os.path.basename(filepath), None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input_dir", required=True, help="Folder with .pdb/.cif files")
    parser.add_argument("--output_dir", required=True, help="Output folder")
    parser.add_argument("--respair", nargs=2, required=True,
                        help="Two residues, e.g. R205 R41 or A2 B5")
    parser.add_argument("--threshold", type=float, default=15.0,
                        help="Active/inactive cutoff (?)")
    args = parser.parse_args()

    chain1, res1 = parse_chain_res(args.respair[0])
    chain2, res2 = parse_chain_res(args.respair[1])

    os.makedirs(args.output_dir, exist_ok=True)
    active_dir = os.path.join(args.output_dir, "active")
    inactive_dir = os.path.join(args.output_dir, "inactive")
    os.makedirs(active_dir, exist_ok=True)
    os.makedirs(inactive_dir, exist_ok=True)

    files = [os.path.join(args.input_dir, f)
             for f in os.listdir(args.input_dir)
             if f.endswith(".pdb") or f.endswith(".cif")]

    print(f"Found {len(files)} structure files.")
    n_cpu = mp.cpu_count()
    print(f"Using all available CPUs: {n_cpu}")

    work_args = [(f, chain1, res1, chain2, res2) for f in files]

    with mp.Pool(n_cpu) as pool:
        results = pool.map(get_ca_distance, work_args)

    summary = []
    for fname, dist in results:
        state = None
        if dist is not None:
            state = "active" if dist > args.threshold else "inactive"
            src = os.path.join(args.input_dir, fname)
            dst_folder = active_dir if state == "active" else inactive_dir
            dst_link = os.path.join(dst_folder, fname)
            try:
                if os.path.islink(dst_link) or os.path.exists(dst_link):
                    os.remove(dst_link)
                # Resolve symlink to its real target before linking
                real_src = os.path.realpath(src)
                os.symlink(real_src, dst_link)
            except Exception as e:
                print(f"Warning: cannot create symlink for {fname}: {e}")

        summary.append({
            "file": fname,
            "CA_distance": dist,
            "state": state
        })

    df = pd.DataFrame(summary)
    df.to_csv(os.path.join(args.output_dir, "summary.csv"), index=False)

    print(f"Done. Summary saved to {args.output_dir}/summary.csv")
    print(f"Residues measured: {chain1}{res1} ? {chain2}{res2}")


if __name__ == "__main__":
    main()
