# -*- coding: utf-8 -*-

import os
import json
import argparse
import re
import multiprocessing
from concurrent.futures import ProcessPoolExecutor, as_completed

def parse_fasta_blocks(fa_file):
    """
    Parse FASTA and return list of (header, full_seq)
    不再区分 ':' 前后的序列
    """
    blocks = []
    header = None
    seq = None

    with open(fa_file) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue

            if line.startswith(">"):
                if header and seq:
                    blocks.append((header, seq))
                header = line[1:].strip()
                seq = ""
            else:
                seq += line

        if header and seq:
            blocks.append((header, seq))

    return blocks


def make_json_task(args):
    header, full_seq, outdir = args

    # Extract file prefix (with or without .cif)
    m_file = re.search(r"([^\s,]+?)(?:\.cif)?(?:,|$)", header)
    if not m_file:
        raise ValueError(f"Cannot find file prefix in header:\n{header}")
    file_prefix = os.path.splitext(os.path.basename(m_file.group(1)))[0]

    # Extract id=x (default 0)
    mid = re.search(r"id=(\d+)", header)
    idx = mid.group(1) if mid else "0"

    # basename = file_prefix + _id
    basename = f"{file_prefix}_{idx}"

    data = {
        "name": basename,
        "modelSeeds": [1],
        "sequences": [
            {
                "protein": {
                    "id": ["A"],
                    # 直接写入整条序列
                    "sequence": full_seq,
                    "unpairedMsa": "",
                    "pairedMsa": "",
                    "templates": []
                }
            }
        ],
        "dialect": "alphafold3",
        "version": 1
    }

    out_path = os.path.join(outdir, f"{basename}.json")
    with open(out_path, "w") as f:
        json.dump(data, f, indent=2)

    return out_path


def main():
    parser = argparse.ArgumentParser(
        description="Convert LigandMPNN *.fa to AF3 JSON (parallel)."
    )
    parser.add_argument("fa_file", help="Input .fa file from LigandMPNN")
    parser.add_argument("outdir", help="Output directory")
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    blocks = parse_fasta_blocks(args.fa_file)
    total = len(blocks)

    if total == 0:
        print("No FASTA blocks found. Nothing to process.")
        return

    print(f"Found {total} blocks. Processing all entries.")
    print(f"Using {multiprocessing.cpu_count()} CPUs.")

    tasks = [(header, seq, args.outdir) for (header, seq) in blocks]

    with ProcessPoolExecutor(max_workers=multiprocessing.cpu_count()) as executor:
        future_to_job = {executor.submit(make_json_task, t): t for t in tasks}
        for f in as_completed(future_to_job):
            try:
                out = f.result()
                print(f"Saved: {out}")
            except Exception as e:
                header, _, _ = future_to_job[f]
                print(f"Error in block:\n{header}\n{e}")


if __name__ == "__main__":
    main()
