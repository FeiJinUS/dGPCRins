#!/usr/bin/env python3
# -*- coding: ascii -*-

"""
mpnn_fasta_to_af3_json_parallel.py

Convert multi-chain MPNN FASTA (.fa) files into AlphaFold3 JSONs in parallel.

- Extracts the R-chain (3rd chain) sequence from each FASTA entry.
- Replaces the "name" and R-chain sequence fields in the AF3 JSON template.
- Only replaces the first ">Original query" entry in unpairedMsa and pairedMsa,
  keeping the rest of the MSA intact.

Usage:
  python mpnn_fasta_to_af3_json_parallel.py \
      --template template.json \
      --input /path/to/fa_dir \
      --output_dir /path/to/output_dir [--n_cpu 8]
"""

import os
import json
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed


def parse_all_fasta(fa_path):
    """
    Parse a multi-entry FASTA file with multi-chain sequences (A:B:R).
    Return basename and list of (seq_id, R_chain_sequence).
    """
    basename = None
    entries = []
    header = None
    seq_lines = []

    with open(fa_path, "r") as f:
        lines = [line.strip() for line in f if line.strip()]

    for line in lines:
        if line.startswith(">"):
            if header is not None:
                seq_full = "".join(seq_lines)
                entries.append((header, seq_full))
                seq_lines = []
            header = line
            if basename is None:
                basename = os.path.splitext(line.split(",")[0].lstrip(">"))[0]
        else:
            seq_lines.append(line)

    if header is not None and seq_lines:
        seq_full = "".join(seq_lines)
        entries.append((header, seq_full))

    if not entries:
        raise ValueError(f"No sequences found in {fa_path}")

    results = []
    for idx, (header, seq_full) in enumerate(entries):
        chains = seq_full.split(":")
        if len(chains) < 3:
            raise ValueError(f"{fa_path}: entry {idx} has <3 chains")
        chain3_seq = chains[2]

        seq_id = idx
        if idx != 0:
            for part in header.split(","):
                if "id=" in part:
                    try:
                        seq_id = int(part.split("=")[1])
                    except ValueError:
                        pass
                    break

        results.append((seq_id, chain3_seq))

    return basename, results


def make_json(template_path, output_dir, basename, seq_id, new_seq):
    """
    Load the JSON template, replace "name" and chain R sequence,
    and save as basename_id.json.
    """
    with open(template_path, "r") as f:
        data = json.load(f)

    # Replace top-level "name"
    data["name"] = f"{basename}_{seq_id}"

    # Replace sequence-related fields for chain R
    for seq in data.get("sequences", []):
        protein = seq.get("protein", {})
        if protein.get("id") == ["R"]:
            protein["sequence"] = new_seq

            # --- Replace only the first query in unpairedMsa ---
            if "unpairedMsa" in protein and isinstance(protein["unpairedMsa"], str):
                lines = protein["unpairedMsa"].splitlines()
                rest = "\n".join(lines[2:]) if len(lines) > 2 else ""
                new_unpaired = f">Original query\n{new_seq}\n"
                if rest:
                    new_unpaired += rest + "\n"
                protein["unpairedMsa"] = new_unpaired

            # --- Replace only the first query in pairedMsa ---
            if "pairedMsa" in protein and isinstance(protein["pairedMsa"], str):
                lines = protein["pairedMsa"].splitlines()
                rest = "\n".join(lines[2:]) if len(lines) > 2 else ""
                new_paired = f">Original query\n{new_seq}\n"
                if rest:
                    new_paired += rest + "\n"
                protein["pairedMsa"] = new_paired

    os.makedirs(output_dir, exist_ok=True)
    out_path = os.path.join(output_dir, f"{basename}_{seq_id}.json")
    with open(out_path, "w") as f:
        json.dump(data, f, indent=2, ensure_ascii=True)

    print(f"Generated: {out_path}")
    return 1


def make_jsons(template_path, output_dir, fa_path):
    """
    Process a single FASTA file and generate multiple JSONs (one per sequence entry).
    """
    basename, results = parse_all_fasta(fa_path)
    count = 0
    for seq_id, r_seq in results:
        count += make_json(template_path, output_dir, basename, seq_id, r_seq)
    return count


def main():
    parser = argparse.ArgumentParser(description="Convert multi-sequence MPNN FASTA to AF3 JSONs (parallel)")
    parser.add_argument("--template", required=True)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--n_cpu", type=int, default=os.cpu_count(), help="Number of CPUs to use (default: all)")
    args = parser.parse_args()

    if os.path.isdir(args.input):
        fa_files = [
            os.path.join(args.input, f)
            for f in os.listdir(args.input)
            if f.endswith(".fa")
        ]
    else:
        if not args.input.endswith(".fa"):
            raise ValueError("Input must be a .fa file or directory containing .fa files")
        fa_files = [args.input]

    total = 0
    with ProcessPoolExecutor(max_workers=args.n_cpu) as executor:
        futures = {executor.submit(make_jsons, args.template, args.output_dir, fa): fa for fa in fa_files}
        for future in as_completed(futures):
            try:
                total += future.result()
            except Exception as e:
                print(f"Error processing {futures[future]}: {e}")

    print(f"\nDone: generated total {total} JSON files from {len(fa_files)} FASTA files.")


if __name__ == "__main__":
    main()
