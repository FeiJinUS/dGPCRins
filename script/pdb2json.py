#!/usr/bin/env python3
# -*- coding: ascii -*-

"""
extract_chainR_to_json_parallel_ascii.py

Extract the R-chain sequence from PDB or CIF structure files and
insert it into an AlphaFold3 JSON template.
The JSON "name" field is replaced with the basename of the input structure.
"""

import os
import json
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import cpu_count
from Bio.PDB import MMCIFParser, PDBParser, PPBuilder


def extract_chain_sequence(structure_path, chain_id="R"):
    """
    Extract the amino acid sequence for a given chain from a PDB or CIF file.
    """
    ext = os.path.splitext(structure_path)[1].lower()
    if ext == ".cif":
        parser = MMCIFParser(QUIET=True)
    elif ext == ".pdb":
        parser = PDBParser(QUIET=True)
    else:
        raise ValueError(f"Unsupported file format: {ext}")

    structure_id = os.path.basename(structure_path)
    structure = parser.get_structure(structure_id, structure_path)

    for model in structure:
        if chain_id in model:
            chain = model[chain_id]
            ppb = PPBuilder()
            seqs = [str(pp.get_sequence()) for pp in ppb.build_peptides(chain)]
            if not seqs:
                raise ValueError(f"No peptide found for chain {chain_id} in {structure_path}")
            return "".join(seqs)

    raise ValueError(f"Chain {chain_id} not found in {structure_path}")


def make_json(template_path, output_dir, structure_path):
    """
    Load the JSON template, replace "name" with the structure basename,
    replace chain R sequence, and save the output JSON.
    """
    basename = os.path.splitext(os.path.basename(structure_path))[0]
    new_seq = extract_chain_sequence(structure_path, chain_id="R")

    with open(template_path, "r") as f:
        data = json.load(f)

    # Replace top-level "name"
    data["name"] = basename

    # Replace sequence-related fields for chain R
    for seq in data.get("sequences", []):
        protein = seq.get("protein", {})
        if protein.get("id") == ["R"]:
            protein["sequence"] = new_seq

            # --- Replace only the first query in unpairedMsa ---
            if "unpairedMsa" in protein and isinstance(protein["unpairedMsa"], str):
                lines = protein["unpairedMsa"].splitlines()
                # keep msa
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
    out_path = os.path.join(output_dir, f"{basename}.json")
    with open(out_path, "w") as f:
        json.dump(data, f, indent=2, ensure_ascii=True)

    print("Generated:", out_path)
    return out_path



def main():
    parser = argparse.ArgumentParser(
        description="Extract chain R sequence from CIF/PDB and replace into AF3 JSON template (ASCII-safe, multi-CPU)"
    )
    parser.add_argument("--template", required=True, help="Template JSON file path")
    parser.add_argument("--input", required=True, help="Input directory containing CIF/PDB files")
    parser.add_argument("--output_dir", required=True, help="Output directory for JSON files")
    args = parser.parse_args()

    if not os.path.isdir(args.input):
        raise ValueError("Input must be a directory containing .cif or .pdb files")

    # Collect all CIF/PDB files
    input_files = [
        os.path.join(args.input, f)
        for f in os.listdir(args.input)
        if f.endswith(".pdb") or f.endswith(".cif")
    ]

    if not input_files:
        print("No valid structure files found in input directory.")
        return

    print("Found {} structure files.".format(len(input_files)))
    n_cpu = cpu_count()
    print("Using all available CPUs: {}".format(n_cpu))

    # Parallel execution
    with ProcessPoolExecutor(max_workers=n_cpu) as executor:
        futures = {executor.submit(make_json, args.template, args.output_dir, path): path for path in input_files}
        for future in as_completed(futures):
            path = futures[future]
            try:
                future.result()
            except Exception as e:
                print("Failed: {} ({})".format(path, e))


if __name__ == "__main__":
    main()
