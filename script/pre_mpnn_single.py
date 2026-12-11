#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import json
import sys
import argparse
from Bio import PDB
from multiprocessing import Pool, cpu_count

# ----------------------
# Command line arguments
# ----------------------
parser = argparse.ArgumentParser(description="Identify chain R residues near chains A+B in PDB/mmCIF structure (parallel).")
parser.add_argument("--input", required=True, help="Input structure file (.pdb or .cif)")
parser.add_argument("--output", required=True, help="Output directory")
parser.add_argument("--write-pdb", action="store_true", help="Write labeled PDB (default: off)")
parser.add_argument("--cutoff", type=float, default=6.0, help="Distance cutoff for neighbor search")
parser.add_argument("--n_cpu", type=int, default=cpu_count(), help="Number of CPUs to use")
args = parser.parse_args()

INPUT_FILE = args.input
OUTPUT_DIR = args.output
WRITE_PDB = args.write_pdb
CUTOFF = args.cutoff
N_CPU = args.n_cpu

# ----------------------
# Checks
# ----------------------
if not os.path.exists(INPUT_FILE):
    print(f"Error: Input file {INPUT_FILE} does not exist")
    sys.exit(1)

os.makedirs(OUTPUT_DIR, exist_ok=True)
input_basename = os.path.splitext(os.path.basename(INPUT_FILE))[0]

OUTPUT_PDB = os.path.join(OUTPUT_DIR, f"{input_basename}_label.pdb")
OUTPUT_IDS_JSON = os.path.join(OUTPUT_DIR, f"{input_basename}_id.json")
OUTPUT_REDESIGN_JSON = os.path.join(OUTPUT_DIR, f"{input_basename}_redesigned_residues.json")

# ----------------------
# Write base ID JSON
# ----------------------
with open(OUTPUT_IDS_JSON, "w") as f:
    json.dump({INPUT_FILE: ""}, f, indent=2)

# ----------------------
# Parse structure
# ----------------------
ext = os.path.splitext(INPUT_FILE)[1].lower()
if ext == ".pdb":
    parser_obj = PDB.PDBParser(QUIET=True)
elif ext in [".cif", ".mmcif"]:
    parser_obj = PDB.MMCIFParser(QUIET=True)
else:
    print(f"Error: Unsupported file format '{ext}'. Use .pdb or .cif")
    sys.exit(1)

structure = parser_obj.get_structure(input_basename, INPUT_FILE)
model = structure[0]

required_chains = {"A", "B", "R"}
missing = required_chains - set([c.id for c in model])
if missing:
    print(f"Error: Missing required chains: {', '.join(missing)}")
    sys.exit(1)

chainA = model["A"]
chainB = model["B"]
chainR = model["R"]

ab_atoms = list(chainA.get_atoms()) + list(chainB.get_atoms())
r_atoms = list(chainR.get_atoms())

ns = PDB.NeighborSearch(r_atoms)

# ----------------------
# Parallel neighbor search
# ----------------------
def search_neighbors(atom_coord):
    neighbors = ns.search(atom_coord, CUTOFF, level="R")
    return neighbors

try:
    with Pool(N_CPU) as pool:
        results = pool.map(search_neighbors, [atom.coord for atom in ab_atoms])

    close_residues = set()
    for res_list in results:
        close_residues.update(res_list)

    close_res_ids = sorted([f"R{res.get_id()[1]}" for res in close_residues],
                           key=lambda x: int(x[1:]))

    redesign_json = {INPUT_FILE: " ".join(close_res_ids)}

    # ----------------------
    # Optionally write labeled PDB
    # ----------------------
    if WRITE_PDB:
        for res in close_residues:
            for atom in res.get_atoms():
                atom.set_bfactor(-200.0)

        io = PDB.PDBIO()
        io.set_structure(structure)
        io.save(OUTPUT_PDB)

    with open(OUTPUT_REDESIGN_JSON, "w") as f:
        json.dump(redesign_json, f, indent=2)

    print("Processing completed:")
    print(f"Input file: {INPUT_FILE}")
    print(f"Output directory: {OUTPUT_DIR}")
    if WRITE_PDB:
        print(f"Output PDB file: {OUTPUT_PDB}")
    print(f"ID configuration file: {OUTPUT_IDS_JSON}")
    print(f"Residue configuration file: {OUTPUT_REDESIGN_JSON}")
    print(f"Labeled residues: {redesign_json[INPUT_FILE]}")
    print(f"Distance cutoff used: {CUTOFF}")
    print(f"CPUs used: {N_CPU}")

except Exception as e:
    print(f"Error processing file: {e}")
    sys.exit(1)
