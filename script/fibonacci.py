#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import numpy as np
import pandas as pd
from Bio import PDB
from multiprocessing import Pool, cpu_count

# -------------------------
# Generate Fibonacci sphere vectors
# -------------------------
def fibonacci_sphere_vectors(N):
    vectors = []
    phi = (1 + 5**0.5) / 2  # Golden ratio
    for i in range(N):
        z = 1 - 2*i/(N-1)  # z-coordinate
        r = np.sqrt(1 - z*z)  # radius in xy-plane
        theta = 2*np.pi*i/phi
        x = r * np.cos(theta)
        y = r * np.sin(theta)
        vec = np.array([x, y, z])
        vec = vec / np.linalg.norm(vec)
        vectors.append(vec)
    return np.array(vectors)

# -------------------------
# Calculate centroid of a chain
# -------------------------
def get_chain_centroid(structure, chain_id):
    coords = [atom.get_coord() for atom in structure[0][chain_id].get_atoms()]
    coords = np.array(coords)
    return coords.mean(axis=0)

# -------------------------
# Find the nearest Fibonacci vector
# -------------------------
def find_nearest_fibonacci(vec, fib_vectors):
    vec = vec / np.linalg.norm(vec)
    cos_angles = fib_vectors @ vec
    idx = np.argmax(cos_angles)
    return idx + 1  # Fibonacci index starts from 1

# -------------------------
# Worker function for parallel PDB processing
# -------------------------
def process_single_pdb(args):
    pdb_file, input_dir, fib_vectors = args
    parser = PDB.PDBParser(QUIET=True)
    path = os.path.join(input_dir, pdb_file)
    structure = parser.get_structure(pdb_file, path)

    centroid_AB = np.mean([get_chain_centroid(structure, ch) for ch in ["A","B"]], axis=0)
    centroid_R = get_chain_centroid(structure, "R")
    vec = centroid_R - centroid_AB

    fib_idx = find_nearest_fibonacci(vec, fib_vectors)
    return pdb_file, fib_idx

# -------------------------
# Main processing function
# -------------------------
def process_pdb_folder(input_dir, output_dir, N_fib=10000, n_cpu=None):
    os.makedirs(output_dir, exist_ok=True)

    pdb_files = [f for f in os.listdir(input_dir) if f.endswith(".pdb")]
    fib_vectors = fibonacci_sphere_vectors(N_fib)

    if n_cpu is None:
        n_cpu = cpu_count()

    # Step 1: Assign each PDB to a Fibonacci vector (parallel)
    with Pool(processes=n_cpu) as pool:
        results = pool.map(process_single_pdb, [(pdb, input_dir, fib_vectors) for pdb in pdb_files])

    pdb_to_fib = dict(results)
    fib_to_pdb = {i+1: [] for i in range(N_fib)}
    for pdb_file, fib_idx in results:
        fib_to_pdb[fib_idx].append(pdb_file)

    # Step 2: Read filtered.csv
    filter_csv_path = os.path.join(input_dir, "filtered.csv")
    filter_df = pd.read_csv(filter_csv_path)

    # Step 3: Output pdb_to_fib.csv with total_score
    rows = []
    for pdb_file, fib_idx in pdb_to_fib.items():
        pdb_basename = os.path.basename(pdb_file)
        name_only = pdb_basename.replace(".pdb", "")
        df_pdb = filter_df[filter_df['description'].str.strip() == name_only]
        if df_pdb.empty:
            score = np.nan  # if not found
            print(f"Warning: {pdb_basename} not found in filtered.csv")
        else:
            score = df_pdb['total_score'].values[0]
        rows.append([pdb_file, fib_idx, score])

    pdb_to_fib_df = pd.DataFrame(rows, columns=["pdb", "fibonacci_index", "total_score"])
    pdb_to_fib_df.to_csv(os.path.join(output_dir, "pdb_to_fib.csv"), index=False)

    # Step 4: Output fib_count.csv
    fib_count_df = pd.DataFrame([[fib_idx, len(pdb_list)] for fib_idx, pdb_list in fib_to_pdb.items()],
                                columns=["fibonacci_index", "pdb_count"])
    fib_count_df.to_csv(os.path.join(output_dir, "fib_count.csv"), index=False)

    # Step 5: Select PDB with minimum total_score for each Fibonacci vector and create symlinks
    for fib_idx, pdb_list in fib_to_pdb.items():
        min_score = None
        best_pdb = None
        for pdb_file in pdb_list:
            pdb_basename = os.path.basename(pdb_file)
            name_only = pdb_basename.replace(".pdb", "")
            df_pdb = filter_df[filter_df['description'].str.strip() == name_only]
            if df_pdb.empty:
                continue
            score = df_pdb['total_score'].values[0]
            if min_score is None or score < min_score:
                min_score = score
                best_pdb = pdb_basename

        if best_pdb is not None:
            src_path = os.path.join(input_dir, best_pdb)
            link_path = os.path.join(output_dir, f"{fib_idx}.pdb")
            if os.path.exists(link_path):
                os.remove(link_path)
            os.symlink(os.path.abspath(src_path), link_path)
            print(f"Symlink created: {link_path} -> {src_path}")

    print("Done! Output folder:", output_dir)

# -------------------------
# Main entry
# -------------------------
if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description="Fibonacci classification and min total_score selection")
    parser.add_argument("input_dir", help="Input PDB folder containing filtered.csv")
    parser.add_argument("output_dir", help="Output folder")
    parser.add_argument("--N_fib", type=int, default=10000, help="Number of Fibonacci vectors")
    parser.add_argument("--n_cpu", type=int, default=None, help="Number of CPUs for parallel processing")
    args = parser.parse_args()

    process_pdb_folder(args.input_dir, args.output_dir, args.N_fib, args.n_cpu)
