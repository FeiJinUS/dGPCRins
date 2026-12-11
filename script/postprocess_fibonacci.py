#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
postprocess_fibonacci.py (ASCII-safe version, include reference in computation, optional iPTM selection with symlink)

Usage:
  python postprocess_fibonacci.py input_dir output_dir [--N_fib 10000] [--n_cpu 8] [--select_by_iptm] [--iptm_csv path/to/iptm.csv]

Description:
  - Align each structure's chains A/B to reference insulin_mc4r.pdb chains A/B
  - Compute the vector from the centroid of chains A/B to chain R
  - Assign each structure (including insulin_mc4r.pdb itself) to the nearest Fibonacci sphere index
  - Output mapping files:
      - pdb_to_fib.csv
      - fib_count.csv
  - (Optional) Select the top-iPTM structure per Fibonacci index from .cif models using soft links
"""

import os
import numpy as np
import pandas as pd
from Bio import PDB
from pathlib import Path
from multiprocessing import Pool, cpu_count

# -------------------------
# Generate Fibonacci sphere vectors
# -------------------------
def fibonacci_sphere_vectors(N):
    vectors = []
    phi = (1 + 5**0.5) / 2
    for i in range(N):
        z = 1 - 2 * i / (N - 1)
        r = np.sqrt(1 - z * z)
        theta = 2 * np.pi * i / phi
        x = r * np.cos(theta)
        y = r * np.sin(theta)
        vec = np.array([x, y, z])
        vec = vec / np.linalg.norm(vec)
        vectors.append(vec)
    return np.array(vectors)

# -------------------------
# Get centroid of a chain
# -------------------------
def get_chain_centroid(structure, chain_id):
    coords = [atom.get_coord() for atom in structure[0][chain_id].get_atoms()]
    coords = np.array(coords)
    return coords.mean(axis=0)

# -------------------------
# Get C-alpha atoms for superimposition
# -------------------------
def get_ca_atoms(structure, chain_ids):
    atoms = []
    for chain_id in chain_ids:
        chain = structure[0][chain_id]
        for res in chain:
            if "CA" in res:
                atoms.append(res["CA"])
    return atoms

# -------------------------
# Align target structure to reference (A/B chains)
# -------------------------
def align_to_reference(ref_structure, target_structure):
    ref_atoms = get_ca_atoms(ref_structure, ["A", "B"])
    target_atoms = get_ca_atoms(target_structure, ["A", "B"])

    n = min(len(ref_atoms), len(target_atoms))
    if n == 0:
        raise ValueError("No matching C-alpha atoms found for alignment.")

    ref_atoms = ref_atoms[:n]
    target_atoms = target_atoms[:n]

    sup = PDB.Superimposer()
    sup.set_atoms(ref_atoms, target_atoms)
    sup.apply(target_structure.get_atoms())

# -------------------------
# Find nearest Fibonacci vector
# -------------------------
def find_nearest_fibonacci(vec, fib_vectors):
    vec = vec / np.linalg.norm(vec)
    cos_angles = fib_vectors @ vec
    idx = np.argmax(cos_angles)
    return idx + 1  # 1-based index

# -------------------------
# Worker function
# -------------------------
def process_single_structure(args):
    file_path, ref_structure, fib_vectors = args
    ext = file_path.suffix.lower()

    if ext == ".pdb":
        parser = PDB.PDBParser(QUIET=True)
    elif ext == ".cif":
        parser = PDB.MMCIFParser(QUIET=True)
    else:
        return None

    structure = parser.get_structure(file_path.stem, str(file_path))

    # Align A/B chains to reference (skip alignment if this is the reference itself)
    if file_path.name != "insulin_mc4r.pdb":
        align_to_reference(ref_structure, structure)

    # Compute centroids
    centroid_AB = np.mean([get_chain_centroid(structure, ch) for ch in ["A", "B"]], axis=0)
    centroid_R = get_chain_centroid(structure, "R")

    vec = centroid_R - centroid_AB
    fib_idx = find_nearest_fibonacci(vec, fib_vectors)
    return file_path.name, fib_idx

# -------------------------
# Optional: select top-iPTM structure per Fibonacci index (symlink)
# -------------------------
def select_top_iptm_per_fib(input_dir, output_dir, iptm_csv_path=None):
    input_dir = Path(input_dir)
    output_dir = Path(output_dir)
    pdb_to_fib_path = output_dir / "pdb_to_fib.csv"

    if not pdb_to_fib_path.exists():
        print("[WARN] pdb_to_fib.csv not found; skip selection.")
        return

    print("Loading pdb_to_fib.csv ...")
    df_fib = pd.read_csv(pdb_to_fib_path)

    # ---- Read iPTM CSV ----
    if iptm_csv_path is None:
        iptm_files = list(input_dir.glob("iptm_*.csv"))
        if len(iptm_files) == 0:
            print("[WARN] No iptm_*.csv found; skip selection.")
            return
        if len(iptm_files) > 1:
            print(f"[INFO] Found multiple iptm_*.csv, using the first one: {iptm_files[0].name}")
        iptm_csv_path = iptm_files[0]

    df_iptm = pd.read_csv(iptm_csv_path, sep=None, engine='python')
    required_cols = {"basename", "iptm"}
    if not required_cols.issubset(df_iptm.columns):
        print(f"[ERROR] iptm file {iptm_csv_path} missing required columns: {required_cols}")
        return

    # ---- Remove .cif suffix for merge ----
    df_fib["basename"] = df_fib["structure"].str.replace(r"\.cif$", "", regex=True)

    # ---- Merge ----
    df = df_fib.merge(df_iptm, on="basename", how="left")
    df = df.dropna(subset=["iptm"])

    if df.empty:
        print("[WARN] No matching CIFs found between pdb_to_fib.csv and iPTM CSV.")
        return

    # ---- Select top-iPTM per Fibonacci index ----
    selected = (
        df[df["structure"].str.endswith(".cif")]
        .sort_values(["fibonacci_index", "iptm"], ascending=[True, False])
        .groupby("fibonacci_index", as_index=False)
        .first()
    )

    sel_dir = output_dir / "selected"
    sel_dir.mkdir(parents=True, exist_ok=True)

    for _, row in selected.iterrows():
        src = input_dir / row["structure"]
        dst = sel_dir / row["structure"]
        if src.exists():
            if dst.exists():
                dst.unlink()
            os.symlink(src.resolve(), dst)
        else:
            print(f"[WARN] Missing CIF file: {src}")

    # ---- Save summary with symlink path ----
    summary_path = sel_dir / "selected_summary.csv"
    selected["cif_link"] = (sel_dir / selected["structure"]).astype(str)
    selected[["structure", "fibonacci_index", "iptm", "cif_link"]].to_csv(summary_path, index=False)

    print(f"Selected {len(selected)} CIFs with highest iPTM per Fibonacci index (symlinked).")
    print(f"Symlinks saved in: {sel_dir}")
    print(f"Summary CSV saved to: {summary_path}")

# -------------------------
# Main processing function
# -------------------------
def process_structure_folder(input_dir, output_dir, N_fib=10000, n_cpu=None, select_by_iptm=False, iptm_csv_path=None):
    input_dir = Path(input_dir)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    ref_path = input_dir / "insulin_mc4r.pdb"
    if not ref_path.exists():
        raise FileNotFoundError("Reference file insulin_mc4r.pdb not found in input_dir.")

    ref_parser = PDB.PDBParser(QUIET=True)
    ref_structure = ref_parser.get_structure("ref", str(ref_path))

    structure_files = [f for f in input_dir.iterdir() if f.suffix.lower() in [".pdb", ".cif"]]
    fib_vectors = fibonacci_sphere_vectors(N_fib)

    if n_cpu is None:
        n_cpu = cpu_count()

    with Pool(processes=n_cpu) as pool:
        results = pool.map(process_single_structure, [(f, ref_structure, fib_vectors) for f in structure_files])

    results = [r for r in results if r is not None]
    pdb_to_fib = dict(results)

    fib_to_pdb = {i + 1: [] for i in range(N_fib)}
    for pdb_file, fib_idx in results:
        fib_to_pdb[fib_idx].append(pdb_file)

    # Output mapping files
    pdb_to_fib_df = pd.DataFrame([(pdb, fib_idx) for pdb, fib_idx in pdb_to_fib.items()],
                                 columns=["structure", "fibonacci_index"])
    pdb_to_fib_path = output_dir / "pdb_to_fib.csv"
    pdb_to_fib_df.to_csv(pdb_to_fib_path, index=False)

    fib_count_df = pd.DataFrame([(fib_idx, len(pdb_list)) for fib_idx, pdb_list in fib_to_pdb.items()],
                                columns=["fibonacci_index", "structure_count"])
    fib_count_path = output_dir / "fib_count.csv"
    fib_count_df.to_csv(fib_count_path, index=False)

    print("Done! Output files:")
    print("  -", pdb_to_fib_path)
    print("  -", fib_count_path)

    if select_by_iptm:
        select_top_iptm_per_fib(input_dir, output_dir, iptm_csv_path)

# -------------------------
# Entry point
# -------------------------
if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description="Align A/B chains to reference and assign Fibonacci indices (include reference).")
    parser.add_argument("input_dir", help="Input directory containing structures and insulin_mc4r.pdb")
    parser.add_argument("output_dir", help="Output directory for results")
    parser.add_argument("--N_fib", type=int, default=10000, help="Number of Fibonacci vectors")
    parser.add_argument("--n_cpu", type=int, default=None, help="Number of CPUs for parallel processing")
    parser.add_argument("--select_by_iptm", action="store_true", help="Select top-iPTM CIF per Fibonacci index")
    parser.add_argument("--iptm_csv", default=None, help="Path to a specific iptm_*.csv file")
    args = parser.parse_args()

    process_structure_folder(args.input_dir, args.output_dir, args.N_fib, args.n_cpu, args.select_by_iptm, args.iptm_csv)
