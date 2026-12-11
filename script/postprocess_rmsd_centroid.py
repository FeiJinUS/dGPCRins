#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Parallel version: Compare CIF/PDB files between input_dir and ref_dir
- Reads iptm_*.csv for ptm/iptm
- Aligns by R chain
- Computes metrics:
    * RMSD of A+B chains
    * Centroid distance of AB to reference AB
    * Centroid distance AB to R
    * Minimum distance from AB atoms to R centroid
- Outputs rmsd_centroid.csv
- Uses multiprocessing for speed
"""

import argparse
from pathlib import Path
import csv
import numpy as np
import pandas as pd
from multiprocessing import Pool, cpu_count
from Bio.PDB import MMCIFParser, PDBParser, Superimposer


def get_ca_atoms(structure_file, chains):
    parser = MMCIFParser(QUIET=True) if structure_file.suffix.lower() == ".cif" else PDBParser(QUIET=True)
    structure = parser.get_structure("struct", structure_file)
    atoms = []
    for model in structure:
        for chain in model:
            if chain.id in chains:
                for residue in chain:
                    if "CA" in residue:
                        atoms.append(residue["CA"])
    return atoms


def load_iptm_table(input_dir):
    iptm_files = list(Path(input_dir).glob("iptm_*.csv"))
    if not iptm_files:
        raise FileNotFoundError(f"No iptm_*.csv found in {input_dir}")
    iptm_df = pd.concat([pd.read_csv(f, usecols=["cif_link", "ptm", "iptm"]) for f in iptm_files], ignore_index=True)
    iptm_df = iptm_df.dropna(subset=["cif_link"])
    iptm_df["cif_name"] = iptm_df["cif_link"].apply(lambda x: Path(x).name.lower())
    return iptm_df


def align_and_compute_metrics(args):
    """Worker function for parallel processing."""
    ref_file, mob_file = args
    try:
        # Extract atoms
        ref_R = get_ca_atoms(ref_file, ["R"])
        mob_R = get_ca_atoms(mob_file, ["R"])
        ref_AB = get_ca_atoms(ref_file, ["A", "B"])
        mob_AB = get_ca_atoms(mob_file, ["A", "B"])

        if len(ref_R) != len(mob_R) or len(ref_R) == 0:
            raise ValueError(f"R chain atom mismatch or empty: {ref_file.name}")
        if len(ref_AB) != len(mob_AB) or len(ref_AB) == 0:
            raise ValueError(f"A+B chain atom mismatch or empty: {ref_file.name}")

        # Align mobile AB to reference R
        sup = Superimposer()
        sup.set_atoms(ref_R, mob_R)
        sup.apply(mob_AB)
        sup.apply(mob_R)

        # RMSD of AB vs reference AB
        diff = np.array([a.get_coord() - b.get_coord() for a, b in zip(ref_AB, mob_AB)])
        rmsd = np.sqrt((diff ** 2).sum() / len(diff))

        # Centroids
        centroid_ref_AB = np.array([a.get_coord() for a in ref_AB]).mean(axis=0)
        centroid_mob_AB = np.array([a.get_coord() for a in mob_AB]).mean(axis=0)
        centroid_mob_R = np.array([a.get_coord() for a in mob_R]).mean(axis=0)

        centroid_distance_AB = np.linalg.norm(centroid_ref_AB - centroid_mob_AB)
        centroid_distance_AB_R = np.linalg.norm(centroid_mob_AB - centroid_mob_R)

        ab_coords = np.array([a.get_coord() for a in mob_AB])
        min_distance_AB_to_R = np.min(np.linalg.norm(ab_coords - centroid_mob_R, axis=1))

        return mob_file.name, rmsd, centroid_distance_AB, centroid_distance_AB_R, min_distance_AB_to_R

    except Exception as e:
        print(f"[ERROR] {mob_file.name}: {e}")
        return mob_file.name, None, None, None, None


def main(input_dir, ref_dir, n_cpu=None):
    input_dir = Path(input_dir)
    ref_dir = Path(ref_dir)
    output_csv = ref_dir.parent / "rmsd_centroid.csv"

    iptm_df = load_iptm_table(input_dir)

    input_files = {f.name.lower(): f for f in input_dir.glob("*.[pc][di][fb]")}
    ref_files = {f.stem.lower(): f for f in ref_dir.glob("*.[pc][di][fb]")}

    # Prepare tasks: each task is (ref_file, mob_file)
    tasks = []
    for cif_name, mob_file in input_files.items():
        basename = Path(cif_name).stem
        matched_ref = None
        for ref_name, ref_file in ref_files.items():
            if basename.startswith(ref_name) or ref_name.startswith(basename):
                matched_ref = ref_file
                break
        if not matched_ref:
            print(f"[WARN] No ref match for {mob_file.name}")
            continue
        tasks.append((matched_ref, mob_file))

    if n_cpu is None:
        n_cpu = cpu_count()

    # Parallel processing
    with Pool(processes=n_cpu) as pool:
        results = pool.map(align_and_compute_metrics, tasks)

    records = []
    for mob_name, rmsd, centroid_dist, centroid_AB_R_distance, min_distance_AB_to_R in results:
        row = iptm_df[iptm_df["cif_name"] == mob_name.lower()]
        if row.empty:
            ptm = iptm = None
            print(f"[WARN] No iptm record for {mob_name}")
        else:
            ptm = float(row["ptm"].iloc[0])
            iptm = float(row["iptm"].iloc[0])

        records.append({
            "input_file": mob_name,
            "ref_file": next(f.name for f in ref_files.values() if f.exists() and (mob_name.lower().startswith(f.stem.lower()) or f.stem.lower().startswith(Path(mob_name).stem))),
            "rmsd": round(rmsd, 3) if rmsd is not None else None,
            "centroid_distance": round(centroid_dist, 3) if centroid_dist is not None else None,
            "centroid_AB_R_distance": round(centroid_AB_R_distance, 3) if centroid_AB_R_distance is not None else None,
            "min_distance_AB_to_R": round(min_distance_AB_to_R, 3) if min_distance_AB_to_R is not None else None,
            "ptm": ptm,
            "iptm": iptm
        })

    with open(output_csv, "w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "input_file", "ref_file", "rmsd",
                "centroid_distance", "centroid_AB_R_distance", "min_distance_AB_to_R",
                "ptm", "iptm"
            ]
        )
        writer.writeheader()
        writer.writerows(records)

    print(f"Results written to: {output_csv}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Parallel compute Cα RMSD & centroid distances after R alignment, with iptm/ptm info.")
    parser.add_argument("input_dir", help="Input directory with CIF/PDB and iptm_*.csv file.")
    parser.add_argument("ref_dir", help="Reference directory with CIF/PDB files.")
    parser.add_argument("--n_cpu", type=int, default=None, help="Number of CPUs to use.")
    args = parser.parse_args()

    main(args.input_dir, args.ref_dir, args.n_cpu)
