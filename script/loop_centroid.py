#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import glob
import numpy as np
import pandas as pd
import argparse
from Bio.PDB import PDBParser, Superimposer

def get_ca_atoms(pdb_file, chains):
    """返回指定链的 Cα 原子列表"""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("struct", pdb_file)
    atoms = []
    for model in structure:
        for chain in model:
            if chain.id in chains:
                for residue in chain:
                    if "CA" in residue:
                        atoms.append(residue["CA"])
    return atoms

def calc_centroid_distance_with_R_align(ref_file, mob_file):
    """
    计算对齐 R 链后的 A+B 链质心距离
    ref_file: 参考 PDB
    mob_file: 待对齐 PDB
    """
    # Step 1: 提取 R 链 Cα 原子用于对齐
    ref_atoms_R = get_ca_atoms(ref_file, ["R"])
    mob_atoms_R = get_ca_atoms(mob_file, ["R"])
    if len(ref_atoms_R) != len(mob_atoms_R):
        raise ValueError(f"R chain atom count mismatch: {ref_file} vs {mob_file}")

    # Step 2: 提取 A+B 链 Cα 原子用于质心计算
    ref_atoms_AB = get_ca_atoms(ref_file, ["A", "B"])
    mob_atoms_AB = get_ca_atoms(mob_file, ["A", "B"])
    if len(ref_atoms_AB) != len(mob_atoms_AB):
        raise ValueError(f"A+B chain atom count mismatch: {ref_file} vs {mob_file}")

    # Step 3: 对齐 R 链
    sup = Superimposer()
    sup.set_atoms(ref_atoms_R, mob_atoms_R)
    sup.apply(mob_atoms_AB)  # 把对齐矩阵应用到 A+B 链

    # Step 4: 计算 A+B 链质心
    ref_coords = np.array([a.get_coord() for a in ref_atoms_AB])
    mob_coords = np.array([a.get_coord() for a in mob_atoms_AB])
    centroid_ref = ref_coords.mean(axis=0)
    centroid_mob = mob_coords.mean(axis=0)

    # Step 5: 质心间距离
    distance = np.linalg.norm(centroid_ref - centroid_mob)
    return distance

def main():
    parser = argparse.ArgumentParser(description="Compute A+B chain centroid distances (align R chain) for one dock_IG_n folder")
    parser.add_argument("-i", "--input", required=True,
                        help="One dock_IG_n folder path")
    parser.add_argument("-o", "--output", required=True,
                        help="Output CSV file path")
    args = parser.parse_args()

    # reference_folder 固定 dock_IG_0
    parent_dir = os.path.dirname(os.path.abspath(args.input))
    reference_folder = os.path.join(parent_dir, "dock_IG_0")

    # 找到参考目录里的所有 IG_m
    ref_files = sorted(glob.glob(os.path.join(reference_folder, "IG_*.pdb")),
                       key=lambda x: int(os.path.basename(x).split("_")[1].split(".")[0]))

    col_names = [os.path.basename(f).split(".")[0] for f in ref_files]
    row_name = os.path.basename(args.input)   # 当前文件夹名

    row = []
    for ref_file in ref_files:
        pdb_name = os.path.basename(ref_file)
        test_file = os.path.join(args.input, pdb_name)
        if not os.path.exists(test_file):
            row.append(np.nan)
            continue
        dist = calc_centroid_distance_with_R_align(ref_file, test_file)
        row.append(round(dist, 3))

    df = pd.DataFrame([row], index=[row_name], columns=col_names)
    df.to_csv(args.output)
    print(f"✅ Saved row for {row_name} to {args.output}")

if __name__ == "__main__":
    main()
