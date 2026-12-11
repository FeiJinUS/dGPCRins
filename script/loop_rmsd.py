#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import glob
import numpy as np
import pandas as pd
import argparse
from Bio.PDB import PDBParser, Superimposer

def get_ca_atoms(pdb_file, chains):
    """返回指定链的 CA 原子对象列表"""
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

def calc_rmsd_with_ref_chain(ref_file, mob_file, ref_chains, rmsd_chains):
    """先用 ref_chains 对齐，再用 rmsd_chains 计算 RMSD"""
    ref_atoms_refchain = get_ca_atoms(ref_file, ref_chains)
    mob_atoms_refchain = get_ca_atoms(mob_file, ref_chains)

    ref_atoms_rmsd = get_ca_atoms(ref_file, rmsd_chains)
    mob_atoms_rmsd = get_ca_atoms(mob_file, rmsd_chains)

    if len(ref_atoms_refchain) != len(mob_atoms_refchain):
        raise ValueError(f"Atom count mismatch in ref_chains: {ref_file} vs {mob_file}")
    if len(ref_atoms_rmsd) != len(mob_atoms_rmsd):
        raise ValueError(f"Atom count mismatch in rmsd_chains: {ref_file} vs {mob_file}")

    sup = Superimposer()
    sup.set_atoms(ref_atoms_refchain, mob_atoms_refchain)  # 用 R 链对齐
    sup.apply(mob_atoms_rmsd)  # 把变换应用到 A+B 原子

    # 手动计算 RMSD
    diffs = [ref.get_coord() - mob.get_coord() for ref, mob in zip(ref_atoms_rmsd, mob_atoms_rmsd)]
    sq_diffs = [np.sum(d**2) for d in diffs]
    rmsd = np.sqrt(np.mean(sq_diffs))
    return rmsd

def main():
    parser = argparse.ArgumentParser(description="Compute CA-RMSD for one dock_IG_n folder")
    parser.add_argument("-i", "--input", required=True,
                        help="One dock_IG_n folder path (not the whole parent dir)")
    parser.add_argument("-o", "--output", required=True,
                        help="Output CSV file path")
    parser.add_argument("--ref_chains", nargs="+", default=["R"],
                        help="Chains used for alignment (default: R)")
    parser.add_argument("--rmsd_chains", nargs="+", default=["A", "B"],
                        help="Chains used for RMSD calculation (default: A B)")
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
        rmsd = calc_rmsd_with_ref_chain(ref_file, test_file,
                                        args.ref_chains, args.rmsd_chains)
        row.append(round(rmsd, 3))

    df = pd.DataFrame([row], index=[row_name], columns=col_names)
    df.to_csv(args.output)
    print(f"✅ Saved row for {row_name} to {args.output}")

if __name__ == "__main__":
    main()
