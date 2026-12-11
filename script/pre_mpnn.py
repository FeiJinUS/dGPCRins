#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import json
from Bio import PDB
import sys

# ----------------------
# 命令行参数：输入 pdb 文件夹，输出文件夹
# ----------------------
if len(sys.argv) != 3:
    print("用法: python script.py /path/to/pdbdir /path/to/output_dir")
    sys.exit(1)

PDBDIR = sys.argv[1]
OUTPUT_DIR = sys.argv[2]
os.makedirs(OUTPUT_DIR, exist_ok=True)

# 获取所有 pdb 文件
pdb_files = sorted([f for f in os.listdir(PDBDIR) if f.endswith(".pdb")])

# ----------------------
# 1. 输出 pdb_ids.json
# ----------------------
pdb_ids = {os.path.join(PDBDIR, pdb): "" for pdb in pdb_files}
with open(os.path.join(OUTPUT_DIR, "pdb_ids.json"), "w") as f:
    json.dump(pdb_ids, f, indent=2)

# ----------------------
# 2. 标记 chain A+B 周围5Å的 chain R 残基
#    输出 redesigned_residues_multi.json
# ----------------------
parser = PDB.PDBParser(QUIET=True)
redesign_json = {}

for pdb_file in pdb_files:
    pdb_path = os.path.join(PDBDIR, pdb_file)
    structure = parser.get_structure(pdb_file, pdb_path)

    # 提取链
    chainA = structure[0]["A"]
    chainB = structure[0]["B"]
    chainR = structure[0]["R"]

    # 获取 A+B 所有原子
    ab_atoms = list(chainA.get_atoms()) + list(chainB.get_atoms())

    # 创建 NeighborSearch
    ns = PDB.NeighborSearch(list(chainR.get_atoms()))

    # 查找 5Å 内的 R 残基
    close_residues = set()
    for atom in ab_atoms:
        neighbors = ns.search(atom.coord, 5.0, level="R")
        for res in neighbors:
            close_residues.add(res)  # 保留 Residue 对象

    # 记录残基编号，用于 json
    close_res_ids = sorted([f"R{res.get_id()[1]}" for res in close_residues], key=lambda x: int(x[1:]))
    redesign_json[pdb_path] = " ".join(close_res_ids)

    # ----------------------
    # 3. 仅修改选中的 chain R 残基的 B-factor
    # ----------------------
    for res in close_residues:
        for atom in res.get_atoms():
            atom.set_bfactor(-200.0)

    # 输出 pdb 文件，名字加 _label
    base_name = os.path.splitext(pdb_file)[0]
    out_path = os.path.join(OUTPUT_DIR, f"{base_name}_label.pdb")
    io = PDB.PDBIO()
    io.set_structure(structure)
    io.save(out_path)

# 写入 json
with open(os.path.join(OUTPUT_DIR, "redesigned_residues_multi.json"), "w") as f:
    json.dump(redesign_json, f, indent=2)

print("处理完成，输出文件夹：", OUTPUT_DIR)
