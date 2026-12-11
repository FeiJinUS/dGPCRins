#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pandas as pd
import argparse
import os
import shutil

# ---------------------------
# 参数解析
# ---------------------------
parser = argparse.ArgumentParser(description="Convert Rosetta score file to CSV with SCORE column and sort by I_sc")
parser.add_argument("-i", "--input", required=True, help="Input Rosetta score file (e.g., IG.sc)")
parser.add_argument("-o", "--output", required=True, help="Output CSV file path")
parser.add_argument("-p", "--pdb_dir", required=True, help="Directory containing the PDB files")
parser.add_argument("-t", "--topn", type=int, default=1000, help="Number of top structures to copy (default: 1000)")
parser.add_argument("--outdir", default="top1000", help="Directory to store top PDBs (default: top1000)")
args = parser.parse_args()

# ---------------------------
# 读取文件
# ---------------------------
with open(args.input, 'r') as f:
    lines = f.readlines()

# 找到 SCORE: 列名行
for i, line in enumerate(lines):
    if line.startswith('SCORE:') and 'total_score' in line:
        header_line = line
        data_start = i + 1
        break
else:
    raise ValueError("未找到 SCORE: 列名行")

# 获取列名
cols = header_line.strip().split()

# 处理数据行
data = []
for l in lines[data_start:]:
    if not l.startswith('SCORE:'):
        continue
    parts = l.strip().split()
    score_col = parts[0]  # SCORE:
    row = [score_col] + parts[1:len(cols)-1] + [' '.join(parts[len(cols)-1:])]
    data.append(row)

# 创建 DataFrame（第一列是 SCORE:）
df = pd.DataFrame(data, columns=cols)

# 转换 I_sc 为数值型
df["I_sc"] = pd.to_numeric(df["I_sc"], errors="coerce")

# 按 I_sc 升序排序
df_sorted = df.sort_values(by="I_sc", ascending=True).reset_index(drop=True)

# 保存为 CSV
df_sorted.to_csv(args.output, index=False)
print(f"已输出排序后的 CSV: {args.output}")

# ---------------------------
# 拷贝 topN PDB 文件
# ---------------------------
topN_df = df_sorted.head(args.topn)

os.makedirs(args.outdir, exist_ok=True)

for desc in topN_df["description"]:
    pdb_file = os.path.join(args.pdb_dir, f"{desc}.pdb")
    if os.path.exists(pdb_file):
        shutil.copy(pdb_file, args.outdir)
    else:
        print(f"警告: {pdb_file} 不存在，跳过")

print(f"已拷贝前 {args.topn} 个 PDB 到文件夹: {args.outdir}")
