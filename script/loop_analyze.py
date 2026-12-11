#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import pandas as pd
import csv
import re
import argparse

# ---------------------------
# 参数解析
# ---------------------------
parser = argparse.ArgumentParser(description="Extract specific I_sc values from sorted Rosetta dock CSVs")
parser.add_argument("-i", "--input_dir", required=True, help="Input directory containing dock_IG_* folders")
parser.add_argument("-o", "--output_csv", required=True, help="Output summary CSV file path")
parser.add_argument(
    "-p", "--positions", 
    type=int, nargs="+", required=True,
    help="Row positions (1-based) to extract, e.g. -p 100 500 900"
)
args = parser.parse_args()

base_dir = args.input_dir
output_file = args.output_csv
positions = args.positions

# ---------------------------
# 自动检测所有 dock_IG_* 文件夹，并按数字排序
# ---------------------------
folders = [f for f in os.listdir(base_dir) if os.path.isdir(os.path.join(base_dir, f)) and f.startswith("dock_IG_")]
folders.sort(key=lambda x: int(re.search(r'dock_IG_(\d+)', x).group(1)))

# ---------------------------
# 写入输出 CSV
# ---------------------------
with open(output_file, "w", newline="") as f_out:
    writer = csv.writer(f_out)

    # 表头
    header = ["n"] + [f"I_sc_{p}" for p in positions]
    writer.writerow(header)

    for folder_name in folders:
        n_number = int(re.search(r'dock_IG_(\d+)', folder_name).group(1))
        sort_csv_path = os.path.join(base_dir, folder_name, "sorted.csv")
        
        if not os.path.exists(sort_csv_path):
            print(f"Warning: {sort_csv_path} does not exist, skipping.")
            writer.writerow([n_number] + [None] * len(positions))
            continue
        
        df = pd.read_csv(sort_csv_path)
        
        if "I_sc" not in df.columns:
            print(f"Warning: 'I_sc' column not found in {sort_csv_path}, skipping.")
            writer.writerow([n_number] + [None] * len(positions))
            continue
        
        I_sc_values = df["I_sc"].values

        row = [n_number]
        for p in positions:
            idx = p - 1  # 转换为 0-based
            val = I_sc_values[idx] if len(I_sc_values) > idx else None
            row.append(val)

        writer.writerow(row)

print(f"Summary CSV generated: {output_file}")
