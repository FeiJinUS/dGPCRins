#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import argparse
import pandas as pd
import shutil

def merge_filtered_scores_single(subfolder_path, score_threshold=-20.0):
    """Process only a single pack_n subfolder"""
    all_dfs = []

    for file in os.listdir(subfolder_path):
        if not file.endswith(".sc"):
            continue

        sc_file = os.path.join(subfolder_path, file)
        with open(sc_file) as f:
            lines = [line.strip().split() for line in f if line.startswith("SCORE:")]

        if not lines:
            continue

        header = lines[0][1:]
        data = [row[1:] for row in lines[1:]]
        df = pd.DataFrame(data, columns=header)
        df["total_score"] = df["total_score"].astype(float)
        df = df[df["total_score"] < score_threshold]
        if df.empty:
            continue

        if "description" in df.columns:
            folder_name = os.path.basename(subfolder_path)
            df["description"] = folder_name + "_" + df["description"]

        all_dfs.append(df)

    if all_dfs:
        merged = pd.concat(all_dfs, ignore_index=True)
        merged = merged.sort_values("total_score")
        return merged
    else:
        return None


def copy_all_pdbs(merged_df, workdir, output_dir):
    """Copy all PDB files corresponding to descriptions in merged_df to output_dir"""
    os.makedirs(output_dir, exist_ok=True)
    selected_descriptions = merged_df["description"].tolist()

    print(f"[INFO] Total PDB files to copy: {len(selected_descriptions)}")

    for description in selected_descriptions:
        parts = description.split("_", 2)
        if len(parts) < 3:
            print(f"[WARN] Invalid description format: {description}")
            continue

        folder_prefix = "_".join(parts[:2])
        file_suffix = "_".join(parts[2:])
        src_folder = os.path.join(workdir, folder_prefix)
        pdb_file = os.path.join(src_folder, f"{file_suffix}.pdb")

        if not os.path.isfile(pdb_file):
            print(f"[WARN] PDB file not found: {pdb_file}, skipping")
            continue

        dst_path = os.path.join(output_dir, description + ".pdb")
        shutil.copy(pdb_file, dst_path)
        print(f"[INFO] Copy {pdb_file} to {dst_path}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input_dir", required=True, help="Single pack_n subfolder")
    parser.add_argument("-o", "--output_csv", required=True, help="Output CSV file")
    parser.add_argument("-d", "--filtered_dir", required=True, help="Directory to copy PDB files")
    parser.add_argument("--score_threshold", type=float, default=-20.0)
    args = parser.parse_args()

    merged_df = merge_filtered_scores_single(args.input_dir, args.score_threshold)
    if merged_df is None or merged_df.empty:
        print(f"[INFO] No rows meet criteria in {args.input_dir}")
        exit(0)

    merged_df.to_csv(args.output_csv, index=False)
    copy_all_pdbs(merged_df, os.path.dirname(args.input_dir), args.filtered_dir)
