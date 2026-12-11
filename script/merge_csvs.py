#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import glob
import pandas as pd
import argparse

def merge_csvs(input_dir, output_csv):
    """Merge all pack_*_filter.csv files in input_dir into a single CSV"""
    csv_files = sorted(glob.glob(os.path.join(input_dir, "pack_*_filter.csv")))
    if not csv_files:
        print(f"[INFO] No CSV files found in {input_dir}")
        return

    print(f"[INFO] Found {len(csv_files)} CSV files, merging...")
    df_list = []
    for csv_file in csv_files:
        df = pd.read_csv(csv_file)
        df_list.append(df)

    merged_df = pd.concat(df_list, ignore_index=True)
    merged_df.to_csv(output_csv, index=False)
    print(f"[INFO] Merged CSV saved as {output_csv}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Merge multiple pack_*_filter.csv into filtered.csv")
    parser.add_argument("-i", "--input_dir", required=True, help="Directory containing pack_*_filter.csv files")
    parser.add_argument("-o", "--output_csv", required=True, help="Output merged CSV file (e.g., filtered.csv)")
    args = parser.parse_args()

    merge_csvs(args.input_dir, args.output_csv)
