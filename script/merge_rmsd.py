#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import glob
import pandas as pd
import argparse

def main():
    parser = argparse.ArgumentParser(description="Merge dock_IG_n CSV files into a total matrix")
    parser.add_argument("-i", "--input_dir", required=True,
                        help="Directory containing dock_IG_*.csv files")
    parser.add_argument("-o", "--output", required=True,
                        help="Output CSV file path")
    args = parser.parse_args()

    input_dir = args.input_dir
    output_file = args.output

    # 找到所有 dock_IG_*.csv 文件
    csv_files = glob.glob(os.path.join(input_dir, "dock_IG_*.csv"))
    if len(csv_files) == 0:
        print(f"?? No dock_IG_*.csv files found in {input_dir}")
        return

    # 按文件名中的数字排序，严格从小到大
    csv_files = sorted(csv_files, key=lambda x: int(os.path.basename(x).split("_")[-1].split(".")[0]))

    dfs = []
    for f in csv_files:
        df = pd.read_csv(f, index_col=0)
        dfs.append(df)

    # 拼接成一个大 DataFrame
    total_df = pd.concat(dfs)

    # 按 dock_IG_n 的数字严格排序行
    total_df = total_df.sort_index(key=lambda x: pd.to_numeric(x.str.split("_").str[-1]))

    # 保存
    total_df.to_csv(output_file)
    print(f"? Merged {len(csv_files)} files into {output_file}")

if __name__ == "__main__":
    main()
