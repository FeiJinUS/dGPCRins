import os
import argparse
import pandas as pd
import shutil
import random
import numpy as np

def merge_filtered_scores(workdir, score_threshold=-20.0):
    """遍历每个子目录 pack_n，筛选 total_score < 阈值的行，修改 description，并合并"""
    all_dfs = []

    for subfolder in sorted(os.listdir(workdir)):
        subfolder_path = os.path.join(workdir, subfolder)
        if not os.path.isdir(subfolder_path):
            continue

        for file in os.listdir(subfolder_path):
            if not file.endswith(".sc"):
                continue

            sc_file = os.path.join(subfolder_path, file)
            with open(sc_file) as f:
                lines = [line.strip().split() for line in f if line.startswith("SCORE:")]

            if not lines:
                continue

            header = lines[0][1:]  # 去掉 SCORE:
            data = [row[1:] for row in lines[1:]]
            df = pd.DataFrame(data, columns=header)
            df["total_score"] = df["total_score"].astype(float)

            # 筛选 total_score < 阈值
            df = df[df["total_score"] < score_threshold]
            if df.empty:
                continue

            # 修改 description，加子文件夹前缀
            if "description" in df.columns:
                df["description"] = subfolder + "_" + df["description"]

            all_dfs.append(df)

    if all_dfs:
        merged = pd.concat(all_dfs, ignore_index=True)
        merged = merged.sort_values("total_score")  # 按 total_score 升序
        return merged
    else:
        return None


def copy_binned_pdbs(merged_df, workdir, output_dir, num_bins=100):
    """根据 total_score 均匀分区，每个区间随机拷贝一个 PDB"""
    os.makedirs(output_dir, exist_ok=True)

    scores = merged_df["total_score"].values
    min_score = scores.min()
    max_score = scores.max()
    bins = np.linspace(min_score, max_score, num_bins + 1)

    selected_descriptions = []

    for i in range(num_bins):
        # 找到该区间的数据
        mask = (scores >= bins[i]) & (scores < bins[i + 1])
        interval_df = merged_df[mask]
        if interval_df.empty:
            continue

        # 随机选一个 description
        desc = random.choice(interval_df["description"].tolist())
        selected_descriptions.append(desc)

    print(f"[INFO] 总共选择 {len(selected_descriptions)} 个 PDB 进行拷贝")

    for description in selected_descriptions:
        parts = description.split("_", 2)
        if len(parts) < 3:
            print(f"[WARN] description 格式异常: {description}")
            continue

        folder_prefix = "_".join(parts[:2])
        file_suffix = "_".join(parts[2:])
        src_folder = os.path.join(workdir, folder_prefix)
        pdb_file = os.path.join(src_folder, f"{file_suffix}.pdb")

        if not os.path.isfile(pdb_file):
            print(f"[WARN] 找不到 {pdb_file}, 跳过")
            continue

        dst_path = os.path.join(output_dir, description + ".pdb")
        shutil.copy(pdb_file, dst_path)
        print(f"[INFO] 拷贝 {pdb_file} → {dst_path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Merge .sc and copy binned PDBs.")
    parser.add_argument("-i", "--input", required=True, help="输入目录，包含 pack_n 子目录")
    parser.add_argument("-o", "--output_csv", required=True, help="合并后的 CSV 输出路径")
    parser.add_argument("-d", "--filtered_dir", required=True, help="筛选后 PDB 文件拷贝目录")
    parser.add_argument("--score_threshold", type=float, default=-20.0, help="total_score 筛选阈值")
    parser.add_argument("--num_bins", type=int, default=100, help="均分区间数量")
    args = parser.parse_args()

    merged_df = merge_filtered_scores(args.input, args.score_threshold)
    if merged_df is None or merged_df.empty:
        print("[INFO] 没有找到满足条件的行")
        exit(0)

    merged_df.to_csv(args.output_csv, index=False)
    print(f"[OK] 合并 CSV 保存到 {args.output_csv}, 共 {len(merged_df)} 条结果")

    copy_binned_pdbs(merged_df, args.input, args.filtered_dir, args.num_bins)
