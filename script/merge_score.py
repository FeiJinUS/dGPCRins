#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import glob
import csv
import argparse
import multiprocessing as mp
import fcntl

# -----------------------------
# Arguments
# -----------------------------
parser = argparse.ArgumentParser(
    description="Merge Rosetta *.sc files, rank by total_score and dG_separated, and symlink top N PDBs"
)
parser.add_argument(
    "-i", "--input_dir", required=True,
    help="Directory containing *.sc files"
)
parser.add_argument(
    "-o", "--output_dir", required=True,
    help="Directory to write merged.csv and symlinks"
)
parser.add_argument(
    "-ref_dir", "--ref_dir", required=True,
    help="Directory containing all reference PDB files"
)
parser.add_argument(
    "-n", "--top_n", type=int, default=100,
    help="Number of top structures to consider for each metric (default: 100)"
)
args = parser.parse_args()

INPUT_DIR = args.input_dir
OUTPUT_DIR = args.output_dir
REF_DIR = args.ref_dir
TOP_N = args.top_n
OUTPUT_CSV = os.path.join(OUTPUT_DIR, "merged.csv")

os.makedirs(OUTPUT_DIR, exist_ok=True)

# -----------------------------
# Load reference PDB files from folder
# -----------------------------
ref_paths = {}
pdb_files = glob.glob(os.path.join(REF_DIR, "*.pdb"))
for path in pdb_files:
    pdb_name = os.path.splitext(os.path.basename(path))[0]
    ref_paths[pdb_name] = path

# -----------------------------
# Collect .sc files
# -----------------------------
sc_files = sorted(glob.glob(os.path.join(INPUT_DIR, "*.sc")))
if not sc_files:
    raise RuntimeError(f"No .sc files found in {INPUT_DIR}")

# -----------------------------
# Worker: parse single .sc
# -----------------------------
def parse_sc(sc):
    pdb_name = os.path.splitext(os.path.basename(sc))[0]
    header = None
    data = None
    try:
        with open(sc, "r") as f:
            for line in f:
                if not line.startswith("SCORE:"):
                    continue
                parts = line.strip().split()
                if header is None and "total_score" in parts:
                    header = parts[1:]
                elif header is not None:
                    data = parts[1:]
                    break
    except Exception:
        return None, None
    if header is None or data is None:
        return None, None
    record = dict(zip(header, data))
    record["PDB"] = pdb_name
    return record, header

# -----------------------------
# Parallel parse
# -----------------------------
pool = mp.Pool(processes=mp.cpu_count())
results = pool.map(parse_sc, sc_files)
pool.close()
pool.join()

rows = []
all_fields = []

for record, header in results:
    if record is None:
        continue
    rows.append(record)
    for k in record:
        if k not in all_fields:
            all_fields.append(k)

all_fields = ["PDB"] + [f for f in all_fields if f != "PDB"]

# -----------------------------
# Write merged CSV
# -----------------------------
with open(OUTPUT_CSV, "w") as out:
    fcntl.flock(out, fcntl.LOCK_EX)
    writer = csv.DictWriter(out, fieldnames=all_fields)
    writer.writeheader()
    for r in rows:
        row = {k: r.get(k, "NA") for k in all_fields}
        writer.writerow(row)
    fcntl.flock(out, fcntl.LOCK_UN)

print(f">>> Merged {len(rows)} files into {OUTPUT_CSV}")

# -----------------------------
# Filter and rank
# -----------------------------
filtered_rows = []
for r in rows:
    try:
        r["total_score"] = float(r.get("total_score", "NA"))
        r["dG_separated"] = float(r.get("dG_separated", "NA"))
        filtered_rows.append(r)
    except ValueError:
        continue

# 排序并生成排名字典
sorted_total = sorted(filtered_rows, key=lambda x: x["total_score"])
total_ranks = {r["PDB"]: rank+1 for rank, r in enumerate(sorted_total)}

sorted_dG = sorted(filtered_rows, key=lambda x: x["dG_separated"])
dG_ranks = {r["PDB"]: rank+1 for rank, r in enumerate(sorted_dG)}

# 取两指标前 TOP_N 的 PDB 交集
top_total_set = set(r["PDB"] for r in sorted_total[:TOP_N])
top_dG_set = set(r["PDB"] for r in sorted_dG[:TOP_N])
top_both = top_total_set & top_dG_set

print(f">>> Number of structures in top {TOP_N} by both metrics: {len(top_both)}")

# -----------------------------
# Create symlinks with both rankings in filename
# -----------------------------
for pdb_name in sorted(top_both):
    src_path = ref_paths.get(pdb_name)
    if src_path and os.path.exists(src_path):
        t_rank = total_ranks[pdb_name]
        d_rank = dG_ranks[pdb_name]
        dst_link = os.path.join(OUTPUT_DIR, f"{t_rank}_{d_rank}_{pdb_name}.pdb")
        if os.path.exists(dst_link) or os.path.islink(dst_link):
            os.remove(dst_link)
        os.symlink(src_path, dst_link)
        print(f">>> Symlink: {src_path} -> {dst_link}")
    else:
        print(f">>> Reference PDB not found for {pdb_name}")
