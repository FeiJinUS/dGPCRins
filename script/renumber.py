# -*- coding: utf-8 -*-

import os
import argparse

def link_pdb_files(input_dir, output_dir, prefix="sample"):
    # Create output directory if it doesn't exist
    os.makedirs(output_dir, exist_ok=True)

    # List all .pdb files in the input directory and sort them
    files = sorted([f for f in os.listdir(input_dir) if f.endswith(".pdb")])

    # Loop through the files and create symlinks with new names
    for i, filename in enumerate(files, start=1):
        old_path = os.path.join(input_dir, filename)
        new_name = f"{prefix}_{i}.pdb"
        new_path = os.path.join(output_dir, new_name)

        # Remove existing link if it already exists
        if os.path.exists(new_path):
            os.remove(new_path)

        # Create a symbolic link pointing to the original file
        os.symlink(old_path, new_path)
        print(f"{filename} -> {new_name} (symlink)")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Batch create symbolic links for PDB files with new names")
    parser.add_argument("input_dir", help="Input folder containing .pdb files")
    parser.add_argument("output_dir", help="Output folder to store renamed symlinks")
    parser.add_argument("-p", "--prefix", default="H1", help="Prefix for output files (default=H1)")
    args = parser.parse_args()

    link_pdb_files(args.input_dir, args.output_dir, args.prefix)
