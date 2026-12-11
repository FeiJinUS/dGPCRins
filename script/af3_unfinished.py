#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Ultra-fast AF3 unfinished filter (depth-controllable version)
Scans output_dir up to a specified depth for *_model.cif files.
"""

import os
import argparse
import time

def collect_done_prefixes(output_dir, cache_file=None, max_depth=2):
    """
    Collect *_model.cif file prefixes from output_dir up to max_depth.
    Uses caching if cache_file exists.
    max_depth: 1 = only root dir, 2 = root + first-level subdirs, etc.
    """
    # If cache exists, load directly
    if cache_file and os.path.exists(cache_file):
        with open(cache_file) as f:
            done = set(line.strip() for line in f if line.strip())
        print(f"[CACHE] Loaded {len(done)} done prefixes from cache file: {cache_file}")
        return done

    done = set()
    # Use os.walk with depth control
    for root, dirs, files in os.walk(output_dir, topdown=True):
        # Compute depth relative to output_dir
        rel_path = os.path.relpath(root, output_dir)
        if rel_path == '.':
            depth = 0
        else:
            depth = rel_path.count(os.sep) + 1   # root depth=0, subdir depth=1, ...

        # If current depth exceeds max_depth, prune further traversal
        if depth > max_depth:
            dirs.clear()
            continue

        # Scan files in current directory
        for f in files:
            if f.lower().endswith("_model.cif"):
                prefix = f[:-len("_model.cif")].lower()
                done.add(prefix)

        # If current depth == max_depth, prevent descending into subdirectories
        if depth == max_depth:
            dirs.clear()

    print(f"[INFO] Found {len(done)} *_model.cif file prefixes (maxdepth={max_depth})")

    # Write cache
    if cache_file:
        with open(cache_file, "w") as f:
            f.write("\n".join(sorted(done)) + "\n")
        print(f"[CACHE] Saved done prefixes to {cache_file}")

    return done


def filter_unfinished(input_list_file, done_prefixes, output_list_file):
    """
    Filter out JSONs that already have *_model.cif outputs.
    """
    with open(input_list_file) as f:
        lines = [line.strip() for line in f if line.strip()]

    done_prefixes_set = set(p.lower() for p in done_prefixes)
    unfinished = [
        line for line in lines
        if os.path.basename(line).replace(".json", "").lower() not in done_prefixes_set
    ]

    with open(output_list_file, "w") as f:
        f.write("\n".join(unfinished) + "\n")

    total = len(lines)
    done_count = total - len(unfinished)
    print(f"[SUMMARY] Total: {total} | Completed: {done_count} | Unfinished: {len(unfinished)}")
    if unfinished:
        print("[INFO] Example unfinished:", unfinished[:5])


def main():
    parser = argparse.ArgumentParser(
        description="Filter unfinished AF3 input JSONs (controllable scan depth)"
    )
    parser.add_argument("-i", "--input_list", required=True, help="Path to input JSON list file")
    parser.add_argument("-o", "--output_list", required=True, help="Path to output unfinished list")
    parser.add_argument("-d", "--output_dir", required=True, help="Path to AF3 output directory")
    parser.add_argument("--depth", type=int, default=2,
                        help="Scan depth: 1=only root, 2=root+1st-level subdirs, ... (default: 2)")
    parser.add_argument("--cache", action="store_true", help="Use cached done prefixes for speed")

    args = parser.parse_args()

    output_dir = os.path.abspath(args.output_dir)
    # Include depth in cache filename to avoid conflicts when depth changes
    cache_file = None
    if args.cache:
        cache_file = os.path.join(output_dir, f".done_prefixes.cache.depth{args.depth}")

    start = time.time()

    done_prefixes = collect_done_prefixes(output_dir, cache_file, max_depth=args.depth)
    filter_unfinished(args.input_list, done_prefixes, args.output_list)

    print(f"[INFO] Finished in {time.time() - start:.2f} seconds")


if __name__ == "__main__":
    main()