#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
link_ref_pdbs.py

- Finds matching reference structure files (.pdb or .cif) from ref_dir
- Matching rule: case-insensitive prefix match, allowing numbered suffixes (e.g. xxxx_0 ? xxxx)
- Creates symbolic links to matched references under postprocess_<input_basename>/ref/
- Writes summary log and CSV with matched pairs, including original ref path
- The symlink keeps the original filename (no _ref suffix)
"""

import argparse
from pathlib import Path
import csv
from datetime import datetime
import re


def normalize_pattern(name):
    return re.sub(r"_\d+$", "", name.lower())


def find_ref_structure(directory, pattern):
    pattern_base = normalize_pattern(pattern)
    for f in directory.iterdir():
        if not f.is_file() or f.suffix.lower() not in [".pdb", ".cif"]:
            continue
        name_lower = f.stem.lower()
        if name_lower == pattern_base or name_lower.startswith(pattern_base + "_"):
            return f
    return None


def main():
    parser = argparse.ArgumentParser(
        description="Link matching reference PDB/CIF structures into a new postprocess_<input_dir> folder."
    )
    parser.add_argument("iptm_dir", help="Directory containing filtered AF3 CIF links")
    parser.add_argument("--ref_dir", required=True, help="Directory containing reference PDB/CIF files")
    parser.add_argument("--output_dir", default=None, help="Output directory")
    args = parser.parse_args()

    iptm_dir = Path(args.iptm_dir).resolve()
    ref_dir = Path(args.ref_dir).resolve()
    output_dir = Path(args.output_dir).resolve() if args.output_dir else iptm_dir.parent / f"postprocess_{iptm_dir.name}"
    output_dir.mkdir(parents=True, exist_ok=True)

    ref_out_dir = output_dir / "ref"
    ref_out_dir.mkdir(exist_ok=True)

    csv_path = output_dir / "ref_links.csv"
    log_path = output_dir / "link_ref_log.txt"

    linked_count = skipped_count = total_cifs = 0
    results = []

    for cif_file in sorted(iptm_dir.glob("*.cif")):
        total_cifs += 1
        basename = cif_file.stem

        ref_file = find_ref_structure(ref_dir, basename)
        if ref_file:
            dest_ref = ref_out_dir / ref_file.name  # keep original filename
            if not dest_ref.exists():
                dest_ref.symlink_to(ref_file.resolve())
            linked_count += 1
            results.append({
                "basename": basename,
                "cif_link": str(cif_file),
                "ref_link": str(dest_ref),
                "ref_source_path": str(ref_file.resolve())
            })
        else:
            skipped_count += 1
            results.append({
                "basename": basename,
                "cif_link": str(cif_file),
                "ref_link": "",
                "ref_source_path": ""
            })

    # Write CSV
    with open(csv_path, "w", newline="") as csvf:
        writer = csv.DictWriter(csvf, fieldnames=["basename", "cif_link", "ref_link", "ref_source_path"])
        writer.writeheader()
        writer.writerows(results)

    # Write log
    with open(log_path, "w") as logf:
        logf.write(f"Run time: {datetime.now()}\n")
        logf.write(f"Input CIF directory: {iptm_dir}\n")
        logf.write(f"Reference directory: {ref_dir}\n")
        logf.write(f"Output directory: {output_dir}\n\n")
        logf.write(f"Total CIFs scanned: {total_cifs}\n")
        logf.write(f"Linked reference structures: {linked_count}\n")
        logf.write(f"Skipped (no matching ref file): {skipped_count}\n")
        logf.write(f"CSV written to: {csv_path}\n")

    print(f"\nTotal CIFs scanned: {total_cifs}")
    print(f"Linked reference structures: {linked_count}")
    print(f"Skipped (no matching ref file): {skipped_count}")
    print(f"Output directory: {output_dir}")
    print(f"CSV written to: {csv_path}")
    print(f"Log written to: {log_path}\n")


if __name__ == "__main__":
    main()
