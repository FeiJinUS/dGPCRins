#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
extract_and_link_iptm_af3_parallel_range.py (ASCII-safe, multi-CPU version)

Usage:
  python extract_and_link_iptm_af3_parallel_range.py /path/to/af3_outputs
  python extract_and_link_iptm_af3_parallel_range.py /path/to/af3_outputs --iptm_range 0.6-0.8 --ptm_cutoff 0.5 --nproc 8

Description:
  Parallel version: filter AlphaFold3 output directories by iptm within a range and ptm >= cutoff.
  Each subdirectory is processed in parallel using multiple CPU cores.
  Linked CIFs are stored in <output_dir>/filter/.
"""

import argparse
import json
import csv
from pathlib import Path
from datetime import datetime
from concurrent.futures import ProcessPoolExecutor, as_completed
import os


def to_float_safe(x):
    try:
        return float(x)
    except Exception:
        return None


def process_subdir(sub_path, iptm_min, iptm_max, ptm_cutoff, filter_dir):
    """Process one AF3 subdirectory. Returns (basename, record dict)."""
    basename = sub_path.name
    record = {
        "basename": basename,
        "ptm": "",
        "iptm": "",
        "ranking_score": "",
        "cif_link": "",
        "status": ""
    }

    # Find summary JSON
    summary_candidates = list(sub_path.glob("*_summary_confidences.json"))
    if not summary_candidates:
        record["status"] = "skipped_no_summary"
        return record
    summary_file = summary_candidates[0]

    try:
        data = json.loads(summary_file.read_text())
    except Exception as e:
        record["status"] = f"skipped_json_error: {e}"
        return record

    ptm = to_float_safe(data.get("ptm"))
    iptm = to_float_safe(data.get("iptm"))
    ranking_score = to_float_safe(data.get("ranking_score"))

    record.update({
        "ptm": "" if ptm is None else ptm,
        "iptm": "" if iptm is None else iptm,
        "ranking_score": "" if ranking_score is None else ranking_score,
    })

    cif_file = sub_path / f"{basename}_model.cif"
    if not cif_file.exists():
        record["status"] = "skipped_no_cif"
        return record

    # Apply filters
    # Require iptm > iptm_min and iptm <= iptm_max
    if iptm is None or iptm <= iptm_min or iptm > iptm_max:
        record["status"] = f"skipped_out_of_iptm_range({iptm_min}-{iptm_max})"
        return record
    if ptm is None or ptm < ptm_cutoff:
        record["status"] = f"skipped_low_ptm(< {ptm_cutoff})"
        return record

    # Passed filter ¡ú link in <output_dir>/filter/
    dest_link = filter_dir / f"{basename}.cif"
    if not dest_link.exists():
        try:
            dest_link.symlink_to(cif_file.resolve())
        except FileExistsError:
            pass
    record.update({
        "cif_link": str(dest_link),
        "status": "linked"
    })
    return record


def main():
    p = argparse.ArgumentParser(
        description="Parallel filter for AF3 outputs by iptm range and ptm>=cutoff."
    )
    p.add_argument("input_dir", help="Parent directory containing AF3 output subdirectories")
    p.add_argument("--output_dir", default=None,
                   help="Directory to store CSV, log, and links. Default: <parent>/iptm_<input_basename>")
    p.add_argument("--iptm_cutoff", type=float, default=0.6, help="iPTM lower cutoff (default 0.6)")
    p.add_argument("--iptm_range", type=str, default=None,
                   help="iPTM range, format: min-max, e.g., 0.6-0.8. Overrides --iptm_cutoff if set")
    p.add_argument("--ptm_cutoff", type=float, default=0.5, help="PTM cutoff (default 0.5)")
    p.add_argument("--nproc", type=int, default=os.cpu_count(),
                   help="Number of CPU cores to use (default: all available)")
    args = p.parse_args()

    parent_dir = Path(args.input_dir).resolve()
    if not parent_dir.is_dir():
        raise SystemExit(f"input_dir not found or not a directory: {parent_dir}")

    if args.output_dir:
        output_dir = Path(args.output_dir).resolve()
    else:
        output_dir = parent_dir.parent / f"iptm_{parent_dir.name}"
    output_dir.mkdir(parents=True, exist_ok=True)

    # Create filter subfolder for linked CIFs
    filter_dir = output_dir / "filter"
    filter_dir.mkdir(exist_ok=True)

    # Determine iptm range
    if args.iptm_range:
        try:
            iptm_min, iptm_max = map(float, args.iptm_range.split('-'))
        except Exception:
            raise SystemExit(f"Invalid iptm_range format: {args.iptm_range}, should be min-max like 0.6-0.8")
    else:
        iptm_min = args.iptm_cutoff
        iptm_max = 1.0

    csv_path = output_dir / f"iptm_{parent_dir.name}.csv"
    log_path = output_dir / "log.txt"

    subdirs = sorted([d for d in parent_dir.iterdir() if d.is_dir()])
    total_dirs = len(subdirs)
    results = []

    print(f"Processing {total_dirs} subdirectories using {args.nproc} CPUs...")
    print(f"iPTM range: >{iptm_min}-{iptm_max}, PTM cutoff: {args.ptm_cutoff}")

    with ProcessPoolExecutor(max_workers=args.nproc) as executor:
        futures = {
            executor.submit(process_subdir, sub, iptm_min, iptm_max, args.ptm_cutoff, filter_dir): sub
            for sub in subdirs
        }

        for i, fut in enumerate(as_completed(futures), start=1):
            rec = fut.result()
            results.append(rec)
            if i % 20 == 0 or i == total_dirs:
                print(f"Processed {i}/{total_dirs} directories...", end="\r")

    # Sort results by iptm descending
    results.sort(key=lambda r: (r.get("iptm") if isinstance(r.get("iptm"), (float, int)) else -1), reverse=True)

    # Write CSV
    fieldnames = ["basename", "ptm", "iptm", "ranking_score", "cif_link", "status"]
    with open(csv_path, "w", newline="") as csvf:
        writer = csv.DictWriter(csvf, fieldnames=fieldnames)
        writer.writeheader()
        for r in results:
            writer.writerow(r)

    # Summarize stats
    linked_count = sum(1 for r in results if r["status"] == "linked")
    skipped_no_summary = sum(1 for r in results if "no_summary" in r["status"])
    skipped_out_of_iptm_range = sum(1 for r in results if "out_of_iptm_range" in r["status"])
    skipped_low_ptm = sum(1 for r in results if "low_ptm" in r["status"])
    skipped_no_cif = sum(1 for r in results if "no_cif" in r["status"])

    with open(log_path, "w") as logf:
        logf.write(f"Run time: {datetime.now()}\n")
        logf.write(f"Input directory: {parent_dir}\n")
        logf.write(f"Output directory: {output_dir}\n")
        logf.write(f"Filter directory: {filter_dir}\n")
        logf.write(f"iPTM range: >{iptm_min}-{iptm_max}, PTM cutoff: {args.ptm_cutoff}\n")
        logf.write(f"CPUs used: {args.nproc}\n\n")
        logf.write(f"Total directories scanned: {total_dirs}\n")
        logf.write(f"Skipped (no summary file): {skipped_no_summary}\n")
        logf.write(f"Skipped (iptm out of range): {skipped_out_of_iptm_range}\n")
        logf.write(f"Skipped (low ptm < {args.ptm_cutoff}): {skipped_low_ptm}\n")
        logf.write(f"Skipped (no *_model.cif found): {skipped_no_cif}\n")
        logf.write(f"Linked cif files: {linked_count}\n")
        logf.write(f"CSV written to: {csv_path}\n")

    print(f"\nDone. Scanned {total_dirs} directories using {args.nproc} CPUs.")
    print(f"Linked cif files: {linked_count}")
    print(f"Filtered CIFs directory: {filter_dir}")
    print(f"CSV: {csv_path}")
    print(f"Log: {log_path}\n")


if __name__ == "__main__":
    main()
