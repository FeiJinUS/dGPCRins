# -*- coding: utf-8 -*-
#!/usr/bin/env python3
"""
extract_and_link_af3_parallel_model_link.py

Multi-CPU version of extract_and_link_af3.py
Modified: link only *_model.cif instead of the entire subdirectory.
"""

import argparse
import json
import csv
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing


def to_float_safe(x):
    """Safely convert to float, return None if fails"""
    try:
        return float(x)
    except Exception:
        return None


def process_subdir(subdir_str, ptm_cutoff, iptm_cutoff):
    """
    Process a single AF3 output subdirectory:
      - read *_summary_confidences.json
      - return ptm/iptm info and paths
    """
    subdir = Path(subdir_str)
    summary_candidates = list(subdir.glob("*_summary_confidences.json"))
    if not summary_candidates:
        print(f"[SKIP] {subdir} - no summary file")
        return None

    summary_file = summary_candidates[0]
    try:
        data = json.loads(summary_file.read_text())
    except Exception as e:
        print(f"[ERROR] cannot read/parse {summary_file}: {e}")
        return None

    basename = subdir.name
    ptm = to_float_safe(data.get("ptm"))
    iptm = to_float_safe(data.get("iptm"))
    ranking_score = to_float_safe(data.get("ranking_score"))

    link_ptm = ptm is not None and ptm > ptm_cutoff
    link_iptm = link_ptm and iptm is not None and iptm > iptm_cutoff

    model_file = subdir / f"{basename}_model.cif"
    if not model_file.exists():
        print(f"[WARN] Missing model file: {model_file}")
        return {
            "basename": basename,
            "ptm": ptm,
            "iptm": iptm,
            "ranking_score": ranking_score,
            "link_ptm": False,
            "link_iptm": False,
            "model_path": None,
        }

    return {
        "basename": basename,
        "ptm": ptm,
        "iptm": iptm,
        "ranking_score": ranking_score,
        "link_ptm": link_ptm,
        "link_iptm": link_iptm,
        "model_path": str(model_file),
    }


def main():
    p = argparse.ArgumentParser(description="Extract AF3 metrics and link ptm/iptm filtered *_model.cif files (multi-CPU).")
    p.add_argument("input_dir", help="Parent directory containing AF3 output subdirectories")
    p.add_argument("--output_dir", default=None,
                   help="Directory to store CSV and links. Default: <parent_of_input>/ptm_<input_basename>")
    p.add_argument("--ptm_cutoff", type=float, default=0.5, help="PTM cutoff for linking (default 0.5)")
    p.add_argument("--iptm_cutoff", type=float, default=0.6, help="iPTM cutoff for linking into iptm/ (default 0.6)")
    p.add_argument("--sort_by", choices=["ranking_score", "ptm", "iptm"], default="ptm",
                   help="Field to sort CSV by (default: ptm)")
    p.add_argument("--n_cpu", type=int, default=multiprocessing.cpu_count(),
                   help="Number of CPUs to use (default: all)")
    args = p.parse_args()

    parent_dir = Path(args.input_dir).resolve()
    if not parent_dir.is_dir():
        raise SystemExit(f"input_dir not found or not a directory: {parent_dir}")

    # prepare output dirs
    if args.output_dir:
        output_dir = Path(args.output_dir).resolve()
    else:
        output_dir = parent_dir.parent / f"ptm_{parent_dir.name}"
    output_dir.mkdir(parents=True, exist_ok=True)

    ptm_dir = output_dir / "ptm"
    iptm_dir = output_dir / "iptm"
    ptm_dir.mkdir(exist_ok=True)
    iptm_dir.mkdir(exist_ok=True)

    csv_path = output_dir / f"ptm_{parent_dir.name}.csv"

    subdirs = [d for d in sorted(parent_dir.iterdir()) if d.is_dir()]
    total_dirs = len(subdirs)
    results = []
    linked_ptm_count = 0
    linked_iptm_count = 0
    skipped_no_summary = 0

    # Multi-CPU
    with ProcessPoolExecutor(max_workers=args.n_cpu) as executor:
        futures = {executor.submit(process_subdir, str(sub), args.ptm_cutoff, args.iptm_cutoff): sub for sub in subdirs}

        for fut in as_completed(futures):
            sub = futures[fut]
            try:
                res = fut.result()
            except Exception as e:
                print(f"[ERROR] processing {sub}: {e}")
                continue

            if res is None:
                skipped_no_summary += 1
                continue

            results.append(res)

            if res["link_ptm"] and res["model_path"]:
                src = Path(res["model_path"])
                dest = ptm_dir / f"{res['basename']}.cif"
                if not dest.exists():
                    dest.symlink_to(src)
                linked_ptm_count += 1

                if res["link_iptm"]:
                    dest_iptm = iptm_dir / f"{res['basename']}.cif"
                    if not dest_iptm.exists():
                        dest_iptm.symlink_to(src)
                    linked_iptm_count += 1

    # Sort results
    def sort_key(row):
        val = row.get(args.sort_by)
        return val if isinstance(val, (int, float)) else -1
    results.sort(key=sort_key, reverse=True)

    # Write CSV
    fieldnames = ["basename", "ptm", "iptm", "ranking_score"]
    with open(csv_path, "w", newline="") as csvf:
        writer = csv.DictWriter(csvf, fieldnames=fieldnames)
        writer.writeheader()
        for r in results:
            writer.writerow({k: r.get(k, "") for k in fieldnames})

    # Summary
    print(f"\nTotal directories scanned: {total_dirs}")
    print(f"Skipped (no summary file or parse error): {skipped_no_summary}")
    print(f"Linked ptm>{args.ptm_cutoff} -> {ptm_dir} : {linked_ptm_count}")
    print(f"Linked iptm>{args.iptm_cutoff} -> {iptm_dir} : {linked_iptm_count}")
    print(f"CSV written to: {csv_path}\n")


if __name__ == "__main__":
    main()
