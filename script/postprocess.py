#!/usr/bin/env python3  
# -*- coding: utf-8 -*-

"""
postprocess_fibonacci.py (fixed for CIF reference and robust residue numbering)
"""

import os
import numpy as np
import pandas as pd
from Bio import PDB
from pathlib import Path
from multiprocessing import Pool, cpu_count

# ------------------------------
# Alignment residue parsing
# ------------------------------
def parse_align_residues(spec: str):
    mapping = {}
    for chain_block in spec.split(";"):
        chain_block = chain_block.strip()
        if not chain_block:
            continue
        chain_id, ranges = chain_block.split(":")
        ranges = ranges.strip()
        if ranges.lower() == "all":
            mapping[chain_id] = "all"
        else:
            mapping[chain_id] = []
            for r in ranges.split(","):
                start, end = r.split("-")
                mapping[chain_id].append((int(start), int(end)))
    return mapping

# ------------------------------
# Geometry and alignment helpers
# ------------------------------
def fibonacci_sphere_vectors(N):
    phi = (1 + 5**0.5) / 2
    vectors = []
    for i in range(N):
        z = 1 - 2 * i / (N - 1)
        r = np.sqrt(1 - z * z)
        theta = 2 * np.pi * i / phi
        vec = np.array([r * np.cos(theta), r * np.sin(theta), z])
        vectors.append(vec / np.linalg.norm(vec))
    return np.array(vectors)

def get_chain_centroid(structure, chain_id):
    coords = [atom.get_coord() for atom in structure[0][chain_id].get_atoms()]
    return np.mean(coords, axis=0)

def get_insulin_chain_ids(structure):
    model = structure[0]
    chains = []
    for ch in ("A", "B"):
        if ch in model:
            chains.append(ch)
    if not chains:
        # If no A/B, try to use the only chain present
        all_chains = list(model.child_dict.keys())
        if len(all_chains) == 1:
            print(f"[INFO] No A/B chains, using single chain '{all_chains[0]}' as insulin.")
            return all_chains
        raise ValueError("No insulin chain found (A/B) and cannot auto-detect.")
    return chains

def get_common_subset_ca_atoms(ref_structure, target_structure, align_residues):
    """Extract CA atoms from common chains with robust residue numbering."""
    ref_model = ref_structure[0]
    tgt_model = target_structure[0]

    common_chains = set(ref_model.child_dict.keys()) & set(tgt_model.child_dict.keys())

    ref_atoms = []
    tgt_atoms = []

    for chain_id, ranges in align_residues.items():
        if chain_id not in common_chains:
            # Try to map if target has only one chain
            if len(tgt_model.child_dict) == 1 and chain_id in ref_model:
                only_tgt_chain = next(iter(tgt_model.child_dict.keys()))
                print(f"[INFO] Chain '{chain_id}' not in target; using target chain '{only_tgt_chain}'.")
                tgt_chain = tgt_model[only_tgt_chain]
                ref_chain = ref_model[chain_id]
            else:
                continue
        else:
            ref_chain = ref_model[chain_id]
            tgt_chain = tgt_model[chain_id]

        # Collect CA atoms with integer residue numbers (ignore insertion codes)
        ref_res = {}
        for r in ref_chain:
            if "CA" in r:
                try:
                    resid = int(r.id[1])  # force integer
                    ref_res[resid] = r["CA"]
                except (ValueError, TypeError):
                    continue
        tgt_res = {}
        for r in tgt_chain:
            if "CA" in r:
                try:
                    resid = int(r.id[1])
                    tgt_res[resid] = r["CA"]
                except (ValueError, TypeError):
                    continue

        common_resids = set(ref_res.keys()) & set(tgt_res.keys())
        for resid in sorted(common_resids):
            keep = False
            if ranges == "all":
                keep = True
            else:
                for start, end in ranges:
                    if start <= resid <= end:
                        keep = True
                        break
            if keep:
                ref_atoms.append(ref_res[resid])
                tgt_atoms.append(tgt_res[resid])

    return ref_atoms, tgt_atoms

def align_to_reference(ref_structure, target_structure, align_residues):
    ref_atoms, tgt_atoms = get_common_subset_ca_atoms(ref_structure, target_structure, align_residues)
    if len(ref_atoms) == 0:
        raise ValueError("No common CA atoms found for alignment.")
    sup = PDB.Superimposer()
    sup.set_atoms(ref_atoms, tgt_atoms)
    sup.apply(target_structure.get_atoms())
    return float(sup.rms)

def find_nearest_fibonacci(vec, fib_vectors):
    """
    Find the Fibonacci direction index with positive dot product (same hemisphere).
    Returns 1-based index, or None if no positive dot product exists.
    """
    vec = vec / np.linalg.norm(vec)
    dots = fib_vectors @ vec
    # Keep only indices with positive dot product (same direction)
    positive_mask = dots > 0
    if not np.any(positive_mask):
        return None
    # Among positive ones, choose the one with largest dot product (smallest angle)
    idx = np.argmax(dots[positive_mask])
    original_idx = np.where(positive_mask)[0][idx]
    return original_idx + 1

def compute_contact_info(structure):
    model = structure[0]
    if "R" not in model:
        raise ValueError("Chain R not found.")
    centroid_R = get_chain_centroid(structure, "R")
    insulin_chains = get_insulin_chain_ids(structure)
    insulin_atoms = []
    for ch in insulin_chains:
        for atom in model[ch].get_atoms():
            insulin_atoms.append((ch, atom.get_parent().id[1], atom.get_coord()))
    if len(insulin_atoms) == 0:
        return np.nan, None, None
    coords = np.array([x[2] for x in insulin_atoms])
    dists = np.linalg.norm(coords - centroid_R, axis=1)
    idx = np.argmin(dists)
    dist = float(dists[idx])
    ch, res, _ = insulin_atoms[idx]
    return dist, ch, res

def safe_symlink(src, dst):
    src_real = os.path.realpath(src)
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    if os.path.islink(dst) or os.path.exists(dst):
        os.remove(dst)
    os.symlink(src_real, dst)

# ------------------------------
# Core structure processing
# ------------------------------
def process_single_structure(args):
    fpath, ref, fib_vecs, do_fib, do_rmsd, do_contact, align_residues = args
    parser = PDB.PDBParser(QUIET=True) if fpath.suffix == ".pdb" else PDB.MMCIFParser(QUIET=True)
    s = parser.get_structure(fpath.stem, str(fpath))

    rmsd = None
    if do_rmsd and ref is not None and fpath.name != "insulin_mc4r.pdb":
        try:
            rmsd = align_to_reference(ref, s, align_residues)
        except Exception as e:
            print(f"[WARN] RMSD alignment failed for {fpath.name}: {e}", flush=True)
            rmsd = np.nan
    elif do_rmsd:
        rmsd = 0.0

    fib_idx = None
    if do_fib and ref is not None:
        insulin_chains = get_insulin_chain_ids(s)
        if insulin_chains:
            centroids = [get_chain_centroid(s, c) for c in insulin_chains]
            cAB = np.mean(centroids, axis=0)
            cR = get_chain_centroid(s, "R")
            # Compute vector from insulin to R
            vec = cR - cAB
            fib_idx = find_nearest_fibonacci(vec, fib_vecs)
            if fib_idx is None:
                print(f"[INFO] No positive dot product for {fpath.name}, skipping Fibonacci classification.", flush=True)

    contact = None
    if do_contact:
        try:
            contact = compute_contact_info(s)
        except Exception as e:
            print(f"[WARN] Contact computation failed for {fpath.name}: {e}", flush=True)
            contact = (np.nan, None, None)

    return (fpath.name, fib_idx, rmsd, contact)

# ------------------------------
# Filtering contacts by cutoff
# ------------------------------
def filter_contact_sites(output_dir, contact_cutoff):
    log_lines = []
    total_checked, total_kept, total_removed = 0, 0, 0
    for site_dir in sorted(Path(output_dir).iterdir()):
        if not site_dir.is_dir():
            continue
        site_csv = site_dir / f"{site_dir.name}_contact.csv"
        if not site_csv.exists():
            continue
        df = pd.read_csv(site_csv)
        kept = df[df["min_distance_AB_to_R"] < contact_cutoff]
        removed = df[df["min_distance_AB_to_R"] >= contact_cutoff]
        log_path = site_dir / "filter_log.txt"
        with open(log_path, "w") as logf:
            logf.write(f"Contact cutoff = {contact_cutoff}\n")
            logf.write(f"Checked: {len(df)}\nKept: {len(kept)}\nRemoved: {len(removed)}\n\n")
            logf.write(f"Kept ({len(kept)}):\n")
            for s in kept["structure"]:
                logf.write(f"  {s}\n")
            logf.write(f"\nRemoved ({len(removed)}):\n")
            for s in removed["structure"]:
                logf.write(f"  {s}\n")
        for s in removed["structure"]:
            f = site_dir / s
            if f.exists() and os.path.islink(f):
                f.unlink()
        log_lines.append(f"{site_dir.name}: checked {len(df)}, kept {len(kept)}, removed {len(removed)}")
        total_checked += len(df)
        total_kept += len(kept)
        total_removed += len(removed)
    summary = Path(output_dir) / "contact_filter_summary.log"
    with open(summary, "w") as f:
        f.write(f"Contact cutoff = {contact_cutoff}\n\n")
        f.write("\n".join(log_lines))
        f.write("\n\n=== Overall Summary ===\n")
        f.write(f"Total checked: {total_checked}\n")
        f.write(f"Total kept:    {total_kept}\n")
        f.write(f"Total removed: {total_removed}\n")
    print(f"[INFO] Contact filtering done. Summary saved to {summary}")

# ------------------------------
# Optional: select top-iPTM per Fibonacci index
# ------------------------------
def select_top_iptm_per_fib(input_dir, output_dir, iptm_csv_path=None):
    input_dir = Path(input_dir)
    output_dir = Path(output_dir)
    pdb_to_fib_path = output_dir / "pdb_to_fib.csv"
    if not pdb_to_fib_path.exists():
        print("[WARN] pdb_to_fib.csv not found; skip selection.")
        return
    print("Loading pdb_to_fib.csv ...")
    df_fib = pd.read_csv(pdb_to_fib_path)
    if iptm_csv_path is None:
        iptm_files = list(input_dir.glob("iptm_*.csv"))
        if len(iptm_files) == 0:
            print("[WARN] No iptm_*.csv found; skip selection.")
            return
        iptm_csv_path = iptm_files[0]
    df_iptm = pd.read_csv(iptm_csv_path, sep=None, engine='python')
    required_cols = {"basename", "iptm"}
    if not required_cols.issubset(df_iptm.columns):
        print(f"[ERROR] iptm file {iptm_csv_path} missing required columns: {required_cols}")
        return
    df_fib["basename"] = df_fib["structure"].str.replace(r"\.cif$", "", regex=True)
    df = df_fib.merge(df_iptm, on="basename", how="left")
    df = df.dropna(subset=["iptm"])
    if df.empty:
        print("[WARN] No matching CIFs found between pdb_to_fib.csv and iPTM CSV.")
        return
    selected = (df[df["structure"].str.endswith(".cif")]
                .sort_values(["fibonacci_index", "iptm"], ascending=[True, False])
                .groupby("fibonacci_index", as_index=False)
                .first())
    sel_dir = output_dir / "selected"
    sel_dir.mkdir(parents=True, exist_ok=True)
    for _, row in selected.iterrows():
        src = input_dir / row["structure"]
        dst = sel_dir / row["structure"]
        if src.exists():
            if dst.exists():
                dst.unlink()
            os.symlink(src.resolve(), dst)
        else:
            print(f"[WARN] Missing CIF file: {src}")
    summary_path = sel_dir / "selected_summary.csv"
    selected["cif_link"] = (sel_dir / selected["structure"]).astype(str)
    selected[["structure", "fibonacci_index", "iptm", "cif_link"]].to_csv(summary_path, index=False)
    print(f"Selected {len(selected)} CIFs with highest iPTM per Fibonacci index (symlinked).")
    print(f"Symlinks saved in: {sel_dir}")
    print(f"Summary CSV saved to: {summary_path}")

# ------------------------------
# Select contact-minimal structure per Fibonacci cluster
# ------------------------------
def select_contact_minimal(output_dir, input_dir=None):
    output_dir = Path(output_dir)
    input_dir = Path(input_dir) if input_dir else output_dir.parent
    fib_csv = output_dir / "pdb_to_fib.csv"
    if not fib_csv.exists():
        print(f"[WARN] {fib_csv} not found; skipping contact selection.")
        return
    df_fib = pd.read_csv(fib_csv)
    print(f"[INFO] Found {len(df_fib)} structures for contact selection")
    sel_dir = output_dir / "selected"
    sel_dir.mkdir(parents=True, exist_ok=True)
    all_log_rows = []
    total_clusters = 0
    total_selected = 0
    for fib_idx, group in df_fib.groupby("fibonacci_index"):
        if group.empty:
            continue
        total_clusters += 1
        min_dist = float("inf")
        best_file = None
        best_structure_name = None
        cluster_log_rows = []
        print(f"[INFO] Processing Fibonacci index {fib_idx} with {len(group)} structures for contact selection")
        for row in group.itertuples():
            src = input_dir / row.structure
            if not src.exists():
                print(f"[WARN] File not found: {src}")
                continue
            parser = PDB.PDBParser(QUIET=True) if src.suffix == ".pdb" else PDB.MMCIFParser(QUIET=True)
            try:
                struct = parser.get_structure(src.stem, str(src))
                dist, ch, res = compute_contact_info(struct)
                cluster_log_rows.append({
                    "structure": row.structure,
                    "fibonacci_index": fib_idx,
                    "min_distance_AB_to_R": dist,
                    "nearest_site": f"{ch}{int(res)}" if (ch and res) else None
                })
                if dist < min_dist:
                    min_dist = dist
                    best_file = src
                    best_structure_name = row.structure
                print(f"  {row.structure}: contact distance = {dist:.3f} Å")
            except Exception as e:
                print(f"[ERROR] Failed to process {src}: {e}")
                continue
        for r in cluster_log_rows:
            r["is_min_in_cluster"] = (r["min_distance_AB_to_R"] == min_dist)
        if best_file and best_structure_name:
            dst = sel_dir / best_structure_name
            try:
                safe_symlink(best_file, dst)
                total_selected += 1
                print(f"[SUCCESS] Created symlink for {best_structure_name} (contact={min_dist:.3f}Å) in {sel_dir}")
            except Exception as e:
                print(f"[ERROR] Failed to create symlink for {best_file} to {dst}: {e}")
        else:
            print(f"[WARN] No valid structure found for Fibonacci index {fib_idx}")
        all_log_rows.extend(cluster_log_rows)
    if all_log_rows:
        log_csv = sel_dir / "selected_contact_log.csv"
        log_df = pd.DataFrame(all_log_rows)
        log_df.sort_values(["fibonacci_index", "min_distance_AB_to_R"], inplace=True)
        log_df.to_csv(log_csv, index=False)
        print(f"[INFO] Contact log saved to {log_csv}")
        print(f"[INFO] Selected {total_selected} structures out of {total_clusters} clusters")
    print(f"[INFO] Contact-minimal structures selected and symlinked to {sel_dir}")

# ------------------------------
# Cluster by Fibonacci index
# ------------------------------
def cluster_by_fibonacci(output_dir, cluster_dir=None, input_dir=None):
    output_dir = Path(output_dir)
    input_dir = Path(input_dir) if input_dir else output_dir.parent
    cluster_dir = Path(cluster_dir) if cluster_dir else output_dir / "cluster"
    cluster_dir.mkdir(parents=True, exist_ok=True)
    fib_csv = output_dir / "pdb_to_fib.csv"
    if not fib_csv.exists():
        print(f"[WARN] {fib_csv} not found; skipping clustering.")
        return
    df_fib = pd.read_csv(fib_csv)
    print(f"[INFO] Found {len(df_fib)} structures for clustering")
    for fib_idx, group in df_fib.groupby("fibonacci_index"):
        if group.empty:
            continue
        idx_dir = cluster_dir / str(fib_idx)
        idx_dir.mkdir(exist_ok=True)
        print(f"[INFO] Processing Fibonacci index {fib_idx} with {len(group)} structures")
        for row in group.itertuples():
            src = input_dir / row.structure
            if src.exists():
                dst = idx_dir / row.structure
                if dst.exists():
                    dst.unlink()
                os.symlink(src.resolve(), dst)
    print(f"[INFO] Structures clustered by Fibonacci index in {cluster_dir}")

# ------------------------------
# Main workflow
# ------------------------------
def process_structure_folder(input_dir, output_dir, N_fib=10000, n_cpu=None,
                             select_by_iptm=False, iptm_csv_path=None,
                             compute_fib=False, compute_rmsd=False,
                             rmsd_cutoff=None, compute_contact=False,
                             contact_cutoff=None, align_residues=None,
                             cluster_by_fib=False, select_by_contact=False,
                             ref_path=None):
    input_dir, output_dir = Path(input_dir), Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    ref = None
    if compute_rmsd or compute_fib:
        if ref_path is None:
            ref_path = input_dir / "insulin_mc4r.pdb"
        else:
            ref_path = Path(ref_path)
        if not ref_path.exists():
            raise FileNotFoundError(f"Missing reference structure: {ref_path}")

        # Choose parser based on file extension
        if ref_path.suffix.lower() == ".pdb":
            ref_parser = PDB.PDBParser(QUIET=True)
        else:  # .cif or others
            ref_parser = PDB.MMCIFParser(QUIET=True)
        ref = ref_parser.get_structure("ref", str(ref_path))
        print(f"[INFO] Loaded reference structure from {ref_path}")

    files = [f for f in input_dir.iterdir() if f.suffix.lower() in [".pdb", ".cif"]]
    fib_vecs = fibonacci_sphere_vectors(N_fib) if compute_fib else None
    n_cpu = n_cpu or cpu_count()

    with Pool(processes=n_cpu) as pool:
        results = pool.map(process_single_structure, [
            (f, ref, fib_vecs, compute_fib, compute_rmsd, compute_contact, align_residues) for f in files
        ])

    # --- Contact ---
    if compute_contact:
        df_contact = pd.DataFrame([
            (f, dist, f"{ch}{int(res)}" if (ch and res) else None)
            for f, _, _, (dist, ch, res) in results if dist is not None
        ], columns=["structure", "min_distance_AB_to_R", "nearest_site"])
        df_contact.to_csv(output_dir / "contact.csv", index=False)
        for site, group in df_contact.groupby("nearest_site"):
            if pd.isna(site):
                continue
            sdir = output_dir / site
            sdir.mkdir(exist_ok=True)
            site_csv = sdir / f"{site}_contact.csv"
            group.to_csv(site_csv, index=False)
            for _, row in group.iterrows():
                src = input_dir / row["structure"]
                dst = sdir / row["structure"]
                if src.exists():
                    safe_symlink(src, dst)
        if contact_cutoff is not None:
            filter_contact_sites(output_dir, contact_cutoff)

    # --- RMSD ---
    if compute_rmsd:
        df_rmsd = pd.DataFrame([(f, rmsd) for f, _, rmsd, _ in results if rmsd is not None],
                               columns=["structure", "CA_RMSD"])
        df_rmsd.to_csv(output_dir / "insulin_rmsd.csv", index=False)
        if rmsd_cutoff is not None:
            sel_dir = output_dir / "rmsd_selected"
            sel_dir.mkdir(exist_ok=True)
            selected = df_rmsd[df_rmsd["CA_RMSD"] < rmsd_cutoff]
            for _, row in selected.iterrows():
                src, dst = input_dir / row["structure"], sel_dir / row["structure"]
                if src.exists():
                    safe_symlink(src, dst)
            selected.to_csv(sel_dir / "rmsd_selected.csv", index=False)

    # --- Fibonacci ---
    if compute_fib:
        df_fib = pd.DataFrame([(f, fib) for f, fib, _, _ in results if fib is not None],
                              columns=["structure", "fibonacci_index"])
        df_fib.to_csv(output_dir / "pdb_to_fib.csv", index=False)
        fib_count = df_fib["fibonacci_index"].value_counts().reset_index()
        fib_count.columns = ["fibonacci_index", "structure_count"]
        fib_count.to_csv(output_dir / "fib_count.csv", index=False)

    # --- Optional: select top-iPTM per Fibonacci index ---
    if select_by_iptm:
        if not compute_fib:
            print("[WARN] --select_by_iptm requires --fibonacci; skipping iPTM selection.")
        else:
            select_top_iptm_per_fib(input_dir, output_dir, iptm_csv_path)

    # --- Optional: cluster by Fibonacci index ---
    if cluster_by_fib:
        if not compute_fib:
            print("[WARN] --cluster_by_fibonacci requires --fibonacci; skipping clustering.")
        else:
            cluster_by_fibonacci(output_dir, input_dir=input_dir)

    # --- Optional: select by contact ---
    if select_by_contact:
        if not compute_fib:
            print("[WARN] --select_by_contact requires --fibonacci; skipping contact selection.")
        else:
            select_contact_minimal(output_dir, input_dir=input_dir)

# ------------------------------
# CLI
# ------------------------------
if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description="Postprocess insulin-MC4R structures.")
    parser.add_argument("input_dir")
    parser.add_argument("output_dir")
    parser.add_argument("--N_fib", type=int, default=10000)
    parser.add_argument("--n_cpu", type=int, default=None)
    parser.add_argument("--fibonacci", action="store_true")
    parser.add_argument("--select_by_iptm", action="store_true")
    parser.add_argument("--iptm_csv", default=None)
    parser.add_argument("--insulin_rmsd", action="store_true")
    parser.add_argument("--insulin_rmsd_cutoff", type=float, default=None)
    parser.add_argument("--contact", action="store_true")
    parser.add_argument("--contact_cutoff", type=float, default=None)
    parser.add_argument("--align_residues", type=str, default="A:all;B:all")
    parser.add_argument("--cluster_by_fibonacci", action="store_true")
    parser.add_argument("--select_by_contact", action="store_true")
    parser.add_argument("--ref", default=None)
    args = parser.parse_args()

    align_residues = parse_align_residues(args.align_residues)

    process_structure_folder(
        args.input_dir, args.output_dir,
        args.N_fib, args.n_cpu,
        args.select_by_iptm, args.iptm_csv,
        compute_fib=args.fibonacci,
        compute_rmsd=args.insulin_rmsd,
        rmsd_cutoff=args.insulin_rmsd_cutoff,
        compute_contact=args.contact,
        contact_cutoff=args.contact_cutoff,
        align_residues=align_residues,
        cluster_by_fib=args.cluster_by_fibonacci,
        select_by_contact=args.select_by_contact,
        ref_path=args.ref
    )