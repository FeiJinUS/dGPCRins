#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Compute Cα RMSD between AF3 CIF outputs and reference PDBs (case-insensitive prefix matching)
and create symbolic links to reference PDBs in iptm/ref directory instead of copying.

Requirements:
    pip install biopython
"""

import argparse
from pathlib import Path
import csv
import shutil
from Bio.PDB import MMCIFParser, PDBParser, Superimposer


def get_ca_atoms_cif(cif_file):
    """Extract all Cα atoms from a CIF file."""
    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure("struct", str(cif_file))
    return [atom for atom in structure.get_atoms() if atom.get_id() == "CA"]


def get_ca_atoms_pdb(pdb_file):
    """Extract all Cα atoms from a PDB file."""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("struct", str(pdb_file))
    return [atom for atom in structure.get_atoms() if atom.get_id() == "CA"]


def compute_ca_rmsd(mobile_atoms, ref_atoms):
    """
    Align mobile structure to reference using Cα atoms
    and compute RMSD (truncated to the minimum common length).
    """
    min_len = min(len(mobile_atoms), len(ref_atoms))
    if min_len == 0:
        raise ValueError("No CA atoms found for alignment.")
    sup = Superimposer()
    sup.set_atoms(ref_atoms[:min_len], mobile_atoms[:min_len])
    sup.apply(mobile_atoms[:min_len])
    return sup.rms


def find_cif_file(directory):
    """
    Find a CIF file inside an AF3 output directory.
    Preference is given to filenames containing '_model' or 'ranked'.
    """
    for f in directory.iterdir():
        if f.is_file() and f.suffix.lower() == ".cif":
            name = f.name.lower()
            if "_model" in name or "ranked" in name:
                return f
    return None


def find_ref_pdb(directory, pattern):
    """
    Match a reference PDB file by basename (case-insensitive).
    The pattern can match either exact filename or a prefix + underscore.

    Example:
        pattern = "ig_90"
        ✅ matches "IG_90.pdb", "IG_90_modelA.pdb"
        ❌ does not match "IG_906.pdb" or "IG_90extra.pdb"
    """
    pattern_lower = pattern.lower()
    for f in directory.iterdir():
        if not f.is_file() or f.suffix.lower() != ".pdb":
            continue
        name_lower = f.stem.lower()
        if name_lower == pattern_lower or name_lower.startswith(pattern_lower + "_"):
            return f
    return None


def main():
    parser = argparse.ArgumentParser(description="Compute Cα RMSD and link reference PDBs.")
    parser.add_argument("--iptm_dir", default="ptm_af3_outputs/iptm",
                        help="Directory containing AF3 iptm outputs (CIF files).")
    parser.add_argument("--ref_dir", default="mpnn_xxx/aazdis_3.8A",
                        help="Directory containing reference PDBs.")
    parser.add_argument("--output_csv", default=None,
                        help="Output CSV file (default: iptm_dir/CaRMSD.csv).")
    args = parser.parse_args()

    iptm_dir = Path(args.iptm_dir).resolve()
    ref_dir = Path(args.ref_dir).resolve()
    csv_path = Path(args.output_csv).resolve() if args.output_csv else iptm_dir / "CaRMSD.csv"

    # Create the 'ref' directory for symlinks
    ref_link_dir = iptm_dir / "ref"
    ref_link_dir.mkdir(exist_ok=True)

    results = []

    # Iterate over subdirectories in iptm_dir
    for sub in sorted(iptm_dir.iterdir()):
        if not sub.is_dir():
            continue
        if sub.name.lower() == "ref":
            continue  # skip the ref folder itself

        basename = sub.name
        mobile_cif = find_cif_file(sub)
        ref_pdb = find_ref_pdb(ref_dir, basename)

        if mobile_cif is None or ref_pdb is None:
            print(f"Skipping {basename}: missing CIF or reference PDB.")
            results.append([basename, "NA"])
            continue

        # Create a symbolic link to the reference PDB instead of copying
        link_path = ref_link_dir / ref_pdb.name
        try:
            if link_path.exists() or link_path.is_symlink():
                link_path.unlink()  # remove old link or file
            link_path.symlink_to(ref_pdb.resolve())
        except Exception as e:
            print(f"Warning: failed to create link for {ref_pdb.name}: {e}")

        # Compute RMSD between model (CIF) and reference (PDB)
        try:
            mobile_atoms = get_ca_atoms_cif(mobile_cif)
            ref_atoms = get_ca_atoms_pdb(ref_pdb)
            rmsd = compute_ca_rmsd(mobile_atoms, ref_atoms)
            results.append([basename, round(rmsd, 3)])
            print(f"{basename}: RMSD = {rmsd:.3f}")
        except Exception as e:
            print(f"Error processing {basename}: {e}")
            results.append([basename, "NA"])

    # Write results to CSV
    with open(csv_path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["basename", "Ca_RMSD"])
        writer.writerows(results)

    print(f"\nResults written to {csv_path}")
    print(f"Reference PDB symlinks created in {ref_link_dir}")


if __name__ == "__main__":
    main()
