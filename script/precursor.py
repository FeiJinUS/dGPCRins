#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
align_precursor_check_clash_logging.py

Align insulin precursor to receptor AB, check clash with receptor R, 
save clash structures, create noclash symlinks, output CSV and log.

Default output folder structure:
<out_dir>/
    clash/
    noclash/
    precursor.csv
    precursor.log
"""

import os
import argparse
import numpy as np
import csv
import multiprocessing
from concurrent.futures import ProcessPoolExecutor, as_completed
from Bio import PDB, pairwise2
from Bio.PDB import Polypeptide, MMCIFIO, Structure, Model

def get_seq_and_residues(chain):
    seq = []
    residues = []
    for res in chain:
        if PDB.is_aa(res, standard=True):
            seq.append(Polypeptide.three_to_one(res.get_resname()))
            residues.append(res)
    return ''.join(seq), residues

def apply_transform(structure, rot, tran):
    for atom in structure.get_atoms():
        atom.transform(rot, tran)

def compute_min_distance(residues1, atoms2, cutoff=2.0):
    coords2 = np.array([a.coord for a in atoms2])
    min_dist = float('inf')
    clash_pairs = []
    for res in residues1:
        for a1 in res:
            dists = np.linalg.norm(coords2 - a1.coord, axis=1)
            dmin = np.min(dists)
            if dmin < min_dist:
                min_dist = dmin
            if dmin < cutoff:
                clash_pairs.append((a1.get_full_id(), dmin))
    return min_dist, len(clash_pairs) > 0, clash_pairs

def process_one(receptor_file, precursor_file, cutoff):
    parser = PDB.MMCIFParser(QUIET=True)
    try:
        precursor = parser.get_structure("prec", precursor_file)
        receptor = parser.get_structure("rec", receptor_file)
    except Exception as e:
        return (os.path.basename(receptor_file), "ERROR parsing: {}".format(e), None, None, None)

    # Extract receptor chains
    try:
        chainA = receptor[0]["A"]
        chainB = receptor[0]["B"]
        chainR = receptor[0]["R"]
    except KeyError as e:
        return (os.path.basename(receptor_file), "Missing chain: {}".format(e), None, None, None)

    pre_chain = list(precursor.get_chains())[0]

    # Sequence alignment for CA atoms
    seq_precursor, residues_precursor = get_seq_and_residues(pre_chain)
    seq_receptor = ''.join([Polypeptide.three_to_one(res.get_resname()) 
                            for res in list(chainB) + list(chainA) if PDB.is_aa(res)])

    alignments = pairwise2.align.globalxx(seq_precursor, seq_receptor)
    best = alignments[0]

    precursor_indices = []
    receptor_indices = []
    i_prec, i_rec = 0, 0
    for a,b in zip(best.seqA, best.seqB):
        if a != '-':
            if b != '-':
                precursor_indices.append(i_prec)
                receptor_indices.append(i_rec)
            i_prec += 1
        if b != '-':
            i_rec += 1

    pre_atoms = [residues_precursor[i]['CA'] for i in precursor_indices]
    rec_residues = [res for res in list(chainB) + list(chainA) if PDB.is_aa(res)]
    rec_atoms = [rec_residues[i]['CA'] for i in receptor_indices]

    if len(pre_atoms) < 3 or len(pre_atoms) != len(rec_atoms):
        return (os.path.basename(receptor_file), "ERROR: CA count mismatch", None, None, None)

    sup = PDB.Superimposer()
    sup.set_atoms(rec_atoms, pre_atoms)
    rot, tran = sup.rotran
    apply_transform(precursor, rot, tran)

    # Check precursor residues 30-32
    pre_residues = [res for res in pre_chain if PDB.is_aa(res, standard=True)]
    target_res = []
    for i in [29,30,31]:
        if i < len(pre_residues):
            target_res.append(pre_residues[i])
    if not target_res:
        return (os.path.basename(receptor_file), "ERROR: missing residues 30-32", None, None, None)

    recR_atoms = [a for a in chainR.get_atoms()]
    min_dist, clash, pairs = compute_min_distance(target_res, recR_atoms, cutoff)

    # Build full complex: precursor + receptor AB + R
    full_complex = Structure.Structure("full_complex")
    model = Model.Model(0)
    full_complex.add(model)

    # Add precursor chain with unique ID 'P'
    precursor_chain_copy = list(precursor.get_chains())[0]
    precursor_chain_copy.id = 'P'
    model.add(precursor_chain_copy)

    # Add receptor chains
    for ch in [chainA, chainB, chainR]:
        model.add(ch)

    return (os.path.basename(receptor_file), "{:.3f}".format(min_dist), clash, len(pairs), full_complex)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--precursor", required=True)
    ap.add_argument("--receptor_dir", required=True)
    ap.add_argument("--out_dir", default="output", help="Base output folder")
    ap.add_argument("--cutoff", type=float, default=2.0)
    ap.add_argument("--workers", type=int, default=0)
    args = ap.parse_args()

    workers = args.workers or multiprocessing.cpu_count()
    os.makedirs(args.out_dir, exist_ok=True)
    clash_dir = os.path.join(args.out_dir, "clash")
    noclash_dir = os.path.join(args.out_dir, "noclash")
    os.makedirs(clash_dir, exist_ok=True)
    os.makedirs(noclash_dir, exist_ok=True)
    csv_file = os.path.join(args.out_dir, "precursor.csv")
    log_file = os.path.join(args.out_dir, "precursor.log")

    receptor_files = [os.path.join(args.receptor_dir, f)
                      for f in os.listdir(args.receptor_dir)
                      if f.lower().endswith((".cif", ".pdb"))]
    receptor_files.sort()

    results = []
    clash_count = 0
    noclash_count = 0

    with open(log_file, "w") as logf:
        logf.write(f"Using {workers} CPU core(s) for parallel processing.\n")
        print(f"Using {workers} CPU core(s) for parallel processing.")

        tasks = [(rf, args.precursor, args.cutoff) for rf in receptor_files]
        with ProcessPoolExecutor(max_workers=workers) as exe:
            futures = [exe.submit(process_one, *t) for t in tasks]
            for fut in as_completed(futures):
                res = fut.result()
                results.append(res)
                logf.write(f"Processed: {res[0]} {res[1]}\n")
                print(f"Processed: {res[0]} {res[1]}")

                # No clash ¡ú symlink
                if res[2] == False:
                    noclash_count += 1
                    src = os.path.abspath(os.path.join(args.receptor_dir, res[0]))
                    dst = os.path.join(noclash_dir, res[0])
                    try:
                        if not os.path.exists(dst):
                            os.symlink(src, dst)
                    except Exception as e:
                        logf.write(f"ERROR creating symlink for {res[0]}: {e}\n")
                        print(f"ERROR creating symlink for {res[0]}: {e}")

                # Clash ¡ú save aligned full complex
                if res[2] == True and res[4] is not None:
                    clash_count += 1
                    out_file = os.path.join(clash_dir, res[0])
                    try:
                        io = MMCIFIO()
                        io.set_structure(res[4])
                        io.save(out_file)
                    except Exception as e:
                        logf.write(f"ERROR saving full complex for {res[0]}: {e}\n")
                        print(f"ERROR saving full complex for {res[0]}: {e}")

        logf.write(f"Total clash cases: {clash_count}\n")
        logf.write(f"Total no-clash cases: {noclash_count}\n")
        print(f"Total clash cases: {clash_count}")
        print(f"Total no-clash cases: {noclash_count}")

    # Write CSV
    with open(csv_file, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["receptor_file", "min_distance", "clash", "num_clash_atoms"])
        for r in results:
            w.writerow(r)

    print(f"Done. Results written to {csv_file}")
    print(f"Log file: {log_file}")
    print(f"Clash structures: {clash_dir}")
    print(f"No-clash symlinks: {noclash_dir}")

if __name__ == "__main__":
    main()
