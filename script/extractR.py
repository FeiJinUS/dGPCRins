#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
extract_Rchain_fasta_parallel.py

Usage:
  python extract_Rchain_fasta_parallel.py /path/to/struct_dir output.fa [num_cpus]

Supports: .cif and .pdb files
"""

import os
import sys
from Bio.PDB import MMCIFParser, PDBParser, PPBuilder
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
from concurrent.futures import ProcessPoolExecutor, as_completed

def extract_chain_sequence(file_path, chain_id="R"):
    """Extract amino acid sequence of a specified chain from a CIF or PDB file."""
    ext = os.path.splitext(file_path)[1].lower()
    structure_id = os.path.basename(file_path).rsplit(".", 1)[0]

    try:
        if ext == ".cif":
            parser = MMCIFParser(QUIET=True)
        elif ext == ".pdb":
            parser = PDBParser(QUIET=True)
        else:
            return (structure_id, None, f"unsupported file type: {ext}")

        structure = parser.get_structure(structure_id, file_path)

    except Exception as e:
        return (structure_id, None, f"parse failed: {e}")

    for model in structure:
        if chain_id in model:
            chain = model[chain_id]
            ppb = PPBuilder()
            seq = "".join(str(pp.get_sequence()) for pp in ppb.build_peptides(chain))
            if seq:
                return (structure_id, seq, None)

    return (structure_id, None, "no R chain")


def main(struct_dir, output_fa, n_cpus=None):
    files = sorted([os.path.join(struct_dir, f)
                    for f in os.listdir(struct_dir)
                    if f.lower().endswith((".cif", ".pdb"))])

    if not files:
        print("[ERROR] No CIF or PDB files found.")
        return

    n_cpus = int(n_cpus or os.cpu_count())
    print(f"[INFO] Found {len(files)} structure files, using {n_cpus} CPUs...")

    results = []
    with ProcessPoolExecutor(max_workers=n_cpus) as executor:
        futures = [executor.submit(extract_chain_sequence, path, "R") for path in files]
        for f in as_completed(futures):
            results.append(f.result())

    records = []
    for sid, seq, err in results:
        if seq:
            records.append(SeqRecord(Seq(seq), id=sid, description=""))
        else:
            print(f"[INFO] Skip {sid} ({err})")

    if not records:
        print("[ERROR] No R chain sequences extracted.")
        return

    SeqIO.write(records, output_fa, "fasta")
    print(f"[OK] Wrote {len(records)} sequences to {output_fa}")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        print("Usage: python extract_Rchain_fasta_parallel.py /path/to/struct_dir output.fa [num_cpus]")
        sys.exit(1)

    struct_dir = sys.argv[1]
    output_fa = sys.argv[2]
    n_cpus = sys.argv[3] if len(sys.argv) > 3 else None

    main(struct_dir, output_fa, n_cpus)
