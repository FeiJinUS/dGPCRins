#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import sys
import re
import argparse
import shutil
from multiprocessing import Pool, cpu_count

from Bio.PDB import (
    PDBParser,
    MMCIFParser,
    Superimposer,
    is_aa,
    PDBIO,
)
from Bio import pairwise2
from Bio.SeqUtils import seq1


# ============================================================
# 解析链规格（支持残基范围）
# ============================================================

def parse_chain_spec(spec):
    """
    解析链规格，返回 (chain_id, start_res, end_res)
    支持的格式（chain_id 仅限字母或单数字）：
        'A'            -> ('A', None, None)
        'A10-20'       -> ('A', 10, 20)
        '1'            -> ('1', None, None)        # 数字链 ID
        '1-5'          -> ('1', 1, 5)
    """
    spec = spec.strip()
    # 匹配字母链 + 数字范围
    m = re.match(r'^([A-Za-z]+)(\d+)-(\d+)$', spec)
    if m:
        return m.group(1), int(m.group(2)), int(m.group(3))
    # 匹配纯数字链 + 数字范围（例如 "1-5"）
    m = re.match(r'^(\d+)-(\d+)$', spec)
    if m:
        return m.group(1), int(m.group(1)), int(m.group(2))
    # 无范围：只有链 ID（字母或数字）
    if re.match(r'^[A-Za-z0-9]+$', spec):
        return spec, None, None
    raise ValueError(f"Invalid chain specification: '{spec}' (expected like A or A10-20)")


# ============================================================
# 加载结构（支持大小写扩展名）
# ============================================================

def load_structure(path, model=0):
    """加载结构，返回只包含指定模型的新 Structure 对象"""
    if path.lower().endswith(".pdb"):
        parser = PDBParser(QUIET=True)
    elif path.lower().endswith(".cif"):
        parser = MMCIFParser(QUIET=True)
    else:
        raise ValueError(f"Unsupported file: {path}")

    full_struct = parser.get_structure("x", path)
    from Bio.PDB import Structure
    new_struct = Structure.Structure("aligned")
    new_struct.add(full_struct[model])
    return new_struct


# ============================================================
# 提取序列 + CA 原子（用于序列比对）
# ============================================================

def extract_seq_and_ca(chain):
    nonstd_map = {
        "MSE": "MET", "CSO": "CYS", "PTR": "TYR",
        "SEP": "SER", "TPO": "THR",
    }
    seq = []
    ca_atoms = []
    for res in chain:
        if not is_aa(res, standard=False):
            if res.resname not in nonstd_map:
                continue
            orig = res.resname
            res.resname = nonstd_map[orig]
            ok = is_aa(res, standard=True)
            res.resname = orig
            if not ok:
                continue
        if "CA" not in res:
            continue
        try:
            aa = seq1(res.resname)
        except Exception:
            continue
        seq.append(aa)
        ca_atoms.append(res["CA"])
    return "".join(seq), ca_atoms


# ============================================================
# 序列比对映射 CA 原子（用于结构叠加）
# ============================================================

def map_by_alignment(ref_chain, in_chain):
    ref_seq, ref_atoms = extract_seq_and_ca(ref_chain)
    in_seq, in_atoms = extract_seq_and_ca(in_chain)
    if not ref_seq or not in_seq:
        return [], []

    aln = pairwise2.align.globalms(
        ref_seq, in_seq,
        2, -1, -10, -0.5,
        one_alignment_only=True
    )[0]

    ref_aln = aln.seqA
    in_aln = aln.seqB
    ref_idx = in_idx = 0
    ref_sel, in_sel = [], []
    for a, b in zip(ref_aln, in_aln):
        if a != '-' and b != '-':
            ref_sel.append(ref_atoms[ref_idx])
            in_sel.append(in_atoms[in_idx])
        if a != '-':
            ref_idx += 1
        if b != '-':
            in_idx += 1
    return ref_sel, in_sel


# ============================================================
# 提取指定残基范围内的 CA 原子
# ============================================================

def extract_ca_by_range(chain, start_res=None, end_res=None):
    atoms = []
    for res in chain:
        if not is_aa(res, standard=False):
            continue
        if "CA" not in res:
            continue
        resnum = res.id[1]
        if not isinstance(resnum, int):
            continue
        if start_res is not None and resnum < start_res:
            continue
        if end_res is not None and resnum > end_res:
            continue
        atoms.append(res["CA"])
    return atoms


# ============================================================
# 核心：对齐 + RMSD + 保存对齐后结构
# ============================================================

def align_and_rmsd(
    in_file,
    ref_path,
    input_align_chains,      # list of str
    ref_align_chains,
    input_rmsd_specs,        # list of (chain, start, end)
    ref_rmsd_specs,
    aligned_out_path=None,
    min_align_pairs=3
):
    try:
        ref_struct = load_structure(ref_path)
        in_struct = load_structure(in_file)

        # 1. 结构叠加
        ref_align_atoms, in_align_atoms = [], []
        if len(ref_align_chains) != len(input_align_chains):
            raise ValueError("Align chain lists length mismatch")
        for rc, ic in zip(ref_align_chains, input_align_chains):
            if rc not in ref_struct[0]:
                return in_file, None, f"missing ref align chain '{rc}'"
            if ic not in in_struct[0]:
                return in_file, None, f"missing input align chain '{ic}'"
            r_sel, i_sel = map_by_alignment(ref_struct[0][rc], in_struct[0][ic])
            ref_align_atoms.extend(r_sel)
            in_align_atoms.extend(i_sel)

        if len(ref_align_atoms) < min_align_pairs:
            return in_file, None, f"too few align pairs ({len(ref_align_atoms)})"

        sup = Superimposer()
        sup.set_atoms(ref_align_atoms, in_align_atoms)
        sup.apply(in_struct.get_atoms())

        if aligned_out_path:
            os.makedirs(os.path.dirname(aligned_out_path), exist_ok=True)
            io = PDBIO()
            io.set_structure(in_struct)
            io.save(aligned_out_path)

        # 2. RMSD 计算（指定残基范围）
        ref_rmsd_atoms, in_rmsd_atoms = [], []
        if len(ref_rmsd_specs) != len(input_rmsd_specs):
            raise ValueError("RMSD spec lists length mismatch")
        for (rc, r_start, r_end), (ic, i_start, i_end) in zip(ref_rmsd_specs, input_rmsd_specs):
            if rc not in ref_struct[0]:
                return in_file, None, f"missing ref RMSD chain '{rc}'"
            if ic not in in_struct[0]:
                return in_file, None, f"missing input RMSD chain '{ic}'"
            ref_rmsd_atoms.extend(extract_ca_by_range(ref_struct[0][rc], r_start, r_end))
            in_rmsd_atoms.extend(extract_ca_by_range(in_struct[0][ic], i_start, i_end))

        if len(ref_rmsd_atoms) != len(in_rmsd_atoms):
            return in_file, None, f"CA count mismatch: ref {len(ref_rmsd_atoms)} vs in {len(in_rmsd_atoms)}"
        if len(ref_rmsd_atoms) < 3:
            return in_file, None, f"too few CA atoms ({len(ref_rmsd_atoms)})"

        sq = sum((ra.coord - ia.coord).dot(ra.coord - ia.coord)
                 for ra, ia in zip(ref_rmsd_atoms, in_rmsd_atoms))
        rmsd = (sq / len(ref_rmsd_atoms)) ** 0.5
        return in_file, rmsd, None

    except Exception as e:
        return in_file, None, str(e)


# ============================================================
# 多进程 worker
# ============================================================

def worker(args):
    (
        in_file, ref_path,
        input_align_chains, ref_align_chains,
        input_rmsd_specs, ref_rmsd_specs,
        cutoff, out_dir, aligned_pdb_dir, min_align_pairs
    ) = args

    aligned_out = None
    if aligned_pdb_dir:
        base = os.path.basename(in_file)
        name = os.path.splitext(base)[0] + ".pdb"
        aligned_out = os.path.join(aligned_pdb_dir, name)

    fname, rmsd, error = align_and_rmsd(
        in_file, ref_path,
        input_align_chains, ref_align_chains,
        input_rmsd_specs, ref_rmsd_specs,
        aligned_out, min_align_pairs
    )

    if rmsd is not None:
        print(f"{os.path.basename(fname)}\t{rmsd:.3f}")
        if rmsd < cutoff:
            out_link = os.path.join(out_dir, os.path.basename(fname))
            if not os.path.exists(out_link):
                try:
                    os.symlink(os.path.abspath(fname), out_link)
                except OSError:
                    shutil.copy2(fname, out_link)
    else:
        print(f"{os.path.basename(fname)}\tNone\t[{error}]")
        sys.stderr.write(f"Error: {fname} -> {error}\n")


# ============================================================
# 主函数
# ============================================================

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input_dir", required=True)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--out_dir", required=True)
    ap.add_argument("--aligned_pdb_dir")
    ap.add_argument("--input_align_chains", required=True)
    ap.add_argument("--ref_align_chains", required=True)
    ap.add_argument("--input_rmsd_chains", required=True)
    ap.add_argument("--ref_rmsd_chains", required=True)
    ap.add_argument("--cutoff", type=float, required=True)
    ap.add_argument("--min_align_pairs", type=int, default=3)
    ap.add_argument("--nproc", type=int, default=cpu_count())
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    if args.aligned_pdb_dir:
        os.makedirs(args.aligned_pdb_dir, exist_ok=True)

    # 解析链规格
    input_align = [c.strip() for c in args.input_align_chains.split(',') if c.strip()]
    ref_align   = [c.strip() for c in args.ref_align_chains.split(',') if c.strip()]
    input_rmsd  = [parse_chain_spec(c) for c in args.input_rmsd_chains.split(',') if c.strip()]
    ref_rmsd    = [parse_chain_spec(c) for c in args.ref_rmsd_chains.split(',') if c.strip()]

    if len(input_align) != len(ref_align):
        sys.exit("ERROR: --input_align_chains and --ref_align_chains must have same count")
    if len(input_rmsd) != len(ref_rmsd):
        sys.exit("ERROR: --input_rmsd_chains and --ref_rmsd_chains must have same count")

    # 收集所有输入文件
    files = [
        os.path.join(args.input_dir, f)
        for f in os.listdir(args.input_dir)
        if f.lower().endswith(('.pdb', '.cif'))
    ]
    if not files:
        sys.exit(f"No PDB/CIF files in {args.input_dir}")

    jobs = [
        (f, args.ref, input_align, ref_align, input_rmsd, ref_rmsd,
         args.cutoff, args.out_dir, args.aligned_pdb_dir, args.min_align_pairs)
        for f in files
    ]

    print(f"Using {args.nproc} CPUs for {len(jobs)} structures", file=sys.stderr)
    with Pool(args.nproc) as p:
        for _ in p.imap_unordered(worker, jobs):
            pass
    print("Done.", file=sys.stderr)


if __name__ == "__main__":
    main()