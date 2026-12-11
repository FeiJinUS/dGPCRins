#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
from pathlib import Path
import argparse

def main(sample_dir, ref_dir):
    sample_dir = Path(sample_dir)
    ref_dir = Path(ref_dir)

    outdir = ref_dir / "selected"
    outdir.mkdir(exist_ok=True)

    # 获取sample和ref目录下的所有文件
    sample_files = [f for f in sample_dir.iterdir() if f.is_file()]
    ref_files = [f for f in ref_dir.iterdir() if f.is_file()]

    # 使用完整文件名（含后缀）作为映射键
    ref_map = {f.name: f for f in ref_files}

    selected = 0

    for sf in sample_files:
        full_name = sf.name          # 包含后缀的完整文件名
        if full_name in ref_map:
            rf = ref_map[full_name]
            dst = outdir / rf.name
            if not dst.exists():
                os.symlink(rf.resolve(), dst)
                selected += 1

    print(f"Selected {selected} files -> {outdir}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("sample_dir", help="Directory containing sample files")
    parser.add_argument("ref_dir", help="Directory containing reference files")

    args = parser.parse_args()
    main(args.sample_dir, args.ref_dir)