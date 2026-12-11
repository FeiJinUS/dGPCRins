#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
修改 *_redesigned_residues.json 中的残基列表:

  --fix_residues              从列表中删除 (这些残基固定, 不再 redesign)
  --extra_redesigned_residues 往列表中追加 (这些残基额外参与 redesign)

两个参数可以同时使用, 也可以只用其中一个。
"""

import os
import json
import glob
import argparse


def as_residue_list(value):
    """把 JSON 里的值统一成 list[str]; 原值是字符串时按空白切分。"""
    if value is None:
        return []
    if isinstance(value, str):
        return value.split()
    return [str(r) for r in value]


def process_json(json_file, fix_residues, extra_residues):
    """
    从 *_redesigned_residues.json 中删除 fix_residues, 追加 extra_residues
    """

    # utf-8-sig: 兼容带 BOM 的文件 (Windows 下常见), 无 BOM 也正常
    with open(json_file, "r", encoding="utf-8-sig") as f:
        data = json.load(f)

    new_data = {}
    fix_set = set(fix_residues)

    print(f"\nProcessing: {os.path.basename(json_file)}")

    for pdb_path, value in data.items():

        # 原始 residue list
        residues = as_residue_list(value)

        # 1) 删除 fix residues
        filtered = [r for r in residues if r not in fix_set]
        removed = sorted(set(residues) & fix_set)

        # 2) 追加 extra residues (去重, 保持传入顺序)
        existing = set(filtered)
        added = []
        already_present = []
        for r in extra_residues:
            if r in existing:
                already_present.append(r)
                continue
            existing.add(r)
            added.append(r)

        merged = filtered + added

        # 保持原有的存储类型: 字符串 -> 空格分隔; 列表 -> 列表
        if isinstance(value, list):
            new_data[pdb_path] = merged
        else:
            new_data[pdb_path] = " ".join(merged)

        print(f"PDB: {pdb_path}")

        if removed:
            print(f"Removed: {' '.join(removed)}")
        else:
            print("Removed: None")

        if added:
            print(f"Added:   {' '.join(added)}")
        else:
            print("Added:   None")

        if already_present:
            print(f"Already present (skipped): {' '.join(already_present)}")

        print(f"{len(residues)} -> {len(merged)} residues")

    out_file = json_file.replace(
        "_redesigned_residues.json",
        "_redesigned_residues_modified.json"
    )

    with open(out_file, "w", encoding="utf-8") as f:
        json.dump(new_data, f, indent=2)

    print(f"Saved: {out_file}")


def main():

    parser = argparse.ArgumentParser(
        description="Modify *_redesigned_residues.json: drop fixed residues "
                    "and/or append extra residues to redesign."
    )

    parser.add_argument(
        "--input_dir",
        required=True,
        help="directory containing *_redesigned_residues.json"
    )

    parser.add_argument(
        "--fix_residues",
        nargs="*",
        default=[],
        metavar="RES",
        help="residues to remove from the redesigned list (fixed instead)"
    )

    parser.add_argument(
        "--extra_redesigned_residues",
        nargs="*",
        default=[],
        metavar="RES",
        help="residues to add to the redesigned list"
    )

    args = parser.parse_args()

    # 去重 (保留顺序), 便于打印和冲突检查
    fix_residues = list(dict.fromkeys(args.fix_residues))
    extra_residues = list(dict.fromkeys(args.extra_redesigned_residues))

    if not fix_residues and not extra_residues:
        parser.error(
            "at least one of --fix_residues / --extra_redesigned_residues "
            "must be given"
        )

    # 同一残基既想 fix 又想 redesign, 属于矛盾输入, 直接报错
    conflict = [r for r in extra_residues if r in set(fix_residues)]
    if conflict:
        parser.error(
            "residues given in both --fix_residues and "
            "--extra_redesigned_residues: " + " ".join(conflict)
        )

    json_files = glob.glob(
        os.path.join(
            args.input_dir,
            "*_redesigned_residues.json"
        )
    )

    if not json_files:
        print("No json files found.")
        return

    print(f"Found {len(json_files)} json files")

    if fix_residues:
        print("Will remove:")
        print(" ".join(fix_residues))

    if extra_residues:
        print("Will add:")
        print(" ".join(extra_residues))

    for json_file in sorted(json_files):
        process_json(json_file, fix_residues, extra_residues)


if __name__ == "__main__":
    main()