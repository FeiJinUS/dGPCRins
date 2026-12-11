#!/usr/bin/env python3
"""
filter_fasta_by_json_ids.py

根据 JSON 文件名提取 ID，并从 FASTA 文件中移除这些 ID 对应的序列。

用法:
    python filter_fasta_by_json_ids.py --input_dir /path/to/json_dir --depth 1 \\
                                       --fa /path/to/original.fasta \\
                                       --unfinished_fa /path/to/output.fasta

参数:
    --input_dir       : 包含 JSON 文件的根目录
    --depth           : 递归深度（0 表示仅在 input_dir 内，1 表示包括一级子目录，以此类推）
    --fa              : 输入的 FASTA 文件路径
    --unfinished_fa   : 输出的 FASTA 文件路径（移除匹配序列后的剩余部分）

特性:
    - 自动识别所有以 '_data.json' 结尾的 JSON 文件，提取前缀作为 ID。
    - 忽略大小写匹配 FASTA 头部（header）。
    - 流式处理 FASTA 文件，节省内存。
    - 日志输出匹配统计信息。
"""

import os
import argparse
import sys
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser(
        description="根据 JSON 文件名过滤 FASTA 序列"
    )
    parser.add_argument(
        "--input_dir",
        required=True,
        help="包含 JSON 文件的根目录"
    )
    parser.add_argument(
        "--depth",
        type=int,
        default=0,
        help="递归深度 (0=仅当前目录, 1=包括一级子目录, ...)"
    )
    parser.add_argument(
        "--fa",
        required=True,
        help="输入的 FASTA 文件路径"
    )
    parser.add_argument(
        "--unfinished_fa",
        required=True,
        help="输出的 FASTA 文件路径"
    )
    return parser.parse_args()


def collect_ids(input_dir, depth):
    """
    遍历 input_dir 下深度 <= depth 的所有子目录，
    收集所有以 '_data.json' 结尾的文件，提取前缀 ID（去重，小写存储）。
    """
    id_set = set()
    input_dir_abs = os.path.abspath(input_dir)
    base_depth = input_dir_abs.count(os.sep)

    for root, dirs, files in os.walk(input_dir_abs):
        # 计算当前目录相对于 input_dir 的深度
        current_depth = root.count(os.sep) - base_depth
        if current_depth > depth:
            # 不再深入更深的子目录
            del dirs[:]   # 避免继续遍历
            continue

        for file in files:
            if file.endswith("_data.json"):
                # 去掉 '_data.json' 得到 ID
                id_str = file[:-len("_0_data.json")]
                # 忽略大小写存储为小写
                id_set.add(id_str.lower())

    return id_set


def filter_fasta(fasta_path, id_set, output_path):
    """
    流式读取 FASTA 文件，如果 header（去掉 '>' 后）的小写形式在 id_set 中，
    则跳过该序列，否则写入输出文件。
    返回: (总记录数, 跳过的记录数, 保留的记录数)
    """
    if not id_set:
        print("警告: 未提取到任何 ID，将复制整个 FASTA 文件。", file=sys.stderr)

    total_records = 0
    skipped_records = 0

    with open(fasta_path, 'r') as fin, open(output_path, 'w') as fout:
        current_header = None
        seq_lines = []          # 存储当前序列的所有行（保留原始内容）

        def write_record(header, lines):
            """将一条记录写入输出文件"""
            if header is not None:
                fout.write(header + '\n')
                fout.write(''.join(lines))

        for line in fin:
            line = line.rstrip('\n')
            if line.startswith('>'):
                # 处理上一条记录
                if current_header is not None:
                    total_records += 1
                    # 提取 ID（去除 '>'）
                    header_id = current_header[1:].strip()
                    if header_id.lower() in id_set:
                        skipped_records += 1
                    else:
                        write_record(current_header, seq_lines)
                # 开始新记录
                current_header = line
                seq_lines = []
            else:
                # 序列行，保留原样（可能包含空格等）
                seq_lines.append(line + '\n')   # 恢复换行符

        # 处理最后一条记录
        if current_header is not None:
            total_records += 1
            header_id = current_header[1:].strip()
            if header_id.lower() in id_set:
                skipped_records += 1
            else:
                write_record(current_header, seq_lines)

    kept_records = total_records - skipped_records
    return total_records, skipped_records, kept_records


def main():
    args = parse_args()

    # 收集所有需要移除的 ID
    print(f"正在扫描目录: {args.input_dir} (深度 {args.depth}) ...", file=sys.stderr)
    id_set = collect_ids(args.input_dir, args.depth)
    print(f"从 JSON 文件名中提取到 {len(id_set)} 个唯一 ID。", file=sys.stderr)

    # 过滤 FASTA
    print(f"正在过滤 FASTA: {args.fa} -> {args.unfinished_fa} ...", file=sys.stderr)
    total, skipped, kept = filter_fasta(args.fa, id_set, args.unfinished_fa)

    # 输出统计信息
    print(f"FASTA 总序列数: {total}", file=sys.stderr)
    print(f"匹配并跳过的序列数 (已移除): {skipped}", file=sys.stderr)
    print(f"保留的序列数: {kept}", file=sys.stderr)
    print("完成。", file=sys.stderr)


if __name__ == "__main__":
    main()