#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
gc_content.py — 独立 GC 含量计算脚本

功能：
  对单个 fasta 文件或一个目录下的全部 fasta 文件计算 GC 含量。
  - 只统计序列中的 A/G/C/T 四种碱基（大小写均可），跳过 ">" 开头的
    header 行，N 等模糊碱基不计入分母；
  - GC 含量 = (G+C)/(A+G+C+T) × 100，百分比形式，保留两位小数；
  - 结果打印到屏幕，并写入 CSV。

用法：
  python gc_content.py <fasta文件或目录> [-o 输出.csv]
  # 目录模式下自动扫描 *.fna / *.fasta / *.fa（大小写均可），默认输出 gc_content.csv

示例：
  python gc_content.py E:/Linux_wf/1.2026/0.1Overall/0.genomes
  python gc_content.py genome1.fna -o my_gc.csv
"""

import argparse
import csv
import glob
import os
import sys

VALID_EXT = (".fna", ".fasta", ".fa", ".FNA", ".FASTA", ".FA")


def calc_gc_content(fasta_path):
    """计算单个 fasta 的 GC 含量（百分比，两位小数）。

    返回 (gc_percent, acgt_total, g, c)；文件异常时返回 (None, 0, 0, 0)。
    """
    g = c = at = 0
    try:
        with open(fasta_path, "r", encoding="utf-8", errors="ignore") as f:
            for line in f:
                if not line or line.startswith(">"):
                    continue  # 跳过 header 行及空行
                l = line.upper()
                g += l.count("G")
                c += l.count("C")
                at += l.count("A")
                at += l.count("T")
    except OSError as e:
        print(f"[错误] 无法读取 {fasta_path}: {e}", file=sys.stderr)
        return None, 0, 0, 0
    total = g + c + at
    if total == 0:
        print(f"[警告] {fasta_path} 中未检测到 A/G/C/T 碱基", file=sys.stderr)
        return None, 0, 0, 0
    return round((g + c) / total * 100, 2), total, g, c


def collect_fasta(target):
    """根据输入路径（文件或目录）收集 fasta 文件列表。"""
    if os.path.isfile(target):
        return [target]
    if os.path.isdir(target):
        files = []
        for ext in VALID_EXT:
            files.extend(glob.glob(os.path.join(target, f"*{ext}")))
        return sorted(set(files))
    return []


def main():
    ap = argparse.ArgumentParser(
        description="计算 fasta 基因组的 GC 含量（仅统计 ACGT，百分比两位小数）")
    ap.add_argument("input", help="fasta 文件或包含 fasta 的目录")
    ap.add_argument("-o", "--output", default=None,
                    help="输出 CSV 路径（目录模式默认 <目录>/gc_content.csv，"
                         "单文件模式默认 <文件>.gc.csv）")
    args = ap.parse_args()

    fasta_files = collect_fasta(args.input)
    if not fasta_files:
        print(f"[错误] 未在 {args.input} 中找到 fasta 文件 "
              f"(支持扩展名: {', '.join(VALID_EXT)})", file=sys.stderr)
        sys.exit(1)

    out_path = args.output
    if out_path is None:
        if os.path.isdir(args.input):
            out_path = os.path.join(args.input, "gc_content.csv")
        else:
            out_path = os.path.splitext(args.input)[0] + ".gc.csv"

    rows = []
    for i, fa in enumerate(fasta_files, 1):
        name = os.path.splitext(os.path.basename(fa))[0]
        gc, total, g, c = calc_gc_content(fa)
        if gc is None:
            gc_str = "N/A"
        else:
            gc_str = f"{gc:.2f}"
        rows.append({"Genome_Name": name, "GC_Content(%)": gc_str,
                     "ACGT_Total": total, "G_Count": g, "C_Count": c})
        print(f"[{i}/{len(fasta_files)}] {name}: GC = {gc_str}%  "
              f"(ACGT {total} bp, G {g}, C {c})")

    with open(out_path, "w", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(
            f, fieldnames=["Genome_Name", "GC_Content(%)",
                           "ACGT_Total", "G_Count", "C_Count"])
        writer.writeheader()
        writer.writerows(rows)

    print(f"\n完成：共 {len(rows)} 个基因组，结果已保存至 {out_path}")


if __name__ == "__main__":
    main()
