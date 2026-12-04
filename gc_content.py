#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
gc_content.py — Standalone GC content calculation script

Function:
  Computes GC content for a single fasta file or all fasta files in a directory.
  - Counts only the four bases A/G/C/T in sequences (case-insensitive), skips
    header lines starting with ">", excluding ambiguous bases like N;
  - GC content = (G+C)/(A+G+C+T) × 100, in percent with two decimal places;
  - Results are printed to screen and written to a CSV file.

Usage:
  python gc_content.py <fasta file or directory> [-o output.csv]
  # In directory mode, automatically scans *.fna / *.fasta / *.fa (case-insensitive); default output is gc_content.csv

Examples:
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
    """Compute GC content of a single fasta file (percent, two decimal places).

    Returns (gc_percent, acgt_total, g, c); returns (None, 0, 0, 0) on file errors.
    """
    g = c = at = 0
    try:
        with open(fasta_path, "r", encoding="utf-8", errors="ignore") as f:
            for line in f:
                if not line or line.startswith(">"):
                    continue  # Skip header lines and empty lines
                l = line.upper()
                g += l.count("G")
                c += l.count("C")
                at += l.count("A")
                at += l.count("T")
    except OSError as e:
        print(f"[Error] Cannot read {fasta_path}: {e}", file=sys.stderr)
        return None, 0, 0, 0
    total = g + c + at
    if total == 0:
        print(f"[Warning] No A/G/C/T bases detected in {fasta_path}", file=sys.stderr)
        return None, 0, 0, 0
    return round((g + c) / total * 100, 2), total, g, c


def collect_fasta(target):
    """Collect a list of fasta files from the input path (file or directory)."""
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
        description="Compute GC content of fasta genomes (ACGT only, percent with two decimals)")
    ap.add_argument("input", help="fasta file or directory containing fasta files")
    ap.add_argument("-o", "--output", default=None,
                    help="output CSV path (directory mode defaults to <dir>/gc_content.csv, "
                         "single-file mode defaults to <file>.gc.csv)")
    args = ap.parse_args()

    fasta_files = collect_fasta(args.input)
    if not fasta_files:
        print(f"[Error] No fasta files found in {args.input} "
              f"(supported extensions: {', '.join(VALID_EXT)})", file=sys.stderr)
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

    print(f"\nDone: {len(rows)} genomes in total, results saved to {out_path}")


if __name__ == "__main__":
    main()
