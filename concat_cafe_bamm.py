#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Concatenate all files under collected/ into a single txt for one-shot upload
Files exceeding MAX_KB are truncated to their head during concatenation; the original files in collected/ stay untouched
Usage: python concat_cafe_bamm.py -d collected  [-o cafe_bamm_collected.txt]"""
import os, glob, argparse

ap = argparse.ArgumentParser()
ap.add_argument('-d', '--dir', default='collected_cafe_bamm', help='collection directory')
ap.add_argument('-o', '--out', default='cafe_bamm_collected.txt', help='output file')
ap.add_argument('-m', '--max-kb', type=float, default=100,
                help='truncate files larger than this KB count during concatenation (default 100)')
args = ap.parse_args()

HEAD_BYTES = 5000   # Number of head characters kept when truncating (enough to see the format of single-line Newick trees)

files = sorted(glob.glob(os.path.join(args.dir, '*')))
if not files:
    raise SystemExit(f"✖ {args.dir} is empty, please run collect_cafe_bamm_results.py first")

total_kb = 0
with open(args.out, 'w', encoding='utf-8') as fo:
    for p in files:
        name = os.path.basename(p)
        size_kb = os.path.getsize(p) / 1024
        fo.write(f"\n===== [FILE] {name} ({size_kb:.1f} KB) =====\n")
        if size_kb > args.max_kb:
            # Truncate during concatenation, original file untouched
            with open(p, 'r', encoding='utf-8', errors='replace') as fi:
                fo.write(fi.read(HEAD_BYTES))
            fo.write(f"\n...(truncated on concatenation: original file {size_kb:.0f} KB, only the first {HEAD_BYTES} characters kept; "
                     f"full file is in collected/{name})\n")
            print(f"  truncated  {name}  ({size_kb:.0f} KB -> head)")
        else:
            try:
                with open(p, 'r', encoding='utf-8', errors='replace') as fi:
                    fo.write(fi.read())
            except Exception as e:
                fo.write(f"(failed to read: {e})\n")
        total_kb += min(size_kb, args.max_kb)
        fo.write(f"===== [END] {name} =====\n")

print(f"Generated {args.out} ({os.path.getsize(args.out)/1024:.1f} KB), containing {len(files)} files")
