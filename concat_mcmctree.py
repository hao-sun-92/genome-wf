#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Concatenate all files under collected/ into a single txt for one-shot upload"""
import os, glob

outdir = 'collected_mcmctree'
out = 'mcmctree_collected.txt'

files = sorted(glob.glob(os.path.join(outdir, '*')))
with open(out, 'w', encoding='utf-8') as fo:
    for p in files:
        fo.write(f"\n===== [FILE] {os.path.basename(p)} =====\n")
        try:
            with open(p, 'r', encoding='utf-8', errors='replace') as fi:
                fo.write(fi.read())
        except Exception as e:
            fo.write(f"(failed to read: {e})\n")
        fo.write(f"===== [END] {os.path.basename(p)} =====\n")

total = os.path.getsize(out) / 1024
print(f"Generated {out} ({total:.1f} KB), containing {len(files)} files")
