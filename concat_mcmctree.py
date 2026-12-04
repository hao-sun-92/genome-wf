#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""把 collected/ 下所有文件拼成一个 txt, 方便一次性上传"""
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
            fo.write(f"(读取失败: {e})\n")
        fo.write(f"===== [END] {os.path.basename(p)} =====\n")

total = os.path.getsize(out) / 1024
print(f"已生成 {out} ({total:.1f} KB), 包含 {len(files)} 个文件")
