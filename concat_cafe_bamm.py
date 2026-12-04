#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""把 collected/ 下所有文件拼成一个 txt, 方便一次性上传
超过 MAX_KB 的文件在拼接时只取头部, collected/ 中的原文件保持不变
用法: python concat_cafe_bamm.py -d collected  [-o cafe_bamm_collected.txt]"""
import os, glob, argparse

ap = argparse.ArgumentParser()
ap.add_argument('-d', '--dir', default='collected_cafe_bamm', help='收集目录')
ap.add_argument('-o', '--out', default='cafe_bamm_collected.txt', help='输出文件')
ap.add_argument('-m', '--max-kb', type=float, default=100,
                help='单文件超过此 KB 数则拼接时截断 (默认 100)')
args = ap.parse_args()

HEAD_BYTES = 5000   # 截断时保留的头部字符数 (对单行 Newick 树足够看格式)

files = sorted(glob.glob(os.path.join(args.dir, '*')))
if not files:
    raise SystemExit(f"✖ {args.dir} 为空, 请先运行 collect_cafe_bamm_results.py")

total_kb = 0
with open(args.out, 'w', encoding='utf-8') as fo:
    for p in files:
        name = os.path.basename(p)
        size_kb = os.path.getsize(p) / 1024
        fo.write(f"\n===== [FILE] {name} ({size_kb:.1f} KB) =====\n")
        if size_kb > args.max_kb:
            # 拼接时截断, 原文件不动
            with open(p, 'r', encoding='utf-8', errors='replace') as fi:
                fo.write(fi.read(HEAD_BYTES))
            fo.write(f"\n...(拼接时截断: 原文件 {size_kb:.0f} KB, 仅保留头部 {HEAD_BYTES} 字符; "
                     f"完整文件在 collected/{name})\n")
            print(f"  截断  {name}  ({size_kb:.0f} KB -> 头部)")
        else:
            try:
                with open(p, 'r', encoding='utf-8', errors='replace') as fi:
                    fo.write(fi.read())
            except Exception as e:
                fo.write(f"(读取失败: {e})\n")
        total_kb += min(size_kb, args.max_kb)
        fo.write(f"===== [END] {name} =====\n")

print(f"已生成 {args.out} ({os.path.getsize(args.out)/1024:.1f} KB), 包含 {len(files)} 个文件")
