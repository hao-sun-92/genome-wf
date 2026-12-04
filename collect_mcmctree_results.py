#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
collect_inputs.py — 从每个属的结果目录中收集分歧时间/CAFE5/BAMM 关键文件,
按 "属名_原文件名" 重命名后统一放入 collected/ 文件夹。

用法:
    python collect_inputs.py -c ../paths.json

输出: ./collected_mcmctree/ 目录, 内含每个属的:
    {genus}_input_tree.nwk        <- mcmctree 输入树 (含校准点标注) ★最重要
    {genus}_calibrations.tsv      <- 校准点文件 (找到才拷)
    {genus}_mcmctree.ctl          <- 运行参数
    {genus}_figtree_head.txt      <- FigTree.tre 前 3000 字符 (修解析器用)
    {genus}_mcmc_head.txt         <- mcmc.txt 前 10 行 (确认节点编号 t_nXX)
"""

import os
import re
import sys
import json
import shutil
import argparse
import glob

W = 60
def banner(t): print(f"\n{'='*W}\n  {t}\n{'='*W}")
def info(t):   print(f"  → {t}")
def ok(t):     print(f"  ✔ {t}")
def warn(t):   print(f"  ⚠ {t}")


def locate_subdir(base, names):
    """在 base 及其下 2 层目录里找第一个名为 names 中任一值的目录"""
    for name in names:
        p = os.path.join(base, name)
        if os.path.isdir(p):
            return p
    # 递归两层搜索
    for dirpath, dirnames, _ in os.walk(base):
        for dd in dirnames:
            if dd in names:
                return os.path.join(dirpath, dd)
    return None


def find_treefile_for_ctl(ctl_path, search_dirs):
    """从 mcmctree.ctl 里读 treefile= 指向的文件, 并在几个候选目录里找"""
    tree_name = None
    seq_name = None
    if os.path.exists(ctl_path):
        with open(ctl_path) as f:
            for line in f:
                line = line.split('*')[0].strip()
                if line.lower().startswith('treefile'):
                    tree_name = line.split('=', 1)[1].strip()
                elif line.lower().startswith('seqfile'):
                    seq_name = line.split('=', 1)[1].strip()
    found = {'treefile': None, 'seqfile': None}
    for d in search_dirs:
        if tree_name:
            p = os.path.join(d, os.path.basename(tree_name))
            if os.path.exists(p):
                found['treefile'] = p
        if seq_name:
            p = os.path.join(d, os.path.basename(seq_name))
            if os.path.exists(p):
                found['seqfile'] = p
    return found


def find_calibrations(base):
    """在 base 下递归搜索校准点文件"""
    patterns = ['calibration*.tsv', '*calibration*.tsv',
                'calibration*.txt', '*calib*.csv']
    for pat in patterns:
        hits = glob.glob(os.path.join(base, '**', pat), recursive=True)
        if hits:
            return sorted(hits)[0]
    return None


def head_of(path, nbytes):
    if not os.path.exists(path):
        return None
    with open(path, 'rb') as f:
        return f.read(nbytes)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('-c', '--config', required=True, help='paths.json 路径')
    ap.add_argument('-o', '--out', default='collected_mcmctree', help='输出目录')
    args = ap.parse_args()

    banner("收集各属关键文件")
    cfg_path = os.path.abspath(args.config)
    with open(cfg_path) as f:
        cfg = json.load(f)
    cfg_dir = os.path.dirname(cfg_path)
    info(f"读取配置: {cfg_path} ({len(cfg)} 个属)")

    outdir = os.path.abspath(args.out)
    os.makedirs(outdir, exist_ok=True)

    for genus, val in cfg.items():
        banner(genus)
        # 解析 base 目录
        if isinstance(val, dict):
            # 旧格式: {"mcmctree": "...", ...} → 取 mcmctree 的上两层
            base = val.get('mcmctree', '')
            if base:
                base = os.path.dirname(os.path.dirname(base))
        else:
            base = val
        if not os.path.isabs(base):
            base = os.path.join(cfg_dir, base)
        base = os.path.abspath(base)
        if not os.path.isdir(base):
            warn(f"目录不存在: {base}")
            continue
        info(f"属根目录: {base}")

        safe_genus = re.sub(r'[^\w\-]', '_', genus)
        n_copied = 0

        # ---- 定位 09_mcmctree ----
        mt_dir = locate_subdir(base, {'09_mcmctree', 'mcmctree'})
        if mt_dir:
            info(f"mcmctree 目录: {mt_dir}")
            search_dirs = [mt_dir,
                           os.path.dirname(mt_dir),
                           os.path.join(os.path.dirname(mt_dir), '08_iqtree')]

            # mcmctree.ctl
            ctl = os.path.join(mt_dir, 'mcmctree.ctl')
            if os.path.exists(ctl):
                dst = os.path.join(outdir, f"{safe_genus}_mcmctree.ctl")
                shutil.copy2(ctl, dst); n_copied += 1
                ok(f"{safe_genus}_mcmctree.ctl")

            # 输入树 (★ 含校准点标注)
            tf = find_treefile_for_ctl(ctl, search_dirs)
            if tf['treefile']:
                dst = os.path.join(outdir, f"{safe_genus}_input_tree.nwk")
                shutil.copy2(tf['treefile'], dst); n_copied += 1
                ok(f"{safe_genus}_input_tree.nwk  <- {os.path.basename(tf['treefile'])}")
            else:
                # 兜底: 找目录里所有 nwk/tre, 优先名字含 input/mcmctree 的
                cands = []
                for pat in ('*.nwk', '*.tre', '*tree*'):
                    cands += glob.glob(os.path.join(mt_dir, pat))
                cands = [c for c in cands
                         if os.path.basename(c) != 'FigTree.tre'
                         and 'molecular_rate' not in os.path.basename(c)]
                if cands:
                    dst = os.path.join(outdir, f"{safe_genus}_input_tree.nwk")
                    shutil.copy2(sorted(cands)[0], dst); n_copied += 1
                    ok(f"{safe_genus}_input_tree.nwk  (兜底: {os.path.basename(sorted(cands)[0])})")
                else:
                    warn("未找到输入树文件! 请手动找 mcmctree.ctl 中 treefile= 指向的文件")

            # FigTree.tre 头部 (诊断解析格式)
            figtree = os.path.join(mt_dir, 'FigTree.tre')
            hd = head_of(figtree, 3000)
            if hd:
                with open(os.path.join(outdir, f"{safe_genus}_figtree_head.txt"),
                          'wb') as f:
                    f.write(hd)
                n_copied += 1
                ok(f"{safe_genus}_figtree_head.txt")

            # mcmc.txt 头部 (节点编号对照)
            mcmc = os.path.join(mt_dir, 'mcmc.txt')
            hd = head_of(mcmc, 1500)
            if hd:
                with open(os.path.join(outdir, f"{safe_genus}_mcmc_head.txt"),
                          'wb') as f:
                    f.write(hd)
                n_copied += 1
                ok(f"{safe_genus}_mcmc_head.txt")
        else:
            warn(f"未找到 09_mcmctree 目录 (在 {base} 下)")

        # ---- calibrations ----
        cal = find_calibrations(base)
        if cal:
            dst = os.path.join(outdir, f"{safe_genus}_calibrations.tsv")
            shutil.copy2(cal, dst); n_copied += 1
            ok(f"{safe_genus}_calibrations.tsv  <- {os.path.relpath(cal, base)}")
        else:
            warn("未找到 calibrations 文件 (稍后口头告诉我校准来源即可)")

        print(f"  本属共收集 {n_copied} 个文件")

    banner("完成")
    print(f"所有文件已放入: {outdir}/")
    print("\n请把这个文件夹整体发给我 (或打包 zip), 重点确认每个属都有:")
    print("  ★ {genus}_input_tree.nwk   <- 含校准点标注的输入树")
    print("    {genus}_calibrations.tsv (若存在)")
    print("    {genus}_figtree_head.txt")
    print("    {genus}_mcmc_head.txt")


if __name__ == '__main__':
    main()
