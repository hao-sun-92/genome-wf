#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
collect_inputs.py — Collect key divergence-time/CAFE5/BAMM files from each genus's
result directory, rename them as "genus_originalfilename", place in collected/.

Usage:
    python collect_inputs.py -c ../paths.json

Output: ./collected_mcmctree/ directory, containing for each genus:
    {genus}_input_tree.nwk        <- mcmctree input tree (with calibration annotations) ★most important
    {genus}_calibrations.tsv      <- Calibration file (copied only if found)
    {genus}_mcmctree.ctl          <- Run parameters
    {genus}_figtree_head.txt      <- First 3000 characters of FigTree.tre (for fixing the parser)
    {genus}_mcmc_head.txt         <- First 10 lines of mcmc.txt (to confirm node numbering t_nXX)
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
    """Find the first directory under base (up to 2 levels down) whose name matches any value in names"""
    for name in names:
        p = os.path.join(base, name)
        if os.path.isdir(p):
            return p
    # Recursive two-level search
    for dirpath, dirnames, _ in os.walk(base):
        for dd in dirnames:
            if dd in names:
                return os.path.join(dirpath, dd)
    return None


def find_treefile_for_ctl(ctl_path, search_dirs):
    """Read the file pointed to by treefile= in mcmctree.ctl and look for it in several candidate directories"""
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
    """Recursively search under base for calibration files"""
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
    ap.add_argument('-c', '--config', required=True, help='path to paths.json')
    ap.add_argument('-o', '--out', default='collected_mcmctree', help='output directory')
    args = ap.parse_args()

    banner("Collecting key files for each genus")
    cfg_path = os.path.abspath(args.config)
    with open(cfg_path) as f:
        cfg = json.load(f)
    cfg_dir = os.path.dirname(cfg_path)
    info(f"Reading config: {cfg_path} ({len(cfg)} genera)")

    outdir = os.path.abspath(args.out)
    os.makedirs(outdir, exist_ok=True)

    for genus, val in cfg.items():
        banner(genus)
        # Resolve the base directory
        if isinstance(val, dict):
            # Old format: {"mcmctree": "...", ...} -> take two levels up from mcmctree
            base = val.get('mcmctree', '')
            if base:
                base = os.path.dirname(os.path.dirname(base))
        else:
            base = val
        if not os.path.isabs(base):
            base = os.path.join(cfg_dir, base)
        base = os.path.abspath(base)
        if not os.path.isdir(base):
            warn(f"Directory does not exist: {base}")
            continue
        info(f"Genus root directory: {base}")

        safe_genus = re.sub(r'[^\w\-]', '_', genus)
        n_copied = 0

        # ---- Locate 09_mcmctree ----
        mt_dir = locate_subdir(base, {'09_mcmctree', 'mcmctree'})
        if mt_dir:
            info(f"mcmctree directory: {mt_dir}")
            search_dirs = [mt_dir,
                           os.path.dirname(mt_dir),
                           os.path.join(os.path.dirname(mt_dir), '08_iqtree')]

            # mcmctree.ctl
            ctl = os.path.join(mt_dir, 'mcmctree.ctl')
            if os.path.exists(ctl):
                dst = os.path.join(outdir, f"{safe_genus}_mcmctree.ctl")
                shutil.copy2(ctl, dst); n_copied += 1
                ok(f"{safe_genus}_mcmctree.ctl")

            # Input tree (★ with calibration annotations)
            tf = find_treefile_for_ctl(ctl, search_dirs)
            if tf['treefile']:
                dst = os.path.join(outdir, f"{safe_genus}_input_tree.nwk")
                shutil.copy2(tf['treefile'], dst); n_copied += 1
                ok(f"{safe_genus}_input_tree.nwk  <- {os.path.basename(tf['treefile'])}")
            else:
                # Fallback: find all nwk/tre files in the directory, preferring names containing input/mcmctree
                cands = []
                for pat in ('*.nwk', '*.tre', '*tree*'):
                    cands += glob.glob(os.path.join(mt_dir, pat))
                cands = [c for c in cands
                         if os.path.basename(c) != 'FigTree.tre'
                         and 'molecular_rate' not in os.path.basename(c)]
                if cands:
                    dst = os.path.join(outdir, f"{safe_genus}_input_tree.nwk")
                    shutil.copy2(sorted(cands)[0], dst); n_copied += 1
                    ok(f"{safe_genus}_input_tree.nwk  (fallback: {os.path.basename(sorted(cands)[0])})")
                else:
                    warn("Input tree file not found! Please manually locate the file pointed to by treefile= in mcmctree.ctl")

            # FigTree.tre head (diagnose parsing format)
            figtree = os.path.join(mt_dir, 'FigTree.tre')
            hd = head_of(figtree, 3000)
            if hd:
                with open(os.path.join(outdir, f"{safe_genus}_figtree_head.txt"),
                          'wb') as f:
                    f.write(hd)
                n_copied += 1
                ok(f"{safe_genus}_figtree_head.txt")

            # mcmc.txt head (node numbering reference)
            mcmc = os.path.join(mt_dir, 'mcmc.txt')
            hd = head_of(mcmc, 1500)
            if hd:
                with open(os.path.join(outdir, f"{safe_genus}_mcmc_head.txt"),
                          'wb') as f:
                    f.write(hd)
                n_copied += 1
                ok(f"{safe_genus}_mcmc_head.txt")
        else:
            warn(f"09_mcmctree directory not found (under {base})")

        # ---- calibrations ----
        cal = find_calibrations(base)
        if cal:
            dst = os.path.join(outdir, f"{safe_genus}_calibrations.tsv")
            shutil.copy2(cal, dst); n_copied += 1
            ok(f"{safe_genus}_calibrations.tsv  <- {os.path.relpath(cal, base)}")
        else:
            warn("Calibrations file not found (just tell me the calibration sources later)")

        print(f"  Collected {n_copied} files for this genus")

    banner("Done")
    print(f"All files placed in: {outdir}/")
    print("\nPlease send me this whole folder (or a zip), and confirm each genus has:")
    print("  ★ {genus}_input_tree.nwk   <- input tree with calibration annotations")
    print("    {genus}_calibrations.tsv (if present)")
    print("    {genus}_figtree_head.txt")
    print("    {genus}_mcmc_head.txt")


if __name__ == '__main__':
    main()
