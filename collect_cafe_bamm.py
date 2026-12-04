#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
collect_cafe_bamm_results.py — Collect key CAFE5/BAMM files from each genus's
result directory, rename them as "genus_originalfilename", place in collected/ (large files keep head/tail only).

Usage: python collect_cafe_bamm_results.py -c ../paths.json
Output: ./collected_cafe_bamm/ directory, containing for each genus:
  {genus}_cafe_Param_estimates.txt   <- CAFE5 global birth-death parameters ★most important
  {genus}_cafe_Log_report_tail.txt   <- CAFE5 log tail (run summary)
  {genus}_cafe_Base_count.tab        <- Gene family counts per node
  {genus}_cafe_Base_change.tab       <- Expansion/contraction counts per branch
  {genus}_cafe_Base_asr.tre          <- Ancestral state reconstruction tree
  {genus}_cafe_node_detailed.tsv     <- Node-level family counts/gain/loss (script-generated)
  {genus}_cafe_branch_events.tsv     <- Branch-level gain/loss (script-generated)
  {genus}_cafe_leaf_orthologues.tsv  <- Family counts per genome (script-generated)
  {genus}_cafe_family_results.txt    <- Family-level test results (copied only if found)
  {genus}_bamm_priors.txt            <- BAMM prior parameters
  {genus}_bamm_branch_rates.tsv      <- Branch rate table (lambda/mu/net_div)
  {genus}_bamm_node_rates.tsv        <- Node rate summary
  {genus}_bamm_shift_nodes.tsv       <- Significant rate-shift nodes (missing = no significant shifts, which is itself a result)
  {genus}_bamm_mcmc_head.txt         <- Head of the MCMC chain (to confirm column names/generations)
"""
import os, re, sys, json, shutil, argparse, glob

W = 60
def banner(t): print(f"\n{'='*W}\n  {t}\n{'='*W}")
def info(t):   print(f"  → {t}")
def ok(t):     print(f"  ✔ {t}")
def warn(t):   print(f"  ⚠ {t}")

# (source file relative name, output infix, mode, description)
# mode: full / head:N / tail:N
CAFE_ITEMS = [
    # ↓↓↓ New: actual CAFE5 v5 output files ↓↓↓
    ('results/Base_report.cafe',      'cafe_report',      'full',    'Global lambda estimate ★'),
    ('results/Base_results.txt',      'cafe_results',     'head:60', 'Whole-tree summary (expansion/contraction family statistics)'),
    ('results/Base_family_results.txt','cafe_family_results','head:20','Family-level tests (P-values)'),
    ('results/Base_clade_results.txt','cafe_clade_results','head:60', 'Significant expansion/contraction summary per branch'),
    # ↓↓↓ Kept from before ↓↓↓
    ('results/Log_report.txt',        'cafe_Log_report_tail', 'tail:80', 'CAFE5 log tail'),
    ('results/Base_count.tab',        'cafe_Base_count',      'head:15', 'Family counts per node'),
    ('results/Base_change.tab',       'cafe_Base_change',     'head:15', 'Expansion/contraction per branch'),
    ('results/Base_asr.tre',          'cafe_Base_asr',        'full',    'Ancestral state tree (large, auto-truncated on concatenation)'),
    ('node_detailed_data.tsv',        'cafe_node_detailed',   'full',    'Node-level statistics'),
    ('branch_events_data.tsv',        'cafe_branch_events',   'full',    'Branch-level gain/loss'),
    ('leaf_orthologues.tsv',          'cafe_leaf_orthologues','full',    'Family counts per genome'),
]
BAMM_ITEMS = [
    ('bamm_priors.txt',              'bamm_priors',           'full',    'BAMM priors'),
    ('branch_rates_table.tsv',       'bamm_branch_rates',     'full',    'Branch rate table'),
    ('node_rates_summary.tsv',       'bamm_node_rates',       'full',    'Node rate summary'),
    ('significant_shift_nodes.tsv',  'bamm_shift_nodes',      'full',    'Significant shift nodes (missing = none)'),
    ('mcmc_out.txt',                 'bamm_mcmc_head',        'head:15', 'Head of the MCMC chain'),
]

def locate_subdir(base, names):
    """Find the first directory under base (up to 2 levels down) whose name matches any value in names"""
    for name in names:
        p = os.path.join(base, name)
        if os.path.isdir(p):
            return p
    for dirpath, dirnames, _ in os.walk(base):
        for dd in dirnames:
            if dd in names:
                return os.path.join(dirpath, dd)
    return None

def write_part(src, dst, mode):
    if mode == 'full':
        shutil.copy2(src, dst)
    else:
        n = int(mode.split(':')[1])
        with open(src, 'r', errors='replace') as fi:
            lines = fi.readlines()[:n] if mode.startswith('head') else fi.readlines()[-n:]
        with open(dst, 'w', encoding='utf-8') as fo:
            fo.write(''.join(lines))
            fo.write(f"\n...({mode} truncated)\n")

def collect_items(base, items, safe_genus, outdir, results_dirname):
    """Locate the results_dirname directory under base and collect items; return the number collected"""
    d = locate_subdir(base, {results_dirname, results_dirname.lstrip('0123456789_')})
    if not d:
        warn(f"Directory {results_dirname} not found (under {base})")
        return 0
    info(f"{results_dirname} directory: {d}")
    n = 0
    for rel, mid, mode, desc in items:
        src = os.path.join(d, rel)
        # Fallback: search recursively under base by filename
        if not os.path.exists(src):
            hits = glob.glob(os.path.join(base, '**', os.path.basename(rel)), recursive=True)
            if hits:
                src = sorted(hits)[0]
            else:
                warn(f"  missing  {rel}  ({desc})")
                continue
        dst = os.path.join(outdir, f"{safe_genus}_{mid}{os.path.splitext(rel)[1]}")
        write_part(src, dst, mode)
        n += 1
        kb = os.path.getsize(dst) / 1024
        ok(f"{safe_genus}_{mid}{os.path.splitext(rel)[1]}  ({kb:.1f} KB, {mode})  [{desc}]")
    return n

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('-c', '--config', required=True, help='path to paths.json')
    ap.add_argument('-o', '--out', default='collected_cafe_bamm', help='output directory')
    args = ap.parse_args()

    banner("Collecting key CAFE5/BAMM files for each genus")
    cfg_path = os.path.abspath(args.config)
    with open(cfg_path) as f:
        cfg = json.load(f)
    cfg_dir = os.path.dirname(cfg_path)
    info(f"Reading config: {cfg_path} ({len(cfg)} genera)")

    outdir = os.path.abspath(args.out)
    os.makedirs(outdir, exist_ok=True)

    for genus, val in cfg.items():
        banner(genus)
        # Same directory resolution logic as the mcmctree collection script
        if isinstance(val, dict):
            base = val.get('mcmctree', '')
            if base:
                base = os.path.dirname(os.path.dirname(base))
            else:
                base = ''
        else:
            base = val
        if not base:
            warn(f"Cannot resolve genus root directory, skipping")
            continue
        if not os.path.isabs(base):
            base = os.path.join(cfg_dir, base)
        base = os.path.abspath(base)
        if not os.path.isdir(base):
            warn(f"Directory does not exist: {base}")
            continue
        info(f"Genus root directory: {base}")

        safe_genus = re.sub(r'[^\w\-]', '_', genus)
        n1 = collect_items(base, CAFE_ITEMS, safe_genus, outdir, '10_cafe5')
        n2 = collect_items(base, BAMM_ITEMS, safe_genus, outdir, '11_bamm')
        print(f"  Collected {n1 + n2} files for this genus (CAFE5: {n1}, BAMM: {n2})")

    banner("Done")
    print(f"All files placed in: {outdir}/")
    print("\nPlease verify the key files for each genus (missing ones do not block concatenation, but note their implications):")
    print("  ★ {genus}_cafe_Param_estimates.txt   Global birth-death parameters")
    print("  ★ {genus}_cafe_node_detailed.tsv     Node-level expansion/contraction")
    print("  ★ {genus}_bamm_branch_rates.tsv      Branch rates")
    print("  {genus}_bamm_shift_nodes.tsv         If missing = no significant rate shifts detected")
    print("\nAfter confirmation, run: python concat_cafe_bamm.py -d collected")

if __name__ == '__main__':
    main()
