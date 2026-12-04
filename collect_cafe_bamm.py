#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
collect_cafe_bamm_results.py — 从每个属的结果目录中收集 CAFE5/BAMM 关键文件,
按 "属名_原文件名" 重命名后统一放入 collected/ 文件夹 (大文件只取头部/尾部)。

用法: python collect_cafe_bamm_results.py -c ../paths.json
输出: ./collected_cafe_bamm/ 目录, 内含每个属的:
  {genus}_cafe_Param_estimates.txt   <- CAFE5 全局 birth-death 参数 ★最重要
  {genus}_cafe_Log_report_tail.txt   <- CAFE5 日志尾部 (运行概要)
  {genus}_cafe_Base_count.tab        <- 各节点基因家族数
  {genus}_cafe_Base_change.tab       <- 各分支扩张/收缩数
  {genus}_cafe_Base_asr.tre          <- 祖先状态重建树
  {genus}_cafe_node_detailed.tsv     <- 节点级家族数/gain/loss (脚本生成)
  {genus}_cafe_branch_events.tsv     <- 分支级 gain/loss (脚本生成)
  {genus}_cafe_leaf_orthologues.tsv  <- 每个基因组的家族数 (脚本生成)
  {genus}_cafe_family_results.txt    <- 家族水平检验结果 (找到才拷)
  {genus}_bamm_priors.txt            <- BAMM 先验参数
  {genus}_bamm_branch_rates.tsv      <- 分支速率表 (lambda/mu/net_div)
  {genus}_bamm_node_rates.tsv        <- 节点速率汇总
  {genus}_bamm_shift_nodes.tsv       <- 显著速率转换节点 (缺失=无显著转换, 本身就是结果)
  {genus}_bamm_mcmc_head.txt         <- MCMC 链头部 (确认列名/代数)
"""
import os, re, sys, json, shutil, argparse, glob

W = 60
def banner(t): print(f"\n{'='*W}\n  {t}\n{'='*W}")
def info(t):   print(f"  → {t}")
def ok(t):     print(f"  ✔ {t}")
def warn(t):   print(f"  ⚠ {t}")

# (源文件相对名, 输出中缀, 模式, 说明)
# 模式: full / head:N / tail:N
CAFE_ITEMS = [
    # ↓↓↓ 新增: CAFE5 v5 实际输出文件 ↓↓↓
    ('results/Base_report.cafe',      'cafe_report',      'full',    '全局 lambda 估计 ★'),
    ('results/Base_results.txt',      'cafe_results',     'head:60', '全树汇总 (扩张/收缩家族统计)'),
    ('results/Base_family_results.txt','cafe_family_results','head:20','家族水平检验 (P值)'),
    ('results/Base_clade_results.txt','cafe_clade_results','head:60', '各分支显著扩张/收缩汇总'),
    # ↓↓↓ 保留原有 ↓↓↓
    ('results/Log_report.txt',        'cafe_Log_report_tail', 'tail:80', 'CAFE5 日志尾部'),
    ('results/Base_count.tab',        'cafe_Base_count',      'head:15', '各节点家族数'),
    ('results/Base_change.tab',       'cafe_Base_change',     'head:15', '各分支扩张/收缩'),
    ('results/Base_asr.tre',          'cafe_Base_asr',        'full',    '祖先状态树 (大, 拼接时自动截断)'),
    ('node_detailed_data.tsv',        'cafe_node_detailed',   'full',    '节点级统计'),
    ('branch_events_data.tsv',        'cafe_branch_events',   'full',    '分支级 gain/loss'),
    ('leaf_orthologues.tsv',          'cafe_leaf_orthologues','full',    '每个基因组的家族数'),
]
BAMM_ITEMS = [
    ('bamm_priors.txt',              'bamm_priors',           'full',    'BAMM 先验'),
    ('branch_rates_table.tsv',       'bamm_branch_rates',     'full',    '分支速率表'),
    ('node_rates_summary.tsv',       'bamm_node_rates',       'full',    '节点速率汇总'),
    ('significant_shift_nodes.tsv',  'bamm_shift_nodes',      'full',    '显著转换节点 (缺失=无)'),
    ('mcmc_out.txt',                 'bamm_mcmc_head',        'head:15', 'MCMC 链头部'),
]

def locate_subdir(base, names):
    """在 base 及其下 2 层目录里找第一个名为 names 中任一值的目录"""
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
            fo.write(f"\n...({mode} 截断)\n")

def collect_items(base, items, safe_genus, outdir, results_dirname):
    """在 base 下定位 results_dirname 目录, 按条目收集; 返回收集数"""
    d = locate_subdir(base, {results_dirname, results_dirname.lstrip('0123456789_')})
    if not d:
        warn(f"未找到 {results_dirname} 目录 (在 {base} 下)")
        return 0
    info(f"{results_dirname} 目录: {d}")
    n = 0
    for rel, mid, mode, desc in items:
        src = os.path.join(d, rel)
        # 兜底: 按文件名在 base 下递归找
        if not os.path.exists(src):
            hits = glob.glob(os.path.join(base, '**', os.path.basename(rel)), recursive=True)
            if hits:
                src = sorted(hits)[0]
            else:
                warn(f"  缺失  {rel}  ({desc})")
                continue
        dst = os.path.join(outdir, f"{safe_genus}_{mid}{os.path.splitext(rel)[1]}")
        write_part(src, dst, mode)
        n += 1
        kb = os.path.getsize(dst) / 1024
        ok(f"{safe_genus}_{mid}{os.path.splitext(rel)[1]}  ({kb:.1f} KB, {mode})  [{desc}]")
    return n

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('-c', '--config', required=True, help='paths.json 路径')
    ap.add_argument('-o', '--out', default='collected_cafe_bamm', help='输出目录')
    args = ap.parse_args()

    banner("收集各属 CAFE5/BAMM 关键文件")
    cfg_path = os.path.abspath(args.config)
    with open(cfg_path) as f:
        cfg = json.load(f)
    cfg_dir = os.path.dirname(cfg_path)
    info(f"读取配置: {cfg_path} ({len(cfg)} 个属)")

    outdir = os.path.abspath(args.out)
    os.makedirs(outdir, exist_ok=True)

    for genus, val in cfg.items():
        banner(genus)
        # 与 mcmctree 收集脚本相同的目录解析逻辑
        if isinstance(val, dict):
            base = val.get('mcmctree', '')
            if base:
                base = os.path.dirname(os.path.dirname(base))
            else:
                base = ''
        else:
            base = val
        if not base:
            warn(f"无法解析属根目录, 跳过")
            continue
        if not os.path.isabs(base):
            base = os.path.join(cfg_dir, base)
        base = os.path.abspath(base)
        if not os.path.isdir(base):
            warn(f"目录不存在: {base}")
            continue
        info(f"属根目录: {base}")

        safe_genus = re.sub(r'[^\w\-]', '_', genus)
        n1 = collect_items(base, CAFE_ITEMS, safe_genus, outdir, '10_cafe5')
        n2 = collect_items(base, BAMM_ITEMS, safe_genus, outdir, '11_bamm')
        print(f"  本属共收集 {n1 + n2} 个文件 (CAFE5: {n1}, BAMM: {n2})")

    banner("完成")
    print(f"所有文件已放入: {outdir}/")
    print("\n请确认每个属的重点文件 (缺失不影响后面拼接, 但要留意含义):")
    print("  ★ {genus}_cafe_Param_estimates.txt   全局 birth-death 参数")
    print("  ★ {genus}_cafe_node_detailed.tsv     节点级扩张/收缩")
    print("  ★ {genus}_bamm_branch_rates.tsv      分支速率")
    print("  {genus}_bamm_shift_nodes.tsv         若缺失 = 未检测到显著速率转换")
    print("\n确认后运行: python concat_cafe_bamm.py -d collected")

if __name__ == '__main__':
    main()
