#!/usr/bin/env python3
# kegg_genus_mag.py — 属内海草MAG功能特征描述（KEGG KO矩阵 → 热图 + 特征表）
#
# 热图编码方案（v3, 无纹理版）:
#   色条颜色 = 三大代谢类别 (Carbon=蓝 / Nitrogen=橙 / Sulfur=绿), 纯色
#   块内文字 = C01../N01../S01.. 竖排编码, 跨属稳定, 与图例一一对应
#   图例     = 完整编码表（C01-C15 / N01-N06 / S01-S06 全部列出）,
#              在场 = 大类纯色块; 缺席 = 灰色块 + (absent) 标注
#   → 编号连续无跳号; 缺席一目了然且语义明确; 跨图对照编码恒定
#
# v3.1 Adobe Illustrator 兼容性修复:
#   1. pdf.fonttype=42 (TrueType 字体, 避免 Type3 乱码)
#   2. 热图 imshow 栅格化 (set_rasterized), AI 中为整体位图, 不会错位
#   3. 删除 path_effects (withStroke 在 AI 中导致描边路径错乱)
#   4. 去掉所有 alpha 半透明 (axvline 虚线、图例底框), 避免 transparency group
#   5. 色条白边加粗 0.6→0.8, 避免 AI 对细描边的解释偏差

# ─── 配置区 ─────────────────────────────────────────────────────
import sys, os, re, glob
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib as mpl

mpl.rcParams['pdf.fonttype'] = 42    # 保留，PDF 备用
mpl.rcParams['svg.fonttype'] = 'path'   # ← 新增: 文字转轮廓路径

WF_DIR = r"/mnt/e/Linux_wf/1.2026/eggnog_cazy"       # genome_wf.py 所在目录
DATA_DIR = r"/mnt/e/Linux_wf/1.2026/eggnog_cazy"     # 5份KO矩阵所在目录
OUT_DIR = os.path.join(DATA_DIR, "04c_kegg_genus_mag")

MAG_PATTERNS = [r"bin\d+$"]   # 海草MAG命名规则（bin 结尾），可加条目
OUTGROUPS = ["P_aeru", "M_purp", "V_chol", "S_onei", "E_sedi"]  # 外群缩写

KO_FILES = {
    "Photobacterium": "Photobacterium_KEGG_KO_Count_Matrix.csv",
    "GCA-2746365":    "GCA-2746365_KEGG_KO_Count_Matrix.csv",
    "JABDPF01":       "JABDPF01_KEGG_KO_Count_Matrix.csv",
    "Sva-25":         "Sva-25_KEGG_KO_Count_Matrix.csv",
    "SZUA-186":       "SZUA-186_KEGG_KO_Count_Matrix.csv",
}

EGGNOG_DIRS = [
    "/mnt/e/Linux_wf/1.2026/0.Photobacterium/P_round2_results/04_eggnog",
    "/mnt/e/Linux_wf/1.2026/1.Sva-25/S_round2_results/04_eggnog",
    "/mnt/e/Linux_wf/1.2026/2.GCA-2746365/GCA_round2_results/04_eggnog",
    "/mnt/e/Linux_wf/1.2026/3.JABDPF01/JAB_round2_results/04_eggnog",
    "/mnt/e/Linux_wf/1.2026/4.SZUA-186/SZU_round2_results/04_eggnog",
]

# 三大代谢类别纯色 + 编码前缀
METATYPE_COLORS = {
    "Carbon":   "#2E6DB4",   # 蓝
    "Nitrogen": "#D2691E",   # 橙
    "Sulfur":   "#1E8449",   # 绿
}
META_LETTER = {"Carbon": "C", "Nitrogen": "N", "Sulfur": "S"}

# 色条块高度（需容纳竖排编码文字）
STRIP_H_MIN = 0.8
# ────────────────────────────────────────────────────────────────

sys.path.insert(0, WF_DIR)
from genome_wf import METABOLISM_KO_GENES

os.makedirs(OUT_DIR, exist_ok=True)
meta_types = list(METABOLISM_KO_GENES.keys())

# ─── 全局稳定编码（模块级一次生成, 跨属恒定）────────────────────
# SUB_CODE[("Carbon","citrate_cycle")] = "C02"
SUB_CODE = {}
for _meta in meta_types:
    for _i, _sp in enumerate(METABOLISM_KO_GENES[_meta], 1):
        SUB_CODE[(_meta, _sp)] = f"{META_LETTER[_meta]}{_i:02d}"

# 全部子通路完整列表（用于完整图例）
ALL_SUBS = [(m, sp) for m in meta_types for sp in METABOLISM_KO_GENES[m]]

# ─── KO -> (gene_name, function) 名称查找表 ─────────────────────
def build_ko_name_lookup(eggnog_dirs):
    """列序 (eggNOG-mapper v2, 0-indexed): p[7]=Description p[8]=Preferred_name p[11]=KEGG_ko
    补全策略: 首次记录; 后续仅回填空缺的 Gene_Name / Function。"""
    lookup = {}
    for eggnog_dir in eggnog_dirs:
        for f in sorted(glob.glob(os.path.join(eggnog_dir, "*.emapper.annotations"))):
            for line in open(f):
                if line.startswith('#') or not line.strip():
                    continue
                p = line.rstrip('\n').split('\t')
                if len(p) < 12:
                    continue
                gene = p[8].strip() if p[8].strip() not in ('-', '') else ''
                func = p[7].strip() if p[7].strip() not in ('-', '') else ''
                for ko in p[11].replace('ko:', '').split(','):
                    ko = ko.strip().upper()
                    if not ko.startswith('K'):
                        continue
                    old = lookup.get(ko)
                    if old is None:
                        lookup[ko] = (gene, func)
                    elif not old[0] and gene:
                        lookup[ko] = (gene, old[1])
                    elif not old[1] and func:
                        lookup[ko] = (old[0], func)
    return lookup

print("正在构建 KO 名称查找表 ...")
KO_LOOKUP = build_ko_name_lookup(EGGNOG_DIRS)
print(f"KO 名称查找表: {len(KO_LOOKUP)} 个 KO 已加载")

def classify(name):
    base = re.sub(r'^\d+_', '', name)
    if any(re.search(p, base) for p in MAG_PATTERNS):
        return "seagrass_MAG"
    if base in OUTGROUPS:
        return "outgroup"
    return "reference"

ROW_COLORS = {"seagrass_MAG": "#E8B33A", "outgroup": "#999999", "reference": "#4C72B0"}

# ─── 主循环 ─────────────────────────────────────────────────────
for genus, fname in KO_FILES.items():
    d = pd.read_csv(os.path.join(DATA_DIR, fname), index_col=0)
    sub = d.sort_index()
    group = pd.Series([classify(i) for i in sub.index], index=sub.index)

    # 列顺序: 按子通路块迭代生成 —— 每个子通路的列从构造上连续,
    # 编码/色条/边界线/图例共用同一份块定义, 结构上不可能错位。
    # 首归属规则: 一个 KO 出现在多个子通路时, 归入字典迭代顺序中靠前的那个。
    cols_sorted = []
    used = set()
    sub_order_in_fig = []   # 本图实际出现的子通路块, 按列顺序
    block_cols = {}         # (meta, sp) -> [col_index, ...]
    for meta in meta_types:
        for sp, kos in METABOLISM_KO_GENES[meta].items():
            blk = [k for k in kos if k in d.columns and k not in used]
            if not blk:
                continue
            used.update(blk)
            blk.sort()          # 块内 KO 按编号排序
            start = len(cols_sorted)
            cols_sorted.extend(blk)
            block_cols[(meta, sp)] = list(range(start, len(cols_sorted)))
            sub_order_in_fig.append((meta, sp))
    sub = sub[cols_sorted]
    pa = (sub > 0).astype(int)
    present = set(sub_order_in_fig)

    # 4) MAG 特有 / 缺失 KO 表
    mag_rows = sub.index[group == "seagrass_MAG"]
    ref_rows = sub.index[group == "reference"]
    recs = []
    for meta in meta_types:
        for sp, kos in METABOLISM_KO_GENES[meta].items():
            for ko in kos:
                if ko not in pa.columns:
                    continue
                mag_n = int(pa.loc[mag_rows, ko].sum()) if len(mag_rows) else 0
                ref_n = int(pa.loc[ref_rows, ko].sum()) if len(ref_rows) else 0
                flag = "MAG_unique" if (mag_n > 0 and ref_n == 0 and len(ref_rows) > 0) else \
                       ("MAG_missing" if (mag_n == 0 and ref_n == len(ref_rows) and len(ref_rows) > 0) else "")
                if flag:
                    gene, func = KO_LOOKUP.get(ko, ("", ""))
                    recs.append({"KO": ko, "Gene_Name": gene, "Function": func,
                                 "Feature": flag, "MetaType": meta, "SubPathway": sp,
                                 "MAG_present": f"{mag_n}/{len(mag_rows)}",
                                 "Reference_present": f"{ref_n}/{len(ref_rows)}"})
    pd.DataFrame(recs).to_csv(os.path.join(OUT_DIR, f"{genus}_MAG_feature_KOs.csv"), index=False)

    # 5) 子通路完整性对比表
    sub_path_stats = []
    for meta, subs in METABOLISM_KO_GENES.items():
        for sp, kos in subs.items():
            kset = [k for k in kos if k in pa.columns]
            if not kset:
                continue
            sub_path_stats.append({
                "MetaType": meta, "SubPathway": sp, "n_KO": len(kset),
                "MAG_complete_pct": round(pa.loc[mag_rows, kset].mean().mean()*100, 1) if len(mag_rows) else np.nan,
                "Reference_mean_pct": round(pa.loc[ref_rows, kset].mean().mean()*100, 1) if len(ref_rows) else np.nan})
    pd.DataFrame(sub_path_stats).to_csv(os.path.join(OUT_DIR, f"{genus}_subpathway_completeness.csv"), index=False)

    # 6) 热图（色=大类纯色, 编码=块内竖排文字; 图例=完整编码表）
    n_g, n_k = pa.shape
    fig = plt.figure(figsize=(max(14, n_k*0.16+2), max(6, n_g*0.32+3.5)))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.3, 12], hspace=0.08)

    strip_y = n_g - 0.5
    strip_h = max(STRIP_H_MIN, n_g*0.05)

    # --- 顶部图例轴（完整编码表: 在场=大类纯色, 缺席=灰色+(absent)标注）---
    ax_leg = fig.add_subplot(gs[0])
    ax_leg.axis('off')
    legend_patches = []
    for t in ALL_SUBS:
        if t in present:
            legend_patches.append(mpatches.Patch(
                facecolor=METATYPE_COLORS[t[0]], edgecolor='none',
                label=f"{SUB_CODE[t]} · {t[1]}"))
        else:
            legend_patches.append(mpatches.Patch(
                facecolor='#E0E0E0', edgecolor='#AAAAAA', linewidth=0.5,
                label=f"{SUB_CODE[t]} · {t[1]} (absent)"))
    ncol_leg = max(1, min(len(legend_patches), 6))
    leg = ax_leg.legend(handles=legend_patches, loc='lower center',
                        fontsize=6.5, frameon=True, framealpha=1.0,          # ← 改动: 0.95 → 1.0
                        edgecolor='#CCCCCC', handlelength=1.4, handleheight=1.0,
                        title="Sub-pathways", title_fontsize=7.5, borderpad=0.5,
                        ncol=ncol_leg)
    leg.get_frame().set_linewidth(0.5)

    # --- 主热图轴 ---
    ax = fig.add_subplot(gs[1])
    im = ax.imshow(pa.values, cmap='Greys', aspect='auto',
                   vmin=0, vmax=1, interpolation='nearest')
    im.set_rasterized(True)                                                  # ← 改动: 热图栅格化

    # 色条: 逐块绘制大类纯色矩形（一个块一条 patch）; 白边加粗防 AI 细线偏差
    for t, col_idxs in block_cols.items():
        lo, hi = col_idxs[0], col_idxs[-1]
        ax.add_patch(mpatches.Rectangle((lo-0.5, strip_y), hi-lo+1, strip_h,
                     facecolor=METATYPE_COLORS[t[0]],
                     edgecolor='white', linewidth=0.8))                     # ← 改动: 0.6 → 0.8

    # 块中心竖排编码（白字粗体; 删除 path_effects 避免 AI 描边路径错乱）
    for t, col_idxs in block_cols.items():
        ax.text(sum(col_idxs)/len(col_idxs), strip_y + strip_h/2, SUB_CODE[t],
                rotation=90, ha='center', va='center',
                fontsize=5, color='white', fontweight='bold')               # ← 改动: 无 path_effects

    # 行侧分类色条（金=MAG / 灰=外群 / 蓝=参考基因组）
    for r, g in enumerate(pa.index):
        ax.add_patch(mpatches.Rectangle((-1.2, r-0.4), 0.6, 0.8,
                     facecolor=ROW_COLORS[group.loc[g]], clip_on=False))

    # 块间边界虚线（直接用块起点; 删 alpha, 用浅灰实色替代半透明深灰）
    for t, col_idxs in block_cols.items():
        ax.axvline(col_idxs[0]-0.5, color='#BBBBBB', lw=0.8, ls='--')       # ← 改动: 无 alpha

    ax.set_xticks(range(n_k)); ax.set_xticklabels(cols_sorted, rotation=90, fontsize=5)
    ax.set_yticks(range(n_g)); ax.set_yticklabels(pa.index, fontsize=6.5)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xticks(np.arange(-0.5, n_k, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, n_g, 1), minor=True)
    ax.grid(which='minor', color='white', lw=0.4)
    ax.tick_params(which='minor', size=0)
    ax.set_ylim(-0.5, strip_y + strip_h + 0.3)

    handles = [mpatches.Patch(color=c, label=k) for k, c in ROW_COLORS.items()]
    ax.legend(handles=handles, loc='upper left', bbox_to_anchor=(1.01, 1.0),
              fontsize=7, frameon=False, title="Genome type", title_fontsize=7.5)

    fig.suptitle(f"{genus} — C/N/S metabolism KO presence/absence (seagrass MAG highlighted)",
                 fontsize=12, fontweight='bold', y=0.995)
    plt.tight_layout()
    # SVG 为主（AI 兼容性最好）
    plt.savefig(os.path.join(OUT_DIR, f"{genus}_KEGG_MAG_heatmap.svg"),
                bbox_inches='tight', dpi=300)
    # PDF 作为备用（若需要投稿 PDF 版本）
    plt.savefig(os.path.join(OUT_DIR, f"{genus}_KEGG_MAG_heatmap.pdf"),
                bbox_inches='tight', dpi=300)
    plt.close()

    n_unique = sum(1 for r in recs if r["Feature"] == "MAG_unique")
    n_missing = sum(1 for r in recs if r["Feature"] == "MAG_missing")
    codes_shown = ", ".join(SUB_CODE[t] for t in sub_order_in_fig)
    absent = [SUB_CODE[t] for t in ALL_SUBS if t not in present]
    print(f"[OK] {genus}: {n_g} genomes x {n_k} KOs, "
          f"MAG={list(mag_rows)}, unique={n_unique}, missing={n_missing}")
    print(f"     在场子通路: {codes_shown}")
    print(f"     缺席子通路: {', '.join(absent) if absent else '无'}")

print(f"\n全部完成，输出目录: {OUT_DIR}")
