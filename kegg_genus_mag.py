#!/usr/bin/env python3
# kegg_genus_mag.py — Functional characterization of seagrass MAGs within a genus (KEGG KO matrix → heatmap + feature table)
#
# Heatmap encoding scheme (v3, texture-free version):
#   Color strip color = three major metabolic categories (Carbon=blue / Nitrogen=orange / Sulfur=green), solid color
#   Text inside blocks = C01../N01../S01.. vertical codes, stable across genera, one-to-one with the legend
#   Legend     = complete code table (all of C01-C15 / N01-N06 / S01-S06 listed),
#              present = solid color block of the major category; absent = gray block + (absent) label
#   → Consecutive numbering with no gaps; absence is obvious at a glance and semantically clear; codes remain constant across figures
#
# v3.1 Adobe Illustrator compatibility fixes:
#   1. pdf.fonttype=42 (TrueType fonts, avoids Type3 garbled text)
#   2. Heatmap imshow rasterized (set_rasterized), rendered as one bitmap in AI, no misalignment
#   3. Removed path_effects (withStroke causes stroke path corruption in AI)
#   4. Removed all alpha transparency (axvline dashed lines, legend frame), avoids transparency group
#   5. Color strip white border thickened 0.6→0.8, avoids AI misinterpretation of thin strokes

# ─── Configuration section ─────────────────────────────────────────────────────
import sys, os, re, glob
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib as mpl

mpl.rcParams['pdf.fonttype'] = 42    # kept, fallback for PDF
mpl.rcParams['svg.fonttype'] = 'path'   # ← new: convert text to outline paths

WF_DIR = r"/mnt/e/Linux_wf/1.2026/eggnog_cazy"       # directory containing genome_wf.py
DATA_DIR = r"/mnt/e/Linux_wf/1.2026/eggnog_cazy"     # directory containing the 5 KO matrices
OUT_DIR = os.path.join(DATA_DIR, "04c_kegg_genus_mag")

MAG_PATTERNS = [r"bin\d+$"]   # seagrass MAG naming rule (ending with bin); more entries can be added
OUTGROUPS = ["P_aeru", "M_purp", "V_chol", "S_onei", "E_sedi"]  # outgroup abbreviations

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

# Solid colors of the three major metabolic categories + code prefixes
METATYPE_COLORS = {
    "Carbon":   "#2E6DB4",   # blue
    "Nitrogen": "#D2691E",   # orange
    "Sulfur":   "#1E8449",   # green
}
META_LETTER = {"Carbon": "C", "Nitrogen": "N", "Sulfur": "S"}

# Height of color strip blocks (must fit vertical code text)
STRIP_H_MIN = 0.8
# ────────────────────────────────────────────────────────────────

sys.path.insert(0, WF_DIR)
from genome_wf import METABOLISM_KO_GENES

os.makedirs(OUT_DIR, exist_ok=True)
meta_types = list(METABOLISM_KO_GENES.keys())

# ─── Globally stable codes (generated once at module level, constant across genera) ────────────────
# SUB_CODE[("Carbon","citrate_cycle")] = "C02"
SUB_CODE = {}
for _meta in meta_types:
    for _i, _sp in enumerate(METABOLISM_KO_GENES[_meta], 1):
        SUB_CODE[(_meta, _sp)] = f"{META_LETTER[_meta]}{_i:02d}"

# Complete list of all sub-pathways (for the full legend)
ALL_SUBS = [(m, sp) for m in meta_types for sp in METABOLISM_KO_GENES[m]]

# ─── KO -> (gene_name, function) name lookup table ─────────────
def build_ko_name_lookup(eggnog_dirs):
    """Column order (eggNOG-mapper v2, 0-indexed): p[7]=Description p[8]=Preferred_name p[11]=KEGG_ko
    Backfill strategy: record on first occurrence; afterwards only fill in missing Gene_Name / Function."""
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

print("Building KO name lookup table ...")
KO_LOOKUP = build_ko_name_lookup(EGGNOG_DIRS)
print(f"KO name lookup table: {len(KO_LOOKUP)} KOs loaded")

def classify(name):
    base = re.sub(r'^\d+_', '', name)
    if any(re.search(p, base) for p in MAG_PATTERNS):
        return "seagrass_MAG"
    if base in OUTGROUPS:
        return "outgroup"
    return "reference"

ROW_COLORS = {"seagrass_MAG": "#E8B33A", "outgroup": "#999999", "reference": "#4C72B0"}

# ─── Main loop ─────────────────────────────────────────────────────
for genus, fname in KO_FILES.items():
    d = pd.read_csv(os.path.join(DATA_DIR, fname), index_col=0)
    sub = d.sort_index()
    group = pd.Series([classify(i) for i in sub.index], index=sub.index)

    # Column order: generated by iterating over sub-pathway blocks — each sub-pathway's columns are contiguous by construction;
    # codes/strips/boundaries/legend share the same block definitions, so structural misalignment is impossible.
    # First-assignment rule: a KO appearing in multiple sub-pathways goes to the earliest one in dict iteration order.
    cols_sorted = []
    used = set()
    sub_order_in_fig = []   # sub-pathway blocks actually present in this figure, in column order
    block_cols = {}         # (meta, sp) -> [col_index, ...]
    for meta in meta_types:
        for sp, kos in METABOLISM_KO_GENES[meta].items():
            blk = [k for k in kos if k in d.columns and k not in used]
            if not blk:
                continue
            used.update(blk)
            blk.sort()          # sort KOs within a block by number
            start = len(cols_sorted)
            cols_sorted.extend(blk)
            block_cols[(meta, sp)] = list(range(start, len(cols_sorted)))
            sub_order_in_fig.append((meta, sp))
    sub = sub[cols_sorted]
    pa = (sub > 0).astype(int)
    present = set(sub_order_in_fig)

    # 4) MAG-specific / missing KO table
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

    # 5) Sub-pathway completeness comparison table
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

    # 6) Heatmap (color = solid major-category color, codes = vertical text inside blocks; legend = complete code table)
    n_g, n_k = pa.shape
    fig = plt.figure(figsize=(max(14, n_k*0.16+2), max(6, n_g*0.32+3.5)))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.3, 12], hspace=0.08)

    strip_y = n_g - 0.5
    strip_h = max(STRIP_H_MIN, n_g*0.05)

    # --- Top legend axis (complete code table: present = solid major-category color, absent = gray + (absent) label) ---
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
                        fontsize=6.5, frameon=True, framealpha=1.0,          # ← change: 0.95 → 1.0
                        edgecolor='#CCCCCC', handlelength=1.4, handleheight=1.0,
                        title="Sub-pathways", title_fontsize=7.5, borderpad=0.5,
                        ncol=ncol_leg)
    leg.get_frame().set_linewidth(0.5)

    # --- Main heatmap axis ---
    ax = fig.add_subplot(gs[1])
    im = ax.imshow(pa.values, cmap='Greys', aspect='auto',
                   vmin=0, vmax=1, interpolation='nearest')
    im.set_rasterized(True)                                                  # ← change: rasterize heatmap

    # Color strips: draw solid major-category rectangles block by block (one patch per block); thicker white border prevents AI thin-line artifacts
    for t, col_idxs in block_cols.items():
        lo, hi = col_idxs[0], col_idxs[-1]
        ax.add_patch(mpatches.Rectangle((lo-0.5, strip_y), hi-lo+1, strip_h,
                     facecolor=METATYPE_COLORS[t[0]],
                     edgecolor='white', linewidth=0.8))                     # ← change: 0.6 → 0.8

    # Vertical codes at block centers (white bold text; path_effects removed to avoid AI stroke path corruption)
    for t, col_idxs in block_cols.items():
        ax.text(sum(col_idxs)/len(col_idxs), strip_y + strip_h/2, SUB_CODE[t],
                rotation=90, ha='center', va='center',
                fontsize=5, color='white', fontweight='bold')               # ← change: no path_effects

    # Row-side classification color strip (gold = MAG / gray = outgroup / blue = reference genome)
    for r, g in enumerate(pa.index):
        ax.add_patch(mpatches.Rectangle((-1.2, r-0.4), 0.6, 0.8,
                     facecolor=ROW_COLORS[group.loc[g]], clip_on=False))

    # Dashed boundary lines between blocks (directly use block starts; alpha removed, light gray solid replaces semi-transparent dark gray)
    for t, col_idxs in block_cols.items():
        ax.axvline(col_idxs[0]-0.5, color='#BBBBBB', lw=0.8, ls='--')       # ← change: no alpha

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
    # SVG as primary output (best AI compatibility)
    plt.savefig(os.path.join(OUT_DIR, f"{genus}_KEGG_MAG_heatmap.svg"),
                bbox_inches='tight', dpi=300)
    # PDF as backup (if a PDF version is needed for submission)
    plt.savefig(os.path.join(OUT_DIR, f"{genus}_KEGG_MAG_heatmap.pdf"),
                bbox_inches='tight', dpi=300)
    plt.close()

    n_unique = sum(1 for r in recs if r["Feature"] == "MAG_unique")
    n_missing = sum(1 for r in recs if r["Feature"] == "MAG_missing")
    codes_shown = ", ".join(SUB_CODE[t] for t in sub_order_in_fig)
    absent = [SUB_CODE[t] for t in ALL_SUBS if t not in present]
    print(f"[OK] {genus}: {n_g} genomes x {n_k} KOs, "
          f"MAG={list(mag_rows)}, unique={n_unique}, missing={n_missing}")
    print(f"     Present sub-pathways: {codes_shown}")
    print(f"     Absent sub-pathways: {', '.join(absent) if absent else 'none'}")

print(f"\nAll done, output directory: {OUT_DIR}")
