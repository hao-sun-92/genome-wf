#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
extract_rgi_results.py v3 —— 汇总 5 个属的 RGI/CARD 结果
运行: python extract_rgi_results.py
输出目录: /mnt/e/Linux_wf/1.2026/ARG_paper_stats/
"""

import os
import pandas as pd

# ============================================================
# 配置区（按你提供的实际路径）
# ============================================================
BASE = "/mnt/e/Linux_wf/1.2026"
OUTDIR = os.path.join(BASE, "ARG_paper_stats")
os.makedirs(OUTDIR, exist_ok=True)

GENUS_DIRS = {
    "Photobacterium": "0.Photobacterium/P_round2_results",
    "Sva-25":         "1.Sva-25/S_round2_results",
    "GCA-2746365":    "2.GCA-2746365/GCA_round2_results",
    "JABDPF01":       "3.JABDPF01/JAB_round2_results",
    "SZUA-186":       "4.SZUA-186/SZU_round2_results",
}

SEAGRASS_MAGS = [
    "SA4bin29",   # Photobacterium zosterae sp. nov.
    "SA2bin9",    # Photobacterium sp037389125
    "CA1bin6",    # GCA-2746365 rhizosphaerae sp. nov.
    "NA4bin24",   # Sva-25 rhizosphaerae sp. nov.
    "NB1bin22",   # JABDPF01 rhizosphaerae sp. nov.
    "NB3bin31",   # SZUA-186 rhizosphaerae sp. nov.
]


def strip_prefix(name):
    """去掉 '01_' 数字前缀，还原原始基因组名"""
    s = str(name).strip()
    if "_" in s:
        head, rest = s.split("_", 1)
        if head.isdigit():
            return rest
    return s


def is_seagrass(name):
    return strip_prefix(name) in SEAGRASS_MAGS


# ============================================================
# Part 1: 读取 5 个属的 ARG_summary.csv (基因组 × ARG 计数矩阵)
# ============================================================
print("=" * 70)
print("Part 1: 读取 ARG_summary.csv")
print("=" * 70)

matrices = {}
for genus, subdir in GENUS_DIRS.items():
    path = os.path.join(BASE, subdir, "05a_card_visualization", "ARG_summary.csv")
    if not os.path.exists(path):
        print(f"  ✖ 未找到: {path}")
        continue
    df = pd.read_csv(path, index_col=0)
    df.index = [strip_prefix(i) for i in df.index]
    df = df[~df.index.duplicated(keep="first")]
    matrices[genus] = df
    print(f"  ✔ {genus:<15} {df.shape[0]} 基因组 × {df.shape[1]} 种ARG, "
          f"总拷贝 {int(df.values.sum())}")

if not matrices:
    print("\n⚠ 一个都没找到，请检查路径")
    raise SystemExit(1)

# 合并总矩阵
all_mat = pd.concat(matrices.values(), axis=0).fillna(0)
all_mat = all_mat.groupby(level=0).max()
all_mat = all_mat[all_mat.sum(axis=0).sort_values(ascending=False).index]
all_mat["_grp"] = [0 if is_seagrass(i) else 1 for i in all_mat.index]
all_mat = all_mat.sort_values("_grp").drop(columns="_grp")
all_mat.index.name = "Genome"
all_mat.to_csv(os.path.join(OUTDIR, "ARG_combined_matrix.csv"))
print(f"\n  💾 总矩阵: ARG_combined_matrix.csv "
      f"({all_mat.shape[0]} 基因组 × {all_mat.shape[1]} ARG)")

# ============================================================
# Part 2: 每基因组 ARG 计数统计
# ============================================================
print()
print("=" * 70)
print("Part 2: 每基因组 ARG 拷贝数与种类")
print("=" * 70)

summary_rows = []
for genus, df in matrices.items():
    for genome, row in df.iterrows():
        summary_rows.append({
            "Genus": genus,
            "Genome": genome,
            "Group": "Seagrass_MAG" if is_seagrass(genome) else "Reference",
            "ARG_Copy_Number": int(row.sum()),
            "ARG_Types": int((row > 0).sum()),
        })
sum_df = pd.DataFrame(summary_rows).sort_values(
    ["Genus", "Group", "ARG_Copy_Number"], ascending=[True, True, False])
sum_df.to_csv(os.path.join(OUTDIR, "ARG_per_genome_summary.csv"), index=False)

for genus in GENUS_DIRS:
    sub = sum_df[sum_df["Genus"] == genus]
    if sub.empty:
        continue
    mag = sub[sub["Group"] == "Seagrass_MAG"]
    ref = sub[sub["Group"] == "Reference"]
    print(f"\n  [{genus}]")
    for _, r in mag.iterrows():
        print(f"    ★ {r['Genome']:<22} 拷贝 {r['ARG_Copy_Number']:>3}, "
              f"类型 {r['ARG_Types']:>2}  (seagrass MAG)")
    if len(ref):
        print(f"    参考基因组: n={len(ref)}, 拷贝中位数 {ref['ARG_Copy_Number'].median():.0f}, "
              f"范围 {ref['ARG_Copy_Number'].min()}-{ref['ARG_Copy_Number'].max()}")

# ============================================================
# Part 3: ARG 种类比较 (seagrass MAG vs 参考基因组)
# ============================================================
print()
print("=" * 70)
print("Part 3: ARG 种类比较")
print("=" * 70)

for genus, df in matrices.items():
    mag = df[df.index.map(is_seagrass)]
    ref = df[~df.index.map(is_seagrass)]
    if mag.empty:
        continue
    # 任意 seagrass MAG 携带的 ARG
    mag_args = set(mag.columns[mag.sum(axis=0) > 0])
    ref_args = set(ref.columns[ref.sum(axis=0) > 0]) if not ref.empty else set()
    print(f"\n  [{genus}]")
    print(f"    Seagrass MAG 携带 {len(mag_args)} 种 ARG; "
          f"参考基因组携带 {len(ref_args)} 种; 共有 {len(mag_args & ref_args)} 种")
    # 各 MAG 携带明细
    for genome in mag.index:
        carried = mag.columns[mag.loc[genome] > 0].tolist()
        counts = [int(mag.loc[genome, a]) for a in carried]
        order = sorted(range(len(carried)), key=lambda i: -counts[i])
        print(f"\n    ★ {genome} ({len(carried)} 种):")
        for i in order:
            print(f"      - {carried[i]:<45} ×{counts[i]}")

print()
print("=" * 70)
print(f"🎉 完成！结果保存在: {OUTDIR}")
print("=" * 70)
print("""
⚠ 注意: 本次只用了 ARG_summary.csv (计数矩阵)。
   耐药机制 (Mechanism) 和药物类别 (Drug_Class) 需要每个基因组的
   RGI 原始输出 txt。如果这些文件还在 (通常在某个 05_rgi 类似目录
   或以 <基因组名>.txt 命名)，告诉我它们的路径，我再补一个脚本
   解析机制/药物类别。""")
