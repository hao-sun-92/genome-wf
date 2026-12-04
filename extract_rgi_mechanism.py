#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
extract_rgi_mechanism.py —— 解析 RGI 原始 txt: 耐药机制 + 药物类别
路径: <属结果目录>/05_rgi/<基因组>/<基因组>.txt
运行: python extract_rgi_mechanism.py
输出目录: /mnt/e/Linux_wf/1.2026/ARG_paper_stats/
"""

import os
import glob
import pandas as pd

# ============================================================
# 配置区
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

SEAGRASS_MAGS = ["SA4bin29", "SA2bin9", "CA1bin6",
                 "NA4bin24", "NB1bin22", "NB3bin31"]

# 已知的校准/外群物种 (ARG 高拷贝的可疑来源，报告并单独标记)
KNOWN_CALIBRATION_TAXA = [
    "Pseudomonas aeruginosa", "Shewanella oneidensis", "Vibrio cholerae",
    "Allochromatium vinosum", "Marichromatium purpuratum", "Gloeobacter",
]


def strip_prefix(name):
    s = str(name).strip()
    if "_" in s:
        head, rest = s.split("_", 1)
        if head.isdigit():
            return rest
    return s


def is_seagrass(name):
    return strip_prefix(name) in SEAGRASS_MAGS


# ============================================================
# Part 1: 解析所有 RGI 原始 txt
# ============================================================
print("=" * 70)
print("Part 1: 解析 RGI 原始 txt (Perfect/Strict)")
print("=" * 70)

records = []
for genus, subdir in GENUS_DIRS.items():
    rgi_root = os.path.join(BASE, subdir, "05_rgi")
    txts = sorted(glob.glob(os.path.join(rgi_root, "*", "*.txt")))
    # 排除非 RGI 输出文件
    txts = [t for t in txts
            if os.path.basename(os.path.dirname(t)) != os.path.basename(t).replace(".txt", "")
            or True]  # 目录名与文件名同构, 全部保留, 靠内容验证
    print(f"\n  --- {genus}: {len(txts)} 个 txt")
    n_ok = 0
    for txt in txts:
        genome = strip_prefix(os.path.basename(os.path.dirname(txt)))
        try:
            df = pd.read_csv(txt, sep="\t", dtype=str, na_values=["", "n/a"])
        except Exception:
            continue
        if "Best_Hit_ARO" not in df.columns:
            continue  # 不是 RGI 输出, 跳过
        n_ok += 1
        if "Cut_Off" in df.columns:
            df = df[df["Cut_Off"].isin(["Perfect", "Strict"])]
        if df.empty:
            print(f"    ⊘ {genome}: 0 条 (无 Perfect/Strict 命中)")
            continue
        tag = "★" if is_seagrass(genome) else " "
        print(f"   {tag} {genome}: {len(df)} 条")
        for _, row in df.iterrows():
            records.append({
                "Genus": genus,
                "Genome": genome,
                "Is_Seagrass_MAG": is_seagrass(genome),
                "ARG": row.get("Best_Hit_ARO", ""),
                "Mechanism": row.get("Resistance Mechanism", ""),
                "Drug_Class": row.get("Drug Class", ""),
                "AMR_Gene_Family": row.get("AMR Gene Family", ""),
                "Cut_Off": row.get("Cut_Off", ""),
            })
    if n_ok == 0:
        print("    ⚠ 未找到有效的 RGI 输出文件！")

if not records:
    print("\n✖ 没有解析到任何记录，请确认路径: <属目录>/05_rgi/<基因组>/<基因组>.txt")
    raise SystemExit(1)

long_df = pd.DataFrame(records)
long_df.to_csv(os.path.join(OUTDIR, "ARG_detail_long.csv"), index=False)
print(f"\n  💾 详细长表: ARG_detail_long.csv ({len(long_df)} 条)")

# ============================================================
# Part 2: 识别高 ARG 拷贝的校准/外群物种
# ============================================================
print()
print("=" * 70)
print("Part 2: 校准/外群物种检查 (ARG 拷贝数 Top 10)")
print("=" * 70)

counts = long_df.groupby("Genome").size().sort_values(ascending=False)
print(counts.head(10).to_string())
suspects = [g for g in counts.index
            if any(t.lower() in str(g).lower() for t in KNOWN_CALIBRATION_TAXA)]
if suspects:
    print(f"\n  ⚠ 以下可能是定年校准/外群物种, 建议论文比较时排除或单独说明:")
    for g in suspects:
        print(f"      {g}: {counts[g]} 条")

# ============================================================
# Part 3: Seagrass MAG 机制与药物类别
# ============================================================
print()
print("=" * 70)
print("Part 3: Seagrass MAG 耐药机制与药物类别")
print("=" * 70)

mag_long = long_df[long_df["Is_Seagrass_MAG"]]
if mag_long.empty:
    print("  ⚠ 未找到 seagrass MAG 记录")
else:
    print("\n【3.1 机制 × 基因组 矩阵】")
    mech = mag_long.groupby(["Genome", "Mechanism"]).size().unstack(fill_value=0)
    print(mech.to_string())
    mech.to_csv(os.path.join(OUTDIR, "ARG_seagrass_mechanism_matrix.csv"))

    print("\n【3.2 药物类别 × 基因组 矩阵】")
    drug = mag_long.groupby(["Genome", "Drug_Class"]).size().unstack(fill_value=0)
    print(drug.to_string())
    drug.to_csv(os.path.join(OUTDIR, "ARG_seagrass_drugclass_matrix.csv"))

    print("\n【3.3 明细 (含 AMR Gene Family)】")
    for genome in sorted(mag_long["Genome"].unique()):
        sub = mag_long[mag_long["Genome"] == genome]
        print(f"\n  ★ {genome} ({len(sub)} 条):")
        for _, r in sub.iterrows():
            print(f"    - {str(r['ARG']):<40} | 机制: {r['Mechanism']} | "
                  f"药物: {r['Drug_Class']} | 家族: {r['AMR_Gene_Family']}")

# ============================================================
# Part 4: 机制全局对比 (排除校准物种后)
# ============================================================
print()
print("=" * 70)
print("Part 4: 机制全局对比 (6 seagrass MAG vs 参考基因组)")
print("=" * 70)

if suspects:
    excl = long_df[~long_df["Genome"].isin(suspects)]
    print(f"  (已排除 {len(suspects)} 个校准/外群物种)")
else:
    excl = long_df

comp = excl.groupby(["Is_Seagrass_MAG", "Mechanism"]).size().unstack(fill_value=0)
comp.index = ["Reference", "Seagrass_MAG"][:len(comp)]
print(comp.to_string())
comp.to_csv(os.path.join(OUTDIR, "ARG_mechanism_comparison.csv"))

print("\n" + "=" * 70)
print(f"🎉 完成！结果保存在: {OUTDIR}")
print("=" * 70)
