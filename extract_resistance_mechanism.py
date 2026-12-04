#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
extract_resistance_mechanism.py —— 汇总候选基因分析结果 (Scripts 1-2 的已有输出)
自动搜索: <MAG>_Functional_Candidates.csv / <MAG>_Detailed_Stats.csv / Group*.faa
运行: python extract_resistance_mechanism.py
输出目录: /mnt/e/Linux_wf/1.2026/ARG_paper_stats/resistance_mechanism/
"""

import os
import glob
import re
import pandas as pd
from collections import Counter

# ============================================================
# 配置区
# ============================================================
BASE = "/mnt/e/Linux_wf/1.2026"
OUTDIR = os.path.join(BASE, "ARG_paper_stats", "resistance_mechanism")
os.makedirs(OUTDIR, exist_ok=True)

GENUS_DIRS = {
    "Photobacterium": "0.Photobacterium/P_round2_results",
    "Sva-25":         "1.Sva-25/S_round2_results",
    "GCA-2746365":    "2.GCA-2746365/GCA_round2_results",
    "JABDPF01":       "3.JABDPF01/JAB_round2_results",
    "SZUA-186":       "4.SZUA-186/SZU_round2_results",
}

# 5 个代表性 MAG (每个候选新种一个) + 可选的已知种 MAG
REPRESENTATIVE_MAGS = ["SA4bin29", "CA1bin6", "NB1bin22", "NA4bin24", "NB3bin31"]
OPTIONAL_MAGS = ["SA2bin9"]   # 找得到就一起汇总
SPECIES_OF_MAG = {
    "SA4bin29": "P. zosterae sp. nov.",
    "SA2bin9":  "Photobacterium sp037389125",
    "CA1bin6":  "GCA-2746365 rhizosphaerae sp. nov.",
    "NB1bin22": "JABDPF01 rhizosphaerae sp. nov.",
    "NA4bin24": "Sva-25 rhizosphaerae sp. nov.",
    "NB3bin31": "SZUA-186 rhizosphaerae sp. nov.",
}

CATEGORY_LABELS = {
    "Norfloxacin_Resistance":       "Quinolone resistance",
    "SMX_Resistance_Degradation":   "Sulfonamide resistance/degradation",
    "SMX_Degradation_Candidate":    "SMX degradation candidate",
    "Rhizosphere_Adaptation":       "Rhizosphere adaptation",
    "Stress_MGE":                   "Stress response / mobile elements",
    "Other_Functional":             "Other",
}


def search_file(mag, suffix):
    """在总目录和 5 个属目录下搜索 <MAG><suffix>，返回找到的所有路径"""
    hits = []
    roots = [BASE] + [os.path.join(BASE, d) for d in GENUS_DIRS.values()]
    for root in roots:
        hits += glob.glob(os.path.join(root, "**", f"{mag}{suffix}"), recursive=True)
    return sorted(set(hits))


def load_stats(mag):
    """优先读 Detailed_Stats (含 Subcategory), 否则读 Functional_Candidates"""
    ds = search_file(mag, "_Detailed_Stats.csv")
    if ds:
        df = pd.read_csv(ds[0])
        if "Subcategory" in df.columns:
            return df, os.path.relpath(ds[0], BASE), True
    fc = search_file(mag, "_Functional_Candidates.csv")
    if fc:
        df = pd.read_csv(fc)
        df["Subcategory"] = "-"
        return df, os.path.relpath(fc[0], BASE), False
    return None, None, False


# ============================================================
# Part 1: 逐 MAG 加载与汇总
# ============================================================
print("=" * 70)
print("Part 1: 加载候选基因结果")
print("=" * 70)

all_dfs = {}
for mag in REPRESENTATIVE_MAGS + OPTIONAL_MAGS:
    df, src, has_sub = load_stats(mag)
    if df is None:
        print(f"  ✖ {mag}: 未找到结果 CSV (搜索过 *_Detailed_Stats.csv 和 *_Functional_Candidates.csv)")
        continue
    df["MAG"] = mag
    all_dfs[mag] = df
    n = len(df)
    cats = df["Category"].value_counts().to_dict()
    cat_str = "; ".join(f"{CATEGORY_LABELS.get(k, k)}={v}" for k, v in cats.items())
    print(f"\n  ★ {mag} ({SPECIES_OF_MAG.get(mag, '')}) — {n} 个候选基因 [{src}]")
    print(f"      {cat_str}")

if not all_dfs:
    print("\n✖ 一个结果文件都没找到。请告诉我 <MAG>_Functional_Candidates.csv 的实际路径。")
    raise SystemExit(1)

combined = pd.concat(all_dfs.values(), ignore_index=True)
combined.to_csv(os.path.join(OUTDIR, "All_MAGs_candidates_combined.csv"),
                index=False, encoding="utf-8-sig")

# ============================================================
# Part 2: MAG × Category × Subcategory 统计矩阵
# ============================================================
print()
print("=" * 70)
print("Part 2: 统计矩阵 (MAG × Category × Subcategory)")
print("=" * 70)

sub = combined.groupby(["MAG", "Category", "Subcategory"]).size().rename("Count").reset_index()
sub.to_csv(os.path.join(OUTDIR, "MAG_Category_Subcategory_counts.csv"), index=False)

for mag in [m for m in REPRESENTATIVE_MAGS + OPTIONAL_MAGS if m in all_dfs]:
    df = all_dfs[mag]
    print(f"\n  ★ {mag} ({SPECIES_OF_MAG.get(mag, '')})")
    for cat in ["Norfloxacin_Resistance", "SMX_Resistance_Degradation",
                "SMX_Degradation_Candidate", "Rhizosphere_Adaptation", "Stress_MGE"]:
        s = df[df["Category"] == cat]
        if s.empty:
            continue
        vc = s["Subcategory"].value_counts()
        items = ", ".join(f"{k}({v})" for k, v in vc.items())
        print(f"      {CATEGORY_LABELS.get(cat, cat):<38} {len(s):>3}  |  {items}")

# ============================================================
# Part 3: 关键基因明细 (论文写作素材)
# ============================================================
print()
print("=" * 70)
print("Part 3: 关键候选基因明细")
print("=" * 70)

def ko_set(df, kos):
    return df[df["KO"].isin(kos)]

QUINOLONE_TARGETS = ["K02469", "K02470", "K02621", "K02622"]   # gyrA/gyrB/parC/parE
SULFA_TARGETS = ["K00796", "K00287", "K18974"]                 # folP/folA/sul1

for mag in [m for m in REPRESENTATIVE_MAGS + OPTIONAL_MAGS if m in all_dfs]:
    df = all_dfs[mag]
    print(f"\n  ★ {mag} ({SPECIES_OF_MAG.get(mag, '')})")

    # --- 喹诺酮: 靶标酶 ---
    tg = ko_set(df, QUINOLONE_TARGETS)
    if not tg.empty:
        genes = ", ".join(f"{r['Preferred_name'] if r['Preferred_name'] != '-' else r['Gene_ID']}"
                          f"({r['KO']})" for _, r in tg.iterrows())
        print(f"      [QRDR靶标酶] {genes}")
    else:
        print("      [QRDR靶标酶] 无 (KO 未命中)")

    # --- 喹诺酮: 外排泵 ---
    eff = df[(df["Category"] == "Norfloxacin_Resistance") &
             (df["Subcategory"].isin(["Efflux_Pump", "-"])) &
             (df["Function"].str.lower().str.contains("efflux|tolc|acr|mex", na=False))]
    if not eff.empty:
        for _, r in eff.iterrows():
            pn = r["Preferred_name"] if r["Preferred_name"] != "-" else r["Gene_ID"]
            print(f"      [外排泵] {pn} ({r['KO']}) — {r['Function'][:70]}")

    # --- 喹诺酮: PMQR ---
    pmqr = df[df["Function"].str.lower().str.contains("qnr|qep|oqx|mfp|pentapeptide", na=False)]
    if not pmqr.empty:
        for _, r in pmqr.iterrows():
            print(f"      [PMQR] {r['Preferred_name']} ({r['KO']}) — {r['Function'][:70]}")
    if tg.empty and eff.empty and pmqr.empty:
        print("      [喹诺酮] 无相关候选基因")

    # --- 磺胺 ---
    sulfa = df[df["Category"].isin(["SMX_Resistance_Degradation", "SMX_Degradation_Candidate"])]
    if not sulfa.empty:
        for _, r in sulfa.iterrows():
            pn = r["Preferred_name"] if r["Preferred_name"] != "-" else r["Gene_ID"]
            print(f"      [磺胺] {pn} ({r['KO']}) — {r['Function'][:70]}")

    # --- 根际适应 (只列关键 PGP/定殖基因) ---
    rhiz = df[df["Category"] == "Rhizosphere_Adaptation"]
    if not rhiz.empty:
        key_kw = "acds|siderophore|ent|pvd|iaa|indole|chemotaxis|flagell|pilus|chitin|deaminase"
        key = rhiz[rhiz["Function"].str.lower().str.contains(key_kw, na=False)]
        n_other = len(rhiz) - len(key)
        print(f"      [根际适应] 共 {len(rhiz)} 个, 其中关键定殖/PGP基因 {len(key)} 个:")
        for _, r in key.head(12).iterrows():
            pn = r["Preferred_name"] if r["Preferred_name"] != "-" else r["Gene_ID"]
            print(f"         - {pn} ({r['KO']}) — {r['Function'][:65]}")
        if n_other > 0:
            print(f"         ... 其余 {n_other} 个 (糖类降解/生物膜等, 见 CSV)")

    # --- 胁迫响应与 MGE ---
    st = df[df["Category"] == "Stress_MGE"]
    if not st.empty:
        mge = st[st["Subcategory"] == "MGE_Transposase"]
        sos = st[st["Subcategory"] == "SOS_DNA_Repair"]
        ox = st[st["Subcategory"] == "Oxidative_Stress"]
        print(f"      [胁迫/MGE] 共 {len(st)} 个 | SOS修复 {len(sos)} | "
              f"氧化应激 {len(ox)} | 转座子/接合 {len(mge)}")

# ============================================================
# Part 4: Group*.faa 提取结果统计 (Script 3 输出)
# ============================================================
print()
print("=" * 70)
print("Part 4: Group*.faa 核心序列提取结果 (QRDR 候选等)")
print("=" * 70)

for mag in REPRESENTATIVE_MAGS + OPTIONAL_MAGS:
    for suffix in ["Group1_Target_Enzymes.faa", "Group2_Efflux_Pumps.faa", "Group3_Stress_Response.faa"]:
        hits = search_file(mag, "_" + suffix) + search_file(mag, suffix)
        hits = [h for h in hits if os.path.basename(h).startswith(mag)]
        if not hits:
            continue
        # 统计 faa 中的序列数与基因名
        genes = []
        with open(hits[0]) as f:
            for line in f:
                if line.startswith(">"):
                    m = re.search(r">\S+\s+\|?\s*KO=(\S+)", line)
                    name = line[1:].split("|")[0].strip()
                    genes.append((name, m.group(1) if m else "-"))
        print(f"\n  ★ {mag} — {os.path.basename(hits[0])}: {len(genes)} 条序列 "
              f"[{os.path.relpath(hits[0], BASE)}]")
        for name, ko in genes:
            print(f"      - {name:<20} {ko}")

print()
print("=" * 70)
print(f"🎉 完成！结果保存在: {OUTDIR}")
print("=" * 70)
