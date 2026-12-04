#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
build_main_metadata.py
======================
构建主元数据表 main_metadata.csv
输入: results/antismash/bgc_summary.csv + taxa_final.xlsx
输出: results/main_metadata.csv
"""

import pandas as pd
import re

# =====================================================================
# 0. 路径配置
# =====================================================================
BGC_CSV  = "results/antismash/bgc_summary.csv"
TAXA_XLS = "taxa_final.xlsx"
OUT_CSV  = "results/main_metadata.csv"

# =====================================================================
# 1. 外群名单 (9 个)
# =====================================================================
OUTGROUPS = {
    "A_vino",    # Allochromatium vinosum DSM 180
    "E_sedi",    # Elongatibacter sediminis CH-27
    "M_purp",    # Marichromatium purpuratum 984
    "S_onei",    # Shewanella oneidensis MR-1
    "V_chol",    # Vibrio cholerae ATCC 14035
    "P_aeru",    # Pseudomonas aeruginosa NCTC 10332
    "CAM_9415",  # CAMYJZ01 sp947259415 (coastal sediment MAG)
    "CBD_8175",  # CBDULX01 sp965368175 (marine sediment MAG)
    "S_sele",    # Sedimenticola selenatireducens DSM 17993
}

# =====================================================================
# 2. env_class 分类规则 (按顺序匹配, 先命中先归类)
# =====================================================================
RULES = [
    ("plant-associated", ["rhizosphere", "salt marsh", "spart", "mangrove",
                          "wetland", "seagrass"]),
    ("host-associated",  ["fish", "gut", "spleen", "ceca", "ulcer", "skin",
                          "crab", "hemolymph", "haemolymph", "coral", "mucus",
                          "halichondria", "mussel", "light organ", "poultry",
                          "meat", "diseased", "seabream", "croaker",
                          "hepatopancreas", "pachyseri", "tissue"]),   # +3
    ("extreme",          ["hydrothermal", "vent", "cold seep", "methane seep",
                          "black smoker", "brine pool", "subsurface",
                          "subseafloor", "aquifer", "sulfide"]),       # +2
    ("sediment",         ["sediment", "sand", "mudflat", "mud", "soil",
                          "aquaculture"]),                              # +1
    ("seawater",         ["seawater", "lake water", "brine"]),
]

def classify_env(src):
    s = str(src).lower()
    for cat, kws in RULES:
        if any(kw in s for kw in kws):
            return cat
    return "other"

# =====================================================================
# 3. 读取数据
# =====================================================================
bgc  = pd.read_csv(BGC_CSV)
taxa = pd.read_excel(TAXA_XLS)

# 列名清洗 (防止表头带空格/BOM)
taxa.columns = [c.strip() for c in taxa.columns]

# =====================================================================
# 4. taxa 表清洗
# =====================================================================
# 4a. 清洗属名: "g__Sva-25" / "g__Sva-25;s__" / "Photobacterium;s__" -> "Sva-25"
taxa["genus"] = (taxa["Genus_Matched"].fillna("")
                 .astype(str)
                 .str.replace("g__", "", regex=False)
                 .str.replace(";s__", "", regex=False)
                 .str.strip())

# 4b. 拦截 Excel 自动填充事故: Sva-26/27/28 应为 Sva-25
bad = taxa["genus"].isin(["Sva-26", "Sva-27", "Sva-28"])
if bad.any():
    print(f"[修正] 将 {bad.sum()} 行的属名自动修正: Sva-26/27/28 -> Sva-25")
    taxa.loc[bad, "genus"] = "Sva-25"

# 4c. 清洗来源列尾空格
taxa["Isolation_Source"] = taxa["Isolation_Source"].astype(str).str.strip()

# 4d. env_class
taxa["env_class"] = taxa["Isolation_Source"].apply(classify_env)

# 4e. genome_bgc 格式校验 (防御: 防 BOM/空格/大小写)
taxa["genome_bgc"] = taxa["genome_bgc"].astype(str).str.strip()

# =====================================================================
# 5. bgc_summary 加 group 列
# =====================================================================
def get_group(g):
    if g in OUTGROUPS:
        return "outgroup"
    if re.search(r"bin\d+$", g):        # 海草 MAG: CA1bin40, SA2bin9 ...
        return "seagrass_MAG"
    return "ref"                         # 参考 isolate + 参考 MAG

bgc["group"] = bgc["genome"].apply(get_group)

# =====================================================================
# 6. 合并 -> 主元数据表
# =====================================================================
keep_cols = ["genome_bgc", "genus", "Species_Name", "Strain_ID",
             "Isolation_Source", "env_class", "role"]
meta = bgc.merge(taxa[keep_cols],
                 left_on="genome", right_on="genome_bgc",
                 how="left", validate="1:1").drop(columns="genome_bgc")

# =====================================================================
# 7. 验收
# =====================================================================
print("\n" + "=" * 60)
print("[QA 1] bgc_summary 中未匹配到元数据的基因组 (必须为空):")
missing = meta.loc[meta["env_class"].isna(), "genome"].tolist()
print(missing if missing else "  ✓ 无缺失")

print("\n[QA 2] genome_bgc 重复 (必须为 0):",
      taxa["genome_bgc"].duplicated().sum())

print("\n[QA 3] role 与 group 的一致性 (必须为空):")
incons = meta[(meta["role"] == "outgroup") & (meta["group"] != "outgroup")]
print(incons[["genome", "role", "group"]].to_string(index=False)
      if len(incons) else "  ✓ 一致")

print("\n[QA 4] group × env_class 分布:")
print(meta.groupby(["group", "env_class"]).size().to_string())

print("\n[QA 5] 属分布 (Sva-25 应为 9 行):")
print(meta["genus"].value_counts().to_string())

print("\n[QA 6] env_class × 原始来源 (人工核对归类, 边界案例重点看):")
print(taxa.groupby(["env_class", "Isolation_Source"]).size().to_string())

# =====================================================================
# 8. 保存
# =====================================================================
meta.to_csv(OUT_CSV, index=False)
print(f"\n[完成] 主元数据表已保存: {OUT_CSV}  ({len(meta)} 行)")
