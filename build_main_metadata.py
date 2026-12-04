#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
build_main_metadata.py
======================
Build the main metadata table main_metadata.csv
Input: results/antismash/bgc_summary.csv + taxa_final.xlsx
Output: results/main_metadata.csv
"""

import pandas as pd
import re

# =====================================================================
# 0. Path configuration
# =====================================================================
BGC_CSV  = "results/antismash/bgc_summary.csv"
TAXA_XLS = "taxa_final.xlsx"
OUT_CSV  = "results/main_metadata.csv"

# =====================================================================
# 1. Outgroup list (9 taxa)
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
# 2. env_class classification rules (matched in order, first hit wins)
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
# 3. Load data
# =====================================================================
bgc  = pd.read_csv(BGC_CSV)
taxa = pd.read_excel(TAXA_XLS)

# Clean column names (guard against headers with spaces/BOM)
taxa.columns = [c.strip() for c in taxa.columns]

# =====================================================================
# 4. Clean the taxa table
# =====================================================================
# 4a. Clean genus names: "g__Sva-25" / "g__Sva-25;s__" / "Photobacterium;s__" -> "Sva-25"
taxa["genus"] = (taxa["Genus_Matched"].fillna("")
                 .astype(str)
                 .str.replace("g__", "", regex=False)
                 .str.replace(";s__", "", regex=False)
                 .str.strip())

# 4b. Intercept Excel auto-fill accidents: Sva-26/27/28 should be Sva-25
bad = taxa["genus"].isin(["Sva-26", "Sva-27", "Sva-28"])
if bad.any():
    print(f"[Fix] Auto-corrected genus names in {bad.sum()} rows: Sva-26/27/28 -> Sva-25")
    taxa.loc[bad, "genus"] = "Sva-25"

# 4c. Trim trailing whitespace in the isolation source column
taxa["Isolation_Source"] = taxa["Isolation_Source"].astype(str).str.strip()

# 4d. env_class
taxa["env_class"] = taxa["Isolation_Source"].apply(classify_env)

# 4e. genome_bgc format check (defensive: against BOM/whitespace/case)
taxa["genome_bgc"] = taxa["genome_bgc"].astype(str).str.strip()

# =====================================================================
# 5. Add a group column to bgc_summary
# =====================================================================
def get_group(g):
    if g in OUTGROUPS:
        return "outgroup"
    if re.search(r"bin\d+$", g):        # Seagrass MAGs: CA1bin40, SA2bin9 ...
        return "seagrass_MAG"
    return "ref"                         # Reference isolates + reference MAGs

bgc["group"] = bgc["genome"].apply(get_group)

# =====================================================================
# 6. Merge -> main metadata table
# =====================================================================
keep_cols = ["genome_bgc", "genus", "Species_Name", "Strain_ID",
             "Isolation_Source", "env_class", "role"]
meta = bgc.merge(taxa[keep_cols],
                 left_on="genome", right_on="genome_bgc",
                 how="left", validate="1:1").drop(columns="genome_bgc")

# =====================================================================
# 7. QA checks
# =====================================================================
print("\n" + "=" * 60)
print("[QA 1] Genomes in bgc_summary without matching metadata (must be empty):")
missing = meta.loc[meta["env_class"].isna(), "genome"].tolist()
print(missing if missing else "  ✓ No missing values")

print("\n[QA 2] genome_bgc duplicates (must be 0):",
      taxa["genome_bgc"].duplicated().sum())

print("\n[QA 3] Consistency between role and group (must be empty):")
incons = meta[(meta["role"] == "outgroup") & (meta["group"] != "outgroup")]
print(incons[["genome", "role", "group"]].to_string(index=False)
      if len(incons) else "  ✓ Consistent")

print("\n[QA 4] group × env_class distribution:")
print(meta.groupby(["group", "env_class"]).size().to_string())

print("\n[QA 5] Genus distribution (Sva-25 should have 9 rows):")
print(meta["genus"].value_counts().to_string())

print("\n[QA 6] env_class × raw source (manually verify classification, focus on edge cases):")
print(taxa.groupby(["env_class", "Isolation_Source"]).size().to_string())

# =====================================================================
# 8. Save
# =====================================================================
meta.to_csv(OUT_CSV, index=False)
print(f"\n[Done] Main metadata table saved: {OUT_CSV}  ({len(meta)} rows)")
