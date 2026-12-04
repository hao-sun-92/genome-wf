#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
extract_rgi_mechanism.py —— Parse RGI raw txt files: resistance mechanisms + drug classes
Path: <genus result dir>/05_rgi/<genome>/<genome>.txt
Run: python extract_rgi_mechanism.py
Output directory: /mnt/e/Linux_wf/1.2026/ARG_paper_stats/
"""

import os
import glob
import pandas as pd

# ============================================================
# Configuration section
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

# Known calibration/outgroup species (suspected sources of high ARG copy numbers; report and flag separately)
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
# Part 1: Parse all RGI raw txt files
# ============================================================
print("=" * 70)
print("Part 1: Parsing RGI raw txt files (Perfect/Strict)")
print("=" * 70)

records = []
for genus, subdir in GENUS_DIRS.items():
    rgi_root = os.path.join(BASE, subdir, "05_rgi")
    txts = sorted(glob.glob(os.path.join(rgi_root, "*", "*.txt")))
    # Exclude non-RGI output files
    txts = [t for t in txts
            if os.path.basename(os.path.dirname(t)) != os.path.basename(t).replace(".txt", "")
            or True]  # Directory and file names are isomorphic; keep all and verify by content
    print(f"\n  --- {genus}: {len(txts)} txt files")
    n_ok = 0
    for txt in txts:
        genome = strip_prefix(os.path.basename(os.path.dirname(txt)))
        try:
            df = pd.read_csv(txt, sep="\t", dtype=str, na_values=["", "n/a"])
        except Exception:
            continue
        if "Best_Hit_ARO" not in df.columns:
            continue  # Not RGI output, skip
        n_ok += 1
        if "Cut_Off" in df.columns:
            df = df[df["Cut_Off"].isin(["Perfect", "Strict"])]
        if df.empty:
            print(f"    ⊘ {genome}: 0 records (no Perfect/Strict hits)")
            continue
        tag = "★" if is_seagrass(genome) else " "
        print(f"   {tag} {genome}: {len(df)} records")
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
        print("    ⚠ No valid RGI output files found!")

if not records:
    print("\n✖ No records parsed. Please confirm the path: <genus dir>/05_rgi/<genome>/<genome>.txt")
    raise SystemExit(1)

long_df = pd.DataFrame(records)
long_df.to_csv(os.path.join(OUTDIR, "ARG_detail_long.csv"), index=False)
print(f"\n  💾 Detailed long table: ARG_detail_long.csv ({len(long_df)} records)")

# ============================================================
# Part 2: Identify calibration/outgroup species with high ARG copy numbers
# ============================================================
print()
print("=" * 70)
print("Part 2: Calibration/outgroup species check (Top 10 by ARG copy count)")
print("=" * 70)

counts = long_df.groupby("Genome").size().sort_values(ascending=False)
print(counts.head(10).to_string())
suspects = [g for g in counts.index
            if any(t.lower() in str(g).lower() for t in KNOWN_CALIBRATION_TAXA)]
if suspects:
    print(f"\n  ⚠ The following may be dating-calibration/outgroup species; consider excluding them from paper comparisons or noting them separately:")
    for g in suspects:
        print(f"      {g}: {counts[g]} records")

# ============================================================
# Part 3: Seagrass MAG mechanisms and drug classes
# ============================================================
print()
print("=" * 70)
print("Part 3: Seagrass MAG resistance mechanisms and drug classes")
print("=" * 70)

mag_long = long_df[long_df["Is_Seagrass_MAG"]]
if mag_long.empty:
    print("  ⚠ No seagrass MAG records found")
else:
    print("\n[3.1 Mechanism × Genome matrix]")
    mech = mag_long.groupby(["Genome", "Mechanism"]).size().unstack(fill_value=0)
    print(mech.to_string())
    mech.to_csv(os.path.join(OUTDIR, "ARG_seagrass_mechanism_matrix.csv"))

    print("\n[3.2 Drug class × Genome matrix]")
    drug = mag_long.groupby(["Genome", "Drug_Class"]).size().unstack(fill_value=0)
    print(drug.to_string())
    drug.to_csv(os.path.join(OUTDIR, "ARG_seagrass_drugclass_matrix.csv"))

    print("\n[3.3 Details (including AMR Gene Family)]")
    for genome in sorted(mag_long["Genome"].unique()):
        sub = mag_long[mag_long["Genome"] == genome]
        print(f"\n  ★ {genome} ({len(sub)} records):")
        for _, r in sub.iterrows():
            print(f"    - {str(r['ARG']):<40} | mechanism: {r['Mechanism']} | "
                  f"drug: {r['Drug_Class']} | family: {r['AMR_Gene_Family']}")

# ============================================================
# Part 4: Global mechanism comparison (after excluding calibration species)
# ============================================================
print()
print("=" * 70)
print("Part 4: Global mechanism comparison (6 seagrass MAGs vs reference genomes)")
print("=" * 70)

if suspects:
    excl = long_df[~long_df["Genome"].isin(suspects)]
    print(f"  (excluded {len(suspects)} calibration/outgroup species)")
else:
    excl = long_df

comp = excl.groupby(["Is_Seagrass_MAG", "Mechanism"]).size().unstack(fill_value=0)
comp.index = ["Reference", "Seagrass_MAG"][:len(comp)]
print(comp.to_string())
comp.to_csv(os.path.join(OUTDIR, "ARG_mechanism_comparison.csv"))

print("\n" + "=" * 70)
print(f"🎉 Done! Results saved in: {OUTDIR}")
print("=" * 70)
