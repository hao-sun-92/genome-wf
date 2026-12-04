#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
extract_rgi_results.py v3 —— Summarize RGI/CARD results for 5 genera
Run: python extract_rgi_results.py
Output directory: /mnt/e/Linux_wf/1.2026/ARG_paper_stats/
"""

import os
import pandas as pd

# ============================================================
# Configuration section (using the actual paths you provided)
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
    """Remove the '01_' numeric prefix to restore the original genome name"""
    s = str(name).strip()
    if "_" in s:
        head, rest = s.split("_", 1)
        if head.isdigit():
            return rest
    return s


def is_seagrass(name):
    return strip_prefix(name) in SEAGRASS_MAGS


# ============================================================
# Part 1: Read ARG_summary.csv of the 5 genera (genome × ARG count matrix)
# ============================================================
print("=" * 70)
print("Part 1: Reading ARG_summary.csv")
print("=" * 70)

matrices = {}
for genus, subdir in GENUS_DIRS.items():
    path = os.path.join(BASE, subdir, "05a_card_visualization", "ARG_summary.csv")
    if not os.path.exists(path):
        print(f"  ✖ Not found: {path}")
        continue
    df = pd.read_csv(path, index_col=0)
    df.index = [strip_prefix(i) for i in df.index]
    df = df[~df.index.duplicated(keep="first")]
    matrices[genus] = df
    print(f"  ✔ {genus:<15} {df.shape[0]} genomes × {df.shape[1]} ARGs, "
          f"total copies {int(df.values.sum())}")

if not matrices:
    print("\n⚠ None found. Please check the paths")
    raise SystemExit(1)

# Merge the overall matrix
all_mat = pd.concat(matrices.values(), axis=0).fillna(0)
all_mat = all_mat.groupby(level=0).max()
all_mat = all_mat[all_mat.sum(axis=0).sort_values(ascending=False).index]
all_mat["_grp"] = [0 if is_seagrass(i) else 1 for i in all_mat.index]
all_mat = all_mat.sort_values("_grp").drop(columns="_grp")
all_mat.index.name = "Genome"
all_mat.to_csv(os.path.join(OUTDIR, "ARG_combined_matrix.csv"))
print(f"\n  💾 Combined matrix: ARG_combined_matrix.csv "
      f"({all_mat.shape[0]} genomes × {all_mat.shape[1]} ARGs)")

# ============================================================
# Part 2: Per-genome ARG count statistics
# ============================================================
print()
print("=" * 70)
print("Part 2: Per-genome ARG copy numbers and types")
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
        print(f"    ★ {r['Genome']:<22} copies {r['ARG_Copy_Number']:>3}, "
              f"types {r['ARG_Types']:>2}  (seagrass MAG)")
    if len(ref):
        print(f"    Reference genomes: n={len(ref)}, median copies {ref['ARG_Copy_Number'].median():.0f}, "
              f"range {ref['ARG_Copy_Number'].min()}-{ref['ARG_Copy_Number'].max()}")

# ============================================================
# Part 3: ARG type comparison (seagrass MAGs vs reference genomes)
# ============================================================
print()
print("=" * 70)
print("Part 3: ARG type comparison")
print("=" * 70)

for genus, df in matrices.items():
    mag = df[df.index.map(is_seagrass)]
    ref = df[~df.index.map(is_seagrass)]
    if mag.empty:
        continue
    # ARGs carried by any seagrass MAG
    mag_args = set(mag.columns[mag.sum(axis=0) > 0])
    ref_args = set(ref.columns[ref.sum(axis=0) > 0]) if not ref.empty else set()
    print(f"\n  [{genus}]")
    print(f"    Seagrass MAGs carry {len(mag_args)} ARG types; "
          f"reference genomes carry {len(ref_args)} types; {len(mag_args & ref_args)} shared")
    # Details per MAG
    for genome in mag.index:
        carried = mag.columns[mag.loc[genome] > 0].tolist()
        counts = [int(mag.loc[genome, a]) for a in carried]
        order = sorted(range(len(carried)), key=lambda i: -counts[i])
        print(f"\n    ★ {genome} ({len(carried)} types):")
        for i in order:
            print(f"      - {carried[i]:<45} ×{counts[i]}")

print()
print("=" * 70)
print(f"🎉 Done! Results saved in: {OUTDIR}")
print("=" * 70)
print("""
⚠ Note: this run only used ARG_summary.csv (count matrix).
   Resistance mechanisms and drug classes require each genome's
   raw RGI output txt. If those files still exist (usually in some
   05_rgi-like directory, or named <genome>.txt), tell me their
   paths and I will add a script to parse mechanisms/drug classes.""")
