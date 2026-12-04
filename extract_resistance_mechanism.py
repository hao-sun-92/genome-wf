#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
extract_resistance_mechanism.py —— Summarize candidate-gene analysis results (existing outputs of Scripts 1-2)
Auto-searches for: <MAG>_Functional_Candidates.csv / <MAG>_Detailed_Stats.csv / Group*.faa
Run: python extract_resistance_mechanism.py
Output directory: /mnt/e/Linux_wf/1.2026/ARG_paper_stats/resistance_mechanism/
"""

import os
import glob
import re
import pandas as pd
from collections import Counter

# ============================================================
# Configuration section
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

# 5 representative MAGs (one per candidate novel species) + optional known-species MAGs
REPRESENTATIVE_MAGS = ["SA4bin29", "CA1bin6", "NB1bin22", "NA4bin24", "NB3bin31"]
OPTIONAL_MAGS = ["SA2bin9"]   # Included in the summary if found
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
    """Search for <MAG><suffix> under the base directory and the 5 genus directories; return all paths found"""
    hits = []
    roots = [BASE] + [os.path.join(BASE, d) for d in GENUS_DIRS.values()]
    for root in roots:
        hits += glob.glob(os.path.join(root, "**", f"{mag}{suffix}"), recursive=True)
    return sorted(set(hits))


def load_stats(mag):
    """Prefer Detailed_Stats (contains Subcategory); otherwise read Functional_Candidates"""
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
# Part 1: Load and summarize per MAG
# ============================================================
print("=" * 70)
print("Part 1: Loading candidate-gene results")
print("=" * 70)

all_dfs = {}
for mag in REPRESENTATIVE_MAGS + OPTIONAL_MAGS:
    df, src, has_sub = load_stats(mag)
    if df is None:
        print(f"  ✖ {mag}: no result CSV found (searched *_Detailed_Stats.csv and *_Functional_Candidates.csv)")
        continue
    df["MAG"] = mag
    all_dfs[mag] = df
    n = len(df)
    cats = df["Category"].value_counts().to_dict()
    cat_str = "; ".join(f"{CATEGORY_LABELS.get(k, k)}={v}" for k, v in cats.items())
    print(f"\n  ★ {mag} ({SPECIES_OF_MAG.get(mag, '')}) — {n} candidate genes [{src}]")
    print(f"      {cat_str}")

if not all_dfs:
    print("\n✖ No result files found at all. Please tell me the actual paths of <MAG>_Functional_Candidates.csv.")
    raise SystemExit(1)

combined = pd.concat(all_dfs.values(), ignore_index=True)
combined.to_csv(os.path.join(OUTDIR, "All_MAGs_candidates_combined.csv"),
                index=False, encoding="utf-8-sig")

# ============================================================
# Part 2: MAG × Category × Subcategory count matrix
# ============================================================
print()
print("=" * 70)
print("Part 2: Count matrix (MAG × Category × Subcategory)")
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
# Part 3: Key gene details (material for paper writing)
# ============================================================
print()
print("=" * 70)
print("Part 3: Key candidate gene details")
print("=" * 70)

def ko_set(df, kos):
    return df[df["KO"].isin(kos)]

QUINOLONE_TARGETS = ["K02469", "K02470", "K02621", "K02622"]   # gyrA/gyrB/parC/parE
SULFA_TARGETS = ["K00796", "K00287", "K18974"]                 # folP/folA/sul1

for mag in [m for m in REPRESENTATIVE_MAGS + OPTIONAL_MAGS if m in all_dfs]:
    df = all_dfs[mag]
    print(f"\n  ★ {mag} ({SPECIES_OF_MAG.get(mag, '')})")

    # --- Quinolone: target enzymes ---
    tg = ko_set(df, QUINOLONE_TARGETS)
    if not tg.empty:
        genes = ", ".join(f"{r['Preferred_name'] if r['Preferred_name'] != '-' else r['Gene_ID']}"
                          f"({r['KO']})" for _, r in tg.iterrows())
        print(f"      [QRDR target enzymes] {genes}")
    else:
        print("      [QRDR target enzymes] none (no KO hits)")

    # --- Quinolone: efflux pumps ---
    eff = df[(df["Category"] == "Norfloxacin_Resistance") &
             (df["Subcategory"].isin(["Efflux_Pump", "-"])) &
             (df["Function"].str.lower().str.contains("efflux|tolc|acr|mex", na=False))]
    if not eff.empty:
        for _, r in eff.iterrows():
            pn = r["Preferred_name"] if r["Preferred_name"] != "-" else r["Gene_ID"]
            print(f"      [Efflux pump] {pn} ({r['KO']}) — {r['Function'][:70]}")

    # --- Quinolone: PMQR ---
    pmqr = df[df["Function"].str.lower().str.contains("qnr|qep|oqx|mfp|pentapeptide", na=False)]
    if not pmqr.empty:
        for _, r in pmqr.iterrows():
            print(f"      [PMQR] {r['Preferred_name']} ({r['KO']}) — {r['Function'][:70]}")
    if tg.empty and eff.empty and pmqr.empty:
        print("      [Quinolone] no relevant candidate genes")

    # --- Sulfonamides ---
    sulfa = df[df["Category"].isin(["SMX_Resistance_Degradation", "SMX_Degradation_Candidate"])]
    if not sulfa.empty:
        for _, r in sulfa.iterrows():
            pn = r["Preferred_name"] if r["Preferred_name"] != "-" else r["Gene_ID"]
            print(f"      [Sulfonamide] {pn} ({r['KO']}) — {r['Function'][:70]}")

    # --- Rhizosphere adaptation (only key PGP/colonization genes listed) ---
    rhiz = df[df["Category"] == "Rhizosphere_Adaptation"]
    if not rhiz.empty:
        key_kw = "acds|siderophore|ent|pvd|iaa|indole|chemotaxis|flagell|pilus|chitin|deaminase"
        key = rhiz[rhiz["Function"].str.lower().str.contains(key_kw, na=False)]
        n_other = len(rhiz) - len(key)
        print(f"      [Rhizosphere adaptation] {len(rhiz)} in total, of which {len(key)} key colonization/PGP genes:")
        for _, r in key.head(12).iterrows():
            pn = r["Preferred_name"] if r["Preferred_name"] != "-" else r["Gene_ID"]
            print(f"         - {pn} ({r['KO']}) — {r['Function'][:65]}")
        if n_other > 0:
            print(f"         ... remaining {n_other} (carbohydrate degradation/biofilm etc., see CSV)")

    # --- Stress response and MGEs ---
    st = df[df["Category"] == "Stress_MGE"]
    if not st.empty:
        mge = st[st["Subcategory"] == "MGE_Transposase"]
        sos = st[st["Subcategory"] == "SOS_DNA_Repair"]
        ox = st[st["Subcategory"] == "Oxidative_Stress"]
        print(f"      [Stress/MGE] {len(st)} in total | SOS repair {len(sos)} | "
              f"oxidative stress {len(ox)} | transposons/conjugation {len(mge)}")

# ============================================================
# Part 4: Group*.faa extraction result statistics (Script 3 output)
# ============================================================
print()
print("=" * 70)
print("Part 4: Group*.faa core sequence extraction results (QRDR candidates etc.)")
print("=" * 70)

for mag in REPRESENTATIVE_MAGS + OPTIONAL_MAGS:
    for suffix in ["Group1_Target_Enzymes.faa", "Group2_Efflux_Pumps.faa", "Group3_Stress_Response.faa"]:
        hits = search_file(mag, "_" + suffix) + search_file(mag, suffix)
        hits = [h for h in hits if os.path.basename(h).startswith(mag)]
        if not hits:
            continue
        # Count sequences and gene names in the faa
        genes = []
        with open(hits[0]) as f:
            for line in f:
                if line.startswith(">"):
                    m = re.search(r">\S+\s+\|?\s*KO=(\S+)", line)
                    name = line[1:].split("|")[0].strip()
                    genes.append((name, m.group(1) if m else "-"))
        print(f"\n  ★ {mag} — {os.path.basename(hits[0])}: {len(genes)} sequences "
              f"[{os.path.relpath(hits[0], BASE)}]")
        for name, ko in genes:
            print(f"      - {name:<20} {ko}")

print()
print("=" * 70)
print(f"🎉 Done! Results saved in: {OUTDIR}")
print("=" * 70)
