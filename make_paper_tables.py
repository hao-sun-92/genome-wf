#!/usr/bin/env python3
# make_paper_tables.py — Automatically generate paper supplementary tables (TSV) from raw results
import glob, os
import pandas as pd

BASE = "/mnt/e/Linux_wf/1.2026"
OUT  = "/mnt/e/Linux_wf/1.2026/mcmctree_cafe_BAMM/paper_tables"
os.makedirs(OUT, exist_ok=True)

DIRS = {"0.Photobacterium": "Photobacterium", "1.Sva-25": "Sva-25",
        "2.GCA-2746365": "GCA-2746365", "3.JABDPF01": "JABDPF01",
        "4.SZUA-186": "SZUA-186"}
MAG = {"CA1bin6", "NB1bin22", "NA4bin24", "NB3bin31", "SA4bin29", "SA2bin9"}

def rd(path, **kw):
    fs = glob.glob(path)
    return pd.read_csv(fs[0], **kw) if fs else None

# ---------- S1: All node ages (parsed from HPD annotations in FigTree.tre) ----------
import re
rows = []
for d, g in DIRS.items():
    f = glob.glob(f"{BASE}/{d}/*_round2_results/09_mcmctree/FigTree.tre")[0]
    txt = open(f).read()
    # Each "[&95%HPD={a,b}]" is followed by its branch; skip cherries whose tip branch length == node age
    for i, m in enumerate(re.finditer(r"\[&95%HPD=\{([\d.]+),\s*([\d.]+)\}\]:\s*([\d.]+)", txt), 1):
        lo, hi, L = float(m.group(1)), float(m.group(2)), float(m.group(3))
        rows.append({"Genus": g, "Node_index": i,
                     "Age_Mean": round(L*100, 1),          # Upper end of branch length ≈ node age
                     "HPD_low": round(lo*100, 1), "HPD_high": round(hi*100, 1)})
pd.DataFrame(rows).to_csv(f"{OUT}/TableS1_node_ages.tsv", sep="\t", index=False)

# ---------- S2: Branch-level expansion/contraction (five genera merged) ----------
rows = []
for d, g in DIRS.items():
    x = rd(f"{BASE}/{d}/*_round2_results/10_cafe5/results/branch_events.tsv", sep="\t")
    x.insert(0, "Genus", g)
    x["Branch_type"] = ["tip" if not str(c).startswith("node_") else "internal"
                        for c in x["child_node"]]
    x["Is_seagrass_MAG"] = ["yes" if c in MAG else "" for c in x["child_node"]]
    rows.append(x)
pd.concat(rows).to_csv(f"{OUT}/TableS2_branch_expansion_contraction.tsv", sep="\t", index=False)

# ---------- S3: BAMM node rates (five genera merged) ----------
rows = []
for d, g in DIRS.items():
    x = rd(f"{BASE}/{d}/*_round2_results/11_bamm/node_rates_summary.tsv", sep="\t")
    x.insert(0, "Genus", g); rows.append(x)
pd.concat(rows).to_csv(f"{OUT}/TableS3_bamm_node_rates.tsv", sep="\t", index=False)

# ---------- S4: Convergence diagnostics + stability ----------
rows = []
for d, g in DIRS.items():
    c = rd(f"{BASE}/{d}/*_round2_results/09_mcmctree/convergence/convergence_summary.csv")
    if c is not None:
        c.insert(0, "Genus", g)
        rows.append(c)
        print(f"{g}: R̂ max = {c['R_hat'].max():.4f}, ESS min = {c['Min_ESS'].min():.0f}, "
              f"warnings = {(c['Status']=='WARNING').sum()}")
pd.concat(rows).to_csv(f"{OUT}/TableS4_convergence.tsv", sep="\t", index=False)

# ---------- S5: ρ sensitivity (five genera merged long table) ----------
rows = []
for d, g in DIRS.items():
    f = glob.glob(f"{BASE}/{d}/*_round2_results/09_mcmctree/sensitivity/sensitivity_long.csv")
    if f:
        x = pd.read_csv(f[0]); x.insert(0, "Genus", g); rows.append(x)
if rows:
    pd.concat(rows).to_csv(f"{OUT}/TableS5_rho_sensitivity.tsv", sep="\t", index=False)

# ---------- Auto-fill Root gene copies for main-text Table 2 ----------
print("\n=== Table 2 root gene copies ===")
for d, g in DIRS.items():
    f = glob.glob(f"{BASE}/{d}/*_round2_results/10_cafe5/results/Base_count.tab")
    if f:
        cnt = pd.read_csv(f[0], sep="\t", index_col=0)
        root_col = [c for c in cnt.columns if re.fullmatch(r"<\d+>", c)][-1]  # Outermost internal node
        print(f"{g}: root gene copies = {int(cnt[root_col].sum())}")
