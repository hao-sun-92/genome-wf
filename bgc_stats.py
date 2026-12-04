#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
bgc_stats.py — Module ① (v2): BGC abundance comparison + BGC type enrichment
Metric notes:
  Primary metric   BGC_per_Mb              (total, including contig-edge regions — unaffected by filtering bias)
  Conservative metric filtered_BGC_per_Mb     (edges removed — systematically low for fragmented MAGs, used only as sensitivity analysis)
  Compensating metric filtered_BGC_norm_comp  (complete-cluster density × completeness correction)
Comparison levels:
  global        25 seagrass bins vs 124 references
  global_MAGonly references restricted to MAGs (contigs>10), removing the quality advantage of complete isolates
  genus         within-genus paired comparisons (main conclusion level)
  genus_sens    within-genus, excluding extreme references
"""

import pandas as pd
import numpy as np
from scipy.stats import mannwhitneyu, fisher_exact
from statsmodels.stats.multitest import multipletests
import os

os.makedirs("results/stats", exist_ok=True)
m = pd.read_csv("results/main_metadata.csv")
FOCAL = ["GCA-2746365", "JABDPF01", "Sva-25", "SZUA-186", "Photobacterium"]
focal = m[m["role"] == "focal"].copy()
focal["is_seagrass"] = focal["group"] == "seagrass_MAG"

METRICS = ["BGC_per_Mb", "filtered_BGC_per_Mb", "filtered_BGC_norm_comp"]

# ================================================================
# 1a. Wilcoxon: global / global_MAGonly / genus / genus_sens
# ================================================================
def wilcoxon_pair(sg, ref):
    out = []
    if len(sg) >= 2 and len(ref) >= 2:
        for metric in METRICS:
            u, p = mannwhitneyu(sg[metric], ref[metric], alternative="two-sided")
            out.append(dict(metric=metric, n_sg=len(sg), n_ref=len(ref),
                            median_sg=round(sg[metric].median(), 3),
                            median_ref=round(ref[metric].median(), 3),
                            mean_sg=round(sg[metric].mean(), 3),
                            mean_ref=round(ref[metric].mean(), 3),
                            p=round(p, 4)))
    return out

rows = []
# Level 1: global (all references)
rows += [dict(scope="global", genus="ALL", ref_set="ref_all", **r)
         for r in wilcoxon_pair(focal[focal.is_seagrass],
                                focal[~focal.is_seagrass])]
# Level 1b: global, references restricted to MAGs (contigs>10)
mag = focal[(focal.is_seagrass) | (focal.contigs > 10)]
rows += [dict(scope="global_MAGonly", genus="ALL", ref_set="ref_mags", **r)
         for r in wilcoxon_pair(mag[mag.is_seagrass],
                                mag[~mag.is_seagrass])]
# Levels 2+3: within-genus (all references + excluding extreme)
for g in FOCAL:
    sub = focal[focal["genus"] == g]
    sg = sub[sub.is_seagrass]
    rows += [dict(scope="genus", genus=g, ref_set="ref_all", **r)
             for r in wilcoxon_pair(sg, sub[~sub.is_seagrass])]
    rows += [dict(scope="genus_sens", genus=g, ref_set="ref_noextreme", **r)
             for r in wilcoxon_pair(sg, sub[~sub.is_seagrass &
                                            (sub.env_class != "extreme")])]

comp = pd.DataFrame(rows)
comp["p_adj"] = multipletests(comp["p"], method="fdr_bh")[1].round(4)
comp.to_csv("results/stats/genus_comparison.csv", index=False)
print("=== 1a. Wilcoxon (global / MAGonly / genus / sens) ===")
print(comp.to_string(index=False))

# ================================================================
# 1b. BGC type matrix — two metrics
#     total  (BGC_types, including edges): primary metric, MAG-friendly
#     filtered (filtered_BGC_types): conservative metric
# ================================================================
def parse_types(s):
    if pd.isna(s) or s == "none": return {}
    return {t.split(":")[0]: 1 for t in s.split(";")}

types_total = (focal["BGC_types"].apply(parse_types)
               .apply(pd.Series).fillna(0).astype(int))
types_total.index = focal.index
ft_total = pd.concat([focal[["genome", "genus", "is_seagrass"]], types_total], axis=1)

types_filt = (focal["filtered_BGC_types"].apply(parse_types)
              .apply(pd.Series).fillna(0).astype(int))
types_filt.index = focal.index
ft_filt  = pd.concat([focal[["genome", "genus", "is_seagrass"]], types_filt], axis=1)

# ================================================================
# 1c. Fisher type enrichment: global + per genus (only run if sg_n>=4)
# ================================================================
def fisher_scope(df, label):
    res = []
    types = [c for c in df.columns if c not in ("genome", "genus", "is_seagrass")]
    for t in types:
        tab = pd.crosstab(df["is_seagrass"], df[t])
        for lvl in [0, 1]:
            if lvl not in tab.columns: tab[lvl] = 0
        _, p = fisher_exact([[tab.loc[True, 1], tab.loc[True, 0]],
                             [tab.loc[False, 1], tab.loc[False, 0]]])
        res.append(dict(scope=label, bgc_type=t,
                        sg_n=int(tab.loc[True].sum()),
                        sg_pos=int(tab.loc[True, 1]),
                        ref_n=int(tab.loc[False].sum()),
                        ref_pos=int(tab.loc[False, 1]),
                        p=round(p, 4)))
    out = pd.DataFrame(res)
    out["p_adj"] = multipletests(out["p"], method="fdr_bh")[1].round(4)
    return out

# --- total metric (primary) ---
enr_all_t  = fisher_scope(ft_total, "all_focal")
enr_gen_t  = pd.concat(
    [fisher_scope(ft_total[ft_total.genus == g], g) for g in FOCAL
     if (ft_total[ft_total.genus == g].is_seagrass == True).sum() >= 4],
    ignore_index=True)
# --- filtered metric (sensitivity analysis) ---
enr_all_f  = fisher_scope(ft_filt, "all_focal_filtered")
enr_gen_f  = pd.concat(
    [fisher_scope(ft_filt[ft_filt.genus == g], g + "_filtered")
     for g in FOCAL
     if (ft_filt[ft_filt.genus == g].is_seagrass == True).sum() >= 4],
    ignore_index=True)

enr_all_t.to_csv("results/stats/type_enrichment_all.csv", index=False)
enr_gen_t.to_csv("results/stats/type_enrichment_by_genus.csv", index=False)
pd.concat([enr_all_f, enr_gen_f]).to_csv(
    "results/stats/type_enrichment_filtered_sens.csv", index=False)

sig = enr_all_t.query("p_adj < 0.05")
print("\n=== 1c. Significant type enrichments (total metric, FDR<0.05) ===")
print(sig.to_string(index=False))
print("\n--- Per-genus significant terms (total metric) ---")
print(enr_gen_t.query("p_adj < 0.05").to_string(index=False))
print("\n--- Global significant terms (filtered conservative metric, for comparison) ---")
print(enr_all_f.query("p_adj < 0.05").to_string(index=False))

# ================================================================
# 1d. Descriptive statistics (paper Table)
# ================================================================
desc = (focal.groupby(["genus", "is_seagrass"])
        .agg(n=("genome", "size"),
             median_BGC_perMb=("BGC_per_Mb", "median"),
             median_fBGC_perMb=("filtered_BGC_per_Mb", "median"),
             mean_edge_frac=("contig_edge_BGC",
                             lambda x: None)).round(3))
# Edge fraction computed separately (per-genome edge/total, then averaged per group)
focal["edge_frac"] = focal["contig_edge_BGC"] / focal["total_BGC"].clip(lower=1)
edge = (focal.groupby("is_seagrass")["edge_frac"].mean().round(3))
desc.to_csv("results/stats/descriptive_summary.csv")
print("\n=== 1d. Descriptive statistics ===\n", desc.to_string())
print("\n=== Edge-region fraction (mean, quality diagnostic) ===\n", edge.to_string())

# ================================================================
# 1e. Per-genome details for key types (HCN/phosphonate storyline)
# ================================================================
key_types = ["hydrogen-cyanide", "phosphonate", "NRPS", "transAT-PKS",
             "thioamitides", "terpene-precursor"]
detail = []
for t in key_types:
    pos = ft_total[ft_total[t] == 1]
    for _, row in pos.iterrows():
        detail.append(dict(bgc_type=t, genome=row["genome"],
                           group=row["genus"], is_seagrass=row["is_seagrass"]))
pd.DataFrame(detail).to_csv("results/stats/key_type_carriers.csv", index=False)
print("\n=== 1e. Key-type carrier details saved to key_type_carriers.csv ===")
