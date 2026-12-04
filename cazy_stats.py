#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""cazy_stats.py -- Complete CAZy family analysis (v2, self-contained)

Pipeline:
  0) Annotation-rate QC (check comparability of CAZy annotation depth between the two groups)
  1) Scope alignment: within focal, seagrass vs ref, excluding outgroups
  2) Normalized-name matching
  3) Global per-family Fisher enrichment + BH
  4) Family richness comparison: Mann-Whitney + OLS controlling for genome size/completeness
  5) Genus-stratified Fisher (same scope as the unified enrich_genus framework, genus x family joint BH)
  6) Genus-contribution decomposition of significant families on the reference side

Outputs (results/analysis_and_plot/cazy_stats/):
  cazy_annotation_qc.csv        Annotation rates
  cazy_enrichment.csv           Global enrichment
  cazy_richness.csv             Richness (with size/completeness, for rechecking)
  cazy_richness_model.txt       OLS summary
  cazy_enrichment_by_genus.csv  Genus-stratified results
  ref_side_genus_contribution.csv Genus-contribution decomposition
"""
import pandas as pd
import numpy as np
from scipy.stats import fisher_exact, mannwhitneyu
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf
import os, re

OUT = "results/analysis_and_plot/cazy_stats"
os.makedirs(OUT, exist_ok=True)

mat  = pd.read_csv("results/analysis_and_plot/functional/eggnog_cazy_presence_absence.csv",
                   index_col=0)
meta = pd.read_csv("results/main_metadata.csv")

# ---------- 1) Scope alignment ----------
meta = meta[meta["role"] == "focal"].copy()
meta["sg_flag"] = meta["group"] == "seagrass_MAG"
print(f"[INFO] focal genomes: {len(meta)}, seagrass {meta['sg_flag'].sum()}, "
      f"reference {(~meta['sg_flag']).sum()}")

# ---------- 2) Normalized-name matching ----------
def norm(s):
    s = str(s).strip().lower()
    s = re.sub(r".*/", "", s)
    for ext in (".fna", ".fasta", ".fa", ".gz"):
        if s.endswith(ext): s = s[:-len(ext)]
    for ch in "-_. ": s = s.replace(ch, "")
    return s

meta["_key"] = meta["genome"].map(norm)
mat.index = [norm(x) for x in mat.index]
merged = pd.DataFrame({"_key": mat.index}).merge(
    meta[["_key", "sg_flag", "group", "genus", "genome_size_Mb", "completeness"]],
    on="_key", how="left")
unmatched = merged[merged["sg_flag"].isna()]
print(f"[INFO] Matched {len(merged)-len(unmatched)}/{len(merged)} genomes")
if len(unmatched):
    print("[WARN] Unmatched (outgroups should be among them):", unmatched["_key"].tolist())
merged = merged.dropna(subset=["sg_flag"]).set_index("_key")
mat2   = mat.loc[merged.index]
sg     = merged["sg_flag"].astype(bool)
genus_of = merged["genus"]

# ---------- 0) Annotation-rate QC ----------
# Purpose: rule out the possibility that "low annotation depth in the seagrass group causes false-negative absences"
qc_path = "results/analysis_and_plot/functional/eggnog_annotation_qc.csv"
if os.path.exists(qc_path):
    qc = pd.read_csv(qc_path)
    qc["_key"] = qc["genome"].map(norm)
    qc = qc.set_index("_key").reindex(merged.index)
    qc["cazy_rate"] = qc["n_with_CAZy"] / qc["n_proteins"]
    qc["sg_flag"] = sg.values
    qc[["cazy_rate", "n_proteins", "sg_flag"]].to_csv(f"{OUT}/cazy_annotation_qc.csv")
    u, p_qc = mannwhitneyu(qc.loc[sg, "cazy_rate"], qc.loc[~sg, "cazy_rate"])
    print(f"[QC] CAZy annotation rate: seagrass median {qc.loc[sg,'cazy_rate'].median():.4f} vs "
          f"reference {qc.loc[~sg,'cazy_rate'].median():.4f}, MWU p={p_qc:.4g} "
          f"{'(comparable, unbiased)' if p_qc>0.05 else '(⚠ annotation depths differ between groups; interpret missing families with caution)'}")
else:
    print("[QC] eggnog_annotation_qc.csv not found, skipping annotation-rate check")

# ---------- 3) Global Fisher + BH ----------
rows = []
for fam in mat2.columns:
    tab = pd.crosstab(sg, mat2[fam])
    for lvl in (0, 1):
        if lvl not in tab.columns: tab[lvl] = 0
    _, p = fisher_exact([[tab.loc[True,1],  tab.loc[True,0]],
                         [tab.loc[False,1], tab.loc[False,0]]])
    rows.append(dict(family=fam,
                     sg_n=int(tab.loc[True].sum()),  sg_pos=int(tab.loc[True,1]),
                     ref_n=int(tab.loc[False].sum()), ref_pos=int(tab.loc[False,1]),
                     diff=round(tab.loc[True,1]/tab.loc[True].sum()
                                - tab.loc[False,1]/tab.loc[False].sum(), 3),
                     p=round(p, 4)))
enr = pd.DataFrame(rows)
enr["p_adj"] = multipletests(enr["p"], method="fdr_bh")[1].round(4)
enr.to_csv(f"{OUT}/cazy_enrichment.csv", index=False)
print(f"\n=== Global FDR<0.05 ({(enr.p_adj<0.05).sum()} families) ===")
print(enr.query("p_adj < 0.05").to_string(index=False))

# ---------- 4) Richness: Mann-Whitney + OLS controlling for size/completeness ----------
rich = mat2.sum(axis=1).rename("cazy_richness")
rich_df = pd.concat([rich, merged[["group", "genus", "genome_size_Mb", "completeness"]]],
                    axis=1)
rich_df["sg_flag"] = sg.values          # <-- add this line
# Safety: check for rows that failed to align
if rich_df.isna().any().any():
    print("[WARN] rich_df contains missing rows:", rich_df[rich_df.isna().any(axis=1)].index.tolist())
    rich_df = rich_df.dropna()
rich_df.to_csv(f"{OUT}/cazy_richness.csv")
u, p = mannwhitneyu(rich[sg], rich[~sg], alternative="two-sided")
print(f"\n[Richness] median sg={rich[sg].median()}, ref={rich[~sg].median()}, "
      f"MWU p={p:.4g}")
rich_df["log_size"] = np.log(rich_df["genome_size_Mb"])
ols = smf.ols("cazy_richness ~ C(sg_flag) + log_size + completeness",
              data=rich_df).fit()
with open(f"{OUT}/cazy_richness_model.txt", "w") as fh:
    fh.write(ols.summary().as_text())
pv = ols.pvalues.filter(like="sg_flag").iloc[0]
cf = ols.params.filter(like="sg_flag").iloc[0]
print(f"[OLS] After controlling for size + completeness, group effect: coef={cf:.2f}, p={pv:.4g} "
      f"{'(independent between-group difference)' if pv < 0.05 else '(difference explained by size/completeness)'}")

# ---------- 5) Genus-stratified Fisher (same scope as the unified enrich_genus framework) ----------
# Purpose: control for taxonomic composition; test whether enrichment holds independently within genera
focus = sorted(genus_of[sg].unique())          # Only genera containing seagrass MAGs are comparable
rows2 = []
for fam in mat2.columns:
    for g in focus:
        sel = genus_of == g
        n_sg, n_ref = int(sg[sel].sum()), int((~sg[sel]).sum())
        if n_sg < 2 or n_ref < 2:
            continue
        tab = pd.crosstab(sg[sel], mat2.loc[sel, fam])
        for lvl in (0, 1):
            if lvl not in tab.columns: tab[lvl] = 0
        _, p = fisher_exact([[tab.loc[True,1],  tab.loc[True,0]],
                             [tab.loc[False,1], tab.loc[False,0]]])
        rows2.append(dict(family=fam, genus=g,
                          sg_n=n_sg, sg_pos=int(tab.loc[True,1]),
                          ref_n=n_ref, ref_pos=int(tab.loc[False,1]),
                          p=round(p, 4)))
strat = pd.DataFrame(rows2)
strat["p_adj"] = multipletests(strat["p"], method="fdr_bh")[1].round(4)  # genus x family joint BH
strat.to_csv(f"{OUT}/cazy_enrichment_by_genus.csv", index=False)
print(f"\n=== Within-genus FDR<0.05 ({(strat.p_adj<0.05).sum()} entries) ===")
print(strat.query("p_adj < 0.05").sort_values("p_adj").to_string(index=False))
# Summary: for globally significant families, check whether within-genus directions agree
sig_fams = enr.query("p_adj < 0.05")["family"].tolist()
for fam in sig_fams:
    sub = strat[(strat.family == fam) & (strat.p < 0.05)]
    if len(sub):
        print(f"[Within-genus support] {fam}: " + "; ".join(
            f"{r.genus}({r.sg_pos}/{r.sg_n} vs {r.ref_pos}/{r.ref_n})"
            for r in sub.itertuples()))

# ---------- 6) Reference-side genus-contribution decomposition ----------
# Purpose: quantify which genera contribute to reference-side positives in the global test (genus-composition confounding evidence)
rows3 = []
for fam in sig_fams:
    pos_ref = mat2.loc[~sg, fam] == 1
    for gen, n in genus_of[~sg][pos_ref].value_counts().items():
        rows3.append(dict(family=fam, genus=gen, ref_pos=int(n),
                          share=round(n / int(pos_ref.sum()), 3)))
contrib = pd.DataFrame(rows3).sort_values(["family", "share"], ascending=[True, False])
contrib.to_csv(f"{OUT}/ref_side_genus_contribution.csv", index=False)
print("\n=== Reference-side genus contributions (Top3 per family) ===")
print(contrib.groupby("family").head(3).to_string(index=False))

print(f"\nDone -> {OUT}/")
