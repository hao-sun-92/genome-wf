#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""cazy_stats.py -- CAZy 家族完整分析 (v2, 自包含)

包含流程:
  0) 注释率 QC (两组 CAZy 注释深度可比性检查)
  1) 口径对齐: focal 内 seagrass vs ref, 排除 outgroup
  2) 名称规范化匹配
  3) 全局 Fisher 逐家族富集 + BH
  4) 家族丰富度比较: Mann-Whitney + 控制基因组大小/完整度的 OLS
  5) 属内分层 Fisher (与统一框架 enrich_genus 同口径, 属x家族联合BH)
  6) 参考侧显著家族的属贡献分解

输出 (results/analysis_and_plot/cazy_stats/):
  cazy_annotation_qc.csv        注释率
  cazy_enrichment.csv           全局富集
  cazy_richness.csv             丰富度 (含大小/完整度, 供复检)
  cazy_richness_model.txt       OLS 摘要
  cazy_enrichment_by_genus.csv  属内分层
  ref_side_genus_contribution.csv 属贡献分解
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

# ---------- 1) 口径对齐 ----------
meta = meta[meta["role"] == "focal"].copy()
meta["sg_flag"] = meta["group"] == "seagrass_MAG"
print(f"[INFO] focal 基因组: {len(meta)}, 海草 {meta['sg_flag'].sum()}, "
      f"参考 {(~meta['sg_flag']).sum()}")

# ---------- 2) 名称规范化匹配 ----------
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
print(f"[INFO] 匹配 {len(merged)-len(unmatched)}/{len(merged)} 个基因组")
if len(unmatched):
    print("[WARN] 未匹配 (outgroup 应在其中):", unmatched["_key"].tolist())
merged = merged.dropna(subset=["sg_flag"]).set_index("_key")
mat2   = mat.loc[merged.index]
sg     = merged["sg_flag"].astype(bool)
genus_of = merged["genus"]

# ---------- 0) 注释率 QC ----------
# 目的: 排除"海草组注释深度低导致假阴性缺失"的可能
qc_path = "results/analysis_and_plot/functional/eggnog_annotation_qc.csv"
if os.path.exists(qc_path):
    qc = pd.read_csv(qc_path)
    qc["_key"] = qc["genome"].map(norm)
    qc = qc.set_index("_key").reindex(merged.index)
    qc["cazy_rate"] = qc["n_with_CAZy"] / qc["n_proteins"]
    qc["sg_flag"] = sg.values
    qc[["cazy_rate", "n_proteins", "sg_flag"]].to_csv(f"{OUT}/cazy_annotation_qc.csv")
    u, p_qc = mannwhitneyu(qc.loc[sg, "cazy_rate"], qc.loc[~sg, "cazy_rate"])
    print(f"[QC] CAZy注释率: 海草中位 {qc.loc[sg,'cazy_rate'].median():.4f} vs "
          f"参考 {qc.loc[~sg,'cazy_rate'].median():.4f}, MWU p={p_qc:.4g} "
          f"{'(可比,无偏)' if p_qc>0.05 else '(⚠两组注释深度不同, 缺失家族解读需谨慎)'}")
else:
    print("[QC] 未找到 eggnog_annotation_qc.csv, 跳过注释率检查")

# ---------- 3) 全局 Fisher + BH ----------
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
print(f"\n=== 全局 FDR<0.05 ({(enr.p_adj<0.05).sum()} 个家族) ===")
print(enr.query("p_adj < 0.05").to_string(index=False))

# ---------- 4) 丰富度: Mann-Whitney + 大小/完整度控制 OLS ----------
rich = mat2.sum(axis=1).rename("cazy_richness")
rich_df = pd.concat([rich, merged[["group", "genus", "genome_size_Mb", "completeness"]]],
                    axis=1)
rich_df["sg_flag"] = sg.values          # <-- 补这一行
# 保险: 检查是否有对不上的行
if rich_df.isna().any().any():
    print("[WARN] rich_df 存在缺失行:", rich_df[rich_df.isna().any(axis=1)].index.tolist())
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
print(f"[OLS] 控制大小+完整度后, group 效应: coef={cf:.2f}, p={pv:.4g} "
      f"{'(组间独立差异)' if pv < 0.05 else '(差异由大小/完整度解释)'}")

# ---------- 5) 属内分层 Fisher (与统一框架 enrich_genus 同口径) ----------
# 目的: 控制分类群组成, 检验富集是否属内独立成立
focus = sorted(genus_of[sg].unique())          # 有海草MAG的属才可比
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
strat["p_adj"] = multipletests(strat["p"], method="fdr_bh")[1].round(4)  # 属x家族联合BH
strat.to_csv(f"{OUT}/cazy_enrichment_by_genus.csv", index=False)
print(f"\n=== 属内 FDR<0.05 ({(strat.p_adj<0.05).sum()} 条) ===")
print(strat.query("p_adj < 0.05").sort_values("p_adj").to_string(index=False))
# 汇总: 全球显著的家族, 属内方向是否一致
sig_fams = enr.query("p_adj < 0.05")["family"].tolist()
for fam in sig_fams:
    sub = strat[(strat.family == fam) & (strat.p < 0.05)]
    if len(sub):
        print(f"[属内支持] {fam}: " + "; ".join(
            f"{r.genus}({r.sg_pos}/{r.sg_n} vs {r.ref_pos}/{r.ref_n})"
            for r in sub.itertuples()))

# ---------- 6) 参考侧属贡献分解 ----------
# 目的: 量化全球检验中参考侧阳性由哪些属贡献 (属组成混杂的直接证据)
rows3 = []
for fam in sig_fams:
    pos_ref = mat2.loc[~sg, fam] == 1
    for gen, n in genus_of[~sg][pos_ref].value_counts().items():
        rows3.append(dict(family=fam, genus=gen, ref_pos=int(n),
                          share=round(n / int(pos_ref.sum()), 3)))
contrib = pd.DataFrame(rows3).sort_values(["family", "share"], ascending=[True, False])
contrib.to_csv(f"{OUT}/ref_side_genus_contribution.csv", index=False)
print("\n=== 参考侧属贡献 (每家族Top3) ===")
print(contrib.groupby("family").head(3).to_string(index=False))

print(f"\n完成 -> {OUT}/")
