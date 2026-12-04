#!/usr/bin/env python3
"""
functional_analysis.py -- eggnog (KO/CAZy/COG) + RGI + BGC 统一分析框架
v3.6 (focal 口径统一 + bin→MAG 术语统一版)

【统计设计】
同种多 MAG 存在伪重复, 故所有推断性检验以【物种】为观测单位:
- metadata 中 Species_Name 列为聚合 key (focal 内须全局唯一到种;
  Photobacterium 的 2 个海草 MAG 属两个不同的种, 须分别命名)
- presence/absence (Fisher, richness): 按种 OR 合并 (任一 MAG 携带即 1)
- 连续量 (BGC density, ARG load): 按种求均值
- MAG 级结果仅保留为敏感性/株系一致性描述, 不作推断

【同种 isolate 处理 (v3.5)】
Photobacterium sp037389125 同时出现在海草侧 (SA2bin9) 与参考侧
(MCCC 1A19761, ANI=95.09%). 该 isolate 在 metadata 中标记 role=outgroup,
与 9 个分子钟/外群基因组一同从全部比较中排除.
因此任何种不横跨两侧: MAG 级 25 vs 123, 种级 6 vs 123.

【混杂控制框架】(在物种级矩阵上执行)
A) 分类群(属)组成:
   - 属内分层 Fisher (两侧各 >= min_n, 属x特征联合 BH):
     物种级下仅 Photobacterium (2 个海草 MAG 种) 满足门槛,
     其余 4 属各仅 1 种, 自动退出属内检验
   - 参考侧属贡献分解 + Photobacterium>90% 自动标记 (覆盖其余 4 属)
B) 基因组大小/完整度: 丰富度 MWU (种级, 无 OLS -- n=6 不可行);
   MAG 级 OLS 保留为描述性输出 (*_mag_level_descriptive.txt)
C) 注释率组间 MWU (MAG 级 QC, 不涉及独立性)

用法:
# 全部
python functional_analysis.py --type all \
  --eggnog-dir results/04_eggnog --rgi-dir results/05_rgi \
  --outdir results/analysis_and_plot/functional --meta results/main_metadata.csv

# 只跑 BGC (只需 metadata 中的 BGC 汇总列)
python functional_analysis.py --type bgc \
  --outdir results/analysis_and_plot/functional --meta results/main_metadata.csv

【输出文件】
== 公共 ==
(无; 校验信息打印在 stdout: [校验] 种级单元: 海草 6 种 + 参考 123 种)

== eggnog ==
eggnog_annotation_qc.csv                    注释率 QC (MAG 级)
eggnog_{ko,cazy,cog}_presence_absence.csv   0/1 矩阵 (MAG 级, 仅 focal 148 行)
--- 物种级主检验 ---
eggnog_enrichment_species_level.csv         全局 Fisher (种 vs 种, 层内 BH)
eggnog_enrichment_genus_species_level.csv   属内 Fisher (仅 Photobacterium)
eggnog_{level}_ref_genus_contribution_species.csv  参考侧属贡献 (种级)
eggnog_{level}_mag_consistency.csv          显著特征的种内 MAG 携带率 (描述)
--- MAG 级敏感性 (不作推断) ---
eggnog_enrichment_all_mag_level_sens.csv    全局 Fisher (MAG vs 参考基因组, 25 vs 123)
eggnog_enrichment_genus_mag_level_sens.csv  属内分层 (MAG 级)
eggnog_{level}_ref_genus_contribution.csv   参考侧属贡献 (MAG 级)
eggnog_{level}_richness.csv / *_model.txt   丰富度 MWU + OLS (MAG 级描述)
eggnog_{ko,cazy,cog}_richness_model_qcadj.txt  各 level OLS 额外控制注释率
cazy_enrichment.csv 等                      CAZy 旧版文件名 (兼容绘图)

== RGI ==
rgi_amr_per_genome.csv                      ARG load (MAG 级)
rgi_{family,drug_class}_presence_absence.csv  0/1 矩阵 (MAG 级)
--- 物种级主检验 ---
rgi_enrichment_species_level.csv            全局 Fisher (种 vs 种)
rgi_enrichment_genus_species_level.csv      属内 Fisher (仅 Photobacterium)
rgi_{level}_ref_genus_contribution_species.csv  参考侧属贡献 (种级)
rgi_{level}_mag_consistency.csv             种内 MAG 携带率 (描述)
--- MAG 级敏感性 ---
rgi_enrichment_all_mag_level_sens.csv       全局 Fisher (MAG 级, 25 vs 123)
rgi_enrichment_genus_mag_level_sens.csv     属内分层 (MAG 级)
rgi_{level}_ref_genus_contribution.csv      参考侧属贡献 (MAG 级)
rgi_richness_model_mag_level_descriptive.txt  n_ps OLS (MAG 级描述)

== BGC ==
genus_comparison.csv   丰度 Wilcoxon, 按 scope 组内 BH:
                       global_species_level / genus_species_level /
                       genus_sens_species_level (主检验)
                       global_MAGonly_sens (MAG 级敏感性)
--- 物种级主检验 ---
type_enrichment_all.csv              类型 Fisher (种 vs 种) ←主口径文件名不变
type_enrichment_by_genus.csv         属内 Fisher (仅 Photobacterium)
type_enrichment_filtered_species.csv filtered 保守口径 (种级)
type_ref_genus_contribution.csv      参考侧属贡献 (种级)
type_mag_consistency.csv             显著类型的种内 MAG 携带率 (描述)
--- MAG 级敏感性/描述 ---
type_enrichment_all_mag_level_sens.csv       类型 Fisher (MAG 级)
type_enrichment_by_genus_mag_level_sens.csv  属内 Fisher (MAG 级)
bgc_richness.csv                             种内类型丰富度明细 (MAG 级)
bgc_types_richness_model_mag_level_descriptive.txt   OLS (MAG 级描述)
bgc_abundance_model_mag_level_descriptive.txt        OLS (MAG 级描述)
key_type_carriers.csv                        关键类型携带者明细 (MAG 级, 保留)
edge 诊断   打印在 stdout (MAG 级质量诊断)
"""
import argparse, glob, os, re
import pandas as pd
import numpy as np
from scipy.stats import fisher_exact, mannwhitneyu
from statsmodels.stats.multitest import multipletests
from concurrent.futures import ProcessPoolExecutor
try:
    import statsmodels.formula.api as smf
    HAS_SMF = True
except ImportError:
    HAS_SMF = False

FOCAL_GROUPS = ("seagrass_MAG", "ref")
SP_KEY = "Species_Name"

# ================= 公共部分 =================
def norm(s):
    s = str(s).strip().lower()
    s = re.sub(r".*/", "", s)
    for ext in (".fna", ".fasta", ".fa", ".gz", ".faa", ".emapper.annotations", ".txt"):
        if s.endswith(ext):
            s = s[:-len(ext)]
    for ch in "-_. ":
        s = s.replace(ch, "")
    return s

def check_species_key(meta):
    """聚合前校验: focal 内同种不得横跨两侧; 参考侧种名不得重复.
    (v3.5: meta 已在 load_groups 过滤为 role=focal; 同种 isolate 已划入 outgroup)"""
    d = meta[meta["role"] == "focal"]
    if d[SP_KEY].isna().any():
        raise SystemExit(f"[错误] 以下 genome 的 Species_Name 为空: "
                         f"{d.loc[d[SP_KEY].isna(), 'genome'].tolist()}")
    cross = d.groupby(SP_KEY)["group"].nunique()
    bad = cross[cross > 1].index.tolist()
    if bad:
        raise SystemExit(f"[错误] 以下物种横跨海草/参考两侧: {bad}")
    dup = d[d["group"] == "ref"].duplicated(SP_KEY)
    if dup.any():
        raise SystemExit(f"[错误] 参考侧同种多行: {d.loc[dup, SP_KEY].unique()}")
    print(f"[校验] 种级单元: 海草 {d.loc[d.group=='seagrass_MAG', SP_KEY].nunique()} 种 "
          f"+ 参考 {d.loc[d.group=='ref', SP_KEY].nunique()} 种 "
          f"(MAG {len(d)}; 同种 isolate MCCC 1A19761 已划入 outgroup)")

def bh(p):
    p = pd.Series(p).astype(float)
    if len(p) == 0:
        return p
    adj = multipletests(p.values, method="fdr_bh")[1]
    return pd.Series(adj, index=p.index)

def fisher_p(sp, sn, rp, rn):
    _, p = fisher_exact([[sp, sn - sp], [rp, rn - rp]])
    return p

def load_groups(meta_csv):
    """读取 metadata 并统一为 focal 口径 (v3.5 核心改动):
    role!=focal 的行 (9 个分子钟/外群基因组 + 同种 isolate MCCC 1A19761)
    在此一次性排除, 下游 eggnog/RGI/BGC 全部模块的 MAG 级与种级分析共用 148."""
    meta = pd.read_csv(meta_csv)
    for col in ("genome", "group", "genus", "role"):
        if col not in meta.columns:
            raise SystemExit(f"[错误] metadata 缺少列 {col}")
    meta = meta[meta["role"] == "focal"].reset_index(drop=True)
    sg_ids = meta.loc[meta["group"] == "seagrass_MAG", "genome"].tolist()
    ref_ids = meta.loc[meta["group"] == "ref", "genome"].tolist()
    print(f"分组: 海草 {len(sg_ids)} vs 参考 {len(ref_ids)} "
          f"(role=focal, outgroup 已排除)")
    return meta, sg_ids, ref_ids

def species_meta(meta, key=SP_KEY):
    """种级 metadata: index 名改为 genome (兼容 enrich_total/enrich_genus2/
    genus_contribution), 大小/完整度取该种内完整度最高 MAG 的值"""
    rep = (meta[meta["role"] == "focal"]
           .sort_values("completeness", ascending=False)
           .drop_duplicates(key)
           .set_index(key))
    cols = [c for c in ["group", "genus", "genome_size_Mb",
                        "completeness", "env_class"] if c in rep.columns]
    out = rep[cols].copy()
    out.index.name = "genome"
    return out.reset_index()

def agg_pa(mat, meta, key=SP_KEY):
    """0/1 矩阵按种 OR 合并: 任一 MAG 携带即 1"""
    k = meta.set_index("genome")[key]
    common = [g for g in mat.index if g in k.index]
    if not common:
        return pd.DataFrame()
    out = mat.loc[common].groupby(k.loc[common]).max()
    out.index.name = "genome"
    return out

def agg_mean_cont(mat, meta, key=SP_KEY):
    """连续量 (BGC density 等) 按种求均值"""
    k = meta.set_index("genome")[key]
    common = [g for g in mat.index if g in k.index]
    if not common:
        return pd.DataFrame()
    out = mat.loc[common].groupby(k.loc[common]).mean()
    out.index.name = "genome"
    return out

def mag_consistency(mat, meta, sig_feats, outdir, fname):
    """MAG 层一致性: 每个显著特征在各物种内的携带 MAG 比例 (描述性)"""
    k = meta.set_index("genome")[key]
    rows = []
    for f in sig_feats:
        if f not in mat.columns:
            continue
        col = mat[f].loc[mat.index.map(lambda g: g in k.index)]
        g = col.groupby(k.loc[col.index])
        for u, rate in g.mean().items():
            rows.append({"feature": f, "species": u,
                         "mag_carry_rate": round(rate, 2),
                         "n_MAGs": int(g.size()[u])})
    pd.DataFrame(rows).to_csv(os.path.join(outdir, fname), index=False)

def make_matrix(rec, genome_order):
    if not rec:
        return pd.DataFrame()
    feats = sorted(set().union(*rec.values()))
    m = pd.DataFrame(0, index=list(genome_order), columns=feats)
    for g, fs in rec.items():
        if g in m.index:
            for i in fs:
                m.loc[g, i] = 1
    return m

def resolve_names(results, meta):
    """规范化匹配 文件名推导的基因组名 -> metadata genome"""
    key2gen = {norm(g): g for g in meta["genome"]}
    unres, keep = [], []
    for r in results:
        k = norm(r["genome"])
        if k in key2gen:
            r["genome"] = key2gen[k]; keep.append(r)
        else:
            unres.append(r["genome"])
    if unres:
        print(f"[警告] {len(unres)} 个文件名无法匹配 metadata, 已丢弃: {unres[:10]}")
    seen, dedup = set(), []
    for r in keep:
        if r["genome"] not in seen:
            seen.add(r["genome"]); dedup.append(r)
    return dedup, unres

def enrich_total(m, sg_ids, ref_ids, level, desc=None):
    if m.empty or not len(m.columns):
        return pd.DataFrame(columns=["level","feature","sg_n","sg_pos",
                                     "ref_n","ref_pos","p","description","p_adj"])
    out = []
    for feat in m.columns:
        sp = int(m.loc[m.index.isin(sg_ids), feat].gt(0).sum())
        rp = int(m.loc[m.index.isin(ref_ids), feat].gt(0).sum())
        out.append({"level": level, "feature": feat,
                    "sg_n": len(sg_ids), "sg_pos": sp,
                    "ref_n": len(ref_ids), "ref_pos": rp,
                    "p": fisher_p(sp, len(sg_ids), rp, len(ref_ids)),
                    "description": (desc or {}).get(feat, "")})
    d = pd.DataFrame(out); d["p_adj"] = bh(d["p"])
    return d.sort_values("p")

def enrich_genus2(meta, matrices, min_sg=2, min_ref=2):
    """属内分层: 两侧各 >= min 才纳入 (统一口径), 属x特征联合 BH"""
    out = []
    for gen, sub in meta.groupby("genus"):
        s_sg = sub.loc[sub["group"] == "seagrass_MAG", "genome"].tolist()
        s_ref = sub.loc[sub["group"] == "ref", "genome"].tolist()
        if len(s_sg) < min_sg or len(s_ref) < min_ref:
            continue
        for level, m in matrices.items():
            for feat in m.columns:
                sp = int(m.loc[m.index.isin(s_sg), feat].gt(0).sum())
                rp = int(m.loc[m.index.isin(s_ref), feat].gt(0).sum())
                out.append({"genus": gen, "level": level, "feature": feat,
                            "sg_n": len(s_sg), "sg_pos": sp,
                            "ref_n": len(s_ref), "ref_pos": rp,
                            "p": fisher_p(sp, len(s_sg), rp, len(s_ref))})
    if not out:
        return pd.DataFrame(columns=["genus","level","feature","sg_n","sg_pos",
                                     "ref_n","ref_pos","p","p_adj"])
    d = pd.DataFrame(out); d["p_adj"] = bh(d["p"])
    return d

def genus_contribution(mat, sig_feats, meta, ref_ids, outdir, fname,
                       feat_col="feature", pb_alert=True):
    """参考侧属贡献分解 + Photobacterium>90% 自动标记 (摘要式打印)"""
    rows = []
    ref_in = [g for g in ref_ids if g in mat.index]
    gmap = meta.set_index("genome")["genus"]
    for f in sig_feats:
        if f not in mat.columns:
            continue
        pos_ref = [g for g in ref_in if mat.loc[g, f] > 0]
        if not pos_ref:
            continue
        for gen, n in gmap.loc[pos_ref].value_counts().items():
            rows.append({feat_col: f, "genus": gen,
                         "ref_pos": int(n), "share": round(n / len(pos_ref), 3)})
    df = pd.DataFrame(rows, columns=[feat_col, "genus", "ref_pos", "share"])
    df = df.sort_values([feat_col, "share"], ascending=[True, False])
    df.to_csv(os.path.join(outdir, fname), index=False)
    if pb_alert and len(df):
        pb = (df[df.genus == "Photobacterium"].groupby(feat_col).share.sum())
        hit = pb[pb > 0.9]
        print(f"[属贡献:{fname}] Photobacterium>90% 的特征: "
              f"{len(hit)}/{len(pb)} 个 (明细见 {fname})")
        if 0 < len(hit) <= 20:
            print("   ->", hit.index.tolist())
    return df

def qc_group_compare(qc_df, meta, label, rate_cols):
    """注释率组间 MWU; 只取 focal"""
    qc = qc_df.merge(meta[["genome", "group"]], on="genome", how="inner")
    qc = qc[qc["group"].isin(FOCAL_GROUPS)]
    sg = qc["group"] == "seagrass_MAG"
    for c in rate_cols:
        if c not in qc:
            continue
        u, p = mannwhitneyu(qc.loc[sg, c], qc.loc[~sg, c])
        tag = "可比" if p > 0.05 else "⚠组间注释深度不同"
        print(f"[QC:{label}] {c}: 海草 {qc.loc[sg,c].median():.4f} vs "
              f"参考 {qc.loc[~sg,c].median():.4f}, MWU p={p:.4g} ({tag})")

def ols_group_effect(df, resp, outdir, fname, extra_cov=None):
    """OLS: resp ~ group + log_size + completeness [+ extra_cov]"""
    if not HAS_SMF:
        return
    d = df.dropna(subset=["genome_size_Mb", "completeness"]).copy()
    d = d[d["group"].isin(FOCAL_GROUPS)]
    if d["group"].nunique() < 2 or len(d) < 10:
        return
    d["log_size"] = np.log(d["genome_size_Mb"])
    cov = " + log_size + completeness"
    if extra_cov:
        for c in extra_cov:
            if c in d.columns:
                cov += f" + {c}"
    ols = smf.ols(f"{resp} ~ C(group){cov}", data=d).fit()
    with open(os.path.join(outdir, fname), "w") as fh:
        fh.write(ols.summary().as_text())
    pv = ols.pvalues.filter(like="group").iloc[0]
    cf = ols.params.filter(like="group").iloc[0]
    extra = f" (+{','.join(extra_cov)})" if extra_cov else ""
    print(f"[OLS:{resp}{extra}] 控制大小+完整度后 group 效应: "
          f"coef={cf:.2f}, p={pv:.4g} "
          f"{'(组间独立差异)' if pv < 0.05 else '(差异由大小/完整度解释)'}")

def richness_models(mat, meta, outdir, label, rich_col,
                    extra_cov=None, model_suffix=None):
    """特征丰富度: MWU + OLS; 只取 focal"""
    df = pd.DataFrame({rich_col: mat.gt(0).sum(axis=1)}).join(
        meta.set_index("genome")[["group", "genus", "genome_size_Mb", "completeness"]],
        how="inner")
    df = df[df["group"].isin(FOCAL_GROUPS)].dropna(subset=["group"])
    df.to_csv(os.path.join(outdir, f"{label}_richness.csv"))
    sg = df["group"] == "seagrass_MAG"
    u, p = mannwhitneyu(df.loc[sg, rich_col], df.loc[~sg, rich_col],
                        alternative="two-sided")
    print(f"[Richness:{label}] median sg={df.loc[sg,rich_col].median()}, "
          f"ref={df.loc[~sg,rich_col].median()}, MWU p={p:.4g}")
    ols_group_effect(df, rich_col, outdir,
                     f"{label}_richness{model_suffix or ''}_model.txt",
                     extra_cov=extra_cov)
    return df

# ================= eggnog =================
def parse_eggnog_one(f):
    skip, header = 0, None
    with open(f) as fh:
        for line in fh:
            if line.startswith("#query"):
                header = line.lstrip("#").rstrip("\n").split("\t"); break
            skip += 1
    if header is None:
        return {"genome": os.path.basename(f), "error": "no #query header"}
    df = pd.read_csv(f, sep="\t", skiprows=skip + 1, header=None, names=header,
                     dtype=str).fillna("-")
    have = {k: (k in df.columns)
            for k in ("KEGG_ko", "COG_category", "CAZy")}
    kos = (df["KEGG_ko"].map(lambda s: {x.strip()[3:] for x in str(s).split(",")
                                        if x.strip().startswith("ko:K")})
           if have["KEGG_ko"] else pd.Series([set()]*len(df)))
    cogs = (df["COG_category"].map(lambda s: set(str(s).strip()) - {"-"})
            if have["COG_category"] else pd.Series([set()]*len(df)))
    caz = (df["CAZy"].map(lambda s: {x.strip() for x in str(s).split(",")
                                     if x.strip() not in ("", "-")})
           if have["CAZy"] else pd.Series([set()]*len(df)))
    desc = {}
    if "Description" in df.columns:
        for ko, d in zip(kos, df["Description"]):
            for k in ko:
                if k not in desc or (desc[k] == "-" and d != "-"):
                    desc[k] = d
    base = os.path.basename(f).replace(".emapper.annotations", "")
    return {"genome": base,
            "KO": set().union(*kos) if len(kos) else set(),
            "CAZy": set().union(*caz) if len(caz) else set(),
            "COG": set().union(*cogs) if len(cogs) else set(),
            "qc": {"genome": base, "n_proteins": len(df),
                   "n_with_KO": sum(kos.map(bool)),
                   "n_with_COG": sum(cogs.map(bool)),
                   "n_with_CAZy": sum(caz.map(bool))},
            "desc": desc}

def run_eggnog(egg_dir, outdir, meta, sg_ids, ref_ids, threads, min_sg, min_ref):
    files = sorted(glob.glob(os.path.join(egg_dir, "**", "*.emapper.annotations"),
                             recursive=True))
    if not files:
        print(f"[跳过] {egg_dir} 下没有 *.emapper.annotations"); return
    print(f"\n===== eggnog: {len(files)} 个文件, {threads} 进程 =====")
    with ProcessPoolExecutor(max_workers=threads) as ex:
        results = list(ex.map(parse_eggnog_one, files))
    bad = [r["genome"] for r in results if "error" in r]
    if bad:
        print(f"[警告] {len(bad)} 个文件解析失败: {bad}")
    results, _ = resolve_names([r for r in results if "error" not in r], meta)
    levels = {lv: {r["genome"]: r[lv] for r in results}
              for lv in ("KO", "CAZy", "COG")}
    ko_desc = {}
    for r in results:
        for k, d in r["desc"].items():
            if k not in ko_desc or (ko_desc[k] == "-" and d != "-"):
                ko_desc[k] = d
    qc = pd.DataFrame([r["qc"] for r in results])
    for lv in ("KO", "COG", "CAZy"):
        qc[f"{lv}_rate"] = qc[f"n_with_{lv}"] / qc["n_proteins"]
    qc.to_csv(os.path.join(outdir, "eggnog_annotation_qc.csv"), index=False)
    qc_group_compare(qc, meta, "eggnog",
                     [f"{lv}_rate" for lv in ("KO","COG","CAZy")])
    mats = {lv: make_matrix(rec, meta["genome"]) for lv, rec in levels.items()}
    for lv, m in mats.items():
        if m.empty:
            print(f"[警告] {lv} 矩阵为空"); continue
        m.to_csv(os.path.join(outdir, f"eggnog_{lv.lower()}_presence_absence.csv"))
        print(f"[校验] {lv} 矩阵 {m.shape[0]}×{m.shape[1]}, "
              f"总1值={int(m.values.sum())}")
    usable = {lv: m for lv, m in mats.items() if not m.empty}

    # ========== 物种级主检验 (防同种多 MAG 伪重复) ==========
    sp_meta = species_meta(meta)
    sp_sg = sp_meta.loc[sp_meta.group == "seagrass_MAG", "genome"].tolist()
    sp_ref = sp_meta.loc[sp_meta.group == "ref", "genome"].tolist()
    sp_mats = {lv: agg_pa(m, meta) for lv, m in usable.items()}
    sp_mats = {lv: m for lv, m in sp_mats.items() if not m.empty}
    sp_res = pd.concat([
        enrich_total(m, sp_sg, sp_ref, lv, ko_desc if lv == "KO" else None)
        for lv, m in sp_mats.items()])
    sp_res.to_csv(os.path.join(outdir, "eggnog_enrichment_species_level.csv"),
                  index=False)
    sp_sig = sp_res[sp_res.p_adj < 0.05]
    print(f"\n=== [主检验·物种级] eggnog p_adj<0.05: {len(sp_sig)} 个特征 "
          f"(n={len(sp_sg)} vs {len(sp_ref)} 种) ===")
    print(sp_sig.head(20).to_string())
    # 属内 Fisher: 只喂种级矩阵 -> 其他4属各仅1种, min_sg=2 自动排除,
    # 仅 Photobacterium (2种) 检验
    enrich_genus2(sp_meta, sp_mats, min_sg, min_ref).to_csv(
        os.path.join(outdir, "eggnog_enrichment_genus_species_level.csv"),
        index=False)
    for lv, m in sp_mats.items():
        sf = sp_sig.loc[sp_sig.level == lv, "feature"].tolist()
        if sf:
            genus_contribution(m, sf, sp_meta, sp_ref, outdir,
                               f"eggnog_{lv.lower()}_ref_genus_contribution_species.csv")
            mag_consistency(mats[lv], meta, sf, outdir,
                            f"eggnog_{lv.lower()}_mag_consistency.csv")
    # 物种级丰富度 MWU (每个 level 各一次; OLS n=6 不可行, 不做)
    rdf = pd.DataFrame({f"n_{lv.lower()}_families": m.gt(0).sum(axis=1)}).join(
        sp_meta.set_index("genome")[["group"]], how="inner")
    s_ = rdf.group == "seagrass_MAG"
    u, p = mannwhitneyu(rdf.loc[s_, f"n_{lv.lower()}_families"],
                        rdf.loc[~s_, f"n_{lv.lower()}_families"],
                        alternative="two-sided")
    print(f"[物种级Richness:{lv}] median sg={rdf.loc[s_, f'n_{lv.lower()}_families'].median()} "
          f"vs ref={rdf.loc[~s_, f'n_{lv.lower()}_families'].median()}, MWU p={p:.4g}")

    res = pd.concat([enrich_total(m, sg_ids, ref_ids, lv, ko_desc if lv == "KO" else None)
                     for lv, m in usable.items()])
    res.to_csv(os.path.join(outdir, "eggnog_enrichment_all_mag_level_sens.csv"),
               index=False)
    sig = res[res.p_adj < 0.05]
    print(f"eggnog p_adj<0.05 (MAG 级): {len(sig)} 个特征")
    print(sig.head(20).to_string())
    enrich_genus2(meta, usable, min_sg, min_ref).to_csv(
        os.path.join(outdir, "eggnog_enrichment_genus_mag_level_sens.csv"),
        index=False)
    focal_set = set(sg_ids) | set(ref_ids)
    for lv, m in usable.items():
        rm_mat = m.loc[m.index.isin(focal_set)]
        sf = sig.loc[sig.level == lv, "feature"].tolist()
        if sf:
            genus_contribution(m, sf, meta, ref_ids, outdir,
                               f"eggnog_{lv.lower()}_ref_genus_contribution.csv")
        richness_models(rm_mat, meta, outdir, f"eggnog_{lv.lower()}",
                        f"n_{lv.lower()}_families")
        # 注释率调整的敏感性 OLS (每个 level 各一份)
        rdf = pd.DataFrame(
            {f"n_{lv.lower()}_families": rm_mat.gt(0).sum(axis=1)}
        ).join(meta.set_index("genome")[
            ["group", "genome_size_Mb", "completeness"]], how="inner")
        if len(qc):
            rdf = rdf.join(qc.set_index("genome")[[f"{lv}_rate"]], how="inner")
        rdf = rdf.dropna(subset=["group"])
        rdf = rdf[rdf["group"].isin(FOCAL_GROUPS)]
        ols_group_effect(rdf, f"n_{lv.lower()}_families", outdir,
                         f"eggnog_{lv.lower()}_richness_model_qcadj.txt",
                         extra_cov=[f"{lv}_rate"])
    # CAZy 旧版文件名 (兼容绘图脚本)
    if "CAZy" in usable:
        m = usable["CAZy"]
        res[res.level == "CAZy"].rename(columns={"feature": "family"}) \
            .to_csv(os.path.join(outdir, "cazy_enrichment.csv"), index=False)
        bygen = enrich_genus2(meta, {"CAZy": m}, min_sg, min_ref)
        bygen.rename(columns={"feature": "family"}) \
            .to_csv(os.path.join(outdir, "cazy_enrichment_by_genus.csv"), index=False)
        sf = sig.loc[sig.level == "CAZy", "feature"].tolist()
        if sf:
            genus_contribution(m, sf, meta, ref_ids, outdir,
                               "ref_side_genus_contribution.csv",
                               feat_col="family", pb_alert=False)
    print("eggnog 完成")

# ================= RGI =================
def parse_rgi_one(task):
    g, txts = task; recs = []
    for f in txts:
        try:
            df = pd.read_csv(f, sep="\t", keep_default_na=False, dtype=str)
        except Exception as e:
            print(f"[警告] 读取失败 {f}: {e}"); continue
        if "Cut_Off" not in df.columns:
            continue
        for _, r in df.iterrows():
            cut = r["Cut_Off"].strip()
            if cut not in ("Perfect", "Strict", "Loose"):
                continue
            recs.append({"genome": g, "cut": cut,
                         "family": r.get("AMR Gene Family", ""),
                         "classes": [c.strip() for c in
                                     r.get("Drug Class", "").split(";") if c.strip()]})
    return recs

def run_rgi(rgi_dir, outdir, meta, sg_ids, ref_ids, threads, min_sg, min_ref):
    all_genomes = set(meta["genome"])
    key2gen = {norm(x): x for x in all_genomes}   # 规范化匹配
    tasks = []
    for d in sorted(glob.glob(os.path.join(rgi_dir, "*"))):
        if not os.path.isdir(d):
            continue
        g = os.path.basename(d)
        if norm(g) not in key2gen:
            print(f"[警告] RGI 目录 {g} 不在 metadata, 跳过"); continue
        g = key2gen[norm(g)]
        txts = glob.glob(os.path.join(d, "*.txt"))
        if txts:
            tasks.append((g, txts))
    print(f"\n===== RGI: {len(tasks)} 个基因组, {threads} 进程 =====")
    if not tasks:
        print("[跳过] 无可用目录"); return
    with ProcessPoolExecutor(max_workers=threads) as ex:
        hits = pd.DataFrame([r for rs in ex.map(parse_rgi_one, tasks) for r in rs])
    if hits.empty:
        print("[警告] 无命中, 输出空表"); return
    qc = hits.groupby(["genome","cut"]).size().unstack(fill_value=0)
    for c in ("Perfect","Strict","Loose"):
        if c not in qc.columns:
            qc[c] = 0
    qc["n_ps"] = qc["Perfect"] + qc["Strict"]
    qc = qc.reindex(meta["genome"]).fillna(0).join(meta.set_index("genome"))
    qc = qc[qc["group"].isin(FOCAL_GROUPS)]
    qc.to_csv(os.path.join(outdir, "rgi_amr_per_genome.csv"))
    sg = qc["group"] == "seagrass_MAG"
    u, p = mannwhitneyu(qc.loc[sg,"n_ps"], qc.loc[~sg,"n_ps"],
                        alternative="two-sided")
    print(f"[Richness:rgi] n_ps: 海草中位 {qc.loc[sg,'n_ps'].median()} vs "
          f"参考 {qc.loc[~sg,'n_ps'].median()}, MWU p={p:.4g}")
    ols_group_effect(qc, "n_ps", outdir,
                     "rgi_richness_model_mag_level_descriptive.txt")
    ps = hits[hits["cut"].isin(["Perfect","Strict"])]
    def make_pa(col):
        recs = {}
        for _, r in ps.iterrows():
            items = r[col] if isinstance(r[col], list) else [r[col]]
            for it in items:
                recs.setdefault(r["genome"], set()).add(it)
        return make_matrix(recs, meta["genome"])
    mats = {"family": make_pa("family"), "drug_class": make_pa("classes")}
    for lv, m in mats.items():
        if not m.empty:
            m.to_csv(os.path.join(outdir, f"rgi_{lv}_presence_absence.csv"))
    usable = {lv: m for lv, m in mats.items() if not m.empty}
    if not usable:
        print("[提示] 无 Perfect/Strict 命中"); return

    # ========== 物种级主检验 (防同种多 MAG 伪重复) ==========
    sp_meta = species_meta(meta)
    sp_sg = sp_meta.loc[sp_meta.group == "seagrass_MAG", "genome"].tolist()
    sp_ref = sp_meta.loc[sp_meta.group == "ref", "genome"].tolist()
    sp_mats = {lv: agg_pa(m, meta) for lv, m in usable.items()}
    sp_mats = {lv: m for lv, m in sp_mats.items() if not m.empty}
    sp_total = pd.concat([enrich_total(m, sp_sg, sp_ref, lv)
                          for lv, m in sp_mats.items()])
    sp_total.to_csv(os.path.join(outdir, "rgi_enrichment_species_level.csv"),
                    index=False)
    sp_sig = sp_total[sp_total.p_adj < 0.05]
    print(f"=== [主检验·物种级] RGI p_adj<0.05: {len(sp_sig)} 个 ===")
    if len(sp_sig):
        print(sp_sig.to_string())
    enrich_genus2(sp_meta, sp_mats, min_sg, min_ref).to_csv(
        os.path.join(outdir, "rgi_enrichment_genus_species_level.csv"), index=False)
    for lv, m in sp_mats.items():
        sf = sp_sig.loc[sp_sig.level == lv, "feature"].tolist()
        if sf:
            genus_contribution(m, sf, sp_meta, sp_ref, outdir,
                               f"rgi_{lv}_ref_genus_contribution_species.csv")
            mag_consistency(mats[lv], meta, sf, outdir,
                            f"rgi_{lv}_mag_consistency.csv")
    # ARG load 物种级 MWU (按种均值)
    nps_sp = agg_mean_cont(qc[["n_ps"]].rename_axis("genome"), meta).join(
        sp_meta.set_index("genome")[["group"]], how="inner")
    s_ = nps_sp.group == "seagrass_MAG"
    u, p = mannwhitneyu(nps_sp.loc[s_, "n_ps"], nps_sp.loc[~s_, "n_ps"],
                        alternative="two-sided")
    print(f"[物种级 ARG load] median sg={nps_sp.loc[s_,'n_ps'].median():.1f} "
          f"vs ref={nps_sp.loc[~s_,'n_ps'].median():.1f}, MWU p={p:.4g}")

    total = pd.concat([enrich_total(m, sg_ids, ref_ids, lv)
                       for lv, m in usable.items()])
    total.to_csv(os.path.join(outdir, "rgi_enrichment_all_mag_level_sens.csv"),
                 index=False)
    sig = total[total.p_adj < 0.05]
    print(f"RGI p_adj<0.05 (MAG 级): {len(sig)} 个特征")
    if len(sig):
        print(sig.to_string())
    enrich_genus2(meta, usable, min_sg, min_ref).to_csv(
        os.path.join(outdir, "rgi_enrichment_genus_mag_level_sens.csv"), index=False)
    for lv, m in usable.items():
        sf = sig.loc[sig.level == lv, "feature"].tolist()
        if sf:
            genus_contribution(m, sf, meta, ref_ids, outdir,
                               f"rgi_{lv}_ref_genus_contribution.csv")
    print("RGI 完成")

# ================= BGC =================
def parse_types(s):
    if pd.isna(s) or s == "none":
        return {}
    return {t.split(":")[0]: 1 for t in s.split(";")}

def run_bgc(outdir, meta, sg_ids, ref_ids, focal_genera,
            min_sg, min_ref, mag_min_contigs, key_types):
    need = ["role", "BGC_per_Mb", "filtered_BGC_per_Mb", "filtered_BGC_norm_comp",
            "BGC_types", "filtered_BGC_types", "contigs", "genome_size_Mb",
            "completeness"]
    miss = [c for c in need if c not in meta.columns]
    if miss:
        print(f"[跳过] metadata 缺少 BGC 列: {miss}"); return
    print("\n===== BGC: 物种级主检验 + MAG级敏感性 =====")
    focal = meta[meta["role"] == "focal"].copy()
    # 防御: BGC 模块内重算 focal 侧分组, 确保与 role=="focal" 严格一致
    sg_ids = focal.loc[focal["group"] == "seagrass_MAG", "genome"].tolist()
    ref_ids = focal.loc[focal["group"] == "ref", "genome"].tolist()
    focal["is_seagrass"] = focal["group"] == "seagrass_MAG"
    if len(sg_ids) + len(ref_ids) != len(focal):
        dropped = len(focal) - len(sg_ids) - len(ref_ids)
        print(f"[警告] focal 中有 {dropped} 个基因组 group 不是 seagrass_MAG/ref, "
              f"已从比较中排除")
    print(f"[INFO] focal {len(focal)}: 海草 {focal['is_seagrass'].sum()}, "
          f"参考 {(~focal['is_seagrass']).sum()}")
    # ---------- 物种级主检验准备 ----------
    sp_meta = species_meta(meta)
    sp_sg = sp_meta.loc[sp_meta.group == "seagrass_MAG", "genome"].tolist()
    sp_ref = sp_meta.loc[sp_meta.group == "ref", "genome"].tolist()
    METRICS = ["BGC_per_Mb", "filtered_BGC_per_Mb", "filtered_BGC_norm_comp"]
    # 类型矩阵 (MAG 级, index=genome)
    tt = (focal["BGC_types"].apply(parse_types).apply(pd.Series)
          .fillna(0).astype(int)); tt.index = focal["genome"]
    tf = (focal["filtered_BGC_types"].apply(parse_types).apply(pd.Series)
          .fillna(0).astype(int)); tf.index = focal["genome"]
    # 物种级聚合: 密度取均值, 0/1 类型取 OR
    dens_sp = agg_mean_cont(focal.set_index("genome")[METRICS], meta)
    tt_sp = agg_pa(tt, meta)
    tf_sp = agg_pa(tf, meta)
    # 构造物种级 focal 表 (index=物种名, 统一用 group 列)
    sp_focal = sp_meta.set_index("genome").copy()
    for c in METRICS:
        sp_focal.loc[dens_sp.index, c] = dens_sp[c]
    sp_focal["n_types"] = tt_sp.sum(axis=1)
    is_sg_sp = sp_focal["group"] == "seagrass_MAG"

    # ---------- 1a. 丰度 Wilcoxon: 物种级 global + genus; MAG级 MAGonly 敏感性 ----------
    def wx(s, r):
        out = []
        if len(s) >= 2 and len(r) >= 2:
            for mt in METRICS + ["n_types"]:
                u, p = mannwhitneyu(s[mt], r[mt], alternative="two-sided")
                out.append(dict(metric=mt, n_sg=len(s), n_ref=len(r),
                                median_sg=round(s[mt].median(), 3),
                                median_ref=round(r[mt].median(), 3),
                                p=round(p, 4)))
        return out
    rows = [dict(scope="global_species_level", genus="ALL", **r)
            for r in wx(sp_focal[is_sg_sp], sp_focal[~is_sg_sp])]
    has_env = "env_class" in sp_focal.columns
    for g in focal_genera:
        # 种级属内: 仅 Photobacterium (2种) 能过 len>=2
        sub = sp_focal[sp_focal["genus"] == g]
        rows += [dict(scope="genus_species_level", genus=g, **r)
                 for r in wx(sub[sub.group == "seagrass_MAG"],
                             sub[sub.group == "ref"])]
        if has_env:
            # 属内敏感性: 剔除 extreme 环境参考
            sub_r = sub[(sub.group == "ref") & (sub.env_class != "extreme")]
            rows += [dict(scope="genus_sens_species_level", genus=g, **r)
                     for r in wx(sub[sub.group == "seagrass_MAG"], sub_r)]
    # MAG 级敏感性: 仅保留 global_MAGonly 一层
    mag = focal[focal["is_seagrass"] | (focal["contigs"] > mag_min_contigs)].copy()
    mag_sg = mag["is_seagrass"]
    mag["n_types"] = tt.sum(axis=1).reindex(mag["genome"]).values
    rows += [dict(scope="global_MAGonly_sens", genus="ALL", **r)
             for r in wx(mag[mag_sg], mag[~mag_sg])]
    comp = pd.DataFrame(rows)
    comp["p_adj"] = comp.groupby("scope")["p"] \
        .transform(lambda s: multipletests(s, method="fdr_bh")[1]).round(4)
    comp.to_csv(os.path.join(outdir, "genus_comparison.csv"), index=False)
    print("=== BGC 丰度 Wilcoxon (物种级主检验 + MAG级MAGonly敏感性) ===")
    print(comp.to_string(index=False))

    # ---------- 1c. 类型 Fisher: 物种级主检验 + MAG级敏感性 ----------
    enr_all = enrich_total(tt_sp, sp_sg, sp_ref, "BGC_type")
    enr_all.to_csv(os.path.join(outdir, "type_enrichment_all.csv"), index=False)
    # 主口径, 文件名不变
    enrich_genus2(sp_meta, {"BGC_type": tt_sp}, min_sg, min_ref).to_csv(
        os.path.join(outdir, "type_enrichment_by_genus.csv"), index=False)
    # 仅 Photobacterium 会进
    # MAG 级原结果 -> 敏感性
    enrich_total(tt, sg_ids, ref_ids, "BGC_type") \
        .to_csv(os.path.join(outdir, "type_enrichment_all_mag_level_sens.csv"),
                index=False)
    enrich_genus2(meta, {"BGC_type": tt}, min_sg, min_ref) \
        .to_csv(os.path.join(outdir, "type_enrichment_by_genus_mag_level_sens.csv"),
                index=False)
    # filtered 保守口径: 物种级也做一份 (cost 低, 保留双口径)
    enr_all_f = enrich_total(tf_sp, sp_sg, sp_ref, "BGC_type_filtered")
    enr_all_f.to_csv(os.path.join(outdir, "type_enrichment_filtered_species.csv"),
                     index=False)
    print("\n=== 类型富集 [物种级主检验] (FDR<0.05) ===")
    print(enr_all.query("p_adj < 0.05").to_string(index=False))

    # ---------- 1d. 丰富度 MWU (物种级, 无 OLS) + edge 诊断 ----------
    s_ = is_sg_sp
    for mt in ("n_types", "BGC_per_Mb"):
        u, p = mannwhitneyu(sp_focal.loc[s_, mt], sp_focal.loc[~s_, mt],
                            alternative="two-sided")
        print(f"[物种级 {mt}] median sg={sp_focal.loc[s_, mt].median():.2f} "
              f"vs ref={sp_focal.loc[~s_, mt].median():.2f}, MWU p={p:.4g}")
    # MAG 级 OLS 保留为描述性输出 (明确标注, 不作推断)
    rd = focal[["genome", "group", "genus", "genome_size_Mb", "completeness",
                "BGC_per_Mb"]].set_index("genome")
    rd["n_types"] = tt.sum(axis=1)
    rd.to_csv(os.path.join(outdir, "bgc_richness.csv"))
    ols_group_effect(rd, "n_types", outdir,
                     "bgc_types_richness_model_mag_level_descriptive.txt")
    ols_group_effect(rd, "BGC_per_Mb", outdir,
                     "bgc_abundance_model_mag_level_descriptive.txt")
    if "contig_edge_BGC" in focal.columns and "total_BGC" in focal.columns:
        focal["edge_frac"] = focal["contig_edge_BGC"] / focal["total_BGC"].clip(lower=1)
        print("=== edge region 占比 (MAG级, 质量诊断) ===")
        print(focal.groupby("is_seagrass")["edge_frac"].mean().round(3).to_string())

    # ---------- 1e. 显著类型的属贡献 + MAG一致性 (均基于物种级) ----------
    sig_t = enr_all.query("p_adj < 0.05")["feature"].tolist()
    if sig_t:
        genus_contribution(tt_sp, sig_t, sp_meta, sp_ref, outdir,
                           "type_ref_genus_contribution.csv")  # 主口径文件名不变
        mag_consistency(tt, meta, sig_t, outdir, "type_mag_consistency.csv")

    # ---------- 1f. 关键类型携带者明细 (MAG 级, 保留) ----------
    key_present = [t for t in key_types if t in tt.columns]
    detail = []
    fmeta = focal.set_index("genome")
    for t in key_present:
        for gname in tt.index[tt[t] == 1]:
            r = fmeta.loc[gname]
            detail.append(dict(bgc_type=t, genome=gname, genus=r["genus"],
                               is_seagrass=r["is_seagrass"]))
    pd.DataFrame(detail).to_csv(os.path.join(outdir, "key_type_carriers.csv"),
                                index=False)
    print(f"[INFO] 关键类型携带者明细 -> key_type_carriers.csv ({key_present})")
    print("BGC 完成")

# ================= 主入口 =================
def main():
    ap = argparse.ArgumentParser(
        description="eggnog/RGI/BGC 统一分析 v3.6 (focal 口径统一 + bin→MAG 术语统一版)",
        epilog=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--type", choices=["eggnog","rgi","bgc","all"], default="all")
    ap.add_argument("--eggnog-dir", default=None)
    ap.add_argument("--rgi-dir", default=None)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--meta", required=True)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--focal-genera",
                    default="GCA-2746365,JABDPF01,Sva-25,SZUA-186,Photobacterium",
                    help="BGC 属内比较的属列表, 逗号分隔")
    ap.add_argument("--min-genus-sg", type=int, default=2,
                    help="属内检验最少海草基因组数 (默认2, 统一口径)")
    ap.add_argument("--min-genus-ref", type=int, default=2,
                    help="属内检验最少参考基因组数 (默认2, 统一口径)")
    ap.add_argument("--mag-min-contigs", type=int, default=10,
                    help="global_MAGonly 层参考基因组的 contigs 阈值")
    ap.add_argument("--key-bgc-types",
                    default="hydrogen-cyanide,phosphonate,NRPS,transAT-PKS,"
                            "thioamitides,terpene-precursor",
                    help="输出携带者明细的 BGC 类型")
    args = ap.parse_args()
    if args.type in ("eggnog","all") and not args.eggnog_dir:
        ap.error("--type 含 eggnog 时必须给 --eggnog-dir")
    if args.type in ("rgi","all") and not args.rgi_dir:
        ap.error("--type 含 rgi 时必须给 --rgi-dir")
    os.makedirs(args.outdir, exist_ok=True)
    meta, sg_ids, ref_ids = load_groups(args.meta)
    check_species_key(meta)
    fg = [x.strip() for x in args.focal_genera.split(",") if x.strip()]
    kt = [x.strip() for x in args.key_bgc_types.split(",") if x.strip()]
    if args.type in ("eggnog","all"):
        run_eggnog(args.eggnog_dir, args.outdir, meta, sg_ids, ref_ids,
                   args.threads, args.min_genus_sg, args.min_genus_ref)
    if args.type in ("rgi","all"):
        run_rgi(args.rgi_dir, args.outdir, meta, sg_ids, ref_ids,
                args.threads, args.min_genus_sg, args.min_genus_ref)
    if args.type in ("bgc","all"):
        run_bgc(args.outdir, meta, sg_ids, ref_ids, fg,
                args.min_genus_sg, args.min_genus_ref, args.mag_min_contigs, kt)
    print("\n全部完成 ->", args.outdir)

if __name__ == "__main__":
    main()
