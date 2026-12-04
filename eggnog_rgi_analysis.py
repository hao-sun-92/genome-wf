#!/usr/bin/env python3
"""功能注释富集分析: eggnog (KO/CAZy/COG) + RGI (AMR Family/DrugClass) 统一框架

用法:
  # 只跑 eggnog
  python eggnog_rgi_analysis.py --type eggnog --eggnog-dir results/04_eggnog \
      --outdir results/functional --meta main_metadata.csv --threads 16

  # 只跑 RGI
  python eggnog_rgi_analysis.py --type rgi --rgi-dir results/05_rgi \
      --outdir results/functional --meta main_metadata.csv --threads 8

  # 两个都跑
  python eggnog_rgi_analysis.py --type all --eggnog-dir results/04_eggnog \
      --rgi-dir results/05_rgi --outdir results/functional --meta main_metadata.csv
"""
import argparse, glob, os, sys
import pandas as pd
from scipy.stats import fisher_exact
from concurrent.futures import ProcessPoolExecutor

# ================= 公共部分 =================

def bh(p):
    p = pd.Series(p); n = len(p)
    if n == 0:
        return p
    order = p.sort_values().index
    adj = p[order].cummax() * n / pd.Series(range(1, n + 1), index=order)
    return adj.reindex(p.index).clip(upper=1.0)

def fisher_p(sg_pos, sg_n, ref_pos, ref_n):
    _, p = fisher_exact([[sg_pos, sg_n - sg_pos], [ref_pos, ref_n - ref_pos]])
    return p

def load_groups(meta_csv):
    meta = pd.read_csv(meta_csv)
    for col in ("genome", "group", "genus"):
        if col not in meta.columns:
            raise SystemExit(f"[错误] metadata 缺少列 {col}")
    sg_ids  = meta.loc[meta["group"] == "seagrass_MAG", "genome"].tolist()
    ref_ids = meta.loc[meta["group"] == "ref", "genome"].tolist()   # outgroup 不进检验
    print(f"分组: 海草 {len(sg_ids)} vs 参考 {len(ref_ids)} (outgroup 已排除)")
    return meta, sg_ids, ref_ids

def make_matrix(rec, genome_order):
    """rec: {genome: set(features)} -> 行=基因组, 列=特征 的 0/1 矩阵"""
    if not rec:
        return pd.DataFrame()
    feats = sorted(set().union(*rec.values()))
    m = pd.DataFrame(0, index=list(genome_order), columns=feats)
    for g, feats_in_g in rec.items():
        if g in m.index:                # 不在 metadata 的基因组自动丢弃
            for i in feats_in_g:
                m.loc[g, i] = 1
    return m

def enrich_total(m, sg_ids, ref_ids, level, desc=None):
    """total scope: 海草 vs 参考"""
    if m.empty or not len(m.columns):
        return pd.DataFrame(columns=["level", "feature", "sg_n", "sg_pos",
                                     "ref_n", "ref_pos", "p", "description", "p_adj"])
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

def enrich_genus(meta, matrices, min_n):
    """属内 scope: 属内海草 vs 属内参考; matrices = {level: matrix}"""
    out = []
    for gen, sub in meta.groupby("genus"):
        s_sg  = sub.loc[sub["group"] == "seagrass_MAG", "genome"].tolist()
        s_ref = sub.loc[sub["group"] == "ref", "genome"].tolist()
        if len(s_sg) < min_n or not s_ref:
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
        return pd.DataFrame(columns=["genus", "level", "feature", "sg_n",
                                     "sg_pos", "ref_n", "ref_pos", "p", "p_adj"])                            	
    d = pd.DataFrame(out); d["p_adj"] = bh(d["p"])
    return d

# ================= eggnog 解析 =================

def parse_eggnog_one(f):
    # 1) 手动定位 "#query" 表头行(emapper 的列名行)
    skip = 0
    header = None
    with open(f) as fh:
        for line in fh:
            if line.startswith("#query"):
                header = line.lstrip("#").rstrip("\n").split("\t")
                break
            skip += 1
    if header is None:
        return {"genome": os.path.basename(f), "error": "no #query header"}
    # 2) 从表头行之后读数据
    df = pd.read_csv(f, sep="\t", skiprows=skip + 1, header=None,
                     names=header, dtype=str).fillna("-")
    # 3) 缺列检查(不同 emapper 版本列名有差异)
    need = {"KEGG_ko": "ko", "COG_category": "cog", "CAZy": "cazy"}
    have = {k: (k in df.columns) for k in need}
    kos = (df["KEGG_ko"].map(lambda s: {x.strip()[3:] for x in str(s).split(",")
                                       if x.strip().startswith("ko:K")})
           if have["KEGG_ko"] else pd.Series([set()] * len(df)))
    cogs = (df["COG_category"].map(lambda s: set(str(s).strip()) - {"-"})
            if have["COG_category"] else pd.Series([set()] * len(df)))
    caz = (df["CAZy"].map(lambda s: {x.strip() for x in str(s).split(",")
                                    if x.strip() not in ("", "-")})
           if have["CAZy"] else pd.Series([set()] * len(df)))
    desc_col = "Description" if "Description" in df.columns else None
    desc = {}
    if desc_col:
        for ko, d in zip(kos, df[desc_col]):
            for k in ko:
                if k not in desc or (desc[k] == "-" and d != "-"):
                    desc[k] = d
    return {"genome": os.path.basename(f).replace(".emapper.annotations", ""),
            "KO":  set().union(*kos)  if len(kos)  else set(),
            "CAZy": set().union(*caz)  if len(caz)  else set(),
            "COG": set().union(*cogs) if len(cogs) else set(),
            "qc": {"genome": os.path.basename(f).replace(".emapper.annotations", ""),
                   "n_proteins": len(df),
                   "n_with_KO": sum(kos.map(bool)),
                   "n_with_COG": sum(cogs.map(bool)),
                   "n_with_CAZy": sum(caz.map(bool)),
                   **{f"col_{k}": v for k, v in have.items()}},
            "desc": desc}

def run_eggnog(egg_dir, outdir, meta, sg_ids, ref_ids, threads, min_genus_n):
    files = sorted(glob.glob(os.path.join(egg_dir, "**", "*.emapper.annotations"),
                             recursive=True))
    if not files:
        print(f"[跳过] {egg_dir} 下没有 *.emapper.annotations")
        return
    print(f"\n===== eggnog: {len(files)} 个文件, {threads} 进程 =====")
    with ProcessPoolExecutor(max_workers=threads) as ex:
        results = list(ex.map(parse_eggnog_one, files))
    
    bad = [r["genome"] for r in results if "error" in r]
    if bad:
        print(f"[警告] {len(bad)} 个文件解析失败: {bad}")
    results = [r for r in results if "error" not in r]
    dups = [g for g in set(r["genome"] for r in results)
            if sum(1 for r in results if r["genome"] == g) > 1]
    if dups:
        print(f"[警告] 基因组重名(将只保留一份): {dups}")
        seen, keep = set(), []
        for r in results:
            if r["genome"] not in seen:
                seen.add(r["genome"]); keep.append(r)
        results = keep

    levels = {lv: {r["genome"]: r[lv] for r in results} for lv in ("KO", "CAZy", "COG")}
    ko_desc = {}
    for r in results:
        for k, d in r["desc"].items():
            if k not in ko_desc or (ko_desc[k] == "-" and d != "-"):
                ko_desc[k] = d

    # 注释率 QC
    qc = pd.DataFrame([r["qc"] for r in results])
    qc["KO_rate"] = qc["n_with_KO"] / qc["n_proteins"]
    qc.to_csv(os.path.join(outdir, "eggnog_annotation_qc.csv"), index=False)
    print("注释率中位数: KO %.2f, COG %.2f" % (
        qc.KO_rate.median(), (qc.n_with_COG / qc.n_proteins).median()))

    # 矩阵
    mats = {lv: make_matrix(rec, meta["genome"]) for lv, rec in levels.items()}
    for lv, m in mats.items():
        if m.empty:
            print(f"[警告] {lv} 矩阵为空")
            continue
        rowsum = m.sum(axis=1)
        n_zero_rows = int((rowsum == 0).sum())
        print(f"[校验] {lv} 矩阵 {m.shape[0]}基因组 × {m.shape[1]}特征, "
              f"总1值={int(m.values.sum())}, 全零行={n_zero_rows}")
        if m.values.sum() == 0:
            raise SystemExit(f"[错误] {lv} 矩阵全零, 中止 (检查 rec->矩阵逻辑)")
    mats["KO"].to_csv(os.path.join(outdir, "eggnog_ko_presence_absence.csv"))
    mats["COG"].to_csv(os.path.join(outdir, "eggnog_cog_presence_absence.csv"))
    mats["CAZy"].to_csv(os.path.join(outdir, "eggnog_cazy_presence_absence.csv"))

    # 富集: total + 属内
    res = pd.concat([enrich_total(mats["KO"], sg_ids, ref_ids, "KO", ko_desc),
                     enrich_total(mats["CAZy"], sg_ids, ref_ids, "CAZy"),
                     enrich_total(mats["COG"], sg_ids, ref_ids, "COG_category")])
    res.to_csv(os.path.join(outdir, "eggnog_enrichment_all.csv"), index=False)
    sig = res[res.p_adj < 0.05]
    print(f"eggnog p_adj<0.05: {len(sig)} 个特征")
    print(sig.head(20).to_string())
    enrich_genus(meta, mats, min_genus_n
                 ).to_csv(os.path.join(outdir, "eggnog_enrichment_genus.csv"), index=False)
    print("eggnog 完成")

# ================= RGI 解析 =================

def parse_rgi_one(task):
    """task = (基因组名, [txt 路径]) -> 行记录列表"""
    g, txts = task
    recs = []
    for f in txts:
        try:
            df = pd.read_csv(f, sep="\t", keep_default_na=False, dtype=str)
        except Exception as e:
            print(f"[警告] 读取失败 {f}: {e}")
            continue
        if "Cut_Off" not in df.columns:
            print(f"[警告] {f} 无 Cut_Off 列, 实际列前8个: {list(df.columns)[:8]}")
            continue
        for _, r in df.iterrows():
            cut = r["Cut_Off"].strip()
            if cut not in ("Perfect", "Strict", "Loose"):
                continue                      # 空值/格式异常行直接跳过
            recs.append({"genome": g, "cut": cut,
                         "family": r.get("AMR Gene Family", ""),
                         "classes": [c.strip() for c in r.get("Drug Class", "").split(";")
                                     if c.strip()],
                         "aro": r.get("Best_Hit_ARO", "")})
    return recs

def run_rgi(rgi_dir, outdir, meta, sg_ids, ref_ids, threads):
    tasks = []
    all_genomes = set(meta["genome"])
    for d in sorted(glob.glob(os.path.join(rgi_dir, "*"))):
        if not os.path.isdir(d):
            continue
        g = os.path.basename(d)
        if g not in all_genomes:
            print(f"[警告] RGI 目录 {g} 不在 metadata, 跳过")
            continue
        txts = glob.glob(os.path.join(d, "*.txt"))
        if txts:
            tasks.append((g, txts))
    print(f"\n===== RGI: {len(tasks)} 个基因组, {threads} 进程 =====")
    if not tasks:
        print(f"[跳过] {rgi_dir} 下没有可用的基因组目录")
        return
    with ProcessPoolExecutor(max_workers=threads) as ex:
        hits = pd.DataFrame([r for recs in ex.map(parse_rgi_one, tasks) for r in recs])
    if hits.empty or "genome" not in hits.columns:
        print("[警告] 没有解析到任何 RGI 命中 (看上方警告定位文件格式问题), 输出空表")
        pd.DataFrame(columns=["level", "feature", "sg_n", "sg_pos",
                              "ref_n", "ref_pos", "p", "description", "p_adj"]
                     ).to_csv(os.path.join(outdir, "rgi_enrichment_all.csv"), index=False)
        print("RGI 完成")
        return
    print(f"共读取 {hits['genome'].nunique()} 个基因组的命中, "
          f"总命中行 {len(hits)}, Cut_Off 分布: "
          f"{hits['cut'].value_counts().to_dict()}")

    # 载荷 QC (零命中基因组补齐)
    qc = hits.groupby(["genome", "cut"]).size().unstack(fill_value=0)
    for c in ("Perfect", "Strict", "Loose"):
        if c not in qc.columns:
            qc[c] = 0
    qc["n_ps"] = qc["Perfect"] + qc["Strict"]
    qc = qc.reindex(meta["genome"]).fillna(0).join(meta.set_index("genome"))
    qc["AMR_per_Mb"]    = qc["n_ps"] / qc["genome_size_Mb"]
    qc["AMR_norm_comp"] = qc["n_ps"] / (qc["genome_size_Mb"] * qc["completeness"] / 100)
    qc.to_csv(os.path.join(outdir, "rgi_amr_per_genome.csv"))
    sg_med = qc.loc[qc["group"] == "seagrass_MAG", "n_ps"].median()
    rf_med = qc.loc[qc["group"] == "ref", "n_ps"].median()
    print(f"QC: Perfect+Strict 总数 = {int(qc['n_ps'].sum())}; "
          f"海草中位数 = {sg_med}, 参考中位数 = {rf_med}")
    if qc["n_ps"].sum() < 50:
        print("[提示] PS 命中过少, Family 富集功效有限, 解读以类别级为主")

    ps = hits[hits["cut"].isin(["Perfect", "Strict"])]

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
    if usable:
        total = pd.concat([enrich_total(m, sg_ids, ref_ids, lv)
                           for lv, m in usable.items()])
        sig = total[total.p_adj < 0.05]
        print(f"RGI p_adj<0.05: {len(sig)} 个特征")
        if len(sig):
            print(sig.to_string())
        enrich_genus(meta, usable, 2).to_csv(
            os.path.join(outdir, "rgi_enrichment_genus.csv"), index=False)
    else:
        print("[提示] 无 Perfect/Strict 命中, 富集表输出为空表")
        total = pd.DataFrame(columns=["level", "feature", "sg_n", "sg_pos",
                                      "ref_n", "ref_pos", "p", "description", "p_adj"])
    total.to_csv(os.path.join(outdir, "rgi_enrichment_all.csv"), index=False)

    # 多重抗性谱宽
    if len(ps):
        ps_g = ps.groupby("genome")
        breadth = ps_g["classes"].apply(
            lambda x: len(set(c for lst in x for c in lst))).rename("n_drug_classes")
        famcnt = ps_g["family"].nunique().rename("n_families")
        (pd.concat([breadth, famcnt], axis=1)
           .reindex(meta["genome"]).fillna(0)
           .join(meta.set_index("genome"))
           .to_csv(os.path.join(outdir, "rgi_amr_breadth.csv")))
    print("RGI 完成")

# ================= 主入口 =================

def main():
    ap = argparse.ArgumentParser(
        description="eggnog/RGI 功能注释统一富集分析",
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    ap.add_argument("--type", choices=["eggnog", "rgi", "all"], default="all",
                    help="跑哪个注释 (默认 all, 缺哪部分自动跳过)")
    ap.add_argument("--eggnog-dir", default=None, help="emapper 输出目录 (*.emapper.annotations)")
    ap.add_argument("--rgi-dir", default=None, help="RGI 输出目录 (<基因组名>/*.txt)")
    ap.add_argument("--outdir", required=True, help="输出目录")
    ap.add_argument("--meta", required=True, help="main_metadata.csv 路径")
    ap.add_argument("--threads", type=int, default=8, help="并行解析进程数 (默认 8)")
    ap.add_argument("--min-genus-n", type=int, default=2,
                    help="属内 scope 的最小海草样本数 (默认 2)")
    args = ap.parse_args()

    if args.type in ("eggnog", "all") and not args.eggnog_dir:
        ap.error("--type 含 eggnog 时必须给 --eggnog-dir")
    if args.type in ("rgi", "all") and not args.rgi_dir:
        ap.error("--type 含 rgi 时必须给 --rgi-dir")

    os.makedirs(args.outdir, exist_ok=True)
    meta, sg_ids, ref_ids = load_groups(args.meta)

    if args.type in ("eggnog", "all"):
        run_eggnog(args.eggnog_dir, args.outdir, meta, sg_ids, ref_ids,
                   args.threads, args.min_genus_n)
    if args.type in ("rgi", "all"):
        run_rgi(args.rgi_dir, args.outdir, meta, sg_ids, ref_ids, args.threads)
    print("\n全部完成 ->", args.outdir)

if __name__ == "__main__":
    main()
