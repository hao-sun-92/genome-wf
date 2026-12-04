#!/usr/bin/env python3
"""
functional_analysis.py -- Unified analysis framework for eggnog (KO/CAZy/COG) + RGI + BGC
v3.6 (unified focal scope + bin→MAG terminology unification version)

[Statistical design]
Multiple MAGs of the same species constitute pseudo-replication, so all inferential tests use the [species] as the observation unit:
- The Species_Name column in metadata is the aggregation key (within focal, must be globally unique down to species;
  Photobacterium's 2 seagrass MAGs belong to two different species, and must be named separately)
- presence/absence (Fisher, richness): OR-merged by species (1 if any MAG carries it)
- Continuous quantities (BGC density, ARG load): averaged by species
- MAG-level results kept only as sensitivity/strain-consistency descriptions, not inferential

[Same-species isolate handling (v3.5)]
Photobacterium sp037389125 appears on both the seagrass side (SA2bin9) and the reference side
(MCCC 1A19761, ANI=95.09%). This isolate is marked role=outgroup in metadata and, together
with the 9 molecular-clock/outgroup genomes, is excluded from all comparisons.
Therefore no species spans both sides: MAG level 25 vs 123, species level 6 vs 123.

[Confounding control framework] (performed on the species-level matrix)
A) Taxon (genus) composition:
   - Within-genus stratified Fisher (both sides >= min_n, joint BH over genus x feature):
     at the species level only Photobacterium (2 seagrass MAG species) meets the threshold,
     the other 4 genera each have 1 species, auto-drop out of the within-genus test
   - Reference-side genus contribution decomposition + automatic Photobacterium>90% flagging (covers the other 4 genera)
B) Genome size/completeness: richness MWU (species level; no OLS -- n=6 is not feasible);
   MAG-level OLS kept as descriptive output (*_mag_level_descriptive.txt)
C) Annotation-rate between-group MWU (MAG-level QC, no independence concerns)

Usage:
# All
python functional_analysis.py --type all \
  --eggnog-dir results/04_eggnog --rgi-dir results/05_rgi \
  --outdir results/analysis_and_plot/functional --meta results/main_metadata.csv

# BGC only (only needs the BGC summary columns in metadata)
python functional_analysis.py --type bgc \
  --outdir results/analysis_and_plot/functional --meta results/main_metadata.csv

[Output files]
== Common ==
(none; check info printed to stdout: [check] Species-level units: seagrass 6 species + reference 123 species)

== eggnog ==
eggnog_annotation_qc.csv                    annotation-rate QC (MAG level)
eggnog_{ko,cazy,cog}_presence_absence.csv   0/1 matrices (MAG level, focal 148 rows only)
--- Species-level main tests ---
eggnog_enrichment_species_level.csv         global Fisher (species vs species, BH within layer)
eggnog_enrichment_genus_species_level.csv   within-genus Fisher (Photobacterium only)
eggnog_{level}_ref_genus_contribution_species.csv  reference-side genus contribution (species level)
eggnog_{level}_mag_consistency.csv          within-species MAG carry rates of significant features (descriptive)
--- MAG-level sensitivity (not inferential) ---
eggnog_enrichment_all_mag_level_sens.csv    global Fisher (MAG vs reference genomes, 25 vs 123)
eggnog_enrichment_genus_mag_level_sens.csv  within-genus stratification (MAG level)
eggnog_{level}_ref_genus_contribution.csv   reference-side genus contribution (MAG level)
eggnog_{level}_richness.csv / *_model.txt   richness MWU + OLS (MAG-level descriptive)
eggnog_{ko,cazy,cog}_richness_model_qcadj.txt  per-level OLS additionally controlling annotation rate
cazy_enrichment.csv etc.                    legacy CAZy file names (for plot compatibility)

== RGI ==
rgi_amr_per_genome.csv                      ARG load (MAG level)
rgi_{family,drug_class}_presence_absence.csv  0/1 matrices (MAG level)
--- Species-level main tests ---
rgi_enrichment_species_level.csv            global Fisher (species vs species)
rgi_enrichment_genus_species_level.csv      within-genus Fisher (Photobacterium only)
rgi_{level}_ref_genus_contribution_species.csv  reference-side genus contribution (species level)
rgi_{level}_mag_consistency.csv             within-species MAG carry rates (descriptive)
--- MAG-level sensitivity ---
rgi_enrichment_all_mag_level_sens.csv       global Fisher (MAG level, 25 vs 123)
rgi_enrichment_genus_mag_level_sens.csv     within-genus stratification (MAG level)
rgi_{level}_ref_genus_contribution.csv      reference-side genus contribution (MAG level)
rgi_richness_model_mag_level_descriptive.txt  n_ps OLS (MAG-level descriptive)

== BGC ==
genus_comparison.csv   abundance Wilcoxon, BH within scope groups:
                       global_species_level / genus_species_level /
                       genus_sens_species_level (main tests)
                       global_MAGonly_sens (MAG-level sensitivity)
--- Species-level main tests ---
type_enrichment_all.csv              type Fisher (species vs species) ← main-scope filename unchanged
type_enrichment_by_genus.csv         within-genus Fisher (Photobacterium only)
type_enrichment_filtered_species.csv filtered conservative scope (species level)
type_ref_genus_contribution.csv      reference-side genus contribution (species level)
type_mag_consistency.csv             within-species MAG carry rates of significant types (descriptive)
--- MAG-level sensitivity/descriptions ---
type_enrichment_all_mag_level_sens.csv       type Fisher (MAG level)
type_enrichment_by_genus_mag_level_sens.csv  within-genus Fisher (MAG level)
bgc_richness.csv                             within-species type richness details (MAG level)
bgc_types_richness_model_mag_level_descriptive.txt   OLS (MAG-level descriptive)
bgc_abundance_model_mag_level_descriptive.txt        OLS (MAG-level descriptive)
key_type_carriers.csv                        key-type carrier details (MAG level, kept)
edge diagnostics   printed to stdout (MAG-level quality diagnostics)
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

# ================= Common part =================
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
    """Pre-aggregation check: within focal, a species must not span both sides; reference-side species names must not repeat.
    (v3.5: meta already filtered to role=focal in load_groups; same-species isolate assigned to outgroup)"""
    d = meta[meta["role"] == "focal"]
    if d[SP_KEY].isna().any():
        raise SystemExit(f"[ERROR] Species_Name is empty for the following genomes: "
                         f"{d.loc[d[SP_KEY].isna(), 'genome'].tolist()}")
    cross = d.groupby(SP_KEY)["group"].nunique()
    bad = cross[cross > 1].index.tolist()
    if bad:
        raise SystemExit(f"[ERROR] The following species span the seagrass/reference sides: {bad}")
    dup = d[d["group"] == "ref"].duplicated(SP_KEY)
    if dup.any():
        raise SystemExit(f"[ERROR] Multiple rows for the same species on the reference side: {d.loc[dup, SP_KEY].unique()}")
    print(f"[check] Species-level units: seagrass {d.loc[d.group=='seagrass_MAG', SP_KEY].nunique()} species "
          f"+ reference {d.loc[d.group=='ref', SP_KEY].nunique()} species "
          f"(MAGs {len(d)}; same-species isolate MCCC 1A19761 assigned to outgroup)")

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
    """Read metadata and unify to the focal scope (core v3.5 change):
    rows with role!=focal (9 molecular-clock/outgroup genomes + same-species isolate MCCC 1A19761)
    are excluded here once; MAG-level and species-level analyses of all downstream eggnog/RGI/BGC modules share the 148."""
    meta = pd.read_csv(meta_csv)
    for col in ("genome", "group", "genus", "role"):
        if col not in meta.columns:
            raise SystemExit(f"[ERROR] metadata missing column {col}")
    meta = meta[meta["role"] == "focal"].reset_index(drop=True)
    sg_ids = meta.loc[meta["group"] == "seagrass_MAG", "genome"].tolist()
    ref_ids = meta.loc[meta["group"] == "ref", "genome"].tolist()
    print(f"Groups: seagrass {len(sg_ids)} vs reference {len(ref_ids)} "
          f"(role=focal, outgroups excluded)")
    return meta, sg_ids, ref_ids

def species_meta(meta, key=SP_KEY):
    """Species-level metadata: index renamed to genome (compatible with enrich_total/enrich_genus2/
    genus_contribution); size/completeness taken from the most complete MAG within each species"""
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
    """OR-merge the 0/1 matrix by species: 1 if any MAG carries it"""
    k = meta.set_index("genome")[key]
    common = [g for g in mat.index if g in k.index]
    if not common:
        return pd.DataFrame()
    out = mat.loc[common].groupby(k.loc[common]).max()
    out.index.name = "genome"
    return out

def agg_mean_cont(mat, meta, key=SP_KEY):
    """Average continuous quantities (BGC density etc.) by species"""
    k = meta.set_index("genome")[key]
    common = [g for g in mat.index if g in k.index]
    if not common:
        return pd.DataFrame()
    out = mat.loc[common].groupby(k.loc[common]).mean()
    out.index.name = "genome"
    return out

def mag_consistency(mat, meta, sig_feats, outdir, fname):
    """MAG-layer consistency: per significant feature, the carrying-MAG proportion within each species (descriptive)"""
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
    """Normalize matching: genome names derived from file names -> metadata genome"""
    key2gen = {norm(g): g for g in meta["genome"]}
    unres, keep = [], []
    for r in results:
        k = norm(r["genome"])
        if k in key2gen:
            r["genome"] = key2gen[k]; keep.append(r)
        else:
            unres.append(r["genome"])
    if unres:
        print(f"[WARN] {len(unres)} file names could not be matched to metadata, dropped: {unres[:10]}")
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
    """Within-genus stratification: included only when both sides >= min (unified scope), joint BH over genus x feature"""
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
    """Reference-side genus contribution decomposition + automatic Photobacterium>90% flagging (summary-style printing)"""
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
        print(f"[genus contribution:{fname}] features with Photobacterium>90%: "
              f"{len(hit)}/{len(pb)} (details in {fname})")
        if 0 < len(hit) <= 20:
            print("   ->", hit.index.tolist())
    return df

def qc_group_compare(qc_df, meta, label, rate_cols):
    """Between-group annotation-rate MWU; focal only"""
    qc = qc_df.merge(meta[["genome", "group"]], on="genome", how="inner")
    qc = qc[qc["group"].isin(FOCAL_GROUPS)]
    sg = qc["group"] == "seagrass_MAG"
    for c in rate_cols:
        if c not in qc:
            continue
        u, p = mannwhitneyu(qc.loc[sg, c], qc.loc[~sg, c])
        tag = "comparable" if p > 0.05 else "⚠ annotation depth differs between groups"
        print(f"[QC:{label}] {c}: seagrass {qc.loc[sg,c].median():.4f} vs "
              f"reference {qc.loc[~sg,c].median():.4f}, MWU p={p:.4g} ({tag})")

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
    print(f"[OLS:{resp}{extra}] group effect after controlling size+completeness: "
          f"coef={cf:.2f}, p={pv:.4g} "
          f"{'(independent between-group difference)' if pv < 0.05 else '(difference explained by size/completeness)'}")

def richness_models(mat, meta, outdir, label, rich_col,
                    extra_cov=None, model_suffix=None):
    """Feature richness: MWU + OLS; focal only"""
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
        print(f"[skip] no *.emapper.annotations under {egg_dir}"); return
    print(f"\n===== eggnog: {len(files)} files, {threads} processes =====")
    with ProcessPoolExecutor(max_workers=threads) as ex:
        results = list(ex.map(parse_eggnog_one, files))
    bad = [r["genome"] for r in results if "error" in r]
    if bad:
        print(f"[WARN] {len(bad)} files failed to parse: {bad}")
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
            print(f"[WARN] {lv} matrix is empty"); continue
        m.to_csv(os.path.join(outdir, f"eggnog_{lv.lower()}_presence_absence.csv"))
        print(f"[check] {lv} matrix {m.shape[0]}×{m.shape[1]}, "
              f"total ones={int(m.values.sum())}")
    usable = {lv: m for lv, m in mats.items() if not m.empty}

    # ========== Species-level main tests (guards against pseudo-replication from multiple MAGs of one species) ==========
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
    print(f"\n=== [main test · species level] eggnog p_adj<0.05: {len(sp_sig)} features "
          f"(n={len(sp_sg)} vs {len(sp_ref)} species) ===")
    print(sp_sig.head(20).to_string())
    # Within-genus Fisher: feed species-level matrices only -> the other 4 genera each have
    # just 1 species and are auto-excluded by min_sg=2; only Photobacterium (2 species) is tested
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
    # Species-level richness MWU (once per level; OLS with n=6 is not feasible, skipped)
    rdf = pd.DataFrame({f"n_{lv.lower()}_families": m.gt(0).sum(axis=1)}).join(
        sp_meta.set_index("genome")[["group"]], how="inner")
    s_ = rdf.group == "seagrass_MAG"
    u, p = mannwhitneyu(rdf.loc[s_, f"n_{lv.lower()}_families"],
                        rdf.loc[~s_, f"n_{lv.lower()}_families"],
                        alternative="two-sided")
    print(f"[species-level Richness:{lv}] median sg={rdf.loc[s_, f'n_{lv.lower()}_families'].median()} "
          f"vs ref={rdf.loc[~s_, f'n_{lv.lower()}_families'].median()}, MWU p={p:.4g}")

    res = pd.concat([enrich_total(m, sg_ids, ref_ids, lv, ko_desc if lv == "KO" else None)
                     for lv, m in usable.items()])
    res.to_csv(os.path.join(outdir, "eggnog_enrichment_all_mag_level_sens.csv"),
               index=False)
    sig = res[res.p_adj < 0.05]
    print(f"eggnog p_adj<0.05 (MAG level): {len(sig)} features")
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
        # Annotation-rate-adjusted sensitivity OLS (one per level)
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
    # Legacy CAZy file names (for plot-script compatibility)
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
    print("eggnog done")

# ================= RGI =================
def parse_rgi_one(task):
    g, txts = task; recs = []
    for f in txts:
        try:
            df = pd.read_csv(f, sep="\t", keep_default_na=False, dtype=str)
        except Exception as e:
            print(f"[WARN] failed to read {f}: {e}"); continue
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
    key2gen = {norm(x): x for x in all_genomes}   # normalized matching
    tasks = []
    for d in sorted(glob.glob(os.path.join(rgi_dir, "*"))):
        if not os.path.isdir(d):
            continue
        g = os.path.basename(d)
        if norm(g) not in key2gen:
            print(f"[WARN] RGI directory {g} not in metadata, skipping"); continue
        g = key2gen[norm(g)]
        txts = glob.glob(os.path.join(d, "*.txt"))
        if txts:
            tasks.append((g, txts))
    print(f"\n===== RGI: {len(tasks)} genomes, {threads} processes =====")
    if not tasks:
        print("[skip] no usable directories"); return
    with ProcessPoolExecutor(max_workers=threads) as ex:
        hits = pd.DataFrame([r for rs in ex.map(parse_rgi_one, tasks) for r in rs])
    if hits.empty:
        print("[WARN] no hits; writing empty tables"); return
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
    print(f"[Richness:rgi] n_ps: seagrass median {qc.loc[sg,'n_ps'].median()} vs "
          f"reference {qc.loc[~sg,'n_ps'].median()}, MWU p={p:.4g}")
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
        print("[note] no Perfect/Strict hits"); return

    # ========== Species-level main tests (guards against pseudo-replication from multiple MAGs of one species) ==========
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
    print(f"=== [main test · species level] RGI p_adj<0.05: {len(sp_sig)} ===")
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
    # Species-level ARG load MWU (mean by species)
    nps_sp = agg_mean_cont(qc[["n_ps"]].rename_axis("genome"), meta).join(
        sp_meta.set_index("genome")[["group"]], how="inner")
    s_ = nps_sp.group == "seagrass_MAG"
    u, p = mannwhitneyu(nps_sp.loc[s_, "n_ps"], nps_sp.loc[~s_, "n_ps"],
                        alternative="two-sided")
    print(f"[species-level ARG load] median sg={nps_sp.loc[s_,'n_ps'].median():.1f} "
          f"vs ref={nps_sp.loc[~s_,'n_ps'].median():.1f}, MWU p={p:.4g}")

    total = pd.concat([enrich_total(m, sg_ids, ref_ids, lv)
                       for lv, m in usable.items()])
    total.to_csv(os.path.join(outdir, "rgi_enrichment_all_mag_level_sens.csv"),
                 index=False)
    sig = total[total.p_adj < 0.05]
    print(f"RGI p_adj<0.05 (MAG level): {len(sig)} features")
    if len(sig):
        print(sig.to_string())
    enrich_genus2(meta, usable, min_sg, min_ref).to_csv(
        os.path.join(outdir, "rgi_enrichment_genus_mag_level_sens.csv"), index=False)
    for lv, m in usable.items():
        sf = sig.loc[sig.level == lv, "feature"].tolist()
        if sf:
            genus_contribution(m, sf, meta, ref_ids, outdir,
                               f"rgi_{lv}_ref_genus_contribution.csv")
    print("RGI done")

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
        print(f"[skip] metadata missing BGC columns: {miss}"); return
    print("\n===== BGC: species-level main tests + MAG-level sensitivity =====")
    focal = meta[meta["role"] == "focal"].copy()
    # Defense: recompute focal-side grouping within the BGC module to ensure strict consistency with role=="focal"
    sg_ids = focal.loc[focal["group"] == "seagrass_MAG", "genome"].tolist()
    ref_ids = focal.loc[focal["group"] == "ref", "genome"].tolist()
    focal["is_seagrass"] = focal["group"] == "seagrass_MAG"
    if len(sg_ids) + len(ref_ids) != len(focal):
        dropped = len(focal) - len(sg_ids) - len(ref_ids)
        print(f"[WARN] {dropped} genomes in focal have group other than seagrass_MAG/ref, "
              f"excluded from comparisons")
    print(f"[INFO] focal {len(focal)}: seagrass {focal['is_seagrass'].sum()}, "
          f"reference {(~focal['is_seagrass']).sum()}")
    # ---------- Species-level main test preparation ----------
    sp_meta = species_meta(meta)
    sp_sg = sp_meta.loc[sp_meta.group == "seagrass_MAG", "genome"].tolist()
    sp_ref = sp_meta.loc[sp_meta.group == "ref", "genome"].tolist()
    METRICS = ["BGC_per_Mb", "filtered_BGC_per_Mb", "filtered_BGC_norm_comp"]
    # Type matrices (MAG level, index=genome)
    tt = (focal["BGC_types"].apply(parse_types).apply(pd.Series)
          .fillna(0).astype(int)); tt.index = focal["genome"]
    tf = (focal["filtered_BGC_types"].apply(parse_types).apply(pd.Series)
          .fillna(0).astype(int)); tf.index = focal["genome"]
    # Species-level aggregation: densities averaged, 0/1 types OR-merged
    dens_sp = agg_mean_cont(focal.set_index("genome")[METRICS], meta)
    tt_sp = agg_pa(tt, meta)
    tf_sp = agg_pa(tf, meta)
    # Build the species-level focal table (index=species name, unified group column)
    sp_focal = sp_meta.set_index("genome").copy()
    for c in METRICS:
        sp_focal.loc[dens_sp.index, c] = dens_sp[c]
    sp_focal["n_types"] = tt_sp.sum(axis=1)
    is_sg_sp = sp_focal["group"] == "seagrass_MAG"

    # ---------- 1a. Abundance Wilcoxon: species-level global + genus; MAG-level MAGonly sensitivity ----------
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
        # Species-level within-genus: only Photobacterium (2 species) passes len>=2
        sub = sp_focal[sp_focal["genus"] == g]
        rows += [dict(scope="genus_species_level", genus=g, **r)
                 for r in wx(sub[sub.group == "seagrass_MAG"],
                             sub[sub.group == "ref"])]
        if has_env:
            # Within-genus sensitivity: exclude extreme-environment references
            sub_r = sub[(sub.group == "ref") & (sub.env_class != "extreme")]
            rows += [dict(scope="genus_sens_species_level", genus=g, **r)
                     for r in wx(sub[sub.group == "seagrass_MAG"], sub_r)]
    # MAG-level sensitivity: keep only the global_MAGonly layer
    mag = focal[focal["is_seagrass"] | (focal["contigs"] > mag_min_contigs)].copy()
    mag_sg = mag["is_seagrass"]
    mag["n_types"] = tt.sum(axis=1).reindex(mag["genome"]).values
    rows += [dict(scope="global_MAGonly_sens", genus="ALL", **r)
             for r in wx(mag[mag_sg], mag[~mag_sg])]
    comp = pd.DataFrame(rows)
    comp["p_adj"] = comp.groupby("scope")["p"] \
        .transform(lambda s: multipletests(s, method="fdr_bh")[1]).round(4)
    comp.to_csv(os.path.join(outdir, "genus_comparison.csv"), index=False)
    print("=== BGC abundance Wilcoxon (species-level main tests + MAG-level MAGonly sensitivity) ===")
    print(comp.to_string(index=False))

    # ---------- 1c. Type Fisher: species-level main tests + MAG-level sensitivity ----------
    enr_all = enrich_total(tt_sp, sp_sg, sp_ref, "BGC_type")
    enr_all.to_csv(os.path.join(outdir, "type_enrichment_all.csv"), index=False)
    # Main scope, filename unchanged
    enrich_genus2(sp_meta, {"BGC_type": tt_sp}, min_sg, min_ref).to_csv(
        os.path.join(outdir, "type_enrichment_by_genus.csv"), index=False)
    # Only Photobacterium enters
    # MAG-level original results -> sensitivity
    enrich_total(tt, sg_ids, ref_ids, "BGC_type") \
        .to_csv(os.path.join(outdir, "type_enrichment_all_mag_level_sens.csv"),
                index=False)
    enrich_genus2(meta, {"BGC_type": tt}, min_sg, min_ref) \
        .to_csv(os.path.join(outdir, "type_enrichment_by_genus_mag_level_sens.csv"),
                index=False)
    # Filtered conservative scope: also produce a species-level copy (low cost, keep both scopes)
    enr_all_f = enrich_total(tf_sp, sp_sg, sp_ref, "BGC_type_filtered")
    enr_all_f.to_csv(os.path.join(outdir, "type_enrichment_filtered_species.csv"),
                     index=False)
    print("\n=== Type enrichment [species-level main test] (FDR<0.05) ===")
    print(enr_all.query("p_adj < 0.05").to_string(index=False))

    # ---------- 1d. Richness MWU (species level, no OLS) + edge diagnostics ----------
    s_ = is_sg_sp
    for mt in ("n_types", "BGC_per_Mb"):
        u, p = mannwhitneyu(sp_focal.loc[s_, mt], sp_focal.loc[~s_, mt],
                            alternative="two-sided")
        print(f"[species-level {mt}] median sg={sp_focal.loc[s_, mt].median():.2f} "
              f"vs ref={sp_focal.loc[~s_, mt].median():.2f}, MWU p={p:.4g}")
    # MAG-level OLS kept as descriptive output (explicitly labeled, not inferential)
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
        print("=== edge-region fraction (MAG level, quality diagnostics) ===")
        print(focal.groupby("is_seagrass")["edge_frac"].mean().round(3).to_string())

    # ---------- 1e. Genus contributions of significant types + MAG consistency (both species-level based) ----------
    sig_t = enr_all.query("p_adj < 0.05")["feature"].tolist()
    if sig_t:
        genus_contribution(tt_sp, sig_t, sp_meta, sp_ref, outdir,
                           "type_ref_genus_contribution.csv")  # main-scope filename unchanged
        mag_consistency(tt, meta, sig_t, outdir, "type_mag_consistency.csv")

    # ---------- 1f. Key-type carrier details (MAG level, kept) ----------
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
    print(f"[INFO] Key-type carrier details -> key_type_carriers.csv ({key_present})")
    print("BGC done")

# ================= Main entry =================
def main():
    ap = argparse.ArgumentParser(
        description="Unified eggnog/RGI/BGC analysis v3.6 (unified focal scope + bin→MAG terminology unification version)",
        epilog=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--type", choices=["eggnog","rgi","bgc","all"], default="all")
    ap.add_argument("--eggnog-dir", default=None)
    ap.add_argument("--rgi-dir", default=None)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--meta", required=True)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--focal-genera",
                    default="GCA-2746365,JABDPF01,Sva-25,SZUA-186,Photobacterium",
                    help="genus list for BGC within-genus comparisons, comma-separated")
    ap.add_argument("--min-genus-sg", type=int, default=2,
                    help="minimum seagrass genomes for within-genus tests (default 2, unified scope)")
    ap.add_argument("--min-genus-ref", type=int, default=2,
                    help="minimum reference genomes for within-genus tests (default 2, unified scope)")
    ap.add_argument("--mag-min-contigs", type=int, default=10,
                    help="contigs threshold for reference genomes in the global_MAGonly layer")
    ap.add_argument("--key-bgc-types",
                    default="hydrogen-cyanide,phosphonate,NRPS,transAT-PKS,"
                            "thioamitides,terpene-precursor",
                    help="BGC types for which carrier details are output")
    args = ap.parse_args()
    if args.type in ("eggnog","all") and not args.eggnog_dir:
        ap.error("--eggnog-dir is required when --type includes eggnog")
    if args.type in ("rgi","all") and not args.rgi_dir:
        ap.error("--rgi-dir is required when --type includes rgi")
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
    print("\nAll done ->", args.outdir)

if __name__ == "__main__":
    main()
