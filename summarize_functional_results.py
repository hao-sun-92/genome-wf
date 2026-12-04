#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
summarize_functional_results.py -- Integration and independent recheck of functional_analysis.py (v3.6) outputs
v3.5 (bin→MAG terminology unification version)

0) Consistency checks: unit counts (MAG/species/side), MAG composition of the 6 seagrass species,
   cross-side species check, single-MAG species identity
1) Species-level main tests: merge the 5 *_species_level.csv; independently recompute Fisher+BH
   from the 0/1 matrix for cross-validation
2) Species-level richness/ARG load: recompute species-level aggregation (OR/mean) then MWU
3) MAG-level sensitivity: significant counts, top features, Photobacterium>90% genus-composition markers
4) Within-genus (Photobacterium) species-level results: genus_comparison.csv + within-genus Fisher
5) QC: annotation-rate MWU recheck, contig-edge fraction, fragmentation

Output -> results/analysis_and_plot/functional_summary/

Usage: python summarize_functional_results.py [--base results]
"""
import os, re, argparse
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu
from statsmodels.stats.multitest import multipletests

ap = argparse.ArgumentParser()
ap.add_argument("--base", default="results")
ap.add_argument("--topn", type=int, default=15)
ap.add_argument("--fdir", default=None,
                help="output directory of functional_analysis.py (default <base>/analysis_and_plot/functional)")
ap.add_argument("--out", default=None,
                help="summary output directory (default <base>/analysis_and_plot/functional_summary)")
args = ap.parse_args()

BASE = args.base
FDIR = args.fdir or os.path.join(BASE, "analysis_and_plot", "functional")
OUT = args.out or os.path.join(BASE, "analysis_and_plot", "functional_summary")
os.makedirs(OUT, exist_ok=True)
R = []  # report line buffer

def log(s=""):
    print(s); R.append(str(s))

def safe(path):
    return pd.read_csv(path) if os.path.exists(path) else None

def fisher_p(a, b, c, d):
    _, p = fisher_exact([[a, b], [c, d]])
    return p

def mwu(x, y):
    u, p = mannwhitneyu(x.dropna(), y.dropna(), alternative="two-sided")
    return p

# ============ 0. metadata and unit-count checks ============
log("=" * 70); log("0. Consistency checks"); log("=" * 70)
meta = safe(os.path.join(BASE, "main_metadata.csv"))
assert meta is not None, "main_metadata.csv not found"
n_all = len(meta)
n_sg = (meta.group == "seagrass_MAG").sum()
n_ref_g = (meta.group == "ref").sum()
n_og_g = (meta.group == "outgroup").sum()
focal = meta[meta.role == "focal"]
n_ref_f = (focal.group == "ref").sum()
log(f"Total genomes {n_all}; group: seagrass {n_sg} / ref {n_ref_g} / outgroup {n_og_g}; "
    f"focal ref {n_ref_f} (difference {(n_ref_g - n_ref_f)} = ref genomes with role=outgroup)")
sp = focal.groupby("group")["Species_Name"].nunique()
log(f"focal species-level units: seagrass {sp.get('seagrass_MAG', 0)} species + reference {sp.get('ref', 0)} species "
    f"(MAGs {len(focal)})")
ov = set(focal.loc[focal.group == "seagrass_MAG", "Species_Name"]) & \
     set(focal.loc[focal.group == "ref", "Species_Name"])
log(f"Seagrass/reference species-name intersection: {sorted(ov) if ov else 'empty ✓ (no cross-side species)'}")
log("MAG composition per seagrass species:")
for s, g in focal[focal.group == "seagrass_MAG"].groupby("Species_Name"):
    log(f"  {s}: {g['genome'].nunique()} MAGs")

# ============ 1. Species-level main tests: merge + independent recompute cross-validation ============
log(""); log("=" * 70)
log("1. Species-level main tests (merge + independent recompute verification)"); log("=" * 70)
SP_FILES = {  # module -> (species-level result file, MAG-level 0/1 matrix)
    "KO": ("eggnog_enrichment_species_level.csv",
           "eggnog_ko_presence_absence.csv", "KO"),
    "CAZy": ("eggnog_enrichment_species_level.csv",
             "eggnog_cazy_presence_absence.csv","CAZy"),
    "COG": ("eggnog_enrichment_species_level.csv",
            "eggnog_cog_presence_absence.csv", "COG"),
    "RGI_family": ("rgi_enrichment_species_level.csv",
                   "rgi_family_presence_absence.csv", "family"),
    "RGI_drug": ("rgi_enrichment_species_level.csv",
                 "rgi_drug_class_presence_absence.csv", "drug_class"),
}
rep = (focal.sort_values("completeness", ascending=False)
       .drop_duplicates("Species_Name").set_index("Species_Name"))
sp_group = rep["group"]; sp_genus = rep["genus"]

def sp_pa(mat):
    k = focal.set_index("genome")["Species_Name"]
    common = [g for g in mat.index if g in k.index]
    out = mat.loc[common].groupby(k.loc[common]).max(); out.index.name = "genome"
    return out

def refisher(mat, lv):
    sg = sp_group.index[sp_group == "seagrass_MAG"]
    rf = sp_group.index[sp_group == "ref"]
    rows = []
    for f in mat.columns:
        a = int(mat.loc[mat.index.isin(sg), f].gt(0).sum())
        c = int(mat.loc[mat.index.isin(rf), f].gt(0).sum())
        rows.append({"module": lv, "feature": f, "sg_n": len(sg), "sg_pos": a,
                     "ref_n": len(rf), "ref_pos": c,
                     "p": fisher_p(a, len(sg) - a, c, len(rf) - c)})
    d = pd.DataFrame(rows)
    d["p_adj"] = multipletests(d["p"], method="fdr_bh")[1]
    return d.sort_values("p")

master, verify = [], []
for mod, (sf, mf, lv) in SP_FILES.items():
    saved = safe(os.path.join(FDIR, sf))
    mat = None
    if os.path.exists(os.path.join(FDIR, mf)):
        m0 = pd.read_csv(os.path.join(FDIR, mf), index_col=0)
        mat = sp_pa(m0 > 0).astype(int)
        # Single-MAG species identity: SA2bin9 / SA4bin29 rows must match their species rows exactly
        for binid, spn in (("SA2bin9", "s__Photobacterium sp037389125"),
                           ("SA4bin29", "s__Photobacterium zosterae")):
            if binid in m0.index and spn in mat.index:
                eq = bool((m0.loc[binid] > 0).equals(mat.loc[spn] > 0))
                log(f"[identity] {spn} ({binid}): {'✓ consistent' if eq else '✖ inconsistent!'}")
    if saved is not None:
        sub = saved[saved.level == lv].copy() if "level" in saved.columns \
              else saved.copy()
        sub.insert(0, "module", mod)
        master.append(sub)
        nsig = int((sub.p_adj < 0.05).sum())
        log(f"[{mod}] species-level: tests {len(sub)}, FDR<0.05 {nsig}"
            + (f"; top: {sub.iloc[0]['feature']} (p={sub.iloc[0]['p']:.2e})"
               if len(sub) else ""))
        if mat is not None and lv in ("KO", "CAZy", "COG", "family", "drug_class"):
            rec = refisher(mat, lv)
            mg = sub.merge(rec, on="feature", suffixes=("_saved", "_recomp"))
            dmax = (mg.p_adj_saved - mg.p_adj_recomp).abs().max() if len(mg) else np.nan
            sig_mis = int(((mg.p_adj_saved < .05) != (mg.p_adj_recomp < .05)).sum())
            verify.append({"module": mod, "n_cmp": len(mg),
                           "max_dp_adj": round(dmax, 6), "sig_mismatch": sig_mis})
            log(f"  Independent recompute: compared {len(mg)} items, max|Δp_adj|={dmax:.2e}, "
                f"significance disagreements {sig_mis} items "
                f"{'✓ recheck passed' if sig_mis == 0 and dmax < 1e-6 else '⚠ needs inspection'}")
BGC = safe(os.path.join(FDIR, "type_enrichment_all.csv"))
if BGC is not None:
    BGC.insert(0, "module", "BGC_type"); master.append(BGC)
    log(f"[BGC_type] species-level: tests {len(BGC)}, FDR<0.05 {int((BGC.p_adj<0.05).sum())}")
BGCf = safe(os.path.join(FDIR, "type_enrichment_filtered_species.csv"))
if BGCf is not None:
    BGCf.insert(0, "module", "BGC_type_filtered"); master.append(BGCf)
master = pd.concat(master, ignore_index=True) if master else pd.DataFrame()
master.to_csv(os.path.join(OUT, "01_species_level_master.csv"), index=False)
if verify:
    pd.DataFrame(verify).to_csv(os.path.join(OUT, "02_species_level_recheck.csv"),
                                index=False)

# ============ 2. Species-level richness / ARG load (recompute MWU) ============
log(""); log("=" * 70)
log("2. Species-level richness / ARG load (independent MWU recompute)"); log("=" * 70)
rich_rows = []
for mod, (sf, mf, lv) in SP_FILES.items():
    if not os.path.exists(os.path.join(FDIR, mf)):
        continue
    m = sp_pa(pd.read_csv(os.path.join(FDIR, mf), index_col=0) > 0)
    r = m.gt(0).sum(axis=1).rename("rich").to_frame().join(sp_group)
    p = mwu(r.loc[r.group == "seagrass_MAG", "rich"],
            r.loc[r.group == "ref", "rich"])
    med_s = r.loc[r.group == "seagrass_MAG", "rich"].median()
    med_r = r.loc[r.group == "ref", "rich"].median()
    rich_rows.append({"metric": f"n_{mod}_features", "median_sg": med_s,
                      "median_ref": med_r, "MWU_p": round(p, 4)})
    log(f"[{mod}] species-level richness: sg median {med_s} vs ref {med_r}, MWU p={p:.4g}")
# ARG load (species-level mean)
amr = safe(os.path.join(FDIR, "rgi_amr_per_genome.csv"))
if amr is not None:
    k = focal.set_index("genome")["Species_Name"]
    nps = amr.set_index("genome")["n_ps"]
    common = [g for g in nps.index if g in k.index]
    s = nps.loc[common].groupby(k.loc[common]).mean().to_frame("n_ps").join(sp_group)
    p = mwu(s.loc[s.group == "seagrass_MAG", "n_ps"],
            s.loc[s.group == "ref", "n_ps"])
    rich_rows.append({"metric": "ARG_load_sp_mean",
                      "median_sg": round(s.loc[s.group=='seagrass_MAG','n_ps'].median(), 2),
                      "median_ref": round(s.loc[s.group=='ref','n_ps'].median(), 2),
                      "MWU_p": round(p, 4)})
    log(f"[ARG load] species-level mean: sg median {s.loc[s.group=='seagrass_MAG','n_ps'].median():.2f} "
        f"vs ref {s.loc[s.group=='ref','n_ps'].median():.2f}, MWU p={p:.4g}")
pd.DataFrame(rich_rows).to_csv(os.path.join(OUT, "03_species_richness_load.csv"),
                               index=False)

# ============ 3. MAG-level sensitivity + Photobacterium>90% markers ============
log(""); log("=" * 70); log("3. MAG-level sensitivity"); log("=" * 70)
# level name mapping: in-file level values differ from module names
LEVEL_MAP = {"KO": ["KO"], "CAZy": ["CAZy"], "COG": ["COG"],
             "RGI": ["family", "drug_class"], "BGC": ["BGC_type"]}
MAG_FILES = {"KO": "eggnog_enrichment_all_mag_level_sens.csv",
             "CAZy":"eggnog_enrichment_all_mag_level_sens.csv",
             "COG": "eggnog_enrichment_all_mag_level_sens.csv",
             "RGI": "rgi_enrichment_all_mag_level_sens.csv",
             "BGC": "type_enrichment_all_mag_level_sens.csv"}
CONTRIB = {"KO": "eggnog_ko_ref_genus_contribution.csv",
           "CAZy":"eggnog_cazy_ref_genus_contribution.csv",
           "COG": "eggnog_cog_ref_genus_contribution.csv",
           "RGI": ["rgi_family_ref_genus_contribution.csv",
                   "rgi_drug_class_ref_genus_contribution.csv"],
           "BGC": "type_ref_genus_contribution.csv"}
mag_sig_all, mag_all_all, comp_flags = [], [], set()
for mod, fn in MAG_FILES.items():
    d = safe(os.path.join(FDIR, fn))
    if d is None or "level" not in d.columns:
        continue
    sub = d[d.level.isin(LEVEL_MAP[mod])].copy()   # ← key fix: filter by level mapping
    if sub.empty:
        continue
    nsig = int((sub.p_adj < 0.05).sum())
    sub.insert(0, "module", mod)                   # ← add the module column
    mag_all_all.append(sub)                        # ← collect full set (used by 04b)
    log(f"[{mod}] MAG-level: tests {len(sub)}, FDR<0.05 {nsig}")
    pb90 = set()
    for cfn in ([CONTRIB[mod]] if isinstance(CONTRIB[mod], str) else CONTRIB[mod]):
        c = safe(os.path.join(FDIR, cfn))
        if c is None:
            continue
        col = "feature" if "feature" in c.columns else "family"
        pb90 |= set(c.loc[c.genus.eq("Photobacterium") & (c.share > 0.9), col])
    comp_flags |= {f"{mod}:{x}" for x in pb90}
    s = sub.nsmallest(args.topn, "p_adj").copy()
    fcol = "feature" if "feature" in s.columns else "family"
    s["PB_gt90"] = s[fcol].isin(pb90)
    mag_sig_all.append(s)
    if nsig and len(pb90):
        log(f"  Of which Photobacterium>90% genus-composition effects: {len(pb90)}")
mag_sig = pd.concat(mag_sig_all, ignore_index=True) if mag_sig_all else pd.DataFrame()
mag_sig.to_csv(os.path.join(OUT, "04_mag_level_top_features.csv"), index=False)
mag_full = pd.concat(mag_all_all, ignore_index=True) if mag_all_all else pd.DataFrame()
if "feature" not in mag_full.columns and "family" in mag_full.columns:
    mag_full = mag_full.rename(columns={"family": "feature"})
mag_full.to_csv(os.path.join(OUT, "04b_mag_level_full.csv"), index=False)  # ← new
pd.Series(sorted(comp_flags), name="PB_gt90_features").to_csv(
    os.path.join(OUT, "05_composition_effect_features.csv"), index=False)

# ============ 4. Within-genus (Photobacterium) species-level results ============
log(""); log("=" * 70); log("4. Within-genus (Photobacterium) species-level results"); log("=" * 70)
gc = safe(os.path.join(FDIR, "genus_comparison.csv"))
if gc is not None:
    pb = gc[gc.genus == "Photobacterium"]
    pb.to_csv(os.path.join(OUT, "06_photobacterium_species_level.csv"), index=False)
    for _, r in pb[pb.scope == "genus_species_level"].iterrows():
        log(f"  {r.metric}: sg median {r.median_sg} vs ref median {r.median_ref} "
            f"(n={r.n_sg} vs {r.n_ref}), p={r.p}, p_adj={r.p_adj}")
gfiles = ["eggnog_enrichment_genus_species_level.csv",
          "rgi_enrichment_genus_species_level.csv",
          "type_enrichment_by_genus.csv"]
gf_rows = []
for fn in gfiles:
    d = safe(os.path.join(FDIR, fn))
    if d is None or d.empty:
        continue
    sig = d[d.p_adj < 0.05]
    gf_rows.append({"file": fn, "n_tests": len(d), "n_sig_FDR05": len(sig)})
    log(f"  {fn}: tests {len(d)}, within-genus FDR<0.05 {len(sig)}")
if gf_rows:
    pd.DataFrame(gf_rows).to_csv(os.path.join(OUT, "07_within_genus_summary.csv"),
                                 index=False)

# ============ 5. QC ============
log(""); log("=" * 70); log("5. QC"); log("=" * 70)
qc = safe(os.path.join(FDIR, "eggnog_annotation_qc.csv"))
qc_rows = []
if qc is not None:
    qc = qc.merge(meta[["genome", "group"]], on="genome") \
           .query("group in ['seagrass_MAG','ref']")
    for c in ("KO_rate", "COG_rate", "CAZy_rate"):
        p = mwu(qc.loc[qc.group == "seagrass_MAG", c],
                qc.loc[qc.group == "ref", c])
        qc_rows.append({"metric": c,
                        "median_sg": round(qc.loc[qc.group=='seagrass_MAG',c].median(), 4),
                        "median_ref": round(qc.loc[qc.group=='ref',c].median(), 4),
                        "MWU_p": round(p, 5)})
        log(f"  {c}: sg {qc.loc[qc.group=='seagrass_MAG',c].median():.4f} vs "
            f"ref {qc.loc[qc.group=='ref',c].median():.4f}, MWU p={p:.4g}")
foc = meta[meta.role == "focal"].copy()
foc["edge_frac"] = foc["contig_edge_BGC"] / foc["total_BGC"].clip(lower=1)
ef = foc.groupby("group")["edge_frac"].mean().round(3)
log(f"  contig-edge BGC fraction: seagrass {ef.get('seagrass_MAG','NA')} vs "
    f"reference {ef.get('ref','NA')}")
n_frag = (foc[(foc.group == 'ref') & (foc.contigs > 10)]).shape[0]
log(f"  Reference genomes with contigs>10: {n_frag} (reference set of the MAGonly sensitivity layer)")
if qc_rows:
    pd.DataFrame(qc_rows).to_csv(os.path.join(OUT, "08_qc_summary.csv"), index=False)

# ============ 6. Summary plots ============
try:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    mods = ["KO", "CAZy", "COG", "RGI_family", "RGI_drug", "BGC_type"]
    n_test, n_sig_sp, n_sig_mag = [], [], []
    for m in mods:
        d = master[master.module == m] if len(master) else pd.DataFrame()
        n_test.append(len(d))
        n_sig_sp.append(int((d.p_adj < 0.05).sum()) if len(d) else 0)
        b = mag_sig[mag_sig.module.str.startswith(m.split("_")[0])] \
            if len(mag_sig) else pd.DataFrame()
        n_sig_mag.append(int((b.p_adj < 0.05).sum()) if len(b) else 0)
    fig, axes = plt.subplots(1, 2, figsize=(13, 5),
                             gridspec_kw={"width_ratios": [1, 1.3]})
    x = np.arange(len(mods)); w = 0.27
    ax = axes[0]
    ax.bar(x - w, np.log10(np.maximum(n_test, 1)), w, label="tested (log10)",
           color="#BBBBBB")
    ax.bar(x, np.log10(np.maximum(n_sig_sp, 0.1)), w, label="species-level sig",
           color="#E64B35")
    ax.bar(x + w, np.log10(np.maximum(n_sig_mag, 0.1)), w, label="MAG-level sig",
           color="#4DBBD5")
    ax.set_xticks(x); ax.set_xticklabels(mods, rotation=30, ha="right")
    ax.set_ylabel("count (log10)"); ax.legend(frameon=False)
    ax.set_title("Tested vs significant features")
    ax.spines[["top","right"]].set_visible(False)
    ax = axes[1]
    if len(mag_sig):
        t = mag_sig.drop_duplicates("feature").nsmallest(args.topn, "p_adj").iloc[::-1]
        colors = ["#E64B35" if f else "#999999" for f in t.PB_gt90]
        ax.barh(t.feature, -np.log10(t.p_adj.clip(lower=1e-300)), color=colors)
        ax.set_xlabel("-log10(FDR)")
        ax.set_title(f"Top {len(t)} MAG-level features\n"
                     f"(red = Photobacterium>90% composition effect)")
        ax.tick_params(axis="y", labelsize=7)
        ax.spines[["top","right"]].set_visible(False)
    plt.tight_layout()
    fig.savefig(os.path.join(OUT, "00_summary_overview.png"), dpi=300)
    plt.close(fig); log(f"\n[plot] 00_summary_overview.png saved")
except Exception as e:
    log(f"[plot] plotting skipped: {e}")

# ============ Report ============
with open(os.path.join(OUT, "09_narrative_numbers.txt"), "w") as fh:
    fh.write("\n".join(R) + "\n")
log(f"\nDone -> {OUT}/ (01 master table, 02 recheck, 03 richness, 04 MAGtop, 05 composition effects, "
    f"06 within-genus BGC, 07 within-genus summary, 08 QC, 09 key numbers)")
