#!/usr/bin/env python3
# make_paper_tables.py — 从原始结果自动生成论文补充表 (TSV)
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

# ---------- S1: 全部节点年龄（从 FigTree.tre 的 HPD 注释解析） ----------
import re
rows = []
for d, g in DIRS.items():
    f = glob.glob(f"{BASE}/{d}/*_round2_results/09_mcmctree/FigTree.tre")[0]
    txt = open(f).read()
    # 每个 "[&95%HPD={a,b}]" 跟随其后的支；tip 支长==节点年龄的 cherry 跳过
    for i, m in enumerate(re.finditer(r"\[&95%HPD=\{([\d.]+),\s*([\d.]+)\}\]:\s*([\d.]+)", txt), 1):
        lo, hi, L = float(m.group(1)), float(m.group(2)), float(m.group(3))
        rows.append({"Genus": g, "Node_index": i,
                     "Age_Mean": round(L*100, 1),          # 支长上端=节点年龄近似
                     "HPD_low": round(lo*100, 1), "HPD_high": round(hi*100, 1)})
pd.DataFrame(rows).to_csv(f"{OUT}/TableS1_node_ages.tsv", sep="\t", index=False)

# ---------- S2: 分支级扩张/收缩（五属合并） ----------
rows = []
for d, g in DIRS.items():
    x = rd(f"{BASE}/{d}/*_round2_results/10_cafe5/results/branch_events.tsv", sep="\t")
    x.insert(0, "Genus", g)
    x["Branch_type"] = ["tip" if not str(c).startswith("node_") else "internal"
                        for c in x["child_node"]]
    x["Is_seagrass_MAG"] = ["yes" if c in MAG else "" for c in x["child_node"]]
    rows.append(x)
pd.concat(rows).to_csv(f"{OUT}/TableS2_branch_expansion_contraction.tsv", sep="\t", index=False)

# ---------- S3: BAMM 节点速率（五属合并） ----------
rows = []
for d, g in DIRS.items():
    x = rd(f"{BASE}/{d}/*_round2_results/11_bamm/node_rates_summary.tsv", sep="\t")
    x.insert(0, "Genus", g); rows.append(x)
pd.concat(rows).to_csv(f"{OUT}/TableS3_bamm_node_rates.tsv", sep="\t", index=False)

# ---------- S4: 收敛诊断 + 稳定性 ----------
rows = []
for d, g in DIRS.items():
    c = rd(f"{BASE}/{d}/*_round2_results/09_mcmctree/convergence/convergence_summary.csv")
    if c is not None:
        c.insert(0, "Genus", g)
        rows.append(c)
        print(f"{g}: R̂ max = {c['R_hat'].max():.4f}, ESS min = {c['Min_ESS'].min():.0f}, "
              f"warnings = {(c['Status']=='WARNING').sum()}")
pd.concat(rows).to_csv(f"{OUT}/TableS4_convergence.tsv", sep="\t", index=False)

# ---------- S5: ρ 敏感性（五属合并长表） ----------
rows = []
for d, g in DIRS.items():
    f = glob.glob(f"{BASE}/{d}/*_round2_results/09_mcmctree/sensitivity/sensitivity_long.csv")
    if f:
        x = pd.read_csv(f[0]); x.insert(0, "Genus", g); rows.append(x)
if rows:
    pd.concat(rows).to_csv(f"{OUT}/TableS5_rho_sensitivity.tsv", sep="\t", index=False)

# ---------- 主文 Table 2 的 Root gene copies 自动补 ----------
print("\n=== Table 2 root gene copies ===")
for d, g in DIRS.items():
    f = glob.glob(f"{BASE}/{d}/*_round2_results/10_cafe5/results/Base_count.tab")
    if f:
        cnt = pd.read_csv(f[0], sep="\t", index_col=0)
        root_col = [c for c in cnt.columns if re.fullmatch(r"<\d+>", c)][-1]  # 最外层内部节点
        print(f"{g}: root gene copies = {int(cnt[root_col].sum())}")
