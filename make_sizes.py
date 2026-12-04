#!/usr/bin/env python3
# make_sizes.py — 从 CheckM2 结果生成 CAFE5 绘图用的 genome_sizes.tsv
# 用法: python make_sizes.py <cafe5结果目录> <checkm2的csv路径> <输出文件>
# 例:   python make_sizes.py 0.Photobacterium/P_round2_results/10_cafe5 \
#         0.Photobacterium/P_round1_results/01_genome_quality/genome_quality_statistics.csv \
#         Photobacterium_sizes.tsv
import sys, os, re, json
import pandas as pd

cafe_dir, qual_csv, out_file = sys.argv[1], sys.argv[2], sys.argv[3]
proj_dir = os.path.dirname(cafe_dir)          # 即 P_round2_results

# 1) CAFE5 实际参与分析的 tips（列名形如 "01_P_gang<6135>"）
cnt = pd.read_csv(os.path.join(cafe_dir, "results/Base_count.tab"),
                  sep="\t", index_col=0)
tips = sorted({c.split("<")[0].strip() for c in cnt.columns
               if "<" in c and ">" in c})
print(f"CAFE5 tips: {len(tips)} 个")

# 2) 原名映射：rename_map.json 在项目根目录（P_round2_results 下）
rev = {}
map_json = os.path.join(proj_dir, "rename_map.json")
if os.path.exists(map_json):
    rev = {v: k for k, v in json.load(open(map_json)).items()}
else:
    print("⚠ 未找到 rename_map.json，按 NN_ 前缀还原原名")

# 3) 读第一轮 CheckM2 大小表（bp），截掉扩展名建立原名→大小映射
qual = pd.read_csv(qual_csv)
qual["base"] = (qual["Genome_Name"].astype(str)
                .str.replace(r"\.(fna|fasta|fa|FNA|FASTA|FA)$", "", regex=True))
size_map = dict(zip(qual["base"], qual["Genome_Size"]))

# 4) 拼 tips 表并输出
rows, missing = [], []
for t in tips:
    orig = rev.get(t, re.sub(r"^\d+_", "", t))
    bp = size_map.get(orig)
    if bp is None:                              # 再兜底试一次原 tip 名
        bp = size_map.get(t)
    if bp is None:
        missing.append(t); continue
    rows.append({"genome": t, "size_Mbp": round(float(bp) / 1e6, 4)})
rows.sort(key=lambda r: r["genome"])
pd.DataFrame(rows).to_csv(out_file, sep="\t", index=False)
print(f"✔ 已写入 {out_file}: {len(rows)} 行" +
      (f"（缺失 {len(missing)}: {missing}）" if missing else "，全部匹配"))
