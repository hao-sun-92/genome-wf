#!/usr/bin/env python3
# make_sizes.py — Generate genome_sizes.tsv for CAFE5 plotting from CheckM2 results
# Usage: python make_sizes.py <cafe5 result directory> <checkm2 csv path> <output file>
# Example: python make_sizes.py 0.Photobacterium/P_round2_results/10_cafe5 \
#         0.Photobacterium/P_round1_results/01_genome_quality/genome_quality_statistics.csv \
#         Photobacterium_sizes.tsv
import sys, os, re, json
import pandas as pd

cafe_dir, qual_csv, out_file = sys.argv[1], sys.argv[2], sys.argv[3]
proj_dir = os.path.dirname(cafe_dir)          # i.e. P_round2_results

# 1) Tips actually analyzed by CAFE5 (column names look like "01_P_gang<6135>")
cnt = pd.read_csv(os.path.join(cafe_dir, "results/Base_count.tab"),
                  sep="\t", index_col=0)
tips = sorted({c.split("<")[0].strip() for c in cnt.columns
               if "<" in c and ">" in c})
print(f"CAFE5 tips: {len(tips)} total")

# 2) Original-name mapping: rename_map.json is in the project root (under P_round2_results)
rev = {}
map_json = os.path.join(proj_dir, "rename_map.json")
if os.path.exists(map_json):
    rev = {v: k for k, v in json.load(open(map_json)).items()}
else:
    print("⚠ rename_map.json not found; restoring original names from the NN_ prefix")

# 3) Read the first-round CheckM2 size table (bp); strip extensions to build an original-name -> size mapping
qual = pd.read_csv(qual_csv)
qual["base"] = (qual["Genome_Name"].astype(str)
                .str.replace(r"\.(fna|fasta|fa|FNA|FASTA|FA)$", "", regex=True))
size_map = dict(zip(qual["base"], qual["Genome_Size"]))

# 4) Assemble the tips table and output
rows, missing = [], []
for t in tips:
    orig = rev.get(t, re.sub(r"^\d+_", "", t))
    bp = size_map.get(orig)
    if bp is None:                              # One more fallback attempt with the original tip name
        bp = size_map.get(t)
    if bp is None:
        missing.append(t); continue
    rows.append({"genome": t, "size_Mbp": round(float(bp) / 1e6, 4)})
rows.sort(key=lambda r: r["genome"])
pd.DataFrame(rows).to_csv(out_file, sep="\t", index=False)
print(f"✔ Written {out_file}: {len(rows)} rows" +
      (f" (missing {len(missing)}: {missing})" if missing else ", all matched"))
