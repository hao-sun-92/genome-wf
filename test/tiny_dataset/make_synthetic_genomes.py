#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
make_synthetic_genomes.py — 生成冒烟测试用合成基因组

用途:
  tiny_dataset 冒烟测试需要 5-6 个小基因组。为避免在公开仓库中携带
  未发表的真实数据 (MAG bins), 用完全合成的序列替代:

  · 5 个基因组: 4 个物种组 (SYN1-SYN4) + 1 个外群 (SYN_OUT)
  · ~220 个祖先基因家族, 每家族为一条编码 DNA 序列 (300-900 bp, 3 的倍数)
  · 每个基因组继承约 85% 家族并叠加与"演化距离"成正比的碱基替换
    (物种组内 ~3%, 组间 ~6%, 外群 ~12%), 另含少量独有基因
  · 基因间以随机序列 spacer 连接, 全长目标 ~350 kb/基因组

  序列带典型细菌基因结构 (ATG 起始 / TAA-TGA-TAG 终止 / AGGAGG RBS),
  Prodigal 可正常预测基因; 家族跨基因组共享使 OrthoFinder/ANI/建树有信号。

用法:
  python test/tiny_dataset/make_synthetic_genomes.py --outdir test/tiny_dataset/genomes
  python test/tiny_dataset/make_synthetic_genomes.py --outdir <dir> --n-families 300 --seed 42
"""
import argparse
import os
import random

# ------------------------------------------------------------------ 基础
CODON_STOP = {"TAA", "TGA", "TAG"}
CODONS = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT"]
CODONS_SENSE = [c for c in CODONS if c not in CODON_STOP]
RBS = "AGGAGG"
SPACER_GAP = 15          # RBS 与 ATG 间隔
BASES = "ACGT"


def random_coding_gene(rng, length):
    """生成一段以 ATG 开头、三联体齐整、以终止密码子结尾的编码序列"""
    body_len = length - 3                      # ATG + body + stop
    n_codons = body_len // 3
    seq = ["ATG"]
    seq.extend(rng.choice(CODONS_SENSE) for _ in range(n_codons))
    seq.append(rng.choice(list(CODON_STOP)))
    return "".join(seq)


def mutate(seq, rate, rng):
    """按替换率逐碱基突变 (碱基替换不改变长度, 保持编码框)"""
    if rate <= 0:
        return seq
    out = []
    for b in seq:
        out.append(b if rng.random() >= rate else rng.choice(BASES))
    return "".join(out)


def random_spacer(rng, lo=40, hi=180):
    return "".join(rng.choice(BASES) for _ in range(rng.randint(lo, hi)))


# ------------------------------------------------------------------ 基因组谱系
# (名称, 与祖先的碱基替换率)
GENOMES = [
    ("SYN_OUT", 0.12),   # 外群: 距离最远
    ("SYN3",    0.06),
    ("SYN4",    0.06),
    ("SYN1",    0.03),
    ("SYN2",    0.03),
]


def build_genomes(n_families, target_kb, seed):
    rng = random.Random(seed)
    families = {}
    for fam in range(n_families):
        length = rng.randrange(300, 900, 3)
        families[f"fam{fam:04d}"] = random_coding_gene(rng, length)

    genomes = {}
    for name, rate in GENOMES:
        keep = [f for f in families if rng.random() < 0.85]
        # 外群少继承一些家族, 拉开距离
        if name == "SYN_OUT":
            keep = keep[: int(len(keep) * 0.8)]
        parts = []
        total = 0
        target = target_kb * 1000
        for f in keep:
            gene = mutate(families[f], rate, rng)
            upstream = "".join(rng.choice(BASES) for _ in range(8)) + RBS \
                + "".join(rng.choice(BASES) for _ in range(SPACER_GAP))
            parts.append(f"{f}>{upstream}{gene}")
            total += length_of(gene) + len(upstream)
            if total >= target:
                break
        # 每个基因组补几条独有基因, 填满剩余目标长度
        unique_i = 0
        while total < target:
            gene = random_coding_gene(rng, rng.randrange(300, 900, 3))
            upstream = "".join(rng.choice(BASES) for _ in range(8)) + RBS \
                + "".join(rng.choice(BASES) for _ in range(SPACER_GAP))
            parts.append(f"uniq_{name}_{unique_i:03d}>{upstream}{gene}")
            total += len(gene) + len(upstream)
            unique_i += 1
        genomes[name] = parts
    return genomes


def length_of(gene_seq):
    return len(gene_seq)


def write_fasta(genomes, outdir):
    os.makedirs(outdir, exist_ok=True)
    for name, parts in genomes.items():
        seq_chunks = []
        for rec in parts:
            header, seq = rec.split(">", 1)
            seq_chunks.append(seq)
        full = random.Random(0).choice([""]) + random_spacer(random.Random(1), 0, 0) \
            + random_spacer(random.Random(2), 40, 120).join(seq_chunks)
        path = os.path.join(outdir, f"{name}.fna")
        with open(path, "w") as fh:
            fh.write(f">{name} synthetic smoke-test genome\n")
            for i in range(0, len(full), 70):
                fh.write(full[i:i + 70] + "\n")
        print(f"✔ {path}  ({len(full)/1000:.0f} kb)")


def main():
    ap = argparse.ArgumentParser(description="生成冒烟测试用合成基因组 (5 个)")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--n-families", type=int, default=220)
    ap.add_argument("--target-kb", type=float, default=350,
                    help="每个基因组的近似长度 (kb, 默认 350)")
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()
    genomes = build_genomes(args.n_families, args.target_kb, args.seed)
    write_fasta(genomes, args.outdir)
    print("\n→ 生成完成。冒烟测试用法见 test/run_smoke_test.sh")


if __name__ == "__main__":
    main()
