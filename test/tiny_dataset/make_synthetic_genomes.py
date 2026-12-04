#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
make_synthetic_genomes.py — generate synthetic genomes for smoke testing

Purpose:
  The tiny_dataset smoke test needs 5-6 small genomes. To avoid carrying
  unpublished real data (MAG bins) in a public repository, fully synthetic
  sequences are used instead:

  · 5 genomes: 4 species groups (SYN1-SYN4) + 1 outgroup (SYN_OUT)
  · ~220 ancestral gene families, each a single coding DNA sequence
    (300-900 bp, multiple of 3)
  · Each genome inherits ~85% of the families and superimposes base
    substitutions proportional to "evolutionary distance"
    (~3% within species groups, ~6% between groups, ~12% outgroup),
    plus a few unique genes
  · Genes are joined by random-sequence spacers; target length ~350 kb/genome

  Sequences carry typical bacterial gene structure (ATG start /
  TAA-TGA-TAG stop / AGGAGG RBS), so Prodigal can predict genes normally;
  families shared across genomes give OrthoFinder/ANI/tree inference signal.

Usage:
  python test/tiny_dataset/make_synthetic_genomes.py --outdir test/tiny_dataset/genomes
  python test/tiny_dataset/make_synthetic_genomes.py --outdir <dir> --n-families 300 --seed 42
"""
import argparse
import os
import random

# ------------------------------------------------------------------ basics
CODON_STOP = {"TAA", "TGA", "TAG"}
CODONS = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT"]
CODONS_SENSE = [c for c in CODONS if c not in CODON_STOP]
RBS = "AGGAGG"
SPACER_GAP = 15          # gap between the RBS and the ATG
BASES = "ACGT"


def random_coding_gene(rng, length):
    """Generate a coding sequence starting with ATG, codon-aligned, ending with a stop codon"""
    body_len = length - 3                      # ATG + body + stop
    n_codons = body_len // 3
    seq = ["ATG"]
    seq.extend(rng.choice(CODONS_SENSE) for _ in range(n_codons))
    seq.append(rng.choice(list(CODON_STOP)))
    return "".join(seq)


def mutate(seq, rate, rng):
    """Apply per-base substitutions at the given rate (substitutions preserve length and reading frame)"""
    if rate <= 0:
        return seq
    out = []
    for b in seq:
        out.append(b if rng.random() >= rate else rng.choice(BASES))
    return "".join(out)


def random_spacer(rng, lo=40, hi=180):
    return "".join(rng.choice(BASES) for _ in range(rng.randint(lo, hi)))


# ------------------------------------------------------------------ genome lineages
# (name, base substitution rate relative to the ancestor)
GENOMES = [
    ("SYN_OUT", 0.12),   # outgroup: most distant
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
        # The outgroup inherits fewer families to increase the distance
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
        # Add a few unique genes to each genome to fill the remaining target length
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
    ap = argparse.ArgumentParser(description="Generate synthetic genomes for smoke testing (5 genomes)")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--n-families", type=int, default=220)
    ap.add_argument("--target-kb", type=float, default=350,
                    help="approximate length per genome (kb, default 350)")
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()
    genomes = build_genomes(args.n_families, args.target_kb, args.seed)
    write_fasta(genomes, args.outdir)
    print("\n→ Generation complete. See test/run_smoke_test.sh for smoke test usage")


if __name__ == "__main__":
    main()
