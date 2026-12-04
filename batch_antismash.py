#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
batch_antismash.py -- Batch-run antiSMASH (for mixed batches of MAGs + reference genomes)
================================================================================

Features
--------
1. Batch execution: scan all genome FASTA files in the input folder and run antiSMASH one by one
2. Resume from checkpoint: if <output>/<genome_name>/<genome_name>.json already exists and is parseable,
   it is skipped automatically; after interruption, re-run the same command to resume; finished ones are not re-run
3. Result summary: after everything finishes, generates bgc_summary.csv with one row per genome, containing:
     contigs, genome_size_Mb          -- basic stats (size recomputed directly from FASTA, reliable)
     total_BGC                        -- total number of detected BGCs
     contig_edge_BGC                  -- number of BGCs on contig edges (assembly artifacts)
     filtered_BGC                     -- number of BGCs after removing contig-edge ones (used in main analysis)
     BGC_per_Mb, filtered_BGC_per_Mb  -- normalized by genome size
     BGC_types, filtered_BGC_types    -- counts per type (e.g. NRPS:2;terpene:1)
   If --completeness-table is provided, additionally outputs completeness and
   filtered_BGC_norm_comp = filtered_BGC / (completeness/100)

Usage
----
    python batch_antismash.py -i <genome folder> -o <output folder> -t <threads>

Examples
----
    # Basic usage (30 threads):
    conda activate genome_antismash
    python batch_antismash.py \
        -i ~/input_all/ \
        -o ~/output_seagrass/40_antismash/ \
        -t 30

    # With a genome quality table, output completeness-normalized columns:
    python batch_antismash.py \
        -i ~/input_all/ \
        -o ~/output_seagrass/40_antismash/ \
        -t 30 \
        --completeness-table ~/output_seagrass/01_quality/genome_quality_statistics.csv

    # Resume after interruption: simply re-run the same command; finished genomes will show [skip]

Notes
-----
- taxon defaults to bacteria; genefinding-tool defaults to prodigal (bacteria only)
- Supports .fna/.fasta/.fa/.fsa extensions (optionally .gz), case-insensitive
- Genome size is always recomputed from the input FASTA (antiSMASH JSON seq field varies across versions, unreliable)
- Region parsing prefers features (type==region), falling back to areas (entries are themselves regions);
  the two paths are mutually exclusive, so no double counting
- Completeness table matching is exact only (ignoring case/hyphen differences), avoiding mismatches between similar names (e.g. P_rose/P_roseA)
- Per-genome run log: <output>/logs/<genome_name>.log
- Batch master log: <output>/batch_antismash.log
- A single genome failure does not abort the batch; exit code is 1 if any failures occurred
"""

import argparse
import csv
import gzip
import json
import shlex
import shutil
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

FASTA_EXTS = {".fna", ".fasta", ".fa", ".fsa"}


# ------------------------------------------------------------------ Utility functions
def log(msg, logfile=None):
    """Print to both screen and the master log"""
    print(msg)
    if logfile:
        with open(logfile, "a", encoding="utf-8") as fh:
            fh.write(msg + "\n")


def find_genomes(input_dir):
    """Scan the input folder, return the FASTA list sorted ascending by size (small ones first, to expose problems quickly)"""
    genomes = []
    for p in sorted(input_dir.iterdir()):
        if not p.is_file():
            continue
        name = p.name.lower()
        stem_ext = name[:-3] if name.endswith(".gz") else name
        for ext in FASTA_EXTS:
            if stem_ext.endswith(ext):
                genomes.append(p)
                break
    genomes.sort(key=lambda p: p.stat().st_size)
    return genomes


def genome_stem(path):
    """MAG_001.fna.gz / MAG_001.fasta -> MAG_001"""
    name = path.name
    if name.lower().endswith(".gz"):
        name = name[:-3]
    for ext in FASTA_EXTS:
        if name.lower().endswith(ext):
            return name[: -len(ext)]
    return name


def find_result_json(outdir, stem):
    """Locate the result json belonging to this genome in the antiSMASH output dir (completion marker)"""
    if not outdir.is_dir():
        return None
    candidate = outdir / f"{stem}.json"
    if candidate.is_file():
        return candidate
    # Fallback: any json starting with stem
    for j in outdir.glob("*.json"):
        if j.stem.startswith(stem):
            return j
    return None


def fasta_size_mb(path):
    """Count FASTA bases directly, return Mb (supports .gz)"""
    op = gzip.open if str(path).endswith(".gz") else open
    total = 0
    with op(path, "rt") as fh:
        for line in fh:
            if not line.startswith(">"):
                total += len(line.strip())
    return total / 1e6


# --------------------------------------------------------- antiSMASH result parsing
def _iter_records(data):
    """Handle both json structures where records is a dict or a list"""
    records = data.get("records", {})
    if isinstance(records, dict):
        yield from records.values()
    elif isinstance(records, list):
        yield from records


def _rec_len(rec):
    """Get the record (contig) length; handles both seq forms: dict ({data,alphabet})/str"""
    seq = rec.get("seq")
    if isinstance(seq, dict):
        return len(seq.get("data", "") or "")
    if isinstance(seq, str):
        return len(seq)
    return int(rec.get("length") or 0)


def _iter_regions(rec):
    """Prefer taking BGCs from features (type==region); fall back to areas (entries are themselves regions)"""
    feats = [f for f in rec.get("features", []) if f.get("type") == "region"]
    if feats:
        for feat in feats:
            qual = feat.get("qualifiers", {})
            yield {
                "contig_edge": str(qual.get("contig_edge", ["false"])[0]).lower() == "true",
                "products": qual.get("product", ["unknown"]),
            }
        return
    # Fallback path: each areas entry is a region-level object (newer antiSMASH JSON)
    rec_len = _rec_len(rec)
    for area in rec.get("areas", []):
        yield {
            "contig_edge": area.get("start", 0) <= 1 or area.get("end", 0) >= rec_len > 0,
            "products": area.get("products", ["unknown"]),
        }


def parse_antismash_json(jpath):
    """Extract BGC statistics from an antiSMASH result json; return None on parse failure
    (Note: genome_size_Mb is a placeholder here; the main flow recomputes it from FASTA)"""
    try:
        with open(jpath, encoding="utf-8") as fh:
            data = json.load(fh)
    except Exception:
        return None

    n_contigs, regions = 0, []
    for rec in _iter_records(data):
        n_contigs += 1
        regions.extend(_iter_regions(rec))

    total = len(regions)
    edge = sum(1 for r in regions if r.get("contig_edge"))
    filtered = total - edge

    types_all, types_filtered = Counter(), Counter()
    for r in regions:
        for prod in r.get("products", []) or [r.get("product", "unknown")]:
            types_all[prod] += 1
            if not r.get("contig_edge"):
                types_filtered[prod] += 1

    fmt = lambda c: ";".join(f"{k}:{v}" for k, v in sorted(c.items())) or "none"
    return {
        "contigs": n_contigs,
        "total_BGC": total,
        "contig_edge_BGC": edge,
        "filtered_BGC": filtered,
        "BGC_types": fmt(types_all),
        "filtered_BGC_types": fmt(types_filtered),
    }


# ------------------------------------------------------- Completeness table (optional input)
def load_completeness_table(path):
    """Lenient matching: key column = one containing genome/mag/name/id (else first column); value column = one containing comp"""
    mapping = {}
    with open(path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.reader(fh)
        header = next(reader)
        key_idx, comp_idx = None, None
        for i, h in enumerate(header):
            hl = h.strip().lower()
            if key_idx is None and any(k in hl for k in ("genome", "mag", "name", "id")):
                key_idx = i
            if comp_idx is None and "comp" in hl:
                comp_idx = i
        if key_idx is None:
            key_idx = 0
        for row in reader:
            if len(row) <= max(key_idx, comp_idx):
                continue
            try:
                mapping[row[key_idx].strip()] = float(
                    row[comp_idx].strip() if comp_idx is not None else "")
            except ValueError:
                pass
    return mapping


def _norm_name(s):
    """Normalize a genome name: strip extension/path/whitespace, unify case and separators"""
    s = s.strip().lower()
    if "/" in s or "\\" in s:
        s = s.replace("\\", "/").rsplit("/", 1)[-1]
    for ext in (".fna", ".fasta", ".fa", ".fsa", ".gz"):
        if s.endswith(ext):
            s = s[:-len(ext)]
    for ch in "-_. ":
        s = s.replace(ch, "")
    return s


def lookup_completeness(stem, mapping):
    """Exact match -> normalized match (ignoring case/path/extension/separators); no substring guessing"""
    if stem in mapping:
        return mapping[stem]
    target = _norm_name(stem)
    for k, v in mapping.items():
        if _norm_name(k) == target:
            return v
    return None


# ---------------------------------------------------------------------- Main flow
def main():
    ap = argparse.ArgumentParser(
        description="Batch-run antiSMASH with checkpoint resume and BGC result summary",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("-i", "--input", required=True,
                    help="folder containing genome FASTA files")
    ap.add_argument("-o", "--output", required=True,
                    help="antiSMASH output root folder")
    ap.add_argument("-t", "--cpus", type=int, default=8,
                    help="threads per antiSMASH job")
    ap.add_argument("--taxon", default="bacteria",
                    choices=["bacteria", "eukaryota", "fungi"],
                    help="taxon")
    ap.add_argument("--genefinding-tool", default="prodigal",
                    help="gene prediction tool (bacteria defaults to prodigal)")
    ap.add_argument("--antismash-bin", default="antismash",
                    help="antiSMASH executable")
    ap.add_argument("--extra-args", default="",
                    help='extra arguments passed to antiSMASH (string, e.g. "--cb-general --fullhmmer")')
    ap.add_argument("--completeness-table", default="",
                    help="genome quality table CSV (with a completeness column), used to output normalized columns")
    args = ap.parse_args()

    input_dir = Path(args.input).expanduser()
    output_dir = Path(args.output).expanduser()
    if not input_dir.is_dir():
        sys.exit(f"[ERROR] Input folder does not exist: {input_dir}")
    (output_dir / "logs").mkdir(parents=True, exist_ok=True)
    main_log = output_dir / "batch_antismash.log"

    if shutil.which(args.antismash_bin) is None:
        sys.exit(f"[ERROR] Executable '{args.antismash_bin}' not found; run conda activate genome_antismash first")
    if args.taxon != "bacteria" and args.genefinding_tool == "prodigal":
        log("[WARN] prodigal is bacteria-only; for non-bacteria use --genefinding-tool glimmerhmm/none",
            main_log)

    comp_map = {}
    if args.completeness_table:
        comp_map = load_completeness_table(Path(args.completeness_table).expanduser())
        log(f"[INFO] Completeness table loaded, {len(comp_map)} records in total", main_log)

    genomes = find_genomes(input_dir)
    if not genomes:
        sys.exit(f"[ERROR] No FASTA found in {input_dir} (.fna/.fasta/.fa/.fsa, optionally .gz)")
    log(f"[INFO] Found {len(genomes)} genomes; taxon={args.taxon}, "
        f"genefinding={args.genefinding_tool}, cpus={args.cpus}", main_log)

    results, failed = {}, []

    for idx, gpath in enumerate(genomes, 1):
        stem = genome_stem(gpath)
        outdir = output_dir / stem
        rjson = find_result_json(outdir, stem)

        # -------- Checkpoint resume: skip if a parseable result json already exists
        if rjson is not None:
            stats = parse_antismash_json(rjson)
            if stats is not None:
                results[stem] = stats
                log(f"[{idx}/{len(genomes)}] [skip] {stem} (already has {rjson.name})", main_log)
                continue
            log(f"[{idx}/{len(genomes)}] [warn] {stem}: result json unparseable, will re-run", main_log)

        # -------- Run antiSMASH
        cmd = [args.antismash_bin,
               "--taxon", args.taxon,
               "--genefinding-tool", args.genefinding_tool,
               "--cpus", str(args.cpus),
               "--output-dir", str(outdir),
               str(gpath)]
        if args.extra_args:
            cmd += shlex.split(args.extra_args)

        runlog = output_dir / "logs" / f"{stem}.log"
        log(f"[{idx}/{len(genomes)}] [run ] {stem} ({gpath.stat().st_size/1e6:.1f} Mb)", main_log)
        t0 = time.time()
        with open(runlog, "w", encoding="utf-8") as lf:
            ret = subprocess.run(cmd, stdout=lf, stderr=lf).returncode
        dt = (time.time() - t0) / 60
        log(f"         -> {stem} done, took {dt:.1f} min (exit={ret})", main_log)

        if ret == 0:
            rjson = find_result_json(outdir, stem)
            stats = parse_antismash_json(rjson) if rjson else None
            if stats:
                results[stem] = stats
            else:
                failed.append((stem, "antiSMASH succeeded but result json not found/unparseable"))
        else:
            failed.append((stem, f"antiSMASH exit code {ret}, see logs/{stem}.log for details"))

    # -------- Recompute genome sizes from FASTA (the seq field in antiSMASH JSON varies across versions, unreliable)
    size_mb_of = {genome_stem(p): fasta_size_mb(p) for p in genomes}
    for stem, stats in results.items():
        mb = size_mb_of.get(stem, 0)
        stats["genome_size_Mb"] = round(mb, 2)
        stats["BGC_per_Mb"] = round(stats["total_BGC"] / mb, 3) if mb else ""
        stats["filtered_BGC_per_Mb"] = round(stats["filtered_BGC"] / mb, 3) if mb else ""

    # -------- Write summary table
    csv_path = output_dir / "bgc_summary.csv"
    fields = ["genome", "contigs", "genome_size_Mb", "total_BGC", "contig_edge_BGC",
              "filtered_BGC", "BGC_per_Mb", "filtered_BGC_per_Mb",
              "BGC_types", "filtered_BGC_types",
              "completeness", "filtered_BGC_norm_comp"]
    with open(csv_path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for stem in sorted(results):
            row = {"genome": stem, **results[stem]}
            comp = lookup_completeness(stem, comp_map) if comp_map else None
            if comp is not None:
                row["completeness"] = comp
                try:
                    row["filtered_BGC_norm_comp"] = round(
                        results[stem]["filtered_BGC"] / (comp / 100.0), 2)
                except ZeroDivisionError:
                    row["filtered_BGC_norm_comp"] = ""
            else:
                row["completeness"] = row["filtered_BGC_norm_comp"] = ""
            w.writerow({k: row.get(k, "") for k in fields})
    log(f"\n[INFO] Summary table written: {csv_path}", main_log)

    # -------- Final report
    log(f"[INFO] Completed {len(results)}/{len(genomes)} genomes", main_log)
    if failed:
        log(f"[WARN] {len(failed)} failures:", main_log)
        for stem, why in failed:
            log(f"    - {stem}: {why}", main_log)
        sys.exit(1)


if __name__ == "__main__":
    main()
