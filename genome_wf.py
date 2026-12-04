#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# ============================================================================
#
#  genome_wf.py — Integrated pipeline for genome omics analysis and species divergence-time inference
#  ============================================================
#
#  [Overview]
#    One-stop pipeline from genomic FASTA to the divergence-time tree, functional annotation, and gene-family dynamics:
#      Step 01  Genome quality assessment       (CheckM2 + barrnap + tRNAscan-SE)
#      Step 02  Protein-coding gene prediction  (Prodigal)
#      Step 03  ANI / AAI computation           (FastANI + CompareM)
#      Step 04  EggNOG-mapper functional annotation (incl. 04.1 metabolism/COG, 04.2 CAZy, 04.3 KEGG)
#      Step 05  AMR gene annotation             (RGI-CARD, incl. 05.5 CARD visualization)
#      Step 06  Homologous gene clustering      (OrthoFinder, incl. 06.5 UpSet plot)
#      Step 07  Multiple sequence alignment     (MAFFT, single-copy orthologs)
#      Step 08  Phylogenetic tree construction  (IQ-TREE, partition model MFP+MERGE, UFBoot)
#      Step 09  Divergence-time inference       (MCMCtree molecular clock + approximate likelihood)
#               ├── 09.2 Branch substitution-rate tree
#               ├── 09.3 Convergence diagnostics (5 independent chains + main chain, R̂ / ESS)
#               ├── 09.4 Prior sensitivity analysis (rgene_gamma / sigma2_gamma)
#               └── 09.5 Approximate-likelihood stability analysis
#      Step 10  Gene family expansion/contraction (CAFE5)
#      Step 11  Macroevolutionary rate analysis (BAMM)
#
#  [Basic usage]
#    python genome_wf.py -i <genome_dir> -o <output_dir> [options]
#
#    Minimal example (all steps, default 4 threads):
#      python genome_wf.py -i ./genomes/ -o ./results/
#
#    Molecular-clock dating (30 threads, skip functional annotation, stop at the divergence-time tree):
#      python genome_wf.py -i ./genomes/ -o ./results/ -t 30 \
#          --calibration-file calibrations.tsv \
#          --skip-eggnog --skip-rgi \
#          --stop-at 9
#
#  [Calibration file format] (--calibration-file, Tab-separated, three columns)
#    Col 1  Type        outgroup / root / mrca / tip
#    Col 2  Target      species names (multiple separated by commas; mrca requires >=2)
#    Col 3  Calibration e.g. '>7.5<10.0' (unit: 100 Myr); tip type uses the '@0.0' form
#    Examples:
#      outgroup	S_onei
#      mrca	S_onei,V_chol	>7.5<10.0
#      mrca	V_chol,P_swin	>0.6<2.0
#      mrca	A_vino,M_purp	>1.0<3.0
#    ※ mrca calibrations must satisfy the hierarchical self-consistency rule
#      "ancestor node age > descendant node age"; ranges may be expanded after querying databases such as TimeTree.
#
#  [Metadata file] (--metadata, CSV, two columns)
#    Genome,Is_Rep
#    NA4bin24,1        ← Is_Rep=1 marks a representative genome, included in CAFE5/BAMM
#    SA4bin29,0        ← Is_Rep=0 is display-only for the tree; pruned before CAFE5/BAMM
#    ※ Genomes not listed default to representative genomes (Is_Rep=1).
#    ※ Not needed when only building the time tree.
#
#  [Quick parameter reference]
#    -i / -o / -t        input genome dir / output dir / thread count (default 4)
#    --calibration-file  molecular-clock calibration file (TSV, see format above)
#    --stop-at N         stop after step N completes (1~11)
#    --only N            quick single-module mode (see below)
#    --skip-quality      skip Step 1 genome quality assessment
#    --skip-ani          skip Step 3 ANI/AAI
#    --skip-eggnog       skip Step 4 EggNOG (incl. 04.1~04.3 downstream analyses)
#    --skip-rgi          skip Step 5 RGI (incl. 05.5 visualization)
#    --metadata          CAFE5/BAMM representative-genome metadata (CSV, see format above)
#    --cafe-min-fraction CAFE5 family retention threshold (default 0.1, i.e. present in >=10% of species)
#    --mcmctree-rhos     MCMCtree sampling-proportion sensitivity list, e.g. "0.01,0.1,0.3"
#    --upset-min         UpSet plot minimum subset frequency (default 10)
#    --force             ignore checkpoint resume, force rerun of all steps
#    --checkm2-threads   dedicated thread count for CheckM2 (default 30)
#    --genome-ov-env     conda env for CheckM2 and other QA tools (default genome_ov)
#    --genome-egg-env    conda env for EggNOG (default genome_egg)
#    --eggnog-db-dir     EggNOG database path (default: emapper built-in path)
#    --rgi-db-dir        RGI local CARD database path
#    --skip-antismash    skip antismash
#    --antismash-env     antismash env (default genome_antismash)
#
#  [Quick single-module mode] (--only N, auto-fills prerequisites, exits when done)
#      1   Genome quality assessment      6   OrthoFinder
#      2   Prodigal protein prediction    7   MAFFT alignment
#      3   ANI/AAI                        41  Metabolic pathway heatmap + COG statistics
#      4   EggNOG annotation              42  CAZy analysis
#      5   RGI AMR genes                  43  KEGG analysis
#      7   MAFFT alignment                44  antiSMASH annotation
#      8   IQ-TREE tree building          55  CARD visualization
#      12  GC content report              65  UpSet plot
#      91  MCMCtree convergence diagnostics (requires Step 9 completed first)
#      92  MCMCtree prior sensitivity     (requires Step 9 completed first)
#      93  Approximate-likelihood stability (requires Step 9 completed first)
#
#  [Checkpoint resume]
#    Every step auto-detects existing result files and skips completed steps on rerun;
#    after adding/replacing genomes, --force rerun is required from OrthoFinder (Step 6) onward.
#
#  [Dependency environments] (conda/mamba, auto pre-checked at startup)
#    genome_ov    : checkm2, barrnap, tRNAscan-SE
#    genome_wf    : orthofinder, mafft, iqtree, mcmctree, cafe5, fastANI,
#                   comparem, prodigal, R (ggtree/BAMMtools/ggalluvial)
#                   pandas, numpy, matplotlib, biopython, scipy, upsetplot, pypdf
#    genome_egg   : emapper.py
#    genome_rgi   : rgi  (not needed with --skip-rgi)
#    genome_antismash : antismash (not needed with --skip-antismash)
#
#  [Main output files]
#    01_genome_quality/genome_quality_statistics.csv  quality summary (CheckM2 etc.)
#    01_genome_quality/gc_content.csv                 GC content report (ACGT count details)
#    03_fastani_comparem/ANI_Upper_Matrix.tsv         ANI upper-triangle matrix
#    03_fastani_comparem/AAI_Upper_Matrix.tsv         AAI upper-triangle matrix
#    03_fastani_comparem/Merged_ANI_AAI.xlsx          merged ANI+AAI table (two rows per cell: ANI/AAI)
#    08_iqtree/partitions.nex.treefile     ML tree (IQ-TREE)
#    09_mcmctree/FigTree.tre               divergence-time tree (directly importable into FigTree/iTOL)
#    09_mcmctree/molecular_rate_tree.pdf   branch molecular-rate tree
#    09_mcmctree/convergence/              convergence diagnostics summary (R̂ / ESS)
#    09_mcmctree/prior_sensitivity/        prior sensitivity summary
#    09_mcmctree/sensitivity_wide.csv      rho sampling-proportion sensitivity wide table
#    10_cafe5/                             CAFE5 expansion/contraction results and plots
#    11_bamm/                              BAMM rate analysis results and plots
#    rename_map.json                       tree-order rename map (01_species name)
#
#  [Typical usage examples]
#
#    ① Full pipeline run (incl. functional annotation, CAFE5, BAMM, default 4 threads):
#      python genome_wf.py -i ./genomes/ -o ./results/
#
#    ② Dedicated molecular-clock dating (skip annotation, run up to the time tree):
#      python genome_wf.py -i ./genomes/ -o ./results/ -t 30 \
#          --calibration-file calibrations.tsv --skip-eggnog --skip-rgi --stop-at 9
#
#    ③ Rerun after adding/replacing genomes (--force required from OrthoFinder onward):
#      python genome_wf.py -i ./genomes/ -o ./results/ -t 30 \
#          --calibration-file calibrations.tsv --skip-eggnog --skip-rgi --stop-at 9 --force
#
#    ④ After the time tree, run convergence diagnostics / prior sensitivity (checkpoint resume, second-level backfill of prerequisites):
#      python genome_wf.py -i ./genomes/ -o ./results/ --only 91
#      python genome_wf.py -i ./genomes/ -o ./results/ --only 92
#
#    ⑤ After the time tree, separately run CAFE5 gene-family expansion/contraction analysis
#      (remove --stop-at; completed steps auto-skip, only Step 10 executes):
#      python genome_wf.py -i ./genomes/ -o ./results/ -t 30 \
#          --calibration-file calibrations.tsv --skip-eggnog --skip-rgi
#
#    ⑥ When CAFE5/BAMM needs pruning (keep only representatives among multiple close genomes for family dynamics):
#      python genome_wf.py -i ./genomes/ -o ./results/ -t 30 \
#          --calibration-file calibrations.tsv --skip-eggnog --skip-rgi \
#          --metadata metadata.csv
#      # metadata.csv format: Genome,Is_Rep two columns; Is_Rep=1 participates in analysis, 0 display-only
#
#    ⑦ Plot a single module such as the UpSet plot / metabolism heatmap (prerequisites auto-filled):
#      python genome_wf.py -i ./genomes/ -o ./results/ --only 65
#      python genome_wf.py -i ./genomes/ -o ./results/ --only 41
#
# ============================================================================


import os
import sys
import glob
import subprocess
import argparse
import re
import shutil
from collections import defaultdict
import io
import shlex
import json
import time
import uuid
import tempfile

_CORE_LIBS_AVAILABLE = True
_MISSING_LIB_NAME = ""
try:
    import pandas as pd
    import numpy as np
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    from Bio import Phylo, SeqIO
    try:
        from PyPDF2 import PdfMerger
    except ImportError:
        try:
            from pypdf import PdfMerger  # pypdf <= 4.x
        except ImportError:
            # pypdf >= 5 removed PdfMerger; use PdfWriter as an equivalent replacement (append/write interfaces identical)
            from pypdf import PdfWriter as _PdfWriter

            class PdfMerger:
                def __init__(self):
                    self._writer = _PdfWriter()

                def append(self, fileobj):
                    self._writer.append(fileobj)

                def write(self, fileobj):
                    self._writer.write(fileobj)

                def close(self):
                    pass
except ImportError as e:
    _CORE_LIBS_AVAILABLE = False
    _MISSING_LIB_NAME = e.name


# ======================================================================
# Global log & spinner waiting
# ======================================================================
GLOBAL_LOG_FILE = None

def run_tool_with_spinner(cmd, step_name, log_file, shell=False, env=None, cwd=None):
    """Run a command in the background, write output to the log, and show a spinner animation in the main thread"""
    try:
        with open(log_file, 'a') as log_f:
            log_f.write(f"\n\n>>> [{step_name}] Started executing: {cmd}\n")
            proc = subprocess.Popen(cmd, stdout=log_f, stderr=log_f,
                                   shell=shell, env=env, cwd=cwd)
    except Exception as e:
        fail(f"[{step_name}] Failed to start: {e}")
        return False
    spinner = ['|', '/', '-', '\\']
    idx = 0
    while proc.poll() is None:
        sys.stdout.write(f"\r {spinner[idx % 4]} {step_name} running...")
        sys.stdout.flush()
        time.sleep(0.2)
        idx += 1
    sys.stdout.write(f"\r{' ' * 60}\r")
    sys.stdout.flush()
    if proc.returncode == 0:
        return True
    else:
        fail(f"[{step_name}] Run failed (return code: {proc.returncode})")
        return False

   
# ======================================================================
# Unified output formatting utilities
# ======================================================================
_W = 60

class ErrorTracker:
    """Automatically collect all fail() calls and report them together at the end of the pipeline."""
    def __init__(self):
        self.errors = []

    def record(self, msg):
        self.errors.append(msg)

    def has_errors(self):
        return len(self.errors) > 0

    def report(self):
        if not self.errors:
            return
        n = len(self.errors)
        print()
        print("=" * _W)
        print(f" ⚠  The following {n} modules/steps have issues; please check the logs above:")
        print("=" * _W)
        for i, msg in enumerate(self.errors, 1):
            print(f"  {i:2d}. ✖ {msg}")
        print("=" * _W)

ERRORS = ErrorTracker()

def banner(title):
    print()
    print("=" * _W)
    print(f"  {title}")
    print("=" * _W)

def step_banner(num, title):
    print()
    print("=" * _W)
    print(f"🧬 [Step {num}] {title}")
    print("=" * _W)

def module_banner(num, title):
    print()
    print("=" * _W)
    print(f"🚀 [Module {num:02d}] {title}")
    print("=" * _W)

def ok(text):
    print(f"  ✔ {text}")

def fail(text):
    ERRORS.record(text)  
    print(f"  ✖ {text}")

def info(text):
    print(f"  → {text}")

def skip(text):
    print(f"  ⊘ {text}")

def check_stop_at(current_step, stop_step):
    """Check whether the run should stop at this step"""
    if stop_step > 0 and current_step >= stop_step:
        banner(f"🛑 Reached Step {current_step}; stopping per the --stop-at {stop_step} option")
        sys.exit(0)

def done(text="Done"):
    print(f"  ✔ {text}")

        
# ======================================================================
# Precise environment management module
# ======================================================================
class CondaEnvManager:
    """Manage tool invocations across multiple conda/mamba environments, avoiding global PATH pollution."""
    _instance = None

    def __new__(cls):
        if cls._instance is None:
            cls._instance = super().__new__(cls)
            cls._instance._env_cache = {}
        return cls._instance

    def get_env_bin(self, env_name):
        if env_name in self._env_cache:
            return self._env_cache[env_name]
        try:
            for exe in ("mamba", "conda"):
                result = subprocess.run(f"{exe} info --envs", shell=True, capture_output=True, text=True)
                if result.returncode == 0:
                    for line in result.stdout.split('\n'):
                        if line.strip().endswith(env_name):
                            env_path = line.split()[-1]
                            bin_dir = os.path.join(env_path, "bin")
                            if os.path.isdir(bin_dir):
                                self._env_cache[env_name] = bin_dir
                                return bin_dir
                    break
        except Exception as e:
            info(f"[Env manager] Failed to query '{env_name}': {e}")
        self._env_cache[env_name] = None
        return None

    def get_tool_path(self, env_name, tool_name):
        env_bin = self.get_env_bin(env_name)
        if env_bin:
            path = os.path.join(env_bin, tool_name)
            if os.path.exists(path):
                return path
        if not tool_name.endswith('.py'):
            if env_bin:
                py_path = os.path.join(env_bin, tool_name + '.py')
                if os.path.exists(py_path):
                    return py_path
            # Fallback: search the system PATH (e.g. /usr/local/bin)
            system_path = shutil.which(tool_name)
            if system_path:
                return system_path
        return None

    def build_cmd(self, env_name, tool_name, *args):
        tool_path = self.get_tool_path(env_name, tool_name)
        if not tool_path:
            raise FileNotFoundError(f"[Env manager] Tool not found: '{tool_name}' (env: '{env_name}')")
        return [tool_path] + list(args)

    def run_with_conda_run(self, env_name, cmd_str, **kwargs):
        exe = "mamba" if shutil.which("mamba") else "conda"
        full_cmd = f"{exe} run -n {env_name} {cmd_str}"
        return subprocess.run(full_cmd, shell=True, **kwargs)

    def run_tool(self, env_name, tool_name, args,
                 log_file=None, cwd=None, spinner_name=None):
        """
        Safely execute a tool in the specified environment via conda run.
        Fully inherits environment variables (PATH, LD_LIBRARY_PATH, etc.), resolving sub-invocation and shared-library issues.
        """
        exe = "mamba" if shutil.which("mamba") else "conda"
        cmd_parts = [tool_name] + list(args)
        cmd_str = " ".join(shlex.quote(p) for p in cmd_parts)
        full_cmd = f"{exe} run -n {env_name} {cmd_str}"
        if log_file and spinner_name:
            success = run_tool_with_spinner(
                full_cmd, spinner_name, log_file,
                shell=True, cwd=cwd
            )
            return subprocess.CompletedProcess(
                args=full_cmd,
                returncode=0 if success else 1,
                stdout=b'',
                stderr=b''
            )
        else:
            return subprocess.run(
                full_cmd, shell=True,
                capture_output=True, cwd=cwd
            )

    def validate_environments(self, required_envs):
        banner("🔍 [Env pre-check] Checking all required conda/mamba environments...")
        all_ok = True
        for env_name, tools in required_envs.items():
            env_bin = self.get_env_bin(env_name)
            if env_bin:
                print(f"  ✔ [{env_name}] {env_bin}")
                for tool in tools:
                    found = os.path.exists(os.path.join(env_bin, tool))
                    print(f"      {'✔' if found else '✖'} {tool}")
                    if not found:
                        all_ok = False
            else:
                print(f"  ✖ [{env_name}] Environment not found!")
                all_ok = False
        if all_ok:
            print("  ✔ All environment checks passed!")
        else:
            print("  ⚠ Some environments/tools are missing; later steps may fail.")
        return all_ok


def get_conda_env_bin(env_name):
    """Get the bin directory path of the given conda env; return None on failure"""
    try:
        result = subprocess.run(
            "conda info --envs", shell=True, capture_output=True, text=True
        )
        for line in result.stdout.split('\n'):
            if line.strip().endswith(env_name):
                env_path = line.split()[-1]
                bin_dir = os.path.join(env_path, "bin")
                if os.path.isdir(bin_dir):
                    return bin_dir
    except Exception:
        pass
    return None


def run_checkm2(genome_file, output_dir, threads=30, env_name="genome_ov", env_mgr=None):
    """Run CheckM2 on a single genome (precise env invocation)"""
    parent_dir = os.path.dirname(output_dir)
    genome_base = os.path.splitext(os.path.basename(genome_file))[0]
    checkm2_input_dir = os.path.join(parent_dir, f"checkm2_input_{genome_base}")
    
    if not os.path.exists(checkm2_input_dir):
        os.makedirs(checkm2_input_dir, exist_ok=True)
    target_link = os.path.join(checkm2_input_dir, os.path.basename(genome_file))
    if not os.path.exists(target_link):
        os.symlink(os.path.abspath(genome_file), target_link)

    args = [
        "predict",
        "--threads", str(threads),
        "--input", checkm2_input_dir,
        "--output-directory", output_dir,
    ]
    try:
        result = env_mgr.run_tool(
            env_name, "checkm2", args,
            log_file=GLOBAL_LOG_FILE,
            spinner_name="CheckM2"
        )
        if result.returncode != 0:
            raise subprocess.CalledProcessError(result.returncode, "checkm2")
        ok(f"CheckM2 finished: {os.path.basename(genome_file)}")
        return True
    except subprocess.CalledProcessError as e:
        fail(f"CheckM2 failed: {genome_file}")
        stderr_msg = e.stderr.decode("utf-8", errors="ignore") if e.stderr else ""
        info(f"STDERR: {stderr_msg}")
        return False


def calc_gc_content(fasta_path):
    """Compute GC content directly from a fasta file.

    Only counts the four bases A/G/C/T in the sequences (case-insensitive), skips
    header lines starting with ">" as well as N and other ambiguous bases;
    GC content = (G+C)/(A+G+C+T) x 100, rounded to two decimals (percentage).
    """
    g = c = at = 0
    try:
        with open(fasta_path, "r", encoding="utf-8", errors="ignore") as f:
            for line in f:
                if not line or line.startswith(">"):
                    continue
                l = line.upper()
                g += l.count("G")
                c += l.count("C")
                at += l.count("A")
                at += l.count("T")
    except Exception as e:
        fail(f"GC content calculation failed: {fasta_path}: {e}")
        return "N/A"
    total = g + c + at
    if total == 0:
        fail(f"No A/G/C/T bases detected in fasta: {fasta_path}")
        return "N/A"
    return round((g + c) / total * 100, 2)


def run_gc_content_report(input_dir, output_dir, force=False):
    """Generate a GC content summary report for all input genomes (01_genome_quality/gc_content.csv).

    Columns: Genome_Name, GC_Content(%), ACGT_Total, G_Count, C_Count.
    Only the four bases A/G/C/T are counted (N and other ambiguous bases are excluded from the denominator),
    GC content = (G+C)/(A+G+C+T) × 100, as a percentage rounded to two decimals.
    """
    gc_dir = os.path.join(output_dir, "01_genome_quality")
    os.makedirs(gc_dir, exist_ok=True)
    gc_csv = os.path.join(gc_dir, "gc_content.csv")
    if not force and os.path.exists(gc_csv):
        skip("[Step 01.1] GC content report — already exists, skipping")
        return gc_csv

    genome_files = []
    for ext in (".fna", ".fasta", ".fa", ".FNA", ".FASTA", ".FA"):
        genome_files.extend(glob.glob(os.path.join(input_dir, f"*{ext}")))
    genome_files = sorted(set(genome_files))
    if not genome_files:
        skip("No genome files found; skipping GC content report")
        return None

    step_banner("01.1", "GC content summary report")
    rows = []
    for i, fa in enumerate(genome_files, 1):
        name = os.path.splitext(os.path.basename(fa))[0]
        g = c = at = 0
        try:
            with open(fa, "r", encoding="utf-8", errors="ignore") as f:
                for line in f:
                    if not line or line.startswith(">"):
                        continue
                    l = line.upper()
                    g += l.count("G")
                    c += l.count("C")
                    at += l.count("A")
                    at += l.count("T")
        except Exception as e:
            fail(f"GC content calculation failed: {fa}: {e}")
        total = g + c + at
        gc_pct = round((g + c) / total * 100, 2) if total else "N/A"
        if not total:
            fail(f"No A/G/C/T bases detected in fasta: {fa}")
        rows.append({"Genome_Name": name, "GC_Content(%)": gc_pct,
                     "ACGT_Total": total, "G_Count": g, "C_Count": c})
        info(f"[{i}/{len(genome_files)}] {name}: GC = {gc_pct}%  (ACGT {total} bp, G {g}, C {c})")

    pd.DataFrame(rows).to_csv(gc_csv, index=False, encoding="utf-8-sig")
    ok(f"GC content report saved: {gc_csv}")
    return gc_csv


def parse_checkm2_report(report_path):
    """Parse CheckM2's quality_report.tsv"""
    try:
        df = pd.read_csv(report_path, sep="\t")
        if df.empty:
            return None
        row = df.iloc[0]
        return {
            "Total_Contigs": row.get("Total_Contigs", "N/A"),
            "Genome_Size": row.get("Genome_Size", "N/A"),
            "GC_Content": row.get("GC_Content", "N/A"),
            "Completeness": row.get("Completeness", "N/A"),
            "Contamination": row.get("Contamination", "N/A"),
            "Total_Coding_Sequences": row.get("Total_Coding_Sequences", "N/A"),
            "Contig_N50": row.get("Contig_N50", "N/A"),
            "Max_Contig_Length": row.get("Max_Contig_Length", "N/A"),
        }
    except Exception as e:
        fail(f"Error parsing CheckM2 report: {report_path}: {e}")
        return None


def count_rrna_trna(genome_file, rrna_output_dir, env_name="genome_ov", env_mgr=None):
    """Count rRNA and tRNA (precise env invocation)"""
    rrna_5s = rrna_16s = rrna_23s = trna_count = 0
    os.makedirs(rrna_output_dir, exist_ok=True)
    genome_name = os.path.splitext(os.path.basename(genome_file))[0]
    rrna_fasta_path = os.path.join(rrna_output_dir, f"{genome_name}_rRNA.fasta")

    rrna_args = ["--quiet", "--threads", "1", "--outseq", rrna_fasta_path, genome_file]
    rrna_result = env_mgr.run_tool(env_name, "barrnap", rrna_args)

    rrna_stdout = rrna_result.stdout.decode("utf-8", errors="ignore") if rrna_result.stdout else ""
    if rrna_result.returncode == 0:
        for line in rrna_stdout.split("\n"):

            if line and not line.startswith("#"):
                if "5S_rRNA" in line:
                    rrna_5s += 1
                elif "16S_rRNA" in line:
                    rrna_16s += 1
                elif "23S_rRNA" in line:
                    rrna_23s += 1
    else:
        fail(f"barrnap failed: {genome_file}")

    trna_result = env_mgr.run_tool(env_name, "tRNAscan-SE", ["-B", "-Q", genome_file])

    trna_stdout = trna_result.stdout.decode("utf-8", errors="ignore") if trna_result.stdout else ""
    if trna_result.returncode == 0:
        trna_lines = [l for l in trna_stdout.split("\n") if l and not l.startswith("#") and l.strip()]
        trna_count = len(trna_lines)
    else:
        fail(f"tRNAscan-SE failed: {genome_file}")

    rrna_total = rrna_5s + rrna_16s + rrna_23s
    return rrna_5s, rrna_16s, rrna_23s, rrna_total, trna_count


def run_genome_quality_assessment(input_dir, output_dir, threads=30, env_name="genome_ov", env_mgr=None, force=False):
    quality_dir = os.path.join(output_dir, "01_genome_quality")
    rrna_dir = os.path.join(quality_dir, "rRNA_sequences")
    os.makedirs(rrna_dir, exist_ok=True)

    genome_files = []
    for ext in (".fna", ".fasta", ".fa", ".FNA", ".FASTA", ".FA"):
        genome_files.extend(glob.glob(os.path.join(input_dir, f"*{ext}")))
    genome_files = sorted(set(genome_files))

    if not genome_files:
        print(f"[Step 01] No genome files found in {input_dir}; skipping.")
        return

    info(f"Invoking tools from '{env_name}' via exact paths")
    step_banner(1, f"Genome quality assessment ({len(genome_files)} genomes in total)")

    # ══════════════════════════════════════════════════════════
    # Step 1a: batch CheckM2 run (replaces the per-genome loop, much more efficient)
    # ══════════════════════════════════════════════════════════
    checkm2_input_dir = os.path.join(quality_dir, "checkm2_input_all")
    checkm2_output_dir = os.path.join(quality_dir, "checkm2_output_all")
    checkm2_report = os.path.join(checkm2_output_dir, "quality_report.tsv")

    # Prepare a unified input directory (symlinks to all genomes)
    if os.path.exists(checkm2_input_dir):
        shutil.rmtree(checkm2_input_dir)
    os.makedirs(checkm2_input_dir, exist_ok=True)
    for gf in genome_files:
        original_name = os.path.basename(gf)
        # ★ Fix: CheckM2 does not recognize the .fa extension; rename uniformly to .fna
        name_root, name_ext = os.path.splitext(original_name)
        if name_ext.lower() == '.fa':
            target_name = name_root + '.fna'
        else:
            target_name = original_name
        target_link = os.path.join(checkm2_input_dir, target_name)
        os.symlink(os.path.abspath(gf), target_link)

    # Decide whether CheckM2 needs to run (supports checkpoint resume)
    need_run_checkm2 = True
    if not force and os.path.exists(checkm2_report):
        try:
            df_existing = pd.read_csv(checkm2_report, sep="\t")
            if len(df_existing) >= len(genome_files):
                need_run_checkm2 = False
                skip(f"CheckM2 batch results already exist ({len(df_existing)} genomes); skipping run")
        except Exception:
            need_run_checkm2 = True

    if need_run_checkm2:
        if os.path.exists(checkm2_output_dir):
            shutil.rmtree(checkm2_output_dir)
        os.makedirs(checkm2_output_dir, exist_ok=True)

        info(f"Running CheckM2 in batch ({len(genome_files)} genomes in total)...")
        cmd = env_mgr.build_cmd(
            env_name, "checkm2", "predict",
            "--threads", str(threads),
            "--input", checkm2_input_dir,
            "--output-directory", checkm2_output_dir,
        )
        global GLOBAL_LOG_FILE
        try:
            if GLOBAL_LOG_FILE:
                with open(GLOBAL_LOG_FILE, 'a') as log_f:
                    subprocess.run(cmd, check=True, stdout=log_f, stderr=log_f)
            else:
                subprocess.run(cmd, check=True, capture_output=True)
            ok("CheckM2 batch run completed")
        except subprocess.CalledProcessError as e:
            fail("CheckM2 batch run failed")
            stderr_msg = e.stderr.decode("utf-8", errors="ignore") if e.stderr else ""
            info(f"STDERR: {stderr_msg}")

    # Parse the CheckM2 batch report
    checkm2_results = {}
    if os.path.exists(checkm2_report):
        try:
            df_checkm2 = pd.read_csv(checkm2_report, sep="\t")
            for _, row in df_checkm2.iterrows():
                # The CheckM2 Name column holds the file name (without extension), e.g. P_damselae
                genome_name = str(row.get("Name", "")).strip()
                checkm2_results[genome_name] = {
                    "Total_Contigs": row.get("Total_Contigs", "N/A"),
                    "Genome_Size": row.get("Genome_Size", "N/A"),
                    "GC_Content": row.get("GC_Content", "N/A"),
                    "Completeness": row.get("Completeness", "N/A"),
                    "Contamination": row.get("Contamination", "N/A"),
                    "Total_Coding_Sequences": row.get("Total_Coding_Sequences", "N/A"),
                    "Contig_N50": row.get("Contig_N50", "N/A"),
                    "Max_Contig_Length": row.get("Max_Contig_Length", "N/A"),
                }
            ok(f"CheckM2 report parsed: {len(checkm2_results)} genomes")
        except Exception as e:
            fail(f"Failed to parse the CheckM2 report: {e}")
    else:
        fail("CheckM2 report file not found; all genomes will lack quality info")

    # ══════════════════════════════════════════════════════════
    # Step 1b: per-genome rRNA/tRNA counting + result summary
    # ══════════════════════════════════════════════════════════
    results = []
    for idx, genome_file in enumerate(genome_files, 1):
        name = os.path.basename(genome_file)
        genome_base = os.path.splitext(name)[0]
        info(f"[{idx}/{len(genome_files)}] rRNA/tRNA analysis: {name}")

        r5, r16, r23, rtotal, trna = count_rrna_trna(
            genome_file, rrna_dir, env_name=env_name, env_mgr=env_mgr)

        # Look up in the batch results (compatible with the Name column with/without extension)
        checkm2_info = checkm2_results.get(genome_base) or checkm2_results.get(name)

        if checkm2_info:
            gc_percent = calc_gc_content(genome_file)
            results.append({
                "Genome_Name": name,
                "Total_Contigs": checkm2_info["Total_Contigs"],
                "Genome_Size": checkm2_info["Genome_Size"],
                "GC_Content": gc_percent,
                "5S_rRNA_Count": r5,
                "16S_rRNA_Count": r16,
                "23S_rRNA_Count": r23,
                "Total_rRNA_Count": rtotal,
                "tRNA_Count": trna,
                "Completeness": checkm2_info["Completeness"],
                "Contamination": checkm2_info["Contamination"],
                "Total_Coding_Sequences": checkm2_info["Total_Coding_Sequences"],
                "Contig_N50": checkm2_info["Contig_N50"],
                "Max_Contig_Length": checkm2_info["Max_Contig_Length"],
            })
            ok(f"{name} — Completeness {checkm2_info['Completeness']}, Contamination {checkm2_info['Contamination']}, rRNA {rtotal}, tRNA {trna}")
        else:
            fail(f"{name} — CheckM2 result not found")

    # Clean up intermediate files
    if os.path.exists(checkm2_input_dir):
        try:
            shutil.rmtree(checkm2_input_dir)
        except Exception:
            pass
    # Clean up per-genome temp directories left over from older versions
    for old_dir in glob.glob(os.path.join(quality_dir, "checkm2_tmp_*")):
        try:
            shutil.rmtree(old_dir)
        except Exception:
            pass
    for old_dir in glob.glob(os.path.join(quality_dir, "checkm2_input_*")):
        if old_dir != checkm2_input_dir:  # don't delete the just-created one (already deleted above, just to be safe)
            try:
                shutil.rmtree(old_dir)
            except Exception:
                pass
    for fai in glob.glob(os.path.join(input_dir, "*.fai")):
        try:
            os.remove(fai)
        except Exception:
            pass

    if results:
        pd.DataFrame(results).to_csv(
            os.path.join(quality_dir, "genome_quality_statistics.csv"), index=False)
        ok("Genome quality statistics saved")
    ok(f"rRNA sequences saved to: {rrna_dir}")


def run_prodigal(input_dir, output_dir, threads, env_mgr):
    """Run Prodigal protein prediction"""
    prodigal_dir = os.path.join(output_dir, "02_prodigal")
    prodigal_done = os.path.exists(prodigal_dir) and len(glob.glob(os.path.join(prodigal_dir, "*.faa"))) > 0
    if prodigal_done:
        skip("[Step 02] Prodigal protein prediction — skipped")
        return
        
    os.makedirs(prodigal_dir, exist_ok=True)
    fna_files = []
    for ext in (".fna", ".fasta", ".fa", ".FNA", ".FASTA", ".FA"):
        fna_files.extend(glob.glob(os.path.join(input_dir, f"*{ext}")))
    fna_files = sorted(set(fna_files))
    if not fna_files:
        fail(f"No genome files found in {input_dir}!")
        return
        
    step_banner(2, f"Prodigal protein prediction ({len(fna_files)} genomes in total)")
        
    for idx, fna in enumerate(fna_files, 1):
        base = os.path.splitext(os.path.basename(fna))[0]
        faa = os.path.join(prodigal_dir, f"{base}.faa")
        faa_tmp = os.path.join(prodigal_dir, f"{base}.tmp.faa")
        if os.path.exists(faa):
            skip(f"[{idx}/{len(fna_files)}] {base}")
            continue
        info(f"[{idx}/{len(fna_files)}] Predicting: {base}")
        result = env_mgr.run_tool("genome_wf", "prodigal", ["-i", fna, "-a", faa_tmp, "-p", "single", "-q"],
                                  log_file=GLOBAL_LOG_FILE, spinner_name=f"Prodigal {base}")
        if result.returncode != 0:
            fail(f"Prodigal failed: {base}")
            continue

        with open(faa_tmp, 'r') as fin, open(faa, 'w') as fout:
            count = 1
            for line in fin:
                if line.startswith(">"):
                    fout.write(f">{base}|{count}\n")
                    count += 1
                else:
                    fout.write(line.rstrip('\n').rstrip('*') + '\n')
        os.remove(faa_tmp)
        ok(f"[{idx}/{len(fna_files)}] {base} ({count - 1} genes)")
    done("All Prodigal protein predictions completed")


def run_cmd(cmd, step_name, check_file=None, env=None, cwd=None):
    """Run a shell command with checkpoint resume (auto spinner and logging)"""
    global GLOBAL_LOG_FILE
    if check_file and os.path.exists(check_file):
        skip(f"[{step_name}] {os.path.basename(check_file)}, skipping")
        return
    is_shell = isinstance(cmd, str)
    if GLOBAL_LOG_FILE:
        if not run_tool_with_spinner(cmd, step_name, GLOBAL_LOG_FILE, shell=is_shell, env=env, cwd=cwd):
            sys.exit(1)
    else:
        try:
            subprocess.run(cmd, shell=is_shell, check=True, env=env, cwd=cwd)
        except subprocess.CalledProcessError as e:
            fail(f"[{step_name}] Run failed: {e}")
            sys.exit(1)


def read_fasta(file_path, extract_species=False):
    """Read a FASTA file; extract species names automatically when extract_species=True"""
    seqs = {}
    with open(file_path, 'r') as f:
        name = ""
        seq = []
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(seq)
                raw_name = line[1:].split()[0]
                # Parse the custom "Species|GeneID" format we used in the Prodigal step
                if extract_species and '|' in raw_name:
                    name = raw_name.split('|')[0]
                else:
                    name = raw_name
                seq = []
            else:
                seq.append(line)
        if name:
            seqs[name] = "".join(seq)
    return seqs


def concatenate_alignments(aln_files, out_fasta, out_partition=None):
    """Concatenate multiple single-copy gene alignments head-to-tail into a supermatrix and generate a partition file"""
    taxa = set()
    aln_data = {}
    aln_lengths = {}  # ★ Added: record the aligned length of each gene
    for aln in aln_files:
        seqs = read_fasta(aln, extract_species=True)
        taxa.update(seqs.keys())
        aln_data[aln] = seqs
        aln_lengths[aln] = len(list(seqs.values())[0]) if seqs else 0  # ★ Added

    concat_seqs = {t: "" for t in taxa}
    for aln in aln_files:
        seqs = aln_data[aln]
        aln_len = aln_lengths[aln]  # ★ Changed: use the recorded length
        for t in taxa:
            if t in seqs:
                concat_seqs[t] += seqs[t]
            else:
                # Handle possibly missing sequences, pad with '-' 
                concat_seqs[t] += "-" * aln_len

    with open(out_fasta, "w") as f:
        for t, seq in concat_seqs.items():
            f.write(f">{t}\n{seq}\n")
            
    # ★ Added: if a partition file output path is given, generate partitions.nex (NEXUS format)
    if out_partition:
        offset = 1  # IQ-TREE partition coordinates start at 1
        with open(out_partition, "w") as f:
            f.write("#NEXUS\n")
            f.write("Begin sets;\n")
            for aln in aln_files:
                base = os.path.splitext(os.path.basename(aln))[0]
                aln_len = aln_lengths[aln]
                if aln_len > 0:
                    f.write(f"  CHARSET {base} = {offset}-{offset + aln_len - 1};\n")
                    offset += aln_len
            f.write("End;\n")


def fasta_to_phylip(fasta_file, phylip_file, tip_calib_map=None):
    """Convert FASTA into the Phylip format required by MCMCtree"""
    seqs = read_fasta(fasta_file)
    num_seqs = len(seqs)
    if num_seqs == 0: return
    seq_len = len(list(seqs.values())[0])
    with open(phylip_file, 'w') as f:
        f.write(f" {num_seqs} {seq_len}\n")
        for name, seq in seqs.items():
            # ★ Iron rule: PAML MCMCtree requires tree and sequence names to match literally!
            # If the tree has V_chol@0.0, the sequence name must be V_chol@0.0 too
            if tip_calib_map and name in tip_calib_map:
                name += tip_calib_map[name]
            f.write(f"{name}  {seq}\n")


def parse_calibrations(cal_file):
    calibrations = []
    outgroups = []
    tip_calib_map = {}
    if not cal_file or not os.path.exists(cal_file):
        return calibrations, outgroups, tip_calib_map
    with open(cal_file, 'r', encoding='utf-8-sig') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'): continue
            parts = line.split('\t')
            if len(parts) < 2: continue
            cal_type = parts[0].strip().lower()
            targets_str = parts[1].strip()
            cal_str = parts[2].strip() if len(parts) > 2 else ""
            targets = [t.strip() for t in targets_str.split(',') if t.strip()]
            if cal_type == 'outgroup':
                outgroups.extend(targets)
            elif cal_type == 'tip':
                # ★ Collect the tip calibration map for fasta_to_phylip
                if targets and cal_str:
                    tip_calib_map[targets[0]] = cal_str
                calibrations.append({'type': cal_type, 'targets': targets, 'string': cal_str})
            else:
                calibrations.append({'type': cal_type, 'targets': targets, 'string': cal_str})
    return calibrations, outgroups, tip_calib_map


def format_mcmctree_tree(in_tree, out_tree, rename_map=None, calibrations=None, outgroups=None):
    """Generic MCMCtree tree handler: inject calibration points and export clean Newick"""
    from Bio import Phylo as BioPhylo

    # 1. Read the tree
    try:
        tree = BioPhylo.read(in_tree, 'newick')
    except Exception as e:
        fail(f"Failed to read the tree file: {e}")
        return

    # 2. Clean the tree: strip branch lengths, confidence values, comments
    for clade in tree.find_clades():
        clade.branch_length = None
        clade.confidence = None
        clade.comment = None

    # 3. Outgroup handling and root bifurcation
    if outgroups:
        og_tips = [t for t in tree.get_terminals() if t.name in outgroups]
        if len(og_tips) >= 1:
            mrca_og = og_tips[0] if len(og_tips) == 1 else tree.common_ancestor(og_tips)
            if mrca_og != tree.root:
                tree.root_with_outgroup(mrca_og)
                info(f"Rerooted the tree with outgroup {[t.name for t in og_tips]}")
            else:
                info("Outgroup already at the root; no rerooting needed")
        else:
            info(f"Warning: specified outgroup {outgroups} not found in the tree; skipping bifurcation")

    # 4. Inject calibration points (appended directly to node names, no UUID tags)
    root_calibration = None  # ★ Key: initialize the root calibration variable
    
    if calibrations:
        for cal in calibrations:
            target_clade = None
            cal_type = cal['type']
            targets = cal['targets']
            cal_str = cal['string']
            needs_quote = not cal_str.startswith('@')

            if cal_type == 'root':
                # Root calibration is not set on a node name; store it and append at the tree end later
                root_calibration = f"'{cal_str}'" if needs_quote else cal_str
                info(f"Injecting calibration: type=root, target={targets}, rule={cal_str}")
                continue  # ★ Skip subsequent node-name assignment
            elif cal_type == 'mrca':
                tips = [t for t in tree.get_terminals() if t.name in targets]
                if len(tips) >= 2:
                    target_clade = tree.common_ancestor(tips)
                elif len(tips) == 1:
                    target_clade = tips[0]
            elif cal_type == 'tip':
                target_clade = next((t for t in tree.get_terminals() if t.name == targets[0]), None)

            if target_clade:
                if cal_type == 'tip':
                    target_clade.name = (target_clade.name or "") + cal_str
                else:
                    calibration_str = f"'{cal_str}'" if needs_quote else cal_str
                    target_clade.name = calibration_str
                info(f"Injecting calibration: type={cal_type}, target={targets}, rule={cal_str}")
            else:
                fail(f"Calibration target not found: type={cal_type}, target={targets}")

    # 5. Apply the rename map (preserve the tip calibration suffix after @)
    if rename_map:
        for clade in tree.get_terminals():
            if clade.name:
                base_name = clade.name.split('@')[0]
                if base_name in rename_map:
                    suffix = clade.name[len(base_name):]
                    clade.name = rename_map[base_name] + suffix

    # 6. Custom recursive Newick export (bypasses the BioPython writer, no quotes added, no character loss)
    def _clade_to_newick(clade):
        if clade.is_terminal():
            return clade.name or ""
        parts = [_clade_to_newick(c) for c in clade.clades]
        inner = ",".join(parts)
        node_label = clade.name or ""
        return f"({inner}){node_label}"

    newick_str = _clade_to_newick(tree.root)

    # 7. Append the root calibration (must come before the trailing semicolon)
    if root_calibration:
        newick_str += root_calibration
    if not newick_str.endswith(';'):
        newick_str += ';'

    num_taxa = len(tree.get_terminals())
    with open(out_tree, 'w') as f:
        f.write(f"{num_taxa} 1\n{newick_str}\n")
    ok(f"Tree processing done: kept {num_taxa} species, structure normalized")


# MCMCtree aaRatefile: CLI --aa-ratefile takes precedence, then the PAML_DAT env var,
# then probe the current conda env (sys.prefix)/dat/lg.dat; fall back to the bare name with a warning if none exist
_CLI_AA_RATEFILE = None
_AA_RATEFILE_CACHE = {"path": None, "warned": False}

# Central database config (~/.config/genome_wf/databases.conf, generated by setup/download_databases.py)
_DB_CONFIG_CACHE = None


def load_db_config():
    """Read the central database config file, return {db_name: path}; empty dict if the file is missing.

    Read once and cached, used as defaults for the various database parameters; CLI arguments always take precedence over the config.
    """
    global _DB_CONFIG_CACHE
    if _DB_CONFIG_CACHE is not None:
        return _DB_CONFIG_CACHE
    conf = {}
    path = os.path.join(os.path.expanduser("~"), ".config", "genome_wf", "databases.conf")
    if os.path.isfile(path):
        section = None
        with open(path, "r", encoding="utf-8") as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith(("#", ";")):
                    continue
                if line.startswith("[") and line.endswith("]"):
                    section = line[1:-1].strip().lower()
                    continue
                if "=" in line and section == "databases":
                    key, value = line.split("=", 1)
                    conf[key.strip().lower()] = value.strip()
    _DB_CONFIG_CACHE = conf
    return conf


def resolve_aa_ratefile():
    if _CLI_AA_RATEFILE:
        return _CLI_AA_RATEFILE
    if _AA_RATEFILE_CACHE["path"]:
        return _AA_RATEFILE_CACHE["path"]
    candidates = [
        os.path.join(sys.prefix, "dat", "lg.dat"),
        os.environ.get("PAML_DAT", ""),
    ]
    for cand in candidates:
        if cand and os.path.isfile(cand):
            _AA_RATEFILE_CACHE["path"] = cand
            return cand
    if not _AA_RATEFILE_CACHE["warned"]:
        info("Warning: lg.dat not found (tried --aa-ratefile / PAML_DAT / conda env dat/); "
             "ctl uses the relative path lg.dat; make sure it exists in the mcmctree working directory")
        _AA_RATEFILE_CACHE["warned"] = True
    _AA_RATEFILE_CACHE["path"] = "lg.dat"
    return "lg.dat"


def generate_mcmctree_ctl(ctl_file, seq_file, tree_file, usedata=3, rho=0.1,
                          rgene_gamma_str="1 1", sigma2_gamma_str="1 1",
                          burnin=2000000, nsample=40000):
    """Generate the MCMCtree control file (supports custom priors and iteration counts)"""
    ctl_content = f""" seed = -1
 seqfile = {os.path.basename(seq_file)}
 treefile = {os.path.basename(tree_file)}
 outfile = out.txt
 ndata = 1
 seqtype = 2 * 2: AAs
 usedata = {usedata} * <--- dynamically set usedata
 clock = 2
 model = 2
 aaRatefile = {resolve_aa_ratefile()}
 alpha = 0.5
 ncatG = 5
 cleandata = 0
 BDparas = 1 1 {rho} C
 kappa_gamma = 6 2
 alpha_gamma = 1 1
 rgene_gamma = {rgene_gamma_str}
 sigma2_gamma = {sigma2_gamma_str}
 print = 1
 burnin = {burnin}
 sampfreq = 200
 nsample = {nsample}
 """
    with open(ctl_file, "w") as f:
        f.write(ctl_content)


def calculate_ess(trace):
    """Compute the effective sample size"""
    n = len(trace)
    if n < 2:
        return n
    trace = np.array(trace) - np.mean(trace)
    # Compute the autocorrelation
    fft_result = np.fft.fft(trace, n=2*n)
    acf = np.fft.ifft(fft_result * np.conjugate(fft_result))[:n].real
    acf = acf / acf[0]
    # Determine the truncation point
    positive = True
    t = 1
    while t < n and positive:
        positive = acf[t] > 0.05
        t += 1
    return max(1, n / (1 + 2 * np.sum(acf[1:t])))

def calculate_gelman_rubin(chains):
    """Compute the Gelman-Rubin R̂ (simplified version)"""
    m = len(chains)
    if m < 2:
        return float('nan')
    n = min(len(c) for c in chains)
    if n < 2:
        return float('nan')
    
    chain_means = [np.mean(c[:n]) for c in chains]
    chain_vars = [np.var(c[:n], ddof=1) for c in chains]
    
    overall_mean = np.mean(chain_means)
    B = n * np.var(chain_means, ddof=1)  # between-chain variance
    W = np.mean(chain_vars)             # within-chain variance
    
    if W == 0:
        return float('nan')
    
    var_hat = ((n - 1) / n) * W + (1 / n) * B
    R_hat = np.sqrt(var_hat / W)
    return R_hat


def run_mcmctree_convergence(mcmctree_dir, seq_file, tree_file, calibrations, outgroups, tip_calib_map, threads, env_mgr):
    """Step 09.3: run 5 independent MCMC chains + joint 6-chain convergence diagnostics (R̂ & ESS)"""
    conv_dir = os.path.join(mcmctree_dir, "convergence")
    summary_csv = os.path.join(conv_dir, "convergence_summary.csv")
    if os.path.exists(summary_csv):
        skip("[Step 09.3] MCMC convergence diagnostics — completed, skipping")
        return

    step_banner(9.3, "Run 5 independent MCMC chains and compute R̂ / ESS")
    os.makedirs(conv_dir, exist_ok=True)

    master_bv = os.path.join(mcmctree_dir, "in.BV")
    if not os.path.exists(master_bv):
        fail("Missing in.BV from the main analysis; cannot run fast convergence diagnostics. Complete Step 9 first")
        return

    n_chains = 5
    all_chains = {}
    
    # ★ Seeds for the 5 chains: first 3 use -1 (random), last 2 fixed (reproducible)
    seeds = [-1, -1, -1, 42, 84]

    for i in range(1, n_chains + 1):
        chain_dir = os.path.join(conv_dir, f"chain_{i}")
        mcmc_file = os.path.join(chain_dir, "mcmc.txt")
        
        if not os.path.exists(mcmc_file):
            os.makedirs(chain_dir, exist_ok=True)
            shutil.copy(seq_file, os.path.join(chain_dir, os.path.basename(seq_file)))
            shutil.copy(tree_file, os.path.join(chain_dir, os.path.basename(tree_file)))
            shutil.copy(master_bv, os.path.join(chain_dir, "in.BV"))

            ctl_file = os.path.join(chain_dir, "mcmctree.ctl")
            generate_mcmctree_ctl(ctl_file, os.path.basename(seq_file), os.path.basename(tree_file), 
                                  usedata=2)            
            # ★ Override the seed setting
            if seeds[i-1] != -1:
                with open(ctl_file, 'r') as f:
                    ctl_content = f.read()
                ctl_content = ctl_content.replace('seed = -1', f'seed = {seeds[i-1]}')
                with open(ctl_file, 'w') as f:
                    f.write(ctl_content)

            info(f"Running independent chain {i}/{n_chains} (seed={seeds[i-1]})...")
            exe = "mamba" if shutil.which("mamba") else "conda"
            cmd = f"cd {shlex.quote(chain_dir)} && {exe} run -n genome_wf mcmctree mcmctree.ctl"
            run_cmd(cmd, f"MCMCtree_Conv_Chain_{i}")

        # Parse mcmc.txt
        if os.path.exists(mcmc_file):
            try:
                df = pd.read_csv(mcmc_file, sep='\t', comment='#')
                burnin = int(len(df) * 0.25)
                t_cols = [c for c in df.columns if c.startswith('t_')]
                chain_data = {}
                for col in t_cols:
                    chain_data[col] = df.iloc[burnin:][col].values
                all_chains[i] = chain_data
            except Exception as e:
                fail(f"Failed to parse chain {i}: {e}")

    if len(all_chains) < 2:
        fail("Fewer than 2 chains ran successfully; cannot compute R̂")
        return

    # ★ Include the main analysis chain in the R̂/ESS computation (6 chains total)
    main_mcmc = os.path.join(mcmctree_dir, "mcmc.txt")
    if os.path.exists(main_mcmc):
        try:
            df = pd.read_csv(main_mcmc, sep='\t', comment='#')
            burnin = int(len(df) * 0.25)
            t_cols = [c for c in df.columns if c.startswith('t_')]
            chain_data = {}
            for col in t_cols:
                chain_data[col] = df.iloc[burnin:][col].values
            all_chains['main'] = chain_data
            info("Main analysis chain added; 6 chains used for convergence diagnostics")
        except Exception as e:
            fail(f"Failed to parse the main analysis chain: {e}")

    # Compute ESS and R̂
    records = []
    t_nodes = list(list(all_chains.values())[0].keys())
    for node in t_nodes:
        chains_for_node = [all_chains[c][node] for c in all_chains if node in all_chains[c]]
        rhat = calculate_gelman_rubin(chains_for_node)
        ess_vals = [calculate_ess(c) for c in chains_for_node]
        records.append({
            'Node': node,
            'R_hat': rhat,
            'Min_ESS': min(ess_vals),
            'Mean_ESS': np.mean(ess_vals),
            'Status': 'PASS' if rhat < 1.05 and min(ess_vals) > 200 else 'WARNING'
        })

    df_summary = pd.DataFrame(records)
    df_summary.to_csv(summary_csv, index=False)
    n_warn = len(df_summary[df_summary['Status'] == 'WARNING'])
    if n_warn == 0:
        ok("Convergence diagnostics done (6 chains): all nodes R̂<1.05 and ESS>200")
    else:
        info(f"Convergence diagnostics done (6 chains): {n_warn} nodes need attention (R̂>1.05 or ESS<200); see: {summary_csv}")


def run_mcmctree_usedata_comparison(mcmctree_dir, seq_file, tree_file, calibrations, outgroups, tip_calib_map, threads, env_mgr):
    """Step 09.5: approximate-likelihood stability analysis (main chain vs 5 auxiliary chains)"""
    comp_dir = os.path.join(mcmctree_dir, "usedata_stability")
    summary_csv = os.path.join(comp_dir, "stability_summary.csv")
    if os.path.exists(summary_csv):
        skip("[Step 09.5] Stability analysis — completed, skipping")
        return

    step_banner(9.5, "Approximate-likelihood stability analysis (main chain vs 5 auxiliary chains)")
    os.makedirs(comp_dir, exist_ok=True)

    main_mcmc = os.path.join(mcmctree_dir, "mcmc.txt")
    if not os.path.exists(main_mcmc):
        fail("Missing main-analysis mcmc.txt; cannot run stability analysis")
        return

    # Read the main chain
    try:
        df_main = pd.read_csv(main_mcmc, sep='\t', comment='#')
        burnin = int(len(df_main) * 0.25)
        t_cols = [c for c in df_main.columns if c.startswith('t_')]
        main_means = {col: df_main.iloc[burnin:][col].mean() for col in t_cols}
    except Exception as e:
        fail(f"Failed to parse the main analysis chain: {e}")
        return

    all_results = []
    conv_dir = os.path.join(mcmctree_dir, "convergence")
    
    # Read the 5 auxiliary chains and compare each with the main chain
    for i in range(1, 6):
        chain_dir = os.path.join(conv_dir, f"chain_{i}")
        mcmc_file = os.path.join(chain_dir, "mcmc.txt")
        if not os.path.exists(mcmc_file):
            info(f"Auxiliary chain {i} result missing; skipping comparison")
            continue
        
        try:
            df_chain = pd.read_csv(mcmc_file, sep='\t', comment='#')
            burnin = int(len(df_chain) * 0.25)
            t_cols_chain = [c for c in df_chain.columns if c.startswith('t_')]
            chain_means = {col: df_chain.iloc[burnin:][col].mean() for col in t_cols_chain}
            
            # Compute the difference between the main chain and the auxiliary chains
            diffs = []
            for node in t_cols:
                if node in chain_means and main_means[node] > 0:
                    diff_pct = abs(main_means[node] - chain_means[node]) / main_means[node] * 100
                    diffs.append(diff_pct)
                    all_results.append({
                        'Comparison': f'Main_vs_Chain_{i}',
                        'Node': node,
                        'Main_Mean': main_means[node],
                        'Chain_Mean': chain_means[node],
                        'Diff_Pct': diff_pct
                    })
            
            if diffs:
                mean_diff = np.mean(diffs)
                max_diff = np.max(diffs)
                ok(f"Main vs auxiliary chain {i}: mean diff {mean_diff:.2f}%, max diff {max_diff:.2f}%")
                
        except Exception as e:
            fail(f"Failed to parse auxiliary chain {i}: {e}")

    if all_results:
        df_summary = pd.DataFrame(all_results)
        df_summary.to_csv(summary_csv, index=False)
        
        # Compute overall stability
        all_diffs = df_summary['Diff_Pct'].values
        mean_diff = np.mean(all_diffs)
        max_diff = np.max(all_diffs)
        
        ok(f"Stability analysis done: mean diff across 5 chains {mean_diff:.2f}%, max diff {max_diff:.2f}%")
        if mean_diff < 5:
            ok("✔ Approximate-likelihood results are stable; divergence-time estimates are reliable (mean deviation < 5%)")
        else:
            info("⚠ Large differences between main and auxiliary chains; consider checking convergence or increasing iterations")
    else:
        fail("No auxiliary chain results could be extracted for stability analysis")


def run_mcmctree_prior_sensitivity(mcmctree_dir, seq_file, tree_file, calibrations, outgroups, tip_calib_map, threads, env_mgr):
    """Step 09.4: prior sensitivity analysis (rgene_gamma & sigma2_gamma)"""
    prior_dir = os.path.join(mcmctree_dir, "prior_sensitivity")
    summary_csv = os.path.join(prior_dir, "prior_sensitivity_summary.csv")
    
    if os.path.exists(summary_csv):
        skip("[Step 09.4] Prior sensitivity analysis — completed, skipping")
        return

    step_banner(9.4, "Prior sensitivity analysis (various rgene_gamma / sigma2_gamma)")
    os.makedirs(prior_dir, exist_ok=True)

    master_bv = os.path.join(mcmctree_dir, "in.BV")
    if not os.path.exists(master_bv):
        fail("Missing in.BV from the main analysis; cannot run prior sensitivity analysis")
        return

    # Define test sets: (name, rgene_gamma, sigma2_gamma)
    test_sets = [
        ("default_1_1", "1 1", "1 1"),       # default
        ("broad_0_5_0_5", "0.5 0.5", "0.5 0.5"), # wider priors
        ("tight_2_2", "2 2", "2 2")            # tighter priors
    ]

    all_results = []
    for name, rgene, sigma2 in test_sets:
        test_dir = os.path.join(prior_dir, name)
        mcmc_file = os.path.join(test_dir, "mcmc.txt")
        
        if not os.path.exists(mcmc_file):
            os.makedirs(test_dir, exist_ok=True)
            shutil.copy(seq_file, os.path.join(test_dir, os.path.basename(seq_file)))
            shutil.copy(tree_file, os.path.join(test_dir, os.path.basename(tree_file)))
            shutil.copy(master_bv, os.path.join(test_dir, "in.BV"))
            
            ctl_file = os.path.join(test_dir, "mcmctree.ctl")
            # Modified generate_mcmctree_ctl call, passing custom priors
            generate_mcmctree_ctl(ctl_file, os.path.basename(seq_file), os.path.basename(tree_file), 
                                  usedata=2, rgene_gamma_str=rgene, sigma2_gamma_str=sigma2)
            
            info(f"Running prior test: {name} (rgene={rgene}, sigma2={sigma2})...")
            exe = "mamba" if shutil.which("mamba") else "conda"
            cmd = f"cd {shlex.quote(test_dir)} && {exe} run -n genome_wf mcmctree mcmctree.ctl"
            run_cmd(cmd, f"MCMCtree_Prior_{name}")

        if os.path.exists(mcmc_file):
            try:
                df = pd.read_csv(mcmc_file, sep='\t', comment='#')
                burnin = int(len(df) * 0.25)
                t_cols = [c for c in df.columns if c.startswith('t_')]
                for col in t_cols:
                    series = df.iloc[burnin:][col]
                    all_results.append({
                        'Prior_Set': name,
                        'Node': col,
                        'Mean': series.mean(),
                        'Median': series.median(),
                        'Lower95HPD': np.percentile(series, 2.5),
                        'Upper95HPD': np.percentile(series, 97.5)
                    })
            except Exception as e:
                fail(f"Failed to parse prior test {name}: {e}")

    if all_results:
        pd.DataFrame(all_results).to_csv(summary_csv, index=False)
        ok(f"Prior sensitivity analysis done, results saved: {summary_csv}")


def summarize_sensitivity_results(sens_dirs, burnin_frac=0.25):
    """
    Read the mcmc.txt files under multiple sensitivity-analysis directories and extract posterior statistics for all t_ parameters.
    Returns two DataFrames:
        df_long : tidy format (Node, rho, Mean, Median, Lower95HPD, Upper95HPD)
        df_wide : wide format (Node | rho_0.01_Mean ...)
    """
    records = []
    for rho, dirpath in sens_dirs.items():
        mcmc_file = os.path.join(dirpath, "mcmc.txt")
        if not os.path.exists(mcmc_file):
            fail(f"Sensitivity dir {dirpath} lacks mcmc.txt; skipping rho={rho}")
            continue
        try:
            df = pd.read_csv(mcmc_file, sep='\t', comment='#')
            # Remove the burn-in
            n_burn = int(len(df) * burnin_frac)
            post = df.iloc[n_burn:]
            # Extract all columns starting with t_
            t_cols = [c for c in post.columns if c.startswith('t_')]
            if not t_cols:
                fail(f"No t_ columns found in mcmc.txt (rho={rho})")
                continue
            for col in t_cols:
                series = post[col]
                records.append({
                    'Node': col,
                    'rho': rho,
                    'Mean': series.mean(),
                    'Median': series.median(),
                    'Lower95HPD': np.percentile(series, 2.5),
                    'Upper95HPD': np.percentile(series, 97.5)
                })
        except Exception as e:
            fail(f"Failed to process {mcmc_file}: {e}")
    
    if not records:
        return None, None
    
    df_long = pd.DataFrame(records)
    # Wide table: multi-level columns
    df_wide = df_long.pivot(index='Node', columns='rho', 
                           values=['Mean', 'Median', 'Lower95HPD', 'Upper95HPD'])
    df_wide.columns = ['_'.join(str(x) for x in col).strip() for col in df_wide.columns.values]
    df_wide = df_wide.reset_index()
    return df_long, df_wide

def calculate_branch_rates(tree_time_file, tree_ml_file):
    """
    Based on the shared topology of the time tree and the ML tree, compute the amino-acid substitution rate of each branch (subst/Myr).
    Returns a DataFrame with columns: parent, child, time_myr, subst, rate
    """
    from Bio import Phylo
    import pandas as pd
    import numpy as np
    import io

    def read_tree(filename):
        """Auto-detect nexus or newick format and read the first tree"""
        with open(filename, 'r') as f:
            first_line = f.readline().strip()
        if first_line.startswith('#NEXUS'):
            format = 'nexus'
        else:
            format = 'newick'
        trees = list(Phylo.parse(filename, format))
        if not trees:
            fail(f"Could not parse any tree from {filename}")
            return None
        return trees[0]

    t_time = read_tree(tree_time_file)
    t_ml   = read_tree(tree_ml_file)
    if t_time is None or t_ml is None:
        return None

    # Clean leaf names (strip quotes, spaces to underscores)
    for tree in [t_time, t_ml]:
        for leaf in tree.get_terminals():
            name = leaf.name.strip("'\"")
            name = name.replace(" ", "_")
            leaf.name = name

    # Debug info
    time_leaves = sorted([leaf.name for leaf in t_time.get_terminals()])
    ml_leaves = sorted([leaf.name for leaf in t_ml.get_terminals()])
    info(f"Time-tree leaves: {len(time_leaves)}, ML-tree leaves: {len(ml_leaves)}")
    if time_leaves != ml_leaves:
        info("Time-tree first 5 leaves: " + ", ".join(time_leaves[:5]))
        info("ML-tree first 5 leaves:   " + ", ".join(ml_leaves[:5]))
        diff = set(time_leaves).symmetric_difference(set(ml_leaves))
        info(f"Leaf-name differences: {diff}")

    # Assign unique names to internal nodes
    def label_internal_nodes(tree, prefix):
        count = 0
        for clade in tree.find_clades(order='postorder'):
            if clade.is_terminal():
                continue
            clade.name = f"{prefix}_{count}"
            count += 1

    label_internal_nodes(t_time, "T")
    label_internal_nodes(t_ml, "M")

    # Precompute leaf sets
    def add_leaf_sets(tree):
        for clade in tree.find_clades(order='postorder'):
            if clade.is_terminal():
                clade._leaf_set = frozenset([clade.name])
            else:
                clade._leaf_set = frozenset.union(*[c._leaf_set for c in clade.clades])

    add_leaf_sets(t_time)
    add_leaf_sets(t_ml)

    # Map ML-tree leaf sets to clades
    ml_leafset_to_clade = {}
    for clade in t_ml.find_clades():
        ml_leafset_to_clade[clade._leaf_set] = clade

    # Iterate over all non-root branches of the time tree and compute rates
    records = []
    for clade_t in t_time.find_clades():
        if clade_t == t_time.root:
            continue
        time_len = clade_t.branch_length if clade_t.branch_length else 0.0
        time_myr = time_len * 100.0           # MCMCtree unit is 100 Myr → Myr
        leaf_set = clade_t._leaf_set
        if leaf_set not in ml_leafset_to_clade:
            continue
        clade_ml = ml_leafset_to_clade[leaf_set]
        subst = clade_ml.branch_length if clade_ml.branch_length else 0.0
        if time_myr <= 0:
            continue
        rate = subst / time_myr

        # Parent node name
        parent_name = "Root"
        for parent in t_time.find_clades():
            if clade_t in parent.clades:
                parent_name = parent.name
                break
        records.append({
            'parent': parent_name,
            'child': clade_t.name,
            'time_myr': time_myr,
            'subst': subst,
            'rate': rate
        })

    if not records:
        fail("No branch rates computed; check the debug info above")
        return None

    df = pd.DataFrame(records)
    return df

def generate_molecular_rate_plot(tree_time_file, tree_ml_file, output_pdf, env_mgr):
    """
    Generate the molecular evolutionary rate tree figure (rates annotated on all branches).
    """
    import os, subprocess
    from Bio import Phylo as BioPhylo

    out_dir = os.path.dirname(output_pdf)
    os.makedirs(out_dir, exist_ok=True)

    # 1. Convert the time tree into a plain Newick file with internal node labels
    info("Preparing time-tree file (with internal node labels)...")
    time_tree_nwk = os.path.join(out_dir, "time_tree.nwk")
    try:
        with open(tree_time_file, 'r') as f:
            first_line = f.readline().strip()
        fmt = 'nexus' if first_line.startswith('#NEXUS') else 'newick'
        t_time_raw = list(BioPhylo.parse(tree_time_file, fmt))[0]
        # Label internal nodes with the same tags as calculate_branch_rates: T_0, T_1, ...
        count = 0
        for clade in t_time_raw.find_clades(order='postorder'):
            if not clade.is_terminal():
                clade.name = f"T_{count}"
                count += 1
        BioPhylo.write(t_time_raw, time_tree_nwk, 'newick')
    except Exception as e:
        fail(f"Time-tree conversion failed: {e}")
        return

    # 2. Compute branch rates
    info("Computing branch substitution rates...")
    df_rates = calculate_branch_rates(tree_time_file, tree_ml_file)  # still uses the original files
    if df_rates is None or df_rates.empty:
        skip("Cannot compute branch rates; tree topologies may mismatch")
        return

    # 3. Write the rate CSV
    rate_csv = os.path.join(out_dir, "branch_rates_tmp.csv")
    df_rates.to_csv(rate_csv, index=False)

    # 4. Generate the R plotting script (all braces escaped with {{)
    r_script = os.path.join(out_dir, "plot_mol_rate.R")
    script_content = f'''#!/usr/bin/env Rscript
options(warn=-1)
suppressMessages(suppressPackageStartupMessages({{
    library(ape)
    library(ggtree)
    library(ggplot2)
    library(dplyr)
}}))

cat(" -> Reading time tree and rate data...\\n")
tree <- read.tree("{os.path.abspath(time_tree_nwk)}")
rate_df <- read.csv("{os.path.abspath(rate_csv)}", stringsAsFactors = FALSE)
cat(" -> ", nrow(rate_df), " branches in total\\n")

# Ensure internal node labels exist
if (is.null(tree$node.label) || length(tree$node.label) != tree$Nnode) {{
    stop("Time tree lacks internal node labels; check the conversion step")
}}

# Build a map from all labels (tips + internal nodes) to node numbers
tip_labels <- tree$tip.label
node_labels <- tree$node.label
all_labels <- c(tip_labels, node_labels)
names(all_labels) <- 1:(Ntip(tree) + tree$Nnode)

rate_df$child <- as.character(rate_df$child)
rate_df$rate <- as.numeric(rate_df$rate)
rate_df$node_id <- NA

for (i in seq_len(nrow(rate_df))) {{
    child_name <- rate_df$child[i]
    match_idx <- which(all_labels == child_name)
    if (length(match_idx) == 1) {{
        rate_df$node_id[i] <- as.integer(names(all_labels)[match_idx])
    }}
}}
rate_df <- rate_df[!is.na(rate_df$node_id), ]
cat(" -> Matched ", nrow(rate_df), " branches for annotation\\n")

# Prepare the data for ggtree (needs a node column)
plot_data <- rate_df[, c("node_id", "rate")]
colnames(plot_data)[1] <- "node"

# Plot, annotating values on all branches
p <- ggtree(tree, aes(color = rate), size = 1) %<+% plot_data +
    scale_color_gradientn(colors = c("blue", "yellow", "red"), name = "Rate\\n(subst/Myr)") +
    geom_tiplab(size = 3, offset = 0.02) +
    geom_text(aes(label = ifelse(!is.na(rate), round(rate, 4), "")),
              vjust = -0.5, size = 2.5, color = "black") +
    theme_tree2() +
    labs(title = "Molecular Evolutionary Rate Tree (subst/Myr per branch)")

ggsave("{os.path.abspath(output_pdf)}", plot = p, width = 14, height = 10, limitsize = FALSE)
cat(" ✔ Molecular rate tree saved\\n")
'''

    with open(r_script, 'w') as f:
        f.write(script_content)

    # 5. Run the R script
    info("Calling R to draw the molecular rate tree...")
    result = env_mgr.run_with_conda_run(
        "genome_wf",
        f"Rscript {os.path.basename(r_script)}",
        cwd=out_dir,
        capture_output=True, text=True
    )
    if result.returncode == 0:
        ok(f"Molecular rate tree saved: {output_pdf}")
    else:
        fail("R plotting failed")
        if result.stderr:
            info(result.stderr)
# ==============================================================================
# ============ Metabolic gene sets and KEGG/CAZy/BRITE config data (external JSON) ===============
# ==============================================================================
# Data file: setup/metabolism_gene_sets.json
# Contains: METABOLISM_KO_GENES (C/N/S metabolism gene sets), CAZY_CLASS_MAP,
#       CAZY_CLASS_COLORS, KEGG_PATHWAY_RAW (raw Pathway hierarchy text),
#       BRITE_LEVEL1_MAP, KEGG_LEVEL1_COLORS, BRITE_COLORS
# Edit the JSON directly to change gene sets or colors; no need to modify this file.

def _load_metabolism_data():
    """Load the external data file; give clear guidance when missing."""
    data_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "setup", "metabolism_gene_sets.json")
    if not os.path.exists(data_path):
        sys.exit("[ERROR] Missing data file %s\n       Get the file from the full repository and retry." % data_path)
    with open(data_path, "r", encoding="utf-8") as f:
        return json.load(f)

_METABOLISM_DATA = _load_metabolism_data()
METABOLISM_KO_GENES = _METABOLISM_DATA["METABOLISM_KO_GENES"]
CAZY_CLASS_MAP = _METABOLISM_DATA["CAZY_CLASS_MAP"]
CAZY_CLASS_COLORS = _METABOLISM_DATA["CAZY_CLASS_COLORS"]
_KEGG_PATHWAY_RAW = _METABOLISM_DATA["KEGG_PATHWAY_RAW"]
KEGG_LEVEL1_COLORS = _METABOLISM_DATA["KEGG_LEVEL1_COLORS"]
BRITE_LEVEL1_MAP = _METABOLISM_DATA["BRITE_LEVEL1_MAP"]
BRITE_COLORS = _METABOLISM_DATA["BRITE_COLORS"]



def _parse_kegg_hierarchy(raw_text):
    """Parse the three-level KEGG Pathway hierarchy from embedded text."""
    current_l1 = ""
    current_l2 = ""
    hierarchy = {}
    for line in raw_text.strip().split('\n'):
        stripped = line.strip()
        if not stripped:
            continue
        if len(stripped) >= 3 and stripped[1] == '.':
            first_dot = stripped.index('.')
            before = stripped[:first_dot]
            after = stripped[first_dot + 1:].strip()
            if '.' not in before and before.isdigit():
                if not after or not after[0].isdigit():
                    current_l1 = after
                    current_l2 = ""
                else:
                    sdp = after.find('.')
                    if sdp >= 0:
                        current_l2 = after[sdp + 1:].strip()
                    else:
                        parts = after.split(None, 1)
                        current_l2 = parts[1] if len(parts) > 1 else after
        if len(stripped) >= 5 and stripped[:5].isdigit():
            code = stripped[:5]
            name = stripped[5:].strip()
            if name and current_l1:
                hierarchy[code] = (current_l1, current_l2, name)
    return hierarchy


# Parsed automatically at module load to build the global dict
KEGG_PATHWAY_HIERARCHY = _parse_kegg_hierarchy(_KEGG_PATHWAY_RAW)

# Level 2 (60 classes) — assigned cyclically from tab20 to ensure visual distinguishability
def _generate_level2_colors():
    """Auto-generate colors for the 60 Level 2 subclasses; subclasses under the same Level 1 use shade variants of the same hue."""
    import colorsys, hashlib
    l2_list = sorted(set(v[1] for v in KEGG_PATHWAY_HIERARCHY.values() if v[1]))
    base_map = {
        "Metabolism":                              (0.53, 0.74, 0.83),
        "Genetic Information Processing":         (0.24, 0.33, 0.53),
        "Environmental Information Processing":    (0.00, 0.63, 0.53),
        "Cellular Processes":                      (0.90, 0.29, 0.21),
        "Organismal Systems":                     (0.95, 0.61, 0.50),
        "Human Diseases":                         (1.00, 0.85, 0.18),
        "Drug Development":                       (0.70, 0.70, 0.70),
    }
    result = {}
    for l2_name in l2_list:
        # Reverse-lookup the parent Level 1
        l1 = next((v[0] for v in KEGG_PATHWAY_HIERARCHY.values() if v[1] == l2_name), "Metabolism")
        r, g, b = base_map.get(l1, (0.5, 0.5, 0.5))
        h, l_base, s = colorsys.rgb_to_hls(r, g, b)
        hv = int(hashlib.md5(l2_name.encode()).hexdigest(), 16) % 100
        l_adj = max(0.20, min(0.80, l_base + (hv / 100.0 - 0.5) * 0.40))
        r2, g2, b2 = colorsys.hls_to_rgb(h, l_adj, s)
        result[l2_name] = '#{:02x}{:02x}{:02x}'.format(int(r2 * 255), int(g2 * 255), int(b2 * 255))
    return result


KEGG_LEVEL2_COLORS = _generate_level2_colors()

# Level 2 → Level 1 reverse-lookup dict (maps Pathways to Level 1 categories)
KEGG_LEVEL2_TO_L1 = {}
for _code, (_l1, _l2, _name) in KEGG_PATHWAY_HIERARCHY.items():
    if _l2:
        KEGG_LEVEL2_TO_L1[_l2] = _l1


# ==============================================================================
# ============ KEGG Pathway query helper functions ===================================
# ==============================================================================

def kegg_get_hierarchy(pathway_code):
    """
    Look up hierarchy info by the 5-digit pathway code.
    
    Args:
        pathway_code: str — 5-digit code, e.g. "00540" or "map00540" or "ko00540"
    
    Returns:
        tuple (level1, level2, pathway_name) or None
    """
    if not pathway_code:
        return None
    code = pathway_code.replace("map", "").replace("ko", "").strip()[:5]
    return KEGG_PATHWAY_HIERARCHY.get(code, None)


def kegg_get_level1(pathway_code):
    """Quick lookup: return only the Level 1 category name."""
    h = kegg_get_hierarchy(pathway_code)
    return h[0] if h else None


def kegg_get_level2(pathway_code):
    """Quick lookup: return only the Level 2 category name."""
    h = kegg_get_hierarchy(pathway_code)
    return h[1] if h else None


def kegg_aggregate_pathways_to_level1(pathway_count_dict):
    """
    Aggregate {genome: {pathway code: count}} into {genome: {Level 1 category: count}}.
    
    Args:
        pathway_count_dict: dict, e.g. {"E_coli": {"00540": 5, "00010": 3, ...}}
    
    Returns:
        dict, e.g. {"E_coli": {"Metabolism": 8, "Genetic Information Processing": 2}}
    """
    result = defaultdict(lambda: defaultdict(int))
    for genome, pw_counts in pathway_count_dict.items():
        for pw_code, count in pw_counts.items():
            l1 = kegg_get_level1(pw_code)
            if l1:
                result[genome][l1] += count
    return {k: dict(v) for k, v in result.items()}


def kegg_aggregate_pathways_to_level2(pathway_count_dict):
    """
    Aggregate {genome: {pathway code: count}} into {genome: {Level 2 category: count}}.
    """
    result = defaultdict(lambda: defaultdict(int))
    for genome, pw_counts in pathway_count_dict.items():
        for pw_code, count in pw_counts.items():
            h = kegg_get_hierarchy(pw_code)
            if h and h[1]:
                result[genome][h[1]] += count
    return {k: dict(v) for k, v in result.items()}
        

def prune_newick_tree(input_tree, output_tree, keep_tips):
    """Prune a Newick phylogenetic tree"""
    tree = Phylo.read(input_tree, 'newick')
    tips_to_remove = [tip for tip in tree.get_terminals() if tip.name not in keep_tips]

    if not tips_to_remove:
        info("Tree needs no pruning")
        shutil.copy2(input_tree, output_tree)
        return len(tree.get_terminals())

    for tip in tips_to_remove:
        try:
            tree.prune(tip)
        except ValueError:
            # Manually locate and remove the tip
            target = None
            for t in tree.get_terminals():
                if t.name == tip.name:
                    target = t
                    break
            if target:
                for clade in tree.find_clades():
                    if target in clade.clades:
                        clade.clades.remove(target)
                        break

    # ★ Nested function: indented 4 spaces, part of prune_newick_tree's body
    def collapse_single_child_nodes(tree):
        """Recursively collapse internal nodes with a single child"""
        changed = True
        while changed:
            changed = False
            for clade in tree.find_clades(order='postorder'):
                if clade == tree.root:
                    continue
                if not clade.is_terminal() and len(clade.clades) == 1:
                    child = clade.clades[0]
                    for parent in tree.find_clades():
                        if clade in parent.clades:
                            idx = parent.clades.index(clade)
                            parent.clades[idx] = child
                            if child.branch_length is not None and clade.branch_length is not None:
                                child.branch_length += clade.branch_length
                            changed = True
                            break
                    break

    # ★ Call it: also indented 4 spaces
    collapse_single_child_nodes(tree)

    Phylo.write(tree, output_tree, 'newick')
    n_kept = len(tree.get_terminals())
    ok(f"Tree pruning done: kept {n_kept} representative tips")
    return n_kept


def get_tree_tip_order(tree_file, outgroup_names=None):
    """Return tip order by tree depth-first traversal; the branch containing tips hit by outgroup_names (list) goes last (visual bottom).
    Falls back to automatic S_onei/V_chol/Gloeobacter detection when not provided or not hit."""
    """Extract the top-to-bottom tip order (visual order) from the tree file"""
    from Bio import Phylo
    if not os.path.exists(tree_file):
        return []
    with open(tree_file, 'r') as f:
        tree = Phylo.read(f, "newick")
    
    def _collect_tips_dfs(clade):
        """Recursively collect tips in depth-first top-to-bottom order"""
        if clade.is_terminal():
            return [clade.name]
        result = []
        for child in clade.clades:
            result.extend(_collect_tips_dfs(child))
        return result
    
    root = tree.root
    # ★ Outgroup handling: put the branch hit by CLI --outgroup at the end of the list (visual bottom); otherwise auto-detect by common outgroup names
    if len(root.clades) >= 2:
        cli_ogs = [o for o in (outgroup_names or []) if o]
        outgroup_idx = None
        for i, child in enumerate(root.clades):
            for tip in child.get_terminals():
                # Prefer names given via --outgroup; otherwise S_onei → V_chol → Gloeobacter
                if cli_ogs and tip.name and any(og in tip.name for og in cli_ogs):
                    outgroup_idx = i
                    break
                if not cli_ogs and tip.name and ('S_onei' in tip.name or 'Shewanella' in tip.name):
                    outgroup_idx = i
                    break
                if not cli_ogs and tip.name and ('V_chol' in tip.name or 'Vibrio' in tip.name):
                    outgroup_idx = i
                    break
                if not cli_ogs and tip.name and 'Gloeobacter' in tip.name:
                    outgroup_idx = i
                    break
            if outgroup_idx is not None:
                break
        
        if outgroup_idx is not None:
            tips = []
            # First traverse the non-outgroup children (ingroup, visual top)
            for i, child in enumerate(root.clades):
                if i != outgroup_idx:
                    tips.extend(_collect_tips_dfs(child))
            # Finally traverse the outgroup (Gloeobacter, visual bottom)
            tips.extend(_collect_tips_dfs(root.clades[outgroup_idx]))
            return tips
    
    return _collect_tips_dfs(root)


def build_rename_map(tree_file, outgroup_names=None):
    """Build a {original_name: 01_original_name} mapping dict and save it as JSON"""
    tips = get_tree_tip_order(tree_file, outgroup_names=outgroup_names)
    rename_map = {}
    for i, tip in enumerate(tips, 1):
        rename_map[tip] = f"{i:02d}_{tip}"
    map_json = os.path.join(os.path.dirname(tree_file), "..", "rename_map.json")
    with open(map_json, 'w') as f:
        json.dump(rename_map, f, indent=4)
    return rename_map


# ==============================================================================
# ===================== KEGG functional annotation analysis module ====================================
# ==============================================================================

def parse_kegg_list(raw_value):
    """Parse the KEGG column in EggNOG (ko:XXXXX, mapXXXXX, MXXXXX, etc.); return a set."""
    if not raw_value or raw_value.strip() in ("-", ""):
        return set()
    cleaned = raw_value.strip().strip('"')
    if cleaned in ("-", ""):
        return set()
    return {p.strip() for p in cleaned.split(',') if p.strip() and p.strip() != '-'}


def run_kegg_analysis(eggnog_dir, output_dir, project_output_dir=None, rename_map=None, sorted_genomes=None):
    """
    KEGG multi-level functional annotation analysis main entry.
    Generates:
      1. BRITE Level 1 stacked bar chart
      2. Pathway Level 1 stacked bar chart (macro metabolic overview)
      3. Pathway Level 2 stacked bar chart (subclass comparison)
      4. Pathway Level 2 abundance heatmap
      5. Module completeness (relative) heatmap
      6. KO abundance profile PCA plot
      7. Top variable KO heatmap
      8. Pathway name lookup table
    """
    import matplotlib
    matplotlib.use('Agg')

    ann_files = sorted(glob.glob(os.path.join(eggnog_dir, "*.emapper.annotations")))
    if not ann_files:
        skip("No EggNOG annotation files found; skipping KEGG analysis")
        return

    os.makedirs(output_dir, exist_ok=True)
    banner(f"🧬 KEGG multi-level functional annotation analysis ({len(ann_files)} annotation files in total)")
    info("Parsing KEGG info from EggNOG annotation files...")

    # ── Parse the columns ──
    ko_counts = defaultdict(lambda: defaultdict(int))
    pathway_counts = defaultdict(lambda: defaultdict(int))
    module_counts = defaultdict(lambda: defaultdict(int))
    brite_counts = defaultdict(lambda: defaultdict(int))

    for ann_file in ann_files:
        with open(ann_file, 'r') as f:
            for line in f:
                if line.startswith('#') or not line.strip():
                    continue
                parts = line.rstrip('\n').split('\t')
                if len(parts) < 17:
                    continue
                genome = parts[0].split('|')[0] if '|' in parts[0] else parts[0]

                # Col 11: KEGG_ko (e.g., ko:K02563)
                kos = parse_kegg_list(parts[11])
                for ko in kos:
                    ko_id = ko.replace("ko:", "").upper()
                    ko_counts[genome][ko_id] += 1

                # Col 12: KEGG_Pathway (e.g., ko00540, map00550)
                pathways = parse_kegg_list(parts[12])
                for pw in pathways:
                    pw_code = pw.replace("map", "").replace("ko", "").strip()
                    if pw_code[:5].isdigit():
                        pathway_counts[genome][pw_code[:5]] += 1

                # Col 13: KEGG_Module (e.g., M00060)
                modules = parse_kegg_list(parts[13])
                for mod in modules:
                    module_counts[genome][mod.upper()] += 1

                # Col 16: BRITE (e.g., ko09120)
                brites = parse_kegg_list(parts[16])
                for br in brites:
                    br_clean = br.replace("ko", "").strip()[:5]
                    level1 = BRITE_LEVEL1_MAP.get(br_clean, "Unclassified/Others")
                    brite_counts[genome][level1] += 1

    genome_order = sorted(set(list(ko_counts.keys())))
    if rename_map:
        ko_counts = {rename_map.get(k, k): v for k, v in ko_counts.items()}
        pathway_counts = {rename_map.get(k, k): v for k, v in pathway_counts.items()}
        module_counts = {rename_map.get(k, k): v for k, v in module_counts.items()}
        brite_counts = {rename_map.get(k, k): v for k, v in brite_counts.items()}
    if sorted_genomes:
        genome_order = [g for g in sorted_genomes if g in set(list(ko_counts.keys()))]
    else:
        genome_order = sorted(set(list(ko_counts.keys())))    
    info(f"Parsed KEGG annotations for {len(genome_order)} genomes")

    # ══════════════════════════════════════════════════════════════
    # 1. BRITE macro overview (Level 1)
    # ══════════════════════════════════════════════════════════════
    df_brite = build_cazy_matrix(genome_order, brite_counts)
    if df_brite is not None and not df_brite.empty:
        if "Unclassified/Others" in df_brite.columns:
            df_brite = df_brite.drop(columns=["Unclassified/Others"])
        if not df_brite.empty:
            info("Plotting BRITE Level 1 macro-overview stacked bar chart...")
            plot_cazy_stacked_bar(df_brite, "KEGG BRITE Level 1 Functional Overview",
                                  os.path.join(output_dir, "KEGG_BRITE_Level1_Barplot.pdf"),
                                  color_dict=BRITE_COLORS, is_class=True)
            ok("BRITE macro overview plot saved")

    # ══════════════════════════════════════════════════════════════
    # 2. Pathway Level 1 stacked bar chart
    # ══════════════════════════════════════════════════════════════
    pw_level1 = kegg_aggregate_pathways_to_level1(pathway_counts)
    df_pw_l1 = build_cazy_matrix(genome_order, pw_level1)
    if df_pw_l1 is not None and not df_pw_l1.empty:
        info("Plotting KEGG Pathway Level 1 stacked bar chart...")
        plot_cazy_stacked_bar(df_pw_l1, "KEGG Pathway Level 1 Overview",
                              os.path.join(output_dir, "KEGG_Pathway_Level1_Barplot.pdf"),
                              color_dict=KEGG_LEVEL1_COLORS, is_class=True)
        ok("Pathway Level 1 stacked bar chart saved")

    # ══════════════════════════════════════════════════════════════
    # 3. Pathway Level 2 stacked bar chart
    # ══════════════════════════════════════════════════════════════
    pw_level2 = kegg_aggregate_pathways_to_level2(pathway_counts)
    df_pw_l2 = build_cazy_matrix(genome_order, pw_level2)
    if df_pw_l2 is not None and not df_pw_l2.empty:
        l2_present = (df_pw_l2 > 0).sum(axis=0)
        df_pw_l2 = df_pw_l2.loc[:, l2_present >= 2]
        if not df_pw_l2.empty:
            info(f"Plotting KEGG Pathway Level 2 stacked bar chart ({df_pw_l2.shape[1]} subclasses)...")
            plot_cazy_stacked_bar(df_pw_l2, "KEGG Pathway Level 2 Distribution",
                                  os.path.join(output_dir, "KEGG_Pathway_Level2_Barplot.pdf"),
                                  color_dict=KEGG_LEVEL2_COLORS, is_class=False)
            ok("Pathway Level 2 stacked bar chart saved")

    # ══════════════════════════════════════════════════════════════
    # 4. Pathway Level 2 abundance heatmap
    # ══════════════════════════════════════════════════════════════
    df_pathway = build_cazy_matrix(genome_order, pathway_counts)
    if df_pathway is not None and not df_pathway.empty:
        pw_present = (df_pathway > 0).sum(axis=0)
        df_pathway_filt = df_pathway.loc[:, pw_present >= 2]
        if not df_pathway_filt.empty:
            info(f"Plotting KEGG Pathway Level 2 heatmap (keeping {df_pathway_filt.shape[1]} pathways)...")
            plot_cazy_heatmap(df_pathway_filt,
                              "KEGG Pathway Abundance Heatmap (Level 2)",
                              os.path.join(output_dir, "KEGG_Pathway_Level2_Heatmap.pdf"),
                              cluster_rows=False, cluster_cols=True, reverse_rows=True)
            ok("KEGG Pathway Level 2 heatmap saved")
        df_pathway.to_csv(os.path.join(output_dir, "KEGG_Pathway_Count_Matrix.csv"))

    # ══════════════════════════════════════════════════════════════
    # 5. Module completeness (relative) heatmap
    # ══════════════════════════════════════════════════════════════
    df_module = build_cazy_matrix(genome_order, module_counts)
    if df_module is not None and not df_module.empty:
        mod_present = (df_module > 0).sum(axis=0)
        df_module_filt = df_module.loc[:, mod_present >= 2]
        if not df_module_filt.empty:
            info(f"Plotting KEGG Module relative completeness heatmap ({df_module_filt.shape[1]} modules)...")
            plot_cazy_heatmap(df_module_filt,
                              "KEGG Module Completeness (Annotated KO Count)",
                              os.path.join(output_dir, "KEGG_Module_Heatmap.pdf"),
                              cluster_rows=False, cluster_cols=True, reverse_rows=True)
            ok("KEGG Module heatmap saved")
        df_module.to_csv(os.path.join(output_dir, "KEGG_Module_Count_Matrix.csv"))

    # ══════════════════════════════════════════════════════════════
    # 6. KO-level PCA analysis
    # ══════════════════════════════════════════════════════════════
    df_ko = build_cazy_matrix(genome_order, ko_counts)
    if df_ko is not None and not df_ko.empty and len(df_ko) >= 3:
        info("Plotting PCA based on KO abundance profiles...")
        plot_cazy_pca(df_ko, "KEGG Orthology (KO) Profile — PCA Analysis",
                     os.path.join(output_dir, "KEGG_KO_PCA.pdf"))
        ok("KEGG KO PCA plot saved")

    # ══════════════════════════════════════════════════════════════
    # 7. Top variable KO heatmap
    # ══════════════════════════════════════════════════════════════
    if df_ko is not None and not df_ko.empty:
        ko_variance = df_ko.var(axis=0)
        top_kos = ko_variance.sort_values(ascending=False).head(50).index.tolist()
        df_top_ko = df_ko[top_kos]
        if not df_top_ko.empty:
            info("Plotting Top 50 variable KO heatmap...")
            plot_cazy_heatmap(df_top_ko,
                              "Top 50 Most Variable KOs Heatmap",
                              os.path.join(output_dir, "KEGG_Top_Variable_KO_Heatmap.pdf"),
                              cluster_rows=False, cluster_cols=False, reverse_rows=True)
            ok("Top variable KO heatmap saved")
        df_ko.to_csv(os.path.join(output_dir, "KEGG_KO_Count_Matrix.csv"), index=True)

    # ══════════════════════════════════════════════════════════════
    # 8. Export the Level 2 pathway name mapping table
    # ══════════════════════════════════════════════════════════════
    pw_name_map = {code: (info[0], info[1], info[2])
                    for code, info in KEGG_PATHWAY_HIERARCHY.items()}
    name_map_df = pd.DataFrame.from_dict(
        pw_name_map, orient='index',
        columns=['Level1', 'Level2', 'Pathway_Name'])
    name_map_df.index.name = 'Map_ID'
    name_map_df.to_csv(os.path.join(output_dir, "KEGG_Pathway_Name_Lookup.csv"))
    ok("KEGG pathway name lookup table exported")

    done("KEGG functional annotation analysis module fully completed")

# ==============================================================================
# ===================== CAZy carbohydrate-active enzyme annotation analysis module ============================
# ==============================================================================

def parse_cazy_entry(raw_value):
    """Parse the raw value of a single CAZy column in an EggNOG annotation file; return a cleaned family list."""
    if not raw_value or raw_value.strip() in ("-", ""):
        return []
    cleaned = raw_value.strip().strip('"').strip()
    if cleaned in ("-", ""):
        return []
    entries = []
    for part in cleaned.split(','):
        part = part.strip().strip('"')
        if part and part != '-':
            m = re.match(r'^([A-Za-z]{2,3})\d+', part)
            if m and m.group(1).upper() in CAZY_CLASS_MAP:
                entries.append(part.upper())
    return entries


def parse_all_cazy_annotations(eggnog_dir):
    """
    Parse the CAZy column of all .emapper.annotations files under eggnog_dir,
    returning (genome_order, class_counts, family_counts, total_per_genome).
    """
    ann_files = sorted(glob.glob(os.path.join(eggnog_dir, "*.emapper.annotations")))
    if not ann_files:
        return None, None, None, None

    class_counts = defaultdict(lambda: defaultdict(int))
    family_counts = defaultdict(lambda: defaultdict(int))
    total_per_genome = defaultdict(int)

    for ann_file in ann_files:
        with open(ann_file, 'r') as f:
            for line in f:
                if line.startswith('#') or not line.strip():
                    continue
                parts = line.rstrip('\n').split('\t')
                if len(parts) < 19:
                    continue
                query = parts[0].strip()
                genome = query.split('|')[0] if '|' in query else query
                families = parse_cazy_entry(parts[18].strip())
                if not families:
                    continue
                total_per_genome[genome] += 1
                for fam in families:
                    family_counts[genome][fam] += 1
                    for prefix in sorted(CAZY_CLASS_MAP.keys(), key=len, reverse=True):
                        if fam.startswith(prefix):
                            class_counts[genome][prefix] += 1
                            break

    genome_order = sorted(set(list(class_counts.keys()) + list(family_counts.keys())))
    return genome_order, dict(class_counts), dict(family_counts), dict(total_per_genome)



def build_cazy_matrix(genome_order, counts_dict, items_order=None):
    """Convert {genome: {item: count}} into a DataFrame, automatically dropping all-zero columns."""
    if not genome_order or not counts_dict:
        return None
    all_items = set()
    for g in genome_order:
        if g in counts_dict:
            all_items.update(counts_dict[g].keys())
    all_items = sorted(all_items)
    if items_order:
        all_items = [it for it in items_order if it in all_items]
    df = pd.DataFrame(0, index=genome_order, columns=all_items)
    for g in genome_order:
        if g in counts_dict:
            for item, count in counts_dict[g].items():
                if item in df.columns:
                    df.at[g, item] = count
    df = df.loc[:, df.sum() > 0]
    return df


def plot_cazy_stacked_bar(df, title, output_pdf, color_dict=None, is_class=True):
    """Plot the CAZy relative abundance stacked bar chart (%)."""
    if df is None or df.empty:
        return
    df_pct = df.div(df.sum(axis=1), axis=0) * 100
    items = df_pct.columns.tolist()
    genomes = df_pct.index.tolist()
    n_items, n_genomes = len(items), len(genomes)

    bar_colors = [color_dict.get(it, '#999999') for it in items] if color_dict else \
        [plt.colormaps.get_cmap('tab20').resampled(max(n_items, 1))(i) for i in range(n_items)]

    fig, ax = plt.subplots(figsize=(max(10, n_genomes * 0.6 + 2 + len(items) * 0.18), 7))
    bottom_acc = np.zeros(n_genomes)
    bars_list = []
    for i, item in enumerate(items):
        vals = df_pct[item].values
        b = ax.bar(genomes, vals, bottom=bottom_acc, width=0.7,
                   color=bar_colors[i], edgecolor='white', linewidth=0.3, label=item)
        bars_list.append(b)
        for j, (v, bot) in enumerate(zip(vals, bottom_acc)):
            if v >= 5:
                ax.text(j, bot + v / 2, f'{v:.1f}%', ha='center', va='center',
                        fontsize=max(5, min(8, 200 / n_items)), fontweight='bold',
                        color='white' if bar_colors[i] not in ('#FEC44F', '#F39B7F') else 'black')
        bottom_acc += vals

    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.yaxis.grid(True, linestyle='--', alpha=0.3, zorder=0)
    ax.set_axisbelow(True)
    ax.tick_params(axis='x', rotation=45, labelsize=10, length=0, pad=5)
    ax.tick_params(axis='y', labelsize=10)
    ax.set_ylabel("Relative Abundance (%)", fontsize=12, fontweight='bold')
    ax.set_ylim(0, 105)

    if is_class:
        legend_labels = [f"{it}: {CAZY_CLASS_MAP.get(it, it)}" for it in items]
        legend_handles = [Patch(facecolor=color_dict.get(it, '#999'), label=lbl)
                          for it, lbl in zip(items, legend_labels)]
    else:
        legend_handles = bars_list
        legend_labels = [f"{it} (n={df[it].sum()})" for it in items]

    # ★ Compute the legend column count dynamically to avoid over-long legends flattening the figure
    if is_class:
        ncol_legend = 1
    else:
        n_items = len(legend_labels)
        if n_items <= 8:
            ncol_legend = 1
        elif n_items <= 16:
            ncol_legend = 2
        elif n_items <= 30:
            ncol_legend = 3
        else:
            ncol_legend = max(1, (n_items + 9) // 10)

    leg = ax.legend(handles=legend_handles, labels=legend_labels, loc='upper right',
                    bbox_to_anchor=(1.0, 1.0), ncol=ncol_legend, fontsize=7,
                    frameon=True, framealpha=0.9, edgecolor='#DDDDDD',
                    handlelength=1.5, handleheight=1.2, columnspacing=1.0)

    leg.get_frame().set_linewidth(0.5)
    fig.suptitle(title, fontsize=13, fontweight='bold', y=0.98)
    plt.tight_layout()
    plt.savefig(output_pdf, bbox_inches='tight', dpi=600)
    plt.close()


def plot_cazy_heatmap(df, title, output_pdf, color_map='YlOrRd', cluster_rows=False, cluster_cols=False, reverse_rows=False):
    """Plot the CAZy count heatmap with optional row/column clustering."""
    if df is None or df.empty:
        return
    from scipy.cluster.hierarchy import linkage, leaves_list
    from scipy.spatial.distance import pdist

    df_s = df.copy()
    if cluster_rows and df_s.shape[0] > 2:
        row_link = linkage(pdist(df_s.values, metric='braycurtis'), method='average')
        df_s = df_s.iloc[leaves_list(row_link)]
    if cluster_cols and df_s.shape[1] > 2:
        col_link = linkage(pdist(df_s.values.T, metric='braycurtis'), method='average')
        df_s = df_s.iloc[:, leaves_list(col_link)]
    if reverse_rows:
        df_s = df_s.iloc[::-1]
    n_genes, n_genomes = len(df_s.columns), len(df_s.index)
    fig, ax = plt.subplots(figsize=(max(10, n_genes * 0.28 + 2), max(6, n_genomes * 0.4 + 2.5)))
    im = ax.imshow(df_s.values, cmap=color_map, aspect='auto', interpolation='nearest')

    ax.set_xticks(np.arange(-0.5, n_genes, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, n_genomes, 1), minor=True)
    ax.grid(which='minor', color='white', linestyle='-', linewidth=0.4)
    ax.tick_params(which='minor', size=0)
    ax.set_xticks(range(n_genes))
    ax.set_xticklabels(df_s.columns, rotation=90, fontsize=max(4, min(7, 200 / n_genes)),
                       ha='center', va='top')
    ax.set_yticks(range(n_genomes))
    ax.set_yticklabels(df_s.index, fontsize=6)
    ax.tick_params(axis='y', length=0, left=False)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    for r in range(n_genomes):
        for c in range(n_genes):
            val = df_s.iloc[r, c]
            if val > 0:
                ax.text(c, r, str(int(val)), ha='center', va='center',
                        fontsize=max(3, min(6, 150 / n_genes)),
                        color='white' if val > df_s.values.max() * 0.6 else 'black',
                        fontweight='bold')

    fig.colorbar(im, ax=ax, fraction=0.02, pad=0.04, shrink=0.8)
    fig.suptitle(title, y=0.99, fontsize=13, fontweight='bold')
    plt.tight_layout()
    plt.savefig(output_pdf, bbox_inches='tight', dpi=300)
    plt.close()


def plot_cazy_pca(df, title, output_pdf):
    """Run PCA on the CAZy count matrix and draw a scatter plot."""
    if df is None or df.empty or len(df) < 3:
        return
    df_z = df.sub(df.mean(axis=0), axis=1).div(df.std(axis=0), axis=1).fillna(0)
    U, S, Vt = np.linalg.svd(df_z.values, full_matrices=False)
    pc = U * S
    ev = (S ** 2) / (S ** 2).sum() * 100

    genomes = df.index.tolist()
    n = len(genomes)
    colors = plt.colormaps.get_cmap('tab10').resampled(n)

    fig, ax = plt.subplots(figsize=(8, 7))
    for i, g in enumerate(genomes):
        ax.scatter(pc[i, 0], pc[i, 1], s=120, color=colors(i),
                   edgecolors='black', linewidth=0.8, zorder=5, alpha=0.85)
        ax.annotate(g, (pc[i, 0], pc[i, 1]), textcoords="offset points", xytext=(6, 6),
                    fontsize=8, fontweight='bold',
                    bbox=dict(boxstyle='round,pad=0.2', fc='white', ec='#CCCCCC', alpha=0.8))
    ax.axhline(0, color='#AAA', lw=0.5); ax.axvline(0, color='#AAA', lw=0.5)
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
    ax.yaxis.grid(True, ls='--', alpha=0.3); ax.xaxis.grid(True, ls='--', alpha=0.3)
    ax.set_axisbelow(True)
    ax.set_xlabel(f"PC1 ({ev[0]:.1f}%)", fontsize=12, fontweight='bold')
    ax.set_ylabel(f"PC2 ({ev[1]:.1f}%)", fontsize=12, fontweight='bold')
    fig.suptitle(title, fontsize=13, fontweight='bold', y=0.98)
    plt.tight_layout()
    plt.savefig(output_pdf, bbox_inches='tight', dpi=300)
    plt.close()


def run_cazy_analysis(eggnog_dir, output_dir, project_output_dir=None, rename_map=None, sorted_genomes=None):
    """
    CAZy carbohydrate-active enzyme annotation analysis main entry.
    Generates at both the Class and Family levels:
      1. Relative abundance stacked bar chart
      2. Count heatmap
      3. PCA scatter plot
    """
    import matplotlib
    matplotlib.use('Agg')

    ann_files = sorted(glob.glob(os.path.join(eggnog_dir, "*.emapper.annotations")))
    if not ann_files:
        skip("No EggNOG annotation files found; skipping CAZy analysis")
        return

    os.makedirs(output_dir, exist_ok=True)
    banner(f"🧬 CAZy carbohydrate-active enzyme annotation analysis ({len(ann_files)} annotation files in total)")

    info("Parsing CAZy info from EggNOG annotation files...")
    genome_order, class_counts, family_counts, total_per_genome = \
        parse_all_cazy_annotations(eggnog_dir)

    # ====== Apply tree-order renaming and sorting ======
    if rename_map:
        class_counts = {rename_map.get(k, k): v for k, v in class_counts.items()}
        family_counts = {rename_map.get(k, k): v for k, v in family_counts.items()}
        total_per_genome = {rename_map.get(k, k): v for k, v in total_per_genome.items()}
    if sorted_genomes:
        genome_order = [g for g in sorted_genomes if g in set(list(class_counts.keys()) + list(family_counts.keys()))]
    else:
        genome_order = sorted(set(list(class_counts.keys()) + list(family_counts.keys())))

    if not genome_order or not class_counts or not family_counts:
        skip("No CAZy info extracted from annotation files; skipping analysis")
        return

    info(f"Parsed CAZy annotations for {len(genome_order)} genomes")
    for g in genome_order:
        info(f"  {g}: {total_per_genome.get(g, 0)} genes with CAZy annotations")

    # Build the matrices
    df_class  = build_cazy_matrix(genome_order, class_counts,
                                  items_order=list(CAZY_CLASS_MAP.keys()))
    df_family = build_cazy_matrix(genome_order, family_counts)

    if df_class is None or df_class.empty:
        skip("CAZy Class count matrix is empty")
        return

    df_class.to_csv(os.path.join(output_dir, "CAZy_Class_Count_Matrix.csv"))
    if df_family is not None:
        df_family.to_csv(os.path.join(output_dir, "CAZy_Family_Count_Matrix.csv"))
    ok("CAZy count matrices exported")

    # ===================== Class level =====================
    info("Plotting CAZy Class-level stacked bar chart...")
    plot_cazy_stacked_bar(df_class, "CAZy Class Relative Abundance",
                          os.path.join(output_dir, "CAZy_Class_Stacked_Barplot.pdf"),
                          color_dict=CAZY_CLASS_COLORS, is_class=True)
    ok("CAZy Class stacked bar chart saved")

    info("Plotting CAZy Class-level heatmap...")
    plot_cazy_heatmap(df_class, "CAZy Class Distribution Heatmap",
                      os.path.join(output_dir, "CAZy_Class_Heatmap.pdf"),
                      cluster_rows=False, reverse_rows=True)
    ok("CAZy Class heatmap saved")

    info("Plotting CAZy Class-level PCA analysis plot...")
    plot_cazy_pca(df_class, "CAZy Class — PCA Analysis",
                  os.path.join(output_dir, "CAZy_Class_PCA.pdf"))
    ok("CAZy Class PCA plot saved")

    # ===================== Family level =====================
    if df_family is not None and not df_family.empty:
        # Assign colors by class (families in the same class use shade variants of the same hue)
        import colorsys, hashlib
        family_color_dict = {}
        for fam in df_family.columns:
            cls = next((p for p in sorted(CAZY_CLASS_MAP, key=len, reverse=True)
                        if fam.startswith(p)), "Unknown")
            base = CAZY_CLASS_COLORS.get(cls, '#999999')
            r, g, b = (int(base[i:i+2], 16) / 255.0 for i in (1, 3, 5))
            h, l, s = colorsys.rgb_to_hls(r, g, b)
            hv = int(hashlib.md5(fam.encode()).hexdigest(), 16) % 100
            l2 = 0.25 + (hv / 100.0) * 0.45
            r2, g2, b2 = colorsys.hls_to_rgb(h, l2, s)
            family_color_dict[fam] = '#{:02x}{:02x}{:02x}'.format(
                int(r2*255), int(g2*255), int(b2*255))

        info("Plotting CAZy Family-level stacked bar chart...")
        plot_cazy_stacked_bar(df_family, "CAZy Family Relative Abundance",
                              os.path.join(output_dir, "CAZy_Family_Stacked_Barplot.pdf"),
                              color_dict=family_color_dict, is_class=False)
        ok("CAZy Family stacked bar chart saved")

        info("Plotting CAZy Family-level heatmap...")
        plot_cazy_heatmap(df_family, "CAZy Family Distribution Heatmap",
                          os.path.join(output_dir, "CAZy_Family_Heatmap.pdf"),
                          cluster_rows=False, cluster_cols=True, reverse_rows=True)
        ok("CAZy Family heatmap saved")

        info("Plotting CAZy Family-level PCA analysis plot...")
        plot_cazy_pca(df_family, "CAZy Family — PCA Analysis",
                      os.path.join(output_dir, "CAZy_Family_PCA.pdf"))
        ok("CAZy Family PCA plot saved")
    else:
        skip("CAZy Family data is empty; skipping Family-level plotting")

    # ===================== Statistics summary =====================
    info("Generating CAZy statistics summary...")
    records = []
    for g in genome_order:
        rec = {
            'Genome': g,
            'CAZy_Annotated_Genes': total_per_genome.get(g, 0),
            'CAZy_Classes': len(class_counts.get(g, {})),
            'CAZy_Families': len(family_counts.get(g, {})),
        }
        for cls in df_class.columns:
            rec[f'Class_{cls}'] = class_counts.get(g, {}).get(cls, 0)
        if df_family is not None:
            top20 = df_family.sum().sort_values(ascending=False).head(20).index
            for fam in top20:
                rec[f'Family_{fam}'] = family_counts.get(g, {}).get(fam, 0)
        records.append(rec)
    pd.DataFrame(records).to_csv(
        os.path.join(output_dir, "CAZy_Summary_Statistics.csv"), index=False)
    ok("CAZy statistics summary saved")

    done("CAZy carbohydrate-active enzyme analysis module fully completed")
    

# ==============================================================================
# =================== Metabolic pathway heatmap and COG statistics analysis module ============================
# ==============================================================================
def run_metabolism_and_cog_analysis(eggnog_dir, prodigal_dir, output_dir, project_output_dir=None, rename_map=None, sorted_genomes=None):
    """Parse EggNOG results, extract C/N/S metabolism genes, draw heatmaps, and produce polished COG statistics plots"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.patches as mpatches

    # ★ Publication-grade COG color scheme (high contrast, colorblind-friendly)
    COG_COLORS = {
        'C': '#E64B35', 'D': '#4DBBD5', 'E': '#00A087', 'F': '#3C5488', 'G': '#F39B7F',
        'H': '#8491B4', 'I': '#91D1C2', 'J': '#DC0000', 'K': '#7E6148', 'L': '#B09C85',
        'M': '#8B5CF6', 'N': '#FEC44F', 'O': '#FB9A99', 'P': '#A6D854', 'Q': '#FFD92F',
        'R': '#E78AC3', 'S': '#666666', 'T': '#B3B3B3', 'U': '#1B9E77', 'V': '#D95F02',
        'W': '#7570B3', 'Y': '#E7298A', 'Z': '#66A61E', 'X': '#E6AB02'
    }
    COG_DESC = {
        'C': 'Energy production and conversion', 'D': 'Cell cycle control',
        'E': 'Amino acid transport and metabolism', 'F': 'Nucleotide transport and metabolism',
        'G': 'Carbohydrate transport and metabolism', 'H': 'Coenzyme transport and metabolism',
        'I': 'Lipid transport and metabolism', 'J': 'Translation, ribosomal structure',
        'K': 'Transcription', 'L': 'Replication, recombination and repair',
        'M': 'Cell wall/membrane biogenesis', 'N': 'Cell motility',
        'O': 'Posttranslational modification', 'P': 'Inorganic ion transport',
        'Q': 'Secondary metabolites', 'R': 'General function prediction only',
        'S': 'Function unknown', 'T': 'Signal transduction',
        'U': 'Intracellular trafficking', 'V': 'Defense mechanisms',
        'W': 'Extracellular structures', 'Y': 'Nuclear structure', 'Z': 'Cytoskeleton'
    }

    ann_files = glob.glob(os.path.join(eggnog_dir, "*.emapper.annotations"))
    if not ann_files:
        skip("No EggNOG annotation files found; skipping metabolism and COG analysis")
        return

    os.makedirs(output_dir, exist_ok=True)
    info("Parsing EggNOG annotation results and matching metabolic gene sets...")

    # 1. Read all prodigal protein sequences for later extraction
    seq_db = {}
    for faa_file in glob.glob(os.path.join(prodigal_dir, "*.faa")):
        with open(faa_file, 'r') as f:
            seq_id = ""
            for line in f:
                if line.startswith(">"):
                    seq_id = line[1:].strip().split()[0]
                    seq_db[seq_id] = []
                else:
                    if seq_id: seq_db[seq_id].append(line.strip())
    for k in seq_db.keys(): seq_db[k] = "\n".join(seq_db[k])

    # Data structure initialization (four-level nesting)
    metab_counts = {m: {sp: defaultdict(lambda: defaultdict(int)) for sp in sps} for m, sps in METABOLISM_KO_GENES.items()}
    # ★ Record hit sequences: key -> [(seq_id, gene_name), ...]
    hits_to_extract = defaultdict(list)
    cog_counts = defaultdict(lambda: defaultdict(int))

    for ann_file in ann_files:
        with open(ann_file, 'r') as f:
            for line in f:
                if line.startswith("#") or not line.strip(): continue
                parts = line.split('\t')
                if len(parts) < 9: continue

                query = parts[0].strip()
                genome = query.split('|')[0] if '|' in query else query
                cog_cats = parts[6].strip() if len(parts) > 6 else ""

                # COG statistics (handle multi-letter cases like CGH)
                if cog_cats and cog_cats != "-":
                    for c in cog_cats:
                        if c.isalpha():
                            cog_counts[genome][c.upper()] += 1

                # Metabolic gene matching (determined by KO, displayed by gene name)
                raw_kos = parts[11].strip() if len(parts) > 11 else ""
                ko_list = parse_kegg_list(raw_kos)
                if not ko_list:
                    continue
                # ★ Added: strip the "ko:" prefix to align with the dict format
                ko_cleaned = {ko.replace("ko:", "").upper() for ko in ko_list}
                display_name = parts[8].strip()
                if not display_name or display_name == "-":
                    display_name = "hypothetical_protein"
                for meta_type, sub_paths in METABOLISM_KO_GENES.items():
                    matched = False
                    for sub_path, ko_set in sub_paths.items():
                        if ko_cleaned & set(ko_set):
                            clean_name = re.sub(r'_\d+$', '', display_name)
                            if clean_name.lower() not in ("hypothetical_protein", "hypothetical protein", "-"):
                                metab_counts[meta_type][sub_path][genome][clean_name] += 1
                                out_key = f"{meta_type}/{sub_path}/{genome}.faa"
                                hits_to_extract[out_key].append((query, display_name))
                                matched = True
                    if matched:
                        break

    # 2. Extract sequences to folders (★ gene names included in sequence names)
    seq_out_dir = os.path.join(output_dir, "extracted_sequences")
    if hits_to_extract:
        info(f"Extracting hit sequences to {seq_out_dir} ...")
        for out_key, seq_info_list in hits_to_extract.items():
            out_path = os.path.join(seq_out_dir, out_key)
            os.makedirs(os.path.dirname(out_path), exist_ok=True)
            with open(out_path, 'w') as f_out:
                for sid, gene_name in seq_info_list:
                    if sid in seq_db:
                        f_out.write(f">{sid}|{gene_name}\n{seq_db[sid]}\n")
        ok(f"Metabolic gene sequence extraction completed (with gene name labels)")
    # ★ Rename the COG count dict separately before the plotting loop (avoids multiple renames inside the loop)
    if rename_map:
        cog_counts = {rename_map.get(sp, sp): v for sp, v in cog_counts.items()}

    # 3. Draw metabolic heatmaps
    info("Drawing C/N/S metabolism heatmaps...")
    for meta_type, sub_paths_counts in metab_counts.items():
        all_genes = []
        gene_to_subpaths = {}  # note: pluralized; values are lists
        for sp, genome_dict in sub_paths_counts.items():
            for genome, gene_dict in genome_dict.items():
                for g in gene_dict.keys():
                    if g not in all_genes:
                        all_genes.append(g)
                    if g not in gene_to_subpaths:
                        gene_to_subpaths[g] = []
                    # Append the parent sub-pathway (auto-dedup)
                    if sp not in gene_to_subpaths[g]:
                        gene_to_subpaths[g].append(sp)

        all_genomes = set()
        for sp_dict in sub_paths_counts.values():
            all_genomes.update(sp_dict.keys())
        
        # Rename only the sub_paths_counts of the current meta_type
        if rename_map:
            new_sub_paths = {}
            for sp, genome_dict in sub_paths_counts.items():
                new_genome_dict = {rename_map.get(g, g): gene_dict for g, gene_dict in genome_dict.items()}
                new_sub_paths[sp] = new_genome_dict
            sub_paths_counts = new_sub_paths
            metab_counts[meta_type] = sub_paths_counts
            all_genomes = {rename_map.get(g, g) for g in all_genomes}

        if sorted_genomes:
            all_genomes = [g for g in sorted_genomes if g in all_genomes]
        else:
            all_genomes = sorted(list(all_genomes))

        if not all_genomes:
            skip(f"{meta_type} matched no genomes; skipping plotting")
            continue
        df_counts = pd.DataFrame(0, index=all_genomes, columns=all_genes)
        for sp, genome_dict in sub_paths_counts.items():
            for genome, gene_dict in genome_dict.items():
                for gene, count in gene_dict.items():
                    if gene in df_counts.columns and genome in df_counts.index:
                        # Take the max to avoid double-counting the same gene across pathways
                        df_counts.at[genome, gene] = max(df_counts.at[genome, gene], count)

        # Drop all-zero columns
        df_counts = df_counts.loc[:, df_counts.sum() > 0]
        remaining_genes = list(df_counts.columns)
        gene_to_subpath = {g: gene_to_subpaths[g] for g in remaining_genes}

        # ★ Sort grouped by sub-pathway so genes of the same sub-pathway are adjacent
        unique_subs_ordered = sorted(set(sp for sp_list in gene_to_subpath.values() for sp in sp_list))
        genes_sorted = []
        for sp in unique_subs_ordered:
            sp_genes = [g for g in remaining_genes if sp in gene_to_subpath.get(g, [])]
            genes_sorted.extend(sp_genes)
            # Dedup, order-preserving (cross-pathway genes appear multiple times)
        seen = set()
        genes_sorted = [g for g in genes_sorted if not (g in seen or seen.add(g))]
        df_sorted = df_counts[genes_sorted]
        # ★ Force the row order to match sorted_genomes (visual top-to-bottom: 01, 02, 03...)
        if sorted_genomes:
            current_idx = [g for g in sorted_genomes if g in df_sorted.index]
            df_sorted = df_sorted.reindex(current_idx)
            df_sorted = df_sorted.iloc[::-1]
            
        # Sub-pathway colors
        sub_cmap = plt.colormaps.get_cmap('tab20').resampled(max(len(unique_subs_ordered), 1))
        sub_color_dict = {sp: sub_cmap(i % sub_cmap.N) for i, sp in enumerate(unique_subs_ordered)}

        n_genes = len(df_sorted.columns)
        n_genomes = len(df_sorted.index)
        # ★ Last-resort guard: right before the plotting code, impossible to miss
        if n_genes == 0 or n_genomes == 0:
            skip(f"{meta_type} has no valid data; skipping plotting")
            continue

        fig_width = max(10, n_genes * 0.22 + 2)
        fig_height = max(6, n_genomes * 0.35 + 3.0)
        fig = plt.figure(figsize=(fig_width, fig_height))
        # ★ Only two rows: legend + main plotting area
        gs = fig.add_gridspec(2, 1, height_ratios=[1.2, 12], hspace=0.05)

        # --- Legend ---
        ax_leg = fig.add_subplot(gs[0])
        ax_leg.axis('off')
        legend_patches = [mpatches.Patch(color=color, label=label) for label, color in sub_color_dict.items()]
        ncol_leg = max(1, min(len(legend_patches), 6))
        leg = ax_leg.legend(handles=legend_patches, loc='lower center', fontsize=5.5,
                            frameon=True, framealpha=0.95, edgecolor='#CCCCCC',
                            handlelength=1.5, handleheight=1.0,
                            title="Sub-pathways", title_fontsize=6.5,
                            borderpad=0.5, ncol=ncol_leg)
        leg.get_frame().set_linewidth(0.5)

        # --- Main plotting area (color strip + gene names + heatmap all on one axis for perfect alignment) ---
        ax = fig.add_subplot(gs[1])

        # 1. Draw the heatmap itself
        im = ax.imshow(df_sorted.values, cmap='YlOrRd', aspect='auto', interpolation='nearest')

        # 2. Draw the grouping color strip right above the heatmap (same coordinate system = perfect alignment)
        strip_y = n_genomes - 0.5
        strip_h = max(0.5, n_genomes * 0.03)

        for i, g in enumerate(df_sorted.columns):
            paths_list = gene_to_subpaths.get(g, [])
            n_paths = len(paths_list)
            if n_paths == 1:
                ax.add_patch(mpatches.Rectangle(
                    (i - 0.5, strip_y), 1, strip_h,
                    facecolor=sub_color_dict.get(paths_list[0], '#999999'),
                    edgecolor='none'))
            elif n_paths > 1:
                # Split horizontally into N equal parts
                width_per_path = 1.0 / n_paths
                for j, p in enumerate(paths_list):
                    ax.add_patch(mpatches.Rectangle(
                        (i - 0.5 + j * width_per_path, strip_y),
                        width_per_path, strip_h,
                        facecolor=sub_color_dict.get(p, '#999999'),
                        edgecolor='none'))

        # 3. Separator line between the color strip and the heatmap
        ax.axhline(y=strip_y, color='#AAAAAA', linewidth=0.8, zorder=3)

        # 4. Sub-pathway grouping boundary dashed lines (spanning the heatmap + color strip)
        prev_sp = None
        for i, g in enumerate(df_sorted.columns):
            curr_sp = gene_to_subpaths.get(g, [""])[0] if gene_to_subpaths.get(g) else ""
            if prev_sp is not None and curr_sp != prev_sp:
                ax.plot([i - 0.5, i - 0.5], [-0.5, strip_y + strip_h],
                        color='#555555', linewidth=1.0, linestyle='--', alpha=0.6, zorder=3)
            prev_sp = curr_sp

        # 5. Restore gene names at the bottom (native ticks, perfectly aligned with the heatmap grid)
        ax.set_xticks(range(n_genes))
        ax.set_xticklabels(df_sorted.columns, rotation=90, fontsize=max(3, min(7, 200/n_genes)), ha='center', va='top')
        ax.tick_params(axis='x', length=0)

        # 6. Extend the y-axis upper range so the top color strip is visible
        ax.set_ylim(-0.5, strip_y + strip_h + 0.3)

        # 7. White grid lines (covering only the heatmap area)
        ax.set_xticks(np.arange(-0.5, n_genes, 1), minor=True)
        ax.set_yticks(np.arange(-0.5, n_genomes, 1), minor=True)
        ax.grid(which='minor', color='white', linestyle='-', linewidth=0.4)
        ax.tick_params(which='minor', size=0)

        # 8. y axis
        ax.set_yticks(range(n_genomes))
        ax.set_yticklabels(df_sorted.index, fontsize=6)
        ax.tick_params(axis='y', length=0, left=False)
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

        # 9. Value annotations
        for row_idx in range(n_genomes):
            for col_idx in range(n_genes):
                val = df_sorted.iloc[row_idx, col_idx]
                if val > 0:
                    ax.text(col_idx, row_idx, str(int(val)),
                            ha='center', va='center',
                            fontsize=max(3, min(6, 150/n_genes)),
                            color='white' if val > df_sorted.values.max() * 0.6 else 'black',
                            fontweight='bold')

        # 10. Color bar
        fig.colorbar(im, ax=ax, fraction=0.02, pad=0.04, shrink=0.75)
        fig.suptitle(f"{meta_type} Metabolism Gene Distribution", y=0.99, fontsize=13, fontweight='bold')
        out_pdf = os.path.join(output_dir, f"{meta_type}_Metabolism_Heatmap.pdf")
        plt.savefig(out_pdf, bbox_inches='tight', dpi=300)
        plt.close()
        ok(f"{meta_type} metabolism heatmap saved: {out_pdf}")

    # ==============================================================================
    # 4. Advanced COG statistics and plotting
    # ==============================================================================
    if cog_counts:
        info("Running COG functional category statistics and polished plotting...")
        df_cog = pd.DataFrame(cog_counts).fillna(0).astype(int).T
        # ★ Zero-fill rows: ensure all sorted_genomes appear in the COG data
        #   so the R script's drop.tip removes no tips and the tree structure stays unchanged
        if sorted_genomes:
            for g in sorted_genomes:
                if g not in df_cog.index:
                    df_cog.loc[g] = 0
            ordered_idx = [g for g in sorted_genomes if g in df_cog.index]
            df_cog = df_cog.reindex(ordered_idx)

        cog_csv = os.path.join(output_dir, "COG_Category_Statistics.csv")
        df_cog.to_csv(cog_csv)
        ok(f"COG statistics table saved: {cog_csv}")

        present_cogs = sorted(list(df_cog.columns))

        fig, ax = plt.subplots(figsize=(max(10, len(df_cog.index)*0.7), 7))
        bottom_acc = np.zeros(len(df_cog.index))
        bars_list = []
        for cog in present_cogs:
            vals = df_cog[cog].values
            b = ax.bar(df_cog.index, vals, bottom=bottom_acc, width=0.75,
                       color=COG_COLORS.get(cog, '#999999'),
                       edgecolor='white', linewidth=0.3, label=cog)
            bars_list.append(b)
            bottom_acc += vals

        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        ax.spines['left'].set_color('#333333')
        ax.spines['bottom'].set_color('#333333')
        ax.yaxis.grid(True, linestyle='--', alpha=0.4, color='#CCCCCC', zorder=0)
        ax.set_axisbelow(True)
        ax.tick_params(axis='x', rotation=45, labelsize=10, length=0, pad=5)
        ax.tick_params(axis='y', labelsize=10, length=3, width=0.8, color='#333333')
        ax.set_ylabel("Number of Genes", fontsize=12, fontweight='bold', labelpad=10)

        legend_labels = [f"{cog}: {COG_DESC.get(cog, 'Unknown')}" for cog in present_cogs]
        leg = ax.legend(handles=bars_list, labels=legend_labels,
                        loc='upper right', bbox_to_anchor=(1.0, 1.0),
                        ncol=2, fontsize=7, frameon=True, fancybox=True,
                        shadow=False, framealpha=0.9, edgecolor='#DDDDDD',
                        handlelength=1.5, handleheight=1.2, columnspacing=1.0)
        leg.get_frame().set_linewidth(0.5)

        plt.tight_layout()
        cog_pdf = os.path.join(output_dir, "COG_Category_Stacked_Barplot.pdf")
        plt.savefig(cog_pdf, bbox_inches='tight', dpi=600)
        plt.close()
        ok(f"Polished COG stacked bar chart saved: {cog_pdf}")

        # ==============================================================================
        # 5. COG heatmap (relative abundance, rows aligned with the tree, columns A-Z)
        # ==============================================================================
        info("Generating COG abundance heatmap...")
        df_cog_plot = df_cog[sorted(df_cog.columns)]
        # Use relative abundance (%) instead of Z-score
        df_pct = df_cog_plot.div(df_cog_plot.sum(axis=1), axis=0) * 100
        df_pct = df_pct.iloc[::-1]          # 30→1, consistent with the CAFE5/BAMM tree
        df_cog_plot = df_cog_plot.iloc[::-1]  # reverse in sync to keep raw_val aligned
        n_rows = len(df_pct.index)
        n_cols = len(df_pct.columns)
        fig_w = max(12, n_cols * 0.28 + 3)
        fig_h = max(6, n_rows * 0.45 + 2)
        fig, ax = plt.subplots(figsize=(fig_w, fig_h))
        im = ax.imshow(df_pct.values, cmap='YlOrRd', aspect='auto', interpolation='nearest')

        ax.set_xticks(np.arange(-0.5, n_cols, 1), minor=True)
        ax.set_yticks(np.arange(-0.5, n_rows, 1), minor=True)
        ax.grid(which='minor', color='white', linestyle='-', linewidth=0.5)
        ax.tick_params(which='minor', size=0)
        ax.set_xticks(range(n_cols))
        ax.set_xticklabels(df_pct.columns, rotation=90, fontsize=max(5, min(9, 150 / n_cols)),
                   ha='center', va='top')
        ax.set_yticks(range(n_rows))
        ax.set_yticklabels(df_pct.index, fontsize=7)
        ax.tick_params(axis='y', length=0, left=False)
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

        for r in range(n_rows):
            for c in range(n_cols):
                pct_val = df_pct.iloc[r, c]
                raw_val = int(df_cog_plot.iloc[r, c])
                if pct_val > 0:
                    text_color = 'white' if pct_val > df_pct.values.max() * 0.6 else 'black'
                    ax.text(c, r, f"{pct_val:.1f}\n({raw_val})", ha='center', va='center',
                            fontsize=max(3, min(5, 120 / n_cols)),
                            color=text_color, fontweight='bold')

        cbar = fig.colorbar(im, ax=ax, fraction=0.02, pad=0.04, shrink=0.8)
        cbar.set_label('Relative Abundance (%)', fontsize=10)
        fig.suptitle("COG Category Relative Abundance Heatmap (%)", y=0.99,
                     fontsize=13, fontweight='bold')
        plt.tight_layout()
        cog_heatmap_pdf = os.path.join(output_dir, "COG_Relative_Abundance_Heatmap.pdf")
        plt.savefig(cog_heatmap_pdf, bbox_inches='tight', dpi=600)
        plt.close()
        ok(f"COG relative abundance heatmap saved: {cog_heatmap_pdf}")


# ==============================================================================
# ================= OrthoFinder UpSet Plot Module =====================
# ==============================================================================
def parse_orthogroups_to_binary(og_file):
    """Parse Orthogroups.tsv and generate a binary presence/absence matrix"""
    try:
        df = pd.read_csv(og_file, sep='\t', index_col=0)
        species_cols = [c for c in df.columns if c not in ['Total', 'Total assigned', 'Total unassigned']]
        df = df[species_cols]
        binary_df = df.copy()
        for col in binary_df.columns:
            binary_df[col] = binary_df[col].apply(lambda x: 0 if pd.isna(x) or x == '' else 1)
        binary_df = binary_df[binary_df.sum(axis=1) > 0]
        return binary_df
    except Exception as e:
        fail(f"Failed to parse Orthogroups.tsv: {e}")
        return None


def plot_custom_upset_and_stats(binary_df, output_dir, min_subset_size=10):
    """Plot using the standard upsetplot library; supports frequency filtering, friendly to multi-genome datasets"""
    try:
        import warnings
        warnings.filterwarnings("ignore", category=FutureWarning)
        os.environ['QT_QPA_PLATFORM'] = 'offscreen'

        from upsetplot import UpSet, from_indicators
        genomes = binary_df.columns.tolist()
        n_genomes = len(genomes)
        total_og = len(binary_df)

        # --- 1. Numeric statistics and export ---
        stats_records = []
        core_og = len(binary_df[binary_df.sum(axis=1) == n_genomes])
        for genome in genomes:
            count = binary_df[genome].sum()
            unique = len(binary_df[(binary_df.sum(axis=1) == 1) & (binary_df[genome] == 1)])
            stats_records.append({
                'Genome': genome,
                'Total_OG_Count': count,
                'Unique_OG_Count': unique,
                'Percentage(%)': round(count / total_og * 100, 2)
            })
        stats_df = pd.DataFrame(stats_records)
        stats_df.loc[len(stats_df)] = ['--- Overall ---', total_og, len(binary_df[binary_df.sum(axis=1) == 1]), 100.0]
        stats_df.loc[len(stats_df)] = ['--- Core OGs ---', core_og, '-', '-']
        stats_file = os.path.join(output_dir, "Orthogroups_Statistics.tsv")
        stats_df.to_csv(stats_file, sep='\t', index=False)
        ok(f"Orthogroups numeric statistics exported")

        # --- 2. Build upsetplot data ---
        upset_data = from_indicators(binary_df.columns, data=binary_df.astype(bool))

        # ====== Strategy A: one main plot (filtered by min_subset_size) ======
        upset = UpSet(
            upset_data,
            subset_size='count',
            show_counts=True,
            sort_by='cardinality',
            min_subset_size=min_subset_size,
        )
        upset.plot()
        plt.suptitle(f'Orthogroups UpSet Plot (min_subset_size >= {min_subset_size})', fontsize=12, y=1.02)
        main_pdf = os.path.join(output_dir, f"UpSet_main_min{min_subset_size}.pdf")
        plt.savefig(main_pdf, format='pdf', dpi=300, bbox_inches='tight')
        plt.close()
        ok(f"Main UpSet plot exported")

        # ====== Strategy B: split into two subplots (shared vs unique) for clarity ======
        # Subplot 1: orthogroups shared by >= 2 genomes
        shared_df = binary_df[binary_df.sum(axis=1) >= 2]
        if len(shared_df) > 0:
            shared_data = from_indicators(shared_df.columns, data=shared_df.astype(bool))
            upset_shared = UpSet(
                shared_data,
                subset_size='count',
                show_counts=True,
                sort_by='cardinality',
                min_subset_size=max(min_subset_size, 2),
            )
            upset_shared.plot()
            plt.suptitle(f'Shared Orthogroups (>= 2 genomes, n={len(shared_df)})', fontsize=12, y=1.02)
            shared_pdf = os.path.join(output_dir, "UpSet_shared.pdf")
            plt.savefig(shared_pdf, format='pdf', dpi=300, bbox_inches='tight')
            plt.close()
            ok(f"Shared subplot exported")

        # Subplot 2: orthogroups unique to each genome
        unique_df = binary_df[binary_df.sum(axis=1) == 1]
        if len(unique_df) > 0:
            unique_data = from_indicators(unique_df.columns, data=unique_df.astype(bool))
            upset_unique = UpSet(
                unique_data,
                subset_size='count',
                show_counts=True,
                sort_by='cardinality',
                min_subset_size=1,
            )
            upset_unique.plot()
            plt.suptitle(f'Unique Orthogroups (single genome, n={len(unique_df)})', fontsize=12, y=1.02)
            unique_pdf = os.path.join(output_dir, "UpSet_unique.pdf")
            plt.savefig(unique_pdf, format='pdf', dpi=300, bbox_inches='tight')
            plt.close()
            ok(f"Unique subplot exported")

        info(f"Generated 3 plots + 1 statistics table in total. Increase --upset-min to simplify further.")
        return True
    except ImportError:
        fail("upsetplot library missing, skipping plotting")
        return False
    except Exception as e:
        fail(f"UpSet plotting error: {e}")
        return False


# ==============================================================================
# ============================= EggNOG Functional Annotation ==============================
# ==============================================================================
def run_eggnog_annotation(prodigal_dir, output_dir, threads, eggnog_db_dir, env_name="genome_egg", env_mgr=None):
    """Run EggNOG-mapper to functionally annotate protein sequences (explicit environment invocation)"""
    faa_files = sorted(glob.glob(os.path.join(prodigal_dir, "*.faa")))
    if not faa_files:
        skip(f"EggNOG: no .faa files found in {prodigal_dir}")
        return

    os.makedirs(output_dir, exist_ok=True)
    step_banner(4, f"EggNOG-mapper functional annotation ({len(faa_files)} protein files in total)")

    os.makedirs('/tmp/eggnog_tmp', exist_ok=True)
    for idx, faa_file in enumerate(faa_files, 1):
        base_name = os.path.splitext(os.path.basename(faa_file))[0]
        output_prefix = os.path.join(output_dir, base_name)
        check_file = output_prefix + ".emapper.annotations"
        if os.path.exists(check_file):
            skip(f"[{idx}/{len(faa_files)}] {os.path.basename(check_file)}")
            continue
        info(f"[{idx}/{len(faa_files)}] Analyzing: {os.path.basename(faa_file)}")
        args = ['-i', faa_file, '--output', output_prefix,
                '--cpu', str(threads), '--temp_dir', '/tmp/eggnog_tmp']
        if eggnog_db_dir:
            args.extend(['--data_dir', eggnog_db_dir])
        result = env_mgr.run_tool(env_name, "emapper.py", args,
                                  log_file=GLOBAL_LOG_FILE,
                                  spinner_name=f"EggNOG {os.path.basename(faa_file)}")
        if result.returncode == 0:
            ok(f"[{idx}/{len(faa_files)}] {os.path.basename(faa_file)}")
        else:
            fail(f"[{idx}/{len(faa_files)}] {os.path.basename(faa_file)}")
    done("EggNOG-mapper annotation workflow finished")


# ==============================================================================
# ======================= FastANI & CompareM (AAI) ==========================
# ==============================================================================
def sanitize_filename(filename):
    """Replace spaces and special characters in filenames with underscores"""
    name, ext = os.path.splitext(filename)
    clean_name = name.strip().replace(" ", "_")
    for ch in ("(", ")", "[", "]", ":", ";", ",", "#", "!", "'", '"'):
        clean_name = clean_name.replace(ch, "_")
    while "__" in clean_name:
        clean_name = clean_name.replace("__", "_")
    clean_name = clean_name.strip("_")
    return clean_name + ext


def prepare_clean_input_for_ani(in_dir, work_dir):
    """Create a space-free symlink directory for FastANI and CompareM (auto-detects all DNA sequence formats)"""
    clean_input_dir = os.path.join(work_dir, "clean_genomes_for_ani")
    if os.path.exists(clean_input_dir):
        shutil.rmtree(clean_input_dir)
    os.makedirs(clean_input_dir, exist_ok=True)
    genome_files = []
    for ext in (".fna", ".fasta", ".fa", ".FNA", ".FASTA", ".FA"):
        genome_files.extend(glob.glob(os.path.join(in_dir, f"*{ext}")))
    genome_files = sorted(set(genome_files))
    name_map = {}
    renamed_count = 0
    for gf in genome_files:
        original_name = os.path.basename(gf)
        # Uniformly rename to the .fna suffix so CompareM --file_ext fna matches correctly
        clean_base = sanitize_filename(original_name)
        name_root, _ = os.path.splitext(clean_base)
        clean_name = name_root + ".fna"
        name_map[clean_name] = original_name
        clean_path = os.path.join(clean_input_dir, clean_name)
        os.symlink(os.path.abspath(gf), clean_path)
        if original_name != clean_name:
            renamed_count += 1
    if not genome_files:
        return None, None
    return clean_input_dir, name_map


def run_fastani_comparem_pipeline(input_dir, output_dir, threads, env_name="genome_wf", env_mgr=None):
    """Run the FastANI and CompareM (AAI) analysis pipeline (invoked via conda run)"""
    import pandas as pd
    import numpy as np
    ani_dir = os.path.join(output_dir, "03_fastani_comparem")
    os.makedirs(ani_dir, exist_ok=True)

    step_banner(3, "FastANI (ANI) & CompareM (AAI) analysis")
    genome_files = []
    for ext in (".fna", ".fasta", ".fa", ".FNA", ".FASTA", ".FA"):
        genome_files.extend(glob.glob(os.path.join(input_dir, f"*{ext}")))
    genome_files = sorted(set(genome_files))
    if not genome_files:
        skip(f"No genome files found in {input_dir}")
        return

    # 1. Run FastANI
    info("Starting average nucleotide identity (ANI) computation...")
    genome_list_file = os.path.join(ani_dir, "genome_list.txt")
    with open(genome_list_file, "w") as f:
        for gf in genome_files:
            f.write(os.path.abspath(gf) + "\n")
    fastani_out = os.path.join(ani_dir, "fastani.out")
    if not os.path.exists(fastani_out):
        fastani_args = ["--ql", genome_list_file, "--rl", genome_list_file,
                        "-o", fastani_out, "-t", str(threads), "--minFraction", "0"]
        result = env_mgr.run_tool(env_name, "fastANI", fastani_args,
                                  log_file=GLOBAL_LOG_FILE, spinner_name="FastANI computation")
        if result.returncode == 0:
            ok("FastANI finished")
        else:
            fail("FastANI run failed")
            return
    else:
        skip("FastANI results already exist")

    # 2. Run CompareM
    info("Starting average amino acid identity (AAI) computation...")
    comparem_dir = os.path.join(ani_dir, "comparem_out")
    aai_summary = os.path.join(comparem_dir, "aai", "aai_summary.tsv")
    if not os.path.exists(aai_summary):
        if os.path.exists(comparem_dir):
            shutil.rmtree(comparem_dir)
        os.makedirs(comparem_dir, exist_ok=True)
        # CompareM's internal shell concatenation does not handle paths with spaces; when spaces are present, run in a space-free temporary directory first
        # and move the results back to comparem_dir afterwards
        staged = " " in input_dir or " " in comparem_dir
        if staged:
            staging_root = tempfile.mkdtemp(prefix="comparem_wf_")
            st_in = os.path.join(staging_root, "input")
            st_out = os.path.join(staging_root, "out")
            os.makedirs(st_in)
            for gf in genome_files:
                shutil.copy2(gf, os.path.join(st_in, os.path.basename(gf)))
            info("Path contains spaces; CompareM will run in a temporary directory and results will be moved back")
            comparem_args = ["aai_wf", "--file_ext", "fna", "-c", str(threads), st_in, st_out]
        else:
            comparem_args = ["aai_wf", "--file_ext", "fna", "-c", str(threads), input_dir, comparem_dir]
        result = env_mgr.run_tool(env_name, "comparem", comparem_args,
                                  log_file=GLOBAL_LOG_FILE, spinner_name="CompareM computation")
        if result.returncode == 0:
            if staged:
                for item in os.listdir(st_out):
                    dest = os.path.join(comparem_dir, item)
                    if os.path.isdir(dest):
                        shutil.rmtree(dest)
                    shutil.move(os.path.join(st_out, item), dest)
                shutil.rmtree(staging_root, ignore_errors=True)
            ok("CompareM finished")
        else:
            fail("CompareM run failed")
            return
    else:
        skip("CompareM results already exist")

    # 3. Generate upper-triangular matrix
    info("Generating upper-triangular data table...")

    def safe_write_csv(filepath, df, **kwargs):
        if os.path.exists(filepath):
            try:
                os.remove(filepath)
            except PermissionError:
                os.chmod(filepath, 0o644)
                os.remove(filepath)
        df.to_csv(filepath, **kwargs)

    def restore_name(name):
        return os.path.splitext(os.path.basename(str(name)))[0]

    def generate_upper_triangular_matrix(df, val_col, item1_col, item2_col, output_file):
        matrix = df.pivot(index=item1_col, columns=item2_col, values=val_col)
        all_genomes = sorted(set(str(x) for x in matrix.index).union(set(str(x) for x in matrix.columns)))
        matrix = matrix.reindex(index=all_genomes, columns=all_genomes)
        for i in matrix.index:
            for j in matrix.columns:
                if pd.isna(matrix.loc[i, j]) and not pd.isna(matrix.loc[j, i]):
                    matrix.loc[i, j] = matrix.loc[j, i]
        mask = np.triu(np.ones(matrix.shape), k=0).astype(bool)
        upper_matrix = matrix.where(mask, "")
        for g in all_genomes:
            upper_matrix.loc[g, g] = 100.0
        upper_matrix = upper_matrix.fillna("N/A")
        safe_write_csv(output_file, upper_matrix, sep="\t")
        ok(f"Matrix generated successfully: {os.path.basename(output_file)}")

    # ---------- Processing ANI ----------
    ani_file = os.path.join(ani_dir, "fastani.out")
    if os.path.exists(ani_file):
        try:
            ani_df = pd.read_csv(ani_file, sep="\t", header=None, names=["query", "ref", "ani", "match", "total"])
            ani_df["query"] = ani_df["query"].apply(restore_name)
            ani_df["ref"] = ani_df["ref"].apply(restore_name)
            generate_upper_triangular_matrix(ani_df, "ani", "query", "ref", os.path.join(ani_dir, "ANI_Upper_Matrix.tsv"))
        except Exception as e:
            fail(f"Error processing FastANI results: {e}")

    # ---------- Processing AAI ----------
    aai_file = os.path.join(ani_dir, "comparem_out", "aai", "aai_summary.tsv")
    if os.path.exists(aai_file):
        try:
            aai_df = pd.read_csv(aai_file, sep="\t")
            info(f"CompareM output column names: {list(aai_df.columns)}")
            col_a = col_b = col_aai = None
            for c in aai_df.columns:
                cl = c.lower().strip()
                if cl == "genome a":
                    col_a = c
                elif cl == "genome b":
                    col_b = c
                elif cl in ("mean aai", "aai"):
                    col_aai = c
            if not (col_a and col_b):
                cols = list(aai_df.columns)
                if len(cols) >= 2:
                    col_a = col_a or cols[0]
                    col_b = col_b or cols[1]
            if not col_aai:
                for c in aai_df.columns:
                    if c not in [col_a, col_b]:
                        try:
                            if aai_df[c].astype(float).notna().any():
                                col_aai = c
                                break
                        except (ValueError, TypeError):
                            continue
            if col_a and col_b and col_aai:
                info(f"Using columns: A='{col_a}', B='{col_b}', AAI='{col_aai}'")
                aai_df[col_a] = aai_df[col_a].astype(str).map(restore_name)
                aai_df[col_b] = aai_df[col_b].astype(str).map(restore_name)
                aai_df = aai_df.drop_duplicates(subset=[col_a, col_b])
                generate_upper_triangular_matrix(aai_df, col_aai, col_a, col_b, os.path.join(ani_dir, "AAI_Upper_Matrix.tsv"))
            else:
                fail(f"Cannot identify CompareM output column names. Available columns: {list(aai_df.columns)}")
        except Exception as e:
            fail(f"Error processing CompareM results: {e}")


def merge_ani_aai_upper_matrices(ani_dir, force=False):
    """Merge the ANI / AAI upper-triangular matrices into an Excel file (Merged_ANI_AAI.xlsx).

    Each data cell shows two lines: the first is ANI, the second is AAI (with word wrap).
    Requires ANI_Upper_Matrix.tsv and AAI_Upper_Matrix.tsv to already exist in the same directory.
    """
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Alignment, Font, PatternFill
    except ImportError:
        fail("openpyxl library missing; cannot generate the merged ANI/AAI Excel."
             "Please install it in the genome_wf environment: conda run -n genome_wf pip install openpyxl")
        return None

    ani_file = os.path.join(ani_dir, "ANI_Upper_Matrix.tsv")
    aai_file = os.path.join(ani_dir, "AAI_Upper_Matrix.tsv")
    out_path = os.path.join(ani_dir, "Merged_ANI_AAI.xlsx")
    if not force and os.path.exists(out_path):
        skip("Merged_ANI_AAI.xlsx — already exists, skipping")
        return out_path
    if not (os.path.exists(ani_file) and os.path.exists(aai_file)):
        skip("Missing ANI/AAI upper-triangular matrices, skipping merged Excel generation")
        return None

    def read_upper(path):
        """Read an upper-triangular matrix, auto-complete symmetric values, skip empty fields and abnormal characters"""
        with open(path) as f:
            lines = [l.rstrip("\n") for l in f if l.strip()]
        header = lines[0].lstrip("#").split("\t")
        names = [h.strip() for h in header[1:] if h.strip()]
        matrix = {}
        for line in lines[1:]:
            parts = [p.strip() for p in line.split("\t")]
            row_name = parts[0]
            if not row_name:
                continue
            for j, val in enumerate(parts[1:]):
                val = val.strip(";,")
                if not val or val.upper() == "N/A":
                    continue
                try:
                    v = float(val)
                except ValueError:
                    try:
                        v = float(val.replace(",", "."))
                    except ValueError:
                        continue
                if j < len(names):
                    matrix[(row_name, names[j])] = v
                    matrix[(names[j], row_name)] = v
        return names, matrix

    ani_names, ani = read_upper(ani_file)
    _, aai = read_upper(aai_file)
    names = ani_names

    wb = Workbook()
    ws = wb.active
    ws.title = "ANI_AAI"
    wrap = Alignment(wrapText=True, horizontal="center", vertical="center")
    bold = Font(bold=True)
    header_fill = PatternFill("solid", fgColor="D9E1F2")

    ws.cell(row=1, column=1, value="Genome").font = bold
    ws.cell(row=1, column=1).fill = header_fill
    ws.cell(row=1, column=1).alignment = wrap
    for j, n in enumerate(names, start=2):
        cell = ws.cell(row=1, column=j, value=n)
        cell.font = bold
        cell.fill = header_fill
        cell.alignment = wrap

    for i, n1 in enumerate(names, start=2):
        cell = ws.cell(row=i, column=1, value=n1)
        cell.font = bold
        cell.fill = header_fill
        cell.alignment = wrap
        for j, n2 in enumerate(names, start=2):
            if n1 == n2:
                text = "100.00\n100.00"
            else:
                a = ani.get((n1, n2))
                b = aai.get((n1, n2))
                text = (f"{a:.2f}\n{b:.2f}" if a is not None and b is not None
                        else "NA\nNA")
            ws.cell(row=i, column=j, value=text).alignment = wrap

    ws.column_dimensions["A"].width = 12
    for j in range(2, len(names) + 2):
        col = ws.cell(row=1, column=j).column_letter
        ws.column_dimensions[col].width = 9
    for i in range(2, len(names) + 2):
        ws.row_dimensions[i].height = 28

    wb.save(out_path)
    ok(f"ANI/AAI merged table saved: {out_path}")
    return out_path


# ============================================================================
# ======================= Advanced Analysis Function Definitions ===========================
# ============================================================================
def advanced_cafe_visualization(cafe_out_dir, tree_file, output_dir, fna_input_dir, env_mgr=None, reverse_rename_map=None):
    try:
        tree_pdf = os.path.join(output_dir, "cafe_tree_plot.pdf")
        cafeplotter_path = env_mgr.get_tool_path("genome_wf", "cafeplotter")
        if cafeplotter_path:
            cmd_plot = [cafeplotter_path, "-i", cafe_out_dir, "-o", f"{output_dir}/plots", "--format", "pdf"]
            info("Trying to run cafeplotter for plotting...")
            try:
                subprocess.run(cmd_plot, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                plot_pdfs = glob.glob(os.path.join(output_dir, "plots", "*.pdf"))
                if plot_pdfs:
                    shutil.copy2(plot_pdfs[0], tree_pdf)
                    ok("Tree plot generated and integrated")
            except Exception:
                skip("cafeplotter failed, generating feature plots only")
        else:
            skip("cafeplotter not found, generating feature plots only")

        tree = Phylo.read(tree_file, 'newick')
        species_order = [leaf.name.strip("'\"") for leaf in tree.get_terminals()]
        species_order = species_order[::-1]

        count_file = os.path.join(cafe_out_dir, "Base_count.tab")
        change_file = os.path.join(cafe_out_dir, "Base_change.tab")
        count_df = pd.read_csv(count_file, sep='\t', index_col=0)
        leaf_families = {}
        for col in count_df.columns:
            if '<' in col and '>' in col:
                sp = col.split('<')[0].strip()
                leaf_families[sp] = (count_df[col] > 0).sum()
        change_df = pd.read_csv(change_file, sep='\t', index_col=0)
        node_net = {}
        for col in change_df.columns:
            if '<' in col and '>' in col:
                sp = col.split('<')[0].strip()
                series = change_df[col]
                node_net[sp] = series[series > 0].sum() - (-series[series < 0].sum())

        genome_sizes = {}
        for sp in species_order:
            original_name = reverse_rename_map.get(sp, sp) if reverse_rename_map else sp
            fasta_path = None
            for ext in ['.fna', '.fasta', '.fa']:
                test_path = os.path.join(fna_input_dir, original_name + ext)
                if os.path.exists(test_path):
                    fasta_path = test_path
                    break

            if fasta_path:
                total_bp = sum(len(rec.seq) for rec in SeqIO.parse(fasta_path, 'fasta'))
                genome_sizes[sp] = total_bp / 1e6
            else:
                genome_sizes[sp] = np.nan

        families = [leaf_families.get(sp, 0) for sp in species_order]
        net_vals = [node_net.get(sp, 0) for sp in species_order]
        genomes = [genome_sizes.get(sp, np.nan) for sp in species_order]

        info("Plotting the combined gene family count and genome size figure...")
        n = len(species_order)
        fig_height = max(6, n * 0.3)
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6, fig_height), gridspec_kw={'width_ratios': [1, 0.8]})
        y_pos = np.arange(n)
        ax1.barh(y_pos, families, color='steelblue', height=0.6)
        ax1.set_yticks(y_pos)
        ax1.set_yticklabels(species_order, fontsize=8)
        ax1.invert_yaxis()
        ax1.set_xlabel('Gene families (Count)', fontsize=10)
        ax1.set_title('Orthologues number', fontsize=10)
        valid_genomes = [g for g in genomes if not np.isnan(g)]
        min_size, max_size = 150, 400
        if len(valid_genomes) > 1:
            min_g, max_g = min(valid_genomes), max(valid_genomes)
            sizes = [min_size + (g - min_g)/(max_g - min_g)*(max_size - min_size) if not np.isnan(g) else 0 for g in genomes]
        else:
            sizes = [100 if not np.isnan(g) else 0 for g in genomes]
        colors = ['red' if net>0 else 'green' if net<0 else 'gray' for net in net_vals]
        for i, (s, c) in enumerate(zip(sizes, colors)):
            if s > 0:
                ax2.scatter(0, i, s=s, color=c, edgecolors='black', linewidth=0.5, alpha=0.8)
        ax2.set_yticks(y_pos)
        ax2.set_yticklabels([])
        ax2.invert_yaxis()
        ax2.set_xlim(-0.5, 0.5)
        ax2.set_xticks([])
        ax2.set_title('Genome size (area)\n& net gain/loss (color)', fontsize=10)
        legend_elements = [
            Patch(facecolor='red', edgecolor='black', label='Net gain (gain > loss)'),
            Patch(facecolor='green', edgecolor='black', label='Net loss (loss > gain)'),
            Patch(facecolor='gray', edgecolor='black', label='No net change'),
        ]
        if len(valid_genomes) > 1:
            import math
            d_min = 2 * math.sqrt(min_size / math.pi)
            d_max = 2 * math.sqrt(max_size / math.pi)
            legend_elements.append(Line2D([0], [0], marker='o', color='w', markerfacecolor='gray', markersize=d_min, label=f'Smallest genome ({min_g:.1f} Mbp)'))
            legend_elements.append(Line2D([0], [0], marker='o', color='w', markerfacecolor='gray', markersize=d_max, label=f'Largest genome ({max_g:.1f} Mbp)'))
        ax2.legend(handles=legend_elements, loc='upper right', fontsize=8, labelspacing=1.5)
        plt.tight_layout()
        right_pdf = os.path.join(output_dir, "right_statistics_plots.pdf")
        plt.savefig(right_pdf, format='pdf', bbox_inches='tight')
        plt.close(fig)
        ok(f"Side combined plot finished: {right_pdf}")

        if os.path.exists(tree_pdf) and os.path.exists(right_pdf) and 'PdfMerger' in globals():
            final_pdf = os.path.join(output_dir, "Final_Figure_CAFE5.pdf")
            merger = PdfMerger()
            merger.append(tree_pdf)
            merger.append(right_pdf)
            with open(final_pdf, "wb") as fout:
                merger.write(fout)
            merger.close()

        info("Exporting detailed node and branch statistics tables...")
        col_to_cafe = {c: (re.search(r'<(\d+)>', c).group(1) if re.search(r'<(\d+)>', c) else c) for c in count_df.columns}
        node_family_counts = {col_to_cafe[k]: int(v) for k, v in ((count_df > 0).sum(axis=0)).to_dict().items()}
        node_total_genes = {col_to_cafe[k]: int(v) for k, v in (count_df.sum(axis=0)).to_dict().items()}
        branch_gain, branch_loss = defaultdict(int), defaultdict(int)
        for col in change_df.columns:
            cid = col_to_cafe.get(col, col)
            branch_gain[cid] += int(change_df[col][change_df[col] > 0].sum())
            branch_loss[cid] += int(-change_df[col][change_df[col] < 0].sum())

        asr_file = os.path.join(cafe_out_dir, "Base_asr.tre")
        with open(asr_file) as f:
            text = f.read()
        first_tree_line = next((line for line in text.split('\n') if line.strip().startswith('TREE')), None)
        if first_tree_line:
            newick_str = first_tree_line.split('=', 1)[1].strip().rstrip(';') + ';'
            asr_tree = Phylo.read(io.StringIO(newick_str), 'newick')

        def get_tip_set(tr, node):
            if node.is_terminal():
                return {re.sub(r'<.*', '', node.name)}
            tips = set()
            for child in node.clades:
                tips.update(get_tip_set(tr, child))
            return tips

        asr_map = {}
        for clade in asr_tree.find_clades():
            if clade.name and '<' in clade.name:
                m = re.search(r'<(\d+)>', clade.name)
                if m:
                    asr_map[frozenset(get_tip_set(asr_tree, clade))] = m.group(1)

        for clade in tree.find_clades():
            key = frozenset(get_tip_set(tree, clade))
            cid = asr_map.get(key, None)
            clade.cafe_id = cid
            clade.family_count = node_family_counts.get(cid, 0) if cid else 0
            clade.total_genes = node_total_genes.get(cid, 0) if cid else 0
            clade.gain = branch_gain.get(cid, 0) if cid else 0
            clade.loss = branch_loss.get(cid, 0) if cid else 0

        for clade in tree.find_clades():
            clade.parent = None
        for clade in tree.find_clades():
            for child in clade.clades:
                child.parent = clade

        node_records, branch_records = [], []
        for clade in tree.find_clades():
            is_leaf = clade.is_terminal()
            node_records.append({
                'node_id': clade.cafe_id if getattr(clade, 'cafe_id', None) else '',
                'node_type': 'leaf' if is_leaf else 'internal',
                'species': clade.name if is_leaf else '',
                'family_count': getattr(clade, 'family_count', 0),
                'total_genes': getattr(clade, 'total_genes', 0),
                'gain': getattr(clade, 'gain', 0),
                'loss': getattr(clade, 'loss', 0),
                'net_gain': getattr(clade, 'gain', 0) - getattr(clade, 'loss', 0),
                'genome_size_Mbp': genome_sizes.get(clade.name, np.nan) if is_leaf else np.nan
            })
            if clade.parent:
                branch_records.append({
                    'parent_node': clade.parent.name if clade.parent.name else f"node_{getattr(clade.parent,'cafe_id','')}",
                    'child_node': clade.name if clade.name else f"node_{getattr(clade,'cafe_id','')}",
                    'gain': getattr(clade, 'gain', 0),
                    'loss': getattr(clade, 'loss', 0),
                    'net': getattr(clade, 'gain', 0) - getattr(clade, 'loss', 0)
                })

        pd.DataFrame(node_records).to_csv(os.path.join(output_dir, 'node_detailed_data.tsv'), sep='\t', index=False)
        pd.DataFrame(branch_records).to_csv(os.path.join(output_dir, 'branch_events_data.tsv'), sep='\t', index=False)
        leaf_df = pd.DataFrame([{'species': l.name, 'orthologues_number': getattr(l, 'family_count', 0)} for l in tree.get_terminals()])
        leaf_df.to_csv(os.path.join(output_dir, 'leaf_orthologues.tsv'), sep='\t', index=False)
        ok("All plotting support data exported in TSV format")

    except Exception as e:
        fail(f"CAFE5 visualization error: {e}")


def get_genome_names_from_prodigal(prodigal_dir):
    """Automatically extract the genome name list from the Prodigal output directory"""
    if not os.path.exists(prodigal_dir):
        return []
    return sorted([f.replace('.faa', '') for f in os.listdir(prodigal_dir) if f.endswith('.faa')])


def prepare_bamm_inputs(tree_file, out_dir, prodigal_dir, env_mgr=None):
    bamm_dir = os.path.join(out_dir, "11_bamm")
    os.makedirs(bamm_dir, exist_ok=True)

    target_tree = os.path.join(bamm_dir, "bamm_tree.nwk")
    if not os.path.exists(target_tree):
        with open(tree_file, 'r') as f:
            content = f.read()
        match = re.search(r'(?i)tree\s+[^=]+\s*=\s*(.+?;)', content, flags=re.DOTALL)
        raw_tree = match.group(1) if match else content
        clean_tree = re.sub(r'\[.*?\]', '', raw_tree)
        clean_tree = re.sub(r'["\']', '', clean_tree)
        clean_tree = re.sub(r'\s+', '', clean_tree).strip().rstrip(';')
        with open(target_tree, 'w') as f:
            f.write(clean_tree + ';\n')
        ok("Tree file cleaned (pure Newick format)")

    trait_file = os.path.join(bamm_dir, "bamm_traits.txt")
    if not os.path.exists(trait_file):
        genome_names = get_genome_names_from_prodigal(prodigal_dir)
        with open(target_tree, 'r') as f:
            tree_str = f.read()
        tree_tips = set(re.findall(r'([^,;():]+)', tree_str))
        with open(trait_file, 'w') as f:
            for sp in genome_names:
                faa_path = os.path.join(prodigal_dir, f"{sp}.faa")
                if os.path.exists(faa_path):
                    with open(faa_path, 'r') as faa:
                        count = sum(1 for line in faa if line.startswith('>'))
                    if sp in tree_tips:
                        f.write(f"{sp}\t{count}\n")
        ok("Trait data generated")

    prior_file = os.path.join(bamm_dir, "bamm_priors.txt")
    if not os.path.exists(prior_file):
        prior_script = os.path.join(bamm_dir, "generate_priors.R")
        with open(prior_script, 'w') as f:
            f.write(f'''library(BAMMtools, warn.conflicts=FALSE)
    tree <- read.tree("{os.path.basename(target_tree)}")
    setBAMMpriors(phy = tree, outfile = "bamm_priors.txt")''')
        prior_result = env_mgr.run_with_conda_run("genome_wf", "Rscript generate_priors.R", cwd=bamm_dir, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        if not os.path.exists(prior_file):
            fail("BAMM prior file generation failed; please check whether the BAMMtools R package is installed")
            return None, None, None
        ok("BAMM prior file generated")

    ctl_file = os.path.join(bamm_dir, "bamm.ctl")
    if not os.path.exists(ctl_file):
        # ★ Read prior parameters generated by R, replacing hardcoded wrong values
        lambda_init_prior = 0.01  # Safe fallback default
        lambda_shift_prior = 0.05
        mu_init_prior = 0.01
        
        if os.path.exists(prior_file):
            try:
                with open(prior_file, 'r') as pf:
                    prior_vals = []
                    for line in pf:
                        line = line.strip()
                        if not line or line.startswith('#'):
                            continue
                        # BAMMtools setBAMMpriors output format: "key = value"
                        if '=' in line:
                            val_str = line.split('=', 1)[1].strip().split()[0]
                            try:
                                prior_vals.append(float(val_str))
                            except ValueError:
                                continue
                        else:
                            # Pure numeric format (compatibility mode)
                            try:
                                prior_vals.append(float(line.split()[0]))
                            except ValueError:
                                continue
                
                if len(prior_vals) >= 3:
                    lambda_init_prior = prior_vals[0]
                    lambda_shift_prior = prior_vals[1]
                    mu_init_prior = prior_vals[2]
                    info(f"✔ BAMM loaded correct prior parameters: lambdaInit={lambda_init_prior}, lambdaShift={lambda_shift_prior}, muInit={mu_init_prior}")
                else:
                    fail("BAMM prior file format is invalid (at least 3 floats required); default priors will be used")
            except Exception as e:
                fail(f"Failed to parse BAMM prior file: {e}; default priors will be used")
        else:
            fail("BAMM prior file not found; default priors will be used (may cause MCMC non-convergence)!")

        ctl_content = f"""modeltype = speciationextinction
treefile = {os.path.basename(target_tree)}
runInfoFilename = run_info.txt
sampleFromPriorOnly = 0
runMCMC = 1
simulatePriorShifts = 1
loadEventData = 0
eventDataInfile = event_data_in.txt
initializeModel = 1
useGlobalSamplingProbability = 1
globalSamplingFraction = 1.0
sampleProbsFilename = sample_probs.txt
overwrite = 1
expectedNumberOfShifts = 1.0
lambdaInitPrior = {lambda_init_prior}
lambdaShiftPrior = {lambda_shift_prior}
muInitPrior = {mu_init_prior}
lambdaIsTimeVariablePrior = 1
numberOfGenerations = 1000000
mcmcOutfile = mcmc_out.txt
mcmcWriteFreq = 500
eventDataOutfile = event_data.txt
eventDataWriteFreq = 1000
printFreq = 1000
acceptanceResetFreq = 1000
updateLambdaInitScale = 2.0
updateLambdaShiftScale = 0.1
updateMuInitScale = 2.0
updateEventLocationScale = 0.05
updateEventRateScale = 4.0
updateRateEventNumber = 0.1
updateRateEventPosition = 1
updateRateEventRate = 1
updateRateLambda0 = 1
updateRateLambdaShift = 1
updateRateMu0 = 1
updateRateLambdaTimeMode = 0
localGlobalMoveRatio = 10.0
lambdaInit0 = {lambda_init_prior}
lambdaShift0 = 0
muInit0 = {mu_init_prior}
initialNumberEvents = 0
numberOfChains = 4
deltaT = 0.01
swapPeriod = 1000
chainSwapFileName = chain_swap.txt
minCladeSizeForShift = 1
segLength = 0.02"""
        with open(ctl_file, 'w') as f:
            f.write(ctl_content)

    return bamm_dir, target_tree, trait_file


def run_bamm(bamm_dir, threads=1, env_mgr=None):
    chain_file = os.path.join(bamm_dir, "mcmc_out.txt")
    event_file = os.path.join(bamm_dir, "event_data.txt")
    if os.path.exists(chain_file) and os.path.exists(event_file):
        skip("BAMM MCMC result files already exist")
        return chain_file, event_file

    exe = "mamba" if shutil.which("mamba") else "conda"
    full_cmd = f"{exe} run -n genome_wf bamm -c bamm.ctl"
    global GLOBAL_LOG_FILE
    if not run_tool_with_spinner(full_cmd, "BAMM MCMC analysis", GLOBAL_LOG_FILE, shell=True, cwd=bamm_dir):
        fail("BAMM computation interrupted")
        return None, None

    if os.path.exists(chain_file):
        try:
            df = pd.read_csv(chain_file, sep=',', comment='#')
            if 'logLik' in df.columns and len(df) > 50:
                burnin = len(df) // 2
                mean_lik = df.iloc[burnin:]['logLik'].mean()
                info(f"MCMC finished — posterior mean log-likelihood (after burn-in): {mean_lik:.2f}")
        except Exception:
            pass

    chain_out = chain_file if os.path.exists(chain_file) else None
    event_out = event_file if os.path.exists(event_file) else None
    return chain_out, event_out


def generate_bamm_r_script(bamm_dir, tree_file, event_file, trait_file, chain_file, out_plot_prefix):
    r_script = os.path.join(bamm_dir, "plot_bamm.R")
    script_content = f'''#!/usr/bin/env Rscript
options(warn = -1)
suppressMessages(suppressPackageStartupMessages({{
 library(BAMMtools, warn.conflicts = FALSE)
 library(ape)
 library(ggplot2)
 library(dplyr)
}}))

setwd("{bamm_dir}")
cat(" -> BAMM plotting and rate extraction...\\n")

tree <- read.tree("{os.path.basename(tree_file)}")
if(!is.binary(tree)) {{
 tree <- multi2di(tree, random = TRUE)
}}

eventdata_file <- "{os.path.basename(event_file)}"
burnin_frac <- 0.25

edata <- getEventData(tree, eventdata = eventdata_file, burnin = burnin_frac, type = "diversification")

tip_lambda <- edata$meanTipLambda
n_tips <- length(tip_lambda)
tip_mu <- tryCatch(edata$meanTipMu, error = function(e) rep(NA_real_, n_tips))

get_desc_tips <- function(node, edge_mat, nt) {{
 if(node <= nt) return(node)
 ch <- edge_mat[edge_mat[,1] == node, 2]
 unlist(lapply(ch, get_desc_tips, edge_mat = edge_mat, nt = nt))
}}

branch_df <- data.frame(parent_node = tree$edge[,1],
                        child_node = tree$edge[,2],
                        branch_length = tree$edge.length,
                        stringsAsFactors = FALSE)

for(i in 1:nrow(branch_df)) {{
 pid <- branch_df$parent_node[i]; cid <- branch_df$child_node[i]
 branch_df$parent_name[i] <- if(pid <= n_tips) tree$tip.label[pid] else paste0("Node_", pid)
 branch_df$child_name[i] <- if(cid <= n_tips) tree$tip.label[cid] else paste0("Node_", cid)
 desc <- get_desc_tips(cid, tree$edge, n_tips)
 branch_df$lambda[i] <- mean(tip_lambda[desc]); branch_df$mu[i] <- mean(tip_mu[desc])
}}

branch_df$net_div <- branch_df$lambda - branch_df$mu
branch_df <- branch_df[order(-branch_df$lambda), ]
write.table(branch_df, "branch_rates_table.tsv", sep = "\\t", row.names = FALSE, quote = FALSE)
cat(" ✔ Branch rate table exported: branch_rates_table.tsv\\n")

node_depths <- ape::node.depth.edgelength(tree)
node_rows <- list()
for(i in 1:n_tips) {{
 node_rows[[i]] <- data.frame(node_id = i, node_name = tree$tip.label[i],
   type = "Tip", lambda = tip_lambda[i], mu = tip_mu[i],
   net_div = tip_lambda[i] - tip_mu[i],
   age_from_root = round(node_depths[i], 6), stringsAsFactors = FALSE)
}}
n_internal <- tree$Nnode
for(j in 1:n_internal) {{
 nid <- n_tips + j
 desc <- get_desc_tips(nid, tree$edge, n_tips)
 lam <- mean(tip_lambda[desc]); mu_v <- mean(tip_mu[desc])
 node_rows[[nid]] <- data.frame(node_id = nid, node_name = paste0("Node_", nid),
   type = "Internal", lambda = lam, mu = mu_v, net_div = lam - mu_v,
   age_from_root = round(node_depths[nid], 6), stringsAsFactors = FALSE)
}}
node_df <- do.call(rbind, node_rows)
node_df <- node_df[order(-node_df$lambda), ]
write.table(node_df, "node_rates_summary.tsv", sep = "\\t", row.names = FALSE, quote = FALSE)
cat(" ✔ Node rate summary exported: node_rates_summary.tsv\\n")

cat(" -> Generating iTOL annotation files...\\n")
labeled_tree <- tree
internal_ids <- sort(unique(tree$edge[,2][tree$edge[,2] > n_tips]))
labeled_tree$node.label <- paste0("Node_", internal_ids)
write.tree(labeled_tree, "bamm_tree_with_labels.nwk")

itol_lines <- c("DATASET_COLORSTRIP", "SEPARATOR TAB",
 "DATASET_LABEL,Speciation rate (lambda)", "COLOR,#ff0000", "DATA")
for(i in 1:nrow(node_df)) {{
 node_label <- ifelse(node_df$type[i] == "Tip", node_df$node_name[i],
  paste0("Node_", node_df$node_id[i]))
 itol_lines <- c(itol_lines, paste0(node_label, "\\t", node_df$lambda[i]))
}}
writeLines(itol_lines, "itol_lambda_strip.txt")
cat(" ✔ iTOL annotation file exported: itol_lambda_strip.txt\\n")

trait_vec <- NULL
if(file.exists("{os.path.basename(trait_file)}")) {{
 trait <- read.table("{os.path.basename(trait_file)}", header = FALSE, stringsAsFactors = FALSE)
 if(ncol(trait) >= 2) {{
  colnames(trait)[1:2] <- c("species", "count"); trait_vec <- setNames(trait$count, trait$species)
 }}
}}

# ====================================================================
# Fig 1: basic rate tree (colors + genome names only, no numeric labels)
# ====================================================================
pdf("{out_plot_prefix}_1_rate_tree.pdf", width = 12, height = 10)
plot.bammdata(edata, lwd = 3, legend = TRUE, labels = TRUE, cex = 0.6)
title(main = "BAMM Speciation Rate Tree",
      sub = "Color = speciation rate (cool = slow, warm = fast)",
      cex.main = 1.3, cex.sub = 0.9, col.sub = "gray30")
dev.off(); cat(" ✔ Fig 1 rate tree done\\n")

# ====================================================================
# Fig 2: rate-through-time curve
# ====================================================================
pdf("{out_plot_prefix}_2_rate_through_time.pdf", width = 10, height = 6)
plotRateThroughTime(edata, intervalCol = "steelblue", avgCol = "darkred")
dev.off(); cat(" ✔ Fig 2 rate-through-time curve done\\n")

# ====================================================================
# Fig 3: credible set of rate shifts (native BAMM plot)
# ====================================================================
pdf("{out_plot_prefix}_3_credible_shifts.pdf", width = 10, height = 8)
css <- credibleShiftSet(edata, expectedNumberOfShifts = 1, threshold = 5)
if(length(css$eventNode) > 0) {{
 plot(css, show.node.labels = TRUE, cex = 0.7)
}} else {{
 plot.bammdata(edata, lwd = 2, labels = TRUE, cex = 0.6)
 mtext("Posterior probability < 5 for all possible shifts", side = 1, line = 3.5, cex = 1.1, col = "red")
}}
dev.off(); cat(" ✔ Fig 3 credible rate shifts done\\n")

# ====================================================================
# Fig 4: trait-rate correlation
# ====================================================================
pdf("{out_plot_prefix}_4_trait_vs_rate.pdf", width = 8, height = 6)
tip_rates <- edata$meanTipLambda
valid_names <- intersect(names(tip_rates), names(trait_vec))
if(length(valid_names) >= 3) {{
 x <- trait_vec[valid_names]; y <- tip_rates[valid_names]; fit <- lm(y ~ x)
 plot(x, y, pch = 19, col = rgb(0.2, 0.5, 0.2, 0.7), cex = 1.3,
  xlab = "Gene family count", ylab = "Mean tip lambda")
 abline(fit, col = "red", lwd = 2, lty = 2)
 r2 <- summary(fit)$r.squared; pval <- anova(fit)$"Pr(>F)"[1]
 legend("topright", legend = sprintf("R2 = %.3f\\np = %.3g", r2, pval), bty = "n")
}} else {{
 plot.new(); text(0.5, 0.5, paste0("Matched: ", length(valid_names), " tips (need >=3)"),
  cex=1.2, col="red")
}}
dev.off(); cat(" ✔ Fig 4 trait-rate correlation done\\n")

# ====================================================================
# Fig 5: MCMC diagnostics
# ====================================================================
pdf("{out_plot_prefix}_5_diagnostics.pdf", width = 12, height = 10)
mcmcout <- read.csv("{os.path.basename(chain_file)}", comment.char = "#", stringsAsFactors = FALSE)
par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
burnin_idx <- floor(nrow(mcmcout) * burnin_frac)
plot(mcmcout$generation, mcmcout$logLik, type = "l", col = "steelblue", lwd = 0.8,
 xlab = "Generation", ylab = "LogLik")
abline(v = mcmcout$generation[burnin_idx], col = "red", lty = 2)
if("N_shifts" %in% names(mcmcout)) {{
 plot(mcmcout$generation, mcmcout$N_shifts, type = "l", col = "darkorange", lwd = 0.8,
  xlab = "Generation", ylab = "N_shifts")
}} else {{
 plot.new(); text(0.5, 0.5, "No N_shifts col");
}}
post_lik <- mcmcout$logLik[(burnin_idx + 1):nrow(mcmcout)]
acf(post_lik, lag.max = min(100, length(post_lik)/2), main = "ACF Post-burnin")
hist(post_lik, breaks = 40, col = "lightblue", border = "white", xlab = "LogLik")
dev.off(); cat(" ✔ Fig 5 MCMC diagnostics done\\n")

# ====================================================================
# Fig 6: all internal node rate annotation plot (kept from the original version)
# ====================================================================
cat(" -> Generating Fig 6: all internal node rate annotation plot...\\n")

pdf("bamm_ggtree_annotated.pdf", width = 16, height = 10)

# labels=TRUE: genome names shown on the right; tip rates represented by colors
plot.bammdata(edata, lwd = 3, legend = TRUE, labels = TRUE, cex = 0.6)

# Annotate internal nodes with plain numeric rates (no prefix, no Unicode)
internal_df <- node_df[node_df$type == "Internal", ]
if(nrow(internal_df) > 0) {{
 ape::nodelabels(
  text = sprintf("%.3f", internal_df$lambda),
  node = internal_df$node_id,
  frame = "none",
  cex = 0.6,
  col = "gray20",
  adj = c(1.1, 1.3)
 )
}}

title(main = "BAMM Speciation Rate Tree (All Node Rates)",
      sub = "Color = speciation rate (cool = slow, warm = fast); Numbers = lambda at internal nodes",
      cex.main = 1.3, cex.sub = 0.8, col.sub = "gray30")

dev.off()
cat(" ✔ Fig 6 all-node annotation plot exported: bamm_ggtree_annotated.pdf\\n")

# ====================================================================
# Fig 7: significant rate-shift node annotation plot (only key nodes marked)
# ====================================================================
cat(" -> Generating Fig 7: significant rate-shift node annotation plot...\\n")

pdf("{out_plot_prefix}_7_shift_nodes_annotated.pdf", width = 14, height = 10)

# Base plot: rate tree
plot.bammdata(edata, lwd = 3, legend = TRUE, labels = TRUE, cex = 0.6)

# ---- Compute posterior probability of rate shifts for each node ----
shift_samples <- edata$eventData
n_samples <- length(shift_samples)
shift_counts <- table(unlist(lapply(shift_samples, function(x) x$node)))
shift_probs <- shift_counts / n_samples

# ---- Identify significant shift nodes (posterior probability >= 5%) ----
threshold_prob <- 0.05
sig_shift_nodes <- as.integer(names(shift_probs[shift_probs >= threshold_prob]))
# Keep only internal nodes (node > n_tips)
sig_shift_nodes <- sig_shift_nodes[sig_shift_nodes > n_tips]

cat(" -> Detected ", length(sig_shift_nodes), " significant rate-shift nodes (posterior probability >= ",
    threshold_prob * 100, "%)\\n")

if(length(sig_shift_nodes) > 0) {{
 # Draw large red circles on significant shift nodes
 ape::nodelabels(
  node = sig_shift_nodes,
  pch = 21,
  bg = "red",
  cex = 1.8,
  col = "darkred"
 )

 # Annotate posterior probability and rate value next to the circles
 for(nd in sig_shift_nodes) {{
  prob_val <- shift_probs[as.character(nd)]
  lambda_val <- node_df$lambda[node_df$node_id == nd]
  if(length(lambda_val) > 0) {{
   label_text <- sprintf("PP=%.2f, L=%.3f", prob_val, lambda_val)
   ape::nodelabels(
    text = label_text,
    node = nd,
    frame = "none",
    cex = 0.65,
    col = "darkred",
    adj = c(-0.1, 1.8)
   )
  }}
 }}

 # Export the significant shift node table
 shift_table <- data.frame(
  node_id = sig_shift_nodes,
  node_name = paste0("Node_", sig_shift_nodes),
  posterior_prob = as.numeric(shift_probs[as.character(sig_shift_nodes)]),
  lambda = sapply(sig_shift_nodes, function(nd) {{
   v <- node_df$lambda[node_df$node_id == nd]
   if(length(v) > 0) v[1] else NA
  }})
 )
 shift_table <- shift_table[order(-shift_table$posterior_prob), ]
 write.table(shift_table, "significant_shift_nodes.tsv", sep = "\\t",
  row.names = FALSE, quote = FALSE)
 cat(" ✔ Significant shift node table exported: significant_shift_nodes.tsv\\n")

 subtitle_text <- paste0("Red circles = significant rate shift nodes (posterior prob >= ",
  threshold_prob * 100, "%); PP = posterior probability, L = lambda")
}} else {{
 subtitle_text <- "No significant rate shift nodes detected (all posterior prob < 5%)"
 cat(" ⚠ No significant rate-shift nodes detected\\n")
}}

title(main = "BAMM Speciation Rate Tree with Significant Shift Nodes",
      sub = subtitle_text,
      cex.main = 1.3, cex.sub = 0.75, col.sub = "gray30")

dev.off()
cat(" ✔ Fig 7 significant rate-shift node annotation plot exported\\n")
'''
    with open(r_script, 'w') as f:
        f.write(script_content)
    return r_script


# ====================== RGI Resistance Gene Annotation ======================
def run_rgi_pipeline(input_dir, output_dir, threads, db_dir=None, force=False, env_mgr=None):
    """Run RGI-CARD resistance gene annotation directly"""
    rgi_output_dir = os.path.join(output_dir, "05_rgi")
    if force and os.path.exists(rgi_output_dir):
        shutil.rmtree(rgi_output_dir)
    os.makedirs(rgi_output_dir, exist_ok=True)

    # ★ Fix: skip when db_dir is empty
    if not db_dir or not os.path.isdir(db_dir):
        skip(f"RGI database directory invalid or not specified ({db_dir}), skipping the RGI step")
        return

    seq_files = sorted(set(sum([glob.glob(os.path.join(input_dir, f"*{ext}")) for ext in (".fna", ".fasta", ".fa", ".faa")], [])))
    if not seq_files:
        skip("RGI found no sequence files")
        return

    # ★ Core: create a dedicated working directory inside the output directory and put the localDB symlink there
    # without polluting the user's working directory (os.getcwd())
    rgi_working_dir = os.path.join(rgi_output_dir, "rgi_working")
    os.makedirs(rgi_working_dir, exist_ok=True)
    local_db_link = os.path.join(rgi_working_dir, "localDB")
    if not os.path.exists(local_db_link):
        try:
            os.symlink(db_dir, local_db_link)
            info(f"RGI symlink created: {local_db_link} -> {db_dir}")
        except OSError:
            info("RGI symlink creation failed, copying the database directory instead...")
            shutil.copytree(db_dir, local_db_link)
            info(f"RGI database copied to: {local_db_link}")

    n_seq = len(seq_files)
    all_exist = not force and n_seq > 0 and all(
        os.path.exists(os.path.join(rgi_output_dir, os.path.splitext(os.path.basename(f))[0], os.path.splitext(os.path.basename(f))[0] + ".txt"))
        for f in seq_files
    )
    if all_exist:
        skip(f"[Step 05] RGI-CARD resistance gene annotation — already done, skipping ({n_seq} sequences)")
        # Clean up the working directory (the localDB symlink is inside)
        if os.path.exists(rgi_working_dir):
            shutil.rmtree(rgi_working_dir, ignore_errors=True)
        if 'log_f_rgi' in locals() and log_f_rgi:
            log_f_rgi.close()
        return

    step_banner(5, f"RGI-CARD resistance gene annotation ({n_seq} sequences in total)")
    for idx, seq_file in enumerate(seq_files, 1):
        base_name = os.path.splitext(os.path.basename(seq_file))[0]
        out_dir = os.path.join(rgi_output_dir, base_name)
        out_prefix = os.path.join(out_dir, base_name)
        check_file = out_prefix + ".txt"
        percent = idx / n_seq
        bar = '█' * int(40 * percent) + '─' * (40 - int(40 * percent))
        status_msg = f"\r → [{bar}] {idx}/{n_seq} ({base_name})"
        if not force and os.path.exists(check_file):
            print(status_msg + " [Skipped]", end='', flush=True)
            continue
        os.makedirs(out_dir, exist_ok=True)
        seq_type = "contig" if os.path.splitext(seq_file)[1].lower() in (".fna", ".fasta", ".fa") else "protein"

        # ★ Switched to conda run invocation
        args = ["main", "--input_sequence", seq_file, "--output_file", out_prefix,
                "--clean", "--include_loose", "-t", seq_type, "-n", str(threads), "--local"]
        print(status_msg + " [Annotating]", end='', flush=True)
        try:
            result = env_mgr.run_tool("genome_rgi", "rgi", args, log_file=GLOBAL_LOG_FILE, cwd=rgi_working_dir, spinner_name=f"RGI {base_name}")
            if result.returncode == 0 and os.path.exists(check_file):
                print(status_msg + " [Done]", end='', flush=True)
            else:
                print(status_msg + " [Failed]", end='', flush=True)
                print()
                fail(f"RGI failed: {base_name}")
                if result.stderr:
                    stderr_text = result.stderr.decode("utf-8", errors="ignore") if isinstance(result.stderr, bytes) else result.stderr
                    info(f"{stderr_text.strip().split(chr(10))[-1]}")
        except FileNotFoundError:
            print(status_msg + " [Failed]", end='', flush=True)
            print()
            fail("RGI program not found (environment: genome_rgi)")
            break
    print()
    ok(f"RGI-CARD resistance gene annotation all finished ({n_seq} sequences)")
    # Clean up the working directory (the localDB symlink is inside)
    if os.path.exists(rgi_working_dir):
        shutil.rmtree(rgi_working_dir, ignore_errors=True)
    ok("RGI temporary working directory cleaned")
    if 'log_f_rgi' in locals() and log_f_rgi:
        log_f_rgi.close()


# ==============================================================================
# ===================== CARD Annotation Results Visualization Module ================================
# ==============================================================================
def run_card_visualization(rgi_dir, output_dir, env_mgr=None, force=False, filter_cutoff=True, keep_cutoff=("Perfect", "Strict"), project_output_dir=None, rename_map=None, sorted_genomes=None):
    """
    Read RGI output for all genomes and generate three visualizations (pure matplotlib + scipy):
      1. Clustered heatmap — each cell has a white border; row/column trees align with the heatmap
      2. Resistance mechanism stacked bar chart
      3. Gene-drug class alluvial plot (using R + ggalluvial)
    """
    import glob
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec
    from scipy.cluster.hierarchy import linkage, dendrogram
    from scipy.spatial.distance import pdist

    out_viz = os.path.join(output_dir, "05a_card_visualization")
    if not force and os.path.exists(os.path.join(out_viz, "Heatmap.pdf")):
        skip("CARD visualization — results already exist, skipping")
        return
    os.makedirs(out_viz, exist_ok=True)

    # ── Collect all RGI output files ──
    txt_files = []
    for root, dirs, files in os.walk(rgi_dir):
        for f in files:
            if f.endswith(".txt") and "temp" not in root.lower() and "temp" not in f.lower():
                txt_files.append(os.path.join(root, f))
    if not txt_files:
        skip("No RGI output files found, skipping visualization")
        return
    info(f"Found {len(txt_files)} RGI result files, starting to parse...")

    sample_aro = defaultdict(lambda: defaultdict(int))
    sample_mechanism = {}
    aro_drugs = {}

    for txt in txt_files:
        sample = os.path.basename(os.path.dirname(txt))
        if not sample or sample == "05_rgi":
            sample = os.path.splitext(os.path.basename(txt))[0]
        try:
            df = pd.read_csv(txt, sep="\t", dtype=str, na_values=["", "n/a"])
        except Exception as e:
            fail(f"Failed to read {txt}: {e}")
            continue
        if filter_cutoff and "Cut_Off" in df.columns:
            df = df[df["Cut_Off"].isin(keep_cutoff)]
        if df.empty:
            continue
        if "Best_Hit_ARO" not in df.columns:
            continue
        for aro in df["Best_Hit_ARO"].dropna():
            sample_aro[sample][aro] += 1
        if "Resistance Mechanism" in df.columns:
            mech_counts = defaultdict(int)
            for mech in df["Resistance Mechanism"].dropna():
                for m in str(mech).split(";"):
                    m = m.strip()
                    if m: mech_counts[m] += 1
            sample_mechanism[sample] = mech_counts
        if "Drug Class" in df.columns and "Best_Hit_ARO" in df.columns:
            for _, row in df.iterrows():
                aro, drugs = row["Best_Hit_ARO"], row["Drug Class"]
                if pd.notna(aro) and pd.notna(drugs):
                    if aro not in aro_drugs: aro_drugs[aro] = set()
                    for d in str(drugs).split(";"):
                        d = d.strip()
                        if d: aro_drugs[aro].add(d)

    if not sample_aro:
        skip("No valid high-confidence resistance gene data, skipping visualization")
        return

    # ── Build the gene count matrix ──
    all_aro = sorted(set().union(*[set(d.keys()) for d in sample_aro.values()]))

    # ====== Apply tree-order renaming and sorting ======
    if rename_map:
        sample_aro = {rename_map.get(k, k): v for k, v in sample_aro.items()}
        sample_mechanism = {rename_map.get(k, k): v for k, v in sample_mechanism.items()}

    if sorted_genomes:
        samples = [g for g in sorted_genomes if g in sample_aro.keys()]
    else:
        samples = sorted(sample_aro.keys())

    # Renamed the variable to count_df for clearer semantics
    count_df = pd.DataFrame(0, index=samples, columns=all_aro)
    for s, aro_dict in sample_aro.items():
        for aro, count in aro_dict.items():
            if aro in count_df.columns:
                count_df.loc[s, aro] = count

    # ====================================================================
    # ========== 1. Clustered heatmap (using a real phylogenetic tree or data clustering) ==========
    # ====================================================================
    info("Plotting heatmap...")
    try:
        if count_df.shape[1] < 2:
            skip("Fewer than 2 resistance gene types; cannot draw the heatmap")
        else:
            df_sorted = count_df.iloc[::-1]
            n_rows, n_cols = df_sorted.shape

            # Create the figure
            fig_w = max(12, n_cols * 0.28 + 3)
            fig_h = max(6, n_rows * 0.4 + 2)
            fig, ax_heat = plt.subplots(figsize=(fig_w, fig_h))

            # Heatmap: switch cmap to YlOrRd
            im = ax_heat.imshow(df_sorted.values, cmap='YlOrRd', aspect='auto', interpolation='nearest')
                
            ax_heat.set_xticks(range(n_cols))
            ax_heat.set_xticklabels(df_sorted.columns, rotation=90, fontsize=max(4, min(7, 150 / n_cols)))
            ax_heat.set_yticks(range(n_rows))
            ax_heat.set_yticklabels(df_sorted.index, fontsize=8)
            ax_heat.spines['top'].set_visible(False)
            ax_heat.spines['right'].set_visible(False)
                
            # White cell borders
            ax_heat.set_xticks(np.arange(-0.5, n_cols, 1), minor=True)
            ax_heat.set_yticks(np.arange(-0.5, n_rows, 1), minor=True)
            ax_heat.grid(which='minor', color='white', linestyle='-', linewidth=0.5)
            ax_heat.tick_params(which='minor', size=0)
                
            # ★ New: add numeric annotations
            for r in range(n_rows):
                for c in range(n_cols):
                    val = df_sorted.iloc[r, c]
                    if val > 0:
                        ax_heat.text(c, r, str(int(val)), ha='center', va='center',
                                     fontsize=max(3, min(5, 120 / n_cols)),
                                     color='white' if val > df_sorted.values.max() * 0.6 else 'black',
                                     fontweight='bold')
                
            fig.colorbar(im, ax=ax_heat, fraction=0.02, pad=0.04)
            # ★ Change the title to Copy Number
            fig.suptitle("ARG Copy Number Heatmap", y=0.98, fontsize=12, fontweight='bold')
            heatmap_pdf = os.path.join(out_viz, "Heatmap.pdf")
            plt.savefig(heatmap_pdf, dpi=300)
            plt.close()
            ok(f"Heatmap saved: {heatmap_pdf}")
    except Exception as e:
        fail(f"Heatmap plotting failed: {e}")

    # ====================================================================
    # ========== 2. Resistance mechanism stacked bar chart ==========
    # ====================================================================
    if sample_mechanism:
        info("Plotting resistance mechanism bar chart...")
        try:
            all_mech = sorted(set().union(*[set(m.keys()) for m in sample_mechanism.values()]))
            mech_df = pd.DataFrame(0, index=samples, columns=all_mech)
            for s, mdict in sample_mechanism.items():
                for mech, cnt in mdict.items():
                    if mech in mech_df.columns:
                        mech_df.loc[s, mech] = cnt
            mech_df = mech_df.loc[:, (mech_df != 0).any(axis=0)]
            if not mech_df.empty:
                fig, ax = plt.subplots(figsize=(max(8, len(samples)*0.5), 6))
                mech_df.plot(kind="bar", stacked=True, ax=ax, colormap="tab20",
                            edgecolor="white", linewidth=0.5)
                ax.set_xlabel("Genome", fontsize=10)
                ax.set_ylabel("Number of ARGs", fontsize=10)
                ax.set_title("Resistance Mechanism Composition", fontsize=12)
                ax.legend(title="Mechanism", bbox_to_anchor=(1.02, 1), loc="upper left",
                         fontsize=7)
                ax.spines['top'].set_visible(False)
                ax.spines['right'].set_visible(False)
                plt.xticks(rotation=45, ha='right')
                plt.tight_layout()
                barplot_pdf = os.path.join(out_viz, "Mechanism_Barplot.pdf")
                plt.savefig(barplot_pdf, dpi=300, bbox_inches="tight")
                plt.close()
                ok(f"Bar chart saved: {barplot_pdf}")
            else:
                skip("All resistance mechanism data are zero, skipping bar chart")
        except Exception as e:
            fail(f"Bar chart plotting failed: {e}")
    else:
        skip("No resistance mechanism data found, skipping bar chart")

    # ====================================================================
    # ========== 3. Alluvial plot (R + ggalluvial) ==========
    # ====================================================================
    info("Preparing alluvial plot data...")
    if aro_drugs:
        records = [{"ARG": aro, "Drug_Class": d}
                   for aro, drugs in aro_drugs.items() for d in drugs]
        link_df = pd.DataFrame(records)
        if not link_df.empty:
            top_args = count_df.sum(axis=0).sort_values(ascending=False).head(30).index.tolist()
            link_df = link_df[link_df["ARG"].isin(top_args)]
            link_csv = os.path.join(out_viz, "arg_drug_links.csv")
            link_df.to_csv(link_csv, index=False)

            alluvial_pdf = os.path.join(out_viz, "Alluvial.pdf")
            r_script = os.path.join(out_viz, "plot_alluvial.R")
            r_content = f'''#!/usr/bin/env Rscript
options(warn=-1)
suppressMessages(suppressPackageStartupMessages({{library(ggplot2); library(ggalluvial)}}))
cat(" -> Reading association data...\\n")
dat <- read.csv("{link_csv}", stringsAsFactors=FALSE)
if(nrow(dat) == 0) quit()
dat_sum <- as.data.frame(table(dat$ARG, dat$Drug_Class))
colnames(dat_sum) <- c("ARG", "Drug_Class", "Freq")
dat_sum <- dat_sum[dat_sum$Freq > 0, ]
cat(" -> Plotting alluvial diagram...\\n")
p <- ggplot(dat_sum, aes(axis1 = ARG, axis2 = Drug_Class, y = Freq)) +
  geom_alluvium(aes(fill = ARG), width = 1/12, alpha = 0.8) +
  geom_stratum(width = 1/12, fill = "grey85", color = "black") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 2.5) +
  scale_x_discrete(limits = c("ARG", "Drug Class"), expand = c(0.05, 0.05)) +
  theme_void() + theme(legend.position = "none") +
  labs(title = "Resistance Gene (Left) <-> Drug Class (Right) Associations")
ggsave("{alluvial_pdf}", plot = p,
       width = max(12, nrow(dat_sum)*0.2),
       height = max(8, length(unique(dat$ARG))*0.3),
       limitsize = FALSE)
cat(" ✔ Alluvial plot saved\\n")
'''
            with open(r_script, "w") as f:
                f.write(r_content)

            if env_mgr:
                result = env_mgr.run_with_conda_run("genome_wf",
                                                  f"Rscript {os.path.basename(r_script)}",
                                                  cwd=out_viz,
                                                  capture_output=True, text=True)
                if result.returncode == 0 and os.path.exists(alluvial_pdf):
                    ok(f"Alluvial plot saved: {alluvial_pdf}")
                else:
                    fail("Alluvial plot failed; please check whether the R package ggalluvial is installed")
                    if result.stderr:
                        info(f"R error: {result.stderr.strip()}")
            else:
                skip("env_mgr not provided, skipping alluvial plot generation")
        else:
            skip("No gene-drug association data, skipping alluvial plot")
    else:
        skip("No drug class information, skipping alluvial plot")

    # ── Summary tables ──
    summary_csv = os.path.join(out_viz, "ARG_summary.csv")
    count_df.to_csv(summary_csv)
    ok(f"Resistance gene count matrix saved: {summary_csv}")
    done("CARD visualization module finished")


# ==============================================================================
# ===================== antiSMASH Secondary Metabolite Gene Cluster Annotation ========================
# ==============================================================================
def run_antismash_pipeline(input_dir, output_dir, threads, env_name="genome_antismash",
                           env_mgr=None, force=False, taxon="bacteria",
                           genefinding_tool="prodigal", extra_args="",
                           rename_map=None, sorted_genomes=None):
    """
    Run antiSMASH in batch with per-genome checkpoint resume, and summarize bgc_summary.csv at the end.
    Input is genome FASTA (independent of Prodigal/EggNOG); output directory: 04d_antismash/
    """
    import csv as _csv
    from collections import Counter

    as_dir = os.path.join(output_dir, "04d_antismash")
    if force and os.path.exists(as_dir):
        shutil.rmtree(as_dir)
    os.makedirs(as_dir, exist_ok=True)

    genome_files = []
    for ext in (".fna", ".fasta", ".fa", ".FNA", ".FASTA", ".FA"):
        genome_files.extend(glob.glob(os.path.join(input_dir, f"*{ext}")))
    genome_files = sorted(set(genome_files))
    if not genome_files:
        skip(f"antiSMASH found no genome files in {input_dir}")
        return

    # Completeness table (produced by Step 1), used for the normalized column
    quality_csv = os.path.join(output_dir, "01_genome_quality",
                               "genome_quality_statistics.csv")
    comp_map = {}
    if os.path.exists(quality_csv):
        try:
            df_q = pd.read_csv(quality_csv)
            name_col = next((c for c in df_q.columns
                             if c.lower() in ("genome_name", "genome", "name")),
                            df_q.columns[0])
            comp_col = next((c for c in df_q.columns
                             if "complet" in c.lower()), None)
            if comp_col:
                comp_map = dict(zip(df_q[name_col].astype(str).str.replace(
                    r"\.(fna|fasta|fa)$", "", regex=True),
                    pd.to_numeric(df_q[comp_col], errors="coerce")))
        except Exception as e:
            info(f"Failed to read the completeness table (normalized column will be skipped): {e}")

    step_banner(44, f"antiSMASH secondary metabolite gene cluster annotation ({len(genome_files)} genomes in total)")

    # ── JSON parsing: compatible with records as dict/list and both area/feature structures ──
    def _parse_json(jpath):
        try:
            with open(jpath, encoding="utf-8") as fh:
                data = json.load(fh)
        except Exception:
            return None
        records = data.get("records", [])
        recs = records.values() if isinstance(records, dict) else records
        n_contigs, size_bp, regions = 0, 0, []
        for rec in recs:
            n_contigs += 1
            size_bp += int(rec.get("length") or 0) or len(rec.get("seq") or "")
            n_before = len(regions)
            if "areas" in rec:                                   # Structure 1: areas
                for area in rec["areas"]:
                    regions.extend(area.get("regions", []) or area.get("region", []))
            if len(regions) == n_before and isinstance(rec.get("regions"), list):
                for r in rec["regions"]:                         # Structure 2: record-level regions
                    if isinstance(r, dict) and (r.get("products") or r.get("product")):
                        regions.append({"contig_edge": bool(r.get("contig_edge")),
                                        "products": r.get("products") or [r.get("product")]})
            if len(regions) == n_before:                         # Structure 3: features scan
                for feat in rec.get("features", []):
                    if feat.get("type") == "region":
                        q = feat.get("qualifiers", {})
                        regions.append({
                            "contig_edge": str(q.get("contig_edge", ["false"])[0]).lower() == "true",
                            "products": q.get("product", ["unknown"]),
                        })
        total = len(regions)
        edge = sum(1 for r in regions if r.get("contig_edge"))
        types_all, types_filt = Counter(), Counter()
        for r in regions:
            for p in (r.get("products") or [r.get("product", "unknown")]):
                types_all[p] += 1
                if not r.get("contig_edge"):
                    types_filt[p] += 1
        fmt = lambda c: ";".join(f"{k}:{v}" for k, v in sorted(c.items())) or "none"
        mb = size_bp / 1e6 if size_bp else 0
        return {"contigs": n_contigs, "genome_size_Mb": round(mb, 2),
                "total_BGC": total, "contig_edge_BGC": edge,
                "filtered_BGC": total - edge,
                "BGC_per_Mb": round(total / mb, 3) if mb else "",
                "filtered_BGC_per_Mb": round((total - edge) / mb, 3) if mb else "",
                "BGC_types": fmt(types_all),
                "filtered_BGC_types": fmt(types_filt)}

    results, failed = {}, []
    for idx, gf in enumerate(genome_files, 1):
        base = os.path.splitext(os.path.basename(gf))[0]
        outdir = os.path.join(as_dir, base)
        done_json = os.path.join(outdir, f"{base}.json")

        if not force and os.path.exists(done_json):
            stats = _parse_json(done_json)
            if stats:
                results[base] = stats
                skip(f"[{idx}/{len(genome_files)}] {base} (results already exist)")
                continue
            info(f"[{idx}/{len(genome_files)}] {base}: json unparseable, will rerun")

        cmd_args = ["--taxon", taxon, "--genefinding-tool", genefinding_tool,
                    "--cpus", str(threads), "--output-dir", outdir, gf]
        if extra_args:
            cmd_args += shlex.split(extra_args)
        try:
            result = env_mgr.run_tool(env_name, "antismash", cmd_args,
                                      log_file=GLOBAL_LOG_FILE,
                                      spinner_name=f"antiSMASH {base}")
            ok_flag = result.returncode == 0 and os.path.exists(done_json)
        except FileNotFoundError:
            ok_flag = False
            fail(f"antismash program not found (environment: {env_name})")
            break
        if ok_flag:
            stats = _parse_json(done_json)
            if stats:
                results[base] = stats
                ok(f"[{idx}/{len(genome_files)}] {base} ({stats['total_BGC']} BGC)")
            else:
                failed.append(base)
        else:
            failed.append(base)
            fail(f"antiSMASH failed: {base}")

    if not results:
        fail("antiSMASH produced no successful results at all")
        return

    # ── Summary table (apply tree-order renaming, consistent with other modules) ──
    if rename_map:
        results = {rename_map.get(k, k): v for k, v in results.items()}
        comp_map = {rename_map.get(k, k): v for k, v in comp_map.items()}
    if sorted_genomes:
        order = [g for g in sorted_genomes if g in results]
    else:
        order = sorted(results)

    csv_path = os.path.join(as_dir, "bgc_summary.csv")
    fields = ["genome", "contigs", "genome_size_Mb", "total_BGC", "contig_edge_BGC",
              "filtered_BGC", "BGC_per_Mb", "filtered_BGC_per_Mb",
              "BGC_types", "filtered_BGC_types", "completeness", "filtered_BGC_norm_comp"]
    with open(csv_path, "w", newline="", encoding="utf-8-sig") as fh:
        w = _csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for g in order:
            row = {"genome": g, **results[g]}
            comp = comp_map.get(g)
            if comp and not pd.isna(comp) and comp > 0:
                row["completeness"] = comp
                row["filtered_BGC_norm_comp"] = round(
                    results[g]["filtered_BGC"] / (comp / 100.0), 2)
            else:
                row["completeness"] = row["filtered_BGC_norm_comp"] = ""
            w.writerow({k: row.get(k, "") for k in fields})
    ok(f"antiSMASH summary table saved: {csv_path}")
    if failed:
        info(f"Failed genomes ({len(failed)}): {', '.join(failed)} — rerunning the same command retries automatically")
    done("antiSMASH module finished")


# ==============================================================================
# ================================= Main Program Entry =================================
# ==============================================================================
# ==============================================================================
# ============ Step Helper Functions Shared by the Main Pipeline / Quick Mode =============================
# ==============================================================================
# The functions below wrap "prerequisite completion + step body" into single implementations,
# shared by the main() full pipeline and the --only quick mode to avoid divergence between dispatch code paths.

def locate_orthofinder_single_copy(ortho_dir):
    """Locate the single-copy gene directory in the latest OrthoFinder result directory; return None if not found."""
    results_dirs = glob.glob(os.path.join(ortho_dir, "Results_*"))
    if not results_dirs:
        return None
    latest = sorted(results_dirs)[-1]
    sc_dir = os.path.join(latest, "Single_Copy_Orthologue_Sequences")
    return sc_dir if os.path.isdir(sc_dir) else None


def ensure_prodigal_results(input_dir, output_dir, threads, env_mgr):
    """Ensure Prodigal protein prediction results exist; automatically rerun Step 02 when missing."""
    prodigal_dir = os.path.join(output_dir, "02_prodigal")
    if os.path.isdir(prodigal_dir) and glob.glob(os.path.join(prodigal_dir, "*.faa")):
        ok("✔ Existing Prodigal results detected, skipping")
    else:
        info("⚠️ Missing prerequisite, automatically running Step 2: Prodigal...")
        run_prodigal(input_dir, output_dir, threads, env_mgr)
    return prodigal_dir


def ensure_eggnog_results(input_dir, output_dir, threads, eggnog_db_dir, env_name, env_mgr):
    """Ensure EggNOG annotation results exist (with Prodigal prerequisite); automatically rerun Step 04 when missing."""
    prodigal_dir = ensure_prodigal_results(input_dir, output_dir, threads, env_mgr)
    eggnog_dir = os.path.join(output_dir, "04_eggnog")
    if os.path.isdir(eggnog_dir) and glob.glob(os.path.join(eggnog_dir, "*.emapper.annotations")):
        ok("✔ Existing EggNOG results detected, skipping")
    else:
        info("⚠️ Missing prerequisite, automatically running Step 4: EggNOG...")
        run_eggnog_annotation(prodigal_dir, eggnog_dir, threads, eggnog_db_dir, env_name, env_mgr)
        if os.path.isdir(eggnog_dir) and glob.glob(os.path.join(eggnog_dir, "*.emapper.annotations")):
            with open(os.path.join(eggnog_dir, "eggnog_done.flag"), 'w') as f:
                f.write("Done")
    return prodigal_dir, eggnog_dir


def ensure_rgi_results(input_dir, output_dir, threads, db_dir, env_mgr, force=False):
    """Ensure RGI resistance gene annotation results exist; automatically rerun Step 05 when missing."""
    rgi_dir = os.path.join(output_dir, "05_rgi")
    if os.path.isdir(rgi_dir) and not force:
        ok("✔ Existing RGI results detected, skipping")
    else:
        info("⚠️ Missing prerequisite, automatically running Step 5: RGI...")
        run_rgi_pipeline(input_dir, output_dir, threads, db_dir=db_dir, force=force, env_mgr=env_mgr)
    return rgi_dir


def ensure_orthofinder_results(input_dir, output_dir, threads, env_mgr, log_file=None, force=False):
    """Ensure OrthoFinder results exist (with Prodigal prerequisite); return (prodigal_dir, ortho_dir, single_copy_dir).

    If the flag file exists but the result directory is corrupted, error out and exit per main-pipeline semantics; with force, clear old results and rerun.
    """
    prodigal_dir = ensure_prodigal_results(input_dir, output_dir, threads, env_mgr)
    ortho_dir = os.path.join(output_dir, "06_orthofinder")
    ortho_check = os.path.join(ortho_dir, "orthofinder_done.flag")
    single_copy_dir = locate_orthofinder_single_copy(ortho_dir)
    if not force and os.path.exists(ortho_check):
        ok("✔ Existing OrthoFinder results detected, skipping")
        if not single_copy_dir:
            fail("OrthoFinder flag file exists but no valid result directory found; please rerun with --force!")
            sys.exit(1)
        return prodigal_dir, ortho_dir, single_copy_dir
    if force and os.path.exists(ortho_dir):
        shutil.rmtree(ortho_dir)
    info("Running Step 6: OrthoFinder (this step takes a while)...")
    # OrthoFinder does not allow output paths with spaces; when the input or output path contains spaces,
    # first copy to a space-free temporary directory to run, then move the results back to ortho_dir afterwards
    staged = " " in ortho_dir or " " in prodigal_dir
    if staged:
        staging_root = tempfile.mkdtemp(prefix="orthofinder_wf_")
        st_in = os.path.join(staging_root, "input")
        st_out = os.path.join(staging_root, "ortho_out")
        os.makedirs(st_in)
        for faa in glob.glob(os.path.join(prodigal_dir, "*.faa")):
            shutil.copy2(faa, os.path.join(st_in, os.path.basename(faa)))
        info("Path contains spaces; OrthoFinder will run in a temporary directory and results will be moved back")
        run_input, run_output = st_in, st_out
    else:
        run_input, run_output = prodigal_dir, ortho_dir
    result = env_mgr.run_tool("genome_wf", "orthofinder",
        ["-f", run_input, "-o", run_output, "-t", str(threads), "-a", str(threads)],
        log_file=log_file, spinner_name="OrthoFinder")
    if result.returncode != 0:
        fail("OrthoFinder run failed"); sys.exit(1)
    os.makedirs(ortho_dir, exist_ok=True)
    if staged:
        for item in os.listdir(st_out):
            dest = os.path.join(ortho_dir, item)
            if os.path.isdir(dest):
                shutil.rmtree(dest)
            shutil.move(os.path.join(st_out, item), dest)
        shutil.rmtree(staging_root, ignore_errors=True)
    with open(ortho_check, 'w') as f:
        f.write("Done")
    single_copy_dir = locate_orthofinder_single_copy(ortho_dir)
    if not single_copy_dir:
        fail("Single-copy gene result directory for OrthoFinder not found"); sys.exit(1)
    return prodigal_dir, ortho_dir, single_copy_dir


def run_mafft_alignments(single_copy_dir, mafft_dir, threads, force=False):
    """Run MAFFT alignments on OrthoFinder single-copy gene sequences, returning the list of alignment files.

    Shared by main-pipeline Step 07 and quick mode --only 7/8; existing alignments are skipped automatically (per-file resume).
    """
    os.makedirs(mafft_dir, exist_ok=True)
    scg_files = glob.glob(os.path.join(single_copy_dir, "*.fa"))
    aln_files = [os.path.join(mafft_dir, os.path.splitext(os.path.basename(fa))[0] + ".aln")
                 for fa in scg_files]
    n_scg = len(scg_files)
    if n_scg == 0:
        skip("[Step 07] MAFFT multiple sequence alignment — no single-copy genes, skipping")
        return aln_files
    if not force and all(os.path.exists(a) for a in aln_files):
        skip(f"[Step 07] MAFFT multiple sequence alignment — already done, skipping ({n_scg} genes)")
        return aln_files
    step_banner(7, f"MAFFT multiple sequence alignment ({n_scg} single-copy genes in total)")
    for idx, (fa, aln) in enumerate(zip(scg_files, aln_files), 1):
        base = os.path.splitext(os.path.basename(fa))[0]
        percent = idx / n_scg
        bar = '█' * int(40 * percent) + '─' * (40 - int(40 * percent))
        status_msg = f"\r → [{bar}] {idx}/{n_scg} ({base})"
        if os.path.exists(aln):
            print(status_msg + " [Skipped]", end='', flush=True)
            continue
        exe = "mamba" if shutil.which("mamba") else "conda"
        full_cmd = f"{exe} run -n genome_wf mafft --auto --thread {threads} {shlex.quote(fa)}"
        print(status_msg + " [Aligning]", end='', flush=True)
        try:
            with open(aln, 'w') as f_out:
                subprocess.run(full_cmd, shell=True, stdout=f_out, stderr=subprocess.PIPE, check=True)
            print(status_msg + " [Done]", end='', flush=True)
        except subprocess.CalledProcessError:
            print(status_msg + " [Failed]", end='', flush=True)
            print()
            fail(f"MAFFT failed: {base}")
            sys.exit(1)
    print()
    ok(f"MAFFT multiple sequence alignment all finished ({n_scg} genes)")
    return aln_files


def run_iqtree_step(input_dir, output_dir, aln_files, threads, cli_outgroup_names=None, force=False):
    """Concatenate the supermatrix and build a partitioned tree with IQ-TREE, returning the tree file path.

    Shared by main-pipeline Step 08 and quick mode --only 8; the outgroup prefers the CLI specification,
    otherwise auto-detected in the order S_onei/Shewanella → V_chol/Vibrio → Gloeobacter.
    """
    iqtree_dir = os.path.join(output_dir, "08_iqtree")
    partition_file = os.path.join(iqtree_dir, "partitions.nex")
    tree_file = os.path.join(iqtree_dir, "partitions.nex.treefile")
    if not force and os.path.exists(tree_file):
        skip("[Step 08] IQ-TREE phylogenetic tree construction — already done, skipping")
        return tree_file
    step_banner(8, "IQ-TREE phylogenetic tree construction")
    os.makedirs(iqtree_dir, exist_ok=True)
    supermatrix_fa = os.path.join(iqtree_dir, "supermatrix.fasta")
    if not force and os.path.exists(supermatrix_fa):
        skip("Supermatrix concatenated file already exists")
    else:
        info(f"Concatenating {len(aln_files)} single-copy gene alignments...")
        concatenate_alignments(aln_files, supermatrix_fa)

    outgroup_name = ""
    cli_outgroups = cli_outgroup_names if cli_outgroup_names else []
    if cli_outgroups:
        fna_files = glob.glob(os.path.join(input_dir, "*.fna"))
        fna_bases = [os.path.splitext(os.path.basename(f))[0] for f in fna_files]
        for og in cli_outgroups:
            match = [b for b in fna_bases if og in b]
            if match:
                outgroup_name = match[0]
                break
        if not outgroup_name:
            info(f"Warning: --outgroup {cli_outgroups} did not match any input genome filename; IQ-TREE will run without an outgroup")
    if not outgroup_name:
        fna_files = glob.glob(os.path.join(input_dir, "*.fna"))
        for gf in fna_files:
            base_name = os.path.splitext(os.path.basename(gf))[0]
            if "S_onei" in base_name or "Shewanella" in base_name:
                outgroup_name = base_name
                break
            if "V_chol" in base_name or "Vibrio" in base_name:
                outgroup_name = base_name
                break
        if not outgroup_name:
            for gf in fna_files:
                if "Gloeobacter" in os.path.basename(gf):
                    outgroup_name = os.path.splitext(os.path.basename(gf))[0]
                    break

    # Generate the NEXUS-format partition file, then build the partitioned tree
    concatenate_alignments(aln_files, supermatrix_fa, out_partition=partition_file)
    exe = "mamba" if shutil.which("mamba") else "conda"
    # Quote all paths uniformly, compatible with output directories containing spaces
    iqtree_args = (f"-s {shlex.quote(supermatrix_fa)} -p {shlex.quote(partition_file)}"
                   f" -m MFP+MERGE -T {threads} -B 1000")
    if outgroup_name:
        iqtree_args += f" -o {shlex.quote(outgroup_name)}"
    iqtree_args += " -quiet"
    full_cmd = f"{exe} run -n genome_wf iqtree {iqtree_args}"
    run_cmd(full_cmd, "IQ-TREE", check_file=tree_file)
    return tree_file


def load_rename_map(output_dir, tree_file=None, cli_outgroup_names=None, force=False):
    """Load rename_map.json; if the file is missing and a tree file is provided, generate the mapping in tree order.

    Shared by main-pipeline Step 08.5 and quick modes 8/41/42/43/44/55.
    """
    rename_map_file = os.path.join(output_dir, "rename_map.json")
    if not force and os.path.exists(rename_map_file):
        with open(rename_map_file, 'r') as f:
            rename_map = json.load(f)
        info(f"Loaded rename_map.json ({len(rename_map)} mappings)")
        return rename_map
    if tree_file and os.path.exists(tree_file):
        rename_map = build_rename_map(tree_file, outgroup_names=cli_outgroup_names)
        info(f"Name mapping generated ({len(rename_map)} genomes in total):")
        for old, new in sorted(rename_map.items(), key=lambda x: x[1]):
            info(f" {old} -> {new}")
        return rename_map
    info("rename_map.json not found; plots will use the default alphabetical order")
    return None


def rename_context_sorted(output_dir):
    """Lightweight mapping context for quick modes 41-55: only reads rename_map.json,
    returns (rename_map, genome list sorted by number); returns (None, None) when no mapping exists."""
    rename_map = load_rename_map(output_dir)
    if not rename_map:
        return None, None
    tree_sorted_genomes = sorted(rename_map.values(), key=lambda x: int(x.split('_')[0]))
    return rename_map, tree_sorted_genomes


def main():
    # ★ Auto-restart: when the current environment lacks libraries, automatically restart itself inside genome_wf
    if not _CORE_LIBS_AVAILABLE and "--_restarted" not in sys.argv:
        exe = "mamba" if shutil.which("mamba") else "conda"
        print(f"⚠ The current environment is missing Python libraries ({_MISSING_LIB_NAME})")
        print(f"→ Automatically restarting the script inside the genome_wf environment...")
        new_argv = sys.argv + ["--_restarted"]
        result = subprocess.run([exe, "run", "-n", "genome_wf", "python"] + new_argv)
        sys.exit(result.returncode)
    elif not _CORE_LIBS_AVAILABLE and "--_restarted" in sys.argv:
        print(f"✖ Libraries are also missing in the genome_wf environment ({_MISSING_LIB_NAME}); please install manually:")
        print(f"  conda run -n genome_wf mamba install -c conda-forge {_MISSING_LIB_NAME}")
        sys.exit(1)

    global GLOBAL_LOG_FILE
    # Database central configuration: default priority is CLI args > environment variables > databases.conf > empty
    db_conf = load_db_config()
    if db_conf.get("checkm2") and not os.environ.get("CHECKM2DB"):
        os.environ["CHECKM2DB"] = db_conf["checkm2"]
        info(f"CheckM2 database loaded from central configuration: {db_conf['checkm2']}")
    eggnog_db_default = os.environ.get("EGGNOG_DB_DIR", "") or db_conf.get("eggnog", "")
    rgi_db_default = os.environ.get("RGI_DB_DIR", "") or db_conf.get("card", "")
    parser = argparse.ArgumentParser(description="Automated species divergence-time pipeline + advanced CAFE5/BAMM modules")
    parser.add_argument("-i", "--input", required=True, help="Input directory containing genome files")
    parser.add_argument("-o", "--output", required=True, help="Output directory for results")
    parser.add_argument("-t", "--threads", type=int, default=4, help="Number of CPU cores allocated (default: 4)")
    parser.add_argument('--upset-min', type=int, default=10, help='Minimum display frequency for the UpSet plot; larger values simplify the plot (default: 10)')
    parser.add_argument('--skip-quality', action='store_true', help='Skip Step 1 genome quality assessment (CheckM2 + barrnap + tRNAscan-SE)')
    parser.add_argument('--force', action='store_true', help='Force rerun of all steps, ignoring existing results (for a complete rerun)')
    parser.add_argument('--genome-ov-env', type=str, default='genome_ov', help='Name of the conda environment containing genome quality assessment tools (default: genome_ov)')
    parser.add_argument('--checkm2-threads', type=int, default=30, help='Number of threads used by CheckM2 (default: 30)')
    parser.add_argument('--skip-ani', action='store_true', help='Skip Step 3 FastANI & CompareM analysis')
    parser.add_argument('--skip-eggnog', action='store_true', help='Skip Step 4 EggNOG functional annotation')
    parser.add_argument('--genome-egg-env', type=str, default='genome_egg', help='Name of the conda environment containing EggNOG tools (default: genome_egg)')
    parser.add_argument('--eggnog-db-dir', type=str, default=eggnog_db_default, help='Absolute path of the EggNOG database (by default reads the EGGNOG_DB_DIR environment variable or the central configuration databases.conf; falls back to the emapper default path when neither exists)')
    parser.add_argument('--rgi-db-dir', type=str, default=rgi_db_default,
                        help='RGI local database directory (by default reads the RGI_DB_DIR environment variable or the central configuration databases.conf; the RGI step is skipped with a notice when not provided)')
    parser.add_argument('--outgroup', type=str, default='',
                        help='Comma-separated outgroup genome names (matched against input filenames / tree tip names, e.g. "Gloeobacter" or "S_onei,V_chol"). '
                             'Used for IQ-TREE outgroup specification and tree visualization ordering; auto-detected by S_onei/V_chol/Gloeobacter when not provided')
    parser.add_argument('--aa-ratefile', type=str, default='',
                        help='MCMCtree aaRatefile path (auto-detected by default: conda env dat/lg.dat → PAML_DAT environment variable)')
    parser.add_argument('--skip-rgi', action='store_true', help='Skip the RGI resistance gene annotation module')
    parser.add_argument('--skip-antismash', action='store_true', help='Skip Step 44 antiSMASH secondary metabolite gene cluster annotation')
    parser.add_argument('--antismash-env', type=str, default='genome_antismash', help='Name of the conda environment containing antiSMASH (default: genome_antismash)')
    parser.add_argument('--antismash-taxon', type=str, default='bacteria', choices=['bacteria', 'eukaryota', 'fungi'], help='antiSMASH taxon (default: bacteria)')
    parser.add_argument('--antismash-extra', type=str, default='', help='Extra arguments passed to antiSMASH, e.g. "--cb-general --fullhmmer"')
    parser.add_argument('--calibration-file', type=str, default='', help='TSV-format fossil calibration and outgroup configuration file. '
                            'Contains three columns: Type(outgroup/root/mrca/tip), Targets, Calibration. '
                            'If not provided, no calibration injection or forced bifurcation will be applied to the tree.')
    parser.add_argument('--cafe-min-fraction', type=float, default=0.1, help='CAFE5 filtering threshold: minimum fraction of species a family must appear in to be kept (0~1); default 0.1, i.e. 10%%')
    parser.add_argument('--mcmctree-rhos', type=str, default='', help='Comma-separated list of sampling ratios for sensitivity analysis (e.g. "0.01,0.1,0.3"). Defaults to empty, i.e. only rho=0.1 is run')
    parser.add_argument('--metadata', type=str, default='',
                        help='Path to the metadata CSV file (must contain Genome and Is_Rep columns). '
                             'Genomes with Is_Rep=1 are representative genomes used for CAFE5/BAMM; those with Is_Rep=0 are used only for tree building and display; '
                             'genomes absent from the CSV are treated as representative by default')
    parser.add_argument('--stop-at', type=int, default=0, 
                        help='Specify the step to stop after (1: quality assessment, 2: Prodigal, 3: ANI/AAI, 4: EggNOG, 5: RGI, 6: OrthoFinder, 7: MAFFT, 8: IQ-TREE, 9: MCMCtree, 10: CAFE5, 11: BAMM). Defaults to 0, i.e. run all steps')
    parser.add_argument('--only', type=int, default=0,
                        help='Quick single-module mode: run only the specified step with minimal prerequisites auto-filled, then exit. '
                             '1: quality assessment, 2: Prodigal, 3: ANI, 4: EggNOG, 5: RGI, '
                             '12: GC content report, '
                             '6:OrthoFinder, 7:MAFFT, 8:IQ-TREE, '
                             '41: metabolism+COG, 42: CAZy, 43: KEGG, 44: antiSMASH, 55: CARD visualization, 65: UpSet plot, '
                             '91: convergence diagnostics, 92: prior sensitivity, 93: full likelihood comparison')

    parser.add_argument('--_restarted', action='store_true', help=argparse.SUPPRESS)
    parser.add_argument('--run-analysis', action='store_true',
                        help='Automatically chain the downstream analysis aggregation script analysis_wf.py (--all) after the main pipeline finishes, '
                             'metadata auto-discovered by it (metadata.tsv in the results directory or its parents, etc.), '
                             'the MAG set auto-derived from the metadata Group column')
    args = parser.parse_args()

    # antiSMASH database: auto-inject when the central configuration exists and the user has not explicitly passed --databases
    if db_conf.get("antismash") and "--databases" not in args.antismash_extra:
        args.antismash_extra = f'--databases "{db_conf["antismash"]}" {args.antismash_extra}'.strip()
        info(f"antiSMASH database injected from central configuration: {db_conf['antismash']}")

    # Global aaRatefile: explicit CLI specification takes priority
    if getattr(args, 'aa_ratefile', ''):
        globals()['_CLI_AA_RATEFILE'] = args.aa_ratefile
    # Outgroup list (--outgroup, comma-separated), used by IQ-TREE and tree visualization
    cli_outgroup_names = [t.strip() for t in getattr(args, 'outgroup', '').split(',') if t.strip()]

    # ================== Quick single-module mode interceptor ==================
    if args.only > 0:
        banner(f"🚀 Quick single-module mode: running only Step {args.only}")
        input_dir = os.path.abspath(args.input)
        output_dir = os.path.abspath(args.output)
        threads = args.threads
        os.makedirs(output_dir, exist_ok=True)
        GLOBAL_LOG_FILE = os.path.join(output_dir, "pipeline_run.log")
        with open(GLOBAL_LOG_FILE, 'a') as f:
            f.write(f"Quick Mode Log - {time.strftime('%Y-%m-%d %H:%M:%S')}\n")
        env_mgr = CondaEnvManager()
        prodigal_dir = os.path.join(output_dir, "02_prodigal")
        eggnog_dir = os.path.join(output_dir, "04_eggnog")
        rgi_dir = os.path.join(output_dir, "05_rgi")
        ortho_dir = os.path.join(output_dir, "06_orthofinder")

        # --- Smart prerequisite completion: shares the same implementation as the main pipeline (see shared helper functions before main) ---

        # --- Run the specified single module ---
        if args.only == 1:
            run_genome_quality_assessment(input_dir, output_dir, threads=args.checkm2_threads, env_name=args.genome_ov_env, env_mgr=env_mgr, force=args.force)
        elif args.only == 2:
            run_prodigal(input_dir, output_dir, threads, env_mgr)
        elif args.only == 12:
            run_gc_content_report(input_dir, output_dir, force=args.force)
        elif args.only == 3:
            clean_input_dir, _ = prepare_clean_input_for_ani(input_dir, output_dir)
            if clean_input_dir:
                run_fastani_comparem_pipeline(clean_input_dir, output_dir, threads, env_name="genome_wf", env_mgr=env_mgr)
                if os.path.exists(clean_input_dir):
                    shutil.rmtree(clean_input_dir)
            merge_ani_aai_upper_matrices(os.path.join(output_dir, "03_fastani_comparem"))
        elif args.only == 4:
            ensure_eggnog_results(input_dir, output_dir, threads, args.eggnog_db_dir, args.genome_egg_env, env_mgr)
        elif args.only == 5:
            run_rgi_pipeline(input_dir, output_dir, threads, args.rgi_db_dir, env_mgr=env_mgr)
        elif args.only == 6:
            ensure_orthofinder_results(input_dir, output_dir, threads, env_mgr, GLOBAL_LOG_FILE)
        elif args.only == 7:
            _, _, single_copy_dir = ensure_orthofinder_results(input_dir, output_dir, threads, env_mgr, GLOBAL_LOG_FILE)
            run_mafft_alignments(single_copy_dir, os.path.join(output_dir, "07_mafft"), threads, force=args.force)
        elif args.only == 8:
            _, _, single_copy_dir = ensure_orthofinder_results(input_dir, output_dir, threads, env_mgr, GLOBAL_LOG_FILE)
            aln_files = run_mafft_alignments(single_copy_dir, os.path.join(output_dir, "07_mafft"), threads, force=args.force)
            tree_file = run_iqtree_step(input_dir, output_dir, aln_files, threads,
                                        cli_outgroup_names, force=args.force)
            load_rename_map(output_dir, tree_file, cli_outgroup_names, force=args.force)

        # --- Extended annotation modules ---
        elif args.only == 41:
            ensure_eggnog_results(input_dir, output_dir, threads, args.eggnog_db_dir, args.genome_egg_env, env_mgr)
            step_banner("41", "Metabolic pathway heatmap and COG statistics (quick mode)")
            metabolism_dir = os.path.join(output_dir, "04a_metabolism_cog")
            os.makedirs(metabolism_dir, exist_ok=True)
            rename_map, tree_sorted_genomes = rename_context_sorted(output_dir)
            run_metabolism_and_cog_analysis(eggnog_dir, prodigal_dir, metabolism_dir,
                                            rename_map=rename_map, sorted_genomes=tree_sorted_genomes)
        elif args.only == 42:
            ensure_eggnog_results(input_dir, output_dir, threads, args.eggnog_db_dir, args.genome_egg_env, env_mgr)
            step_banner("42", "CAZy carbohydrate-active enzyme analysis (quick mode)")
            cazy_dir = os.path.join(output_dir, "04b_cazy")
            os.makedirs(cazy_dir, exist_ok=True)
            rename_map, tree_sorted_genomes = rename_context_sorted(output_dir)
            run_cazy_analysis(eggnog_dir, cazy_dir,
                              rename_map=rename_map, sorted_genomes=tree_sorted_genomes)
        elif args.only == 43:
            ensure_eggnog_results(input_dir, output_dir, threads, args.eggnog_db_dir, args.genome_egg_env, env_mgr)
            step_banner("43", "KEGG functional annotation analysis (quick mode)")
            kegg_dir = os.path.join(output_dir, "04c_kegg")
            os.makedirs(kegg_dir, exist_ok=True)
            rename_map, tree_sorted_genomes = rename_context_sorted(output_dir)
            run_kegg_analysis(eggnog_dir, kegg_dir,
                              rename_map=rename_map, sorted_genomes=tree_sorted_genomes)
        elif args.only == 44:
            step_banner("44", "antiSMASH secondary metabolite gene cluster annotation (quick mode)")
            as_dir = os.path.join(output_dir, "04d_antismash")
            os.makedirs(as_dir, exist_ok=True)
            rename_map, tree_sorted_genomes = rename_context_sorted(output_dir)
            run_antismash_pipeline(input_dir, output_dir, threads,
                                   env_name=args.antismash_env, env_mgr=env_mgr,
                                   force=args.force, taxon=args.antismash_taxon,
                                   extra_args=args.antismash_extra,
                                   rename_map=rename_map, sorted_genomes=tree_sorted_genomes)
        elif args.only == 55:
            ensure_rgi_results(input_dir, output_dir, threads, args.rgi_db_dir, env_mgr)
            step_banner("55", "CARD visualization (quick mode)")
            rename_map, tree_sorted_genomes = rename_context_sorted(output_dir)
            run_card_visualization(rgi_dir, output_dir, env_mgr=env_mgr, force=args.force,
                                   rename_map=rename_map, sorted_genomes=tree_sorted_genomes)
        elif args.only == 65:
            _, _, single_copy_dir = ensure_orthofinder_results(input_dir, output_dir, threads, env_mgr, GLOBAL_LOG_FILE)
            step_banner("65", "UpSet plot (quick mode)")
            latest_result_dir = os.path.dirname(single_copy_dir)
            og_file = os.path.join(latest_result_dir, "Orthogroups", "Orthogroups.tsv")
            if os.path.exists(og_file):
                binary_df = parse_orthogroups_to_binary(og_file)
                if binary_df is not None and len(binary_df) > 0: plot_custom_upset_and_stats(binary_df, ortho_dir, min_subset_size=args.upset_min)

        # --- MCMCtree validation modules (standalone) ---
        elif args.only == 91:
            mcmctree_dir = os.path.join(output_dir, "09_mcmctree")
            mcmctree_seq = os.path.join(mcmctree_dir, "supermatrix.phylip")
            mcmctree_tree = os.path.join(mcmctree_dir, "supermatrix.tree")
            if not os.path.exists(mcmctree_seq) or not os.path.exists(mcmctree_tree):
                fail("Please run the main pipeline first to generate the MCMCtree input files")
            else:
                calibrations, outgroups, tip_calib_map = parse_calibrations(args.calibration_file)
                run_mcmctree_convergence(mcmctree_dir, mcmctree_seq, mcmctree_tree, 
                                         calibrations, outgroups, tip_calib_map, threads, env_mgr)                                         
        elif args.only == 92:
            mcmctree_dir = os.path.join(output_dir, "09_mcmctree")
            mcmctree_seq = os.path.join(mcmctree_dir, "supermatrix.phylip")
            mcmctree_tree = os.path.join(mcmctree_dir, "supermatrix.tree")
            if not os.path.exists(mcmctree_seq) or not os.path.exists(mcmctree_tree):
                fail("Please run the main pipeline first to generate the MCMCtree input files")
            else:
                calibrations, outgroups, tip_calib_map = parse_calibrations(args.calibration_file)
                run_mcmctree_prior_sensitivity(mcmctree_dir, mcmctree_seq, mcmctree_tree, 
                                               calibrations, outgroups, tip_calib_map, threads, env_mgr)                                               
        elif args.only == 93:
            mcmctree_dir = os.path.join(output_dir, "09_mcmctree")
            mcmctree_seq = os.path.join(mcmctree_dir, "supermatrix.phylip")
            mcmctree_tree = os.path.join(mcmctree_dir, "supermatrix.tree")
            if not os.path.exists(mcmctree_seq) or not os.path.exists(mcmctree_tree):
                fail("Please run the main pipeline first to generate the MCMCtree input files")
            else:
                calibrations, outgroups, tip_calib_map = parse_calibrations(args.calibration_file)
                run_mcmctree_usedata_comparison(mcmctree_dir, mcmctree_seq, mcmctree_tree, 
                                                calibrations, outgroups, tip_calib_map, threads, env_mgr)           
        else:
            fail(f"Unsupported --only step {args.only}. Supported: 1-8, 12, 41-44, 55, 65, 91-93")
        banner("🎉 Quick single-module mode finished")
        sys.exit(0)
        
    # ★★★ Initialize the environment manager and pre-check all environments (does not modify global PATH / sys.path) ★★★
    env_mgr = CondaEnvManager()
    required_envs = {
        args.genome_ov_env: ["checkm2", "barrnap", "tRNAscan-SE"],
        "genome_wf": ["orthofinder", "mafft", "iqtree", "mcmctree", "cafe5", "fastANI", "comparem", "prodigal"],
        args.genome_egg_env: ["emapper.py"],
    }
    if not args.skip_rgi:
        required_envs["genome_rgi"] = ["rgi"]
    if not args.skip_antismash:
        required_envs[args.antismash_env] = ["antismash"]


    env_mgr.validate_environments(required_envs)

    input_dir = os.path.abspath(args.input)
    output_dir = os.path.abspath(args.output)
    threads = args.threads
    os.makedirs(output_dir, exist_ok=True)

    GLOBAL_LOG_FILE = os.path.join(output_dir, "pipeline_run.log")
    with open(GLOBAL_LOG_FILE, 'w') as f:
        f.write(f"Pipeline Run Log - {time.strftime('%Y-%m-%d %H:%M:%S')}\n")
        f.write("=" * 60 + "\n")

    # ==================== 01. Genome quality assessment ====================
    quality_csv = os.path.join(output_dir, "01_genome_quality", "genome_quality_statistics.csv")
    if args.skip_quality or (not args.force and os.path.exists(quality_csv)):
        skip("[Step 01] Genome quality assessment — skipped")
    else:
        run_genome_quality_assessment(input_dir, output_dir, threads=args.checkm2_threads, env_name=args.genome_ov_env, env_mgr=env_mgr, force=args.force)

    # ==================== 01.1 GC content summary report ====================
    run_gc_content_report(input_dir, output_dir, force=args.force)
    check_stop_at(1, args.stop_at)

    # ==================== 02. Prodigal protein prediction ====================
    prodigal_dir = os.path.join(output_dir, "02_prodigal")
    prodigal_done = os.path.exists(prodigal_dir) and len(glob.glob(os.path.join(prodigal_dir, "*.faa"))) > 0
    if not args.force and prodigal_done:
        skip("[Step 02] Prodigal protein prediction — skipped")
    else:
        run_prodigal(input_dir, output_dir, threads, env_mgr)
        
    check_stop_at(2, args.stop_at)

    # ==================== 03. FastANI & CompareM ====================
    ani_dir = os.path.join(output_dir, "03_fastani_comparem")
    fastani_check = os.path.join(ani_dir, "fastani.out")
    aai_check = os.path.join(ani_dir, "comparem_out", "aai", "aai_summary.tsv")
    if args.skip_ani:
        skip("[Step 03] FastANI (ANI) & CompareM (AAI) analysis — skipped by argument")
    elif not args.force and os.path.exists(fastani_check) and os.path.exists(aai_check):
        skip("[Step 03] FastANI (ANI) & CompareM (AAI) analysis — already done, skipping")
    else:
        clean_input_dir, name_map = prepare_clean_input_for_ani(input_dir, output_dir)
        if not clean_input_dir:
            fail("Failed to prepare space-free input files for FastANI!"); sys.exit(1)
        run_fastani_comparem_pipeline(clean_input_dir, output_dir, threads, env_name="genome_wf", env_mgr=env_mgr)
        if 'clean_input_dir' in locals() and os.path.exists(clean_input_dir):
            shutil.rmtree(clean_input_dir)
    # Step 03.1 merged ANI/AAI Excel (regenerated when missing, on fresh runs or resumed runs)
    if not args.skip_ani:
        merge_ani_aai_upper_matrices(ani_dir)
    check_stop_at(3, args.stop_at)

    # ==================== 04. EggNOG functional annotation ====================
    eggnog_dir = os.path.join(output_dir, "04_eggnog")
    eggnog_check = os.path.join(eggnog_dir, "eggnog_done.flag")
    if args.skip_eggnog or (not args.force and os.path.exists(eggnog_check)):
        skip("[Step 04] EggNOG annotation — skipped")
    else:
        run_eggnog_annotation(
            prodigal_dir=prodigal_dir, output_dir=eggnog_dir, threads=threads,
            eggnog_db_dir=args.eggnog_db_dir, env_name=args.genome_egg_env, env_mgr=env_mgr
        )
        if os.path.exists(eggnog_dir) and len(glob.glob(os.path.join(eggnog_dir, "*.emapper.annotations"))) > 0:
            with open(eggnog_check, 'w') as f:
                f.write("Done")
    check_stop_at(4, args.stop_at)

    # ==================== 05. RGI resistance gene annotation ====================
    if args.skip_rgi:
        skip("[Step 05] RGI-CARD resistance gene annotation — skipped")
    else:
        run_rgi_pipeline(
            input_dir=input_dir, output_dir=output_dir, threads=threads,
            db_dir=args.rgi_db_dir, force=args.force, env_mgr=env_mgr
        )
    rgi_viz_dir = os.path.join(output_dir, "05_rgi")

    skip("[Step 05.5] CARD visualization — deferred to Step 08.5")
    check_stop_at(5, args.stop_at)

    # ==================== 06. OrthoFinder ====================
    prodigal_dir, ortho_dir, single_copy_dir = ensure_orthofinder_results(
        input_dir, output_dir, threads, env_mgr, GLOBAL_LOG_FILE, force=args.force)
    latest_result_dir = os.path.dirname(single_copy_dir)

    # ==================== 06.5 OrthoFinder UpSet plot and statistics ====================
    og_file = os.path.join(latest_result_dir, "Orthogroups", "Orthogroups.tsv")
    if not args.force and os.path.exists(os.path.join(ortho_dir, "UpSet_Plot.pdf")):
        skip("[Step 06.5] OrthoFinder UpSet plot — skipped")
    elif os.path.exists(og_file):
        info("Parsing Orthogroups results and generating visualization...")
        binary_df = parse_orthogroups_to_binary(og_file)
        if binary_df is not None and len(binary_df) > 0:
            plot_custom_upset_and_stats(binary_df, ortho_dir, min_subset_size=args.upset_min)
        else:
            fail("Failed to parse a valid gene family matrix")
    else:
        fail(f"{og_file} not found, skipping UpSet plot generation")
    check_stop_at(6, args.stop_at)

    # ==================== 07. MAFFT alignment ====================
    mafft_dir = os.path.join(output_dir, "07_mafft")
    aln_files = run_mafft_alignments(single_copy_dir, mafft_dir, threads, force=args.force)
    check_stop_at(7, args.stop_at)

    # ==================== 08. IQ-TREE ====================
    tree_file = run_iqtree_step(input_dir, output_dir, aln_files, threads,
                                cli_outgroup_names, force=args.force)

    # ==================== 08.5 Generate tree-order renaming map & run deferred visualizations ====================
    step_banner(8.5, "Generate phylogenetic-tree-order renaming map & replot functional annotation figures (04.1/04.2/04.3/05.5)")
    rename_map = load_rename_map(output_dir, tree_file, cli_outgroup_names, force=args.force)
    tree_sorted_genomes = [rename_map.get(t, t) for t in get_tree_tip_order(tree_file, outgroup_names=cli_outgroup_names)]

    # ==================== Parse metadata: extract the representative genome list ====================
    rep_genomes_renamed = None
    if args.metadata and os.path.exists(args.metadata):
        info(f"Parsing metadata file: {args.metadata}")
        try:
            meta_df = pd.read_csv(args.metadata, comment='#', encoding='utf-8-sig')
            if 'Genome' not in meta_df.columns or 'Is_Rep' not in meta_df.columns:
                fail("The metadata CSV must contain 'Genome' and 'Is_Rep' columns!")
            else:
                rep_genomes_original = set()
                non_rep_genomes_original = set()
                for _, row in meta_df.iterrows():
                    genome = str(row['Genome']).strip()
                    is_rep = int(row.get('Is_Rep', 1))
                    if is_rep == 1:
                        rep_genomes_original.add(genome)
                    else:
                        non_rep_genomes_original.add(genome)
                
                rep_genomes_renamed = set()
                for orig in rep_genomes_original:
                    renamed = rename_map.get(orig, orig)
                    rep_genomes_renamed.add(renamed)
                
                all_original = set(rename_map.keys())
                for orig in all_original:
                    if orig not in rep_genomes_original and orig not in non_rep_genomes_original:
                        renamed = rename_map.get(orig, orig)
                        rep_genomes_renamed.add(renamed)
                
                info(f"Representative genomes: {len(rep_genomes_original)} (metadata Is_Rep=1)")
                info(f"Non-representative genomes: {len(non_rep_genomes_original)} (metadata Is_Rep=0, display only)")
                info(f"Genomes not present in metadata: {len(all_original - rep_genomes_original - non_rep_genomes_original)} (treated as representative by default)")
                info(f"Total representative genomes used for CAFE5/BAMM: {len(rep_genomes_renamed)}")
        except Exception as e:
            fail(f"Failed to parse metadata file: {e}")
            rep_genomes_renamed = None

    # --- Run Step 04.1 metabolism and COG ---
    metabolism_dir = os.path.join(output_dir, "04a_metabolism_cog")
    metabolism_check = os.path.join(metabolism_dir, "metabolism_done.flag")
    if args.skip_eggnog or (not args.force and os.path.exists(metabolism_check)):
        skip("[Step 04.1] Metabolic pathway heatmap and COG statistics — skipped")
    else:
        if os.path.exists(metabolism_dir) and args.force:
            shutil.rmtree(metabolism_dir)
        os.makedirs(metabolism_dir, exist_ok=True)
        run_metabolism_and_cog_analysis(eggnog_dir, prodigal_dir, metabolism_dir, project_output_dir=output_dir, rename_map=rename_map, sorted_genomes=tree_sorted_genomes)
        with open(metabolism_check, 'w') as f:
            f.write("Done")

    # --- Run Step 04.2 CAZy ---
    cazy_dir = os.path.join(output_dir, "04b_cazy")
    cazy_check = os.path.join(cazy_dir, "cazy_done.flag")
    if args.skip_eggnog or (not args.force and os.path.exists(cazy_check)):
        skip("[Step 04.2] CAZy analysis — skipped")
    else:
        if os.path.exists(cazy_dir) and args.force:
            shutil.rmtree(cazy_dir)
        os.makedirs(cazy_dir, exist_ok=True)
        run_cazy_analysis(eggnog_dir, cazy_dir, project_output_dir=output_dir, rename_map=rename_map, sorted_genomes=tree_sorted_genomes)
        with open(cazy_check, 'w') as f:
            f.write("Done")

    # --- Run Step 04.3 KEGG ---
    kegg_dir = os.path.join(output_dir, "04c_kegg")
    kegg_check = os.path.join(kegg_dir, "kegg_done.flag")
    if args.skip_eggnog or (not args.force and os.path.exists(kegg_check)):
        skip("[Step 04.3] KEGG analysis — skipped")
    else:
        if os.path.exists(kegg_dir) and args.force:
            shutil.rmtree(kegg_dir)
        os.makedirs(kegg_dir, exist_ok=True)
        run_kegg_analysis(eggnog_dir, kegg_dir, project_output_dir=output_dir, rename_map=rename_map, sorted_genomes=tree_sorted_genomes)
        with open(kegg_check, 'w') as f:
            f.write("Done")

    # --- Run Step 05.5 CARD visualization ---
    rgi_viz_dir = os.path.join(output_dir, "05_rgi")
    if not args.skip_rgi:
        run_card_visualization(rgi_dir=rgi_viz_dir, output_dir=output_dir, env_mgr=env_mgr, force=args.force, project_output_dir=output_dir, rename_map=rename_map, sorted_genomes=tree_sorted_genomes)

    if not args.skip_antismash:
        run_antismash_pipeline(input_dir, output_dir, threads,
                               env_name=args.antismash_env, env_mgr=env_mgr,
                               force=args.force, taxon=args.antismash_taxon,
                               extra_args=args.antismash_extra,
                               rename_map=rename_map,
                               sorted_genomes=tree_sorted_genomes)
                               
    check_stop_at(8, args.stop_at)

    # ==================== 09. MCMCtree ====================
    mcmctree_dir = os.path.join(output_dir, "09_mcmctree")
    os.makedirs(mcmctree_dir, exist_ok=True)
    calibrations, outgroups, tip_calib_map = parse_calibrations(args.calibration_file)
    mcmctree_seq = os.path.join(mcmctree_dir, "supermatrix.phylip")
    mcmctree_tree = os.path.join(mcmctree_dir, "supermatrix.tree")
    ctl_file = os.path.join(mcmctree_dir, "mcmctree.ctl")
    supermatrix_fa = os.path.join(output_dir, "08_iqtree", "supermatrix.fasta")
    if not args.force and os.path.exists(os.path.join(mcmctree_dir, "FigTree.tre")):
        skip("[Step 09] MCMCtree — already done, skipping")
    else:
        step_banner(9, "MCMCtree molecular clock dating")
        info("Preparing input files (Phylip format + fossil calibration injection)...")
        if not calibrations and not outgroups:
            info("No calibration file provided; MCMCtree will not inject fossil calibrations (running in calibration-free mode)")
        
        # ★ Pass tip_calib_map when generating the Phylip file so calibrated species names match the tree exactly
        fasta_to_phylip(supermatrix_fa, mcmctree_seq, tip_calib_map=tip_calib_map)
        
        # ★ Inject all calibrations into the tree file uniformly (including tip @0.0)
        format_mcmctree_tree( in_tree=tree_file, out_tree=mcmctree_tree, calibrations=calibrations, outgroups=outgroups )

        in_bv = os.path.join(mcmctree_dir, "in.BV")
        out_bv = os.path.join(mcmctree_dir, "out.BV")
        if os.path.exists(in_bv):
            skip("in.BV already exists, skipping usedata=3 (Hessian computation, the most time-consuming step)")
        else:
            info("Step 1: computing the Hessian matrix (usedata=3)...")
            generate_mcmctree_ctl(ctl_file, mcmctree_seq, mcmctree_tree, usedata=3)
            exe = "mamba" if shutil.which("mamba") else "conda"
            cmd_mcmctree_step1 = f"cd {mcmctree_dir} && {exe} run -n genome_wf mcmctree {os.path.basename(ctl_file)}"
            run_cmd(cmd_mcmctree_step1, "MCMCtree_Step1")
            if os.path.exists(out_bv):
                shutil.move(out_bv, in_bv)
            else:
                fail("Failed to generate out.BV; step 1 computation failed!"); sys.exit(1)
        info("Step 2: MCMC sampling to infer divergence times (usedata=2)...")
        generate_mcmctree_ctl(ctl_file, mcmctree_seq, mcmctree_tree, usedata=2)
        exe = "mamba" if shutil.which("mamba") else "conda"
        cmd_mcmctree_step2 = f"cd {mcmctree_dir} && {exe} run -n genome_wf mcmctree {os.path.basename(ctl_file)}"
        run_cmd(cmd_mcmctree_step2, "MCMCtree_Step2")

        # ========================== MCMCtree sensitivity analysis (automatic) ==========================
        SENSITIVITY_RHOS = [0.01, 0.05, 0.1, 0.3]
        sens_root = os.path.join(mcmctree_dir, "sensitivity")
        os.makedirs(sens_root, exist_ok=True)
        sens_dirs = {}
        for rho in SENSITIVITY_RHOS:
            rho_dir = os.path.join(sens_root, f"rho_{rho}")
            os.makedirs(rho_dir, exist_ok=True)
            mcmc_path = os.path.join(rho_dir, "mcmc.txt")
            if os.path.exists(mcmc_path):
                skip(f"Sensitivity analysis rho={rho} results already exist, skipping")
                sens_dirs[rho] = rho_dir
                continue
            rho_in_bv = os.path.join(rho_dir, "in.BV")
            rho_out_bv = os.path.join(rho_dir, "out.BV")
            ctl_rho = os.path.join(rho_dir, "mcmctree.ctl")
            if not os.path.exists(rho_in_bv):
                shutil.copy(mcmctree_seq, os.path.join(rho_dir, "supermatrix.phylip"))
                shutil.copy(mcmctree_tree, os.path.join(rho_dir, "supermatrix.tree"))               
                generate_mcmctree_ctl(ctl_rho, "supermatrix.phylip", "supermatrix.tree", usedata=3, rho=rho)
                info(f"Sensitivity analysis Step1: ρ={rho}")
                exe = "mamba" if shutil.which("mamba") else "conda"
                cmd_step1 = f"cd {rho_dir} && {exe} run -n genome_wf mcmctree mcmctree.ctl"
                run_cmd(cmd_step1, f"MCMCtree_Sens_Step1_rho{rho}")
                if os.path.exists(rho_out_bv):
                    shutil.move(rho_out_bv, rho_in_bv)
                else:
                    fail(f"Sensitivity analysis ρ={rho} step 1 did not generate out.BV")
                    continue
            else:
                skip(f"Sensitivity analysis ρ={rho} in.BV already exists, skipping usedata=3")
            generate_mcmctree_ctl(ctl_rho, "supermatrix.phylip", "supermatrix.tree", usedata=2, rho=rho)
            info(f"Sensitivity analysis Step2: ρ={rho}")
            exe = "mamba" if shutil.which("mamba") else "conda"
            cmd_step2 = f"cd {rho_dir} && {exe} run -n genome_wf mcmctree mcmctree.ctl"
            run_cmd(cmd_step2, f"MCMCtree_Sens_Step2_rho{rho}")
            if os.path.exists(mcmc_path):
                sens_dirs[rho] = rho_dir
                ok(f"Sensitivity analysis ρ={rho} finished")
            else:
                fail(f"Sensitivity analysis ρ={rho} did not generate mcmc.txt")

        if sens_dirs:
            info("Generating sensitivity analysis summary tables ...")
            df_long, df_wide = summarize_sensitivity_results(sens_dirs, burnin_frac=0.25)
            if df_long is not None:
                df_long.to_csv(os.path.join(sens_root, "sensitivity_long.csv"), index=False)
                ok("Long table saved: sensitivity_long.csv")
            if df_wide is not None:
                df_wide.to_csv(os.path.join(sens_root, "sensitivity_wide.csv"), index=False)
                ok("Wide table saved: sensitivity_wide.csv")
            done(f"Sensitivity analysis all finished (ρ = {SENSITIVITY_RHOS})")
        else:
            skip("No sensitivity analysis results were generated successfully")

    # ==================== 09.2 Molecular evolutionary rate tree ====================
    rate_tree_pdf = os.path.join(mcmctree_dir, "molecular_rate_tree.pdf")
    if not args.force and os.path.exists(rate_tree_pdf):
        skip("[Step 09.2] Molecular rate tree — already exists, skipping")
    else:
        step_banner(9.2, "Plotting the molecular evolutionary rate tree")
        generate_molecular_rate_plot(
            tree_time_file=os.path.join(mcmctree_dir, "FigTree.tre"),
            tree_ml_file=tree_file,
            output_pdf=rate_tree_pdf,
            env_mgr=env_mgr
        )

    # ==================== 09.3/09.4/09.5 MCMCtree advanced validation ====================
    if os.path.exists(os.path.join(mcmctree_dir, "in.BV")):
        run_mcmctree_convergence(mcmctree_dir, mcmctree_seq, mcmctree_tree, 
                                 calibrations, outgroups, tip_calib_map, threads, env_mgr)
        
        run_mcmctree_prior_sensitivity(mcmctree_dir, mcmctree_seq, mcmctree_tree, 
                                       calibrations, outgroups, tip_calib_map, threads, env_mgr)
            
        run_mcmctree_usedata_comparison(mcmctree_dir, mcmctree_seq, mcmctree_tree, 
                                        calibrations, outgroups, tip_calib_map, threads, env_mgr)
    else:
        skip("[Step 09.3/09.4/09.5] Missing in.BV, skipping advanced validation")
        
    check_stop_at(9, args.stop_at)

    # ==================== 10. CAFE5 gene family expansion/contraction ====================
    mcmc_figtree = os.path.join(mcmctree_dir, "FigTree.tre")
    if not os.path.exists(mcmc_figtree):
        skip("FigTree.tre not found, skipping CAFE5/BAMM")
        print("\n 🎉 Core analysis pipeline finished!")
        return

    cafe_dir = os.path.join(output_dir, "10_cafe5")
    cafe_out_dir = os.path.join(cafe_dir, "results")
    cafe5_done_flag = os.path.join(cafe_out_dir, "Base_asr.tre")
    cafe_viz_done_flag = os.path.join(cafe_dir, "right_statistics_plots.pdf")

    if not args.force and os.path.exists(cafe5_done_flag) and os.path.exists(cafe_viz_done_flag):
        skip("[Step 10] CAFE5 gene family expansion/contraction analysis — already done, skipping")
    else:
        step_banner(10, "CAFE5 gene family expansion/contraction analysis")
        os.makedirs(cafe_dir, exist_ok=True)
        info("CAFE5 extracting input data and normalizing format...")
        clean_tree_file = os.path.join(cafe_dir, "mcmctree_clean.newick")
        with open(mcmc_figtree, 'r') as f:
            file_content = f.read()
        match = re.search(r'(?i)tree\s+[^=]+\s*=\s*(.+?;)', file_content, flags=re.DOTALL)
        if match:
            clean_newick = re.sub(r'\[.*?\]', '', match.group(1)).replace('\n', '').replace('\r', '').replace(' ', '')
            if rename_map:
                sorted_old = sorted(rename_map.keys(), key=len, reverse=True)
                for old_n in sorted_old:
                    clean_newick = clean_newick.replace(old_n, rename_map[old_n])
            with open(clean_tree_file, 'w') as f:
                f.write(clean_newick + "\n")

        # ★ If metadata is provided, prune the tree (keep representative genomes only)
        cafe_tree_file = clean_tree_file
        if rep_genomes_renamed:
            pruned_tree_file = os.path.join(cafe_dir, "mcmctree_clean_rep.newick")
            if not os.path.exists(pruned_tree_file) or args.force:
                prune_newick_tree(clean_tree_file, pruned_tree_file, rep_genomes_renamed)
            else:
                skip("CAFE5 tree pruning — results already exist, skipping")
            cafe_tree_file = pruned_tree_file
            info(f"CAFE5 will use the pruned tree: {os.path.basename(cafe_tree_file)}")

        raw_counts_file = os.path.join(latest_result_dir, "Orthogroups", "Orthogroups.GeneCount.tsv")
        cafe_counts_file = os.path.join(cafe_dir, "cafe5_gene_families.tsv")

        if args.force and os.path.exists(cafe_out_dir):
            shutil.rmtree(cafe_out_dir)

        if not args.force and os.path.exists(cafe5_done_flag):
            info("CAFE5 core computation already done, replotting missing visualization figures...")
        else:
            try:
                df_counts = pd.read_csv(raw_counts_file, sep='\t')
            except Exception as e:
                fail(f"Failed to read Orthogroups.GeneCount.tsv: {e}")
                df_counts = None

            if df_counts is not None:
                if 'Total' in df_counts.columns:
                    df_counts = df_counts.drop(columns=['Total'])
                if rename_map:
                    df_counts.rename(columns=rename_map, inplace=True)
                
                # ★ If metadata is provided, filter matrix columns (keep representative genomes only)
                if rep_genomes_renamed:
                    keep_cols = ['Orthogroup'] + [c for c in df_counts.columns if c in rep_genomes_renamed]
                    n_before = len(df_counts.columns) - 1
                    df_counts = df_counts[keep_cols]
                    n_after = len(df_counts.columns) - 1
                    info(f"CAFE5 matrix filtered: {n_before} columns → {n_after} columns (representative genomes only)")

                species_cols = [c for c in df_counts.columns if c != 'Orthogroup']
                min_species_threshold = max(2, int(round(len(species_cols) * args.cafe_min_fraction)))
                family_occurrence = df_counts[species_cols].gt(0).sum(axis=1)
                original_count = len(df_counts)
                df_counts = df_counts[family_occurrence >= min_species_threshold]
                filtered_count = original_count - len(df_counts)
                info(f"CAFE5 low-frequency family filtering: threshold set to >= {min_species_threshold} species. Filtered out {filtered_count} rare families, keeping {len(df_counts)} core families.")
                df_counts.rename(columns={'Orthogroup': 'Family ID'}, inplace=True)
                df_counts.insert(0, 'Desc', '(null)')
                df_counts.to_csv(cafe_counts_file, sep='\t', index=False)

                exe = "mamba" if shutil.which("mamba") else "conda"
                cafe_args = (f"-i {shlex.quote(cafe_counts_file)} -t {shlex.quote(cafe_tree_file)}"
                             f" -o {shlex.quote(cafe_out_dir)} --cores {threads}")
                full_cmd = f"{exe} run -n genome_wf cafe5 {cafe_args}"
                if not run_tool_with_spinner(full_cmd, "CAFE5 computation engine", GLOBAL_LOG_FILE, shell=True):
                        pass

        if os.path.exists(os.path.join(cafe_out_dir, "Base_asr.tre")):
            reverse_rename_map = {v: k for k, v in rename_map.items()} if rename_map else None
            # ★ Note that the possibly replaced cafe_tree_file is used here
            advanced_cafe_visualization(cafe_out_dir, cafe_tree_file, cafe_dir, input_dir, env_mgr=env_mgr, reverse_rename_map=reverse_rename_map)
    check_stop_at(10, args.stop_at)

    # ==================== 11. BAMM evolutionary rate analysis ====================
    bamm_done_check = os.path.join(output_dir, "11_bamm", "bamm_plots_1_rate_tree.pdf")
    if not args.force and os.path.exists(bamm_done_check):
        skip("[Step 11] BAMM — already done, skipping")
    elif os.path.exists(prodigal_dir):
        step_banner(11, "BAMM macroevolutionary rate analysis")
        bamm_dir, target_tree, trait_file = prepare_bamm_inputs(mcmc_figtree, output_dir, prodigal_dir, env_mgr=env_mgr)

        # ★ If metadata is provided, prune the tree and trait file used for BAMM input
        if rep_genomes_renamed and target_tree and trait_file:
            reverse_map = {v: k for k, v in rename_map.items()} if rename_map else {}
            rep_genomes_original = {reverse_map.get(g, g) for g in rep_genomes_renamed}

            pruned_bamm_tree = os.path.join(bamm_dir, "bamm_tree_rep.nwk")
            if not os.path.exists(pruned_bamm_tree) or args.force:
                n_kept = prune_newick_tree(target_tree, pruned_bamm_tree, rep_genomes_original)
                if n_kept < 3:
                    fail("Fewer than 3 genomes after BAMM pruning, skipping BAMM analysis")
                    skip("[Step 11] BAMM — insufficient samples after pruning")
                else:
                    target_tree = pruned_bamm_tree
                    info(f"BAMM will use the pruned tree: {os.path.basename(target_tree)}")
            else:
                target_tree = pruned_bamm_tree
                skip("BAMM tree pruning — results already exist")

            pruned_trait_file = os.path.join(bamm_dir, "bamm_traits_rep.txt")
            if not os.path.exists(pruned_trait_file) or args.force:
                trait_df = pd.read_csv(trait_file, sep='\t', header=None, names=['species', 'count'])
                trait_df = trait_df[trait_df['species'].isin(rep_genomes_original)]
                trait_df.to_csv(pruned_trait_file, sep='\t', header=False, index=False)
                ok(f"BAMM trait file filtered: {len(trait_df)} representative genomes")
                trait_file = pruned_trait_file
            else:
                trait_file = pruned_trait_file
                skip("BAMM trait file filtering — results already exist")

            ctl_file = os.path.join(bamm_dir, "bamm.ctl")
            if os.path.exists(ctl_file):
                with open(ctl_file, 'r') as f:
                    ctl_content = f.read()
                ctl_content = ctl_content.replace("bamm_tree.nwk", "bamm_tree_rep.nwk")
                ctl_content = ctl_content.replace("bamm_traits.txt", "bamm_traits_rep.txt")
                with open(ctl_file, 'w') as f:
                    f.write(ctl_content)

        # ★ Core change: MCMC check moved here so the visualization code always runs
        chain_file = os.path.join(bamm_dir, "mcmc_out.txt")
        event_file = os.path.join(bamm_dir, "event_data.txt")

        if not args.force and os.path.exists(chain_file) and os.path.exists(event_file):
            info("BAMM MCMC already finished, running visualization only...")
        else:
            chain_file, event_file = run_bamm(bamm_dir, threads, env_mgr=env_mgr)

        # ★ Visualization: run whether the MCMC just finished or already existed
        if chain_file and event_file:
            r_script = generate_bamm_r_script(bamm_dir, target_tree, event_file, trait_file, chain_file, os.path.join(bamm_dir, "bamm_plots"))
            info("Calling Rscript to generate visualization PDFs...")
            result = env_mgr.run_with_conda_run("genome_wf", f"Rscript {os.path.basename(r_script)}", cwd=bamm_dir, capture_output=True, text=True)
            if result.stdout:
                for line in result.stdout.strip().split('\n'):
                    line = line.strip()
                    if line and any(m in line for m in ['✔', '✖', '→', '⊘', '⚠']):
                        print(line)
            done("BAMM module all finished")
        else:
            fail("[Step 11] BAMM computation failed, skipping subsequent plotting")
    else:
        skip("[Step 11] BAMM — Prodigal directory not found, skipped")

    info(f"All raw software run logs saved to: {GLOBAL_LOG_FILE}")

    # ---------- Optional: chain the downstream analysis aggregation at the end ----------
    if args.run_analysis and not args.stop_at:
        awf = os.path.join(os.path.dirname(os.path.abspath(__file__)), "analysis_wf.py")
        if os.path.exists(awf):
            print()
            banner("🧩 Downstream analysis aggregation (analysis_wf --all, auto-discovers metadata and MAG)")
            subprocess.run([sys.executable, awf, "-r", output_dir, "--all"])
        else:
            fail("analysis_wf.py not found; cannot chain downstream analysis (both should be in the same directory)")

    ERRORS.report()
    print()
    print("=" * _W)
    if ERRORS.has_errors():
        print(f" ⚠ Pipeline finished with {len(ERRORS.errors)} issues to review")
    else:
        print(" 🎉 All omics analyses and evolutionary inference finished!")
    print("=" * _W)


if __name__ == "__main__":
    main()