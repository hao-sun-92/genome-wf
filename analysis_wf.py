#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# ============================================================================
#
#  analysis_wf.py — Master downstream-analysis driver for genome_wf.py pipeline results
#  =====================================================
#
#  [Positioning]
#    genome_wf.py handles the core pipeline from genome FASTA to annotation/tree
#    building/dating/gene-family dynamics; this script handles the **master orchestration
#    of downstream analysis and plotting**: scan the pipeline results directory, check each
#    analysis module's prerequisites and run on demand (built-ins execute directly, externals bridge-call existing python/R scripts; externals will gradually be parameterized in).
#
#  [Usage]
#    Check which analyses can run (executes nothing):
#      python analysis_wf.py -r <genome_wf results dir> --list
#
#    Run all currently available analysis modules:
#      python analysis_wf.py -r <results dir> --all
#
#    Run specific modules (multiple allowed):
#      python analysis_wf.py -r <results dir> -m inventory -m functional
#
#    With metadata (needed by functional-enrichment modules requiring main_metadata.csv):
#      python analysis_wf.py -r <results dir> --all --meta /path/main_metadata.csv
#
#  [Module list] (status: ready=wired in and runnable / pending=awaiting parameterized migration)
#    inventory              results-directory inventory and per-module availability report   ready (built-in)
#    versions               software version list software_versions.json   ready (built-in)
#    paper_tables           paper supplementary tables TableS1-S5          ready (built-in python version)
#    mcmctree_node_ages     authoritative node-age appendix table (R, shortest-HPD scope)   ready (bridged)
#    cafe_branch_table      CAFE5 branch-level expansion/contraction table (authoritative scope)   ready (built-in python version)
#    arg_matrix             ARG count-matrix summary                       ready (built-in python version)
#    arg_mechanism          ARG mechanism/drug-class parsing               ready (built-in python version)
#    functional             main functional-enrichment analysis (functional_analysis)  ready (bridged)
#    enrichment_legacy      KO/CAZy/COG/ARG Fisher enrichment (legacy)     ready (bridged)
#    summarize_functional   functional-enrichment recheck and integration report    ready (bridged)
#    ...R plotting and BAMM/tree figure/metadata construction modules       pending
#
#  [Dependencies]
#    python: pandas (needed by inventory); for bridged scripts' own dependencies see each script's header.
#    R:      Rscript and packages required by scripts awaiting migration (not involved until migrated).
#
# ============================================================================

import argparse
import glob
import json
import os
import shutil
import subprocess
import sys
import time

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


# ======================================================================
# Generic output utilities (consistent with genome_wf.py style)
# ======================================================================
def banner(title):
    print("\n" + "=" * 64)
    print(f"  {title}")
    print("=" * 64)


def ok(text):
    print(f"  ✔ {text}")


def fail(text):
    print(f"  ✖ {text}")


def info(text):
    print(f"  → {text}")


def skip(text):
    print(f"  ⊘ {text}")


# ======================================================================
# Module registry
# ---------------------------------------------------------------------
# Each module:
#   id         module identifier (used by --module)
#   name       display name
#   status     "ready" wired in / "pending" awaiting parameterized migration
#   required   prerequisite-input check: relative paths under the results directory
#              (use any=True when any one existing is enough; by default all must exist)
#   runner     execution function of a ready module (ctx, module) -> bool
#   note       additional notes (pending modules state migration key points)
# ======================================================================
MODULES = [
    # ---------- Built-in modules ----------
    {
        "id": "inventory",
        "name": "results-directory inventory and availability report",
        "status": "ready",
        "required": [],
        "runner": "run_inventory",
        "note": "built-in module, no prerequisites; outputs 90_analysis/inventory.json + inventory.csv",
    },
    {
        "id": "versions",
        "name": "software version list (software_versions.json, publication pipeline reproducibility record)",
        "status": "ready",
        "required": [],
        "runner": "run_versions",
        "note": "built-in module, no prerequisites; collects python packages / R packages / tool versions inside conda environments",
    },
    # ---------- Bridged modules (call existing python scripts) ----------
    {
        "id": "functional",
        "name": "main functional enrichment analysis v3.6 (KO/CAZy/COG/ARG/BGC, species-level main tests + within-genus Fisher)",
        "status": "ready",
        "required": ["04_eggnog", "05_rgi"],
        "runner": "run_functional_analysis",
        "extra_required_files": ["__meta__"],
        "note": "requires --meta main_metadata.csv (with Genome/Is_Rep/genus etc. columns)",
    },
    {
        "id": "enrichment_legacy",
        "name": "KO/CAZy/COG/ARG Fisher enrichment (early unified-framework version)",
        "status": "ready",
        "required": ["04_eggnog", "05_rgi"],
        "runner": "run_eggnog_rgi_analysis",
        "extra_required_files": ["__meta__"],
        "note": "partially overlaps with the functional module; choose as needed",
    },
    {
        "id": "summarize_functional",
        "name": "functional-enrichment recheck and integration report",
        "status": "ready",
        "required": ["main_metadata.csv"],
        "runner": "run_summarize_functional",
        "note": "depends on functional module outputs (results/90_analysis/functional/)",
    },
    # ---------- Modules awaiting migration (prerequisites recorded to ease gradual parameterized merge-in) ----------
    {
        "id": "fig_chronograms",
        "name": "R: dated-tree panel (fig_chronograms_cli.R; one results dir = one panel, for multi-genus panels call the R script directly with multiple genus=path)",
        "status": "ready",
        "required": ["09_mcmctree/FigTree.tre"],
        "runner": "run_fig_chronograms",
        "note": "depends on ggtree/patchwork/ape/scales; requires --meta metadata.tsv; validated on real data",
    },
    {
        "id": "fig_expansion_contraction",
        "name": "R: gene-family expansion/contraction scatter plot (fig_expansion_contraction_cli.R; for multi-genus merged figures call the R script directly with multiple genus=path)",
        "status": "ready",
        "required": ["10_cafe5/results/Base_change.tab"],
        "runner": "run_fig_expansion_contraction",
        "note": "depends on ggplot2/ggrepel; --mags provides MAG regex; validated on real data (gain/loss identical to authoritative rds)",
    },
    {
        "id": "fig_cafe_sig_heatmap",
        "name": "R: CAFE significant-family heatmap (3.fig_cafe_sig_heatmap.R)",
        "status": "pending",
        "required": ["10_cafe5/results/Base_change.tab", "04_eggnog"],
        "note": "needs Orthogroups file and metadata.tsv; pheatmap/dplyr",
    },
    {
        "id": "fig_bamm_nshifts",
        "name": "R: BAMM shift posterior distribution and diagnostics (4.fig_bamm_nshifts.R)",
        "status": "pending",
        "required": ["11_bamm/mcmc_out.txt", "11_bamm/event_data.txt"],
        "note": "BAMMtools/coda",
    },
    {
        "id": "fig_rho_sensitivity",
        "name": "R: node-age ρ sensitivity plot + summary table (fig_rho_sensitivity_cli.R)",
        "status": "ready",
        "required": ["09_mcmctree/sensitivity/sensitivity_wide.csv"],
        "runner": "run_fig_rho_sensitivity",
        "note": "depends only on ggplot2 (dplyr/tidyr reimplemented in base R); CSV written byte-level UTF-8; compared against authoritative summary table (only 1 column with a historical scope difference)",
    },
    {
        "id": "fig_rate_vs_time",
        "name": "R: branch duration vs substitution-rate scatter (6.fig_rate_vs_time.R)",
        "status": "pending",
        "required": ["09_mcmctree/branch_rates_tmp.csv"],
        "note": "patchwork; branch_rates_tmp.csv is produced by the genome_wf 09.2 module",
    },
    {
        "id": "cafe_branch_table",
        "name": "CAFE5 branch-level expansion/contraction table (cafe5_bamm_table.R authoritative scope, built-in python version)",
        "status": "ready",
        "required": ["10_cafe5/results/Base_report.cafe", "10_cafe5/results/Base_asr.tre"],
        "runner": "run_cafe_branch_table",
        "note": "N_expanded/contracted = report family counts, Copy gain/loss/delta = Base_asr.tre differences; --meta/--mags enhance labels",
    },
    {
        "id": "cafe5_bamm_table",
        "name": "R: CAFE5/BAMM results summary master table (cafe5_bamm_table.R, only the BAMM part awaits migration)",
        "status": "pending",
        "required": ["11_bamm/mcmc_out.txt"],
        "note": "branch-level table built in as cafe_branch_table; remaining: BAMM genus-level summary + per-tip table (BAMMtools)",
    },
    {
        "id": "mcmctree_node_ages",
        "name": "R: MCMCtree node-age appendix table (mcmctree_node_ages_cli.R)",
        "status": "ready",
        "required": ["09_mcmctree/mcmc.txt", "09_mcmctree/FigTree.tre"],
        "runner": "run_mcmctree_node_ages",
        "note": "ages = mcmc.txt posterior means, HPD = shortest interval; --meta/--outgroup optional enhancements",
    },
    {
        "id": "tree_pub_plot",
        "name": "R: publication-grade phylogenetic tree (main_tree.R / genus_tree.R)",
        "status": "pending",
        "required": ["08_iqtree"],
        "note": "needs treefile and metadata.tsv; treeio/ggtree",
    },
    {
        "id": "build_metadata",
        "name": "master metadata construction (build_main_metadata.py)",
        "status": "pending",
        "required": [],
        "note": "inputs are antiSMASH bgc_summary.csv + taxa_final.xlsx, project-specific; unify to generic column names when migrating",
    },
    {
        "id": "arg_matrix",
        "name": "ARG count-matrix summary (built-in port of extract_rgi_results.py)",
        "status": "ready",
        "required": ["05a_card_visualization/ARG_summary.csv"],
        "runner": "run_arg_matrix",
        "note": "per-genome copy/type statistics; --pairs genus=path,... produces a merged matrix for multiple genera; --mags flags MAGs",
    },
    {
        "id": "arg_mechanism",
        "name": "ARG resistance mechanism/drug-class parsing (built-in port of extract_rgi_mechanism.py)",
        "status": "ready",
        "required": ["05_rgi"],
        "runner": "run_arg_mechanism",
        "note": "parses 05_rgi/<genome>/<genome>.txt (Perfect/Strict); long table + mechanism/drug matrices + global comparison",
    },
    {
        "id": "resistance_candidates",
        "name": "candidate-gene resistance-mechanism summary (extract_resistance_mechanism.py)",
        "status": "pending",
        "required": [],
        "note": "depends on pipeline-external <MAG>_Functional_Candidates.csv / _Detailed_Stats.csv (outputs of an external candidate-gene analysis script); keep bridging the original script",
    },
    {
        "id": "paper_tables",
        "name": "paper supplementary tables TableS1-S5 (built-in python version)",
        "status": "ready",
        "required": ["09_mcmctree"],
        "runner": "run_paper_tables",
        "note": "S1 node ages/S2 expansion contraction/S3 BAMM rates/S4 convergence/S5 rho sensitivity; --mags specifies the MAG set",
    },
    {
        "id": "kegg_genus_mag",
        "name": "within-genus MAG C/N/S metabolism KO heatmap (kegg_genus_mag.py)",
        "status": "pending",
        "required": ["04_eggnog"],
        "note": "depends on genome_wf's METABOLISM_KO_GENES dict; can import genome_wf or copy the dict",
    },
    {
        "id": "collect_results",
        "name": "key results archiving (collect_mcmctree_results.py / collect_cafe_bamm.py)",
        "status": "pending",
        "required": ["09_mcmctree", "10_cafe5", "11_bamm"],
        "note": "currently needs a paths.json config; switch to scanning the results directory directly when migrating",
    },
]


# ======================================================================
# Prerequisite-input check
# ======================================================================
def check_required(results_dir, module):
    """Return (available, missing_list). Directories in required only need to exist."""
    missing = []
    for rel in module.get("required", []):
        path = os.path.join(results_dir, rel)
        if not os.path.exists(path):
            missing.append(rel)
    for rel in module.get("extra_required_files", []):
        if rel == "__meta__":
            continue  # meta is checked via ctx['meta']
        path = os.path.join(results_dir, rel)
        if not os.path.exists(path):
            missing.append(rel)
    return (len(missing) == 0), missing


def module_meta_ok(ctx, module):
    """Check whether the module requires --meta and whether it has been provided"""
    if "__meta__" in module.get("extra_required_files", []):
        return bool(ctx.get("meta") and os.path.exists(ctx["meta"]))
    return True


# ======================================================================
# Built-in module: inventory — results-directory inventory
# ======================================================================
STEP_DIRS = {
    "01_genome_quality": "genome quality assessment (CheckM2/barrnap/tRNAscan)",
    "02_prodigal": "protein-coding gene prediction",
    "03_fastani_comparem": "ANI/AAI computation",
    "04_eggnog": "EggNOG functional annotation",
    "04a_metabolism_cog": "metabolic-pathway heatmap and COG statistics",
    "04b_cazy": "CAZy analysis",
    "04c_kegg": "KEGG analysis",
    "04d_antismash": "antiSMASH BGC annotation",
    "05_rgi": "RGI resistance-gene annotation",
    "06_orthofinder": "OrthoFinder homolog clustering",
    "07_mafft": "MAFFT alignment",
    "08_iqtree": "IQ-TREE tree building",
    "09_mcmctree": "MCMCtree divergence dating",
    "10_cafe5": "CAFE5 gene-family dynamics",
    "11_bamm": "BAMM macroevolutionary rates",
    "90_analysis": "downstream analysis master output",
}


def run_versions(ctx, module):
    """Collect software_versions.json: python packages / R packages / tool versions inside conda environments.
    Reproducibility record of the publication pipeline (Phase 1 item 7). Mark the corresponding section unavailable when conda or R is missing."""
    out_dir = os.path.join(ctx["results"], "90_analysis")
    os.makedirs(out_dir, exist_ok=True)
    banner("versions — software version list")

    # PATH fallback: probe common install locations when conda is not on PATH in non-interactive shells (cron/CI/nohup)
    def _find_bin(name, env=None):
        found = shutil.which(name)
        if found:
            return found
        for d in (os.path.join(os.path.expanduser("~"), "miniforge3", "bin"),
                  os.path.join(os.path.expanduser("~"), "miniconda3", "bin"),
                  os.path.join(os.path.expanduser("~"), "anaconda3", "bin")):
            if env:
                cand = os.path.join(os.path.dirname(d), "envs", env, "bin", name)
            else:
                cand = os.path.join(d, name)
            if os.path.isfile(cand):
                return cand
        return None

    report = {"generated_at": time.strftime("%Y-%m-%d %H:%M:%S"), "python": {}, "r": {}, "conda_tools": {}}

    # ---- python + key packages
    report["python"]["executable"] = sys.executable
    report["python"]["version"] = sys.version.split()[0]
    for pkg in ("pandas", "numpy", "scipy", "matplotlib", "statsmodels",
                "biopython", "pypdf", "openpyxl"):
        try:
            import importlib
            mod = {"biopython": "Bio", "pypdf": "pypdf"}.get(pkg, pkg)
            m = importlib.import_module(mod)
            report["python"][pkg] = getattr(m, "__version__", "unknown")
        except ImportError:
            report["python"][pkg] = None

    # ---- R + packages (when Rscript is available; via PATH or the conda env genome_wf)
    rscript = shutil.which("Rscript") or _find_bin("Rscript", env="genome_wf")
    if rscript:
        try:
            res = subprocess.run([rscript, "-e",
                                  'cat(paste0("R_VERSION=", R.version.string)); cat("\\n"); '
                                  'ip <- installed.packages()[, "Version"]; '
                                  'for (p in c("ape","ggplot2","ggtree","dplyr","tidyr","patchwork","scales","ggrepel")) '
                                  'if (p %in% rownames(installed.packages())) cat(paste0(p, " ", ip[[p]]), "\\n")'],
                                 capture_output=True, text=True, timeout=120)
            for line in (res.stdout or "").splitlines():
                parts = line.strip().split()
                if line.startswith("R_VERSION="):
                    report["r"]["R"] = line.split("=", 1)[1]
                elif len(parts) >= 2:
                    report["r"][parts[0]] = parts[1]
        except Exception as e:
            report["r"]["error"] = str(e)
        ok(f"R version: {report['r'].get('R', 'detection failed')}" if report["r"] else "R detection failed")
    else:
        report["r"] = {"unavailable": "Rscript not found (PATH and conda env genome_wf)"}
        skip("Rscript unavailable; R section skipped")

    # ---- tool versions inside conda environments
    conda = shutil.which("mamba") or shutil.which("conda") or _find_bin("mamba") or _find_bin("conda")
    env_tools = {
        "genome_wf": ["prodigal", "mafft", "iqtree", "mcmctree", "cafe5", "fastANI",
                      "orthofinder", "comparem", "Rscript"],
        "genome_ov": ["checkm2"],
        "genome_egg": ["emapper.py"],
        "genome_rgi": ["rgi"],
        "genome_antismash": ["antismash"],
    }
    if conda:
        import re as _re
        ansi_re = _re.compile(r"\x1b\[[0-9;]*m")

        def _clean_version(raw):
            """Clean --version output: strip ANSI color codes; treat usage/error-like output as no clean version number"""
            raw = ansi_re.sub("", raw).strip()
            if not raw:
                return None
            low = raw.lower()
            if any(k in low for k in ("usage:", "unknown option", "unrecognized", "error")):
                return None
            return raw.splitlines()[0]

        for env, tools in env_tools.items():
            env_report = {}
            chk = subprocess.run([conda, "env", "list"], capture_output=True, text=True)
            env_exists = any(line.split()[0] == env for line in (chk.stdout or "").splitlines() if line.strip())
            if not env_exists:
                env_report["status"] = "environment does not exist"
            else:
                for t in tools:
                    ver = None
                    try:
                        res = subprocess.run([conda, "run", "-n", env, t, "--version"],
                                             capture_output=True, text=True, timeout=60)
                        ver = _clean_version((res.stdout or "") + (res.stderr or ""))
                    except Exception:
                        ver = None
                    if not ver:
                        # Old software (e.g. PAML mcmctree) has no --version: confirming the executable exists is enough
                        try:
                            r2 = subprocess.run([conda, "run", "-n", env, "bash", "-c",
                                                 f"command -v {t} >/dev/null 2>&1 && echo FOUND"],
                                                capture_output=True, text=True, timeout=60)
                            if "FOUND" in (r2.stdout or ""):
                                ver = "installed (no clean --version output)"
                        except Exception:
                            pass
                    env_report[t] = ver
            report["conda_tools"][env] = env_report
        ok("conda environment tool versions probed")
    else:
        report["conda_tools"] = {"unavailable": "conda/mamba not detected"}
        skip("conda/mamba not detected; tool-version section skipped")

    out_json = os.path.join(out_dir, "software_versions.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)
    ok(f"Software version list saved: {out_json}")
    return True


def run_inventory(ctx, module):
    results_dir = ctx["results"]
    out_dir = os.path.join(results_dir, "90_analysis")
    os.makedirs(out_dir, exist_ok=True)

    banner("inventory — results-directory inventory")
    inventory = {"generated_at": time.strftime("%Y-%m-%d %H:%M:%S"),
                 "results_dir": results_dir, "steps": {}, "modules": {}}

    rows = []
    for d, desc in STEP_DIRS.items():
        path = os.path.join(results_dir, d)
        n_files = sum(len(files) for _, _, files in os.walk(path)) if os.path.isdir(path) else 0
        inventory["steps"][d] = {"exists": os.path.isdir(path), "n_files": n_files, "desc": desc}
        rows.append({"Item": d, "Type": "pipeline step directory", "Exists": os.path.isdir(path),
                     "N_Files": n_files, "Desc": desc})

    for m in MODULES:
        avail, missing = check_required(results_dir, m)
        meta_ok = module_meta_ok(ctx, m)
        runnable = (m["status"] == "ready") and avail and meta_ok
        inventory["modules"][m["id"]] = {
            "name": m["name"], "status": m["status"], "available": avail,
            "runnable": runnable, "missing": missing,
        }
        state = "runnable" if runnable else ("awaiting migration" if m["status"] == "pending" else "missing prerequisites")
        rows.append({"Item": m["id"], "Type": "analysis module", "Exists": runnable,
                     "N_Files": 0, "Desc": f"{m['name']} [{state}]"
                     + (f" missing: {', '.join(missing)}" if missing else "")})

    out_json = os.path.join(out_dir, "inventory.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(inventory, f, ensure_ascii=False, indent=2)

    try:
        import pandas as pd
        out_csv = os.path.join(out_dir, "inventory.csv")
        pd.DataFrame(rows).to_csv(out_csv, index=False, encoding="utf-8-sig")
        ok(f"Inventory report saved: {out_csv}")
    except ImportError:
        skip("pandas not installed; only the JSON inventory report is written")
    ok(f"Inventory report saved: {out_json}")

    info("Module availability overview:")
    for m in MODULES:
        avail, missing = check_required(results_dir, m)
        meta_ok = module_meta_ok(ctx, m)
        if m["status"] == "ready":
            if avail and meta_ok:
                ok(f"  {m['id']:<26} runnable")
            else:
                miss = ", ".join(missing) if missing else "missing --meta metadata"
                fail(f"  {m['id']:<26} missing prerequisites: {miss}")
        else:
            skip(f"  {m['id']:<26} awaiting migration — {m['note']}")
    return True


# ======================================================================
# Bridged modules: call existing scripts
# ======================================================================
def run_python_script(script_name, args, ctx):
    """Call a python script in this script's directory, forwarding output in real time"""
    script_path = os.path.join(ctx["scripts_dir"], script_name)
    if not os.path.exists(script_path):
        fail(f"Script not found: {script_path}")
        return False
    cmd = [sys.executable, script_path] + args
    info(f"Running: {' '.join(cmd)}")
    try:
        result = subprocess.run(cmd)
        if result.returncode == 0:
            ok(f"{script_name} finished")
            return True
        fail(f"{script_name} exit code {result.returncode}")
        return False
    except Exception as e:
        fail(f"{script_name} run error: {e}")
        return False


def run_functional_analysis(ctx, module):
    # Write outputs uniformly to 90_analysis/functional, avoiding overwriting the upstream pipeline's authoritative analysis_and_plot/ results
    out_dir = os.path.join(ctx["results"], "90_analysis", "functional")
    args = ["--eggnog-dir", os.path.join(ctx["results"], "04_eggnog"),
            "--rgi-dir", os.path.join(ctx["results"], "05_rgi"),
            "--outdir", out_dir,
            "--meta", ctx["meta"],
            "--threads", str(ctx["threads"])]
    return run_python_script("functional_analysis.py", args, ctx)


def run_eggnog_rgi_analysis(ctx, module):
    out_dir = os.path.join(ctx["results"], "90_analysis", "enrichment_legacy")
    args = ["--eggnog-dir", os.path.join(ctx["results"], "04_eggnog"),
            "--rgi-dir", os.path.join(ctx["results"], "05_rgi"),
            "--outdir", out_dir,
            "--meta", ctx["meta"],
            "--threads", str(ctx["threads"])]
    return run_python_script("eggnog_rgi_analysis.py", args, ctx)


def run_summarize_functional(ctx, module):
    args = ["--base", ctx["results"],
            "--fdir", os.path.join(ctx["results"], "90_analysis", "functional"),
            "--out", os.path.join(ctx["results"], "90_analysis", "functional_summary")]
    return run_python_script("summarize_functional_results.py", args, ctx)


def run_mcmctree_node_ages(ctx, module):
    """Bridge-call the parameterized R script mcmctree_node_ages_cli.R"""
    rscript = shutil.which("Rscript")
    if not rscript:
        fail("Rscript not found. Please install R and ensure Rscript is on PATH, or provide it via a conda environment.")
        return False
    script_path = os.path.join(ctx["scripts_dir"], "mcmctree_node_ages_cli.R")
    if not os.path.exists(script_path):
        fail(f"Script not found: {script_path}")
        return False
    out_dir = os.path.join(ctx["results"], "90_analysis")
    cmd = [rscript, script_path, "--results", ctx["results"], "--outdir", out_dir]
    if ctx.get("meta"):
        cmd += ["--meta", ctx["meta"]]
    if ctx.get("outgroup"):
        cmd += ["--outgroup", ctx["outgroup"]]
    if ctx.get("name"):
        cmd += ["--project", ctx["name"]]
    info(f"Running: {' '.join(cmd)}")
    try:
        result = subprocess.run(cmd)
        if result.returncode == 0:
            ok("mcmctree_node_ages_cli.R finished")
            return True
        fail(f"Rscript exit code {result.returncode}")
        return False
    except Exception as e:
        fail(f"Rscript run error: {e}")
        return False


def _rscript_or_fail():
    rscript = shutil.which("Rscript")
    if not rscript:
        fail("Rscript not found. Please install R and ensure Rscript is on PATH, or provide it via a conda environment.")
    return rscript


def run_fig_rho_sensitivity(ctx, module):
    """Bridge-call fig_rho_sensitivity_cli.R (single results directory)."""
    rscript = _rscript_or_fail()
    if not rscript:
        return False
    script_path = os.path.join(ctx["scripts_dir"], "fig_rho_sensitivity_cli.R")
    if not os.path.exists(script_path):
        fail(f"Script not found: {script_path}")
        return False
    genus = ctx.get("name") or os.path.basename(os.path.normpath(ctx["results"]))
    cmd = [rscript, script_path, "--results", ctx["results"],
           "--genus", genus, "--outdir", os.path.join(ctx["results"], "90_analysis", "rho_sensitivity")]
    info(f"Running: {' '.join(cmd)}")
    result = subprocess.run(cmd)
    if result.returncode == 0:
        ok(f"fig_rho_sensitivity finished ({genus})")
        return True
    fail(f"Rscript exit code {result.returncode}")
    return False


def run_fig_expansion_contraction(ctx, module):
    """Bridge-call fig_expansion_contraction_cli.R (single results dir = single genus; for multi-genus merged figures call the R script directly with genus-pairs)."""
    rscript = _rscript_or_fail()
    if not rscript:
        return False
    script_path = os.path.join(ctx["scripts_dir"], "fig_expansion_contraction_cli.R")
    if not os.path.exists(script_path):
        fail(f"Script not found: {script_path}")
        return False
    genus = ctx.get("name") or os.path.basename(os.path.normpath(ctx["results"]))
    pairs = f"{genus}={ctx['results']}"
    cmd = [rscript, script_path, "--genus-pairs", pairs,
           "--outdir", os.path.join(ctx["results"], "90_analysis")]
    if ctx.get("mags"):
        cmd += ["--mag-pattern", "|".join(ctx["mags"])]
    info(f"Running: {' '.join(cmd)}")
    result = subprocess.run(cmd)
    if result.returncode == 0:
        ok(f"fig_expansion_contraction finished ({genus})")
        return True
    fail(f"Rscript exit code {result.returncode}")
    return False


def run_fig_chronograms(ctx, module):
    """Bridge-call fig_chronograms_cli.R (single results dir = single panel; for multi-genus panels call the R script directly with genus-pairs)."""
    rscript = _rscript_or_fail()
    if not rscript:
        return False
    script_path = os.path.join(ctx["scripts_dir"], "fig_chronograms_cli.R")
    if not os.path.exists(script_path):
        fail(f"Script not found: {script_path}")
        return False
    if not ctx.get("meta"):
        fail("fig_chronograms requires --meta metadata.tsv (with Abbreviation/Genus/Species name/Revised strain ID/Group columns)")
        return False
    genus = ctx.get("name") or os.path.basename(os.path.normpath(ctx["results"]))
    pairs = f"{genus}={ctx['results']}"
    cmd = [rscript, script_path, "--genus-pairs", pairs, "--meta", ctx["meta"],
           "--outdir", os.path.join(ctx["results"], "90_analysis")]
    info(f"Running: {' '.join(cmd)}")
    result = subprocess.run(cmd)
    if result.returncode == 0:
        ok(f"fig_chronograms finished ({genus})")
        return True
    fail(f"Rscript exit code {result.returncode}")
    return False


def strip_num_prefix(name):
    """Strip the 'NN_' numeric prefix from a genome name, restoring the original name (consistent with extract_rgi_*.py)"""
    s = str(name).strip()
    if "_" in s:
        head, rest = s.split("_", 1)
        if head.isdigit():
            return rest
    return s


def build_cafe_branch_table(results_dir, genus, meta_path="", mag_set=()):
    """CAFE5 branch-level expansion/contraction table (port of the cafe5_bamm_table.R authoritative scope).

    N_expanded / N_contracted come from the Expansion / Decrease rows of Base_report.cafe
    (families that expanded/contracted); Copy_gain / Copy_loss / Copy_delta come from
    per-branch differences of whole-family copy numbers in Base_asr.tre (vs parent).
    Tip labels use metadata.tsv Genus + species epithet + strain ID (MAG rows get " *");
    fall back to the abbreviated name when metadata is missing.
    Returns a DataFrame (with root_families / asr_bad_lines / n_families attributes); None when prerequisites missing or parsing fails.
    """
    import re
    import numpy as np
    import pandas as pd

    cafe_dir = os.path.join(results_dir, "10_cafe5", "results")
    report = os.path.join(cafe_dir, "Base_report.cafe")
    asr = os.path.join(cafe_dir, "Base_asr.tre")
    if not (os.path.exists(report) and os.path.exists(asr)):
        return None

    lines = [l.rstrip("\r\n") for l in open(report, encoding="utf-8", errors="replace")]
    try:
        pairs_line = next(l for l in lines if l.startswith("# Output format"))
        exp_line = next(l for l in lines if l.startswith("Expansion"))
        dec_line = next(l for l in lines if l.startswith("Decrease"))
        ids_line = next(l for l in lines if l.startswith("# IDs of nodes:"))
    except StopIteration:
        return None

    pairs = [(int(a), int(b)) for a, b in re.findall(r"\((\d+),(\d+)\)", pairs_line)]

    def _tups(line):
        return [(float(a), float(b)) for a, b in
                re.findall(r"\((-?[0-9.eE+-]+),(-?[0-9.eE+-]+)\)", line)]

    def _val_at(tups, cid):
        for k, (a, b) in enumerate(pairs):
            if cid == a:
                return tups[k][0]
            if cid == b:
                return tups[k][1]
        return None

    exp_t, dec_t = _tups(exp_line), _tups(dec_line)

    tips_meta = re.findall(r"(\d+)_([A-Za-z0-9.\-_]+)<(\d+)>", ids_line)
    ntip = len(tips_meta)
    if ntip == 0 or len(pairs) != ntip - 1:
        return None
    tip_abr = {int(t[2]): t[1] for t in tips_meta}

    # Base_asr.tre -> family × node copy-number matrix
    al = [l.strip() for l in open(asr, encoding="utf-8", errors="replace")]
    al = [l for l in al if l.lower().startswith("tree")]
    tip_re = re.compile(r"\d{2}_[^:<]*<(\d+)>\*?_(\d+):")
    int_re = re.compile(r"\)<(\d+)>\*?_(\d+)")
    n_nodes = 2 * ntip - 1
    M = np.zeros((len(al), n_nodes), dtype=np.int64)
    bad = 0
    for i, line in enumerate(al):
        p = line.find("(")
        nw = line[p:] if p >= 0 else line
        tids = {int(a): int(b) for a, b in tip_re.findall(nw)}
        iids = {int(a): int(b) for a, b in int_re.findall(nw)}
        if (len(tids) != ntip or set(tids) != set(range(1, ntip + 1))
                or len(iids) != ntip - 1 or set(iids) != set(range(ntip + 1, n_nodes + 1))):
            bad += 1
            continue
        for nid, c in {**tids, **iids}.items():
            M[i, nid - 1] = c

    # Parent mapping: the parent of the two children of pair k = ntip + k (1-based)
    parent = [0] * (n_nodes + 1)
    for k, (a, b) in enumerate(pairs, start=1):
        parent[a] = ntip + k
        parent[b] = ntip + k

    # metadata -> Fig labels (Genus species epithet strain ID, MAGs get " *")
    fig_by_abr = {}
    if meta_path and os.path.exists(meta_path):
        sep = "\t" if meta_path.lower().endswith((".tsv", ".txt")) else ","
        try:
            meta = pd.read_csv(meta_path, sep=sep, dtype=str).fillna("")
        except Exception:
            meta = None
        if meta is not None and "Abbreviation" in meta.columns:
            sp_col = "Species name" if "Species name" in meta.columns else "Species_name"
            for _, r in meta.iterrows():
                sp = str(r.get(sp_col, ""))
                parts = sp.split(None, 1)
                rest = parts[1] if len(parts) > 1 else sp
                g = str(r.get("Genus", "")) or genus
                lab = f"{g} {rest} {r.get('Revised strain ID', '')}".strip()
                if "MAG" in str(r.get("Group", "")):
                    lab += " *"
                fig_by_abr[str(r["Abbreviation"])] = lab

    mag_set = set(mag_set or [])
    fam_n = (M > 0).sum(axis=0)
    rows = []
    for nd in range(1, n_nodes + 1):
        abr = tip_abr.get(nd)
        lab = (fig_by_abr.get(abr) or abr) if nd <= ntip else f"internal_{nd}"
        p = parent[nd]
        if p > 0:
            dvec = M[:, nd - 1] - M[:, p - 1]
            copy_gain, copy_loss = int(np.maximum(dvec, 0).sum()), int(np.minimum(dvec, 0).sum())
            copy_delta = int(dvec.sum())
        else:
            copy_gain = copy_loss = copy_delta = "NA"   # root node has no parent branch (consistent with R write.csv NA)
        ne, nc = _val_at(exp_t, nd), _val_at(dec_t, nd)
        rows.append({
            "Genus": genus, "Caf_node": nd,
            "Type": "tip" if nd <= ntip else "internal",
            "Label": lab,
            "N_families": int(fam_n[nd - 1]),
            "N_expanded": int(ne) if ne is not None else "NA",
            "N_contracted": int(nc) if nc is not None else "NA",
            "Copy_gain": copy_gain, "Copy_loss": copy_loss, "Copy_delta": copy_delta,
            "Is_seagrass_MAG": "yes" if (nd <= ntip and abr in mag_set) else "",
        })
    df = pd.DataFrame(rows)
    df.attrs["root_families"] = int((M[:, ntip] > 0).sum())
    df.attrs["asr_bad_lines"] = bad
    df.attrs["n_families"] = len(al)
    return df


def run_paper_tables(ctx, module):
    """Built-in ported paper-supplementary-table generator (from make_paper_tables.py, generalized to a single results directory).

    S1 node ages (FigTree.tre HPD annotation parsing), S2 branch expansion/contraction,
    S3 BAMM node rates, S4 convergence diagnostics, S5 rho sensitivity; also prints root gene copies.
    Each table is independently optional: when its inputs are missing, that table is skipped without affecting the rest.
    """
    import re
    import pandas as pd

    results_dir = ctx["results"]
    out_dir = os.path.join(results_dir, "90_analysis", "paper_tables")
    os.makedirs(out_dir, exist_ok=True)
    genus = ctx.get("name") or os.path.basename(results_dir.rstrip("/\\"))
    mag_set = set(ctx.get("mags") or [])
    n_tables = 0

    def rd(rel, **kw):
        """Read a file at a relative path under results (glob first hit); returns None if missing"""
        fs = glob.glob(os.path.join(results_dir, rel))
        return pd.read_csv(fs[0], **kw) if fs else None

    banner(f"paper_tables — paper supplementary tables (Genus column = {genus})")

    # ---------- S1: all node ages ----------
    # Authoritative scope = mcmc.txt posterior means of each t_ column + FigTree.tre shortest HPD intervals
    # (computed by the validated mcmctree_node_ages_cli.R, field-identical to the original mcmctree_table_node_ages.R).
    # Without Rscript, fall back to a FigTree.tre HPD midpoint approximation (age=(lo+hi)/2), noting the scope difference.
    # Note: the original make_paper_tables.py used branch lengths as an age approximation, losing the root node and distorting values; deprecated.
    figtree = os.path.join(results_dir, "09_mcmctree", "FigTree.tre")
    mcmc_txt = os.path.join(results_dir, "09_mcmctree", "mcmc.txt")
    s1_done = False
    if os.path.exists(figtree) and os.path.exists(mcmc_txt):
        rscript = shutil.which("Rscript")
        cli_path = os.path.join(ctx["scripts_dir"], "mcmctree_node_ages_cli.R")
        if rscript and os.path.exists(cli_path):
            cmd = [rscript, cli_path, "--results", results_dir, "--outdir", out_dir,
                   "--project", genus]
            if ctx.get("meta"):
                cmd += ["--meta", ctx["meta"]]
            if ctx.get("outgroup"):
                cmd += ["--outgroup", ctx["outgroup"]]
            info("S1 running authoritative scope: " + " ".join(cmd))
            res = subprocess.run(cmd, capture_output=True, text=True)
            na_csv = os.path.join(out_dir, "node_ages.csv")
            if res.returncode == 0 and os.path.exists(na_csv):
                na = pd.read_csv(na_csv, dtype=str)   # keep R's numeric formatting as-is, avoiding 1684 -> 1684.0
                na.to_csv(os.path.join(out_dir, "TableS1_node_ages.tsv"), sep="\t", index=False)
                ok(f"TableS1_node_ages.tsv ({len(na)} rows, mcmc.txt posterior-mean scope, "
                   f"from mcmctree_node_ages_cli.R)")
                n_tables += 1
                s1_done = True
            else:
                tail = (res.stderr or res.stdout or "").strip().splitlines()[-3:]
                fail("mcmctree_node_ages_cli.R failed; S1 will fall back to the HPD midpoint approximation."
                     "R output tail: " + " | ".join(tail))
        elif not rscript:
            fail("Rscript not found; S1 will fall back to the HPD midpoint approximation (install R or add Rscript to PATH)")
    if not s1_done and os.path.exists(figtree):
        if not os.path.exists(mcmc_txt):
            info("Missing 09_mcmctree/mcmc.txt; only FigTree.tre HPD midpoint ages can be approximated")
        txt = re.sub(r"\s+", "", open(figtree).read())
        i1, i2 = txt.find("("), txt.find(";", txt.find("("))
        s = txt[i1:i2] if 0 <= i1 < i2 else ""
        rows = []
        if s:
            for b in re.findall(r"\[&[^\]]*\]", s):
                lo = hi = None
                m = re.search(r"95%HPD=\{([-0-9.eE+]+),([-0-9.eE+]+)\}", b)
                if m:
                    lo, hi = float(m.group(1)), float(m.group(2))
                if lo is None:
                    continue          # skip annotation blocks without HPD (e.g. rate)
                rows.append({"Genus": genus, "Node_index": len(rows) + 1,
                             "Age_Mean": round((lo + hi) / 2 * 100, 1),
                             "HPD_low": round(lo * 100, 1), "HPD_high": round(hi * 100, 1)})
        if rows:
            out_csv = os.path.join(out_dir, "TableS1_node_ages.tsv")
            pd.DataFrame(rows).to_csv(out_csv, sep="\t", index=False)
            ok(f"TableS1_node_ages.tsv ({len(rows)} nodes, HPD midpoint approximation scope)")
            n_tables += 1
        else:
            fail("No 95%HPD annotations parsed from FigTree.tre; TableS1 not generated")
    elif not s1_done:
        skip("Missing 09_mcmctree/FigTree.tre; TableS1 skipped")

    # ---------- S2: branch-level expansion/contraction ----------
    # Input priority:
    #   (1) 10_cafe5/results/branch_events.tsv   (legacy manual file, may exist in historical projects)
    #   (2) 10_cafe5/branch_events_data.tsv      (genome_wf Step 6 visualization export)
    #   (3) Base_report.cafe + Base_asr.tre authoritative derivation (cafe5_bamm_table.R scope, python port)
    x = rd(os.path.join("10_cafe5", "results", "branch_events.tsv"), sep="\t")
    if x is not None and "child_node" in x.columns:
        x.insert(0, "Genus", genus)
        x["Branch_type"] = ["internal" if str(c).startswith("node_") else "tip"
                            for c in x["child_node"]]
        x["Is_seagrass_MAG"] = ["yes" if c in mag_set else "" for c in x["child_node"]]
        x.to_csv(os.path.join(out_dir, "TableS2_branch_expansion_contraction.tsv"),
                 sep="\t", index=False)
        ok(f"TableS2_branch_expansion_contraction.tsv ({len(x)} rows, source: branch_events.tsv)")
        n_tables += 1
    else:
        x = rd(os.path.join("10_cafe5", "branch_events_data.tsv"), sep="\t")
        if x is not None and {"child_node", "gain", "loss"}.issubset(x.columns):
            x.insert(0, "Genus", genus)
            x["Branch_type"] = ["internal" if str(c).startswith("node_") else "tip"
                                for c in x["child_node"]]
            x["Is_seagrass_MAG"] = ["yes" if c in mag_set else "" for c in x["child_node"]]
            x.to_csv(os.path.join(out_dir, "TableS2_branch_expansion_contraction.tsv"),
                     sep="\t", index=False)
            ok(f"TableS2_branch_expansion_contraction.tsv ({len(x)} rows, "
               f"source: 10_cafe5/branch_events_data.tsv)")
            n_tables += 1
        else:
            bt = build_cafe_branch_table(results_dir, genus, ctx.get("meta", ""), mag_set)
            if bt is not None:
                bt.to_csv(os.path.join(out_dir, "TableS2_branch_expansion_contraction.tsv"),
                          sep="\t", index=False)
                ok(f"TableS2_branch_expansion_contraction.tsv ({len(bt)} rows, "
                   f"source: Base_report.cafe + Base_asr.tre authoritative derivation; "
                   f"ASR families {bt.attrs['n_families']}, bad lines {bt.attrs['asr_bad_lines']}, "
                   f"root families {bt.attrs['root_families']})")
                n_tables += 1
            else:
                skip("Missing branch_events.tsv / branch_events_data.tsv / "
                     "Base_report.cafe+Base_asr.tre; TableS2 skipped")

    # ---------- S3: BAMM node rates ----------
    x = rd(os.path.join("11_bamm", "node_rates_summary.tsv"), sep="\t")
    if x is not None:
        x.insert(0, "Genus", genus)
        x.to_csv(os.path.join(out_dir, "TableS3_bamm_node_rates.tsv"),
                 sep="\t", index=False)
        ok(f"TableS3_bamm_node_rates.tsv ({len(x)} rows)")
        n_tables += 1
    else:
        skip("Missing 11_bamm/node_rates_summary.tsv; TableS3 skipped")

    # ---------- S4: convergence diagnostics ----------
    x = rd(os.path.join("09_mcmctree", "convergence", "convergence_summary.csv"))
    if x is not None:
        x.insert(0, "Genus", genus)
        x.to_csv(os.path.join(out_dir, "TableS4_convergence.tsv"), sep="\t", index=False)
        extra = ""
        if {"R_hat", "Min_ESS", "Status"}.issubset(x.columns):
            extra = (f", R̂ max = {x['R_hat'].max():.4f}, "
                     f"ESS min = {x['Min_ESS'].min():.0f}, "
                     f"warnings = {(x['Status'] == 'WARNING').sum()}")
        ok(f"TableS4_convergence.tsv ({len(x)} rows){extra}")
        n_tables += 1
    else:
        skip("Missing 09_mcmctree/convergence/convergence_summary.csv; TableS4 skipped")

    # ---------- S5: rho sensitivity long table ----------
    x = rd(os.path.join("09_mcmctree", "sensitivity", "sensitivity_long.csv"))
    if x is not None:
        x.insert(0, "Genus", genus)
        x.to_csv(os.path.join(out_dir, "TableS5_rho_sensitivity.tsv"),
                 sep="\t", index=False)
        ok(f"TableS5_rho_sensitivity.tsv ({len(x)} rows)")
        n_tables += 1
    else:
        skip("Missing 09_mcmctree/sensitivity/sensitivity_long.csv; TableS5 skipped")

    # ---------- root gene copies (printed) ----------
    cnt = rd(os.path.join("10_cafe5", "results", "Base_count.tab"), sep="\t", index_col=0)
    if cnt is not None:
        root_cols = [c for c in cnt.columns if re.fullmatch(r"<\d+>", str(c))]
        if root_cols:
            info(f"root gene copies = {int(cnt[root_cols[-1]].sum())}")
        else:
            skip("No <N>-style root node column recognized in Base_count.tab")
    else:
        skip("Missing 10_cafe5/results/Base_count.tab; root gene copies not computed")

    if n_tables == 0:
        fail("No supplementary tables generated (all prerequisites missing)")
        return False
    ok(f"Generated {n_tables} supplementary tables -> {out_dir}")
    return True


def run_cafe_branch_table(ctx, module):
    """Built-in CAFE5 branch-level expansion/contraction table (python port of the cafe5_bamm_table.R authoritative scope).

    Outputs TableS_CAFE5_branches.csv: per node, family counts / expanded-contracted family
    counts / whole-family copy gain/loss/delta; tip labels come from metadata (MAGs get " *").
    """
    import pandas as pd

    results_dir = ctx["results"]
    out_dir = os.path.join(results_dir, "90_analysis", "cafe_branch_table")
    os.makedirs(out_dir, exist_ok=True)
    genus = ctx.get("name") or os.path.basename(results_dir.rstrip("/\\"))

    banner("cafe_branch_table — CAFE5 branch-level expansion/contraction table (authoritative scope)")
    df = build_cafe_branch_table(results_dir, genus, ctx.get("meta", ""),
                                 set(ctx.get("mags") or []))
    if df is None:
        fail("Missing 10_cafe5/results/Base_report.cafe or Base_asr.tre; module skipped")
        return False
    out_csv = os.path.join(out_dir, "TableS_CAFE5_branches.csv")
    df.to_csv(out_csv, index=False)
    ok(f"{out_csv} ({len(df)} rows)")
    info(f"ASR families = {df.attrs['n_families']}, parse-bad lines = {df.attrs['asr_bad_lines']}, "
         f"root node families = {df.attrs['root_families']} (can be reconciled with the earlier root_fam constant)")
    return True


# --- ARG analysis (built-in port of extract_rgi_results.py / extract_rgi_mechanism.py) ---

KNOWN_CALIBRATION_TAXA = [
    "Pseudomonas aeruginosa", "Shewanella oneidensis", "Vibrio cholerae",
    "Allochromatium vinosum", "Marichromatium purpuratum", "Gloeobacter",
]


def _arg_jobs(ctx):
    """Return [(genus, results dir)]: --pairs multi-genus mode takes priority, otherwise single-directory mode."""
    jobs = []
    if ctx.get("pairs"):
        for g, p in ctx["pairs"].items():
            jobs.append((g, p))
    else:
        g = ctx.get("name") or os.path.basename(ctx["results"].rstrip("/\\"))
        jobs.append((g, ctx["results"]))
    return jobs


def run_arg_matrix(ctx, module):
    """RGI/CARD ARG count-matrix summary (port of extract_rgi_results.py).

    Input 05a_card_visualization/ARG_summary.csv (genome_wf Step 55 output).
    Outputs: ARG_per_genome_summary.csv (per genus); with multiple genera (--pairs), additionally
    ARG_combined_matrix.csv (cross-genus merged, MAG rows first, sorted by total copies descending).
    """
    import pandas as pd

    out_dir = os.path.join(ctx["results"], "90_analysis", "arg")
    os.makedirs(out_dir, exist_ok=True)
    mag_set = set(ctx.get("mags") or [])

    banner("arg_matrix — ARG count-matrix summary (ARG_summary.csv)")
    matrices = {}
    for g, root in _arg_jobs(ctx):
        path = os.path.join(root, "05a_card_visualization", "ARG_summary.csv")
        if not os.path.exists(path):
            fail(f"{g}: missing {path}")
            continue
        df = pd.read_csv(path, index_col=0)
        df.index = [strip_num_prefix(i) for i in df.index]
        df = df[~df.index.duplicated(keep="first")]
        matrices[g] = df
        ok(f"{g}: {df.shape[0]} genomes × {df.shape[1]} ARG types, total copies {int(df.values.sum())}")
    if not matrices:
        return False

    rows = []
    for g, df in matrices.items():
        for genome, row in df.iterrows():
            rows.append({
                "Genus": g, "Genome": genome,
                "Group": "Seagrass_MAG" if strip_num_prefix(genome) in mag_set else "Reference",
                "ARG_Copy_Number": int(row.sum()),
                "ARG_Types": int((row > 0).sum()),
            })
    sum_df = pd.DataFrame(rows).sort_values(
        ["Genus", "Group", "ARG_Copy_Number"], ascending=[True, True, False])
    sum_df.to_csv(os.path.join(out_dir, "ARG_per_genome_summary.csv"), index=False)
    ok(f"ARG_per_genome_summary.csv ({len(sum_df)} rows)")

    if len(matrices) > 1:
        all_mat = pd.concat(matrices.values(), axis=0).fillna(0)
        all_mat = all_mat.groupby(level=0).max()
        all_mat = all_mat[all_mat.sum(axis=0).sort_values(ascending=False).index]
        all_mat["_grp"] = [0 if strip_num_prefix(i) in mag_set else 1 for i in all_mat.index]
        all_mat = all_mat.sort_values("_grp").drop(columns="_grp")
        all_mat.index.name = "Genome"
        all_mat.to_csv(os.path.join(out_dir, "ARG_combined_matrix.csv"))
        ok(f"ARG_combined_matrix.csv ({all_mat.shape[0]} genomes × {all_mat.shape[1]} ARGs, "
           f"{len(matrices)} genera merged)")
    return True


def run_arg_mechanism(ctx, module):
    """Parse raw RGI output: ARG long table + resistance-mechanism/drug-class matrices (port of extract_rgi_mechanism.py).

    Input 05_rgi/<genome>/<genome>.txt (genome_wf Step 5 output, Perfect/Strict taken).
    Outputs: ARG_detail_long.csv; mechanism/drug-class matrices for seagrass MAGs; global mechanism comparison.
    """
    import glob as _glob
    import pandas as pd

    out_dir = os.path.join(ctx["results"], "90_analysis", "arg")
    os.makedirs(out_dir, exist_ok=True)
    mag_set = set(ctx.get("mags") or [])

    banner("arg_mechanism — raw RGI output parsing (Perfect/Strict)")
    records = []
    for g, root in _arg_jobs(ctx):
        rgi_root = os.path.join(root, "05_rgi")
        txts = sorted(_glob.glob(os.path.join(rgi_root, "*", "*.txt")))
        n_ok = 0
        for txt in txts:
            genome = strip_num_prefix(os.path.basename(os.path.dirname(txt)))
            try:
                df = pd.read_csv(txt, sep="\t", dtype=str, na_values=["", "n/a"])
            except Exception:
                continue
            if "Best_Hit_ARO" not in df.columns:
                continue                       # not RGI output
            n_ok += 1
            if "Cut_Off" in df.columns:
                df = df[df["Cut_Off"].isin(["Perfect", "Strict"])]
            if df.empty:
                continue
            is_mag = genome in mag_set
            for _, row in df.iterrows():
                records.append({
                    "Genus": g, "Genome": genome, "Is_Seagrass_MAG": is_mag,
                    "ARG": row.get("Best_Hit_ARO", ""),
                    "Mechanism": row.get("Resistance Mechanism", ""),
                    "Drug_Class": row.get("Drug Class", ""),
                    "AMR_Gene_Family": row.get("AMR Gene Family", ""),
                    "Cut_Off": row.get("Cut_Off", ""),
                })
        if n_ok == 0:
            info(f"{g}: no valid RGI output txt found under 05_rgi")
        else:
            ok(f"{g}: RGI outputs of {n_ok} genomes parsed")
    if not records:
        fail("No records parsed (check whether 05_rgi/<genome>/<genome>.txt exists)")
        return False

    long_df = pd.DataFrame(records)
    long_df.to_csv(os.path.join(out_dir, "ARG_detail_long.csv"), index=False)
    ok(f"ARG_detail_long.csv ({len(long_df)} records)")

    # Calibration/outgroup species hint (suspected source of high ARG copy counts)
    counts = long_df.groupby("Genome").size().sort_values(ascending=False)
    suspects = [gn for gn in counts.index
                if any(t.lower() in str(gn).lower() for t in KNOWN_CALIBRATION_TAXA)]
    if suspects:
        info("The following are suspected dating-calibration/outgroup species; consider excluding them or noting them separately in the paper: "
             + ", ".join(f"{s}({int(counts[s])} records)" for s in suspects))

    mag_long = long_df[long_df["Is_Seagrass_MAG"]]
    if mag_long.empty:
        info("No seagrass MAG records found (specify with --mags)")
    else:
        mech = mag_long.groupby(["Genome", "Mechanism"]).size().unstack(fill_value=0)
        mech.to_csv(os.path.join(out_dir, "ARG_seagrass_mechanism_matrix.csv"))
        drug = mag_long.groupby(["Genome", "Drug_Class"]).size().unstack(fill_value=0)
        drug.to_csv(os.path.join(out_dir, "ARG_seagrass_drugclass_matrix.csv"))
        ok(f"ARG_seagrass_mechanism_matrix.csv / ARG_seagrass_drugclass_matrix.csv "
           f"({mag_long['Genome'].nunique()} MAGs)")

    excl = long_df[~long_df["Genome"].isin(suspects)]
    comp = excl.groupby(["Is_Seagrass_MAG", "Mechanism"]).size().unstack(fill_value=0)
    comp.index = (["Reference", "Seagrass_MAG"][:len(comp)]
                  if len(comp) <= 2 else comp.index)
    comp.to_csv(os.path.join(out_dir, "ARG_mechanism_comparison.csv"))
    if suspects:
        info(f"Mechanism comparison excluded {len(suspects)} calibration/outgroup species")
    ok(f"ARG_mechanism_comparison.csv ({comp.shape[0]} groups × {comp.shape[1]} mechanisms)")
    return True


# ======================================================================
# Main program
# ======================================================================
def find_metadata(results_dir):
    """Auto-discover the metadata table in a fixed order: the results directory and up to two ancestor levels.

    Corresponds to the typical pipeline layout <project root>/<genus>/<genus>_round2_results; metadata.tsv usually
    lives in the genus directory or the project root. Candidate file names are, in order, metadata.tsv / metadata.csv /
    main_metadata.csv / sample_metadata.tsv; only these fixed names are recognized, no content guessing. Returns an empty
    string when not found; modules depending on metadata degrade or skip per their own logic.
    An explicit --meta argument always takes precedence over auto-discovery.
    """
    d = os.path.abspath(results_dir)
    for _ in range(3):                       # results itself + two ancestor levels
        for c in ("metadata.tsv", "metadata.csv", "main_metadata.csv", "sample_metadata.tsv"):
            p = os.path.join(d, c)
            if os.path.exists(p):
                return p
        parent = os.path.dirname(d)
        if parent == d:
            break
        d = parent
    return ""


def derive_mags_from_meta(meta_path):
    """Auto-derive the MAG set from the metadata Group column (rows whose Group value contains "MAG").

    Returns the values of that row in an Abbreviation-like ID column; returns an empty list without raising
    when metadata is missing, the column is absent, or reading fails. An explicit --mags argument always takes precedence.
    """
    if not meta_path:
        return []
    try:
        import pandas as pd
        sep = "\t" if meta_path.lower().endswith((".tsv", ".txt")) else ","
        df = pd.read_csv(meta_path, sep=sep, dtype=str)
    except Exception:
        return []
    cols = {c.strip().lower(): c for c in df.columns}
    gcol = cols.get("group")
    if not gcol:
        return []
    idcol = None
    for k in ("abbreviation", "revised strain id", "revised_strain_id",
              "strain_id", "genome", "name"):
        if k in cols:
            idcol = cols[k]
            break
    if not idcol:
        return []
    mask = df[gcol].fillna("").str.contains("MAG", case=False, na=False)
    return [s.strip() for s in df.loc[mask, idcol].dropna().tolist() if s.strip()]



RUNNER_FUNCS = {
    "run_inventory": run_inventory,
    "run_versions": run_versions,
    "run_functional_analysis": run_functional_analysis,
    "run_eggnog_rgi_analysis": run_eggnog_rgi_analysis,
    "run_summarize_functional": run_summarize_functional,
    "run_mcmctree_node_ages": run_mcmctree_node_ages,
    "run_paper_tables": run_paper_tables,
    "run_cafe_branch_table": run_cafe_branch_table,
    "run_arg_matrix": run_arg_matrix,
    "run_arg_mechanism": run_arg_mechanism,
    "run_fig_rho_sensitivity": run_fig_rho_sensitivity,
    "run_fig_expansion_contraction": run_fig_expansion_contraction,
    "run_fig_chronograms": run_fig_chronograms,
}


def main():
    parser = argparse.ArgumentParser(
        description="Master downstream-analysis driver for genome_wf.py pipeline results (module scheduler)")
    parser.add_argument("-r", "--results", required=True,
                        help="results output directory of genome_wf.py")
    parser.add_argument("-m", "--module", action="append", default=[],
                        help="analysis module id(s) to run (repeatable); use --list to view all")
    parser.add_argument("--all", action="store_true",
                        help="run all currently runnable modules (ready with prerequisites met)")
    parser.add_argument("--list", action="store_true",
                        help="only list modules and availability; run no analyses")
    parser.add_argument("--meta", default="",
                        help="path to main_metadata.csv (required by functional-enrichment modules)")
    parser.add_argument("--name", default="",
                        help="project/genus name (Genus column of paper_tables and mcmctree_node_ages; defaults to the results directory name)")
    parser.add_argument("--outgroup", default="",
                        help="outgroup FigLabel regex (optional for mcmctree_node_ages, e.g. '^Pseudomonas |^Vibrio ')")
    parser.add_argument("--mags", default="",
                        help="comma-separated MAG name list (for paper_tables Is_seagrass_MAG flagging)")
    parser.add_argument("--pairs", default="",
                        help="multi-genus mode: 'genus=results_path,genus=results_path,...' "
                             "(used when arg_matrix/arg_mechanism merge multiple genera)")
    parser.add_argument("-t", "--threads", type=int, default=4)
    parser.add_argument("-s", "--scripts-dir", default=SCRIPT_DIR,
                        help="directory containing the bridged scripts (default: this script's directory)")
    args = parser.parse_args()

    results_dir = os.path.abspath(args.results)
    if not os.path.isdir(results_dir):
        fail(f"Results directory does not exist: {results_dir}")
        sys.exit(1)

    # ---- metadata and MAG auto-discovery (explicit arguments always take precedence; degrade when not found) ----
    if args.meta:
        meta = os.path.abspath(args.meta)
        info(f"metadata (specified via --meta): {meta}")
    else:
        meta = find_metadata(results_dir)
        if meta:
            info(f"metadata (auto-discovered): {meta}  [use --meta to override with another file]")
        else:
            info("metadata not auto-discovered; modules depending on it will degrade/skip [specify with --meta]")
    if args.mags:
        mags = [s.strip() for s in args.mags.split(",") if s.strip()]
        info(f"MAG set (specified via --mags): {len(mags)} entries")
    else:
        mags = derive_mags_from_meta(meta)
        info(f"MAG set (auto-derived from the metadata Group column): {len(mags)} entries"
             + ("" if mags else "  [empty when metadata or MAG rows are absent; specify with --mags]"))

    # ---- --pairs multi-genus mode parsing ("genus=path,..." with commas in paths unsupported) ----
    pairs = {}
    if args.pairs:
        for item in args.pairs.split(","):
            item = item.strip()
            if "=" in item:
                g, p = item.split("=", 1)
                if os.path.isdir(p.strip()):
                    pairs[g.strip()] = os.path.abspath(p.strip())
                else:
                    fail(f"--pairs item directory does not exist, ignored: {item}")

    ctx = {
        "results": results_dir,
        "scripts_dir": os.path.abspath(args.scripts_dir),
        "meta": meta,
        "threads": args.threads,
        "name": args.name,
        "outgroup": args.outgroup,
        "mags": mags,
        "pairs": pairs,
    }

    banner("analysis_wf — downstream analysis master")
    info(f"Results directory: {results_dir}")
    info(f"Scripts directory: {ctx['scripts_dir']}")

    # ---- --list mode ----
    if args.list:
        run_inventory(ctx, MODULES[0])
        return

    # ---- Select modules to run ----
    if args.all:
        to_run = [m for m in MODULES if m["status"] == "ready"]
    elif args.module:
        id_map = {m["id"]: m for m in MODULES}
        unknown = [mid for mid in args.module if mid not in id_map]
        if unknown:
            fail(f"Unknown modules: {', '.join(unknown)}")
            info(f"Available modules: {', '.join(m['id'] for m in MODULES)}")
            sys.exit(1)
        to_run = [id_map[mid] for mid in args.module]
    else:
        parser.print_usage()
        info("No modules specified. Use --list to view all modules and availability, or --all to run all runnable modules.")
        return

    # ---- Execute module by module ----
    n_ok = n_skip = n_fail = 0
    for m in to_run:
        avail, missing = check_required(results_dir, m)
        if not avail:
            skip(f"[{m['id']}] missing prerequisites ({', '.join(missing)}), skipping")
            n_skip += 1
            continue
        if not module_meta_ok(ctx, m):
            skip(f"[{m['id']}] requires main_metadata.csv provided via --meta, skipping")
            n_skip += 1
            continue
        runner = RUNNER_FUNCS.get(m.get("runner"))
        if runner is None:
            fail(f"[{m['id']}] module has no implemented runner")
            n_fail += 1
            continue
        banner(f"Module {m['id']} — {m['name']}")
        if runner(ctx, m):
            n_ok += 1
        else:
            n_fail += 1

    banner("analysis_wf finished")
    print(f"  ✔ success {n_ok}   ⊘ skipped {n_skip}   ✖ failed {n_fail}")


if __name__ == "__main__":
    main()
