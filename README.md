# genome-wf

An all-in-one pipeline for bacterial pangenome analysis: from raw genome FASTA files to species divergence times, gene family expansion/contraction, functional enrichment, and publication-ready figures. Two entry scripts plus a web platform cover the entire workflow.

## Feature Overview

| Entry point | Description |
|---|---|
| `genome_wf.py` | Main pipeline: quality assessment (CheckM2/barrnap/tRNAscan-SE) → gene prediction (Prodigal) → ANI/AAI (FastANI + CompareM) → functional annotation (EggNOG / RGI / antiSMASH) → OrthoFinder orthology → MAFFT alignment → IQ-TREE tree inference → MCMCtree divergence times → CAFE5 gene family expansion/contraction |
| `analysis_wf.py` | Downstream analysis hub: supplementary tables (TableS1-S5), CAFE5 branch-level expansion/contraction tables, node-age summaries, ARG matrices and mechanism classification, functional enrichment, software version inventory, plus R plotting modules (chronograms / expansion-contraction / rho sensitivity, etc.) |
| `webapp/` | Streamlit web platform: configure and run both scripts through forms, with live logs, module availability checks, in-browser result preview, and bundled downloads |

## Requirements

- Linux / macOS / WSL2; 8+ CPU cores recommended
- conda (miniforge/miniconda/mamba all work)
- Python ≥ 3.9 (to run the entry scripts)

## Quick Start

```bash
# 1. One-step installation: create all 5 conda environments (mamba takes ~5-15 min,
#    conda ~20-40 min depending on network speed), then automatically run the
#    environment self-check and (in interactive mode) ask whether to download
#    reference databases as well
bash install.sh
#    Use --with-databases to skip the prompt and download databases directly:
#    bash install.sh --with-databases
```

Internally, `install.sh` performs the following in sequence: create environments → `setup/check_install.py` self-check (per-item checks for tools/libraries/databases with fix commands) → optional `setup/download_databases.py` database download.

```bash
# 2. Download/complete reference databases separately (CheckM2 ~9GB, EggNOG ~45GB,
#    CARD, antiSMASH ~10GB)
python setup/download_databases.py --db-root ~/databases
#    To fetch only one database:
#    python setup/download_databases.py --db-root ~/databases --only checkm2
#    Re-running the same command after an interruption resumes automatically;
#    databases that are already in place are skipped
```

Once the databases are ready, their paths are written automatically to the central
config file `~/.config/genome_wf/databases.conf`. **After that, no database
arguments are needed when running the pipeline** (CheckM2/EggNOG/CARD/antiSMASH
paths are all loaded automatically).
Command-line arguments and environment variables (`CHECKM2DB` / `EGGNOG_DB_DIR` /
`RGI_DB_DIR` / `--antismash-extra "--databases ..."`) can still override the config file.

Run the full main pipeline (including downstream analyses) in one command:

```bash
python genome_wf.py -i genomes/ -o results/ -t 16 --run-analysis
```

Common options:

```bash
# Fossil calibrations and the outgroup are specified in calibration.tsv; stop after tree inference
python genome_wf.py -i genomes/ -o results/ \
    --calibration-file calibration.tsv \
    --stop-at 8
```

Input file templates are provided in `templates/`; copy and edit them directly:

- `calibration_template.tsv` — molecular clock calibrations and outgroup config (three tab-separated columns: Type/Targets/Calibration; the outgroup row also replaces the `--outgroup` argument; ages are in units of 100 Myr)
- `metadata_template.csv` — representative genome config for CAFE5/BAMM (columns Genome, Is_Rep; not required for divergence-time-only analyses)

Any downstream module can also be run on its own:

```bash
# List which modules can run on the current results directory
python analysis_wf.py -r results/ --list

# Run all runnable modules
python analysis_wf.py -r results/ --all

# Run only node ages and the CAFE5 branch-level table
python analysis_wf.py -r results/ -m mcmctree_node_ages -m cafe_branch_table \
    --name Photobacterium --outgroup "^Shewanella |^Vibrio "
```

Web platform:

```bash
streamlit run webapp/app.py
```

## Smoke Test

`test/tiny_dataset/` ships a deterministic synthetic genome generator (5 artificial genomes of ~377 kb each, no real data) to verify the installation and the main pipeline in one shot:

```bash
bash test/run_smoke_test.sh        # quick: self-check + quality assessment + ANI
bash test/run_smoke_test.sh full   # full run up to IQ-TREE tree inference
```

The full mode has been verified on Linux/WSL (6/6 passing); the corresponding tool versions are listed in `setup/software_versions_smoke_test.json`.

## Repository Layout

```
├── genome_wf.py            # Main pipeline
├── analysis_wf.py          # Downstream analysis hub (module dispatcher)
├── *_cli.R                 # Parameterized R plotting/summary scripts (invoked via analysis_wf)
├── envs/                   # 5 conda environment definitions (genome_wf/ov/egg/rgi/antismash)
├── templates/              # Input file templates (calibration/outgroup, representative genomes)
├── cloud_platform/         # Online multi-user task platform (FastAPI server + worker + web UI)
├── setup/                  # Install self-check, database downloads, version inventory,
│                           #   metabolism gene set config (metabolism_gene_sets.json)
├── test/                   # Synthetic-data smoke test
└── webapp/                 # Streamlit web platform
```

The remaining root-level scripts are internal pipeline components or standalone utilities (CAzy/COG/KEGG statistics, BGC statistics, phylogenetic figures, etc.); each supports `--help`.

## Citation

If this tool helps your research, please cite this repository. For methods-section material, refer to the per-step docstrings in `genome_wf.py` and its run logs (software versions and parameters are recorded automatically).

## License

[MIT](LICENSE)
