#!/usr/bin/env bash
# install.sh — create all genome_wf conda environments in one step
# Usage: bash install.sh            (create all environments)
#        bash install.sh genome_wf  (create only the specified environment)
# Prefers mamba for dependency solving (5-10x faster than conda); if mamba is
# missing it is installed automatically into the base environment
set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# ---------- Pick package manager: mamba first, auto-install if missing ----------
if command -v mamba >/dev/null 2>&1; then
    CONDA="mamba"
elif command -v conda >/dev/null 2>&1; then
    echo "mamba not detected; trying to auto-install into the base environment (one-off, ~1 min)..."
    if conda install -n base -c conda-forge -y mamba >/dev/null 2>&1 \
       && command -v mamba >/dev/null 2>&1; then
        CONDA="mamba"
        echo "✔ mamba installed successfully"
    else
        CONDA="conda"
        echo "⚠ mamba auto-install failed, falling back to conda (slower). Recommended to run manually and rerun this script:"
        echo "  conda install -n base -c conda-forge mamba"
    fi
else
    echo "✖ conda/mamba not found. Please install miniforge (mamba included) first:"
    echo "  https://github.com/conda-forge/miniforge"
    exit 1
fi
echo "Using package manager: $CONDA"
echo ""

ENVS=(genome_wf genome_ov genome_egg genome_rgi genome_antismash)
# Create only the specified environment (optional argument; --with-databases is not an env name)
if [ -n "$1" ] && [ "$1" != "--with-databases" ]; then ENVS=("$1"); fi

FAIL=0
for env in "${ENVS[@]}"; do
    yml="$SCRIPT_DIR/envs/${env}.yml"
    if [ ! -f "$yml" ]; then
        echo "✖ Environment definition file not found: $yml"; exit 1
    fi
    if $CONDA env list | grep -qE "^${env} +"; then
        echo "⊘ Environment $env already exists, skipping"
    else
        echo "→ Creating environment $env ..."
        t0=$(date +%s)
        if $CONDA env create -f "$yml"; then
            t1=$(date +%s)
            echo "✔ Environment $env created (took $(( (t1-t0)/60 )) min $(( (t1-t0)%60 )) s)"
        else
            echo "✖ Environment $env failed to create, continuing with the remaining environments"
            FAIL=1
        fi
    fi
done

echo ""
if [ "$FAIL" -eq 0 ]; then
    echo "All environments ready; running self-check..."
else
    echo "Some environments failed to create; rerun this script after fixing network/channels to resume. Skipping self-check for now."
fi

# ---------- Automatic self-check (when environments are complete) ----------
if [ "$FAIL" -eq 0 ]; then
    if python setup/check_install.py || "$CONDA" run -n genome_wf python setup/check_install.py; then
        SELF_CHECK=0
    else
        SELF_CHECK=1
        echo "⚠ Self-check did not pass; follow the fix commands above before downloading databases"
    fi
else
    SELF_CHECK=1
fi

# ---------- Optional: one-step reference database download (asks only in interactive terminals; --with-databases skips the prompt) ----------
if [ "$SELF_CHECK" -eq 0 ]; then
    WITH_DB=0
    if [ "$1" = "--with-databases" ] || [ "$2" = "--with-databases" ]; then
        WITH_DB=1
    elif [ -t 0 ]; then
        echo ""
        echo "Download reference databases now? (CheckM2 ~9GB / EggNOG ~45GB / CARD / antiSMASH ~10GB)"
        echo "  When ready they are written to ~/.config/genome_wf/databases.conf; no database arguments needed when running the pipeline"
        printf "Download now [y/N]: "
        read -r answer
        case "$answer" in
            [yY]|[yY][eE][sS]) WITH_DB=1 ;;
        esac
    else
        echo ""
        echo "Skipping database download (non-interactive terminal). You can run later:"
        echo "  python setup/download_databases.py --db-root ~/databases"
    fi
    if [ "$WITH_DB" -eq 1 ]; then
        echo ""
        echo "→ Downloading databases to ~/databases (use --db-root for another location; Ctrl+C to interrupt and rerun later)"
        PY_EXE="python"; command -v python >/dev/null 2>&1 || PY_EXE="$CONDA run -n genome_wf python"
        $PY_EXE setup/download_databases.py --db-root "$HOME/databases" || \
            echo "✖ Database download did not fully complete — rerun the same command once the network recovers to resume; environments are unaffected"
    fi
fi

echo ""
echo "Next steps: put genome FASTA files into a directory, then run:"
echo "  python genome_wf.py -i genomes/ -o results/ -t 16"
echo "Input templates: templates/, smoke test: test/run_smoke_test.sh"
