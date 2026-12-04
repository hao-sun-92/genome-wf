#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
check_install.py — genome_wf environment installation self-check

Purpose:
  Check each conda environment in turn: existence, key tool callability, Python library importability;
  also check reference database readiness (CheckM2/EggNOG/CARD/antiSMASH, warning-level, non-blocking),
  and print a deterministic check report (all passed / missing items with fix commands).

Usage:
  python setup/check_install.py           # check all environments
  python setup/check_install.py genome_wf # check only the given environment
"""

import os
import shutil
import subprocess
import sys

# Central database config file (~/.config/genome_wf/databases.conf)
DB_CONFIG_FILE = os.path.join(os.path.expanduser("~"), ".config", "genome_wf", "databases.conf")

# Per environment: conda env name -> (required tool commands, python libs to check)
ENV_CHECKS = {
    "genome_wf": {
        "tools": ["orthofinder", "mafft", "iqtree", "mcmctree", "cafe5",
                  "fastANI", "comparem", "prodigal", "Rscript"],
        "libs": ["pandas", "numpy", "matplotlib", "Bio", "scipy",
                 "upsetplot", "pypdf", "openpyxl"],
    },
    "genome_ov": {"tools": ["checkm2", "barrnap", "tRNAscan-SE"], "libs": []},
    "genome_egg": {"tools": ["emapper.py"], "libs": []},
    "genome_rgi": {"tools": ["rgi"], "libs": []},
    "genome_antismash": {"tools": ["antismash"], "libs": []},
}


def find_conda():
    exe = shutil.which("mamba") or shutil.which("conda")
    return exe


def conda_env_exists(conda, env_name):
    result = subprocess.run([conda, "env", "list"], capture_output=True, text=True)
    for line in result.stdout.splitlines():
        if line.strip().split()[0] == env_name:
            return True
    return False


def check_tool(conda, env_name, tool):
    """Probe a tool via conda run with --version/-h and judge availability by exit code;
    old software (e.g. PAML's mcmctree) does not support --version/-h, fall back to executable existence check"""
    for probe in (["--version"], ["-h"], ["-v"]):
        try:
            r = subprocess.run([conda, "run", "-n", env_name, tool] + probe,
                               capture_output=True, timeout=120)
            if r.returncode == 0:
                return True, ""
        except subprocess.TimeoutExpired:
            break  # probe hung (common for old tools without --version), fall back to existence check
        except Exception as e:
            return False, str(e)
    # Existence fallback: the tool counts as installed if the executable is found in the conda env
    try:
        r = subprocess.run([conda, "run", "-n", env_name, "bash", "-c", f"command -v {tool} >/dev/null 2>&1 && echo FOUND"],
                           capture_output=True, text=True, timeout=60)
        if "FOUND" in (r.stdout or ""):
            return True, ""
    except Exception:
        pass
    return False, "both --version/-h returned non-zero"


def check_lib(conda, env_name, lib):
    r = subprocess.run([conda, "run", "-n", env_name, "python", "-c", f"import {lib}"],
                       capture_output=True, timeout=180)
    return r.returncode == 0


def load_db_config():
    """Read the central database config file, return {name: path}."""
    conf = {}
    if os.path.isfile(DB_CONFIG_FILE):
        section = None
        for line in open(DB_CONFIG_FILE, encoding="utf-8"):
            line = line.strip()
            if not line or line.startswith(("#", ";")):
                continue
            if line.startswith("[") and line.endswith("]"):
                section = line[1:-1].strip().lower()
                continue
            if "=" in line and section == "databases":
                key, value = line.split("=", 1)
                conf[key.strip().lower()] = value.strip()
    return conf


def check_databases():
    """Check reference database readiness (warning level, does not block the self-check)."""
    print("\n=== Reference databases ===")
    conf = load_db_config()
    missing = []

    # CheckM2: env var CHECKM2DB or central config
    checkm2 = os.environ.get("CHECKM2DB", "") or conf.get("checkm2", "")
    if checkm2 and os.path.isfile(checkm2):
        print(f"  ✔ CheckM2 DIAMOND: {checkm2}")
    else:
        print("  ⚠ CheckM2 database not configured (QC will be degraded; recommended for real data)")
        missing.append("checkm2")

    eggnog = os.environ.get("EGGNOG_DB_DIR", "") or conf.get("eggnog", "")
    if eggnog and (os.path.isfile(os.path.join(eggnog, "eggnog.db"))
                   or os.path.isfile(os.path.join(eggnog, "eggnog_mmseqs.dmnd"))):
        print(f"  ✔ EggNOG v5: {eggnog}")
    else:
        print("  ⚠ EggNOG database not configured (functional annotation Step 4 will be skipped)")
        missing.append("eggnog")

    card = os.environ.get("RGI_DB_DIR", "") or conf.get("card", "")
    if card and os.path.isfile(os.path.join(card, "card.json")):
        print(f"  ✔ CARD: {card}")
    else:
        print("  ⚠ CARD database not configured (RGI AMR gene Step 5 will be skipped)")
        missing.append("card")

    antismash = conf.get("antismash", "")
    if antismash and os.path.isdir(antismash):
        print(f"  ✔ antiSMASH: {antismash}")
    else:
        print("  ⚠ antiSMASH database not configured (secondary metabolism Step 44 will be skipped)")
        missing.append("antismash")

    if missing:
        print("\n  → One command to fetch the missing databases:")
        print("     python setup/download_databases.py --db-root ~/databases"
              + (f" --only {','.join(missing)}" if len(missing) < 4 else ""))
        print(f"     Once ready they are written to {DB_CONFIG_FILE} automatically; no extra args needed at pipeline runtime")


def main():
    targets = sys.argv[1:] or list(ENV_CHECKS)
    conda = find_conda()
    if not conda:
        print("✖ conda/mamba not found; install miniconda/miniforge first and add it to PATH")
        sys.exit(1)
    print(f"Package manager: {os.path.basename(conda)}")

    n_missing = 0
    for env_name in targets:
        if env_name not in ENV_CHECKS:
            print(f"✖ Unknown environment: {env_name} (choices: {', '.join(ENV_CHECKS)})")
            sys.exit(1)
        print(f"\n=== Environment {env_name} ===")
        if not conda_env_exists(conda, env_name):
            print(f"  ✖ conda environment missing → fix: mamba env create -f envs/{env_name}.yml")
            n_missing += 1
            continue
        print("  ✔ conda environment exists")
        for tool in ENV_CHECKS[env_name]["tools"]:
            ok, msg = check_tool(conda, env_name, tool)
            if ok:
                print(f"  ✔ tool {tool}")
            else:
                print(f"  ✖ tool {tool} unavailable ({msg})")
                print(f"     fix: conda run -n {env_name} mamba install -c bioconda {tool.lower()}")
                n_missing += 1
        for lib in ENV_CHECKS[env_name]["libs"]:
            if check_lib(conda, env_name, lib):
                print(f"  ✔ lib {lib}")
            else:
                print(f"  ✖ lib {lib} not importable")
                print(f"     fix: conda run -n {env_name} pip install {lib}")
                n_missing += 1

    print("\n" + "=" * 48)
    if n_missing == 0:
        print("✔ All checks passed; genome_wf.py is ready to run")
        check_databases()
    else:
        print(f"✖ {n_missing} item(s) missing; follow the fix commands above")
        sys.exit(1)


if __name__ == "__main__":
    main()
