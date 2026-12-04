#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
download_databases.py — one-click download/init of all reference databases, and write the central config file

Coverage:
  1. CheckM2 DIAMOND (uniref100.KO.1.dmnd, ~9 GB)     — genome quality assessment
  2. EggNOG v5      (eggnog.db + eggnog_mmseqs.dmnd, ~45 GB) — eggNOG-mapper annotation
  3. CARD           (card.json + broad-spectrum models) — RGI AMR gene annotation
  4. antiSMASH      (latest database, PFAM/ClusterBlast etc., ~10 GB) — secondary metabolite cluster annotation

Usage:
  python setup/download_databases.py --db-root /path/to/databases            # all
  python setup/download_databases.py --db-root ./databases --only eggnog     # single
  python setup/download_databases.py --db-root ./databases --only card,antismash

Notes:
  - Downloads run via the official command inside the matching conda env (override env names with --env-*):
      CheckM2:   checkm2 database --download <checkm2>
      eggNOG:    download_eggnog_data.py -y --data_dir <eggnog>
      CARD:      rgi database --latest --local (working dir is <card>/localDB)
      antiSMASH: download-antismash-databases -t <antismash>
  - Completed databases are skipped automatically (marker file/key file present means done)
  - On full success the central config file ~/.config/genome_wf/databases.conf is written automatically;
    genome_wf.py reads it at startup, so no database args are needed when running the pipeline afterwards
  - Downloads are large and slow; run on a disk with plenty of space (>=80 GB)
"""
import argparse
import os
import shutil
import subprocess
import sys

CONFIG_DIR = os.path.join(os.path.expanduser("~"), ".config", "genome_wf")
CONFIG_FILE = os.path.join(CONFIG_DIR, "databases.conf")

# ---------------------------------------------------------------- message helpers
def ok(msg):
    print(f"✔ {msg}")

def info(msg):
    print(f"→ {msg}")

def fail(msg):
    print(f"✖ {msg}")

def skip(msg):
    print(f"⊘ {msg}")

def banner(msg):
    print("\n" + "=" * 64)
    print(msg)
    print("=" * 64)


def conda_run(env, cmd, cwd=None):
    """conda run -n <env> <cmd>; fails directly with a hint when conda is not installed locally"""
    exe = shutil.which("mamba") or shutil.which("conda")
    if not exe:
        fail("conda/mamba not found. Run install.sh/install.bat first to create the environments, "
             "or execute the corresponding download command manually.")
        return False
    full = [exe, "run", "-n", env] + cmd
    info(f"Running: {' '.join(full)}" + (f"  (cwd={cwd})" if cwd else ""))
    try:
        result = subprocess.run(full, cwd=cwd)
        return result.returncode == 0
    except Exception as e:
        fail(f"Run error: {e}")
        return False


# ---------------------------------------------------------------- CheckM2
def checkm2_done(db_dir):
    return os.path.isfile(os.path.join(db_dir, "uniref100.KO.1.dmnd"))


def install_checkm2(db_root, env):
    banner("[0/4] CheckM2 DIAMOND database (~9 GB)")
    db_dir = os.path.join(db_root, "checkm2")
    os.makedirs(db_dir, exist_ok=True)
    if checkm2_done(db_dir):
        skip(f"uniref100.KO.1.dmnd already exists: {db_dir}")
        return db_dir
    if conda_run(env, ["checkm2", "database", "--download", db_dir]):
        if checkm2_done(db_dir):
            ok(f"CheckM2 database ready: {db_dir}")
            return db_dir
        fail("checkm2 database ran but uniref100.KO.1.dmnd was not found; check the log above")
        return None
    return None


# ---------------------------------------------------------------- EggNOG
def eggnog_done(db_dir):
    return (os.path.isfile(os.path.join(db_dir, "eggnog.db"))
            and os.path.isfile(os.path.join(db_dir, "eggnog_mmseqs.dmnd")))


def install_eggnog(db_root, env):
    banner("[1/3] EggNOG v5 database (~45 GB)")
    db_dir = os.path.join(db_root, "eggnog")
    os.makedirs(db_dir, exist_ok=True)
    if eggnog_done(db_dir):
        skip(f"eggnog.db / eggnog_mmseqs.dmnd already exist: {db_dir}")
        return True
    if conda_run(env, ["download_eggnog_data.py", "-y", "--data_dir", db_dir]):
        if eggnog_done(db_dir):
            ok(f"EggNOG database ready: {db_dir}")
            return True
        fail("download command ran but eggnog.db / eggnog_mmseqs.dmnd were not found; check the log above")
        return False
    return False


# ---------------------------------------------------------------- CARD
def card_done(db_dir):
    return os.path.isfile(os.path.join(db_dir, "card.json"))


def install_card(db_root, env):
    banner("[2/3] CARD database (RGI localDB)")
    db_dir = os.path.join(db_root, "card", "localDB")
    os.makedirs(db_dir, exist_ok=True)
    if card_done(db_dir):
        skip(f"card.json already exists: {db_dir}  (delete it and rerun to update)")
        return True
    # rgi database --latest --local initializes localDB in the current directory
    if conda_run(env, ["rgi", "database", "--latest", "--local"], cwd=db_dir):
        if card_done(db_dir):
            ok(f"CARD localDB ready: {db_dir}")
            info(f"Pass at genome_wf.py runtime: --rgi-db-dir {db_dir}")
            return True
        fail("rgi database ran but card.json was not found; check the log above")
        return False
    return False


# ---------------------------------------------------------------- antiSMASH
def antismash_done(db_dir):
    # latest DB marker: version.txt present in the data dir, or the main subdirs already exist
    if os.path.isfile(os.path.join(db_dir, "version.txt")):
        return True
    return all(os.path.isdir(os.path.join(db_dir, d))
               for d in ("pfam", "clusterblast"))


def install_antismash(db_root, env):
    banner("[3/3] antiSMASH latest database (~10 GB)")
    db_dir = os.path.join(db_root, "antismash", "latest")
    os.makedirs(db_dir, exist_ok=True)
    if antismash_done(db_dir):
        skip(f"antiSMASH database seems to exist already: {db_dir}  (delete it and rerun to update)")
        return True
    if conda_run(env, ["download-antismash-databases", "-t", db_dir]):
        ok(f"antiSMASH database ready: {db_dir}")
        info(f"At antiSMASH runtime set: --antismash-extra \"--databases {db_dir}\" or configure env vars as needed")
        return True
    return False


# ---------------------------------------------------------------- main entry
def main():
    ap = argparse.ArgumentParser(description="Download the CheckM2 / EggNOG / CARD / antiSMASH databases and write the central config")
    ap.add_argument("--db-root", required=True, help="database root directory (a subdirectory is created per database)")
    ap.add_argument("--only", default="", help="download only the given databases, comma-separated: checkm2,eggnog,card,antismash")
    ap.add_argument("--checkm2-env", default="genome_ov")
    ap.add_argument("--eggnog-env", default="genome_egg")
    ap.add_argument("--rgi-env", default="genome_rgi")
    ap.add_argument("--antismash-env", default="genome_antismash")
    args = ap.parse_args()

    targets = [t.strip().lower() for t in args.only.split(",") if t.strip()]
    valid = {"checkm2", "eggnog", "card", "antismash"}
    bad = [t for t in targets if t not in valid]
    if bad:
        fail(f"Unknown database name(s): {bad}  (choices: {sorted(valid)})")
        sys.exit(2)

    db_root = os.path.abspath(args.db_root)
    os.makedirs(db_root, exist_ok=True)
    info(f"Database root: {db_root}")
    if shutil.which("conda") is None and shutil.which("mamba") is None:
        fail("conda/mamba not detected on this machine; all downloads require it. Install it first and retry.")
        sys.exit(1)

    db_paths = {}
    if not targets or "checkm2" in targets:
        p = install_checkm2(db_root, args.checkm2_env)
        if p:
            db_paths["checkm2"] = p
    if not targets or "eggnog" in targets:
        if install_eggnog(db_root, args.eggnog_env):
            db_paths["eggnog"] = os.path.join(db_root, "eggnog")
    if not targets or "card" in targets:
        if install_card(db_root, args.rgi_env):
            db_paths["card"] = os.path.join(db_root, "card", "localDB")
    if not targets or "antismash" in targets:
        if install_antismash(db_root, args.antismash_env):
            db_paths["antismash"] = os.path.join(db_root, "antismash", "latest")

    # Central config: ready databases are written to databases.conf, read automatically at genome_wf.py startup
    if db_paths:
        write_config(db_paths)
    else:
        info("No database became ready this run; skipping config file write")

    banner("Download summary")
    ok_all = True
    for name in ([t] if targets else ["checkm2", "eggnog", "card", "antismash"]):
        if name in db_paths:
            print(f"  ✔ {name}: {db_paths[name]}")
        else:
            print(f"  ✖ {name}")
            ok_all = False
    if not ok_all:
        sys.exit(1)
    ok("All databases ready")
    ok(f"genome_wf.py will read the config automatically: {CONFIG_FILE}")


def write_config(db_paths):
    """Write the ready database paths into the central config file (INI format, merged with existing entries)."""
    os.makedirs(CONFIG_DIR, exist_ok=True)
    # Keep old entries of other databases already in the config file
    existing = {}
    if os.path.isfile(CONFIG_FILE):
        for line in open(CONFIG_FILE, encoding="utf-8"):
            line = line.strip()
            if line and not line.startswith(("#", "[")) and "=" in line:
                k, v = line.split("=", 1)
                existing[k.strip()] = v.strip()
    merged = {**existing, **db_paths}
    with open(CONFIG_FILE, "w", encoding="utf-8") as f:
        f.write("# genome_wf central database config (auto-generated by setup/download_databases.py)\n")
        f.write("# Read automatically by genome_wf.py at startup; command-line args can still override these values\n\n")
        f.write("[databases]\n")
        for k in ("checkm2", "eggnog", "card", "antismash"):
            if k in merged:
                f.write(f"{k} = {merged[k]}\n")
    ok(f"Central config written: {CONFIG_FILE}")


if __name__ == "__main__":
    main()
