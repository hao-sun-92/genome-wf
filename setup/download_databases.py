#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
download_databases.py — 一键下载/初始化三个参考数据库

覆盖:
  1. EggNOG v5      (eggnog.db + eggnog_mmseqs.dmnd, ~45 GB)  — eggNOG-mapper 注释
  2. CARD           (card.json + 广谱模型)                    — RGI 耐药基因注释
  3. antiSMASH      (latest 数据库, PFAM/ClusterBlast 等)      — 次级代谢基因簇注释

用法:
  python setup/download_databases.py --db-root /path/to/databases            # 全部
  python setup/download_databases.py --db-root ./databases --only eggnog     # 单个
  python setup/download_databases.py --db-root ./databases --only card,antismash

说明:
  - 下载通过对应 conda 环境内的官方命令完成（可用 --env-* 覆盖环境名）:
      eggNOG:    download_eggnog_data.py -y --data_dir <eggnog>
      CARD:      rgi database --latest --local (工作目录即 <card>/localDB)
      antiSMASH: download-antismash-databases -t <antismash>
  - 已完成的库自动跳过（存在标志文件/关键文件即视为完成）
  - 下载体积大、耗时长，建议在磁盘充足 (≥80 GB) 的位置运行
"""
import argparse
import os
import shutil
import subprocess
import sys

# ---------------------------------------------------------------- 提示输出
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
    """conda run -n <env> <cmd>；本机未装 conda 时直接失败提示"""
    exe = shutil.which("mamba") or shutil.which("conda")
    if not exe:
        fail("未找到 conda/mamba。请先运行 install.sh/install.bat 创建环境，"
             "或手动执行对应下载命令。")
        return False
    full = [exe, "run", "-n", env] + cmd
    info(f"运行: {' '.join(full)}" + (f"  (cwd={cwd})" if cwd else ""))
    try:
        result = subprocess.run(full, cwd=cwd)
        return result.returncode == 0
    except Exception as e:
        fail(f"运行异常: {e}")
        return False


# ---------------------------------------------------------------- EggNOG
def eggnog_done(db_dir):
    return (os.path.isfile(os.path.join(db_dir, "eggnog.db"))
            and os.path.isfile(os.path.join(db_dir, "eggnog_mmseqs.dmnd")))


def install_eggnog(db_root, env):
    banner("[1/3] EggNOG v5 数据库 (~45 GB)")
    db_dir = os.path.join(db_root, "eggnog")
    os.makedirs(db_dir, exist_ok=True)
    if eggnog_done(db_dir):
        skip(f"eggnog.db / eggnog_mmseqs.dmnd 已存在: {db_dir}")
        return True
    if conda_run(env, ["download_eggnog_data.py", "-y", "--data_dir", db_dir]):
        if eggnog_done(db_dir):
            ok(f"EggNOG 数据库就绪: {db_dir}")
            return True
        fail("下载命令已执行但未找到 eggnog.db / eggnog_mmseqs.dmnd，请检查上方日志")
        return False
    return False


# ---------------------------------------------------------------- CARD
def card_done(db_dir):
    return os.path.isfile(os.path.join(db_dir, "card.json"))


def install_card(db_root, env):
    banner("[2/3] CARD 数据库 (RGI localDB)")
    db_dir = os.path.join(db_root, "card", "localDB")
    os.makedirs(db_dir, exist_ok=True)
    if card_done(db_dir):
        skip(f"card.json 已存在: {db_dir}  (如需更新请删除后重跑)")
        return True
    # rgi database --latest --local 在当前目录初始化 localDB
    if conda_run(env, ["rgi", "database", "--latest", "--local"], cwd=db_dir):
        if card_done(db_dir):
            ok(f"CARD localDB 就绪: {db_dir}")
            info(f"genome_wf.py 运行时请传: --rgi-db-dir {db_dir}")
            return True
        fail("rgi database 已执行但未找到 card.json，请检查上方日志")
        return False
    return False


# ---------------------------------------------------------------- antiSMASH
def antismash_done(db_dir):
    # latest 库标志: 数据目录下存在 version.txt 或已含主要子目录
    if os.path.isfile(os.path.join(db_dir, "version.txt")):
        return True
    return all(os.path.isdir(os.path.join(db_dir, d))
               for d in ("pfam", "clusterblast"))


def install_antismash(db_root, env):
    banner("[3/3] antiSMASH latest 数据库 (~10 GB)")
    db_dir = os.path.join(db_root, "antismash", "latest")
    os.makedirs(db_dir, exist_ok=True)
    if antismash_done(db_dir):
        skip(f"antiSMASH 数据库似乎已存在: {db_dir}  (如需更新请删除后重跑)")
        return True
    if conda_run(env, ["download-antismash-databases", "-t", db_dir]):
        ok(f"antiSMASH 数据库就绪: {db_dir}")
        info(f"antiSMASH 运行时请设置: --antismash-extra \"--databases {db_dir}\" 或按需配置环境变量")
        return True
    return False


# ---------------------------------------------------------------- 主入口
def main():
    ap = argparse.ArgumentParser(description="下载 EggNOG / CARD / antiSMASH 数据库")
    ap.add_argument("--db-root", required=True, help="数据库根目录 (各库建立子目录)")
    ap.add_argument("--only", default="", help="只下载指定库, 逗号分隔: eggnog,card,antismash")
    ap.add_argument("--eggnog-env", default="genome_egg")
    ap.add_argument("--rgi-env", default="genome_rgi")
    ap.add_argument("--antismash-env", default="genome_antismash")
    args = ap.parse_args()

    targets = [t.strip().lower() for t in args.only.split(",") if t.strip()]
    valid = {"eggnog", "card", "antismash"}
    bad = [t for t in targets if t not in valid]
    if bad:
        fail(f"未知的库名: {bad}  (可选: {sorted(valid)})")
        sys.exit(2)

    db_root = os.path.abspath(args.db_root)
    os.makedirs(db_root, exist_ok=True)
    info(f"数据库根目录: {db_root}")
    if shutil.which("conda") is None and shutil.which("mamba") is None:
        fail("本机未检测到 conda/mamba，所有下载都需要它。请先安装并重试。")
        sys.exit(1)

    results = {}
    if not targets or "eggnog" in targets:
        results["eggnog"] = install_eggnog(db_root, args.eggnog_env)
    if not targets or "card" in targets:
        results["card"] = install_card(db_root, args.rgi_env)
    if not targets or "antismash" in targets:
        results["antismash"] = install_antismash(db_root, args.antismash_env)

    banner("下载结果汇总")
    for name, ok_flag in results.items():
        print(f"  {'✔' if ok_flag else '✖'} {name}")
    if not all(results.values()):
        sys.exit(1)
    ok("全部数据库就绪")


if __name__ == "__main__":
    main()
