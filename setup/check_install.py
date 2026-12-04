#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
check_install.py — genome_wf 环境安装自检

功能：
  逐个检查 conda 环境是否存在、关键工具是否可调用、Python 库是否可导入，
  输出确定性的检查报告（全部通过 / 列出缺失项与修复命令）。

用法：
  python setup/check_install.py           # 检查全部环境
  python setup/check_install.py genome_wf # 只检查指定环境
"""

import os
import shutil
import subprocess
import sys

# 每个环境: conda 环境名 -> (必检工具命令列表, 需检查的 python 库列表)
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
    """conda run 调用工具的 --version/-h，以退出码判定可用性；
    老软件 (如 PAML 的 mcmctree) 不支持 --version/-h，回退为可执行文件存在性检查"""
    for probe in (["--version"], ["-h"], ["-v"]):
        try:
            r = subprocess.run([conda, "run", "-n", env_name, tool] + probe,
                               capture_output=True, timeout=120)
            if r.returncode == 0:
                return True, ""
        except subprocess.TimeoutExpired:
            break  # 参数探测挂起 (常见于无 --version 的老工具), 转存在性检查
        except Exception as e:
            return False, str(e)
    # 存在性兜底: conda 环境中能找到可执行文件即视为已安装
    try:
        r = subprocess.run([conda, "run", "-n", env_name, "bash", "-c", f"command -v {tool} >/dev/null 2>&1 && echo FOUND"],
                           capture_output=True, text=True, timeout=60)
        if "FOUND" in (r.stdout or ""):
            return True, ""
    except Exception:
        pass
    return False, "--version/-h 均返回非零"


def check_lib(conda, env_name, lib):
    r = subprocess.run([conda, "run", "-n", env_name, "python", "-c", f"import {lib}"],
                       capture_output=True, timeout=180)
    return r.returncode == 0


def main():
    targets = sys.argv[1:] or list(ENV_CHECKS)
    conda = find_conda()
    if not conda:
        print("✖ 未找到 conda/mamba，请先安装 miniconda/miniforge 并加入 PATH")
        sys.exit(1)
    print(f"使用包管理器: {os.path.basename(conda)}")

    n_missing = 0
    for env_name in targets:
        if env_name not in ENV_CHECKS:
            print(f"✖ 未知环境: {env_name} (可选: {', '.join(ENV_CHECKS)})")
            sys.exit(1)
        print(f"\n=== 环境 {env_name} ===")
        if not conda_env_exists(conda, env_name):
            print(f"  ✖ conda 环境不存在 → 修复: mamba env create -f envs/{env_name}.yml")
            n_missing += 1
            continue
        print("  ✔ conda 环境存在")
        for tool in ENV_CHECKS[env_name]["tools"]:
            ok, msg = check_tool(conda, env_name, tool)
            if ok:
                print(f"  ✔ 工具 {tool}")
            else:
                print(f"  ✖ 工具 {tool} 不可用 ({msg})")
                print(f"     修复: conda run -n {env_name} mamba install -c bioconda {tool.lower()}")
                n_missing += 1
        for lib in ENV_CHECKS[env_name]["libs"]:
            if check_lib(conda, env_name, lib):
                print(f"  ✔ 库 {lib}")
            else:
                print(f"  ✖ 库 {lib} 不可导入")
                print(f"     修复: conda run -n {env_name} pip install {lib}")
                n_missing += 1

    print("\n" + "=" * 48)
    if n_missing == 0:
        print("✔ 自检全部通过，可以运行 genome_wf.py")
    else:
        print(f"✖ 共 {n_missing} 项缺失，请按上方修复命令处理")
        sys.exit(1)


if __name__ == "__main__":
    main()
