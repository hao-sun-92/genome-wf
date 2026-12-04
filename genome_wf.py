#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# ============================================================================
#
#  genome_wf.py — 基因组组学分析与物种分歧时间推断一体化流水线
#  ============================================================
#
#  【功能概览】
#    一站式完成从基因组 FASTA 到分歧时间树、功能注释、基因家族动态的完整分析：
#      Step 01  基因组质量评估       (CheckM2 + barrnap + tRNAscan-SE)
#      Step 02  蛋白编码基因预测     (Prodigal)
#      Step 03  ANI / AAI 计算       (FastANI + CompareM)
#      Step 04  EggNOG-mapper 功能注释 (及 04.1 代谢/COG、04.2 CAZy、04.3 KEGG)
#      Step 05  耐药基因注释         (RGI-CARD，及 05.5 CARD 可视化)
#      Step 06  同源基因聚类         (OrthoFinder，及 06.5 UpSet 图)
#      Step 07  多序列比对           (MAFFT，单拷贝直系同源基因)
#      Step 08  系统发育树构建       (IQ-TREE，分区模型 MFP+MERGE，UFBoot)
#      Step 09  分歧时间推断         (MCMCtree 分子钟 + 近似似然法)
#               ├── 09.2 分支替代速率树
#               ├── 09.3 收敛诊断 (5 条独立链 + 主链，R̂ / ESS)
#               ├── 09.4 先验敏感性分析 (rgene_gamma / sigma2_gamma)
#               └── 09.5 近似似然稳定性分析
#      Step 10  基因家族扩张/收缩    (CAFE5)
#      Step 11  宏进化速率分析       (BAMM)
#
#  【基本用法】
#    python genome_wf.py -i <基因组目录> -o <输出目录> [选项]
#
#    最简示例（全部步骤，默认 4 线程）：
#      python genome_wf.py -i ./genomes/ -o ./results/
#
#    分子钟定年（30 线程，跳过功能注释，只跑到分歧时间树）：
#      python genome_wf.py -i ./genomes/ -o ./results/ -t 30 \
#          --calibration-file calibrations.tsv \
#          --skip-eggnog --skip-rgi \
#          --stop-at 9
#
#  【校准文件格式】(--calibration-file，Tab 分隔，三列)
#    列1  类型    outgroup / root / mrca / tip
#    列2  目标    物种名（多个用英文逗号分隔，mrca 需 ≥2 个）
#    列3  校准    如 '>7.5<10.0'（单位: 100 Myr）；tip 类型为 '@0.0' 形式
#    示例：
#      outgroup	S_onei
#      mrca	S_onei,V_chol	>7.5<10.0
#      mrca	V_chol,P_swin	>0.6<2.0
#      mrca	A_vino,M_purp	>1.0<3.0
#    ※ mrca 校准必须满足"祖先节点年龄 > 后代节点年龄"的层级自洽，
#      且范围可基于 TimeTree 等数据库查询后适当扩充。
#
#  【元数据文件】(--metadata，CSV，两列)
#    Genome,Is_Rep
#    NA4bin24,1        ← Is_Rep=1 为代表基因组，参与 CAFE5/BAMM
#    SA4bin29,0        ← Is_Rep=0 仅用于建树展示，CAFE5/BAMM 前会被剪枝
#    ※ 未列出的基因组默认视为代表基因组 (Is_Rep=1)。
#    ※ 仅做时间树时无需提供。
#
#  【常用参数速查】
#    -i / -o / -t        输入基因组目录 / 输出目录 / 线程数 (默认 4)
#    --calibration-file  分子钟校准文件 (TSV，见上方格式说明)
#    --stop-at N         运行到第 N 步后停止 (1~11)
#    --only N            快捷单模块模式 (见下方)
#    --skip-quality      跳过 Step 1 基因组质量评估
#    --skip-ani          跳过 Step 3 ANI/AAI
#    --skip-eggnog       跳过 Step 4 EggNOG (含 04.1~04.3 下游分析)
#    --skip-rgi          跳过 Step 5 RGI (含 05.5 可视化)
#    --metadata          CAFE5/BAMM 代表基因组元数据 (CSV，见上方格式)
#    --cafe-min-fraction CAFE5 家族保留阈值 (默认 0.1，即 ≥10% 物种中出现)
#    --mcmctree-rhos     MCMCtree 采样比例敏感性列表，如 "0.01,0.1,0.3"
#    --upset-min         UpSet 图最小子集频次 (默认 10)
#    --force             忽略断点续传，强制重跑全部步骤
#    --checkm2-threads   CheckM2 专用线程数 (默认 30)
#    --genome-ov-env     CheckM2 等质量评估工具的 conda 环境名 (默认 genome_ov)
#    --genome-egg-env    EggNOG 的 conda 环境名 (默认 genome_egg)
#    --eggnog-db-dir     EggNOG 数据库路径 (默认使用 emapper 内置路径)
#    --rgi-db-dir        RGI 本地 CARD 数据库路径
#    --skip-antismash    跳过antismash
#    --antismash-env     antismash环境 (默认 genome_antismash)
#
#  【快捷单模块模式】(--only N，自动补齐前置依赖，运行完即退出)
#      1   基因组质量评估        6   OrthoFinder
#      2   Prodigal 蛋白预测     7   MAFFT 比对
#      3   ANI/AAI               41  代谢通路热图 + COG 统计
#      4   EggNOG 注释           42  CAZy 分析
#      5   RGI 耐药基因          43  KEGG 分析
#      12  GC 含量报告           44 antiSMASH 注释
#                                55  CARD 可视化
#                                65  UpSet 图
#      91  MCMCtree 收敛诊断     (需先完成 Step 9)
#      92  MCMCtree 先验敏感性   (需先完成 Step 9)
#      93  近似似然稳定性分析    (需先完成 Step 9)
#
#  【断点续传】
#    每一步均自动检测已有结果文件，重跑时自动跳过已完成步骤；
#    追加/更换基因组后，从 OrthoFinder (Step 6) 起必须用 --force 重跑。
#
#  【依赖环境】(conda/mamba，启动时自动预检)
#    genome_ov    : checkm2, barrnap, tRNAscan-SE
#    genome_wf    : orthofinder, mafft, iqtree, mcmctree, cafe5, fastANI,
#                   comparem, prodigal, R (ggtree/BAMMtools/ggalluvial)
#                   pandas, numpy, matplotlib, biopython, scipy, upsetplot, pypdf
#    genome_egg   : emapper.py
#    genome_rgi   : rgi  (使用 --skip-rgi 时不需要)
#    genome_antismash : antismash (使用 --skip-antismash 时不需要)
#
#  【主要输出文件】
#    01_genome_quality/genome_quality_statistics.csv  质量评估汇总 (CheckM2 等)
#    01_genome_quality/gc_content.csv                 GC 含量报告 (ACGT 计数明细)
#    03_fastani_comparem/ANI_Upper_Matrix.tsv         ANI 上三角矩阵
#    03_fastani_comparem/AAI_Upper_Matrix.tsv         AAI 上三角矩阵
#    03_fastani_comparem/Merged_ANI_AAI.xlsx          ANI+AAI 合并表 (每格两行: ANI/AAI)
#    08_iqtree/partitions.nex.treefile     ML 树 (IQ-TREE)
#    09_mcmctree/FigTree.tre               分歧时间树 (可直接导入 FigTree/iTOL)
#    09_mcmctree/molecular_rate_tree.pdf   分支分子速率树
#    09_mcmctree/convergence/              收敛诊断汇总 (R̂ / ESS)
#    09_mcmctree/prior_sensitivity/        先验敏感性汇总
#    09_mcmctree/sensitivity_wide.csv      ρ 采样比例敏感性宽表
#    10_cafe5/                             CAFE5 扩张收缩结果与图
#    11_bamm/                              BAMM 速率分析结果与图
#    rename_map.json                       树序重命名映射 (01_物种名)
#
#  【典型场景示例】
#
#    ① 全流程跑通（含功能注释、CAFE5、BAMM，默认 4 线程）：
#      python genome_wf.py -i ./genomes/ -o ./results/
#
#    ② 分子钟定年专用（跳过注释，跑到时间树为止）：
#      python genome_wf.py -i ./genomes/ -o ./results/ -t 30 \
#          --calibration-file calibrations.tsv --skip-eggnog --skip-rgi --stop-at 9
#
#    ③ 追加/更换基因组后重跑（OrthoFinder 起必须强制重跑）：
#      python genome_wf.py -i ./genomes/ -o ./results/ -t 30 \
#          --calibration-file calibrations.tsv --skip-eggnog --skip-rgi --stop-at 9 --force
#
#    ④ 时间树跑完后补跑收敛诊断 / 先验敏感性（断点续传，秒级补齐前置）：
#      python genome_wf.py -i ./genomes/ -o ./results/ --only 91
#      python genome_wf.py -i ./genomes/ -o ./results/ --only 92
#
#    ⑤ 时间树完成后再单独补跑 CAFE5 基因家族扩张收缩分析
#      （去掉 --stop-at，已完成步骤自动跳过，只会执行 Step 10）：
#      python genome_wf.py -i ./genomes/ -o ./results/ -t 30 \
#          --calibration-file calibrations.tsv --skip-eggnog --skip-rgi
#
#    ⑥ CAFE5/BAMM 需要剪枝时（多个近缘基因组只留代表参与家族动态分析）：
#      python genome_wf.py -i ./genomes/ -o ./results/ -t 30 \
#          --calibration-file calibrations.tsv --skip-eggnog --skip-rgi \
#          --metadata metadata.csv
#      # metadata.csv 格式: Genome,Is_Rep 两列，Is_Rep=1 参与分析，0 仅展示
#
#    ⑦ 只想画 UpSet 图 / 代谢热图等单个模块（前置依赖自动补齐）：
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
            # pypdf >= 5 已移除 PdfMerger，用 PdfWriter 等价替代 (append/write 接口一致)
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
# 全局日志 & 转圈等待
# ======================================================================
GLOBAL_LOG_FILE = None

def run_tool_with_spinner(cmd, step_name, log_file, shell=False, env=None, cwd=None):
    """后台运行命令，输出写入日志，主线程显示转圈动画"""
    try:
        with open(log_file, 'a') as log_f:
            log_f.write(f"\n\n>>> [{step_name}] 开始执行: {cmd}\n")
            proc = subprocess.Popen(cmd, stdout=log_f, stderr=log_f,
                                   shell=shell, env=env, cwd=cwd)
    except Exception as e:
        fail(f"[{step_name}] 启动失败: {e}")
        return False
    spinner = ['|', '/', '-', '\\']
    idx = 0
    while proc.poll() is None:
        sys.stdout.write(f"\r {spinner[idx % 4]} {step_name} 运行中...")
        sys.stdout.flush()
        time.sleep(0.2)
        idx += 1
    sys.stdout.write(f"\r{' ' * 60}\r")
    sys.stdout.flush()
    if proc.returncode == 0:
        return True
    else:
        fail(f"[{step_name}] 运行失败 (返回码: {proc.returncode})")
        return False

   
# ======================================================================
# 统一输出格式工具
# ======================================================================
_W = 60

class ErrorTracker:
    """自动收集所有 fail() 调用，流程结束时统一汇报。"""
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
        print(f" ⚠  以下 {n} 个模块/步骤存在问题，请检查上方日志：")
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
    print(f"🚀 [模块 {num:02d}] {title}")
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
    """检查是否应该在此步骤停止运行"""
    if stop_step > 0 and current_step >= stop_step:
        banner(f"🛑 已运行至 Step {current_step}，根据 --stop-at {stop_step} 参数停止运行")
        sys.exit(0)

def done(text="完成"):
    print(f"  ✔ {text}")

        
# ======================================================================
# 精确环境管理模块
# ======================================================================
class CondaEnvManager:
    """管理多个 conda/mamba 环境的工具调用，避免全局 PATH 污染。"""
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
            info(f"[环境管理] 查询 '{env_name}' 失败: {e}")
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
            # 兜底：在系统 PATH 中查找（如 /usr/local/bin）
            system_path = shutil.which(tool_name)
            if system_path:
                return system_path
        return None

    def build_cmd(self, env_name, tool_name, *args):
        tool_path = self.get_tool_path(env_name, tool_name)
        if not tool_path:
            raise FileNotFoundError(f"[环境管理] 未找到工具 '{tool_name}' (环境: '{env_name}')")
        return [tool_path] + list(args)

    def run_with_conda_run(self, env_name, cmd_str, **kwargs):
        exe = "mamba" if shutil.which("mamba") else "conda"
        full_cmd = f"{exe} run -n {env_name} {cmd_str}"
        return subprocess.run(full_cmd, shell=True, **kwargs)

    def run_tool(self, env_name, tool_name, args,
                 log_file=None, cwd=None, spinner_name=None):
        """
        使用 conda run 在指定环境中安全执行工具。
        完整继承环境变量(PATH, LD_LIBRARY_PATH等)，解决子调用和共享库问题。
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
        banner("🔍 [环境预检] 正在检查所有需要的 conda/mamba 环境...")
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
                print(f"  ✖ [{env_name}] 未找到此环境！")
                all_ok = False
        if all_ok:
            print("  ✔ 所有环境检查通过！")
        else:
            print("  ⚠ 部分环境/工具缺失，后续步骤可能失败。")
        return all_ok


def get_conda_env_bin(env_name):
    """获取指定 conda 环境的 bin 目录路径，失败则返回 None"""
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
    """运行 CheckM2 分析单个基因组（精确环境调用）"""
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
        ok(f"CheckM2 完成: {os.path.basename(genome_file)}")
        return True
    except subprocess.CalledProcessError as e:
        fail(f"CheckM2 失败: {genome_file}")
        stderr_msg = e.stderr.decode("utf-8", errors="ignore") if e.stderr else ""
        info(f"STDERR: {stderr_msg}")
        return False


def calc_gc_content(fasta_path):
    """直接从 fasta 文件计算 GC 含量。

    只统计序列中的 A/G/C/T 四种碱基（大小写均可），跳过 ">" 开头的
    header 行以及 N 等其他模糊碱基，GC 含量 = (G+C)/(A+G+C+T) × 100，
    保留两位小数（百分比）。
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
        fail(f"GC 含量计算失败: {fasta_path}: {e}")
        return "N/A"
    total = g + c + at
    if total == 0:
        fail(f"fasta 中未检测到 A/G/C/T 碱基: {fasta_path}")
        return "N/A"
    return round((g + c) / total * 100, 2)


def run_gc_content_report(input_dir, output_dir, force=False):
    """对全部输入基因组生成 GC 含量汇总报告 (01_genome_quality/gc_content.csv)。

    列: Genome_Name, GC_Content(%), ACGT_Total, G_Count, C_Count。
    只统计 A/G/C/T 四种碱基（N 等模糊碱基不计入分母），
    GC 含量 = (G+C)/(A+G+C+T) × 100，百分比形式，保留两位小数。
    """
    gc_dir = os.path.join(output_dir, "01_genome_quality")
    os.makedirs(gc_dir, exist_ok=True)
    gc_csv = os.path.join(gc_dir, "gc_content.csv")
    if not force and os.path.exists(gc_csv):
        skip("[Step 01.1] GC 含量报告 — 已存在，跳过")
        return gc_csv

    genome_files = []
    for ext in (".fna", ".fasta", ".fa", ".FNA", ".FASTA", ".FA"):
        genome_files.extend(glob.glob(os.path.join(input_dir, f"*{ext}")))
    genome_files = sorted(set(genome_files))
    if not genome_files:
        skip("未找到任何基因组文件，跳过 GC 含量报告")
        return None

    step_banner("01.1", "GC 含量汇总报告")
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
            fail(f"GC 含量计算失败: {fa}: {e}")
        total = g + c + at
        gc_pct = round((g + c) / total * 100, 2) if total else "N/A"
        if not total:
            fail(f"fasta 中未检测到 A/G/C/T 碱基: {fa}")
        rows.append({"Genome_Name": name, "GC_Content(%)": gc_pct,
                     "ACGT_Total": total, "G_Count": g, "C_Count": c})
        info(f"[{i}/{len(genome_files)}] {name}: GC = {gc_pct}%  (ACGT {total} bp, G {g}, C {c})")

    pd.DataFrame(rows).to_csv(gc_csv, index=False, encoding="utf-8-sig")
    ok(f"GC 含量报告已保存: {gc_csv}")
    return gc_csv


def parse_checkm2_report(report_path):
    """解析 CheckM2 的 quality_report.tsv"""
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
        fail(f"CheckM2 解析报告出错: {report_path}: {e}")
        return None


def count_rrna_trna(genome_file, rrna_output_dir, env_name="genome_ov", env_mgr=None):
    """统计 rRNA 和 tRNA（精确环境调用）"""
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
        fail(f"barrnap 失败: {genome_file}")

    trna_result = env_mgr.run_tool(env_name, "tRNAscan-SE", ["-B", "-Q", genome_file])

    trna_stdout = trna_result.stdout.decode("utf-8", errors="ignore") if trna_result.stdout else ""
    if trna_result.returncode == 0:
        trna_lines = [l for l in trna_stdout.split("\n") if l and not l.startswith("#") and l.strip()]
        trna_count = len(trna_lines)
    else:
        fail(f"tRNAscan-SE 失败: {genome_file}")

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
        print(f"[Step 01] 在 {input_dir} 中未找到任何基因组文件，跳过。")
        return

    info(f"使用精确路径调用 '{env_name}' 中的工具")
    step_banner(1, f"基因组质量评估 (共 {len(genome_files)} 个基因组)")

    # ══════════════════════════════════════════════════════════
    # Step 1a: CheckM2 批量运行（替代逐个循环，大幅提升效率）
    # ══════════════════════════════════════════════════════════
    checkm2_input_dir = os.path.join(quality_dir, "checkm2_input_all")
    checkm2_output_dir = os.path.join(quality_dir, "checkm2_output_all")
    checkm2_report = os.path.join(checkm2_output_dir, "quality_report.tsv")

    # 准备统一输入目录（所有基因组的符号链接）
    if os.path.exists(checkm2_input_dir):
        shutil.rmtree(checkm2_input_dir)
    os.makedirs(checkm2_input_dir, exist_ok=True)
    for gf in genome_files:
        original_name = os.path.basename(gf)
        # ★ 修复：CheckM2 不识别 .fa 扩展名，统一改为 .fna
        name_root, name_ext = os.path.splitext(original_name)
        if name_ext.lower() == '.fa':
            target_name = name_root + '.fna'
        else:
            target_name = original_name
        target_link = os.path.join(checkm2_input_dir, target_name)
        os.symlink(os.path.abspath(gf), target_link)

    # 判断是否需要运行 CheckM2（支持断点续传）
    need_run_checkm2 = True
    if not force and os.path.exists(checkm2_report):
        try:
            df_existing = pd.read_csv(checkm2_report, sep="\t")
            if len(df_existing) >= len(genome_files):
                need_run_checkm2 = False
                skip(f"CheckM2 批量结果已存在 ({len(df_existing)} 个基因组)，跳过运行")
        except Exception:
            need_run_checkm2 = True

    if need_run_checkm2:
        if os.path.exists(checkm2_output_dir):
            shutil.rmtree(checkm2_output_dir)
        os.makedirs(checkm2_output_dir, exist_ok=True)

        info(f"正在批量运行 CheckM2 (共 {len(genome_files)} 个基因组)...")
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
            ok("CheckM2 批量运行完成")
        except subprocess.CalledProcessError as e:
            fail("CheckM2 批量运行失败")
            stderr_msg = e.stderr.decode("utf-8", errors="ignore") if e.stderr else ""
            info(f"STDERR: {stderr_msg}")

    # 解析 CheckM2 批量报告
    checkm2_results = {}
    if os.path.exists(checkm2_report):
        try:
            df_checkm2 = pd.read_csv(checkm2_report, sep="\t")
            for _, row in df_checkm2.iterrows():
                # CheckM2 Name 列为文件名（不含后缀），如 P_damselae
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
            ok(f"CheckM2 报告解析完成: {len(checkm2_results)} 个基因组")
        except Exception as e:
            fail(f"解析 CheckM2 报告失败: {e}")
    else:
        fail("未找到 CheckM2 报告文件，所有基因组将缺失质量信息")

    # ══════════════════════════════════════════════════════════
    # Step 1b: rRNA/tRNA 逐个统计 + 汇总结果
    # ══════════════════════════════════════════════════════════
    results = []
    for idx, genome_file in enumerate(genome_files, 1):
        name = os.path.basename(genome_file)
        genome_base = os.path.splitext(name)[0]
        info(f"[{idx}/{len(genome_files)}] rRNA/tRNA 分析: {name}")

        r5, r16, r23, rtotal, trna = count_rrna_trna(
            genome_file, rrna_dir, env_name=env_name, env_mgr=env_mgr)

        # 从批量结果中查找（兼容 Name 列含/不含后缀）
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
            ok(f"{name} — 完整性 {checkm2_info['Completeness']}, 污染 {checkm2_info['Contamination']}, rRNA {rtotal}, tRNA {trna}")
        else:
            fail(f"{name} — CheckM2 结果未找到")

    # 清理中间文件
    if os.path.exists(checkm2_input_dir):
        try:
            shutil.rmtree(checkm2_input_dir)
        except Exception:
            pass
    # 清理旧版本遗留的逐个基因组临时目录
    for old_dir in glob.glob(os.path.join(quality_dir, "checkm2_tmp_*")):
        try:
            shutil.rmtree(old_dir)
        except Exception:
            pass
    for old_dir in glob.glob(os.path.join(quality_dir, "checkm2_input_*")):
        if old_dir != checkm2_input_dir:  # 不删刚创建的（虽然上面已删，保险起见）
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
        ok("基因组质量统计已保存")
    ok(f"rRNA 序列已保存至: {rrna_dir}")


def run_prodigal(input_dir, output_dir, threads, env_mgr):
    """运行 Prodigal 蛋白预测"""
    prodigal_dir = os.path.join(output_dir, "02_prodigal")
    prodigal_done = os.path.exists(prodigal_dir) and len(glob.glob(os.path.join(prodigal_dir, "*.faa"))) > 0
    if prodigal_done:
        skip("[Step 02] Prodigal 蛋白预测 — 已跳过")
        return
        
    os.makedirs(prodigal_dir, exist_ok=True)
    fna_files = []
    for ext in (".fna", ".fasta", ".fa", ".FNA", ".FASTA", ".FA"):
        fna_files.extend(glob.glob(os.path.join(input_dir, f"*{ext}")))
    fna_files = sorted(set(fna_files))
    if not fna_files:
        fail(f"在 {input_dir} 中未找到任何基因组文件！")
        return
        
    step_banner(2, f"Prodigal 蛋白预测 (共 {len(fna_files)} 个基因组)")
        
    for idx, fna in enumerate(fna_files, 1):
        base = os.path.splitext(os.path.basename(fna))[0]
        faa = os.path.join(prodigal_dir, f"{base}.faa")
        faa_tmp = os.path.join(prodigal_dir, f"{base}.tmp.faa")
        if os.path.exists(faa):
            skip(f"[{idx}/{len(fna_files)}] {base}")
            continue
        info(f"[{idx}/{len(fna_files)}] 正在预测: {base}")
        result = env_mgr.run_tool("genome_wf", "prodigal", ["-i", fna, "-a", faa_tmp, "-p", "single", "-q"],
                                  log_file=GLOBAL_LOG_FILE, spinner_name=f"Prodigal {base}")
        if result.returncode != 0:
            fail(f"Prodigal 失败: {base}")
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
        ok(f"[{idx}/{len(fna_files)}] {base} ({count - 1} 个基因)")
    done("Prodigal 蛋白预测全部完成")


def run_cmd(cmd, step_name, check_file=None, env=None, cwd=None):
    """运行Shell命令并支持断点续传（自动转圈等待并记录日志）"""
    global GLOBAL_LOG_FILE
    if check_file and os.path.exists(check_file):
        skip(f"[{step_name}] {os.path.basename(check_file)}，跳过")
        return
    is_shell = isinstance(cmd, str)
    if GLOBAL_LOG_FILE:
        if not run_tool_with_spinner(cmd, step_name, GLOBAL_LOG_FILE, shell=is_shell, env=env, cwd=cwd):
            sys.exit(1)
    else:
        try:
            subprocess.run(cmd, shell=is_shell, check=True, env=env, cwd=cwd)
        except subprocess.CalledProcessError as e:
            fail(f"[{step_name}] 运行失败: {e}")
            sys.exit(1)


def read_fasta(file_path, extract_species=False):
    """读取FASTA文件，extract_species=True时自动提取物种名"""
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
                # 解析我们在Prodigal步骤中自定义的 "Species|GeneID" 格式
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
    """将多个单拷贝基因比对结果首尾相连拼成Supermatrix，并生成分区文件"""
    taxa = set()
    aln_data = {}
    aln_lengths = {}  # ★ 新增：记录每个基因比对后的长度
    for aln in aln_files:
        seqs = read_fasta(aln, extract_species=True)
        taxa.update(seqs.keys())
        aln_data[aln] = seqs
        aln_lengths[aln] = len(list(seqs.values())[0]) if seqs else 0  # ★ 新增

    concat_seqs = {t: "" for t in taxa}
    for aln in aln_files:
        seqs = aln_data[aln]
        aln_len = aln_lengths[aln]  # ★ 修改：使用记录的长度
        for t in taxa:
            if t in seqs:
                concat_seqs[t] += seqs[t]
            else:
                # 处理可能缺失的序列，用 '-' 补齐
                concat_seqs[t] += "-" * aln_len

    with open(out_fasta, "w") as f:
        for t, seq in concat_seqs.items():
            f.write(f">{t}\n{seq}\n")
            
    # ★ 新增：如果提供了分区文件输出路径，则生成 partitions.nex (NEXUS格式)
    if out_partition:
        offset = 1  # IQ-TREE 分区坐标从 1 开始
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
    """将FASTA转换为MCMCtree需要的Phylip格式"""
    seqs = read_fasta(fasta_file)
    num_seqs = len(seqs)
    if num_seqs == 0: return
    seq_len = len(list(seqs.values())[0])
    with open(phylip_file, 'w') as f:
        f.write(f" {num_seqs} {seq_len}\n")
        for name, seq in seqs.items():
            # ★ 核心铁律：PAML MCMCtree 要求树和序列的名字绝对字面一致！
            # 如果树中有 V_chol@0.0，序列中也必须是 V_chol@0.0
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
                # ★ 收集 tip 校准映射，供 fasta_to_phylip 使用
                if targets and cal_str:
                    tip_calib_map[targets[0]] = cal_str
                calibrations.append({'type': cal_type, 'targets': targets, 'string': cal_str})
            else:
                calibrations.append({'type': cal_type, 'targets': targets, 'string': cal_str})
    return calibrations, outgroups, tip_calib_map


def format_mcmctree_tree(in_tree, out_tree, rename_map=None, calibrations=None, outgroups=None):
    """通用 MCMCtree 树处理函数：注入校准点并导出纯净 Newick"""
    from Bio import Phylo as BioPhylo

    # 1. 读取树
    try:
        tree = BioPhylo.read(in_tree, 'newick')
    except Exception as e:
        fail(f"读取树文件失败: {e}")
        return

    # 2. 清洗树：去除枝长、置信度、注释
    for clade in tree.find_clades():
        clade.branch_length = None
        clade.confidence = None
        clade.comment = None

    # 3. 外群处理与根节点二叉化
    if outgroups:
        og_tips = [t for t in tree.get_terminals() if t.name in outgroups]
        if len(og_tips) >= 1:
            mrca_og = og_tips[0] if len(og_tips) == 1 else tree.common_ancestor(og_tips)
            if mrca_og != tree.root:
                tree.root_with_outgroup(mrca_og)
                info(f"已以外群 {[t.name for t in og_tips]} 重根化树结构")
            else:
                info("外群已在根节点，无需重根")
        else:
            info(f"警告: 未在树中找到指定的外群 {outgroups}，跳过二叉化")

    # 4. 注入校准点（直接追加到节点名，不用UUID标记）
    root_calibration = None  # ★ 关键：初始化根校准变量
    
    if calibrations:
        for cal in calibrations:
            target_clade = None
            cal_type = cal['type']
            targets = cal['targets']
            cal_str = cal['string']
            needs_quote = not cal_str.startswith('@')

            if cal_type == 'root':
                # 根校准不设置到节点名，保存到变量稍后追加到树末尾
                root_calibration = f"'{cal_str}'" if needs_quote else cal_str
                info(f"注入校准: 类型=root, 目标={targets}, 规则={cal_str}")
                continue  # ★ 跳过后续节点名设置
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
                info(f"注入校准: 类型={cal_type}, 目标={targets}, 规则={cal_str}")
            else:
                fail(f"未能找到校准目标: 类型={cal_type}, 目标={targets}")

    # 5. 应用重命名映射（保留@后的tip校准后缀）
    if rename_map:
        for clade in tree.get_terminals():
            if clade.name:
                base_name = clade.name.split('@')[0]
                if base_name in rename_map:
                    suffix = clade.name[len(base_name):]
                    clade.name = rename_map[base_name] + suffix

    # 6. 自写递归导出Newick（不经过BioPython写，不加引号，不丢字符）
    def _clade_to_newick(clade):
        if clade.is_terminal():
            return clade.name or ""
        parts = [_clade_to_newick(c) for c in clade.clades]
        inner = ",".join(parts)
        node_label = clade.name or ""
        return f"({inner}){node_label}"

    newick_str = _clade_to_newick(tree.root)

    # 7. 追加根校准（必须在末尾分号之前）
    if root_calibration:
        newick_str += root_calibration
    if not newick_str.endswith(';'):
        newick_str += ';'

    num_taxa = len(tree.get_terminals())
    with open(out_tree, 'w') as f:
        f.write(f"{num_taxa} 1\n{newick_str}\n")
    ok(f"树处理完成: 保留 {num_taxa} 个物种, 结构已规范化")


# MCMCtree aaRatefile: CLI --aa-ratefile 优先，其次 PAML_DAT 环境变量，
# 再探测当前 conda 环境 (sys.prefix)/dat/lg.dat；都不存在时回退裸名并警告
_CLI_AA_RATEFILE = None
_AA_RATEFILE_CACHE = {"path": None, "warned": False}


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
        info("警告: 未找到 lg.dat (尝试过 --aa-ratefile / PAML_DAT / conda env dat/)，"
             "ctl 中使用相对路径 lg.dat，请确认 mcmctree 工作目录下存在该文件")
        _AA_RATEFILE_CACHE["warned"] = True
    _AA_RATEFILE_CACHE["path"] = "lg.dat"
    return "lg.dat"


def generate_mcmctree_ctl(ctl_file, seq_file, tree_file, usedata=3, rho=0.1,
                          rgene_gamma_str="1 1", sigma2_gamma_str="1 1",
                          burnin=2000000, nsample=40000):
    """生成 MCMCtree 的控制文件 (支持自定义先验和迭代次数)"""
    ctl_content = f""" seed = -1
 seqfile = {os.path.basename(seq_file)}
 treefile = {os.path.basename(tree_file)}
 outfile = out.txt
 ndata = 1
 seqtype = 2 * 2: AAs
 usedata = {usedata} * <--- 动态设置 usedata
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
    """计算有效样本量"""
    n = len(trace)
    if n < 2:
        return n
    trace = np.array(trace) - np.mean(trace)
    # 计算自相关
    fft_result = np.fft.fft(trace, n=2*n)
    acf = np.fft.ifft(fft_result * np.conjugate(fft_result))[:n].real
    acf = acf / acf[0]
    # 确定截断点
    positive = True
    t = 1
    while t < n and positive:
        positive = acf[t] > 0.05
        t += 1
    return max(1, n / (1 + 2 * np.sum(acf[1:t])))

def calculate_gelman_rubin(chains):
    """计算 Gelman-Rubin R̂ (简化版)"""
    m = len(chains)
    if m < 2:
        return float('nan')
    n = min(len(c) for c in chains)
    if n < 2:
        return float('nan')
    
    chain_means = [np.mean(c[:n]) for c in chains]
    chain_vars = [np.var(c[:n], ddof=1) for c in chains]
    
    overall_mean = np.mean(chain_means)
    B = n * np.var(chain_means, ddof=1)  # 组间方差
    W = np.mean(chain_vars)             # 组内方差
    
    if W == 0:
        return float('nan')
    
    var_hat = ((n - 1) / n) * W + (1 / n) * B
    R_hat = np.sqrt(var_hat / W)
    return R_hat


def run_mcmctree_convergence(mcmctree_dir, seq_file, tree_file, calibrations, outgroups, tip_calib_map, threads, env_mgr):
    """Step 09.3: 运行 5 条独立 MCMC 链 + 6链联合收敛诊断 (R̂ & ESS)"""
    conv_dir = os.path.join(mcmctree_dir, "convergence")
    summary_csv = os.path.join(conv_dir, "convergence_summary.csv")
    if os.path.exists(summary_csv):
        skip("[Step 09.3] MCMC 收敛诊断 — 已完成，跳过")
        return

    step_banner(9.3, "运行 5 条独立 MCMC 链并计算 R̂ / ESS")
    os.makedirs(conv_dir, exist_ok=True)

    master_bv = os.path.join(mcmctree_dir, "in.BV")
    if not os.path.exists(master_bv):
        fail("缺少主分析的 in.BV，无法进行快速收敛诊断，请先完成 Step 9")
        return

    n_chains = 5
    all_chains = {}
    
    # ★ 定义5条链的种子：前3次-1(随机)，后2次固定(可重复)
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
            # ★ 覆盖种子设置
            if seeds[i-1] != -1:
                with open(ctl_file, 'r') as f:
                    ctl_content = f.read()
                ctl_content = ctl_content.replace('seed = -1', f'seed = {seeds[i-1]}')
                with open(ctl_file, 'w') as f:
                    f.write(ctl_content)

            info(f"运行独立链 {i}/{n_chains} (seed={seeds[i-1]})...")
            exe = "mamba" if shutil.which("mamba") else "conda"
            cmd = f"cd {chain_dir} && {exe} run -n genome_wf mcmctree mcmctree.ctl"
            run_cmd(cmd, f"MCMCtree_Conv_Chain_{i}")

        # 解析 mcmc.txt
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
                fail(f"解析链 {i} 失败: {e}")

    if len(all_chains) < 2:
        fail("成功运行的链数不足2条，无法计算 R̂")
        return

    # ★ 加入主分析链一起计算 R̂ 和 ESS (共 6 条链)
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
            info("已加入主分析链，共 6 条链进行收敛诊断")
        except Exception as e:
            fail(f"解析主分析链失败: {e}")

    # 计算 ESS 和 R̂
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
        ok(f"收敛诊断完成 (6条链): 所有节点 R̂<1.05 且 ESS>200")
    else:
        info(f"收敛诊断完成 (6条链): {n_warn} 个节点需关注 (R̂>1.05 或 ESS<200)，详见: {summary_csv}")


def run_mcmctree_usedata_comparison(mcmctree_dir, seq_file, tree_file, calibrations, outgroups, tip_calib_map, threads, env_mgr):
    """Step 09.5: 近似似然稳定性分析 (主链 vs 5条辅助链)"""
    comp_dir = os.path.join(mcmctree_dir, "usedata_stability")
    summary_csv = os.path.join(comp_dir, "stability_summary.csv")
    if os.path.exists(summary_csv):
        skip("[Step 09.5] 稳定性分析 — 已完成，跳过")
        return

    step_banner(9.5, "近似似然稳定性分析 (主链 vs 5条辅助链)")
    os.makedirs(comp_dir, exist_ok=True)

    main_mcmc = os.path.join(mcmctree_dir, "mcmc.txt")
    if not os.path.exists(main_mcmc):
        fail("缺少主分析 mcmc.txt，无法进行稳定性分析")
        return

    # 读取主链
    try:
        df_main = pd.read_csv(main_mcmc, sep='\t', comment='#')
        burnin = int(len(df_main) * 0.25)
        t_cols = [c for c in df_main.columns if c.startswith('t_')]
        main_means = {col: df_main.iloc[burnin:][col].mean() for col in t_cols}
    except Exception as e:
        fail(f"解析主分析链失败: {e}")
        return

    all_results = []
    conv_dir = os.path.join(mcmctree_dir, "convergence")
    
    # 读取5条辅助链，逐一与主链对比
    for i in range(1, 6):
        chain_dir = os.path.join(conv_dir, f"chain_{i}")
        mcmc_file = os.path.join(chain_dir, "mcmc.txt")
        if not os.path.exists(mcmc_file):
            info(f"辅助链 {i} 结果不存在，跳过对比")
            continue
        
        try:
            df_chain = pd.read_csv(mcmc_file, sep='\t', comment='#')
            burnin = int(len(df_chain) * 0.25)
            t_cols_chain = [c for c in df_chain.columns if c.startswith('t_')]
            chain_means = {col: df_chain.iloc[burnin:][col].mean() for col in t_cols_chain}
            
            # 计算主链 vs 辅助链的差异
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
                ok(f"主链 vs 辅助链 {i}: 平均差异 {mean_diff:.2f}%, 最大差异 {max_diff:.2f}%")
                
        except Exception as e:
            fail(f"解析辅助链 {i} 失败: {e}")

    if all_results:
        df_summary = pd.DataFrame(all_results)
        df_summary.to_csv(summary_csv, index=False)
        
        # 计算总体稳定性
        all_diffs = df_summary['Diff_Pct'].values
        mean_diff = np.mean(all_diffs)
        max_diff = np.max(all_diffs)
        
        ok(f"稳定性分析完成: 5条链平均差异 {mean_diff:.2f}%, 最大差异 {max_diff:.2f}%")
        if mean_diff < 5:
            ok("✔ 近似似然方法结果稳定，分歧时间估计可靠 (平均偏差 < 5%)")
        else:
            info("⚠ 主链与辅助链差异较大，建议检查收敛性或增加迭代次数")
    else:
        fail("未能提取任何辅助链结果进行稳定性分析")


def run_mcmctree_prior_sensitivity(mcmctree_dir, seq_file, tree_file, calibrations, outgroups, tip_calib_map, threads, env_mgr):
    """Step 09.4: 先验敏感性分析 (rgene_gamma & sigma2_gamma)"""
    prior_dir = os.path.join(mcmctree_dir, "prior_sensitivity")
    summary_csv = os.path.join(prior_dir, "prior_sensitivity_summary.csv")
    
    if os.path.exists(summary_csv):
        skip("[Step 09.4] 先验敏感性分析 — 已完成，跳过")
        return

    step_banner(9.4, "先验敏感性分析 (不同 rgene_gamma / sigma2_gamma)")
    os.makedirs(prior_dir, exist_ok=True)

    master_bv = os.path.join(mcmctree_dir, "in.BV")
    if not os.path.exists(master_bv):
        fail("缺少主分析的 in.BV，无法进行先验敏感性分析")
        return

    # 定义测试组: (名称, rgene_gamma, sigma2_gamma)
    test_sets = [
        ("default_1_1", "1 1", "1 1"),       # 默认
        ("broad_0_5_0_5", "0.5 0.5", "0.5 0.5"), # 更宽的先验
        ("tight_2_2", "2 2", "2 2")            # 更紧的先验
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
            # 修改 generate_mcmctree_ctl 调用，传入自定义先验
            generate_mcmctree_ctl(ctl_file, os.path.basename(seq_file), os.path.basename(tree_file), 
                                  usedata=2, rgene_gamma_str=rgene, sigma2_gamma_str=sigma2)
            
            info(f"运行先验测试: {name} (rgene={rgene}, sigma2={sigma2})...")
            exe = "mamba" if shutil.which("mamba") else "conda"
            cmd = f"cd {test_dir} && {exe} run -n genome_wf mcmctree mcmctree.ctl"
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
                fail(f"解析先验测试 {name} 失败: {e}")

    if all_results:
        pd.DataFrame(all_results).to_csv(summary_csv, index=False)
        ok(f"先验敏感性分析完成，结果已保存: {summary_csv}")


def summarize_sensitivity_results(sens_dirs, burnin_frac=0.25):
    """
    读取多个敏感性分析目录下的 mcmc.txt，提取所有 t_ 参数的后验统计量。
    返回两个 DataFrame：
        df_long : tidy 格式 (Node, rho, Mean, Median, Lower95HPD, Upper95HPD)
        df_wide : 宽表格式 (Node | rho_0.01_Mean ...)
    """
    records = []
    for rho, dirpath in sens_dirs.items():
        mcmc_file = os.path.join(dirpath, "mcmc.txt")
        if not os.path.exists(mcmc_file):
            fail(f"敏感性分析目录 {dirpath} 缺少 mcmc.txt，跳过 rho={rho}")
            continue
        try:
            df = pd.read_csv(mcmc_file, sep='\t', comment='#')
            # 去掉 burn-in
            n_burn = int(len(df) * burnin_frac)
            post = df.iloc[n_burn:]
            # 提取所有 t_ 开头的列
            t_cols = [c for c in post.columns if c.startswith('t_')]
            if not t_cols:
                fail(f"mcmc.txt 中未找到任何 t_ 列 (rho={rho})")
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
            fail(f"处理 {mcmc_file} 失败: {e}")
    
    if not records:
        return None, None
    
    df_long = pd.DataFrame(records)
    # 宽表：多级列
    df_wide = df_long.pivot(index='Node', columns='rho', 
                           values=['Mean', 'Median', 'Lower95HPD', 'Upper95HPD'])
    df_wide.columns = ['_'.join(str(x) for x in col).strip() for col in df_wide.columns.values]
    df_wide = df_wide.reset_index()
    return df_long, df_wide

def calculate_branch_rates(tree_time_file, tree_ml_file):
    """
    基于时间树和ML树的共同拓扑，计算每个分支的氨基酸替代速率 (subst/Myr)。
    返回 DataFrame，列: parent, child, time_myr, subst, rate
    """
    from Bio import Phylo
    import pandas as pd
    import numpy as np
    import io

    def read_tree(filename):
        """自动识别 nexus 或 newick 格式并读取第一棵树"""
        with open(filename, 'r') as f:
            first_line = f.readline().strip()
        if first_line.startswith('#NEXUS'):
            format = 'nexus'
        else:
            format = 'newick'
        trees = list(Phylo.parse(filename, format))
        if not trees:
            fail(f"无法从 {filename} 解析任何树")
            return None
        return trees[0]

    t_time = read_tree(tree_time_file)
    t_ml   = read_tree(tree_ml_file)
    if t_time is None or t_ml is None:
        return None

    # 清理叶子名称（去掉引号，空格转下划线）
    for tree in [t_time, t_ml]:
        for leaf in tree.get_terminals():
            name = leaf.name.strip("'\"")
            name = name.replace(" ", "_")
            leaf.name = name

    # 调试信息
    time_leaves = sorted([leaf.name for leaf in t_time.get_terminals()])
    ml_leaves = sorted([leaf.name for leaf in t_ml.get_terminals()])
    info(f"时间树叶子数: {len(time_leaves)}, ML树叶子数: {len(ml_leaves)}")
    if time_leaves != ml_leaves:
        info("时间树叶子前5: " + ", ".join(time_leaves[:5]))
        info("ML树叶子前5:   " + ", ".join(ml_leaves[:5]))
        diff = set(time_leaves).symmetric_difference(set(ml_leaves))
        info(f"叶子名称差异: {diff}")

    # 为内部节点赋予唯一名称
    def label_internal_nodes(tree, prefix):
        count = 0
        for clade in tree.find_clades(order='postorder'):
            if clade.is_terminal():
                continue
            clade.name = f"{prefix}_{count}"
            count += 1

    label_internal_nodes(t_time, "T")
    label_internal_nodes(t_ml, "M")

    # 预计算叶子集
    def add_leaf_sets(tree):
        for clade in tree.find_clades(order='postorder'):
            if clade.is_terminal():
                clade._leaf_set = frozenset([clade.name])
            else:
                clade._leaf_set = frozenset.union(*[c._leaf_set for c in clade.clades])

    add_leaf_sets(t_time)
    add_leaf_sets(t_ml)

    # 建立 ML 树叶子集到分支的映射
    ml_leafset_to_clade = {}
    for clade in t_ml.find_clades():
        ml_leafset_to_clade[clade._leaf_set] = clade

    # 遍历时间树所有非根分支，计算速率
    records = []
    for clade_t in t_time.find_clades():
        if clade_t == t_time.root:
            continue
        time_len = clade_t.branch_length if clade_t.branch_length else 0.0
        time_myr = time_len * 100.0           # MCMCtree 单位 100 Myr → Myr
        leaf_set = clade_t._leaf_set
        if leaf_set not in ml_leafset_to_clade:
            continue
        clade_ml = ml_leafset_to_clade[leaf_set]
        subst = clade_ml.branch_length if clade_ml.branch_length else 0.0
        if time_myr <= 0:
            continue
        rate = subst / time_myr

        # 父节点名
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
        fail("未能计算出任何分支速率，检查上方调试信息")
        return None

    df = pd.DataFrame(records)
    return df

def generate_molecular_rate_plot(tree_time_file, tree_ml_file, output_pdf, env_mgr):
    """
    生成分子进化速率树图（所有分支均标注速率值）。
    """
    import os, subprocess
    from Bio import Phylo as BioPhylo

    out_dir = os.path.dirname(output_pdf)
    os.makedirs(out_dir, exist_ok=True)

    # 1. 将时间树转换为带内部节点标签的纯 Newick 文件
    info("准备时间树文件（含内部节点标签）...")
    time_tree_nwk = os.path.join(out_dir, "time_tree.nwk")
    try:
        with open(tree_time_file, 'r') as f:
            first_line = f.readline().strip()
        fmt = 'nexus' if first_line.startswith('#NEXUS') else 'newick'
        t_time_raw = list(BioPhylo.parse(tree_time_file, fmt))[0]
        # 给内部节点打上与 calculate_branch_rates 相同的标签 T_0, T_1, …
        count = 0
        for clade in t_time_raw.find_clades(order='postorder'):
            if not clade.is_terminal():
                clade.name = f"T_{count}"
                count += 1
        BioPhylo.write(t_time_raw, time_tree_nwk, 'newick')
    except Exception as e:
        fail(f"时间树转换失败: {e}")
        return

    # 2. 计算分支速率
    info("计算分支替代速率...")
    df_rates = calculate_branch_rates(tree_time_file, tree_ml_file)  # 仍用原文件
    if df_rates is None or df_rates.empty:
        skip("无法计算分支速率，可能是树拓扑不匹配")
        return

    # 3. 写入速率 CSV
    rate_csv = os.path.join(out_dir, "branch_rates_tmp.csv")
    df_rates.to_csv(rate_csv, index=False)

    # 4. 生成 R 绘图脚本（所有大括号都用了 {{ 转义）
    r_script = os.path.join(out_dir, "plot_mol_rate.R")
    script_content = f'''#!/usr/bin/env Rscript
options(warn=-1)
suppressMessages(suppressPackageStartupMessages({{
    library(ape)
    library(ggtree)
    library(ggplot2)
    library(dplyr)
}}))

cat(" -> 读取时间树与速率数据...\\n")
tree <- read.tree("{os.path.abspath(time_tree_nwk)}")
rate_df <- read.csv("{os.path.abspath(rate_csv)}", stringsAsFactors = FALSE)
cat(" -> 共 ", nrow(rate_df), " 个分支\\n")

# 确保内部节点标签存在
if (is.null(tree$node.label) || length(tree$node.label) != tree$Nnode) {{
    stop("时间树缺少内部节点标签，请检查转换步骤")
}}

# 构建所有标签（叶子 + 内部节点）到节点编号的映射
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
cat(" -> 匹配到 ", nrow(rate_df), " 个分支用于标注\\n")

# 准备 ggtree 所需数据（需要 node 列）
plot_data <- rate_df[, c("node_id", "rate")]
colnames(plot_data)[1] <- "node"

# 绘图，所有分支标注数值
p <- ggtree(tree, aes(color = rate), size = 1) %<+% plot_data +
    scale_color_gradientn(colors = c("blue", "yellow", "red"), name = "Rate\\n(subst/Myr)") +
    geom_tiplab(size = 3, offset = 0.02) +
    geom_text(aes(label = ifelse(!is.na(rate), round(rate, 4), "")),
              vjust = -0.5, size = 2.5, color = "black") +
    theme_tree2() +
    labs(title = "Molecular Evolutionary Rate Tree (subst/Myr per branch)")

ggsave("{os.path.abspath(output_pdf)}", plot = p, width = 14, height = 10, limitsize = FALSE)
cat(" ✔ 分子速率树已保存\\n")
'''

    with open(r_script, 'w') as f:
        f.write(script_content)

    # 5. 运行 R 脚本
    info("调用 R 绘制分子速率树...")
    result = env_mgr.run_with_conda_run(
        "genome_wf",
        f"Rscript {os.path.basename(r_script)}",
        cwd=out_dir,
        capture_output=True, text=True
    )
    if result.returncode == 0:
        ok(f"分子速率树已保存: {output_pdf}")
    else:
        fail("R 绘图失败")
        if result.stderr:
            info(result.stderr)
                
# ==============================================================================
# ===================== 碳/氮/硫代谢基因集定义 ================================
# ==============================================================================
METABOLISM_KO_GENES = {
    # ======================== 碳代谢 Carbon ========================
    "Carbon": {
        "Glycolysis_gluconeogenesis": [
            "K00134", "K00150", "K00844", "K00845", "K00850", "K00873", "K00886", "K00918",
            "K00927", "K01086", "K01596", "K01610", "K01622", "K01623", "K01624", "K01689",
            "K01803", "K01810", "K01834", "K02446", "K03841", "K04041", "K06859", "K08074",
            "K11389", "K11532", "K11645", "K12406", "K12407", "K13810", "K15633", "K15634",
            "K15635", "K15916", "K16305", "K16306", "K16370", "K21071", "K24182", "K25026",
            "K27394", "K28849"
        ],
        "citrate_cycle": [
            "K00024", "K00025", "K00026", "K00030", "K00031", "K00116", "K00164", "K00174",
            "K00175", "K00176", "K00177", "K00234", "K00235", "K00236", "K00237", "K00239",
            "K00240", "K00241", "K00242", "K00244", "K00245", "K00246", "K00247", "K00382",
            "K00658", "K01616", "K01647", "K01659", "K01676", "K01677", "K01678", "K01679",
            "K01681", "K01682", "K01899", "K01900", "K01902", "K01903", "K05942", "K18118",
            "K18859", "K18860", "K25801", "K27802"
        ],
        "Pentose_phosphate_pathway": [
            "K00033", "K00036", "K00615", "K00616", "K01057", "K01783", "K01807", "K01808",
            "K01810", "K06859", "K07404", "K13810", "K13937", "K15916", "K19243"
        ],
        "Pentose_and_glucuronate_interconversions": [
            "K00002", "K00008", "K00012", "K00040", "K00041", "K00699", "K00854", "K00874",
            "K01195", "K01625", "K01685", "K01686", "K01812", "K03331", "K08323", "K13247",
            "K14756", "K16849", "K16850", "K17463", "K28954"
        ],
        "Fructose_and_mannose_metabolism": [
            "K00225", "K00844", "K00966", "K00971", "K01711", "K01809", "K01840", "K02377",
            "K10046", "K10047", "K14190", "K15778", "K15856", "K15916", "K16011", "K16881",
            "K17497", "K17744", "K22252", "K28465"
        ],
        "Galactose_metabolism": [
            "K00849", "K00965", "K01784", "K01785"
        ],
        "Ascorbate_and_aldarate_metabolism": [
            "K00002", "K00012", "K00103", "K00225", "K00699", "K00963", "K00966", "K01053",
            "K01195", "K01809", "K02821", "K02822", "K03077", "K03078", "K03079", "K03475",
            "K03476", "K10046", "K10047", "K14190", "K17497", "K17744"
        ],
        "Starch_and_sucrose_metabolism": [
            "K00688", "K00693", "K00700", "K00703", "K00705", "K00750", "K00963", "K00975",
            "K01196", "K01200", "K01214", "K01236", "K01835", "K02438", "K06044", "K13679",
            "K15778", "K15779", "K16149", "K16150", "K16153", "K20812", "K22451"
        ],
        "Inositol_phosphate_metabolism": [
            "K00888", "K00889", "K00911", "K00913", "K00915", "K01092", "K01106", "K01107",
            "K01109", "K01116", "K01765", "K05857", "K05858", "K05859", "K05860", "K05861",
            "K10572", "K13711", "K13712", "K19801"
        ],
        "Pyruvate_metabolism": [
            "K00161", "K00162", "K00163", "K00169", "K00170", "K00171", "K00172", "K00189",
            "K00382", "K00627", "K03737", "K13997", "K21682", "K28726", "K28727", "K28728",
            "K28729"
        ],
        "Glyoxylate_and_dicarboxylate_metabolism": [
            "K00023", "K00024", "K00025", "K00026", "K00031", "K00261", "K00626", "K01637",
            "K01638", "K01647", "K01659", "K01681", "K01682", "K01846", "K01847", "K01965",
            "K01966", "K04835", "K05606", "K08691", "K14446", "K14447", "K14448", "K14449",
            "K14451", "K17865", "K19268", "K19280", "K19281", "K19282", "K27802"
        ],
        "Propanoate_metabolism": [
            "K00024", "K00116", "K00140", "K00232", "K00239", "K00240", "K00241", "K00242",
            "K00244", "K00245", "K00246", "K00247", "K00248", "K01637", "K01659", "K01676",
            "K01677", "K01678", "K01679", "K01682", "K01720", "K01847", "K01848", "K01849",
            "K01964", "K01965", "K01966", "K03417", "K05605", "K05606", "K07511", "K09788",
            "K11263", "K14729", "K15036", "K15037", "K18472", "K18859", "K18860", "K19312",
            "K20455", "K22568", "K23146", "K27094", "K27095", "K27802"
        ],
        "Butanoate_metabolism": [
            "K00019", "K00135", "K00139", "K00626", "K00823", "K01574", "K01580", "K01640",
            "K01641", "K07250", "K13524", "K16871", "K17761"
        ],
        "C5_Branched_dibasic_acid_metabolism": [
            "K00052", "K01703", "K01704", "K09011"
        ],
        "Sulfoquinovose_metabolism": [
            "K01671", "K08318", "K18478", "K18479", "K25985", "K26057", "K26058", "K28631",
            "K28632", "K28633", "K28634", "K28635", "K28637", "K28644", "K28645", "K28646",
            "K28652"
        ],
    },

    # ======================== 氮代谢 Nitrogen ========================
    "Nitrogen": {
        "Dissimilatory_nitrate_reduction": [
            "K00362", "K00363", "K00370", "K00371", "K00374", "K02567", "K02568", "K03385",
            "K15876"
        ],
        "Assimilatory_nitrate_reduction": [
            "K00360", "K00361", "K00366", "K00367", "K00372", "K10534", "K17877", "K26138",
            "K26139"
        ],
        "Denitrification": [
            "K00368", "K00370", "K00371", "K00374", "K00376", "K02305", "K02567", "K02568",
            "K04561", "K15864"
        ],
        "Nitrogen_fixation": [
            "K00531", "K02586", "K02588", "K02591", "K22896", "K22897", "K22898", "K22899"
        ],
        "Nitrification": [
            "K10535", "K10945", "K10946", "K28504"
        ],
        "Anammox": [
            "K00368", "K15864", "K20932", "K20933", "K20934", "K20935"
        ],
    },

    # ======================== 硫代谢 Sulfur ========================
    "Sulfur": {
        "Assimilatory_sulfate_reduction": [
            "K00380", "K00381", "K00390", "K00392", "K00860", "K00955", "K00956", "K00957",
            "K00958"
        ],
        "Dissimilatory_sulfate_reduction": [
            "K00394", "K00395", "K00958", "K11180", "K11181", "K27187", "K27188", "K27189",
            "K27190", "K27191", "K27196"
        ],
        "SOX_system": [
            "K17222", "K17223", "K17224", "K17225", "K17226", "K17227", "K22622"
        ],
        "S4I_pathway": [
            "K05908", "K16936", "K16937", "K19713", "K27925"
        ],
        "Sulfur_reduction": [
            "K17219", "K17220", "K17221", "K18367"
        ],
        "Sulfide_oxidation": [
            "K17229", "K17230"
        ],
    },
}
        
# ==============================================================================
# =================== CAZy 碳水化合物活性酶类别定义 ============================
# ==============================================================================
CAZY_CLASS_MAP = {
    "GH":  "Glycoside Hydrolases",
    "GT":  "Glycosyl Transferases",
    "PL":  "Polysaccharide Lyases",
    "CE":  "Carbohydrate Esterases",
    "AA":  "Auxiliary Activities",
    "CBM": "Carbohydrate-Binding Modules",
}

CAZY_CLASS_COLORS = {
    "GH":  "#E64B35",
    "GT":  "#4DBBD5",
    "PL":  "#00A087",
    "CE":  "#F39B7F",
    "AA":  "#8491B4",
    "CBM": "#FEC44F",
}

# ==============================================================================
# ============ KEGG Pathway 完整层级分类（自动解析器）==========================
# ==============================================================================
# 数据来源: https://www.genome.jp/kegg/pathway.html
#
# 层级结构:
#   Level 1 (7类):  Metabolism, Genetic Information Processing,
#                   Environmental Information Processing, Cellular Processes,
#                   Organismal Systems, Human Diseases, Drug Development
#   Level 2 (60类): Carbohydrate metabolism, Signal transduction, Immune system, ...
#
# 最终字典格式: KEGG_PATHWAY_HIERARCHY["00540"] = ("Metabolism", "Glycan biosynthesis and metabolism", "Lipopolysaccharide biosynthesis")

_KEGG_PATHWAY_RAW = """
1. Metabolism
1.0 Global and overview maps
01100 Metabolic pathways
01110 Biosynthesis of secondary metabolites
01120 Microbial metabolism in diverse environments
01200 Carbon metabolism
01210 2-Oxocarboxylic acid metabolism
01212 Fatty acid metabolism
01230 Biosynthesis of amino acids
01232 Nucleotide metabolism
01250 Biosynthesis of nucleotide sugars
01240 Biosynthesis of cofactors
01220 Degradation of aromatic compounds
01310 Nitrogen cycle
01320 Sulfur cycle
1.1 Carbohydrate metabolism
00010 Glycolysis / Gluconeogenesis
00020 Citrate cycle (TCA cycle)
00030 Pentose phosphate pathway
00040 Pentose and glucuronate interconversions
00051 Fructose and mannose metabolism
00052 Galactose metabolism
00053 Ascorbate and aldarate metabolism
00500 Starch and sucrose metabolism
00620 Pyruvate metabolism
00630 Glyoxylate and dicarboxylate metabolism
00640 Propanoate metabolism
00650 Butanoate metabolism
00660 C5-Branched dibasic acid metabolism
00562 Inositol phosphate metabolism
00566 Sulfoquinovose metabolism
1.2 Energy metabolism
00190 Oxidative phosphorylation
00195 Photosynthesis
00196 Photosynthesis - antenna proteins
00710 Carbon fixation by Calvin cycle
00720 Other carbon fixation pathways
00680 Methane metabolism
00910 Nitrogen metabolism
00920 Sulfur metabolism
1.3 Lipid metabolism
00061 Fatty acid biosynthesis
00062 Fatty acid elongation
00071 Fatty acid degradation
00073 Cutin, suberine and wax biosynthesis
00074 Mycolic acid biosynthesis
00100 Steroid biosynthesis
00120 Primary bile acid biosynthesis
00121 Secondary bile acid biosynthesis
00140 Steroid hormone biosynthesis
00561 Glycerolipid metabolism
00564 Glycerophospholipid metabolism
00565 Ether lipid metabolism
00600 Sphingolipid metabolism
00590 Arachidonic acid metabolism
00591 Linoleic acid metabolism
00592 alpha-Linolenic acid metabolism
01040 Biosynthesis of unsaturated fatty acids
1.4 Nucleotide metabolism
00230 Purine metabolism
00240 Pyrimidine metabolism
1.5 Amino acid metabolism
00250 Alanine, aspartate and glutamate metabolism
00260 Glycine, serine and threonine metabolism
00270 Cysteine and methionine metabolism
00280 Valine, leucine and isoleucine degradation
00290 Valine, leucine and isoleucine biosynthesis
00300 Lysine biosynthesis
00310 Lysine degradation
00220 Arginine biosynthesis
00330 Arginine and proline metabolism
00340 Histidine metabolism
00350 Tyrosine metabolism
00360 Phenylalanine metabolism
00380 Tryptophan metabolism
00400 Phenylalanine, tyrosine and tryptophan biosynthesis
1.6 Metabolism of other amino acids
00410 beta-Alanine metabolism
00430 Taurine and hypotaurine metabolism
00440 Phosphonate and phosphinate metabolism
00450 Selenocompound metabolism
00460 Cyanoamino acid metabolism
00470 D-Amino acid metabolism
00480 Glutathione metabolism
1.7 Glycan biosynthesis and metabolism
00520 Amino sugar and nucleotide sugar metabolism
00541 Biosynthesis of various nucleotide sugars
00510 N-Glycan biosynthesis
00513 Various types of N-glycan biosynthesis
00512 Mucin type O-glycan biosynthesis
00515 Mannose type O-glycan biosynthesis
00514 Other types of O-glycan biosynthesis
00532 Glycosaminoglycan biosynthesis - chondroitin sulfate / dermatan sulfate
00534 Glycosaminoglycan biosynthesis - heparan sulfate / heparin
00533 Glycosaminoglycan biosynthesis - keratan sulfate
00531 Glycosaminoglycan degradation
00563 Glycosylphosphatidylinositol (GPI)-anchor biosynthesis
00601 Glycosphingolipid biosynthesis - lacto and neolacto series
00603 Glycosphingolipid biosynthesis - globo and isoglobo series
00604 Glycosphingolipid biosynthesis - ganglio series
00511 Other glycan degradation
00540 Lipopolysaccharide biosynthesis
00542 O-Antigen repeat unit biosynthesis
00550 Peptidoglycan biosynthesis
00552 Teichoic acid biosynthesis
00571 Lipoarabinomannan (LAM) biosynthesis
00572 Arabinogalactan biosynthesis - Mycobacterium
00543 Exopolysaccharide biosynthesis
1.8 Metabolism of cofactors and vitamins
00730 Thiamine metabolism
00740 Riboflavin metabolism
00750 Vitamin B6 metabolism
00760 Nicotinate and nicotinamide metabolism
00770 Pantothenate and CoA biosynthesis
00780 Biotin metabolism
00785 Lipoic acid metabolism
00790 Folate biosynthesis
00670 One carbon pool by folate
00830 Retinol metabolism
00860 Porphyrin metabolism
00130 Ubiquinone and other terpenoid-quinone biosynthesis
1.9 Metabolism of terpenoids and polyketides
00900 Terpenoid backbone biosynthesis
00902 Monoterpenoid biosynthesis
00909 Sesquiterpenoid and triterpenoid biosynthesis
00904 Diterpenoid biosynthesis
00906 Carotenoid biosynthesis
00905 Brassinosteroid biosynthesis
00981 Insect hormone biosynthesis
00908 Zeatin biosynthesis
00903 Limonene degradation
00907 Pinene, camphor and geraniol degradation
01052 Type I polyketide structures
00522 Biosynthesis of 12-, 14- and 16-membered macrolides
01051 Biosynthesis of ansamycins
01059 Biosynthesis of enediyne antibiotics
01056 Biosynthesis of type II polyketide backbone
01057 Biosynthesis of type II polyketide products
00253 Tetracycline biosynthesis
00523 Polyketide sugar unit biosynthesis
01054 Nonribosomal peptide structures
01053 Biosynthesis of siderophore group nonribosomal peptides
01055 Biosynthesis of vancomycin group antibiotics
1.10 Biosynthesis of other secondary metabolites
00940 Phenylpropanoid biosynthesis
00945 Stilbenoid, diarylheptanoid and gingerol biosynthesis
00941 Flavonoid biosynthesis
00944 Flavone and flavonol biosynthesis
00942 Anthocyanin biosynthesis
00943 Isoflavonoid biosynthesis
00946 Degradation of flavonoids
00901 Indole alkaloid biosynthesis
00403 Indole diterpene alkaloid biosynthesis
00950 Isoquinoline alkaloid biosynthesis
00960 Tropane, piperidine and pyridine alkaloid biosynthesis
00996 Biosynthesis of various alkaloids
00232 Caffeine metabolism
00965 Betalain biosynthesis
00966 Glucosinolate biosynthesis
00402 Benzoxazinoid biosynthesis
00311 Penicillin and cephalosporin biosynthesis
00332 Carbapenem biosynthesis
00261 Monobactam biosynthesis
00331 Clavulanic acid biosynthesis
00521 Streptomycin biosynthesis
00524 Neomycin, kanamycin and gentamicin biosynthesis
00525 Acarbose and validamycin biosynthesis
00401 Novobiocin biosynthesis
00404 Staurosporine biosynthesis
00405 Phenazine biosynthesis
00333 Prodigiosin biosynthesis
00254 Aflatoxin biosynthesis
00975 Biosynthesis of various siderophores
00998 Biosynthesis of various antibiotics
00999 Biosynthesis of various plant secondary metabolites
00997 Biosynthesis of various other secondary metabolites
1.11 Xenobiotics biodegradation and metabolism
00362 Benzoate degradation
00627 Aminobenzoate degradation
00364 Fluorobenzoate degradation
00625 Chloroalkane and chloroalkene degradation
00361 Chlorocyclohexane and chlorobenzene degradation
00623 Toluene degradation
00622 Xylene degradation
00633 Nitrotoluene degradation
00642 Ethylbenzene degradation
00643 Styrene degradation
00791 Atrazine degradation
00930 Caprolactam degradation
00363 Bisphenol degradation
00621 Dioxin degradation
00626 Naphthalene degradation
00624 Polycyclic aromatic hydrocarbon degradation
00365 Furfural degradation
00984 Steroid degradation
00980 Metabolism of xenobiotics by cytochrome P450
00982 Drug metabolism - cytochrome P450
00983 Drug metabolism - other enzymes
1.12 Chemical structure transformation maps
01010 Overview of biosynthetic pathways
01060 Biosynthesis of plant secondary metabolites
01061 Biosynthesis of phenylpropanoids
01062 Biosynthesis of terpenoids and steroids
01063 Biosynthesis of alkaloids derived from shikimate pathway
01064 Biosynthesis of alkaloids derived from ornithine, lysine and nicotinic acid
01065 Biosynthesis of alkaloids derived from histidine and purine
01066 Biosynthesis of alkaloids derived from terpenoid and polyketide
01070 Biosynthesis of plant hormones
2. Genetic Information Processing
2.1 Transcription
03020 RNA polymerase
03022 Basal transcription factors
03040 Spliceosome
2.2 Translation
03010 Ribosome
00970 Aminoacyl-tRNA biosynthesis
03013 Nucleocytoplasmic transport
03015 mRNA surveillance pathway
03008 Ribosome biogenesis in eukaryotes
2.3 Folding, sorting and degradation
03060 Protein export
04141 Protein processing in endoplasmic reticulum
04130 SNARE interactions in vesicular transport
04120 Ubiquitin mediated proteolysis
04122 Sulfur relay system
03050 Proteasome
03018 RNA degradation
2.4 Replication and repair
03030 DNA replication
03410 Base excision repair
03420 Nucleotide excision repair
03430 Mismatch repair
03440 Homologous recombination
03450 Non-homologous end-joining
03460 Fanconi anemia pathway
2.5 Chromosome
03082 ATP-dependent chromatin remodeling
03083 Polycomb repressive complex
2.6 Information processing in viruses
03230 Viral genome structure
03240 Viral replication
03250 Viral life cycle - HIV-1
03260 Virion - Human immunodeficiency virus
03271 Virion - Rotavirus
03262 Virion - Coronavirus
03261 Virion - Influenza virus
03263 Virion - Enterovirus
03264 Virion - Flavivirus and Alphavirus
03265 Virion - Ebolavirus, Lyssavirus and Morbillivirus
03273 Virion - Lassa virus and SFTS virus
03272 Virion - Hepatitis viruses
03266 Virion - Herpesvirus
03268 Virion - Orthopoxvirus
03267 Virion - Adenovirus
03259 Virion - Bacteriophages T4 and T7
03258 Virion - Bacteriophage lambda
3. Environmental Information Processing
3.1 Membrane transport
02010 ABC transporters
02060 Phosphotransferase system (PTS)
03070 Bacterial secretion system
3.2 Signal transduction
02020 Two-component system
04010 MAPK signaling pathway
04013 MAPK signaling pathway - fly
04016 MAPK signaling pathway - plant
04011 MAPK signaling pathway - yeast
04012 ErbB signaling pathway
04014 Ras signaling pathway
04015 Rap1 signaling pathway
04310 Wnt signaling pathway
04330 Notch signaling pathway
04340 Hedgehog signaling pathway
04341 Hedgehog signaling pathway - fly
04350 TGF-beta signaling pathway
04390 Hippo signaling pathway
04391 Hippo signaling pathway - fly
04392 Hippo signaling pathway - multiple species
04370 VEGF signaling pathway
04371 Apelin signaling pathway
04630 JAK-STAT signaling pathway
04064 NF-kappa B signaling pathway
04668 TNF signaling pathway
04066 HIF-1 signaling pathway
04068 FoxO signaling pathway
04020 Calcium signaling pathway
04070 Phosphatidylinositol signaling system
04072 Phospholipase D signaling pathway
04071 Sphingolipid signaling pathway
04024 cAMP signaling pathway
04022 cGMP-PKG signaling pathway
04151 PI3K-Akt signaling pathway
04152 AMPK signaling pathway
04150 mTOR signaling pathway
04075 Plant hormone signal transduction
3.3 Signaling molecules and interaction
04080 Neuroactive ligand-receptor interaction
04082 Neuroactive ligand signaling
04081 Hormone signaling
04060 Cytokine-cytokine receptor interaction
04061 Viral protein interaction with cytokine and cytokine receptor
04512 ECM-receptor interaction
04514 Cell adhesion molecule (CAM) interaction
04517 IgSF CAM signaling
04518 Integrin signaling
04519 Cadherin signaling
4. Cellular Processes
4.1 Transport and catabolism
04144 Endocytosis
04145 Phagosome
04142 Lysosome biogenesis
04146 Peroxisome
04140 Autophagy - animal
04138 Autophagy - yeast
04136 Autophagy - other
04137 Mitophagy - animal
04139 Mitophagy - yeast
04148 Efferocytosis
4.2 Cell growth and death
04110 Cell cycle
04111 Cell cycle - yeast
04112 Cell cycle - Caulobacter
04113 Meiosis - yeast
04114 Oocyte meiosis
04210 Apoptosis
04214 Apoptosis - fly
04215 Apoptosis - multiple species
04216 Ferroptosis
04217 Necroptosis
04115 p53 signaling pathway
04218 Cellular senescence
4.3 Cellular community - eukaryotes
04510 Focal adhesion
04520 Adherens junction
04530 Tight junction
04540 Gap junction
04550 Signaling pathways regulating pluripotency of stem cells
4.4 Cellular community - prokaryotes
02024 Quorum sensing
05111 Biofilm formation - Vibrio cholerae
02025 Biofilm formation - Pseudomonas aeruginosa
02026 Biofilm formation - Escherichia coli
4.5 Cell motility
02030 Bacterial chemotaxis
02040 Flagellar assembly
04814 Motor proteins
04820 Cytoskeleton in muscle cells
04810 Regulation of actin cytoskeleton
5. Organismal Systems
5.1 Immune system
04640 Hematopoietic cell lineage
04610 Complement and coagulation cascades
04611 Platelet activation
04613 Neutrophil extracellular trap formation
04620 Toll-like receptor signaling pathway
04624 Toll and Imd signaling pathway
04621 NOD-like receptor signaling pathway
04622 RIG-I-like receptor signaling pathway
04623 Cytosolic DNA-sensing pathway
04625 C-type lectin receptor signaling pathway
04650 Natural killer cell mediated cytotoxicity
04612 Antigen processing and presentation
04660 T cell receptor signaling pathway
04658 Th1 and Th2 cell differentiation
04659 Th17 cell differentiation
04657 IL-17 signaling pathway
04662 B cell receptor signaling pathway
04664 Fc epsilon RI signaling pathway
04666 Fc gamma R-mediated phagocytosis
04670 Leukocyte transendothelial migration
04672 Intestinal immune network for IgA production
04062 Chemokine signaling pathway
5.2 Endocrine system
04911 Insulin secretion
04910 Insulin signaling pathway
04922 Glucagon signaling pathway
04923 Regulation of lipolysis in adipocytes
04920 Adipocytokine signaling pathway
03320 PPAR signaling pathway
04929 GnRH secretion
04912 GnRH signaling pathway
04913 Ovarian steroidogenesis
04915 Estrogen signaling pathway
04914 Progesterone-mediated oocyte maturation
04917 Prolactin signaling pathway
04921 Oxytocin signaling pathway
04926 Relaxin signaling pathway
04935 Growth hormone synthesis, secretion and action
04918 Thyroid hormone synthesis
04919 Thyroid hormone signaling pathway
04928 Parathyroid hormone synthesis, secretion and action
04916 Melanogenesis
04924 Renin secretion
04614 Renin-angiotensin system
04925 Aldosterone synthesis and secretion
04927 Cortisol synthesis and secretion
5.3 Circulatory system
04260 Cardiac muscle contraction
04261 Adrenergic signaling in cardiomyocytes
04270 Vascular smooth muscle contraction
5.4 Digestive system
04970 Salivary secretion
04971 Gastric acid secretion
04972 Pancreatic secretion
04976 Bile secretion
04973 Carbohydrate digestion and absorption
04974 Protein digestion and absorption
04975 Fat digestion and absorption
04979 Cholesterol metabolism
04977 Vitamin digestion and absorption
04981 Folate transport and metabolism
04980 Cobalamin transport and metabolism
04978 Mineral absorption
5.5 Excretory system
04962 Vasopressin-regulated water reabsorption
04960 Aldosterone-regulated sodium reabsorption
04961 Endocrine and other factor-regulated calcium reabsorption
04964 Proximal tubule bicarbonate reclamation
04966 Collecting duct acid secretion
5.6 Nervous system
04724 Glutamatergic synapse
04727 GABAergic synapse
04725 Cholinergic synapse
04728 Dopaminergic synapse
04726 Serotonergic synapse
04720 Long-term potentiation
04730 Long-term depression
04723 Retrograde endocannabinoid signaling
04721 Synaptic vesicle cycle
04722 Neurotrophin signaling pathway
5.7 Sensory system
04744 Phototransduction
04745 Phototransduction - fly
04740 Olfactory transduction
04742 Taste transduction
04750 Inflammatory mediator regulation of TRP channels
5.8 Development and regeneration
04320 Dorso-ventral axis formation
04360 Axon guidance
04361 Axon regeneration
04380 Osteoclast differentiation
04382 Cornified envelope formation
5.9 Aging
04211 Longevity regulating pathway
04212 Longevity regulating pathway - worm
04213 Longevity regulating pathway - multiple species
5.10 Environmental adaptation
04710 Circadian rhythm
04713 Circadian entrainment
04711 Circadian rhythm - fly
04712 Circadian rhythm - plant
04714 Thermogenesis
04626 Plant-pathogen interaction
6. Human Diseases
6.1 Cancer: overview
05200 Pathways in cancer
05202 Transcriptional misregulation in cancer
05206 MicroRNAs in cancer
05205 Proteoglycans in cancer
05204 Chemical carcinogenesis - DNA adducts
05207 Chemical carcinogenesis - receptor activation
05208 Chemical carcinogenesis - reactive oxygen species
05203 Viral carcinogenesis
05230 Central carbon metabolism in cancer
05231 Choline metabolism in cancer
05235 PD-L1 expression and PD-1 checkpoint pathway in cancer
6.2 Cancer: specific types
05210 Colorectal cancer
05212 Pancreatic cancer
05225 Hepatocellular carcinoma
05226 Gastric cancer
05214 Glioma
05216 Thyroid cancer
05221 Acute myeloid leukemia
05220 Chronic myeloid leukemia
05217 Basal cell carcinoma
05218 Melanoma
05211 Renal cell carcinoma
05219 Bladder cancer
05215 Prostate cancer
05213 Endometrial cancer
05224 Breast cancer
05222 Small cell lung cancer
05223 Non-small cell lung cancer
6.3 Infectious disease: viral
05166 Human T-cell leukemia virus 1 infection
05170 Human immunodeficiency virus 1 infection
05161 Hepatitis B
05160 Hepatitis C
05171 Coronavirus disease - COVID-19
05164 Influenza A
05162 Measles
05168 Herpes simplex virus 1 infection
05163 Human cytomegalovirus infection
05167 Kaposi sarcoma-associated herpesvirus infection
05169 Epstein-Barr virus infection
05165 Human papillomavirus infection
6.4 Infectious disease: bacterial
05110 Vibrio cholerae infection
05120 Epithelial cell signaling in Helicobacter pylori infection
05130 Pathogenic Escherichia coli infection
05132 Salmonella infection
05131 Shigellosis
05135 Yersinia infection
05133 Pertussis
05134 Legionellosis
05150 Staphylococcus aureus infection
05100 Bacterial invasion of epithelial cells
6.5 Infectious disease: parasitic
05146 Amoebiasis
05144 Malaria
05145 Toxoplasmosis
05140 Leishmaniasis
05142 Chagas disease
05143 African trypanosomiasis
6.6 Immune disease
05310 Asthma
05322 Systemic lupus erythematosus
05323 Rheumatoid arthritis
05320 Autoimmune thyroid disease
05321 Inflammatory bowel disease
05330 Allograft rejection
05332 Graft-versus-host disease
05340 Primary immunodeficiency
6.7 Neurodegenerative disease
05010 Alzheimer disease
05012 Parkinson disease
05014 Amyotrophic lateral sclerosis
05016 Huntington disease
05017 Spinocerebellar ataxia
05020 Prion disease
05022 Pathways of neurodegeneration - multiple diseases
6.8 Substance dependence
05030 Cocaine addiction
05031 Amphetamine addiction
05032 Morphine addiction
05033 Nicotine addiction
05034 Alcoholism
6.9 Cardiovascular disease
05417 Lipid and atherosclerosis
05418 Fluid shear stress and atherosclerosis
05410 Hypertrophic cardiomyopathy
05412 Arrhythmogenic right ventricular cardiomyopathy
05414 Dilated cardiomyopathy
05415 Diabetic cardiomyopathy
05416 Viral myocarditis
6.10 Endocrine and metabolic disease
04930 Type II diabetes mellitus
04940 Type I diabetes mellitus
04950 Maturity onset diabetes of the young
04936 Alcoholic liver disease
04932 Non-alcoholic fatty liver disease
04931 Insulin resistance
04933 AGE-RAGE signaling pathway in diabetic complications
04934 Cushing syndrome
6.11 Drug resistance: antimicrobial
01501 beta-Lactam resistance
01502 Vancomycin resistance
01503 Cationic antimicrobial peptide (CAMP) resistance
6.12 Drug resistance: antineoplastic
01521 EGFR tyrosine kinase inhibitor resistance
01524 Platinum drug resistance
01523 Antifolate resistance
01522 Endocrine resistance
7. Drug Development
7.1 Chronology: Antiinfectives
07011 Penicillins
07012 Cephalosporins - parenteral agents
07013 Cephalosporins - oral agents
07021 Aminoglycosides
07019 Tetracyclines
07020 Macrolides and ketolides
07014 Quinolones
07023 Rifamycins
07026 Antifungal agents
07044 Antiviral agents
07053 Anti-HIV agents
7.2 Chronology: Antineoplastics
07040 Antineoplastics - alkylating agents
07041 Antineoplastics - antimetabolic agents
07042 Antineoplastics - agents from natural products
07043 Antineoplastics - hormones
07045 Antineoplastics - protein kinase inhibitors
7.3 Chronology: Nervous system agents
07032 Hypnotics
07030 Anxiolytics
07033 Anticonvulsants
07015 Local analgesics
07039 Opioid analgesics
07028 Antipsychotics
07029 Antipsychotics - phenothiazines
07031 Antipsychotics - butyrophenones
07027 Antidepressants
07056 Agents for Alzheimer-type dementia
07057 Antiparkinsonian agents
7.4 Chronology: Other drugs
07055 Sulfonamide derivatives - overview
07016 Sulfonamide derivatives - sulfa drugs
07017 Sulfonamide derivatives - diuretics
07018 Sulfonamide derivatives - hypoglycemic agents
07037 Antiarrhythmic drugs
07038 Antiulcer drugs
07046 Immunosuppressive agents
07047 Osteoporosis drugs
07048 Antimigraines
07049 Antithrombosis agents
07050 Antirheumatics - DMARDs and biological agents
07051 Antidiabetics
07052 Antidyslipidemic agents
07054 Antiglaucoma agents
7.5 Target-based classification: G protein-coupled receptors
07220 Cholinergic and anticholinergic drugs
07215 alpha-Adrenergic receptor agonists/antagonists
07214 beta-Adrenergic receptor agonists/antagonists
07213 Dopamine receptor agonists/antagonists
07212 Histamine H1 receptor antagonists
07227 Histamine H2/H3 receptor agonists/antagonists
07211 Serotonin receptor agonists/antagonists
07228 Eicosanoid receptor agonists/antagonists
07224 Opioid receptor agonists/antagonists
07229 Angiotensin receptor and endothelin receptor antagonists
7.6 Target-based classification: Nuclear receptors
07225 Glucocorticoid and mineralocorticoid receptor agonists/antagonists
07226 Progesterone, androgen and estrogen receptor agonists/antagonists
07223 Retinoic acid receptor (RAR) and retinoid X receptor (RXR) agonists/antagonists
07222 Peroxisome proliferator-activated receptor (PPAR) agonists
7.7 Target-based classification: Ion channels
07221 Nicotinic cholinergic receptor antagonists
07230 GABA-A receptor agonists/antagonists
07036 Calcium channel blocking drugs
07231 Sodium channel blocking drugs
07232 Potassium channel blocking and opening drugs
07235 N-Methyl-D-aspartic acid (NMDA) receptor antagonists
7.8 Target-based classification: Transporters
07233 Ion transporter inhibitors
07234 Neurotransmitter transporter inhibitors
7.9 Target-based classification: Enzymes
07216 Catecholamine transferase inhibitors
07219 Cyclooxygenase inhibitors
07024 HMG-CoA reductase inhibitors
07217 Renin-angiotensin system inhibitors
07218 HIV protease inhibitors
7.10 Structure-based classification
07025 Quinolines
07034 Eicosanoids
07035 Prostaglandins
7.11 Skeleton-based classification
07110 Benzoic acid family
07112 1,2-Diphenyl substitution family
07114 Naphthalene family
07117 Benzodiazepine family
"""


def _parse_kegg_hierarchy(raw_text):
    """从内嵌文本解析 KEGG Pathway 三级层次结构。"""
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


# 模块加载时自动解析，生成全局字典
KEGG_PATHWAY_HIERARCHY = _parse_kegg_hierarchy(_KEGG_PATHWAY_RAW)

# ==============================================================================
# ============ KEGG 配色方案 ===================================================
# ==============================================================================

# Level 1 (7类) — 高区分度，色弱友好
KEGG_LEVEL1_COLORS = {
    "Metabolism":                              "#4DBBD5",
    "Genetic Information Processing":         "#3C5488",
    "Environmental Information Processing":    "#00A087",
    "Cellular Processes":                      "#E64B35",
    "Organismal Systems":                     "#F39B7F",
    "Human Diseases":                         "#FFD92F",
    "Drug Development":                       "#B3B3B3",
}

# Level 2 (60类) — 基于 tab20 循环分配，保证视觉可区分
def _generate_level2_colors():
    """为 60 个 Level 2 子分类自动生成颜色，同一 Level 1 下的子类使用同色系深浅变体。"""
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
        # 反查所属 Level 1
        l1 = next((v[0] for v in KEGG_PATHWAY_HIERARCHY.values() if v[1] == l2_name), "Metabolism")
        r, g, b = base_map.get(l1, (0.5, 0.5, 0.5))
        h, l_base, s = colorsys.rgb_to_hls(r, g, b)
        hv = int(hashlib.md5(l2_name.encode()).hexdigest(), 16) % 100
        l_adj = max(0.20, min(0.80, l_base + (hv / 100.0 - 0.5) * 0.40))
        r2, g2, b2 = colorsys.hls_to_rgb(h, l_adj, s)
        result[l2_name] = '#{:02x}{:02x}{:02x}'.format(int(r2 * 255), int(g2 * 255), int(b2 * 255))
    return result


KEGG_LEVEL2_COLORS = _generate_level2_colors()

# Level 2 → Level 1 反查字典（用于将 Pathway 映射到一级分类）
KEGG_LEVEL2_TO_L1 = {}
for _code, (_l1, _l2, _name) in KEGG_PATHWAY_HIERARCHY.items():
    if _l2:
        KEGG_LEVEL2_TO_L1[_l2] = _l1

# ==============================================================================
# ============ EggNOG BRITE 列映射 (KO BRITE 子层级, 官方完整版) ================
# ==============================================================================
# 数据来源: https://www.kegg.jp/kegg-bin/show_brite?htext=ko00001
#
# ★ 关键理解：
#   EggNOG 注释文件第 16 列 (BRITE) 使用 ko09XXX 格式
#   这些编号来自 KEGG BRITE 数据库中 00001 (KEGG Orthology) 下的子分类体系
#   与 Pathway 编号 (列12, 如 map00540) 是完全不同的编号空间
#
# 层级结构（完整）：
#   09100 Metabolism (12个子类)
#   09120 Genetic Information Processing (6个子类: Transcription, Translation, ...)
#   09130 Environmental Information Processing (4个子类)
#   09140 Cellular Processes (6个子类)
#   09150 Organismal Systems (11个子类)
#   09160 Human Diseases (14个子类, 含 Drug resistance)
#   09180 Brite Hierarchies (5个蛋白家族子类)
#   09190 Not Included in Pathway or Brite (4个子类)

BRITE_LEVEL1_MAP = {
    # ---- 09100 Metabolism (12) ----
    "09101": "Metabolism", "09102": "Metabolism", "09103": "Metabolism",
    "09104": "Metabolism", "09105": "Metabolism", "09106": "Metabolism",
    "09107": "Metabolism", "09108": "Metabolism", "09109": "Metabolism",
    "09110": "Metabolism", "09111": "Metabolism", "09112": "Metabolism",
    # ---- 09120 Genetic Information Processing (6) ----
    "09120": "Genetic Information Processing",
    "09121": "Genetic Information Processing",
    "09122": "Genetic Information Processing",
    "09123": "Genetic Information Processing",
    "09124": "Genetic Information Processing",
    "09125": "Genetic Information Processing",
    "09126": "Genetic Information Processing",
    # ---- 09130 Environmental Information Processing (4) ----
    "09130": "Environmental Information Processing",
    "09131": "Environmental Information Processing",
    "09132": "Environmental Information Processing",
    "09133": "Environmental Information Processing",
    # ---- 09140 Cellular Processes (6) ----
    "09140": "Cellular Processes",
    "09141": "Cellular Processes",
    "09142": "Cellular Processes",
    "09143": "Cellular Processes",
    "09144": "Cellular Processes",
    "09145": "Cellular Processes",
    # ---- 09150 Organismal Systems (11) ----
    "09150": "Organismal Systems",
    "09151": "Organismal Systems", "09152": "Organismal Systems",
    "09153": "Organismal Systems", "09154": "Organismal Systems",
    "09155": "Organismal Systems", "09156": "Organismal Systems",
    "09157": "Organismal Systems", "09158": "Organismal Systems",
    "09149": "Organismal Systems", "09159": "Organismal Systems",
    # ---- 09160 Human Diseases (14) ----
    "09160": "Human Diseases",
    "09161": "Human Diseases", "09162": "Human Diseases",
    "09172": "Human Diseases", "09171": "Human Diseases",
    "09174": "Human Diseases", "09163": "Human Diseases",
    "09164": "Human Diseases", "09165": "Human Diseases",
    "09166": "Human Diseases", "09167": "Human Diseases",
    "09175": "Human Diseases", "09176": "Human Diseases",
    # ---- 09180 Brite Hierarchies (5) ----
    "09180": "Unclassified/Others",
    "09181": "Unclassified/Others", "09182": "Unclassified/Others",
    "09183": "Unclassified/Others", "09185": "Unclassified/Others",
    "09184": "Unclassified/Others",
    # ---- 09190 Not Included (4) ----
    "09190": "Unclassified/Others",
    "09191": "Unclassified/Others", "09192": "Unclassified/Others",
    "09193": "Unclassified/Others", "09194": "Unclassified/Others",
}

BRITE_COLORS = {
    "Metabolism":                              "#4DBBD5",
    "Genetic Information Processing":         "#3C5488",
    "Environmental Information Processing":    "#00A087",
    "Cellular Processes":                      "#E64B35",
    "Organismal Systems":                     "#F39B7F",
    "Human Diseases":                         "#FFD92F",
    "Unclassified/Others":                    "#CCCCCC",
}


# ==============================================================================
# ============ KEGG Pathway 查询工具函数 ====================================
# ==============================================================================

def kegg_get_hierarchy(pathway_code):
    """
    根据5位通路编号查询层级信息。
    
    参数:
        pathway_code: str — 5位编号，如 "00540" 或 "map00540" 或 "ko00540"
    
    返回:
        tuple (level1, level2, pathway_name) 或 None
    """
    if not pathway_code:
        return None
    code = pathway_code.replace("map", "").replace("ko", "").strip()[:5]
    return KEGG_PATHWAY_HIERARCHY.get(code, None)


def kegg_get_level1(pathway_code):
    """快捷查询：只返回一级分类名称。"""
    h = kegg_get_hierarchy(pathway_code)
    return h[0] if h else None


def kegg_get_level2(pathway_code):
    """快捷查询：只返回二级分类名称。"""
    h = kegg_get_hierarchy(pathway_code)
    return h[1] if h else None


def kegg_aggregate_pathways_to_level1(pathway_count_dict):
    """
    将 {基因组: {通路编号: 计数}} 聚合为 {基因组: {一级分类: 计数}}。
    
    参数:
        pathway_count_dict: dict, e.g. {"E_coli": {"00540": 5, "00010": 3, ...}}
    
    返回:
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
    将 {基因组: {通路编号: 计数}} 聚合为 {基因组: {二级分类: 计数}}。
    """
    result = defaultdict(lambda: defaultdict(int))
    for genome, pw_counts in pathway_count_dict.items():
        for pw_code, count in pw_counts.items():
            h = kegg_get_hierarchy(pw_code)
            if h and h[1]:
                result[genome][h[1]] += count
    return {k: dict(v) for k, v in result.items()}
        

def prune_newick_tree(input_tree, output_tree, keep_tips):
    """剪枝 Newick 系统发育树"""
    tree = Phylo.read(input_tree, 'newick')
    tips_to_remove = [tip for tip in tree.get_terminals() if tip.name not in keep_tips]

    if not tips_to_remove:
        info("树无需剪枝")
        shutil.copy2(input_tree, output_tree)
        return len(tree.get_terminals())

    for tip in tips_to_remove:
        try:
            tree.prune(tip)
        except ValueError:
            # 手动找到并删除该 tip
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

    # ★ 嵌套函数：缩进4格，属于 prune_newick_tree 的函数体
    def collapse_single_child_nodes(tree):
        """递归清理只有一个子节点的内部节点"""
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

    # ★ 调用它：同样缩进4格
    collapse_single_child_nodes(tree)

    Phylo.write(tree, output_tree, 'newick')
    n_kept = len(tree.get_terminals())
    ok(f"树剪枝完成: 保留 {n_kept} 个代表 tip")
    return n_kept


def get_tree_tip_order(tree_file, outgroup_names=None):
    """按树深度优先返回 tip 排序；outgroup_names (list) 命中的 tip 所在分支排在末尾（视觉底部）。
    未提供或未命中时回退到 S_onei/V_chol/Gloeobacter 自动识别。"""
    """从进化树文件中提取从上到下的 tip 排列顺序（视觉顺序）"""
    from Bio import Phylo
    if not os.path.exists(tree_file):
        return []
    with open(tree_file, 'r') as f:
        tree = Phylo.read(f, "newick")
    
    def _collect_tips_dfs(clade):
        """递归收集 tip，按深度优先从上到下顺序"""
        if clade.is_terminal():
            return [clade.name]
        result = []
        for child in clade.clades:
            result.extend(_collect_tips_dfs(child))
        return result
    
    root = tree.root
    # ★ 处理外群：CLI --outgroup 命中的分支放列表末尾（视觉最底部），否则按常见外群名自动识别
    if len(root.clades) >= 2:
        cli_ogs = [o for o in (outgroup_names or []) if o]
        outgroup_idx = None
        for i, child in enumerate(root.clades):
            for tip in child.get_terminals():
                # 优先匹配 --outgroup 指定的名字，其次 S_onei → V_chol → Gloeobacter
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
            # 先遍历非外群子节点（ingroup，视觉上方）
            for i, child in enumerate(root.clades):
                if i != outgroup_idx:
                    tips.extend(_collect_tips_dfs(child))
            # 最后遍历外群（Gloeobacter，视觉底部）
            tips.extend(_collect_tips_dfs(root.clades[outgroup_idx]))
            return tips
    
    return _collect_tips_dfs(root)


def build_rename_map(tree_file, outgroup_names=None):
    """生成 {原始名: 01_原始名} 的映射字典，并保存为 JSON"""
    tips = get_tree_tip_order(tree_file, outgroup_names=outgroup_names)
    rename_map = {}
    for i, tip in enumerate(tips, 1):
        rename_map[tip] = f"{i:02d}_{tip}"
    map_json = os.path.join(os.path.dirname(tree_file), "..", "rename_map.json")
    with open(map_json, 'w') as f:
        json.dump(rename_map, f, indent=4)
    return rename_map


# ==============================================================================
# ===================== KEGG 功能注释分析模块 ====================================
# ==============================================================================

def parse_kegg_list(raw_value):
    """解析 EggNOG 中的 KEGG 列 (ko:XXXXX, mapXXXXX, MXXXXX 等)，返回集合。"""
    if not raw_value or raw_value.strip() in ("-", ""):
        return set()
    cleaned = raw_value.strip().strip('"')
    if cleaned in ("-", ""):
        return set()
    return {p.strip() for p in cleaned.split(',') if p.strip() and p.strip() != '-'}


def run_kegg_analysis(eggnog_dir, output_dir, project_output_dir=None, rename_map=None, sorted_genomes=None):
    """
    KEGG 多层级功能注释分析主入口。
    生成:
      1. BRITE 一级分类堆积柱状图
      2. Pathway Level 1 堆积柱状图（宏观代谢方向概览）
      3. Pathway Level 2 堆叠柱状图（子通路类比较）
      4. Pathway Level 2 通路丰度热图
      5. Module 模块完整性(相对)热图
      6. KO 丰度谱 PCA 降维图
      7. Top 高变异 KO 热图
      8. 通路名称查找表
    """
    import matplotlib
    matplotlib.use('Agg')

    ann_files = sorted(glob.glob(os.path.join(eggnog_dir, "*.emapper.annotations")))
    if not ann_files:
        skip("未找到 EggNOG 注释文件，跳过 KEGG 分析")
        return

    os.makedirs(output_dir, exist_ok=True)
    banner(f"🧬 KEGG 多层级功能注释分析 (共 {len(ann_files)} 个注释文件)")
    info("正在解析 EggNOG 注释文件中的 KEGG 信息...")

    # ── 解析各列 ──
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
    info(f"共解析到 {len(genome_order)} 个基因组的 KEGG 注解")

    # ══════════════════════════════════════════════════════════════
    # 1. BRITE 宏观概览 (一级分类)
    # ══════════════════════════════════════════════════════════════
    df_brite = build_cazy_matrix(genome_order, brite_counts)
    if df_brite is not None and not df_brite.empty:
        if "Unclassified/Others" in df_brite.columns:
            df_brite = df_brite.drop(columns=["Unclassified/Others"])
        if not df_brite.empty:
            info("绘制 BRITE 一级分类宏观概览堆积柱状图...")
            plot_cazy_stacked_bar(df_brite, "KEGG BRITE Level 1 Functional Overview",
                                  os.path.join(output_dir, "KEGG_BRITE_Level1_Barplot.pdf"),
                                  color_dict=BRITE_COLORS, is_class=True)
            ok("BRITE 宏观概览图已保存")

    # ══════════════════════════════════════════════════════════════
    # 2. Pathway Level 1 堆积柱状图
    # ══════════════════════════════════════════════════════════════
    pw_level1 = kegg_aggregate_pathways_to_level1(pathway_counts)
    df_pw_l1 = build_cazy_matrix(genome_order, pw_level1)
    if df_pw_l1 is not None and not df_pw_l1.empty:
        info("绘制 KEGG Pathway Level 1 堆积柱状图...")
        plot_cazy_stacked_bar(df_pw_l1, "KEGG Pathway Level 1 Overview",
                              os.path.join(output_dir, "KEGG_Pathway_Level1_Barplot.pdf"),
                              color_dict=KEGG_LEVEL1_COLORS, is_class=True)
        ok("Pathway Level 1 堆积柱状图已保存")

    # ══════════════════════════════════════════════════════════════
    # 3. Pathway Level 2 堆积柱状图
    # ══════════════════════════════════════════════════════════════
    pw_level2 = kegg_aggregate_pathways_to_level2(pathway_counts)
    df_pw_l2 = build_cazy_matrix(genome_order, pw_level2)
    if df_pw_l2 is not None and not df_pw_l2.empty:
        l2_present = (df_pw_l2 > 0).sum(axis=0)
        df_pw_l2 = df_pw_l2.loc[:, l2_present >= 2]
        if not df_pw_l2.empty:
            info(f"绘制 KEGG Pathway Level 2 堆积柱状图 ({df_pw_l2.shape[1]} 个子分类)...")
            plot_cazy_stacked_bar(df_pw_l2, "KEGG Pathway Level 2 Distribution",
                                  os.path.join(output_dir, "KEGG_Pathway_Level2_Barplot.pdf"),
                                  color_dict=KEGG_LEVEL2_COLORS, is_class=False)
            ok("Pathway Level 2 堆积柱状图已保存")

    # ══════════════════════════════════════════════════════════════
    # 4. Pathway Level 2 通路丰度热图
    # ══════════════════════════════════════════════════════════════
    df_pathway = build_cazy_matrix(genome_order, pathway_counts)
    if df_pathway is not None and not df_pathway.empty:
        pw_present = (df_pathway > 0).sum(axis=0)
        df_pathway_filt = df_pathway.loc[:, pw_present >= 2]
        if not df_pathway_filt.empty:
            info(f"绘制 KEGG Pathway Level 2 热图 (保留 {df_pathway_filt.shape[1]} 条通路)...")
            plot_cazy_heatmap(df_pathway_filt,
                              "KEGG Pathway Abundance Heatmap (Level 2)",
                              os.path.join(output_dir, "KEGG_Pathway_Level2_Heatmap.pdf"),
                              cluster_rows=False, cluster_cols=True, reverse_rows=True)
            ok("KEGG Pathway Level 2 热图已保存")
        df_pathway.to_csv(os.path.join(output_dir, "KEGG_Pathway_Count_Matrix.csv"))

    # ══════════════════════════════════════════════════════════════
    # 5. Module 模块完整性(相对)热图
    # ══════════════════════════════════════════════════════════════
    df_module = build_cazy_matrix(genome_order, module_counts)
    if df_module is not None and not df_module.empty:
        mod_present = (df_module > 0).sum(axis=0)
        df_module_filt = df_module.loc[:, mod_present >= 2]
        if not df_module_filt.empty:
            info(f"绘制 KEGG Module 相对完整性热图 ({df_module_filt.shape[1]} 个模块)...")
            plot_cazy_heatmap(df_module_filt,
                              "KEGG Module Completeness (Annotated KO Count)",
                              os.path.join(output_dir, "KEGG_Module_Heatmap.pdf"),
                              cluster_rows=False, cluster_cols=True, reverse_rows=True)
            ok("KEGG Module 热图已保存")
        df_module.to_csv(os.path.join(output_dir, "KEGG_Module_Count_Matrix.csv"))

    # ══════════════════════════════════════════════════════════════
    # 6. KO 水平 PCA 分析
    # ══════════════════════════════════════════════════════════════
    df_ko = build_cazy_matrix(genome_order, ko_counts)
    if df_ko is not None and not df_ko.empty and len(df_ko) >= 3:
        info("绘制基于 KO 丰度谱的 PCA 降维图...")
        plot_cazy_pca(df_ko, "KEGG Orthology (KO) Profile — PCA Analysis",
                     os.path.join(output_dir, "KEGG_KO_PCA.pdf"))
        ok("KEGG KO PCA 图已保存")

    # ══════════════════════════════════════════════════════════════
    # 7. Top 高变异 KO 热图
    # ══════════════════════════════════════════════════════════════
    if df_ko is not None and not df_ko.empty:
        ko_variance = df_ko.var(axis=0)
        top_kos = ko_variance.sort_values(ascending=False).head(50).index.tolist()
        df_top_ko = df_ko[top_kos]
        if not df_top_ko.empty:
            info("绘制 Top 50 高变异 KO 热图...")
            plot_cazy_heatmap(df_top_ko,
                              "Top 50 Most Variable KOs Heatmap",
                              os.path.join(output_dir, "KEGG_Top_Variable_KO_Heatmap.pdf"),
                              cluster_rows=False, cluster_cols=False, reverse_rows=True)
            ok("Top 差异 KO 热图已保存")
        df_ko.to_csv(os.path.join(output_dir, "KEGG_KO_Count_Matrix.csv"), index=True)

    # ══════════════════════════════════════════════════════════════
    # 8. 导出 Level 2 通路名称映射表
    # ══════════════════════════════════════════════════════════════
    pw_name_map = {code: (info[0], info[1], info[2])
                    for code, info in KEGG_PATHWAY_HIERARCHY.items()}
    name_map_df = pd.DataFrame.from_dict(
        pw_name_map, orient='index',
        columns=['Level1', 'Level2', 'Pathway_Name'])
    name_map_df.index.name = 'Map_ID'
    name_map_df.to_csv(os.path.join(output_dir, "KEGG_Pathway_Name_Lookup.csv"))
    ok("KEGG 通路名称查找表已导出")

    done("KEGG 功能注释分析模块全部完成")

# ==============================================================================
# ===================== CAZy 碳水化合物酶注释分析模块 ============================
# ==============================================================================

def parse_cazy_entry(raw_value):
    """解析 EggNOG 注释文件中单个 CAZy 列的原始值，返回清洗后的家族列表。"""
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
    解析 eggnog_dir 下所有 .emapper.annotations 文件的 CAZy 列，
    返回 (genome_order, class_counts, family_counts, total_per_genome)。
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
    """将 {genome: {item: count}} 转为 DataFrame，自动去除全零列。"""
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
    """绘制 CAZy 相对丰度堆积柱状图 (%)."""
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

    # ★ 动态计算图例列数，避免图例太长导致图形扁平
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
    """绘制 CAZy 计数热图，支持行列聚类。"""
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
    """基于 CAZy 计数矩阵进行 PCA 降维并绘制散点图。"""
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
    CAZy 碳水化合物活性酶注释分析主入口。
    在 Class 和 Family 两个水平分别生成：
      1. 相对丰度堆积柱状图
      2. 计数热图
      3. PCA 降维散点图
    """
    import matplotlib
    matplotlib.use('Agg')

    ann_files = sorted(glob.glob(os.path.join(eggnog_dir, "*.emapper.annotations")))
    if not ann_files:
        skip("未找到 EggNOG 注释文件，跳过 CAZy 分析")
        return

    os.makedirs(output_dir, exist_ok=True)
    banner(f"🧬 CAZy 碳水化合物活性酶注释分析 (共 {len(ann_files)} 个注释文件)")

    info("正在解析 EggNOG 注释文件中的 CAZy 信息...")
    genome_order, class_counts, family_counts, total_per_genome = \
        parse_all_cazy_annotations(eggnog_dir)

    # ====== 应用树序重命名与排序 ======
    if rename_map:
        class_counts = {rename_map.get(k, k): v for k, v in class_counts.items()}
        family_counts = {rename_map.get(k, k): v for k, v in family_counts.items()}
        total_per_genome = {rename_map.get(k, k): v for k, v in total_per_genome.items()}
    if sorted_genomes:
        genome_order = [g for g in sorted_genomes if g in set(list(class_counts.keys()) + list(family_counts.keys()))]
    else:
        genome_order = sorted(set(list(class_counts.keys()) + list(family_counts.keys())))

    if not genome_order or not class_counts or not family_counts:
        skip("未从注释文件中提取到任何 CAZy 信息，跳过分析")
        return

    info(f"共解析到 {len(genome_order)} 个基因组的 CAZy 注释")
    for g in genome_order:
        info(f"  {g}: {total_per_genome.get(g, 0)} 个基因具有 CAZy 注释")

    # 构建矩阵
    df_class  = build_cazy_matrix(genome_order, class_counts,
                                  items_order=list(CAZY_CLASS_MAP.keys()))
    df_family = build_cazy_matrix(genome_order, family_counts)

    if df_class is None or df_class.empty:
        skip("CAZy Class 计数矩阵为空")
        return

    df_class.to_csv(os.path.join(output_dir, "CAZy_Class_Count_Matrix.csv"))
    if df_family is not None:
        df_family.to_csv(os.path.join(output_dir, "CAZy_Family_Count_Matrix.csv"))
    ok("CAZy 计数矩阵已导出")

    # ===================== Class 水平 =====================
    info("绘制 CAZy Class 水平堆积柱状图...")
    plot_cazy_stacked_bar(df_class, "CAZy Class Relative Abundance",
                          os.path.join(output_dir, "CAZy_Class_Stacked_Barplot.pdf"),
                          color_dict=CAZY_CLASS_COLORS, is_class=True)
    ok("CAZy Class 堆积柱状图已保存")

    info("绘制 CAZy Class 水平热图...")
    plot_cazy_heatmap(df_class, "CAZy Class Distribution Heatmap",
                      os.path.join(output_dir, "CAZy_Class_Heatmap.pdf"),
                      cluster_rows=False, reverse_rows=True)
    ok("CAZy Class 热图已保存")

    info("绘制 CAZy Class 水平 PCA 分析图...")
    plot_cazy_pca(df_class, "CAZy Class — PCA Analysis",
                  os.path.join(output_dir, "CAZy_Class_PCA.pdf"))
    ok("CAZy Class PCA 图已保存")

    # ===================== Family 水平 =====================
    if df_family is not None and not df_family.empty:
        # 按 class 分配颜色 (同 class 家族用同色系深浅变体)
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

        info("绘制 CAZy Family 水平堆积柱状图...")
        plot_cazy_stacked_bar(df_family, "CAZy Family Relative Abundance",
                              os.path.join(output_dir, "CAZy_Family_Stacked_Barplot.pdf"),
                              color_dict=family_color_dict, is_class=False)
        ok("CAZy Family 堆积柱状图已保存")

        info("绘制 CAZy Family 水平热图...")
        plot_cazy_heatmap(df_family, "CAZy Family Distribution Heatmap",
                          os.path.join(output_dir, "CAZy_Family_Heatmap.pdf"),
                          cluster_rows=False, cluster_cols=True, reverse_rows=True)
        ok("CAZy Family 热图已保存")

        info("绘制 CAZy Family 水平 PCA 分析图...")
        plot_cazy_pca(df_family, "CAZy Family — PCA Analysis",
                      os.path.join(output_dir, "CAZy_Family_PCA.pdf"))
        ok("CAZy Family PCA 图已保存")
    else:
        skip("CAZy Family 数据为空，跳过 Family 水平绘图")

    # ===================== 统计摘要 =====================
    info("正在生成 CAZy 统计摘要...")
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
    ok("CAZy 统计摘要已保存")

    done("CAZy 碳水化合物活性酶分析模块全部完成")
    

# ==============================================================================
# =================== 代谢通路热图与COG统计分析模块 ============================
# ==============================================================================
def run_metabolism_and_cog_analysis(eggnog_dir, prodigal_dir, output_dir, project_output_dir=None, rename_map=None, sorted_genomes=None):
    """解析EggNOG结果，提取C/N/S代谢基因，绘制热图，统计COG并绘制高颜值图"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.patches as mpatches

    # ★ COG 高级科研配色方案 (高区分度，色弱友好)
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
        skip("未找到 EggNOG 注释文件，跳过代谢与COG分析")
        return

    os.makedirs(output_dir, exist_ok=True)
    info("开始解析 EggNOG 注释结果并匹配代谢基因集...")

    # 1. 读取所有 prodigal 蛋白序列用于后续提取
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

    # 数据结构初始化 (四层嵌套)
    metab_counts = {m: {sp: defaultdict(lambda: defaultdict(int)) for sp in sps} for m, sps in METABOLISM_KO_GENES.items()}
    # ★ 记录命中序列: key -> [(seq_id, gene_name), ...]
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

                # COG 统计 (处理如 CGH 这种多字母情况)
                if cog_cats and cog_cats != "-":
                    for c in cog_cats:
                        if c.isalpha():
                            cog_counts[genome][c.upper()] += 1

                # 代谢基因匹配（用 KO 判定，用基因名展示）
                raw_kos = parts[11].strip() if len(parts) > 11 else ""
                ko_list = parse_kegg_list(raw_kos)
                if not ko_list:
                    continue
                # ★ 加这一行：去掉 "ko:" 前缀，与字典格式对齐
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

    # 2. 提取序列到文件夹 (★ 序列名中附带基因名)
    seq_out_dir = os.path.join(output_dir, "extracted_sequences")
    if hits_to_extract:
        info(f"正在提取命中序列至 {seq_out_dir} ...")
        for out_key, seq_info_list in hits_to_extract.items():
            out_path = os.path.join(seq_out_dir, out_key)
            os.makedirs(os.path.dirname(out_path), exist_ok=True)
            with open(out_path, 'w') as f_out:
                for sid, gene_name in seq_info_list:
                    if sid in seq_db:
                        f_out.write(f">{sid}|{gene_name}\n{seq_db[sid]}\n")
        ok(f"代谢基因序列提取完成 (含基因名标注)")
    # ★ 在绘图循环前，单独对 COG 计数字典进行重命名（避免在循环内被多次重命名）
    if rename_map:
        cog_counts = {rename_map.get(sp, sp): v for sp, v in cog_counts.items()}

    # 3. 绘制代谢热图
    info("正在绘制碳/氮/硫代谢热图...")
    for meta_type, sub_paths_counts in metab_counts.items():
        all_genes = []
        gene_to_subpaths = {}  # 注意：改为复数，值为列表
        for sp, genome_dict in sub_paths_counts.items():
            for genome, gene_dict in genome_dict.items():
                for g in gene_dict.keys():
                    if g not in all_genes:
                        all_genes.append(g)
                    if g not in gene_to_subpaths:
                        gene_to_subpaths[g] = []
                    # 追加所属子通路（自动去重）
                    if sp not in gene_to_subpaths[g]:
                        gene_to_subpaths[g].append(sp)

        all_genomes = set()
        for sp_dict in sub_paths_counts.values():
            all_genomes.update(sp_dict.keys())
        
        # 仅对当前循环的 meta_type 对应的 sub_paths_counts 进行重命名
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
            skip(f"{meta_type} 未匹配到任何基因组，跳过绘图")
            continue
        df_counts = pd.DataFrame(0, index=all_genomes, columns=all_genes)
        for sp, genome_dict in sub_paths_counts.items():
            for genome, gene_dict in genome_dict.items():
                for gene, count in gene_dict.items():
                    if gene in df_counts.columns and genome in df_counts.index:
                        # 取最大值，防止同一基因在不同通路中被重复计数
                        df_counts.at[genome, gene] = max(df_counts.at[genome, gene], count)

        # 去掉全0列
        df_counts = df_counts.loc[:, df_counts.sum() > 0]
        remaining_genes = list(df_counts.columns)
        gene_to_subpath = {g: gene_to_subpaths[g] for g in remaining_genes}

        # ★ 按子通路分组排序，同一子通路的基因相邻
        unique_subs_ordered = sorted(set(sp for sp_list in gene_to_subpath.values() for sp in sp_list))
        genes_sorted = []
        for sp in unique_subs_ordered:
            sp_genes = [g for g in remaining_genes if sp in gene_to_subpath.get(g, [])]
            genes_sorted.extend(sp_genes)
            # 去重保序（跨通路基因会出现多次）
        seen = set()
        genes_sorted = [g for g in genes_sorted if not (g in seen or seen.add(g))]
        df_sorted = df_counts[genes_sorted]
        # ★ 强制行顺序与 sorted_genomes 一致（视觉从上到下：01, 02, 03...）
        if sorted_genomes:
            current_idx = [g for g in sorted_genomes if g in df_sorted.index]
            df_sorted = df_sorted.reindex(current_idx)
            df_sorted = df_sorted.iloc[::-1]
            
        # 子通路颜色
        sub_cmap = plt.colormaps.get_cmap('tab20').resampled(max(len(unique_subs_ordered), 1))
        sub_color_dict = {sp: sub_cmap(i % sub_cmap.N) for i, sp in enumerate(unique_subs_ordered)}

        n_genes = len(df_sorted.columns)
        n_genomes = len(df_sorted.index)
        # ★ 终极防御：紧贴绘图代码前，绝对不可能漏过
        if n_genes == 0 or n_genomes == 0:
            skip(f"{meta_type} 无有效数据，跳过绘图")
            continue

        fig_width = max(10, n_genes * 0.22 + 2)
        fig_height = max(6, n_genomes * 0.35 + 3.0)
        fig = plt.figure(figsize=(fig_width, fig_height))
        # ★ 只用两行：图例 + 主绘图区
        gs = fig.add_gridspec(2, 1, height_ratios=[1.2, 12], hspace=0.05)

        # --- 图例 ---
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

        # --- 主绘图区（色条 + 基因名 + 热图全部画在同一个轴上，保证对齐） ---
        ax = fig.add_subplot(gs[1])

        # 1. 绘制热图本体
        im = ax.imshow(df_sorted.values, cmap='YlOrRd', aspect='auto', interpolation='nearest')

        # 2. 在热图正上方绘制分组色条（同一坐标系 = 绝对对齐）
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
                # 横向 N 等分
                width_per_path = 1.0 / n_paths
                for j, p in enumerate(paths_list):
                    ax.add_patch(mpatches.Rectangle(
                        (i - 0.5 + j * width_per_path, strip_y),
                        width_per_path, strip_h,
                        facecolor=sub_color_dict.get(p, '#999999'),
                        edgecolor='none'))

        # 3. 色条与热图之间的分隔线
        ax.axhline(y=strip_y, color='#AAAAAA', linewidth=0.8, zorder=3)

        # 4. 子通路分组边界虚线（贯穿热图 + 色条）
        prev_sp = None
        for i, g in enumerate(df_sorted.columns):
            curr_sp = gene_to_subpaths.get(g, [""])[0] if gene_to_subpaths.get(g) else ""
            if prev_sp is not None and curr_sp != prev_sp:
                ax.plot([i - 0.5, i - 0.5], [-0.5, strip_y + strip_h],
                        color='#555555', linewidth=1.0, linestyle='--', alpha=0.6, zorder=3)
            prev_sp = curr_sp

        # 5. 基因名恢复到底部（使用原生刻度，保证与热图网格绝对对齐）
        ax.set_xticks(range(n_genes))
        ax.set_xticklabels(df_sorted.columns, rotation=90, fontsize=max(3, min(7, 200/n_genes)), ha='center', va='top')
        ax.tick_params(axis='x', length=0)

        # 6. 扩展 y 轴上方范围，让顶部色条可见
        ax.set_ylim(-0.5, strip_y + strip_h + 0.3)

        # 7. 白色网格线（只覆盖热图区域）
        ax.set_xticks(np.arange(-0.5, n_genes, 1), minor=True)
        ax.set_yticks(np.arange(-0.5, n_genomes, 1), minor=True)
        ax.grid(which='minor', color='white', linestyle='-', linewidth=0.4)
        ax.tick_params(which='minor', size=0)

        # 8. y 轴
        ax.set_yticks(range(n_genomes))
        ax.set_yticklabels(df_sorted.index, fontsize=6)
        ax.tick_params(axis='y', length=0, left=False)
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

        # 9. 数值标注
        for row_idx in range(n_genomes):
            for col_idx in range(n_genes):
                val = df_sorted.iloc[row_idx, col_idx]
                if val > 0:
                    ax.text(col_idx, row_idx, str(int(val)),
                            ha='center', va='center',
                            fontsize=max(3, min(6, 150/n_genes)),
                            color='white' if val > df_sorted.values.max() * 0.6 else 'black',
                            fontweight='bold')

        # 10. 色条
        fig.colorbar(im, ax=ax, fraction=0.02, pad=0.04, shrink=0.75)
        fig.suptitle(f"{meta_type} Metabolism Gene Distribution", y=0.99, fontsize=13, fontweight='bold')
        out_pdf = os.path.join(output_dir, f"{meta_type}_Metabolism_Heatmap.pdf")
        plt.savefig(out_pdf, bbox_inches='tight', dpi=300)
        plt.close()
        ok(f"{meta_type} 代谢热图已保存: {out_pdf}")

    # ==============================================================================
    # 4. 高级 COG 统计与绘图
    # ==============================================================================
    if cog_counts:
        info("正在进行 COG 功能分类统计与高颜值绘图...")
        df_cog = pd.DataFrame(cog_counts).fillna(0).astype(int).T
        # ★ 补零行：确保所有 sorted_genomes 都在 COG 数据中
        #   这样 R 脚本的 drop.tip 不会删任何 tip，树结构保持不变
        if sorted_genomes:
            for g in sorted_genomes:
                if g not in df_cog.index:
                    df_cog.loc[g] = 0
            ordered_idx = [g for g in sorted_genomes if g in df_cog.index]
            df_cog = df_cog.reindex(ordered_idx)

        cog_csv = os.path.join(output_dir, "COG_Category_Statistics.csv")
        df_cog.to_csv(cog_csv)
        ok(f"COG 统计表已保存: {cog_csv}")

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
        ok(f"高颜值 COG 堆叠柱状图已保存: {cog_pdf}")

        # ==============================================================================
        # 5. COG 热图（相对丰度，行序与进化树对齐，列序 A-Z）
        # ==============================================================================
        info("正在生成 COG 丰度热图...")
        df_cog_plot = df_cog[sorted(df_cog.columns)]
        # 使用相对丰度（%）代替 Z-score
        df_pct = df_cog_plot.div(df_cog_plot.sum(axis=1), axis=0) * 100
        df_pct = df_pct.iloc[::-1]          # 30→1，与 CAFE5/BAMM 树一致
        df_cog_plot = df_cog_plot.iloc[::-1]  # 同步反转，保证 raw_val 对齐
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
        ok(f"COG 相对丰度热图已保存: {cog_heatmap_pdf}")


# ==============================================================================
# ================= OrthoFinder UpSet 图专属模块 =====================
# ==============================================================================
def parse_orthogroups_to_binary(og_file):
    """解析 Orthogroups.tsv 并生成二进制存在/缺失矩阵"""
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
        fail(f"解析 Orthogroups.tsv 失败: {e}")
        return None


def plot_custom_upset_and_stats(binary_df, output_dir, min_subset_size=10):
    """使用 upsetplot 标准库绘图，支持按频次过滤，多基因组友好"""
    try:
        import warnings
        warnings.filterwarnings("ignore", category=FutureWarning)
        os.environ['QT_QPA_PLATFORM'] = 'offscreen'

        from upsetplot import UpSet, from_indicators
        genomes = binary_df.columns.tolist()
        n_genomes = len(genomes)
        total_og = len(binary_df)

        # --- 1. 数值统计与导出 ---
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
        ok(f"Orthogroups 数值统计已导出")

        # --- 2. 构建 upsetplot 数据 ---
        upset_data = from_indicators(binary_df.columns, data=binary_df.astype(bool))

        # ====== 策略 A：一张主图（按 min_subset_size 过滤） ======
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
        ok(f"主 UpSet 图已导出")

        # ====== 策略 B：分成两张子图（共享 vs 特有），更清晰 ======
        # 子图1：被 ≥2 个基因组共享的 orthogroups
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
            ok(f"共享子图已导出")

        # 子图2：每个基因组独有的 orthogroups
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
            ok(f"特有子图已导出")

        info(f"共生成 3 张图 + 1 份统计表。可增大 --upset-min 进一步精简。")
        return True
    except ImportError:
        fail("缺少 upsetplot 库，跳过绘图")
        return False
    except Exception as e:
        fail(f"UpSet 绘图异常: {e}")
        return False


# ==============================================================================
# ============================= EggNOG 功能注释 ==============================
# ==============================================================================
def run_eggnog_annotation(prodigal_dir, output_dir, threads, eggnog_db_dir, env_name="genome_egg", env_mgr=None):
    """运行 EggNOG-mapper 对蛋白序列进行功能注释（精确环境调用）"""
    faa_files = sorted(glob.glob(os.path.join(prodigal_dir, "*.faa")))
    if not faa_files:
        skip(f"EggNOG 在 {prodigal_dir} 中未找到 .faa 文件")
        return

    os.makedirs(output_dir, exist_ok=True)
    step_banner(4, f"EggNOG-mapper 功能注释 (共 {len(faa_files)} 个蛋白文件)")

    os.makedirs('/tmp/eggnog_tmp', exist_ok=True)
    for idx, faa_file in enumerate(faa_files, 1):
        base_name = os.path.splitext(os.path.basename(faa_file))[0]
        output_prefix = os.path.join(output_dir, base_name)
        check_file = output_prefix + ".emapper.annotations"
        if os.path.exists(check_file):
            skip(f"[{idx}/{len(faa_files)}] {os.path.basename(check_file)}")
            continue
        info(f"[{idx}/{len(faa_files)}] 正在分析: {os.path.basename(faa_file)}")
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
    done("EggNOG-mapper 注释流程执行完毕")


# ==============================================================================
# ======================= FastANI & CompareM (AAI) ==========================
# ==============================================================================
def sanitize_filename(filename):
    """将文件名中的空格和特殊字符替换为下划线"""
    name, ext = os.path.splitext(filename)
    clean_name = name.strip().replace(" ", "_")
    for ch in ("(", ")", "[", "]", ":", ";", ",", "#", "!", "'", '"'):
        clean_name = clean_name.replace(ch, "_")
    while "__" in clean_name:
        clean_name = clean_name.replace("__", "_")
    clean_name = clean_name.strip("_")
    return clean_name + ext


def prepare_clean_input_for_ani(in_dir, work_dir):
    """创建无空格的符号链接目录，供 FastANI 和 CompareM 使用（自动识别全部DNA序列格式）"""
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
        # 统一重命名为 .fna 后缀，确保 CompareM --file_ext fna 能正确匹配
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
    """执行 FastANI 和 CompareM (AAI) 分析流水线（conda run 调用）"""
    import pandas as pd
    import numpy as np
    ani_dir = os.path.join(output_dir, "03_fastani_comparem")
    os.makedirs(ani_dir, exist_ok=True)

    step_banner(3, "FastANI (ANI) & CompareM (AAI) 分析")
    genome_files = []
    for ext in (".fna", ".fasta", ".fa", ".FNA", ".FASTA", ".FA"):
        genome_files.extend(glob.glob(os.path.join(input_dir, f"*{ext}")))
    genome_files = sorted(set(genome_files))
    if not genome_files:
        skip(f"在 {input_dir} 中未找到任何基因组文件")
        return

    # 1. 运行 FastANI
    info("开始计算平均核苷酸同一性 (ANI)...")
    genome_list_file = os.path.join(ani_dir, "genome_list.txt")
    with open(genome_list_file, "w") as f:
        for gf in genome_files:
            f.write(os.path.abspath(gf) + "\n")
    fastani_out = os.path.join(ani_dir, "fastani.out")
    if not os.path.exists(fastani_out):
        fastani_args = ["--ql", genome_list_file, "--rl", genome_list_file,
                        "-o", fastani_out, "-t", str(threads), "--minFraction", "0"]
        result = env_mgr.run_tool(env_name, "fastANI", fastani_args,
                                  log_file=GLOBAL_LOG_FILE, spinner_name="FastANI 计算")
        if result.returncode == 0:
            ok("FastANI 运行完成")
        else:
            fail("FastANI 运行失败")
            return
    else:
        skip("FastANI 已有结果")

    # 2. 运行 CompareM
    info("开始计算平均氨基酸同一性 (AAI)...")
    comparem_dir = os.path.join(ani_dir, "comparem_out")
    aai_summary = os.path.join(comparem_dir, "aai", "aai_summary.tsv")
    if not os.path.exists(aai_summary):
        if os.path.exists(comparem_dir):
            shutil.rmtree(comparem_dir)
        os.makedirs(comparem_dir, exist_ok=True)
        comparem_args = ["aai_wf", "--file_ext", "fna", "-c", str(threads), input_dir, comparem_dir]
        result = env_mgr.run_tool(env_name, "comparem", comparem_args,
                                  log_file=GLOBAL_LOG_FILE, spinner_name="CompareM 计算")
        if result.returncode == 0:
            ok("CompareM 运行完成")
        else:
            fail("CompareM 运行失败")
            return
    else:
        skip("CompareM 已有结果")

    # 3. 生成右上三角矩阵
    info("正在生成右上三角数据表格...")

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
        ok(f"成功生成矩阵: {os.path.basename(output_file)}")

    # ---------- 处理 ANI ----------
    ani_file = os.path.join(ani_dir, "fastani.out")
    if os.path.exists(ani_file):
        try:
            ani_df = pd.read_csv(ani_file, sep="\t", header=None, names=["query", "ref", "ani", "match", "total"])
            ani_df["query"] = ani_df["query"].apply(restore_name)
            ani_df["ref"] = ani_df["ref"].apply(restore_name)
            generate_upper_triangular_matrix(ani_df, "ani", "query", "ref", os.path.join(ani_dir, "ANI_Upper_Matrix.tsv"))
        except Exception as e:
            fail(f"处理 FastANI 结果时出错: {e}")

    # ---------- 处理 AAI ----------
    aai_file = os.path.join(ani_dir, "comparem_out", "aai", "aai_summary.tsv")
    if os.path.exists(aai_file):
        try:
            aai_df = pd.read_csv(aai_file, sep="\t")
            info(f"CompareM 输出列名: {list(aai_df.columns)}")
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
                info(f"使用列: A='{col_a}', B='{col_b}', AAI='{col_aai}'")
                aai_df[col_a] = aai_df[col_a].astype(str).map(restore_name)
                aai_df[col_b] = aai_df[col_b].astype(str).map(restore_name)
                aai_df = aai_df.drop_duplicates(subset=[col_a, col_b])
                generate_upper_triangular_matrix(aai_df, col_aai, col_a, col_b, os.path.join(ani_dir, "AAI_Upper_Matrix.tsv"))
            else:
                fail(f"无法识别 CompareM 输出列名。可用列: {list(aai_df.columns)}")
        except Exception as e:
            fail(f"处理 CompareM 结果时出错: {e}")


def merge_ani_aai_upper_matrices(ani_dir, force=False):
    """将 ANI / AAI 上三角矩阵合并为 Excel (Merged_ANI_AAI.xlsx)。

    每个数据单元格内两行显示：第一行 ANI，第二行 AAI（自动换行）。
    需要同目录下已有 ANI_Upper_Matrix.tsv 与 AAI_Upper_Matrix.tsv。
    """
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Alignment, Font, PatternFill
    except ImportError:
        fail("缺少 openpyxl 库，无法生成 ANI/AAI 合并 Excel。"
             "请在 genome_wf 环境中安装: conda run -n genome_wf pip install openpyxl")
        return None

    ani_file = os.path.join(ani_dir, "ANI_Upper_Matrix.tsv")
    aai_file = os.path.join(ani_dir, "AAI_Upper_Matrix.tsv")
    out_path = os.path.join(ani_dir, "Merged_ANI_AAI.xlsx")
    if not force and os.path.exists(out_path):
        skip("Merged_ANI_AAI.xlsx — 已存在，跳过")
        return out_path
    if not (os.path.exists(ani_file) and os.path.exists(aai_file)):
        skip("缺少 ANI/AAI 上三角矩阵，跳过合并 Excel 生成")
        return None

    def read_upper(path):
        """读取上三角矩阵，自动补全对称值，跳过空字段和异常字符"""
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
    ok(f"ANI/AAI 合并表已保存: {out_path}")
    return out_path


# ============================================================================
# ======================= 高级分析函数定义区域 ===========================
# ============================================================================
def advanced_cafe_visualization(cafe_out_dir, tree_file, output_dir, fna_input_dir, env_mgr=None, reverse_rename_map=None):
    try:
        tree_pdf = os.path.join(output_dir, "cafe_tree_plot.pdf")
        cafeplotter_path = env_mgr.get_tool_path("genome_wf", "cafeplotter")
        if cafeplotter_path:
            cmd_plot = [cafeplotter_path, "-i", cafe_out_dir, "-o", f"{output_dir}/plots", "--format", "pdf"]
            info("尝试运行 cafeplotter 绘图...")
            try:
                subprocess.run(cmd_plot, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                plot_pdfs = glob.glob(os.path.join(output_dir, "plots", "*.pdf"))
                if plot_pdfs:
                    shutil.copy2(plot_pdfs[0], tree_pdf)
                    ok("树图已生成整合")
            except:
                skip("cafeplotter 失败，仅生成特征图")
        else:
            skip("未找到 cafeplotter，仅生成特征图")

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

        info("绘制基因家族数目与基因组大小组合图...")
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
        ok(f"侧边组合图绘制完毕: {right_pdf}")

        if os.path.exists(tree_pdf) and os.path.exists(right_pdf) and 'PdfMerger' in globals():
            final_pdf = os.path.join(output_dir, "Final_Figure_CAFE5.pdf")
            merger = PdfMerger()
            merger.append(tree_pdf)
            merger.append(right_pdf)
            with open(final_pdf, "wb") as fout:
                merger.write(fout)
            merger.close()

        info("正在导出节点、分支详细统计表...")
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
        ok("绘图支持数据已全部导出为 TSV 格式")

    except Exception as e:
        fail(f"CAFE5 可视化异常: {e}")


def get_genome_names_from_prodigal(prodigal_dir):
    """从Prodigal输出目录自动提取基因组名称列表"""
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
        ok("树文件已清洗（纯净 Newick 格式）")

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
        ok("性状数据已生成")

    prior_file = os.path.join(bamm_dir, "bamm_priors.txt")
    if not os.path.exists(prior_file):
        prior_script = os.path.join(bamm_dir, "generate_priors.R")
        with open(prior_script, 'w') as f:
            f.write(f'''library(BAMMtools, warn.conflicts=FALSE)
    tree <- read.tree("{os.path.basename(target_tree)}")
    setBAMMpriors(phy = tree, outfile = "bamm_priors.txt")''')
        prior_result = env_mgr.run_with_conda_run("genome_wf", "Rscript generate_priors.R", cwd=bamm_dir, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        if not os.path.exists(prior_file):
            fail("BAMM prior 文件生成失败，请检查 BAMMtools R 包是否已安装")
            return None, None, None
        ok("BAMM prior 文件已生成")

    ctl_file = os.path.join(bamm_dir, "bamm.ctl")
    if not os.path.exists(ctl_file):
        # ★ 读取 R 生成的先验参数，替换硬编码的错误值
        lambda_init_prior = 0.01  # 安全的回退默认值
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
                        # BAMMtools setBAMMpriors 输出格式: "key = value"
                        if '=' in line:
                            val_str = line.split('=', 1)[1].strip().split()[0]
                            try:
                                prior_vals.append(float(val_str))
                            except ValueError:
                                continue
                        else:
                            # 纯数字格式（兼容）
                            try:
                                prior_vals.append(float(line.split()[0]))
                            except ValueError:
                                continue
                
                if len(prior_vals) >= 3:
                    lambda_init_prior = prior_vals[0]
                    lambda_shift_prior = prior_vals[1]
                    mu_init_prior = prior_vals[2]
                    info(f"✔ BAMM 已读取正确的先验参数: lambdaInit={lambda_init_prior}, lambdaShift={lambda_shift_prior}, muInit={mu_init_prior}")
                else:
                    fail("BAMM 先验文件格式不正确 (需至少3个浮点数)，将使用默认先验")
            except Exception as e:
                fail(f"解析 BAMM 先验文件失败: {e}，将使用默认先验")
        else:
            fail("未找到 BAMM 先验文件，将使用默认先验（可能导致 MCMC 不收敛）！")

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
        skip("BAMM MCMC 结果文件已存在")
        return chain_file, event_file

    exe = "mamba" if shutil.which("mamba") else "conda"
    full_cmd = f"{exe} run -n genome_wf bamm -c bamm.ctl"
    global GLOBAL_LOG_FILE
    if not run_tool_with_spinner(full_cmd, "BAMM MCMC 分析", GLOBAL_LOG_FILE, shell=True, cwd=bamm_dir):
        fail("BAMM 计算中断")
        return None, None

    if os.path.exists(chain_file):
        try:
            df = pd.read_csv(chain_file, sep=',', comment='#')
            if 'logLik' in df.columns and len(df) > 50:
                burnin = len(df) // 2
                mean_lik = df.iloc[burnin:]['logLik'].mean()
                info(f"MCMC 完成 — 后验平均对数似然 (去Burn-in): {mean_lik:.2f}")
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
cat(" -> BAMM 绘图与速率提取...\\n")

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
cat(" ✔ 分支速率表已导出: branch_rates_table.tsv\\n")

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
cat(" ✔ 节点速率汇总已导出: node_rates_summary.tsv\\n")

cat(" -> 生成 iTOL 注释文件...\\n")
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
cat(" ✔ iTOL 注释文件已导出: itol_lambda_strip.txt\\n")

trait_vec <- NULL
if(file.exists("{os.path.basename(trait_file)}")) {{
 trait <- read.table("{os.path.basename(trait_file)}", header = FALSE, stringsAsFactors = FALSE)
 if(ncol(trait) >= 2) {{
  colnames(trait)[1:2] <- c("species", "count"); trait_vec <- setNames(trait$count, trait$species)
 }}
}}

# ====================================================================
# 图1: 基本速率树 (仅颜色+基因组名, 无数字标注)
# ====================================================================
pdf("{out_plot_prefix}_1_rate_tree.pdf", width = 12, height = 10)
plot.bammdata(edata, lwd = 3, legend = TRUE, labels = TRUE, cex = 0.6)
title(main = "BAMM Speciation Rate Tree",
      sub = "Color = speciation rate (cool = slow, warm = fast)",
      cex.main = 1.3, cex.sub = 0.9, col.sub = "gray30")
dev.off(); cat(" ✔ 图1 速率树完成\\n")

# ====================================================================
# 图2: 速率-时间曲线
# ====================================================================
pdf("{out_plot_prefix}_2_rate_through_time.pdf", width = 10, height = 6)
plotRateThroughTime(edata, intervalCol = "steelblue", avgCol = "darkred")
dev.off(); cat(" ✔ 图2 速率-时间曲线完成\\n")

# ====================================================================
# 图3: 可信速率转换集 (BAMM原生图)
# ====================================================================
pdf("{out_plot_prefix}_3_credible_shifts.pdf", width = 10, height = 8)
css <- credibleShiftSet(edata, expectedNumberOfShifts = 1, threshold = 5)
if(length(css$eventNode) > 0) {{
 plot(css, show.node.labels = TRUE, cex = 0.7)
}} else {{
 plot.bammdata(edata, lwd = 2, labels = TRUE, cex = 0.6)
 mtext("Posterior probability < 5 for all possible shifts", side = 1, line = 3.5, cex = 1.1, col = "red")
}}
dev.off(); cat(" ✔ 图3 可信速率转换完成\\n")

# ====================================================================
# 图4: 性状-速率相关性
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
dev.off(); cat(" ✔ 图4 性状-速率相关性完成\\n")

# ====================================================================
# 图5: MCMC 诊断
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
dev.off(); cat(" ✔ 图5 MCMC 诊断完成\\n")

# ====================================================================
# 图6: 所有内部节点速率标注图 (保留原版)
# ====================================================================
cat(" -> 生成图6: 所有内部节点速率标注图...\\n")

pdf("bamm_ggtree_annotated.pdf", width = 16, height = 10)

# labels=TRUE: 右侧显示基因组名; tip速率由颜色表示
plot.bammdata(edata, lwd = 3, legend = TRUE, labels = TRUE, cex = 0.6)

# 内部节点标注纯数字速率 (无前缀, 无Unicode)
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
cat(" ✔ 图6 所有节点标注图已导出: bamm_ggtree_annotated.pdf\\n")

# ====================================================================
# 图7: 显著速率转换节点标注图 (仅标记关键节点)
# ====================================================================
cat(" -> 生成图7: 显著速率转换节点标注图...\\n")

pdf("{out_plot_prefix}_7_shift_nodes_annotated.pdf", width = 14, height = 10)

# 底图: 速率树
plot.bammdata(edata, lwd = 3, legend = TRUE, labels = TRUE, cex = 0.6)

# ---- 计算每个节点的速率转换后验概率 ----
shift_samples <- edata$eventData
n_samples <- length(shift_samples)
shift_counts <- table(unlist(lapply(shift_samples, function(x) x$node)))
shift_probs <- shift_counts / n_samples

# ---- 识别显著转换节点 (后验概率 >= 5%) ----
threshold_prob <- 0.05
sig_shift_nodes <- as.integer(names(shift_probs[shift_probs >= threshold_prob]))
# 只保留内部节点 (node > n_tips)
sig_shift_nodes <- sig_shift_nodes[sig_shift_nodes > n_tips]

cat(" -> 检测到 ", length(sig_shift_nodes), " 个显著速率转换节点 (后验概率 >= ",
    threshold_prob * 100, "%)\\n")

if(length(sig_shift_nodes) > 0) {{
 # 在显著转换节点画红色大圆圈
 ape::nodelabels(
  node = sig_shift_nodes,
  pch = 21,
  bg = "red",
  cex = 1.8,
  col = "darkred"
 )

 # 在圆圈旁标注后验概率和速率值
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

 # 导出显著转换节点表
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
 cat(" ✔ 显著转换节点表已导出: significant_shift_nodes.tsv\\n")

 subtitle_text <- paste0("Red circles = significant rate shift nodes (posterior prob >= ",
  threshold_prob * 100, "%); PP = posterior probability, L = lambda")
}} else {{
 subtitle_text <- "No significant rate shift nodes detected (all posterior prob < 5%)"
 cat(" ⚠ 未检测到显著速率转换节点\\n")
}}

title(main = "BAMM Speciation Rate Tree with Significant Shift Nodes",
      sub = subtitle_text,
      cex.main = 1.3, cex.sub = 0.75, col.sub = "gray30")

dev.off()
cat(" ✔ 图7 显著速率转换节点标注图已导出\\n")
'''
    with open(r_script, 'w') as f:
        f.write(script_content)
    return r_script


# ====================== RGI 耐药基因注释 ======================
def run_rgi_pipeline(input_dir, output_dir, threads, db_dir=None, force=False, env_mgr=None):
    """直接执行 RGI-CARD 耐药基因注释"""
    rgi_output_dir = os.path.join(output_dir, "05_rgi")
    if force and os.path.exists(rgi_output_dir):
        shutil.rmtree(rgi_output_dir)
    os.makedirs(rgi_output_dir, exist_ok=True)

    # ★ 修复：db_dir 为空时跳过
    if not db_dir or not os.path.isdir(db_dir):
        skip(f"RGI 数据库目录无效或未指定 ({db_dir})，跳过 RGI 步骤")
        return

    seq_files = sorted(set(sum([glob.glob(os.path.join(input_dir, f"*{ext}")) for ext in (".fna", ".fasta", ".fa", ".faa")], [])))
    if not seq_files:
        skip("RGI 未找到序列文件")
        return

    # ★ 核心：在输出目录内部创建专用工作目录，将 localDB 软链接放在那里
    # 不再污染用户的工作目录 (os.getcwd())
    rgi_working_dir = os.path.join(rgi_output_dir, "rgi_working")
    os.makedirs(rgi_working_dir, exist_ok=True)
    local_db_link = os.path.join(rgi_working_dir, "localDB")
    if not os.path.exists(local_db_link):
        try:
            os.symlink(db_dir, local_db_link)
            info(f"RGI 已创建软链接: {local_db_link} -> {db_dir}")
        except OSError:
            info("RGI 软链接创建失败，正在复制数据库目录...")
            shutil.copytree(db_dir, local_db_link)
            info(f"RGI 已复制数据库至: {local_db_link}")

    n_seq = len(seq_files)
    all_exist = not force and n_seq > 0 and all(
        os.path.exists(os.path.join(rgi_output_dir, os.path.splitext(os.path.basename(f))[0], os.path.splitext(os.path.basename(f))[0] + ".txt"))
        for f in seq_files
    )
    if all_exist:
        skip(f"[Step 05] RGI-CARD 耐药基因注释 — 已完成，跳过 ({n_seq} 个序列)")
        # 清理工作目录（localDB 软链接在其中）
        if os.path.exists(rgi_working_dir):
            shutil.rmtree(rgi_working_dir, ignore_errors=True)
        if 'log_f_rgi' in locals() and log_f_rgi:
            log_f_rgi.close()
        return

    step_banner(5, f"RGI-CARD 耐药基因注释 (共 {n_seq} 个序列)")
    for idx, seq_file in enumerate(seq_files, 1):
        base_name = os.path.splitext(os.path.basename(seq_file))[0]
        out_dir = os.path.join(rgi_output_dir, base_name)
        out_prefix = os.path.join(out_dir, base_name)
        check_file = out_prefix + ".txt"
        percent = idx / n_seq
        bar = '█' * int(40 * percent) + '─' * (40 - int(40 * percent))
        status_msg = f"\r → [{bar}] {idx}/{n_seq} ({base_name})"
        if not force and os.path.exists(check_file):
            print(status_msg + " [跳过]", end='', flush=True)
            continue
        os.makedirs(out_dir, exist_ok=True)
        seq_type = "contig" if os.path.splitext(seq_file)[1].lower() in (".fna", ".fasta", ".fa") else "protein"

        # ★ 改用 conda run 调用
        args = ["main", "--input_sequence", seq_file, "--output_file", out_prefix,
                "--clean", "--include_loose", "-t", seq_type, "-n", str(threads), "--local"]
        print(status_msg + " [注释中]", end='', flush=True)
        try:
            result = env_mgr.run_tool("genome_rgi", "rgi", args, log_file=GLOBAL_LOG_FILE, cwd=rgi_working_dir, spinner_name=f"RGI {base_name}")
            if result.returncode == 0 and os.path.exists(check_file):
                print(status_msg + " [完成]", end='', flush=True)
            else:
                print(status_msg + " [失败]", end='', flush=True)
                print()
                fail(f"RGI 失败: {base_name}")
                if result.stderr:
                    stderr_text = result.stderr.decode("utf-8", errors="ignore") if isinstance(result.stderr, bytes) else result.stderr
                    info(f"{stderr_text.strip().split(chr(10))[-1]}")
        except FileNotFoundError:
            print(status_msg + " [失败]", end='', flush=True)
            print()
            fail("未找到 RGI 程序 (环境: genome_rgi)")
            break
    print()
    ok(f"RGI-CARD 耐药基因注释全部完成 ({n_seq} 个序列)")
    # 清理工作目录（localDB 软链接在其中）
    if os.path.exists(rgi_working_dir):
        shutil.rmtree(rgi_working_dir, ignore_errors=True)
    ok("RGI 临时工作目录已清理")
    if 'log_f_rgi' in locals() and log_f_rgi:
        log_f_rgi.close()


# ==============================================================================
# ===================== CARD 注释结果可视化模块 ================================
# ==============================================================================
def run_card_visualization(rgi_dir, output_dir, env_mgr=None, force=False, filter_cutoff=True, keep_cutoff=("Perfect", "Strict"), project_output_dir=None, rename_map=None, sorted_genomes=None):
    """
    读取所有基因组的 RGI 输出，生成三种可视化图 (纯 matplotlib + scipy)：
      1. 聚类热图 — 每个 cell 有白色描边，行/列树与热图对齐
      2. 耐药机制堆叠条形图
      3. 基因-药物类别冲击图 (使用 R + ggalluvial)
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
        skip("CARD 可视化 — 已有结果，跳过")
        return
    os.makedirs(out_viz, exist_ok=True)

    # ── 收集所有 RGI 输出文件 ──
    txt_files = []
    for root, dirs, files in os.walk(rgi_dir):
        for f in files:
            if f.endswith(".txt") and "temp" not in root.lower() and "temp" not in f.lower():
                txt_files.append(os.path.join(root, f))
    if not txt_files:
        skip("未找到任何 RGI 输出文件，跳过可视化")
        return
    info(f"找到 {len(txt_files)} 个 RGI 结果文件，开始解析...")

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
            fail(f"读取 {txt} 失败: {e}")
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
        skip("没有有效的高可信抗性基因数据，跳过可视化")
        return

    # ── 构建基因计数矩阵 ──
    all_aro = sorted(set().union(*[set(d.keys()) for d in sample_aro.values()]))

    # ====== 应用树序重命名与排序 ======
    if rename_map:
        sample_aro = {rename_map.get(k, k): v for k, v in sample_aro.items()}
        sample_mechanism = {rename_map.get(k, k): v for k, v in sample_mechanism.items()}

    if sorted_genomes:
        samples = [g for g in sorted_genomes if g in sample_aro.keys()]
    else:
        samples = sorted(sample_aro.keys())

    # 变量名改为 count_df 以体现语义
    count_df = pd.DataFrame(0, index=samples, columns=all_aro)
    for s, aro_dict in sample_aro.items():
        for aro, count in aro_dict.items():
            if aro in count_df.columns:
                count_df.loc[s, aro] = count

    # ====================================================================
    # ========== 1. 聚类热图 (使用真实进化树或数据聚类) ==========
    # ====================================================================
    info("绘制热图...")
    try:
        if count_df.shape[1] < 2:
            skip("抗性基因种类少于2，无法画热图")
        else:
            df_sorted = count_df.iloc[::-1]
            n_rows, n_cols = df_sorted.shape

            # 创建图形
            fig_w = max(12, n_cols * 0.28 + 3)
            fig_h = max(6, n_rows * 0.4 + 2)
            fig, ax_heat = plt.subplots(figsize=(fig_w, fig_h))

            # 热图：修改 cmap 为 YlOrRd
            im = ax_heat.imshow(df_sorted.values, cmap='YlOrRd', aspect='auto', interpolation='nearest')
                
            ax_heat.set_xticks(range(n_cols))
            ax_heat.set_xticklabels(df_sorted.columns, rotation=90, fontsize=max(4, min(7, 150 / n_cols)))
            ax_heat.set_yticks(range(n_rows))
            ax_heat.set_yticklabels(df_sorted.index, fontsize=8)
            ax_heat.spines['top'].set_visible(False)
            ax_heat.spines['right'].set_visible(False)
                
            # 白色描边
            ax_heat.set_xticks(np.arange(-0.5, n_cols, 1), minor=True)
            ax_heat.set_yticks(np.arange(-0.5, n_rows, 1), minor=True)
            ax_heat.grid(which='minor', color='white', linestyle='-', linewidth=0.5)
            ax_heat.tick_params(which='minor', size=0)
                
            # ★ 新增：添加数值标注
            for r in range(n_rows):
                for c in range(n_cols):
                    val = df_sorted.iloc[r, c]
                    if val > 0:
                        ax_heat.text(c, r, str(int(val)), ha='center', va='center',
                                     fontsize=max(3, min(5, 120 / n_cols)),
                                     color='white' if val > df_sorted.values.max() * 0.6 else 'black',
                                     fontweight='bold')
                
            fig.colorbar(im, ax=ax_heat, fraction=0.02, pad=0.04)
            # ★ 修改标题为 Copy Number
            fig.suptitle("ARG Copy Number Heatmap", y=0.98, fontsize=12, fontweight='bold')
            heatmap_pdf = os.path.join(out_viz, "Heatmap.pdf")
            plt.savefig(heatmap_pdf, dpi=300)
            plt.close()
            ok(f"热图已保存: {heatmap_pdf}")
    except Exception as e:
        fail(f"热图绘制失败: {e}")

    # ====================================================================
    # ========== 2. 耐药机制堆叠条形图 ==========
    # ====================================================================
    if sample_mechanism:
        info("绘制耐药机制条形图...")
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
                ok(f"条形图已保存: {barplot_pdf}")
            else:
                skip("耐药机制数据全为0，跳过条形图")
        except Exception as e:
            fail(f"条形图绘制失败: {e}")
    else:
        skip("未找到耐药机制数据，跳过条形图")

    # ====================================================================
    # ========== 3. 冲击图 (R + ggalluvial) ==========
    # ====================================================================
    info("准备冲击图数据...")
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
cat(" -> 读取关联数据...\\n")
dat <- read.csv("{link_csv}", stringsAsFactors=FALSE)
if(nrow(dat) == 0) quit()
dat_sum <- as.data.frame(table(dat$ARG, dat$Drug_Class))
colnames(dat_sum) <- c("ARG", "Drug_Class", "Freq")
dat_sum <- dat_sum[dat_sum$Freq > 0, ]
cat(" -> 绘制冲击图...\\n")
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
cat(" ✔ 冲击图已保存\\n")
'''
            with open(r_script, "w") as f:
                f.write(r_content)

            if env_mgr:
                result = env_mgr.run_with_conda_run("genome_wf",
                                                  f"Rscript {os.path.basename(r_script)}",
                                                  cwd=out_viz,
                                                  capture_output=True, text=True)
                if result.returncode == 0 and os.path.exists(alluvial_pdf):
                    ok(f"冲击图已保存: {alluvial_pdf}")
                else:
                    fail("冲击图绘制失败，请检查 R 包 ggalluvial 是否安装")
                    if result.stderr:
                        info(f"R 错误: {result.stderr.strip()}")
            else:
                skip("未提供 env_mgr，跳过冲击图生成")
        else:
            skip("没有基因-药物关联数据，跳过冲击图")
    else:
        skip("没有药物类别信息，跳过冲击图")

    # ── 汇总表格 ──
    summary_csv = os.path.join(out_viz, "ARG_summary.csv")
    count_df.to_csv(summary_csv)
    ok(f"抗性基因计数矩阵已保存: {summary_csv}")
    done("CARD 可视化模块完成")


# ==============================================================================
# ===================== antiSMASH 次级代谢产物基因簇注释 ========================
# ==============================================================================
def run_antismash_pipeline(input_dir, output_dir, threads, env_name="genome_antismash",
                           env_mgr=None, force=False, taxon="bacteria",
                           genefinding_tool="prodigal", extra_args="",
                           rename_map=None, sorted_genomes=None):
    """
    批量运行 antiSMASH，逐基因组断点续传，最后汇总 bgc_summary.csv。
    输入为基因组 FASTA（独立于 Prodigal/EggNOG），输出目录: 04d_antismash/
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
        skip(f"antiSMASH 在 {input_dir} 中未找到基因组文件")
        return

    # 完整度表（Step 1 已产出），用于归一化列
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
            info(f"读取完整度表失败(将跳过归一化列): {e}")

    step_banner(44, f"antiSMASH 次级代谢基因簇注释 (共 {len(genome_files)} 个基因组)")

    # ── JSON 解析：兼容 records 为 dict/list、area/feature 两种结构 ──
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
            if "areas" in rec:                                   # 结构一: areas
                for area in rec["areas"]:
                    regions.extend(area.get("regions", []) or area.get("region", []))
            if len(regions) == n_before and isinstance(rec.get("regions"), list):
                for r in rec["regions"]:                         # 结构二: record 级 regions
                    if isinstance(r, dict) and (r.get("products") or r.get("product")):
                        regions.append({"contig_edge": bool(r.get("contig_edge")),
                                        "products": r.get("products") or [r.get("product")]})
            if len(regions) == n_before:                         # 结构三: features 扫描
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
                skip(f"[{idx}/{len(genome_files)}] {base} (已有结果)")
                continue
            info(f"[{idx}/{len(genome_files)}] {base}: json 无法解析, 将重跑")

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
            fail(f"未找到 antismash 程序 (环境: {env_name})")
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
            fail(f"antiSMASH 失败: {base}")

    if not results:
        fail("antiSMASH 无任何成功结果")
        return

    # ── 汇总表（应用树序重命名，与其他模块一致）──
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
    ok(f"antiSMASH 汇总表已保存: {csv_path}")
    if failed:
        info(f"失败的基因组({len(failed)}): {', '.join(failed)} — 重跑同一命令自动重试")
    done("antiSMASH 模块完成")


# ==============================================================================
# ================================= 主程序入口 =================================
# ==============================================================================
def main():
    # ★ 自动重启：当前环境缺少库时，自动在 genome_wf 中重新启动自己
    if not _CORE_LIBS_AVAILABLE and "--_restarted" not in sys.argv:
        exe = "mamba" if shutil.which("mamba") else "conda"
        print(f"⚠ 当前环境缺少 Python 库 ({_MISSING_LIB_NAME})")
        print(f"→ 自动在 genome_wf 环境中重新启动脚本...")
        new_argv = sys.argv + ["--_restarted"]
        result = subprocess.run([exe, "run", "-n", "genome_wf", "python"] + new_argv)
        sys.exit(result.returncode)
    elif not _CORE_LIBS_AVAILABLE and "--_restarted" in sys.argv:
        print(f"✖ genome_wf 环境中也缺少库 ({_MISSING_LIB_NAME})，请手动安装：")
        print(f"  conda run -n genome_wf mamba install -c conda-forge {_MISSING_LIB_NAME}")
        sys.exit(1)

    global GLOBAL_LOG_FILE
    parser = argparse.ArgumentParser(description="物种分歧时间自动化流水线 + 高级CAFE5/BAMM模块")
    parser.add_argument("-i", "--input", required=True, help="包含基因组 文件的输入目录")
    parser.add_argument("-o", "--output", required=True, help="结果输出目录")
    parser.add_argument("-t", "--threads", type=int, default=4, help="运行所分配的CPU核心数 (默认: 4)")
    parser.add_argument('--upset-min', type=int, default=10, help='UpSet图最低展示频次，越大图越精简 (默认: 10)')
    parser.add_argument('--skip-quality', action='store_true', help='跳过 Step 1 基因组质量评估 (CheckM2 + barrnap + tRNAscan-SE)')
    parser.add_argument('--force', action='store_true', help='强制重新运行所有步骤，忽略已有结果（用于彻底重跑）')
    parser.add_argument('--genome-ov-env', type=str, default='genome_ov', help='基因组质量评估工具所在的 conda 环境名 (默认: genome_ov)')
    parser.add_argument('--checkm2-threads', type=int, default=30, help='CheckM2 使用的线程数 (默认: 30)')
    parser.add_argument('--skip-ani', action='store_true', help='跳过 Step 3 FastANI & CompareM 分析')
    parser.add_argument('--skip-eggnog', action='store_true', help='跳过 Step 4 EggNOG 功能注释')
    parser.add_argument('--genome-egg-env', type=str, default='genome_egg', help='EggNOG工具所在的 conda 环境名 (默认: genome_egg)')
    parser.add_argument('--eggnog-db-dir', type=str, default='', help='EggNOG 数据库的绝对路径 (不指定则使用 emapper 默认路径)')
    parser.add_argument('--rgi-db-dir', type=str, default=os.environ.get('RGI_DB_DIR', ''),
                        help='RGI 本地数据库目录 (也可通过环境变量 RGI_DB_DIR 设置；不提供时跳过 RGI 步骤并提示)')
    parser.add_argument('--outgroup', type=str, default='',
                        help='逗号分隔的外群基因组名 (匹配输入文件名/树 tip 名，如 "Gloeobacter" 或 "S_onei,V_chol")。'
                             '用于 IQ-TREE 外群指定与树可视化排序；不提供时按 S_onei/V_chol/Gloeobacter 自动识别')
    parser.add_argument('--aa-ratefile', type=str, default='',
                        help='MCMCtree aaRatefile 路径 (默认自动探测: conda env dat/lg.dat → PAML_DAT 环境变量)')
    parser.add_argument('--skip-rgi', action='store_true', help='跳过 RGI 耐药基因注释模块')
    parser.add_argument('--skip-antismash', action='store_true', help='跳过 Step 44 antiSMASH 次级代谢基因簇注释')
    parser.add_argument('--antismash-env', type=str, default='genome_antismash', help='antiSMASH 所在的 conda 环境名 (默认: genome_antismash)')
    parser.add_argument('--antismash-taxon', type=str, default='bacteria', choices=['bacteria', 'eukaryota', 'fungi'], help='antiSMASH 分类单元 (默认: bacteria)')
    parser.add_argument('--antismash-extra', type=str, default='', help='传给 antiSMASH 的额外参数, 如 "--cb-general --fullhmmer"')
    parser.add_argument('--calibration-file', type=str, default='', help='TSV格式的化石校准与外群配置文件。'
                            '包含三列: Type(outgroup/root/mrca/tip), Targets, Calibration。'
                            '若不提供，将不对树进行校准注入和强制二叉化。')
    parser.add_argument('--cafe-min-fraction', type=float, default=0.1, help='CAFE5 过滤阈值：家族至少在多大比例的物种中出现才保留 (0~1)，默认 0.1 即 10%%')
    parser.add_argument('--mcmctree-rhos', type=str, default='', help='逗号分隔的采样比例列表，用于敏感性分析 (如 "0.01,0.1,0.3")。默认为空，即只跑 rho=0.1')
    parser.add_argument('--metadata', type=str, default='',
                        help='元数据CSV文件路径 (必须包含 Genome, Is_Rep 列)。'
                             'Is_Rep=1的代表基因组用于CAFE5/BAMM; Is_Rep=0的仅用于建树和展示; '
                             '未出现在CSV中的基因组默认视为代表')
    parser.add_argument('--stop-at', type=int, default=0, 
                        help='指定运行到哪一步后停止 (1:质量评估, 2:Prodigal, 3:ANI/AAI, 4:EggNOG, 5:RGI, 6:OrthoFinder, 7:MAFFT, 8:IQ-TREE, 9:MCMCtree, 10:CAFE5, 11:BAMM)。默认为0，即运行全部步骤')
    parser.add_argument('--only', type=int, default=0,
                        help='快捷单模块模式：仅运行指定步骤并自动补齐最少前置依赖，运行完即退出。'
                             '1:质量评估, 2:Prodigal, 3:ANI, 4:EggNOG, 5:RGI, '
                             '12:GC含量报告, '
                             '6:OrthoFinder, 7:MAFFT, 8:IQ-TREE, '
                             '41:代谢+COG, 42:CAZy, 43:KEGG, 44:antiSMASH, 55:CARD可视化, 65:UpSet图, '
                             '91:收敛诊断, 92:先验敏感性, 93:全似然对比')

    parser.add_argument('--_restarted', action='store_true', help=argparse.SUPPRESS)
    parser.add_argument('--run-analysis', action='store_true',
                        help='主流程结束后自动串联下游分析总成脚本 analysis_wf.py (--all)，'
                             'metadata 由其自动发现 (results 目录及其上级的 metadata.tsv 等)，'
                             'MAG 集合由 metadata Group 列自动推导')
    args = parser.parse_args()

    # 全局 aaRatefile：CLI 显式指定优先
    if getattr(args, 'aa_ratefile', ''):
        globals()['_CLI_AA_RATEFILE'] = args.aa_ratefile
    # 外群列表（--outgroup 逗号分隔），供 IQ-TREE 与树可视化使用
    cli_outgroup_names = [t.strip() for t in getattr(args, 'outgroup', '').split(',') if t.strip()]

    # ================== 快捷单模块模式拦截器 ==================
    if args.only > 0:
        banner(f"🚀 快捷单模块模式: 仅运行 Step {args.only}")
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
        
        # --- 定义智能依赖补齐函数 ---
        def ensure_prodigal():
            if not (os.path.exists(prodigal_dir) and len(glob.glob(os.path.join(prodigal_dir, "*.faa"))) > 0):
                info("⚠️ 缺少前置依赖，正在自动运行 Step 2: Prodigal...")
                run_prodigal(input_dir, output_dir, threads, env_mgr)
            else:
                ok("✔ 检测到已有 Prodigal 结果，跳过")

        def ensure_eggnog():
            ensure_prodigal()
            if not (os.path.exists(eggnog_dir) and len(glob.glob(os.path.join(eggnog_dir, "*.emapper.annotations"))) > 0):
                info("⚠️ 缺少前置依赖，正在自动运行 Step 4: EggNOG...")
                run_eggnog_annotation(prodigal_dir, eggnog_dir, threads, args.eggnog_db_dir, args.genome_egg_env, env_mgr)
            else:
                ok("✔ 检测到已有 EggNOG 结果，跳过")

        def ensure_rgi():
            if not os.path.exists(rgi_dir):
                info("⚠️ 缺少前置依赖，正在自动运行 Step 5: RGI...")
                run_rgi_pipeline(input_dir, output_dir, threads, args.rgi_db_dir, env_mgr=env_mgr)
            else:
                ok("✔ 检测到已有 RGI 结果，跳过")

        def ensure_orthofinder():
            ensure_prodigal()
            if not os.path.exists(os.path.join(ortho_dir, "orthofinder_done.flag")):
                info("⚠️ 缺少前置依赖，正在自动运行 Step 6: OrthoFinder (此步耗时较长)...")
                result = env_mgr.run_tool(
                    "genome_wf", "orthofinder",
                    ["-f", prodigal_dir, "-o", ortho_dir, "-t", str(threads), "-a", str(threads)],
                    log_file=GLOBAL_LOG_FILE, spinner_name="OrthoFinder"
                )
                with open(os.path.join(ortho_dir, "orthofinder_done.flag"), 'w') as f:
                    f.write("Done")
            else:
                ok("✔ 检测到已有 OrthoFinder 结果，跳过")

        # --- 执行指定的单模块 ---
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
            ensure_eggnog()
        elif args.only == 5:
            run_rgi_pipeline(input_dir, output_dir, threads, args.rgi_db_dir, env_mgr=env_mgr)
        elif args.only == 6:
            ensure_orthofinder()
        elif args.only == 7:
            ensure_orthofinder()
            info("正在运行 Step 7: MAFFT...")
            _ortho_results_dirs = glob.glob(os.path.join(ortho_dir, "Results_*"))
            if _ortho_results_dirs:
                latest_result_dir = sorted(_ortho_results_dirs)[-1]
                single_copy_dir = os.path.join(latest_result_dir, "Single_Copy_Orthologue_Sequences")
                mafft_dir = os.path.join(output_dir, "07_mafft")
                os.makedirs(mafft_dir, exist_ok=True)
                if os.path.exists(single_copy_dir):
                    for fa in glob.glob(os.path.join(single_copy_dir, "*.fa")):
                        base = os.path.splitext(os.path.basename(fa))[0]
                        aln = os.path.join(mafft_dir, f"{base}.aln")
                        if not os.path.exists(aln):
                            exe = "mamba" if shutil.which("mamba") else "conda"
                            full_cmd = f"{exe} run -n genome_wf mafft --auto --thread {threads} {shlex.quote(fa)}"
                            with open(aln, 'w') as f_out:
                                subprocess.run(full_cmd, shell=True, stdout=f_out, stderr=subprocess.PIPE, check=True)
                    ok("MAFFT 运行完毕")
            else: fail("未找到 OrthoFinder 结果，无法运行 MAFFT")
        elif args.only == 8:
            fail("暂不支持单独运行 IQ-TREE，因其依赖 MAFFT 且后续需生成重命名映射，建议走全流程。")
            
        # --- 扩展注释模块 ---
        elif args.only == 41:
            ensure_eggnog()
            step_banner("41", "代谢通路热图与 COG 统计 (快捷模式)")
            metabolism_dir = os.path.join(output_dir, "04a_metabolism_cog")
            os.makedirs(metabolism_dir, exist_ok=True)
            rename_map = None
            tree_sorted_genomes = None
            rename_map_file = os.path.join(output_dir, "rename_map.json")
            if os.path.exists(rename_map_file):
                with open(rename_map_file, 'r') as f:
                    rename_map = json.load(f)
                tree_sorted_genomes = sorted(rename_map.values(), key=lambda x: int(x.split('_')[0]))
                info(f"检测到 rename_map.json，已加载 {len(rename_map)} 个映射并排序")
            else:
                info("未找到 rename_map.json，将按默认字母序出图")
            run_metabolism_and_cog_analysis(eggnog_dir, prodigal_dir, metabolism_dir, 
                                            rename_map=rename_map, sorted_genomes=tree_sorted_genomes)
        elif args.only == 42:
            ensure_eggnog()
            step_banner("42", "CAZy 碳水化合物活性酶分析 (快捷模式)")
            cazy_dir = os.path.join(output_dir, "04b_cazy")
            os.makedirs(cazy_dir, exist_ok=True)                
            rename_map = None
            tree_sorted_genomes = None
            rename_map_file = os.path.join(output_dir, "rename_map.json")
            if os.path.exists(rename_map_file):
                with open(rename_map_file, 'r') as f:
                    rename_map = json.load(f)
                tree_sorted_genomes = sorted(rename_map.values(), key=lambda x: int(x.split('_')[0]))
            run_cazy_analysis(eggnog_dir, cazy_dir, 
                              rename_map=rename_map, sorted_genomes=tree_sorted_genomes)
        elif args.only == 43:
            ensure_eggnog()
            step_banner("43", "KEGG 功能注释分析 (快捷模式)")
            kegg_dir = os.path.join(output_dir, "04c_kegg")
            os.makedirs(kegg_dir, exist_ok=True)
            rename_map = None
            tree_sorted_genomes = None
            rename_map_file = os.path.join(output_dir, "rename_map.json")
            if os.path.exists(rename_map_file):
                with open(rename_map_file, 'r') as f:
                    rename_map = json.load(f)
                tree_sorted_genomes = sorted(rename_map.values(), key=lambda x: int(x.split('_')[0]))
            run_kegg_analysis(eggnog_dir, kegg_dir, 
                              rename_map=rename_map, sorted_genomes=tree_sorted_genomes)
        elif args.only == 44:
            step_banner("44", "antiSMASH 次级代谢基因簇注释 (快捷模式)")
            as_dir = os.path.join(output_dir, "04d_antismash")
            os.makedirs(as_dir, exist_ok=True)
            rename_map, tree_sorted_genomes = None, None
            rename_map_file = os.path.join(output_dir, "rename_map.json")
            if os.path.exists(rename_map_file):
                with open(rename_map_file, 'r') as f:
                    rename_map = json.load(f)
                tree_sorted_genomes = sorted(rename_map.values(), key=lambda x: int(x.split('_')[0]))
            run_antismash_pipeline(input_dir, output_dir, threads,
                                   env_name=args.antismash_env, env_mgr=env_mgr,
                                   force=args.force, taxon=args.antismash_taxon,
                                   extra_args=args.antismash_extra,
                                   rename_map=rename_map, sorted_genomes=tree_sorted_genomes)
        elif args.only == 55:
            ensure_rgi()
            step_banner("55", "CARD 可视化 (快捷模式)")
            rename_map = None
            tree_sorted_genomes = None
            rename_map_file = os.path.join(output_dir, "rename_map.json")
            if os.path.exists(rename_map_file):
                with open(rename_map_file, 'r') as f:
                    rename_map = json.load(f)
                tree_sorted_genomes = sorted(rename_map.values(), key=lambda x: int(x.split('_')[0]))
            run_card_visualization(rgi_dir, output_dir, env_mgr=env_mgr, force=args.force, 
                                   rename_map=rename_map, sorted_genomes=tree_sorted_genomes)
        elif args.only == 65:
            ensure_orthofinder()
            step_banner("65", "UpSet 图 (快捷模式)")
            _ortho_results_dirs = glob.glob(os.path.join(ortho_dir, "Results_*"))
            if _ortho_results_dirs:
                latest_result_dir = sorted(_ortho_results_dirs)[-1]
                og_file = os.path.join(latest_result_dir, "Orthogroups", "Orthogroups.tsv")
                if os.path.exists(og_file):
                    binary_df = parse_orthogroups_to_binary(og_file)
                    if binary_df is not None and len(binary_df) > 0: plot_custom_upset_and_stats(binary_df, ortho_dir, min_subset_size=args.upset_min)

        # --- MCMCtree 验证模块 (独立运行) ---
        elif args.only == 91:
            mcmctree_dir = os.path.join(output_dir, "09_mcmctree")
            mcmctree_seq = os.path.join(mcmctree_dir, "supermatrix.phylip")
            mcmctree_tree = os.path.join(mcmctree_dir, "supermatrix.tree")
            if not os.path.exists(mcmctree_seq) or not os.path.exists(mcmctree_tree):
                fail("请先运行主流程生成 MCMCtree 输入文件")
            else:
                calibrations, outgroups, tip_calib_map = parse_calibrations(args.calibration_file)
                run_mcmctree_convergence(mcmctree_dir, mcmctree_seq, mcmctree_tree, 
                                         calibrations, outgroups, tip_calib_map, threads, env_mgr)                                         
        elif args.only == 92:
            mcmctree_dir = os.path.join(output_dir, "09_mcmctree")
            mcmctree_seq = os.path.join(mcmctree_dir, "supermatrix.phylip")
            mcmctree_tree = os.path.join(mcmctree_dir, "supermatrix.tree")
            if not os.path.exists(mcmctree_seq) or not os.path.exists(mcmctree_tree):
                fail("请先运行主流程生成 MCMCtree 输入文件")
            else:
                calibrations, outgroups, tip_calib_map = parse_calibrations(args.calibration_file)
                run_mcmctree_prior_sensitivity(mcmctree_dir, mcmctree_seq, mcmctree_tree, 
                                               calibrations, outgroups, tip_calib_map, threads, env_mgr)                                               
        elif args.only == 93:
            mcmctree_dir = os.path.join(output_dir, "09_mcmctree")
            mcmctree_seq = os.path.join(mcmctree_dir, "supermatrix.phylip")
            mcmctree_tree = os.path.join(mcmctree_dir, "supermatrix.tree")
            if not os.path.exists(mcmctree_seq) or not os.path.exists(mcmctree_tree):
                fail("请先运行主流程生成 MCMCtree 输入文件")
            else:
                calibrations, outgroups, tip_calib_map = parse_calibrations(args.calibration_file)
                run_mcmctree_usedata_comparison(mcmctree_dir, mcmctree_seq, mcmctree_tree, 
                                                calibrations, outgroups, tip_calib_map, threads, env_mgr)           
        else:
            fail(f"不支持的 --only 步骤 {args.only}。支持: 1-7, 12, 41-44, 55, 65")
        banner("🎉 快捷单模块模式运行完毕")
        sys.exit(0)
        
    # ★★★ 初始化环境管理器，预检所有环境（不修改全局 PATH / sys.path） ★★★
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

    # ==================== 01. 基因组质量评估 ====================
    quality_csv = os.path.join(output_dir, "01_genome_quality", "genome_quality_statistics.csv")
    if args.skip_quality or (not args.force and os.path.exists(quality_csv)):
        skip("[Step 01] 基因组质量评估 — 已跳过")
    else:
        run_genome_quality_assessment(input_dir, output_dir, threads=args.checkm2_threads, env_name=args.genome_ov_env, env_mgr=env_mgr, force=args.force)

    # ==================== 01.1 GC 含量汇总报告 ====================
    run_gc_content_report(input_dir, output_dir, force=args.force)
    check_stop_at(1, args.stop_at)

    # ==================== 02. Prodigal 蛋白预测 ====================
    prodigal_dir = os.path.join(output_dir, "02_prodigal")
    prodigal_done = os.path.exists(prodigal_dir) and len(glob.glob(os.path.join(prodigal_dir, "*.faa"))) > 0
    if not args.force and prodigal_done:
        skip("[Step 02] Prodigal 蛋白预测 — 已跳过")
    else:
        run_prodigal(input_dir, output_dir, threads, env_mgr)
        
    check_stop_at(2, args.stop_at)

    # ==================== 03. FastANI & CompareM ====================
    ani_dir = os.path.join(output_dir, "03_fastani_comparem")
    fastani_check = os.path.join(ani_dir, "fastani.out")
    aai_check = os.path.join(ani_dir, "comparem_out", "aai", "aai_summary.tsv")
    if args.skip_ani:
        skip("[Step 03] FastANI (ANI) & CompareM (AAI) 分析 — 根据参数跳过")
    elif not args.force and os.path.exists(fastani_check) and os.path.exists(aai_check):
        skip("[Step 03] FastANI (ANI) & CompareM (AAI) 分析 — 已完成，跳过")
    else:
        clean_input_dir, name_map = prepare_clean_input_for_ani(input_dir, output_dir)
        if not clean_input_dir:
            fail("未能为 FastANI 准备无空格的输入文件！"); sys.exit(1)
        run_fastani_comparem_pipeline(clean_input_dir, output_dir, threads, env_name="genome_wf", env_mgr=env_mgr)
        if 'clean_input_dir' in locals() and os.path.exists(clean_input_dir):
            shutil.rmtree(clean_input_dir)
    # Step 03.1 ANI/AAI 合并 Excel（新建运行或断点续传时若缺失均会补生成）
    if not args.skip_ani:
        merge_ani_aai_upper_matrices(ani_dir)
    check_stop_at(3, args.stop_at)

    # ==================== 04. EggNOG 功能注释 ====================
    eggnog_dir = os.path.join(output_dir, "04_eggnog")
    eggnog_check = os.path.join(eggnog_dir, "eggnog_done.flag")
    if args.skip_eggnog or (not args.force and os.path.exists(eggnog_check)):
        skip("[Step 04] EggNOG 注释 — 已跳过")
    else:
        run_eggnog_annotation(
            prodigal_dir=prodigal_dir, output_dir=eggnog_dir, threads=threads,
            eggnog_db_dir=args.eggnog_db_dir, env_name=args.genome_egg_env, env_mgr=env_mgr
        )
        if os.path.exists(eggnog_dir) and len(glob.glob(os.path.join(eggnog_dir, "*.emapper.annotations"))) > 0:
            with open(eggnog_check, 'w') as f:
                f.write("Done")
    check_stop_at(4, args.stop_at)

    # ==================== 05. RGI 耐药基因注释 ====================
    if args.skip_rgi:
        skip("[Step 05] RGI-CARD 耐药基因注释 — 已跳过")
    else:
        run_rgi_pipeline(
            input_dir=input_dir, output_dir=output_dir, threads=threads,
            db_dir=args.rgi_db_dir, force=args.force, env_mgr=env_mgr
        )
    rgi_viz_dir = os.path.join(output_dir, "05_rgi")

    skip("[Step 05.5] CARD 可视化 — 延后至 Step 08.5 执行")
    check_stop_at(5, args.stop_at)

    # ==================== 06. OrthoFinder ====================
    ortho_dir = os.path.join(output_dir, "06_orthofinder")
    ortho_check = os.path.join(ortho_dir, "orthofinder_done.flag")
    _ortho_results_dirs = glob.glob(os.path.join(ortho_dir, "Results_*"))
    latest_result_dir = sorted(_ortho_results_dirs)[-1] if _ortho_results_dirs else None
    single_copy_dir = os.path.join(latest_result_dir, "Single_Copy_Orthologue_Sequences") if latest_result_dir else None

    if not args.force and os.path.exists(ortho_check):
        skip("[Step 06] OrthoFinder — 已跳过")
        if not latest_result_dir or not os.path.isdir(single_copy_dir):
            fail("OrthoFinder 标记文件存在但找不到有效结果目录，请使用 --force 重跑！")
            sys.exit(1)
    else:
        if args.force and os.path.exists(ortho_dir):
            shutil.rmtree(ortho_dir)
        result = env_mgr.run_tool("genome_wf", "orthofinder",
            ["-f", prodigal_dir, "-o", ortho_dir, "-t", str(threads), "-a", str(threads)],
            log_file=GLOBAL_LOG_FILE, spinner_name="OrthoFinder")
        if result.returncode != 0:
            fail("OrthoFinder 运行失败"); sys.exit(1)
        os.makedirs(ortho_dir, exist_ok=True)
        with open(ortho_check, 'w') as f:
            f.write("Done")
        _ortho_results_dirs = glob.glob(os.path.join(ortho_dir, "Results_*"))
        if not _ortho_results_dirs:
            fail("未找到 OrthoFinder 的 Results_xxx 目录"); sys.exit(1)
        latest_result_dir = sorted(_ortho_results_dirs)[-1]
        single_copy_dir = os.path.join(latest_result_dir, "Single_Copy_Orthologue_Sequences")
        if not os.path.exists(single_copy_dir):
            fail(f"OrthoFinder 未生成单拷贝基因目录: {single_copy_dir}"); sys.exit(1)

    # ==================== 06.5 OrthoFinder UpSet 图与统计 ====================
    og_file = os.path.join(latest_result_dir, "Orthogroups", "Orthogroups.tsv")
    if not args.force and os.path.exists(os.path.join(ortho_dir, "UpSet_Plot.pdf")):
        skip("[Step 06.5] OrthoFinder UpSet 图 — 已跳过")
    elif os.path.exists(og_file):
        info("正在解析 Orthogroups 结果并生成可视化...")
        binary_df = parse_orthogroups_to_binary(og_file)
        if binary_df is not None and len(binary_df) > 0:
            plot_custom_upset_and_stats(binary_df, ortho_dir, min_subset_size=args.upset_min)
        else:
            fail("未能解析出有效的基因家族矩阵")
    else:
        fail(f"未找到 {og_file}，跳过 UpSet 图生成")
    check_stop_at(6, args.stop_at)

    # ==================== 07. MAFFT 比对 ====================
    mafft_dir = os.path.join(output_dir, "07_mafft")
    os.makedirs(mafft_dir, exist_ok=True)
    scg_files = glob.glob(os.path.join(single_copy_dir, "*.fa"))
    aln_files = []
    n_scg = len(scg_files)
    all_aln_exist = n_scg > 0 and all(
        os.path.exists(os.path.join(mafft_dir, os.path.splitext(os.path.basename(fa))[0] + ".aln"))
        for fa in scg_files
    )
    if all_aln_exist and not args.force:
        skip(f"[Step 07] MAFFT 多序列比对 — 已完成，跳过 ({n_scg} 个基因)")
        # ★ 修复：即使跳过，也要填充 aln_files 供 Step 8 使用
        for fa in scg_files:
            base = os.path.splitext(os.path.basename(fa))[0]
            aln = os.path.join(mafft_dir, f"{base}.aln")
            aln_files.append(aln)
    elif n_scg == 0:
        skip("[Step 07] MAFFT 多序列比对 — 无单拷贝基因，跳过")
    else:
        step_banner(7, f"MAFFT 多序列比对 (共 {n_scg} 个单拷贝基因)")
        for idx, fa in enumerate(scg_files, 1):
            base = os.path.splitext(os.path.basename(fa))[0]
            aln = os.path.join(mafft_dir, f"{base}.aln")
            aln_files.append(aln)
            percent = idx / n_scg
            bar = '█' * int(40 * percent) + '─' * (40 - int(40 * percent))
            status_msg = f"\r → [{bar}] {idx}/{n_scg} ({base})"
            if os.path.exists(aln):
                print(status_msg + " [跳过]", end='', flush=True)
                continue
            exe = "mamba" if shutil.which("mamba") else "conda"
            full_cmd = f"{exe} run -n genome_wf mafft --auto --thread {threads} {shlex.quote(fa)}"
            print(status_msg + " [比对中]", end='', flush=True)
            try:
                with open(aln, 'w') as f_out:
                    subprocess.run(full_cmd, shell=True, stdout=f_out, stderr=subprocess.PIPE, check=True)
                print(status_msg + " [完成]", end='', flush=True)
            except subprocess.CalledProcessError:
                print(status_msg + " [失败]", end='', flush=True)
                print()
                fail(f"MAFFT 失败: {base}")
                sys.exit(1)
        print()
        ok(f"MAFFT 多序列比对全部完成 ({n_scg} 个基因)")
    check_stop_at(7, args.stop_at)

    # ==================== 08. IQ-TREE ====================
    iqtree_dir = os.path.join(output_dir, "08_iqtree")
    # IQ-TREE 使用 -p 分区文件时，输出前缀跟随分区文件名
    partition_file = os.path.join(iqtree_dir, "partitions.nex")
    tree_file = os.path.join(iqtree_dir, "partitions.nex.treefile")
    if not args.force and os.path.exists(tree_file):
        skip("[Step 08] IQ-TREE 系统发育树构建 — 已完成，跳过")
    else:
        step_banner(8, "IQ-TREE 系统发育树构建")
        os.makedirs(iqtree_dir, exist_ok=True)
        supermatrix_fa = os.path.join(iqtree_dir, "supermatrix.fasta")
        if not args.force and os.path.exists(supermatrix_fa):
            skip("Supermatrix 拼接文件已存在")
        else:
            info(f"正在拼接 {len(aln_files)} 个单拷贝基因比对结果...")
            concatenate_alignments(aln_files, supermatrix_fa) # 这里只生成fasta              
        outgroup_name = ""
        cli_outgroups = cli_outgroup_names if cli_outgroup_names else []
        if cli_outgroups:
            # --outgroup 显式指定优先: 匹配输入文件名
            fna_files = glob.glob(os.path.join(input_dir, "*.fna"))
            fna_bases = [os.path.splitext(os.path.basename(f))[0] for f in fna_files]
            for og in cli_outgroups:
                match = [b for b in fna_bases if og in b]
                if match:
                    outgroup_name = match[0]
                    break
            if not outgroup_name:
                info(f"警告: --outgroup {cli_outgroups} 未匹配到输入基因组文件名，IQ-TREE 将不指定外群")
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

        # ★ 生成 NEXUS 格式分区文件 (这里调用你修复后的函数)
        concatenate_alignments(aln_files, supermatrix_fa, out_partition=partition_file)

        # 使用分区建树，check_file 直接指向 partitions.nex.treefile
        exe = "mamba" if shutil.which("mamba") else "conda"
        iqtree_args = f"-s {supermatrix_fa} -p {partition_file} -m MFP+MERGE -T {threads} -B 1000"
        if outgroup_name:
            iqtree_args += f" -o {outgroup_name}"
        iqtree_args += " -quiet"
        full_cmd = f"{exe} run -n genome_wf iqtree {iqtree_args}"
        run_cmd(full_cmd, "IQ-TREE", check_file=tree_file)

    # ==================== 08.5 生成树序重命名映射 & 执行延后的可视化 ====================
    step_banner(8.5, "生成进化树顺序重命名映射 & 补绘功能注释图 (04.1/04.2/04.3/05.5)")
    rename_map_file = os.path.join(output_dir, "rename_map.json")
    if not args.force and os.path.exists(rename_map_file):
        with open(rename_map_file, 'r') as f:
            rename_map = json.load(f)
        info("已有映射文件，跳过生成")
    else:
        rename_map = build_rename_map(tree_file, outgroup_names=cli_outgroup_names)
        info(f"已生成名称映射 (共 {len(rename_map)} 个基因组):")
        for old, new in sorted(rename_map.items(), key=lambda x: x[1]):
            info(f" {old} -> {new}")
    tree_sorted_genomes = [rename_map.get(t, t) for t in get_tree_tip_order(tree_file, outgroup_names=cli_outgroup_names)]

    # ==================== 解析元数据：提取代表基因组列表 ====================
    rep_genomes_renamed = None
    if args.metadata and os.path.exists(args.metadata):
        info(f"正在解析元数据文件: {args.metadata}")
        try:
            meta_df = pd.read_csv(args.metadata, comment='#', encoding='utf-8-sig')
            if 'Genome' not in meta_df.columns or 'Is_Rep' not in meta_df.columns:
                fail("元数据CSV必须包含 'Genome' 和 'Is_Rep' 列！")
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
                
                info(f"代表基因组: {len(rep_genomes_original)} 个 (元数据Is_Rep=1)")
                info(f"非代表基因组: {len(non_rep_genomes_original)} 个 (元数据Is_Rep=0, 仅用于展示)")
                info(f"未在元数据中的基因组: {len(all_original - rep_genomes_original - non_rep_genomes_original)} 个 (默认为代表)")
                info(f"总计用于CAFE5/BAMM的代表基因组: {len(rep_genomes_renamed)} 个")
        except Exception as e:
            fail(f"解析元数据文件失败: {e}")
            rep_genomes_renamed = None

    # --- 执行 Step 04.1 代谢与 COG ---
    metabolism_dir = os.path.join(output_dir, "04a_metabolism_cog")
    metabolism_check = os.path.join(metabolism_dir, "metabolism_done.flag")
    if args.skip_eggnog or (not args.force and os.path.exists(metabolism_check)):
        skip("[Step 04.1] 代谢通路热图与COG统计 — 已跳过")
    else:
        if os.path.exists(metabolism_dir) and args.force:
            shutil.rmtree(metabolism_dir)
        os.makedirs(metabolism_dir, exist_ok=True)
        run_metabolism_and_cog_analysis(eggnog_dir, prodigal_dir, metabolism_dir, project_output_dir=output_dir, rename_map=rename_map, sorted_genomes=tree_sorted_genomes)
        with open(metabolism_check, 'w') as f:
            f.write("Done")

    # --- 执行 Step 04.2 CAZy ---
    cazy_dir = os.path.join(output_dir, "04b_cazy")
    cazy_check = os.path.join(cazy_dir, "cazy_done.flag")
    if args.skip_eggnog or (not args.force and os.path.exists(cazy_check)):
        skip("[Step 04.2] CAZy 分析 — 已跳过")
    else:
        if os.path.exists(cazy_dir) and args.force:
            shutil.rmtree(cazy_dir)
        os.makedirs(cazy_dir, exist_ok=True)
        run_cazy_analysis(eggnog_dir, cazy_dir, project_output_dir=output_dir, rename_map=rename_map, sorted_genomes=tree_sorted_genomes)
        with open(cazy_check, 'w') as f:
            f.write("Done")

    # --- 执行 Step 04.3 KEGG ---
    kegg_dir = os.path.join(output_dir, "04c_kegg")
    kegg_check = os.path.join(kegg_dir, "kegg_done.flag")
    if args.skip_eggnog or (not args.force and os.path.exists(kegg_check)):
        skip("[Step 04.3] KEGG 分析 — 已跳过")
    else:
        if os.path.exists(kegg_dir) and args.force:
            shutil.rmtree(kegg_dir)
        os.makedirs(kegg_dir, exist_ok=True)
        run_kegg_analysis(eggnog_dir, kegg_dir, project_output_dir=output_dir, rename_map=rename_map, sorted_genomes=tree_sorted_genomes)
        with open(kegg_check, 'w') as f:
            f.write("Done")

    # --- 执行 Step 05.5 CARD 可视化 ---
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
        skip("[Step 09] MCMCtree — 已完成，跳过")
    else:
        step_banner(9, "MCMCtree 分子钟定年")
        info("准备输入文件 (Phylip格式 + 化石校准点注入)...")
        if not calibrations and not outgroups:
            info("未提供校准文件，MCMCtree 将不注入化石校准 (运行在无校准模式)")
        
        # ★ 生成 Phylip 文件时传入 tip_calib_map，确保带校准的物种名与树绝对一致
        fasta_to_phylip(supermatrix_fa, mcmctree_seq, tip_calib_map=tip_calib_map)
        
        # ★ 树文件统一注入所有校准（包含 tip 的 @0.0）
        format_mcmctree_tree( in_tree=tree_file, out_tree=mcmctree_tree, calibrations=calibrations, outgroups=outgroups )

        in_bv = os.path.join(mcmctree_dir, "in.BV")
        out_bv = os.path.join(mcmctree_dir, "out.BV")
        if os.path.exists(in_bv):
            skip("in.BV 已存在，跳过 usedata=3 (Hessian 计算，最耗时步骤)")
        else:
            info("第一步: 计算海森矩阵 (usedata=3)...")
            generate_mcmctree_ctl(ctl_file, mcmctree_seq, mcmctree_tree, usedata=3)
            exe = "mamba" if shutil.which("mamba") else "conda"
            cmd_mcmctree_step1 = f"cd {mcmctree_dir} && {exe} run -n genome_wf mcmctree {os.path.basename(ctl_file)}"
            run_cmd(cmd_mcmctree_step1, "MCMCtree_Step1")
            if os.path.exists(out_bv):
                shutil.move(out_bv, in_bv)
            else:
                fail("未能生成 out.BV，第一步计算失败！"); sys.exit(1)
        info("第二步: MCMC 采样推断分歧时间 (usedata=2)...")
        generate_mcmctree_ctl(ctl_file, mcmctree_seq, mcmctree_tree, usedata=2)
        exe = "mamba" if shutil.which("mamba") else "conda"
        cmd_mcmctree_step2 = f"cd {mcmctree_dir} && {exe} run -n genome_wf mcmctree {os.path.basename(ctl_file)}"
        run_cmd(cmd_mcmctree_step2, "MCMCtree_Step2")

        # ========================== MCMCtree 敏感性分析（自动） ==========================
        SENSITIVITY_RHOS = [0.01, 0.05, 0.1, 0.3]
        sens_root = os.path.join(mcmctree_dir, "sensitivity")
        os.makedirs(sens_root, exist_ok=True)
        sens_dirs = {}
        for rho in SENSITIVITY_RHOS:
            rho_dir = os.path.join(sens_root, f"rho_{rho}")
            os.makedirs(rho_dir, exist_ok=True)
            mcmc_path = os.path.join(rho_dir, "mcmc.txt")
            if os.path.exists(mcmc_path):
                skip(f"敏感性分析 rho={rho} 已有结果，跳过")
                sens_dirs[rho] = rho_dir
                continue
            rho_in_bv = os.path.join(rho_dir, "in.BV")
            rho_out_bv = os.path.join(rho_dir, "out.BV")
            ctl_rho = os.path.join(rho_dir, "mcmctree.ctl")
            if not os.path.exists(rho_in_bv):
                shutil.copy(mcmctree_seq, os.path.join(rho_dir, "supermatrix.phylip"))
                shutil.copy(mcmctree_tree, os.path.join(rho_dir, "supermatrix.tree"))               
                generate_mcmctree_ctl(ctl_rho, "supermatrix.phylip", "supermatrix.tree", usedata=3, rho=rho)
                info(f"敏感性分析 Step1: ρ={rho}")
                exe = "mamba" if shutil.which("mamba") else "conda"
                cmd_step1 = f"cd {rho_dir} && {exe} run -n genome_wf mcmctree mcmctree.ctl"
                run_cmd(cmd_step1, f"MCMCtree_Sens_Step1_rho{rho}")
                if os.path.exists(rho_out_bv):
                    shutil.move(rho_out_bv, rho_in_bv)
                else:
                    fail(f"敏感性分析 ρ={rho} 第一步未生成 out.BV")
                    continue
            else:
                skip(f"敏感性分析 ρ={rho} in.BV 已存在，跳过 usedata=3")
            generate_mcmctree_ctl(ctl_rho, "supermatrix.phylip", "supermatrix.tree", usedata=2, rho=rho)
            info(f"敏感性分析 Step2: ρ={rho}")
            exe = "mamba" if shutil.which("mamba") else "conda"
            cmd_step2 = f"cd {rho_dir} && {exe} run -n genome_wf mcmctree mcmctree.ctl"
            run_cmd(cmd_step2, f"MCMCtree_Sens_Step2_rho{rho}")
            if os.path.exists(mcmc_path):
                sens_dirs[rho] = rho_dir
                ok(f"敏感性分析 ρ={rho} 完成")
            else:
                fail(f"敏感性分析 ρ={rho} 未生成 mcmc.txt")

        if sens_dirs:
            info("生成敏感性分析汇总表格 ...")
            df_long, df_wide = summarize_sensitivity_results(sens_dirs, burnin_frac=0.25)
            if df_long is not None:
                df_long.to_csv(os.path.join(sens_root, "sensitivity_long.csv"), index=False)
                ok("长表已保存: sensitivity_long.csv")
            if df_wide is not None:
                df_wide.to_csv(os.path.join(sens_root, "sensitivity_wide.csv"), index=False)
                ok("宽表已保存: sensitivity_wide.csv")
            done(f"敏感性分析全部完成 (ρ = {SENSITIVITY_RHOS})")
        else:
            skip("未成功生成任何敏感性分析结果")

    # ==================== 09.2 分子进化速率树 ====================
    rate_tree_pdf = os.path.join(mcmctree_dir, "molecular_rate_tree.pdf")
    if not args.force and os.path.exists(rate_tree_pdf):
        skip("[Step 09.2] 分子速率树 — 已存在，跳过")
    else:
        step_banner(9.2, "绘制分子进化速率树")
        generate_molecular_rate_plot(
            tree_time_file=os.path.join(mcmctree_dir, "FigTree.tre"),
            tree_ml_file=tree_file,
            output_pdf=rate_tree_pdf,
            env_mgr=env_mgr
        )

    # ==================== 09.3/09.4/09.5 MCMCtree 高级验证 ====================
    if os.path.exists(os.path.join(mcmctree_dir, "in.BV")):
        run_mcmctree_convergence(mcmctree_dir, mcmctree_seq, mcmctree_tree, 
                                 calibrations, outgroups, tip_calib_map, threads, env_mgr)
        
        run_mcmctree_prior_sensitivity(mcmctree_dir, mcmctree_seq, mcmctree_tree, 
                                       calibrations, outgroups, tip_calib_map, threads, env_mgr)
            
        run_mcmctree_usedata_comparison(mcmctree_dir, mcmctree_seq, mcmctree_tree, 
                                        calibrations, outgroups, tip_calib_map, threads, env_mgr)
    else:
        skip("[Step 09.3/09.4/09.5] 缺少 in.BV，跳过高级验证")
        
    check_stop_at(9, args.stop_at)

    # ==================== 10. CAFE5 基因家族扩张收缩 ====================
    mcmc_figtree = os.path.join(mcmctree_dir, "FigTree.tre")
    if not os.path.exists(mcmc_figtree):
        skip("未找到 FigTree.tre，跳过 CAFE5/BAMM")
        print("\n 🎉 核心分析流程已完成！")
        return

    cafe_dir = os.path.join(output_dir, "10_cafe5")
    cafe_out_dir = os.path.join(cafe_dir, "results")
    cafe5_done_flag = os.path.join(cafe_out_dir, "Base_asr.tre")
    cafe_viz_done_flag = os.path.join(cafe_dir, "right_statistics_plots.pdf")

    if not args.force and os.path.exists(cafe5_done_flag) and os.path.exists(cafe_viz_done_flag):
        skip("[Step 10] CAFE5 基因家族扩张收缩分析 — 已完成，跳过")
    else:
        step_banner(10, "CAFE5 基因家族扩张收缩分析")
        os.makedirs(cafe_dir, exist_ok=True)
        info("CAFE5 提取输入数据并规范化格式...")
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

        # ★ 如果提供了元数据，对树进行剪枝（仅保留代表基因组）
        cafe_tree_file = clean_tree_file
        if rep_genomes_renamed:
            pruned_tree_file = os.path.join(cafe_dir, "mcmctree_clean_rep.newick")
            if not os.path.exists(pruned_tree_file) or args.force:
                prune_newick_tree(clean_tree_file, pruned_tree_file, rep_genomes_renamed)
            else:
                skip("CAFE5 树剪枝 — 已有结果，跳过")
            cafe_tree_file = pruned_tree_file
            info(f"CAFE5 将使用剪枝后的树: {os.path.basename(cafe_tree_file)}")

        raw_counts_file = os.path.join(latest_result_dir, "Orthogroups", "Orthogroups.GeneCount.tsv")
        cafe_counts_file = os.path.join(cafe_dir, "cafe5_gene_families.tsv")

        if args.force and os.path.exists(cafe_out_dir):
            shutil.rmtree(cafe_out_dir)

        if not args.force and os.path.exists(cafe5_done_flag):
            info("CAFE5 核心计算已完成，正在补绘缺失的可视化图表...")
        else:
            try:
                df_counts = pd.read_csv(raw_counts_file, sep='\t')
            except Exception as e:
                fail(f"读取 Orthogroups.GeneCount.tsv 失败: {e}")
                df_counts = None

            if df_counts is not None:
                if 'Total' in df_counts.columns:
                    df_counts = df_counts.drop(columns=['Total'])
                if rename_map:
                    df_counts.rename(columns=rename_map, inplace=True)
                
                # ★ 如果提供了元数据，过滤矩阵列（仅保留代表基因组）
                if rep_genomes_renamed:
                    keep_cols = ['Orthogroup'] + [c for c in df_counts.columns if c in rep_genomes_renamed]
                    n_before = len(df_counts.columns) - 1
                    df_counts = df_counts[keep_cols]
                    n_after = len(df_counts.columns) - 1
                    info(f"CAFE5 矩阵已过滤: {n_before} 列 → {n_after} 列 (仅保留代表基因组)")

                species_cols = [c for c in df_counts.columns if c != 'Orthogroup']
                min_species_threshold = max(2, int(round(len(species_cols) * args.cafe_min_fraction)))
                family_occurrence = df_counts[species_cols].gt(0).sum(axis=1)
                original_count = len(df_counts)
                df_counts = df_counts[family_occurrence >= min_species_threshold]
                filtered_count = original_count - len(df_counts)
                info(f"CAFE5 过滤低频家族：阈值设定为 >= {min_species_threshold} 个物种。过滤掉 {filtered_count} 个稀有家族，保留 {len(df_counts)} 个核心家族。")
                df_counts.rename(columns={'Orthogroup': 'Family ID'}, inplace=True)
                df_counts.insert(0, 'Desc', '(null)')
                df_counts.to_csv(cafe_counts_file, sep='\t', index=False)

                exe = "mamba" if shutil.which("mamba") else "conda"
                cafe_args = f"-i {cafe_counts_file} -t {cafe_tree_file} -o {cafe_out_dir} --cores {threads}"
                full_cmd = f"{exe} run -n genome_wf cafe5 {cafe_args}"
                if not run_tool_with_spinner(full_cmd, "CAFE5 计算引擎", GLOBAL_LOG_FILE, shell=True):
                        pass

        if os.path.exists(os.path.join(cafe_out_dir, "Base_asr.tre")):
            reverse_rename_map = {v: k for k, v in rename_map.items()} if rename_map else None
            # ★ 注意这里使用了可能被替换的 cafe_tree_file
            advanced_cafe_visualization(cafe_out_dir, cafe_tree_file, cafe_dir, input_dir, env_mgr=env_mgr, reverse_rename_map=reverse_rename_map)
    check_stop_at(10, args.stop_at)

    # ==================== 11. BAMM 进化速率分析 ====================
    bamm_done_check = os.path.join(output_dir, "11_bamm", "bamm_plots_1_rate_tree.pdf")
    if not args.force and os.path.exists(bamm_done_check):
        skip("[Step 11] BAMM — 已完成，跳过")
    elif os.path.exists(prodigal_dir):
        step_banner(11, "BAMM 宏进化速率分析")
        bamm_dir, target_tree, trait_file = prepare_bamm_inputs(mcmc_figtree, output_dir, prodigal_dir, env_mgr=env_mgr)

        # ★ 如果提供了元数据，对 BAMM 输入的树和性状文件进行剪枝
        if rep_genomes_renamed and target_tree and trait_file:
            reverse_map = {v: k for k, v in rename_map.items()} if rename_map else {}
            rep_genomes_original = {reverse_map.get(g, g) for g in rep_genomes_renamed}

            pruned_bamm_tree = os.path.join(bamm_dir, "bamm_tree_rep.nwk")
            if not os.path.exists(pruned_bamm_tree) or args.force:
                n_kept = prune_newick_tree(target_tree, pruned_bamm_tree, rep_genomes_original)
                if n_kept < 3:
                    fail("BAMM 剪枝后基因组少于3个，跳过 BAMM 分析")
                    skip("[Step 11] BAMM — 剪枝后样本不足")
                else:
                    target_tree = pruned_bamm_tree
                    info(f"BAMM 将使用剪枝后的树: {os.path.basename(target_tree)}")
            else:
                target_tree = pruned_bamm_tree
                skip("BAMM 树剪枝 — 已有结果")

            pruned_trait_file = os.path.join(bamm_dir, "bamm_traits_rep.txt")
            if not os.path.exists(pruned_trait_file) or args.force:
                trait_df = pd.read_csv(trait_file, sep='\t', header=None, names=['species', 'count'])
                trait_df = trait_df[trait_df['species'].isin(rep_genomes_original)]
                trait_df.to_csv(pruned_trait_file, sep='\t', header=False, index=False)
                ok(f"BAMM 性状文件已过滤: {len(trait_df)} 个代表基因组")
                trait_file = pruned_trait_file
            else:
                trait_file = pruned_trait_file
                skip("BAMM 性状文件过滤 — 已有结果")

            ctl_file = os.path.join(bamm_dir, "bamm.ctl")
            if os.path.exists(ctl_file):
                with open(ctl_file, 'r') as f:
                    ctl_content = f.read()
                ctl_content = ctl_content.replace("bamm_tree.nwk", "bamm_tree_rep.nwk")
                ctl_content = ctl_content.replace("bamm_traits.txt", "bamm_traits_rep.txt")
                with open(ctl_file, 'w') as f:
                    f.write(ctl_content)

        # ★ 核心改动：MCMC 检查移到这里，可视化代码始终能跑
        chain_file = os.path.join(bamm_dir, "mcmc_out.txt")
        event_file = os.path.join(bamm_dir, "event_data.txt")

        if not args.force and os.path.exists(chain_file) and os.path.exists(event_file):
            info("BAMM MCMC 已完成，仅补跑可视化...")
        else:
            chain_file, event_file = run_bamm(bamm_dir, threads, env_mgr=env_mgr)

        # ★ 可视化：无论 MCMC 是刚跑完还是之前就有，都执行
        if chain_file and event_file:
            r_script = generate_bamm_r_script(bamm_dir, target_tree, event_file, trait_file, chain_file, os.path.join(bamm_dir, "bamm_plots"))
            info("正在调用 Rscript 生成可视化 PDF...")
            result = env_mgr.run_with_conda_run("genome_wf", f"Rscript {os.path.basename(r_script)}", cwd=bamm_dir, capture_output=True, text=True)
            if result.stdout:
                for line in result.stdout.strip().split('\n'):
                    line = line.strip()
                    if line and any(m in line for m in ['✔', '✖', '→', '⊘', '⚠']):
                        print(line)
            done("BAMM 模块全部完成")
        else:
            fail("[Step 11] BAMM 计算失败，跳过后续绘图")
    else:
        skip("[Step 11] BAMM — 未找到 Prodigal 目录，已跳过")

    info(f"所有软件原始运行日志已保存至: {GLOBAL_LOG_FILE}")

    # ---------- 可选：尾程串联下游分析总成 ----------
    if args.run_analysis and not args.stop_at:
        awf = os.path.join(os.path.dirname(os.path.abspath(__file__)), "analysis_wf.py")
        if os.path.exists(awf):
            print()
            banner("🧩 下游分析总成 (analysis_wf --all，自动发现 metadata 与 MAG)")
            subprocess.run([sys.executable, awf, "-r", output_dir, "--all"])
        else:
            fail("未找到 analysis_wf.py，无法串联下游分析 (两者应放在同一目录)")

    ERRORS.report()
    print()
    print("=" * _W)
    if ERRORS.has_errors():
        print(f" ⚠ 流程结束，共 {len(ERRORS.errors)} 个问题需关注")
    else:
        print(" 🎉 全部组学分析与进化推断流程均已完成！")
    print("=" * _W)


if __name__ == "__main__":
    main()