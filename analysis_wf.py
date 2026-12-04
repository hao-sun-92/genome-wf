#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# ============================================================================
#
#  analysis_wf.py — genome_wf.py 流水线结果下游分析总成脚本
#  =====================================================
#
#  【定位】
#    genome_wf.py 负责从基因组 FASTA 到注释/建树/定年/基因家族动态的核心流水线；
#    本脚本负责其**下游分析与出图的总成调度**：扫描流水线结果目录，检查每个
#    分析模块的前置输入是否齐备，按需运行（内置模块直接执行，外部模块桥接调
#    用现有 python/R 脚本），后续逐步把外部脚本参数化后内嵌迁移进来。
#
#  【用法】
#    检查哪些分析可以跑（不执行任何分析）：
#      python analysis_wf.py -r <genome_wf结果目录> --list
#
#    运行全部当前可用的分析模块：
#      python analysis_wf.py -r <results目录> --all
#
#    运行指定模块（可多选）：
#      python analysis_wf.py -r <results目录> -m inventory -m functional
#
#    附带元数据（功能富集类模块需要 main_metadata.csv 时）：
#      python analysis_wf.py -r <results目录> --all --meta /path/main_metadata.csv
#
#  【模块清单】(status: ready=已接入可运行 / pending=待参数化迁移)
#    inventory              结果目录清点与各模块可用性报告        ready (内置)
#    versions               软件版本清单 software_versions.json   ready (内置)
#    paper_tables           论文补充表 TableS1-S5                 ready (内置 python 版)
#    mcmctree_node_ages     节点年龄权威附表 (R, 最短HPD口径)      ready (桥接)
#    cafe_branch_table      CAFE5 枝级扩张/收缩表(权威口径)        ready (内置 python 版)
#    arg_matrix             ARG 计数矩阵汇总                      ready (内置 python 版)
#    arg_mechanism          ARG 机制/药物类别解析                  ready (内置 python 版)
#    functional             功能富集主分析 (functional_analysis)  ready (桥接)
#    enrichment_legacy      KO/CAZy/COG/ARG Fisher 富集(旧版)     ready (桥接)
#    summarize_functional   功能富集结果复核与整合报告             ready (桥接)
#    ...R 出图与 BAMM/树图/元数据构建等模块                        pending
#
#  【依赖】
#    python: pandas (inventory 需要)；被桥接脚本自身的依赖见各脚本头部。
#    R:      Rscript 及各待迁移脚本所需的包（迁移完成前不涉及）。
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
# 通用输出工具（与 genome_wf.py 风格一致）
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
# 模块注册表
# ---------------------------------------------------------------------
# 每个 module:
#   id         模块标识 (--module 用)
#   name       中文名称
#   status     "ready" 已接入 / "pending" 待参数化迁移
#   required   前置输入检查: results 目录下的相对路径列表（存在其一即可用
#              时用 any=True；默认需全部存在）
#   runner     ready 模块的执行函数 (ctx, module) -> bool
#   note       补充说明（pending 模块写明迁移要点）
# ======================================================================
MODULES = [
    # ---------- 内置模块 ----------
    {
        "id": "inventory",
        "name": "结果目录清点与可用性报告",
        "status": "ready",
        "required": [],
        "runner": "run_inventory",
        "note": "内置模块，无前置依赖，输出 90_analysis/inventory.json + inventory.csv",
    },
    {
        "id": "versions",
        "name": "软件版本清单 (software_versions.json, 发表流程复现记录)",
        "status": "ready",
        "required": [],
        "runner": "run_versions",
        "note": "内置模块，无前置依赖；收集 python 包 / R 包 / conda 环境内工具版本",
    },
    # ---------- 桥接模块（调用现有 python 脚本） ----------
    {
        "id": "functional",
        "name": "功能富集主分析 v3.6 (KO/CAZy/COG/ARG/BGC, 种级主检验+属内Fisher)",
        "status": "ready",
        "required": ["04_eggnog", "05_rgi"],
        "runner": "run_functional_analysis",
        "extra_required_files": ["__meta__"],
        "note": "需要 --meta main_metadata.csv（含 Genome/Is_Rep/genus 等列）",
    },
    {
        "id": "enrichment_legacy",
        "name": "KO/CAZy/COG/ARG Fisher 富集（早期统一框架版）",
        "status": "ready",
        "required": ["04_eggnog", "05_rgi"],
        "runner": "run_eggnog_rgi_analysis",
        "extra_required_files": ["__meta__"],
        "note": "与 functional 模块部分重叠，按需选用",
    },
    {
        "id": "summarize_functional",
        "name": "功能富集结果复核与整合报告",
        "status": "ready",
        "required": ["main_metadata.csv"],
        "runner": "run_summarize_functional",
        "note": "依赖 functional 模块输出（results/90_analysis/functional/）",
    },
    # ---------- 待迁移模块（记录前置输入，便于逐步参数化并入） ----------
    {
        "id": "fig_chronograms",
        "name": "R: 定年树拼板 (fig_chronograms_cli.R; 单 results 目录=单面板, 多属拼板直接调用 R 脚本传多个 属名=路径)",
        "status": "ready",
        "required": ["09_mcmctree/FigTree.tre"],
        "runner": "run_fig_chronograms",
        "note": "依赖 ggtree/patchwork/ape/scales; 需要 --meta metadata.tsv; 已在真实数据验证",
    },
    {
        "id": "fig_expansion_contraction",
        "name": "R: 基因家族扩张/收缩散点图 (fig_expansion_contraction_cli.R; 多属合并图直接调用 R 脚本传多个 属名=路径)",
        "status": "ready",
        "required": ["10_cafe5/results/Base_change.tab"],
        "runner": "run_fig_expansion_contraction",
        "note": "依赖 ggplot2/ggrepel; --mags 提供 MAG 正则; 已在真实数据验证(gain/loss 与权威 rds 全等)",
    },
    {
        "id": "fig_cafe_sig_heatmap",
        "name": "R: CAFE 显著家族热图 (3.fig_cafe_sig_heatmap.R)",
        "status": "pending",
        "required": ["10_cafe5/results/Base_change.tab", "04_eggnog"],
        "note": "需 Orthogroups 文件与 metadata.tsv；pheatmap/dplyr",
    },
    {
        "id": "fig_bamm_nshifts",
        "name": "R: BAMM shift 后验分布与诊断 (4.fig_bamm_nshifts.R)",
        "status": "pending",
        "required": ["11_bamm/mcmc_out.txt", "11_bamm/event_data.txt"],
        "note": "BAMMtools/coda",
    },
    {
        "id": "fig_rho_sensitivity",
        "name": "R: 节点年龄 ρ 敏感性图+汇总表 (fig_rho_sensitivity_cli.R)",
        "status": "ready",
        "required": ["09_mcmctree/sensitivity/sensitivity_wide.csv"],
        "runner": "run_fig_rho_sensitivity",
        "note": "仅依赖 ggplot2 (dplyr/tidyr 已 base R 复刻); CSV 字节级 UTF-8 写出; 已与权威汇总表对比(仅 1 列历史口径差异)",
    },
    {
        "id": "fig_rate_vs_time",
        "name": "R: 分支时长 vs 替换速率散点 (6.fig_rate_vs_time.R)",
        "status": "pending",
        "required": ["09_mcmctree/branch_rates_tmp.csv"],
        "note": "patchwork；branch_rates_tmp.csv 由 genome_wf 09.2 模块产出",
    },
    {
        "id": "cafe_branch_table",
        "name": "CAFE5 枝级扩张/收缩表 (cafe5_bamm_table.R 权威口径, 内置 python 版)",
        "status": "ready",
        "required": ["10_cafe5/results/Base_report.cafe", "10_cafe5/results/Base_asr.tre"],
        "runner": "run_cafe_branch_table",
        "note": "N_expanded/contracted=report 家族数, Copy gain/loss/delta=Base_asr.tre 差分; --meta/--mags 增强标签",
    },
    {
        "id": "cafe5_bamm_table",
        "name": "R: CAFE5/BAMM 结果汇总大表 (cafe5_bamm_table.R, 仅 BAMM 部分待迁移)",
        "status": "pending",
        "required": ["11_bamm/mcmc_out.txt"],
        "note": "枝级表已内置为 cafe_branch_table; 剩 BAMM 属级汇总+逐tip表 (BAMMtools)",
    },
    {
        "id": "mcmctree_node_ages",
        "name": "R: MCMCtree 节点年龄附表 (mcmctree_node_ages_cli.R)",
        "status": "ready",
        "required": ["09_mcmctree/mcmc.txt", "09_mcmctree/FigTree.tre"],
        "runner": "run_mcmctree_node_ages",
        "note": "年龄=mcmc.txt 后验均值, HPD=最短区间; --meta/--outgroup 可选增强",
    },
    {
        "id": "tree_pub_plot",
        "name": "R: 出版级系统发育树 (main_tree.R / genus_tree.R)",
        "status": "pending",
        "required": ["08_iqtree"],
        "note": "需 treefile 与 metadata.tsv；treeio/ggtree",
    },
    {
        "id": "build_metadata",
        "name": "主元数据构建 (build_main_metadata.py)",
        "status": "pending",
        "required": [],
        "note": "输入为 antiSMASH bgc_summary.csv + taxa_final.xlsx，项目特定，迁移时统一为通用列名",
    },
    {
        "id": "arg_matrix",
        "name": "ARG 计数矩阵汇总 (内置移植 extract_rgi_results.py)",
        "status": "ready",
        "required": ["05a_card_visualization/ARG_summary.csv"],
        "runner": "run_arg_matrix",
        "note": "每基因组拷贝/种类统计; --pairs 属=路径,... 多属时产出合并矩阵; --mags 标记 MAG",
    },
    {
        "id": "arg_mechanism",
        "name": "ARG 耐药机制/药物类别解析 (内置移植 extract_rgi_mechanism.py)",
        "status": "ready",
        "required": ["05_rgi"],
        "runner": "run_arg_mechanism",
        "note": "解析 05_rgi/<基因组>/<基因组>.txt (Perfect/Strict); 长表+机制/药物矩阵+全局对比",
    },
    {
        "id": "resistance_candidates",
        "name": "候选基因耐药机制汇总 (extract_resistance_mechanism.py)",
        "status": "pending",
        "required": [],
        "note": "依赖流水线外的 <MAG>_Functional_Candidates.csv / _Detailed_Stats.csv (外部候选基因分析脚本产物), 保留原脚本桥接",
    },
    {
        "id": "paper_tables",
        "name": "论文补充表 TableS1-S5 (内置 python 版)",
        "status": "ready",
        "required": ["09_mcmctree"],
        "runner": "run_paper_tables",
        "note": "S1 节点年龄/S2 扩张收缩/S3 BAMM速率/S4 收敛/S5 rho敏感性; --mags 指定 MAG 集合",
    },
    {
        "id": "kegg_genus_mag",
        "name": "属内 MAG 碳氮硫代谢 KO 热图 (kegg_genus_mag.py)",
        "status": "pending",
        "required": ["04_eggnog"],
        "note": "依赖 genome_wf 的 METABOLISM_KO_GENES 字典，可改为 import genome_wf 或复制字典",
    },
    {
        "id": "collect_results",
        "name": "关键结果归档 (collect_mcmctree_results.py / collect_cafe_bamm.py)",
        "status": "pending",
        "required": ["09_mcmctree", "10_cafe5", "11_bamm"],
        "note": "现需 paths.json 配置，迁移时改为直接扫描 results 目录",
    },
]


# ======================================================================
# 前置输入检查
# ======================================================================
def check_required(results_dir, module):
    """返回 (available, missing_list)。required 中目录只需存在即可。"""
    missing = []
    for rel in module.get("required", []):
        path = os.path.join(results_dir, rel)
        if not os.path.exists(path):
            missing.append(rel)
    for rel in module.get("extra_required_files", []):
        if rel == "__meta__":
            continue  # meta 由 ctx['meta'] 检查
        path = os.path.join(results_dir, rel)
        if not os.path.exists(path):
            missing.append(rel)
    return (len(missing) == 0), missing


def module_meta_ok(ctx, module):
    """检查模块是否需要 --meta 且已提供"""
    if "__meta__" in module.get("extra_required_files", []):
        return bool(ctx.get("meta") and os.path.exists(ctx["meta"]))
    return True


# ======================================================================
# 内置模块: inventory — 结果目录清点
# ======================================================================
STEP_DIRS = {
    "01_genome_quality": "基因组质量评估 (CheckM2/barrnap/tRNAscan)",
    "02_prodigal": "蛋白编码基因预测",
    "03_fastani_comparem": "ANI/AAI 计算",
    "04_eggnog": "EggNOG 功能注释",
    "04a_metabolism_cog": "代谢通路热图与 COG 统计",
    "04b_cazy": "CAZy 分析",
    "04c_kegg": "KEGG 分析",
    "04d_antismash": "antiSMASH BGC 注释",
    "05_rgi": "RGI 耐药基因注释",
    "06_orthofinder": "OrthoFinder 同源聚类",
    "07_mafft": "MAFFT 比对",
    "08_iqtree": "IQ-TREE 建树",
    "09_mcmctree": "MCMCtree 分歧时间",
    "10_cafe5": "CAFE5 基因家族动态",
    "11_bamm": "BAMM 宏进化速率",
    "90_analysis": "下游分析总成输出",
}


def run_versions(ctx, module):
    """收集 software_versions.json: python 包 / R 包 / conda 环境内工具版本。
    发表流程的复现记录 (Phase 1 第 7 条)。缺 conda 或 R 时对应部分标记 unavailable。"""
    out_dir = os.path.join(ctx["results"], "90_analysis")
    os.makedirs(out_dir, exist_ok=True)
    banner("versions — 软件版本清单")

    # PATH 兜底: 非交互 shell (cron/CI/nohup) 下 conda 不在 PATH 时探测常见安装位置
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

    # ---- python + 关键包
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

    # ---- R + 包 (Rscript 可用时; PATH 或 conda env genome_wf 内)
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
        ok(f"R 版本: {report['r'].get('R', '检测失败')}" if report["r"] else "R 检测失败")
    else:
        report["r"] = {"unavailable": "未找到 Rscript (PATH 与 conda env genome_wf)"}
        skip("Rscript 不可用，R 部分跳过")

    # ---- conda 环境内工具版本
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
            """清洗 --version 输出: 去 ANSI 色码; usage/error 类输出视为无干净版本号"""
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
                env_report["status"] = "环境不存在"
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
                        # 老软件 (如 PAML mcmctree) 无 --version: 确认可执行文件存在即可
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
        ok("conda 环境工具版本已探测")
    else:
        report["conda_tools"] = {"unavailable": "未检测到 conda/mamba"}
        skip("未检测到 conda/mamba，工具版本部分跳过")

    out_json = os.path.join(out_dir, "software_versions.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)
    ok(f"软件版本清单已保存: {out_json}")
    return True


def run_inventory(ctx, module):
    results_dir = ctx["results"]
    out_dir = os.path.join(results_dir, "90_analysis")
    os.makedirs(out_dir, exist_ok=True)

    banner("inventory — 结果目录清点")
    inventory = {"generated_at": time.strftime("%Y-%m-%d %H:%M:%S"),
                 "results_dir": results_dir, "steps": {}, "modules": {}}

    rows = []
    for d, desc in STEP_DIRS.items():
        path = os.path.join(results_dir, d)
        n_files = sum(len(files) for _, _, files in os.walk(path)) if os.path.isdir(path) else 0
        inventory["steps"][d] = {"exists": os.path.isdir(path), "n_files": n_files, "desc": desc}
        rows.append({"Item": d, "Type": "流水线步骤目录", "Exists": os.path.isdir(path),
                     "N_Files": n_files, "Desc": desc})

    for m in MODULES:
        avail, missing = check_required(results_dir, m)
        meta_ok = module_meta_ok(ctx, m)
        runnable = (m["status"] == "ready") and avail and meta_ok
        inventory["modules"][m["id"]] = {
            "name": m["name"], "status": m["status"], "available": avail,
            "runnable": runnable, "missing": missing,
        }
        state = "可运行" if runnable else ("待迁移" if m["status"] == "pending" else "缺前置输入")
        rows.append({"Item": m["id"], "Type": "分析模块", "Exists": runnable,
                     "N_Files": 0, "Desc": f"{m['name']} [{state}]"
                     + (f" 缺少: {', '.join(missing)}" if missing else "")})

    out_json = os.path.join(out_dir, "inventory.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(inventory, f, ensure_ascii=False, indent=2)

    try:
        import pandas as pd
        out_csv = os.path.join(out_dir, "inventory.csv")
        pd.DataFrame(rows).to_csv(out_csv, index=False, encoding="utf-8-sig")
        ok(f"清点报告已保存: {out_csv}")
    except ImportError:
        skip("未安装 pandas，仅输出 JSON 版清点报告")
    ok(f"清点报告已保存: {out_json}")

    info("模块可用性一览:")
    for m in MODULES:
        avail, missing = check_required(results_dir, m)
        meta_ok = module_meta_ok(ctx, m)
        if m["status"] == "ready":
            if avail and meta_ok:
                ok(f"  {m['id']:<26} 可运行")
            else:
                miss = ", ".join(missing) if missing else "缺 --meta 元数据"
                fail(f"  {m['id']:<26} 缺前置输入: {miss}")
        else:
            skip(f"  {m['id']:<26} 待迁移 — {m['note']}")
    return True


# ======================================================================
# 桥接模块：调用现有脚本
# ======================================================================
def run_python_script(script_name, args, ctx):
    """调用与本脚本同目录的 python 脚本，实时转发输出"""
    script_path = os.path.join(ctx["scripts_dir"], script_name)
    if not os.path.exists(script_path):
        fail(f"脚本不存在: {script_path}")
        return False
    cmd = [sys.executable, script_path] + args
    info(f"运行: {' '.join(cmd)}")
    try:
        result = subprocess.run(cmd)
        if result.returncode == 0:
            ok(f"{script_name} 运行完成")
            return True
        fail(f"{script_name} 退出码 {result.returncode}")
        return False
    except Exception as e:
        fail(f"{script_name} 运行异常: {e}")
        return False


def run_functional_analysis(ctx, module):
    # 输出统一写入 90_analysis/functional，避免覆盖上游流水线的 analysis_and_plot/ 权威结果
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
    """桥接调用参数化 R 脚本 mcmctree_node_ages_cli.R"""
    rscript = shutil.which("Rscript")
    if not rscript:
        fail("未找到 Rscript。请安装 R 并确保 Rscript 在 PATH 中，或通过 conda 环境提供。")
        return False
    script_path = os.path.join(ctx["scripts_dir"], "mcmctree_node_ages_cli.R")
    if not os.path.exists(script_path):
        fail(f"脚本不存在: {script_path}")
        return False
    out_dir = os.path.join(ctx["results"], "90_analysis")
    cmd = [rscript, script_path, "--results", ctx["results"], "--outdir", out_dir]
    if ctx.get("meta"):
        cmd += ["--meta", ctx["meta"]]
    if ctx.get("outgroup"):
        cmd += ["--outgroup", ctx["outgroup"]]
    if ctx.get("name"):
        cmd += ["--project", ctx["name"]]
    info(f"运行: {' '.join(cmd)}")
    try:
        result = subprocess.run(cmd)
        if result.returncode == 0:
            ok("mcmctree_node_ages_cli.R 运行完成")
            return True
        fail(f"Rscript 退出码 {result.returncode}")
        return False
    except Exception as e:
        fail(f"Rscript 运行异常: {e}")
        return False


def _rscript_or_fail():
    rscript = shutil.which("Rscript")
    if not rscript:
        fail("未找到 Rscript。请安装 R 并确保 Rscript 在 PATH 中，或通过 conda 环境提供。")
    return rscript


def run_fig_rho_sensitivity(ctx, module):
    """桥接调用 fig_rho_sensitivity_cli.R（单 results 目录）。"""
    rscript = _rscript_or_fail()
    if not rscript:
        return False
    script_path = os.path.join(ctx["scripts_dir"], "fig_rho_sensitivity_cli.R")
    if not os.path.exists(script_path):
        fail(f"脚本不存在: {script_path}")
        return False
    genus = ctx.get("name") or os.path.basename(os.path.normpath(ctx["results"]))
    cmd = [rscript, script_path, "--results", ctx["results"],
           "--genus", genus, "--outdir", os.path.join(ctx["results"], "90_analysis", "rho_sensitivity")]
    info(f"运行: {' '.join(cmd)}")
    result = subprocess.run(cmd)
    if result.returncode == 0:
        ok(f"fig_rho_sensitivity 完成 ({genus})")
        return True
    fail(f"Rscript 退出码 {result.returncode}")
    return False


def run_fig_expansion_contraction(ctx, module):
    """桥接调用 fig_expansion_contraction_cli.R（单 results 目录=单属; 多属合并图请直接调用 R 脚本传 genus-pairs）。"""
    rscript = _rscript_or_fail()
    if not rscript:
        return False
    script_path = os.path.join(ctx["scripts_dir"], "fig_expansion_contraction_cli.R")
    if not os.path.exists(script_path):
        fail(f"脚本不存在: {script_path}")
        return False
    genus = ctx.get("name") or os.path.basename(os.path.normpath(ctx["results"]))
    pairs = f"{genus}={ctx['results']}"
    cmd = [rscript, script_path, "--genus-pairs", pairs,
           "--outdir", os.path.join(ctx["results"], "90_analysis")]
    if ctx.get("mags"):
        cmd += ["--mag-pattern", "|".join(ctx["mags"])]
    info(f"运行: {' '.join(cmd)}")
    result = subprocess.run(cmd)
    if result.returncode == 0:
        ok(f"fig_expansion_contraction 完成 ({genus})")
        return True
    fail(f"Rscript 退出码 {result.returncode}")
    return False


def run_fig_chronograms(ctx, module):
    """桥接调用 fig_chronograms_cli.R（单 results 目录=单面板; 多属拼板请直接调用 R 脚本传 genus-pairs）。"""
    rscript = _rscript_or_fail()
    if not rscript:
        return False
    script_path = os.path.join(ctx["scripts_dir"], "fig_chronograms_cli.R")
    if not os.path.exists(script_path):
        fail(f"脚本不存在: {script_path}")
        return False
    if not ctx.get("meta"):
        fail("fig_chronograms 需要 --meta metadata.tsv（含 Abbreviation/Genus/Species name/Revised strain ID/Group 列）")
        return False
    genus = ctx.get("name") or os.path.basename(os.path.normpath(ctx["results"]))
    pairs = f"{genus}={ctx['results']}"
    cmd = [rscript, script_path, "--genus-pairs", pairs, "--meta", ctx["meta"],
           "--outdir", os.path.join(ctx["results"], "90_analysis")]
    info(f"运行: {' '.join(cmd)}")
    result = subprocess.run(cmd)
    if result.returncode == 0:
        ok(f"fig_chronograms 完成 ({genus})")
        return True
    fail(f"Rscript 退出码 {result.returncode}")
    return False


def strip_num_prefix(name):
    """去掉基因组名的 'NN_' 数字前缀，还原原始名 (与 extract_rgi_*.py 一致)"""
    s = str(name).strip()
    if "_" in s:
        head, rest = s.split("_", 1)
        if head.isdigit():
            return rest
    return s


def build_cafe_branch_table(results_dir, genus, meta_path="", mag_set=()):
    """CAFE5 枝级扩张/收缩表（移植 cafe5_bamm_table.R 的权威口径）。

    N_expanded / N_contracted 来自 Base_report.cafe 的 Expansion / Decrease 行
    （发生扩张/收缩的家族数）；Copy_gain / Copy_loss / Copy_delta 来自
    Base_asr.tre 全家族拷贝数逐枝差分（相对父节点）。tip 标签用 metadata.tsv
    的 Genus + 种加词 + 菌株号（MAG 行加 " *"），缺 metadata 时降级为缩写名。
    返回 DataFrame（含 root_families / asr_bad_lines / n_families 属性），
    前置输入缺失或解析失败返回 None。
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

    # Base_asr.tre → 家族 × 节点 拷贝数矩阵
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

    # 父节点映射: 配对 k 的两个子节点父节点 = ntip + k (1 基)
    parent = [0] * (n_nodes + 1)
    for k, (a, b) in enumerate(pairs, start=1):
        parent[a] = ntip + k
        parent[b] = ntip + k

    # metadata → Fig 标签 (Genus 种加词 菌株号, MAG 加 " *")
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
            copy_gain = copy_loss = copy_delta = "NA"   # 根节点无父枝 (与 R write.csv 的 NA 一致)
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
    """内置移植版论文补充表生成（源自 make_paper_tables.py，单结果目录通用化）。

    S1 节点年龄(FigTree.tre HPD 注释解析)、S2 分支扩张收缩、S3 BAMM 节点速率、
    S4 收敛诊断、S5 rho 敏感性；另打印 root gene copies。
    每张表独立可选：对应输入缺失时跳过该表，不影响其余表。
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
        """读取 results 下相对路径文件（glob 首个命中），缺失返回 None"""
        fs = glob.glob(os.path.join(results_dir, rel))
        return pd.read_csv(fs[0], **kw) if fs else None

    banner(f"paper_tables — 论文补充表 (Genus 列 = {genus})")

    # ---------- S1: 全部节点年龄 ----------
    # 权威口径 = mcmc.txt 各 t_ 列后验均值 + FigTree.tre HPD 最短区间（由已验证的
    # mcmctree_node_ages_cli.R 计算，与原 mcmctree_table_node_ages.R 逐字段一致）。
    # 无 Rscript 时降级为 FigTree.tre HPD 中点近似（age=(lo+hi)/2），并明确提示口径差异。
    # 注意：原 make_paper_tables.py 用支长当年龄近似，会丢根节点且数值失真，已废弃该口径。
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
            info("S1 运行权威口径: " + " ".join(cmd))
            res = subprocess.run(cmd, capture_output=True, text=True)
            na_csv = os.path.join(out_dir, "node_ages.csv")
            if res.returncode == 0 and os.path.exists(na_csv):
                na = pd.read_csv(na_csv, dtype=str)   # 原样保留 R 输出的数值格式，避免 1684 → 1684.0
                na.to_csv(os.path.join(out_dir, "TableS1_node_ages.tsv"), sep="\t", index=False)
                ok(f"TableS1_node_ages.tsv ({len(na)} 行, mcmc.txt 后验均值口径, "
                   f"来自 mcmctree_node_ages_cli.R)")
                n_tables += 1
                s1_done = True
            else:
                tail = (res.stderr or res.stdout or "").strip().splitlines()[-3:]
                fail("mcmctree_node_ages_cli.R 运行失败，S1 将降级为 HPD 中点近似。"
                     "R 输出尾部: " + " | ".join(tail))
        elif not rscript:
            fail("未找到 Rscript，S1 将降级为 HPD 中点近似口径 (建议安装 R 或将 Rscript 加入 PATH)")
    if not s1_done and os.path.exists(figtree):
        if not os.path.exists(mcmc_txt):
            info("缺 09_mcmctree/mcmc.txt，仅能用 FigTree.tre HPD 中点近似年龄")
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
                    continue          # 无 HPD 的注释块（如 rate）跳过
                rows.append({"Genus": genus, "Node_index": len(rows) + 1,
                             "Age_Mean": round((lo + hi) / 2 * 100, 1),
                             "HPD_low": round(lo * 100, 1), "HPD_high": round(hi * 100, 1)})
        if rows:
            out_csv = os.path.join(out_dir, "TableS1_node_ages.tsv")
            pd.DataFrame(rows).to_csv(out_csv, sep="\t", index=False)
            ok(f"TableS1_node_ages.tsv ({len(rows)} 个节点, HPD 中点近似口径)")
            n_tables += 1
        else:
            fail("FigTree.tre 中未解析到 95%HPD 注释，TableS1 未生成")
    elif not s1_done:
        skip("缺 09_mcmctree/FigTree.tre，TableS1 跳过")

    # ---------- S2: 分支级扩张/收缩 ----------
    # 输入优先级:
    #   ① 10_cafe5/results/branch_events.tsv            (旧版手工文件, 历史项目可能存在)
    #   ② 10_cafe5/branch_events_data.tsv               (genome_wf Step 6 可视化导出)
    #   ③ Base_report.cafe + Base_asr.tre 权威推导       (cafe5_bamm_table.R 口径, python 移植)
    x = rd(os.path.join("10_cafe5", "results", "branch_events.tsv"), sep="\t")
    if x is not None and "child_node" in x.columns:
        x.insert(0, "Genus", genus)
        x["Branch_type"] = ["internal" if str(c).startswith("node_") else "tip"
                            for c in x["child_node"]]
        x["Is_seagrass_MAG"] = ["yes" if c in mag_set else "" for c in x["child_node"]]
        x.to_csv(os.path.join(out_dir, "TableS2_branch_expansion_contraction.tsv"),
                 sep="\t", index=False)
        ok(f"TableS2_branch_expansion_contraction.tsv ({len(x)} 行, 来源: branch_events.tsv)")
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
            ok(f"TableS2_branch_expansion_contraction.tsv ({len(x)} 行, "
               f"来源: 10_cafe5/branch_events_data.tsv)")
            n_tables += 1
        else:
            bt = build_cafe_branch_table(results_dir, genus, ctx.get("meta", ""), mag_set)
            if bt is not None:
                bt.to_csv(os.path.join(out_dir, "TableS2_branch_expansion_contraction.tsv"),
                          sep="\t", index=False)
                ok(f"TableS2_branch_expansion_contraction.tsv ({len(bt)} 行, "
                   f"来源: Base_report.cafe + Base_asr.tre 权威推导; "
                   f"ASR 家族 {bt.attrs['n_families']}, 异常行 {bt.attrs['asr_bad_lines']}, "
                   f"根家族 {bt.attrs['root_families']})")
                n_tables += 1
            else:
                skip("缺 branch_events.tsv / branch_events_data.tsv / "
                     "Base_report.cafe+Base_asr.tre，TableS2 跳过")

    # ---------- S3: BAMM 节点速率 ----------
    x = rd(os.path.join("11_bamm", "node_rates_summary.tsv"), sep="\t")
    if x is not None:
        x.insert(0, "Genus", genus)
        x.to_csv(os.path.join(out_dir, "TableS3_bamm_node_rates.tsv"),
                 sep="\t", index=False)
        ok(f"TableS3_bamm_node_rates.tsv ({len(x)} 行)")
        n_tables += 1
    else:
        skip("缺 11_bamm/node_rates_summary.tsv，TableS3 跳过")

    # ---------- S4: 收敛诊断 ----------
    x = rd(os.path.join("09_mcmctree", "convergence", "convergence_summary.csv"))
    if x is not None:
        x.insert(0, "Genus", genus)
        x.to_csv(os.path.join(out_dir, "TableS4_convergence.tsv"), sep="\t", index=False)
        extra = ""
        if {"R_hat", "Min_ESS", "Status"}.issubset(x.columns):
            extra = (f"，R̂ max = {x['R_hat'].max():.4f}, "
                     f"ESS min = {x['Min_ESS'].min():.0f}, "
                     f"warnings = {(x['Status'] == 'WARNING').sum()}")
        ok(f"TableS4_convergence.tsv ({len(x)} 行){extra}")
        n_tables += 1
    else:
        skip("缺 09_mcmctree/convergence/convergence_summary.csv，TableS4 跳过")

    # ---------- S5: rho 敏感性长表 ----------
    x = rd(os.path.join("09_mcmctree", "sensitivity", "sensitivity_long.csv"))
    if x is not None:
        x.insert(0, "Genus", genus)
        x.to_csv(os.path.join(out_dir, "TableS5_rho_sensitivity.tsv"),
                 sep="\t", index=False)
        ok(f"TableS5_rho_sensitivity.tsv ({len(x)} 行)")
        n_tables += 1
    else:
        skip("缺 09_mcmctree/sensitivity/sensitivity_long.csv，TableS5 跳过")

    # ---------- root gene copies（打印） ----------
    cnt = rd(os.path.join("10_cafe5", "results", "Base_count.tab"), sep="\t", index_col=0)
    if cnt is not None:
        root_cols = [c for c in cnt.columns if re.fullmatch(r"<\d+>", str(c))]
        if root_cols:
            info(f"root gene copies = {int(cnt[root_cols[-1]].sum())}")
        else:
            skip("Base_count.tab 中未识别 <N> 形式的根节点列")
    else:
        skip("缺 10_cafe5/results/Base_count.tab，root gene copies 未计算")

    if n_tables == 0:
        fail("未生成任何补充表（前置输入全部缺失）")
        return False
    ok(f"共生成 {n_tables} 张补充表 → {out_dir}")
    return True


def run_cafe_branch_table(ctx, module):
    """内置版 CAFE5 枝级扩张/收缩表 (cafe5_bamm_table.R 权威口径 python 移植)。

    输出 TableS_CAFE5_branches.csv: 每节点 家族数 / 扩张收缩家族数 /
    全家族拷贝 gain/loss/delta；tip 标签来自 metadata（MAG 加 " *"）。
    """
    import pandas as pd

    results_dir = ctx["results"]
    out_dir = os.path.join(results_dir, "90_analysis", "cafe_branch_table")
    os.makedirs(out_dir, exist_ok=True)
    genus = ctx.get("name") or os.path.basename(results_dir.rstrip("/\\"))

    banner("cafe_branch_table — CAFE5 枝级扩张/收缩表 (权威口径)")
    df = build_cafe_branch_table(results_dir, genus, ctx.get("meta", ""),
                                 set(ctx.get("mags") or []))
    if df is None:
        fail("缺 10_cafe5/results/Base_report.cafe 或 Base_asr.tre，模块跳过")
        return False
    out_csv = os.path.join(out_dir, "TableS_CAFE5_branches.csv")
    df.to_csv(out_csv, index=False)
    ok(f"{out_csv} ({len(df)} 行)")
    info(f"ASR 家族数 = {df.attrs['n_families']}, 解析异常行 = {df.attrs['asr_bad_lines']}, "
         f"根节点家族数 = {df.attrs['root_families']} (可与此前的 root_fam 常量对账)")
    return True


# --- ARG 分析（内置移植 extract_rgi_results.py / extract_rgi_mechanism.py）---

KNOWN_CALIBRATION_TAXA = [
    "Pseudomonas aeruginosa", "Shewanella oneidensis", "Vibrio cholerae",
    "Allochromatium vinosum", "Marichromatium purpuratum", "Gloeobacter",
]


def _arg_jobs(ctx):
    """返回 [(属名, results目录)]：--pairs 多属模式优先，否则单目录模式。"""
    jobs = []
    if ctx.get("pairs"):
        for g, p in ctx["pairs"].items():
            jobs.append((g, p))
    else:
        g = ctx.get("name") or os.path.basename(ctx["results"].rstrip("/\\"))
        jobs.append((g, ctx["results"]))
    return jobs


def run_arg_matrix(ctx, module):
    """RGI/CARD ARG 计数矩阵汇总 (移植 extract_rgi_results.py)。

    输入 05a_card_visualization/ARG_summary.csv (genome_wf Step 55 产物)。
    输出: ARG_per_genome_summary.csv (每属); 多属 (--pairs) 时另产出
    ARG_combined_matrix.csv (跨属合并, MAG 行排前, 按总拷贝降序)。
    """
    import pandas as pd

    out_dir = os.path.join(ctx["results"], "90_analysis", "arg")
    os.makedirs(out_dir, exist_ok=True)
    mag_set = set(ctx.get("mags") or [])

    banner("arg_matrix — ARG 计数矩阵汇总 (ARG_summary.csv)")
    matrices = {}
    for g, root in _arg_jobs(ctx):
        path = os.path.join(root, "05a_card_visualization", "ARG_summary.csv")
        if not os.path.exists(path):
            fail(f"{g}: 缺 {path}")
            continue
        df = pd.read_csv(path, index_col=0)
        df.index = [strip_num_prefix(i) for i in df.index]
        df = df[~df.index.duplicated(keep="first")]
        matrices[g] = df
        ok(f"{g}: {df.shape[0]} 基因组 × {df.shape[1]} 种 ARG, 总拷贝 {int(df.values.sum())}")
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
    ok(f"ARG_per_genome_summary.csv ({len(sum_df)} 行)")

    if len(matrices) > 1:
        all_mat = pd.concat(matrices.values(), axis=0).fillna(0)
        all_mat = all_mat.groupby(level=0).max()
        all_mat = all_mat[all_mat.sum(axis=0).sort_values(ascending=False).index]
        all_mat["_grp"] = [0 if strip_num_prefix(i) in mag_set else 1 for i in all_mat.index]
        all_mat = all_mat.sort_values("_grp").drop(columns="_grp")
        all_mat.index.name = "Genome"
        all_mat.to_csv(os.path.join(out_dir, "ARG_combined_matrix.csv"))
        ok(f"ARG_combined_matrix.csv ({all_mat.shape[0]} 基因组 × {all_mat.shape[1]} ARG, "
           f"{len(matrices)} 属合并)")
    return True


def run_arg_mechanism(ctx, module):
    """RGI 原始输出解析: ARG 长表 + 耐药机制/药物类别矩阵 (移植 extract_rgi_mechanism.py)。

    输入 05_rgi/<基因组>/<基因组>.txt (genome_wf Step 5 产物, 取 Perfect/Strict)。
    输出: ARG_detail_long.csv; seagrass MAG 的机制/药物类别矩阵; 全局机制对比。
    """
    import glob as _glob
    import pandas as pd

    out_dir = os.path.join(ctx["results"], "90_analysis", "arg")
    os.makedirs(out_dir, exist_ok=True)
    mag_set = set(ctx.get("mags") or [])

    banner("arg_mechanism — RGI 原始输出解析 (Perfect/Strict)")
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
                continue                       # 非 RGI 输出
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
            info(f"{g}: 05_rgi 下未找到有效 RGI 输出 txt")
        else:
            ok(f"{g}: {n_ok} 个基因组的 RGI 输出已解析")
    if not records:
        fail("未解析到任何记录 (检查 05_rgi/<基因组>/<基因组>.txt 是否存在)")
        return False

    long_df = pd.DataFrame(records)
    long_df.to_csv(os.path.join(out_dir, "ARG_detail_long.csv"), index=False)
    ok(f"ARG_detail_long.csv ({len(long_df)} 条)")

    # 校准/外群物种提示 (ARG 高拷贝可疑来源)
    counts = long_df.groupby("Genome").size().sort_values(ascending=False)
    suspects = [gn for gn in counts.index
                if any(t.lower() in str(gn).lower() for t in KNOWN_CALIBRATION_TAXA)]
    if suspects:
        info("以下疑似定年校准/外群物种, 论文比较时建议排除或单独说明: "
             + ", ".join(f"{s}({int(counts[s])}条)" for s in suspects))

    mag_long = long_df[long_df["Is_Seagrass_MAG"]]
    if mag_long.empty:
        info("未找到 seagrass MAG 记录 (可用 --mags 指定)")
    else:
        mech = mag_long.groupby(["Genome", "Mechanism"]).size().unstack(fill_value=0)
        mech.to_csv(os.path.join(out_dir, "ARG_seagrass_mechanism_matrix.csv"))
        drug = mag_long.groupby(["Genome", "Drug_Class"]).size().unstack(fill_value=0)
        drug.to_csv(os.path.join(out_dir, "ARG_seagrass_drugclass_matrix.csv"))
        ok(f"ARG_seagrass_mechanism_matrix.csv / ARG_seagrass_drugclass_matrix.csv "
           f"({mag_long['Genome'].nunique()} 个 MAG)")

    excl = long_df[~long_df["Genome"].isin(suspects)]
    comp = excl.groupby(["Is_Seagrass_MAG", "Mechanism"]).size().unstack(fill_value=0)
    comp.index = (["Reference", "Seagrass_MAG"][:len(comp)]
                  if len(comp) <= 2 else comp.index)
    comp.to_csv(os.path.join(out_dir, "ARG_mechanism_comparison.csv"))
    if suspects:
        info(f"机制对比已排除 {len(suspects)} 个校准/外群物种")
    ok(f"ARG_mechanism_comparison.csv ({comp.shape[0]} 组 × {comp.shape[1]} 机制)")
    return True


# ======================================================================
# 主程序
# ======================================================================
def find_metadata(results_dir):
    """按固定顺序自动发现 metadata 表：results 目录及其上溯两级祖先目录。

    对应流水线典型布局 <项目根>/<属>/<属>_round2_results，metadata.tsv 通常
    在属目录或项目根。候选文件名依次为 metadata.tsv / metadata.csv /
    main_metadata.csv / sample_metadata.tsv；只认这些固定文件名，不做内容
    猜测。找不到返回空串，依赖 metadata 的模块按各自逻辑降级或跳过。
    显式 --meta 参数始终优先于自动发现。
    """
    d = os.path.abspath(results_dir)
    for _ in range(3):                       # results 本身 + 上溯两级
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
    """从 metadata 的 Group 列自动推导 MAG 集合（Group 值含 "MAG" 的行）。

    返回该行在 Abbreviation 类 ID 列中的取值列表；metadata 缺失、缺列或
    读取失败时返回空列表，不抛异常。显式 --mags 参数始终优先于自动推导。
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
        description="genome_wf.py 流水线结果下游分析总成脚本 (模块调度器)")
    parser.add_argument("-r", "--results", required=True,
                        help="genome_wf.py 的结果输出目录")
    parser.add_argument("-m", "--module", action="append", default=[],
                        help="要运行的分析模块 id (可多次指定); 用 --list 查看全部")
    parser.add_argument("--all", action="store_true",
                        help="运行全部当前可运行 (ready 且前置齐备) 的模块")
    parser.add_argument("--list", action="store_true",
                        help="仅列出模块与可用性，不运行任何分析")
    parser.add_argument("--meta", default="",
                        help="main_metadata.csv 路径 (功能富集类模块需要)")
    parser.add_argument("--name", default="",
                        help="项目/属名 (paper_tables 与 mcmctree_node_ages 的 Genus 列, 默认取 results 目录名)")
    parser.add_argument("--outgroup", default="",
                        help="外群 FigLabel 正则 (mcmctree_node_ages 可选, 如 '^Pseudomonas |^Vibrio ')")
    parser.add_argument("--mags", default="",
                        help="逗号分隔的 MAG 名称列表 (paper_tables 的 Is_seagrass_MAG 标记用)")
    parser.add_argument("--pairs", default="",
                        help="多属模式: '属名=results路径,属名=results路径,...' "
                             "(arg_matrix/arg_mechanism 合并多属时使用)")
    parser.add_argument("-t", "--threads", type=int, default=4)
    parser.add_argument("-s", "--scripts-dir", default=SCRIPT_DIR,
                        help="被桥接脚本所在目录 (默认: 本脚本所在目录)")
    args = parser.parse_args()

    results_dir = os.path.abspath(args.results)
    if not os.path.isdir(results_dir):
        fail(f"结果目录不存在: {results_dir}")
        sys.exit(1)

    # ---- metadata 与 MAG 自动发现（显式参数始终优先，找不到则降级） ----
    if args.meta:
        meta = os.path.abspath(args.meta)
        info(f"metadata (由 --meta 指定): {meta}")
    else:
        meta = find_metadata(results_dir)
        if meta:
            info(f"metadata (自动发现): {meta}  [如需指定其他文件用 --meta 覆盖]")
        else:
            info("未自动发现 metadata，依赖它的模块将降级/跳过 [可用 --meta 指定]")
    if args.mags:
        mags = [s.strip() for s in args.mags.split(",") if s.strip()]
        info(f"MAG 集合 (由 --mags 指定): {len(mags)} 个")
    else:
        mags = derive_mags_from_meta(meta)
        info(f"MAG 集合 (由 metadata Group 列自动推导): {len(mags)} 个"
             + ("" if mags else "  [无 metadata 或无 MAG 行时为空, 可用 --mags 指定]"))

    # ---- --pairs 多属模式解析 ("属名=路径,..."，路径中的逗号不支持) ----
    pairs = {}
    if args.pairs:
        for item in args.pairs.split(","):
            item = item.strip()
            if "=" in item:
                g, p = item.split("=", 1)
                if os.path.isdir(p.strip()):
                    pairs[g.strip()] = os.path.abspath(p.strip())
                else:
                    fail(f"--pairs 项目录不存在, 已忽略: {item}")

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

    banner("analysis_wf — 下游分析总成")
    info(f"结果目录: {results_dir}")
    info(f"脚本目录: {ctx['scripts_dir']}")

    # ---- --list 模式 ----
    if args.list:
        run_inventory(ctx, MODULES[0])
        return

    # ---- 选定要运行的模块 ----
    if args.all:
        to_run = [m for m in MODULES if m["status"] == "ready"]
    elif args.module:
        id_map = {m["id"]: m for m in MODULES}
        unknown = [mid for mid in args.module if mid not in id_map]
        if unknown:
            fail(f"未知模块: {', '.join(unknown)}")
            info(f"可用模块: {', '.join(m['id'] for m in MODULES)}")
            sys.exit(1)
        to_run = [id_map[mid] for mid in args.module]
    else:
        parser.print_usage()
        info("未指定模块。用 --list 查看全部模块及可用性，或 --all 运行全部可运行模块。")
        return

    # ---- 逐模块执行 ----
    n_ok = n_skip = n_fail = 0
    for m in to_run:
        avail, missing = check_required(results_dir, m)
        if not avail:
            skip(f"[{m['id']}] 缺前置输入 ({', '.join(missing)})，跳过")
            n_skip += 1
            continue
        if not module_meta_ok(ctx, m):
            skip(f"[{m['id']}] 需要 --meta 提供的 main_metadata.csv，跳过")
            n_skip += 1
            continue
        runner = RUNNER_FUNCS.get(m.get("runner"))
        if runner is None:
            fail(f"[{m['id']}] 模块未实现运行器")
            n_fail += 1
            continue
        banner(f"模块 {m['id']} — {m['name']}")
        if runner(ctx, m):
            n_ok += 1
        else:
            n_fail += 1

    banner("analysis_wf 运行完毕")
    print(f"  ✔ 成功 {n_ok}   ⊘ 跳过 {n_skip}   ✖ 失败 {n_fail}")


if __name__ == "__main__":
    main()
