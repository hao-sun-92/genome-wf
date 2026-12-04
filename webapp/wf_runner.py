# -*- coding: utf-8 -*-
"""
wf_runner.py — WorkBuddy 平台子进程管理与工具函数

职责：
  1. 构造 genome_wf.py / analysis_wf.py 的命令行
  2. 启动子进程并把 stdout/stderr 实时写入日志文件
  3. 日志 tail / 模块清单解析 / 目录打包下载 / 文件预览

设计原则（与 CLI 保持一致）：
  - 不猜路径：输入目录/结果目录由用户显式提供
  - 一个会话同时只跑一个流水线任务（本机版定位）
"""
import os
import re
import glob
import time
import zipfile
import subprocess

# ---------------------------------------------------------------- 命令构造

def build_genome_wf_cmd(python_exe, scripts_dir, input_dir, output_dir, opt):
    """根据表单选项构造 genome_wf.py 命令。opt 为参数字典。"""
    cmd = [python_exe, "-X", "utf8", os.path.join(scripts_dir, "genome_wf.py"),
           "-i", input_dir, "-o", output_dir,
           "-t", str(opt.get("threads", 4))]
    if opt.get("skip_quality"):
        cmd.append("--skip-quality")
    if opt.get("skip_ani"):
        cmd.append("--skip-ani")
    if opt.get("skip_eggnog"):
        cmd.append("--skip-eggnog")
    if opt.get("skip_rgi"):
        cmd.append("--skip-rgi")
    if opt.get("skip_antismash"):
        cmd.append("--skip-antismash")
    if opt.get("force"):
        cmd.append("--force")
    if opt.get("run_analysis"):
        cmd.append("--run-analysis")
    simple = {
        "--genome-ov-env": "genome_ov_env",
        "--genome-egg-env": "genome_egg_env",
        "--antismash-env": "antismash_env",
        "--antismash-taxon": "antismash_taxon",
        "--antismash-extra": "antismash_extra",
        "--eggnog-db-dir": "eggnog_db_dir",
        "--rgi-db-dir": "rgi_db_dir",
        "--outgroup": "outgroup",
        "--aa-ratefile": "aa_ratefile",
        "--calibration-file": "calibration_file",
        "--metadata": "metadata",
        "--mcmctree-rhos": "mcmctree_rhos",
        "--stop-at": "stop_at",
        "--only": "only",
    }
    for flag, key in simple.items():
        v = opt.get(key)
        if v not in (None, ""):
            cmd += [flag, str(v)]
    if opt.get("upset_min") not in (None, ""):
        cmd += ["--upset-min", str(opt["upset_min"])]
    if opt.get("cafe_min_fraction") not in (None, ""):
        cmd += ["--cafe-min-fraction", str(opt["cafe_min_fraction"])]
    return cmd


def build_analysis_wf_cmd(python_exe, scripts_dir, results_dir, opt):
    """根据表单选项构造 analysis_wf.py 命令。"""
    cmd = [python_exe, "-X", "utf8", os.path.join(scripts_dir, "analysis_wf.py"),
           "-r", results_dir]
    for m in opt.get("modules", []):
        cmd += ["-m", m]
    if opt.get("all"):
        cmd.append("--all")
    if opt.get("list_only"):
        cmd.append("--list")
    for flag, key in [("--meta", "meta"), ("--name", "name"),
                      ("--outgroup", "outgroup"), ("--mags", "mags"),
                      ("--pairs", "pairs")]:
        v = opt.get(key)
        if v not in (None, ""):
            cmd += [flag, str(v)]
    if opt.get("threads") not in (None, ""):
        cmd += ["-t", str(opt["threads"])]
    return cmd

# ---------------------------------------------------------------- 进程管理

def launch(cmd, cwd, log_path):
    """启动子进程，stdout/stderr 追加写入 log_path（utf-8）。返回 Popen。"""
    os.makedirs(os.path.dirname(log_path), exist_ok=True)
    env = dict(os.environ)
    env["PYTHONIOENCODING"] = "utf-8"
    env["PYTHONUNBUFFERED"] = "1"
    log_f = open(log_path, "w", encoding="utf-8", newline="")
    proc = subprocess.Popen(
        cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        text=True, encoding="utf-8", errors="replace", env=env, bufsize=1,
    )

    def _pump():
        try:
            for line in proc.stdout:
                log_f.write(line)
                log_f.flush()
        finally:
            try:
                proc.stdout.close()
            except Exception:
                pass
            log_f.close()

    import threading
    threading.Thread(target=_pump, daemon=True).start()
    return proc

# ---------------------------------------------------------------- 日志与解析

def tail_file(path, n=60):
    """读取文件最后 n 行；文件不存在返回提示文本。"""
    if not os.path.exists(path):
        return "（日志尚未生成）"
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as f:
            lines = f.readlines()
        return "".join(lines[-n:])
    except Exception as e:
        return f"（日志读取失败: {e}）"


def parse_module_list(text):
    """解析 analysis_wf --list 输出的模块可用性行。

    行格式: "✔   module_id    说明…" / "✖   ..." / "⊘   ..."
    返回 [{"mark","id","info"}]
    """
    mods = []
    for line in text.splitlines():
        m = re.match(r"^\s*([✔✖⊘])\s+([A-Za-z0-9_]+)\s+(.*)$", line)
        if m:
            mods.append({"mark": m.group(1), "id": m.group(2),
                         "info": m.group(3).strip()})
    return mods

# ---------------------------------------------------------------- 文件工具

def list_files(root, limit=800):
    """递归列出目录下文件（相对路径），超限截断并附标记。"""
    files, truncated = [], False
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = [d for d in sorted(dirnames) if d != "input"]
        for fn in sorted(filenames):
            rel = os.path.relpath(os.path.join(dirpath, fn), root)
            files.append(rel)
            if len(files) >= limit:
                truncated = True
                break
        if truncated:
            break
    return files, truncated


def zip_dir(src, dst):
    """把目录打包成 zip，返回 dst；失败抛异常。"""
    if os.path.exists(dst):
        os.remove(dst)
    with zipfile.ZipFile(dst, "w", zipfile.ZIP_DEFLATED) as z:
        for dirpath, dirnames, filenames in os.walk(src):
            dirnames[:] = [d for d in dirnames if d != "input"]
            for fn in filenames:
                fp = os.path.join(dirpath, fn)
                z.write(fp, os.path.relpath(fp, src))
    return dst


TAB_EXTS = {".csv", ".tsv", ".tab", ".txt", ".log", ".tre", ".nwk", ".treefile",
            ".tsv.gz", ".json", ".yml", ".yaml", ".sh", ".bat", ".py", ".R",
            ".ctl", ".dat", ".nex", ".iqtree", ".contree", ".splits.nex", ".gb"}
BIN_PREVIEW_SKIP = {".fna", ".fasta", ".fa", ".faa", ".fna.gz", ".zip",
                    ".xlsx", ".xls", ".pdf", ".png", ".jpg", ".html", ".rds"}


def preview_file(path, max_bytes=300_000):
    """返回 (kind, payload)：kind 为 'table' / 'text' / 'binary'。

    table  → payload 是 DataFrame
    text   → payload 是字符串
    binary → 不支持预览（二进制/超大文件）
    """
    ext = "".join(os.path.splitext(path)[1:] ).lower() if path.endswith(".gz") \
        else os.path.splitext(path)[1].lower()
    if ext in BIN_PREVIEW_SKIP or os.path.getsize(path) > max_bytes * 4:
        return "binary", None
    if ext == ".json":
        return "text", open(path, encoding="utf-8", errors="replace").read()
    if ext in (".csv", ".tsv", ".tab"):
        import pandas as pd
        sep = "\t" if ext in (".tsv", ".tab") else ","
        for enc in ("utf-8", "utf-8-sig", "gbk"):
            try:
                df = pd.read_csv(path, sep=sep, dtype=str, nrows=200,
                                 encoding=enc, engine="python")
                return "table", df
            except UnicodeDecodeError:
                continue
            except Exception:
                break
    # 其余当文本
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as f:
            return "text", f.read(max_bytes)
    except Exception:
        return "binary", None


def find_recent_outputs(results_dir, hours=48, limit=30):
    """找最近修改的输出文件（供运行完成后快速查看）。"""
    cands = []
    cutoff = time.time() - hours * 3600
    for fp in glob.glob(os.path.join(results_dir, "**", "*"), recursive=True):
        if os.path.isfile(fp):
            try:
                mt = os.path.getmtime(fp)
            except OSError:
                continue
            if mt >= cutoff:
                cands.append((mt, fp))
    cands.sort(reverse=True)
    return [fp for _, fp in cands[:limit]]
