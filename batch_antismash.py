#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
batch_antismash.py -- 批量运行 antiSMASH (适用于 MAG + 参考基因组混合批次)
================================================================================

功能
----
1. 批量运行: 扫描输入文件夹中所有基因组 FASTA, 逐个调用 antiSMASH
2. 断点续跑: 若 <output>/<基因组名>/<基因组名>.json 已存在且可解析,
   自动跳过; 中断后重新执行同一命令即可从断点继续, 已完成的不重跑
3. 结果汇总: 全部完成后生成 bgc_summary.csv, 每行一个基因组, 包含:
     contigs, genome_size_Mb          -- 基本统计(大小直接从 FASTA 重算,可靠)
     total_BGC                        -- 检出的 BGC 总数
     contig_edge_BGC                  -- 落在 contig 边缘的 BGC 数(装配伪影)
     filtered_BGC                     -- 剔除 contig-edge 后的 BGC 数(主分析用)
     BGC_per_Mb, filtered_BGC_per_Mb  -- 按基因组大小归一化
     BGC_types, filtered_BGC_types    -- 各类型数量(如 NRPS:2;terpene:1)
   若提供 --completeness-table, 额外输出 completeness 和
   filtered_BGC_norm_comp = filtered_BGC / (completeness/100)

用法
----
    python batch_antismash.py -i <基因组文件夹> -o <输出文件夹> -t <线程数>

示例
----
    # 基本用法(30 线程):
    conda activate genome_antismash
    python batch_antismash.py \
        -i ~/input_all/ \
        -o ~/output_seagrass/40_antismash/ \
        -t 30

    # 带基因组质量表, 输出完整度归一化列:
    python batch_antismash.py \
        -i ~/input_all/ \
        -o ~/output_seagrass/40_antismash/ \
        -t 30 \
        --completeness-table ~/output_seagrass/01_quality/genome_quality_statistics.csv

    # 中断后续跑: 直接重复执行同一命令, 已完成的基因组会显示 [skip]

注意事项
--------
- taxon 默认 bacteria, genefinding-tool 默认 prodigal(仅细菌可用)
- 支持 .fna/.fasta/.fa/.fsa 扩展名(可带 .gz), 不区分大小写
- 基因组大小一律从输入 FASTA 重算(antiSMASH JSON 的 seq 字段形态随版本变化,不可靠)
- region 解析优先取 features(type==region), 无则回退到 areas(条目本身即 region),
  两条路径互斥, 不会双计数
- 完整度表匹配仅做精确匹配(忽略大小写/横线差异), 避免相似名称(如 P_rose/P_roseA)错配
- 每个基因组的运行日志: <output>/logs/<基因组名>.log
- 批次总日志: <output>/batch_antismash.log
- 单个基因组失败不中断批次; 存在失败时退出码为 1
"""

import argparse
import csv
import gzip
import json
import shlex
import shutil
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

FASTA_EXTS = {".fna", ".fasta", ".fa", ".fsa"}


# ------------------------------------------------------------------ 工具函数
def log(msg, logfile=None):
    """同时打印到屏幕和总日志"""
    print(msg)
    if logfile:
        with open(logfile, "a", encoding="utf-8") as fh:
            fh.write(msg + "\n")


def find_genomes(input_dir):
    """扫描输入文件夹, 返回按文件大小升序排列的 FASTA 列表(小的先跑, 快速暴露问题)"""
    genomes = []
    for p in sorted(input_dir.iterdir()):
        if not p.is_file():
            continue
        name = p.name.lower()
        stem_ext = name[:-3] if name.endswith(".gz") else name
        for ext in FASTA_EXTS:
            if stem_ext.endswith(ext):
                genomes.append(p)
                break
    genomes.sort(key=lambda p: p.stat().st_size)
    return genomes


def genome_stem(path):
    """MAG_001.fna.gz / MAG_001.fasta -> MAG_001"""
    name = path.name
    if name.lower().endswith(".gz"):
        name = name[:-3]
    for ext in FASTA_EXTS:
        if name.lower().endswith(ext):
            return name[: -len(ext)]
    return name


def find_result_json(outdir, stem):
    """在 antiSMASH 输出目录中定位属于该基因组的结果 json(完成标志)"""
    if not outdir.is_dir():
        return None
    candidate = outdir / f"{stem}.json"
    if candidate.is_file():
        return candidate
    # 兜底: 任何以 stem 开头的 json
    for j in outdir.glob("*.json"):
        if j.stem.startswith(stem):
            return j
    return None


def fasta_size_mb(path):
    """直接数 FASTA 碱基数, 返回 Mb(支持 .gz)"""
    op = gzip.open if str(path).endswith(".gz") else open
    total = 0
    with op(path, "rt") as fh:
        for line in fh:
            if not line.startswith(">"):
                total += len(line.strip())
    return total / 1e6


# --------------------------------------------------------- antiSMASH 结果解析
def _iter_records(data):
    """兼容 records 为 dict 或 list 的两种 json 结构"""
    records = data.get("records", {})
    if isinstance(records, dict):
        yield from records.values()
    elif isinstance(records, list):
        yield from records


def _rec_len(rec):
    """取 record(contig)长度, 兼容 seq 为 dict({data,alphabet})/str 两种形态"""
    seq = rec.get("seq")
    if isinstance(seq, dict):
        return len(seq.get("data", "") or "")
    if isinstance(seq, str):
        return len(seq)
    return int(rec.get("length") or 0)


def _iter_regions(rec):
    """优先从 features(type==region)取 BGC; 没有则回退到 areas(条目本身即 region)"""
    feats = [f for f in rec.get("features", []) if f.get("type") == "region"]
    if feats:
        for feat in feats:
            qual = feat.get("qualifiers", {})
            yield {
                "contig_edge": str(qual.get("contig_edge", ["false"])[0]).lower() == "true",
                "products": qual.get("product", ["unknown"]),
            }
        return
    # 回退路径: areas 每个条目就是 region 级对象(新版 antiSMASH JSON)
    rec_len = _rec_len(rec)
    for area in rec.get("areas", []):
        yield {
            "contig_edge": area.get("start", 0) <= 1 or area.get("end", 0) >= rec_len > 0,
            "products": area.get("products", ["unknown"]),
        }


def parse_antismash_json(jpath):
    """从 antiSMASH 结果 json 提取 BGC 统计; 解析失败返回 None
    (注: genome_size_Mb 此处为占位, 主流程会用 FASTA 重算覆盖)"""
    try:
        with open(jpath, encoding="utf-8") as fh:
            data = json.load(fh)
    except Exception:
        return None

    n_contigs, regions = 0, []
    for rec in _iter_records(data):
        n_contigs += 1
        regions.extend(_iter_regions(rec))

    total = len(regions)
    edge = sum(1 for r in regions if r.get("contig_edge"))
    filtered = total - edge

    types_all, types_filtered = Counter(), Counter()
    for r in regions:
        for prod in r.get("products", []) or [r.get("product", "unknown")]:
            types_all[prod] += 1
            if not r.get("contig_edge"):
                types_filtered[prod] += 1

    fmt = lambda c: ";".join(f"{k}:{v}" for k, v in sorted(c.items())) or "none"
    return {
        "contigs": n_contigs,
        "total_BGC": total,
        "contig_edge_BGC": edge,
        "filtered_BGC": filtered,
        "BGC_types": fmt(types_all),
        "filtered_BGC_types": fmt(types_filtered),
    }


# ------------------------------------------------------- 完整度表(可选输入)
def load_completeness_table(path):
    """宽松匹配: 键列 = 含 genome/mag/name/id 的列(否则首列); 值列 = 含 comp 的列"""
    mapping = {}
    with open(path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.reader(fh)
        header = next(reader)
        key_idx, comp_idx = None, None
        for i, h in enumerate(header):
            hl = h.strip().lower()
            if key_idx is None and any(k in hl for k in ("genome", "mag", "name", "id")):
                key_idx = i
            if comp_idx is None and "comp" in hl:
                comp_idx = i
        if key_idx is None:
            key_idx = 0
        for row in reader:
            if len(row) <= max(key_idx, comp_idx):
                continue
            try:
                mapping[row[key_idx].strip()] = float(
                    row[comp_idx].strip() if comp_idx is not None else "")
            except ValueError:
                pass
    return mapping


def _norm_name(s):
    """规范化基因组名: 去扩展名/路径/空白, 统一大小写与分隔符"""
    s = s.strip().lower()
    if "/" in s or "\\" in s:
        s = s.replace("\\", "/").rsplit("/", 1)[-1]
    for ext in (".fna", ".fasta", ".fa", ".fsa", ".gz"):
        if s.endswith(ext):
            s = s[:-len(ext)]
    for ch in "-_. ":
        s = s.replace(ch, "")
    return s


def lookup_completeness(stem, mapping):
    """精确匹配 -> 规范化匹配(忽略大小写/路径/扩展名/分隔符); 不做子串猜测"""
    if stem in mapping:
        return mapping[stem]
    target = _norm_name(stem)
    for k, v in mapping.items():
        if _norm_name(k) == target:
            return v
    return None


# ---------------------------------------------------------------------- 主流程
def main():
    ap = argparse.ArgumentParser(
        description="批量运行 antiSMASH, 支持断点续跑与 BGC 结果汇总",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("-i", "--input", required=True,
                    help="基因组 FASTA 所在文件夹")
    ap.add_argument("-o", "--output", required=True,
                    help="antiSMASH 输出根文件夹")
    ap.add_argument("-t", "--cpus", type=int, default=8,
                    help="每个 antiSMASH 任务的线程数")
    ap.add_argument("--taxon", default="bacteria",
                    choices=["bacteria", "eukaryota", "fungi"],
                    help="分类单元")
    ap.add_argument("--genefinding-tool", default="prodigal",
                    help="基因预测工具(bacteria 默认 prodigal)")
    ap.add_argument("--antismash-bin", default="antismash",
                    help="antiSMASH 可执行文件")
    ap.add_argument("--extra-args", default="",
                    help='附加给 antiSMASH 的参数(字符串, 如 "--cb-general --fullhmmer")')
    ap.add_argument("--completeness-table", default="",
                    help="基因组质量表 CSV(含 completeness 列), 用于输出归一化列")
    args = ap.parse_args()

    input_dir = Path(args.input).expanduser()
    output_dir = Path(args.output).expanduser()
    if not input_dir.is_dir():
        sys.exit(f"[ERROR] 输入文件夹不存在: {input_dir}")
    (output_dir / "logs").mkdir(parents=True, exist_ok=True)
    main_log = output_dir / "batch_antismash.log"

    if shutil.which(args.antismash_bin) is None:
        sys.exit(f"[ERROR] 找不到可执行文件 '{args.antismash_bin}', 请先 conda activate genome_antismash")
    if args.taxon != "bacteria" and args.genefinding_tool == "prodigal":
        log("[WARN] prodigal 仅适用于细菌; 非细菌请用 --genefinding-tool glimmerhmm/none",
            main_log)

    comp_map = {}
    if args.completeness_table:
        comp_map = load_completeness_table(Path(args.completeness_table).expanduser())
        log(f"[INFO] 已加载完整度表, 共 {len(comp_map)} 条记录", main_log)

    genomes = find_genomes(input_dir)
    if not genomes:
        sys.exit(f"[ERROR] {input_dir} 中未找到 FASTA(.fna/.fasta/.fa/.fsa, 可带 .gz)")
    log(f"[INFO] 找到 {len(genomes)} 个基因组; taxon={args.taxon}, "
        f"genefinding={args.genefinding_tool}, cpus={args.cpus}", main_log)

    results, failed = {}, []

    for idx, gpath in enumerate(genomes, 1):
        stem = genome_stem(gpath)
        outdir = output_dir / stem
        rjson = find_result_json(outdir, stem)

        # -------- 断点续跑: 已有可解析的结果 json 则跳过
        if rjson is not None:
            stats = parse_antismash_json(rjson)
            if stats is not None:
                results[stem] = stats
                log(f"[{idx}/{len(genomes)}] [skip] {stem} (已有 {rjson.name})", main_log)
                continue
            log(f"[{idx}/{len(genomes)}] [warn] {stem}: 结果 json 无法解析, 将重跑", main_log)

        # -------- 运行 antiSMASH
        cmd = [args.antismash_bin,
               "--taxon", args.taxon,
               "--genefinding-tool", args.genefinding_tool,
               "--cpus", str(args.cpus),
               "--output-dir", str(outdir),
               str(gpath)]
        if args.extra_args:
            cmd += shlex.split(args.extra_args)

        runlog = output_dir / "logs" / f"{stem}.log"
        log(f"[{idx}/{len(genomes)}] [run ] {stem} ({gpath.stat().st_size/1e6:.1f} Mb)", main_log)
        t0 = time.time()
        with open(runlog, "w", encoding="utf-8") as lf:
            ret = subprocess.run(cmd, stdout=lf, stderr=lf).returncode
        dt = (time.time() - t0) / 60
        log(f"         -> {stem} 完成, 耗时 {dt:.1f} min (exit={ret})", main_log)

        if ret == 0:
            rjson = find_result_json(outdir, stem)
            stats = parse_antismash_json(rjson) if rjson else None
            if stats:
                results[stem] = stats
            else:
                failed.append((stem, "antiSMASH 成功但未找到/无法解析结果 json"))
        else:
            failed.append((stem, f"antiSMASH 退出码 {ret}, 详情见 logs/{stem}.log"))

    # -------- 从 FASTA 重算基因组大小(antiSMASH JSON 的 seq 字段形态随版本变化,不可靠)
    size_mb_of = {genome_stem(p): fasta_size_mb(p) for p in genomes}
    for stem, stats in results.items():
        mb = size_mb_of.get(stem, 0)
        stats["genome_size_Mb"] = round(mb, 2)
        stats["BGC_per_Mb"] = round(stats["total_BGC"] / mb, 3) if mb else ""
        stats["filtered_BGC_per_Mb"] = round(stats["filtered_BGC"] / mb, 3) if mb else ""

    # -------- 写汇总表
    csv_path = output_dir / "bgc_summary.csv"
    fields = ["genome", "contigs", "genome_size_Mb", "total_BGC", "contig_edge_BGC",
              "filtered_BGC", "BGC_per_Mb", "filtered_BGC_per_Mb",
              "BGC_types", "filtered_BGC_types",
              "completeness", "filtered_BGC_norm_comp"]
    with open(csv_path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for stem in sorted(results):
            row = {"genome": stem, **results[stem]}
            comp = lookup_completeness(stem, comp_map) if comp_map else None
            if comp is not None:
                row["completeness"] = comp
                try:
                    row["filtered_BGC_norm_comp"] = round(
                        results[stem]["filtered_BGC"] / (comp / 100.0), 2)
                except ZeroDivisionError:
                    row["filtered_BGC_norm_comp"] = ""
            else:
                row["completeness"] = row["filtered_BGC_norm_comp"] = ""
            w.writerow({k: row.get(k, "") for k in fields})
    log(f"\n[INFO] 汇总表已写出: {csv_path}", main_log)

    # -------- 结束报告
    log(f"[INFO] 完成 {len(results)}/{len(genomes)} 个基因组", main_log)
    if failed:
        log(f"[WARN] {len(failed)} 个失败:", main_log)
        for stem, why in failed:
            log(f"    - {stem}: {why}", main_log)
        sys.exit(1)


if __name__ == "__main__":
    main()