#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# ==============================================================================
# 脚本名称: gtdb_taxa_download.py
# 功能描述: 一站式流程 (GTDB 元数据 -> 代表基因组清单 -> 下载 -> 重命名)：
#
#   Part A: 从 GTDB 元数据中按指定分类单元(属/科/目等)提取代表种信息
#           (物种名、菌株号、收录号、分离来源)
#   Part B: (可选) 通过 NCBI E-utilities 补全缺失的 Isolation_Source
#   Part C: 提取 accession 列表 (RS_/GB_ 前缀 -> GCF_/GCA_)
#   Part D: 从 NCBI 批量下载基因组 FASTA (aria2c 优先，或 Python 原生)
#   Part E: 将下载的文件重命名为 {属名}_{种名}_{菌株号}_{收录号}.fna
#
# 用法示例:
#   # 基础: 提取 + 下载 + 重命名
#   python gtdb_taxa_download.py --taxa g__Photobacterium \
#       -i bac120_metadata_r232.tsv.gz -o ./Photobacterium
#
#   # 科级查询 + NCBI 补全 + 保留 gz
#   python gtdb_taxa_download.py --taxa f__Bacillaceae \
#       -i bac120_metadata_r232.tsv.gz -o ./Bacillaceae \
#       --email you@example.com --api_key XXXX --keep-gz
#
#   # 只生成清单和 accession 列表，不下载
#   python gtdb_taxa_download.py --taxa g__UBA1847 \
#       -i bac120_metadata_r232.tsv.gz -o ./UBA1847 --no-download
# ==============================================================================

import os
import re
import sys
import gzip
import time
import shutil
import argparse
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed

import pandas as pd
import requests
import xml.etree.ElementTree as ET

NCBI_EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
NCBI_FTP = "https://ftp.ncbi.nlm.nih.gov/genomes/all"

MISSING_TOKENS = {'', 'none', '-', 'na', 'nan', 'missing'}
GTDB_RANK_PREFIXES = ('d__', 'p__', 'c__', 'o__', 'f__', 'g__', 's__')

WANTED_ATTRS = [
    'isolation-source', 'isolation_site', 'host', 'geo_loc_name',
    'collection_date', 'env_broad_scale', 'env_local_scale', 'env_medium',
]


# ==============================================================================
# Part A: GTDB 元数据提取
# ==============================================================================
def is_missing(v):
    return pd.isna(v) or str(v).strip().lower() in MISSING_TOKENS


def extract_species_name(taxonomy_string):
    """从 GTDB 分类学字符串中提取 s__ 物种名"""
    if pd.isna(taxonomy_string) or taxonomy_string == '-':
        return '-'
    for part in taxonomy_string.split(';'):
        if part.strip().startswith('s__'):
            return part.strip()
    return '-'


def extract_genus_name(taxonomy_string):
    """从 GTDB 分类学字符串中提取 g__ 属名"""
    if pd.isna(taxonomy_string) or taxonomy_string == '-':
        return '-'
    for part in taxonomy_string.split(';'):
        if part.strip().startswith('g__'):
            return part.strip()
    return '-'


def matched_taxa(tax_str, taxa_list):
    """返回该行命中的所有查询分类单元(支持属/科/目等任意等级)"""
    if pd.isna(tax_str) or tax_str == '-':
        return '-'
    parts = {p.strip() for p in tax_str.split(';')}
    hits = sorted(t for t in taxa_list if t in parts)
    return ';'.join(hits) if hits else '-'


def taxonomy_has_taxon(tax_str, taxa_list):
    if pd.isna(tax_str) or tax_str == '-':
        return False
    parts = {p.strip() for p in tax_str.split(';')}
    return any(t in parts for t in taxa_list)


def strip_rank_prefix(taxon):
    return re.sub(r'^[a-z]__', '', taxon)


def run_part_a(args):
    """提取代表种，返回 (output_df, count)"""
    use_cols = [
        'accession', 'gtdb_taxonomy', 'gtdb_representative',
        'ncbi_strain_identifiers', 'ncbi_isolation_source'
    ]
    print(f"正在读取文件: {args.input} ...")
    df = pd.read_csv(args.input, sep='\t', usecols=use_cols, low_memory=False)
    print(f"数据加载完成，共 {len(df)} 条记录。")

    cond = df['gtdb_taxonomy'].apply(taxonomy_has_taxon, args=(args.taxa,)) \
        & (df['gtdb_representative'] == 't')
    result_df = df[cond].copy()
    count = len(result_df)
    taxa_str = ', '.join(args.taxa)

    if count == 0:
        print(f"警告：在 {taxa_str} 下未找到代表种，请检查分类单元名/前缀/数据库版本。")
        sys.exit(1)

    result_df['Taxon_Matched'] = result_df['gtdb_taxonomy'].apply(matched_taxa, args=(args.taxa,))
    result_df['Genus'] = result_df['gtdb_taxonomy'].apply(extract_genus_name)
    result_df['Species_Name'] = result_df['gtdb_taxonomy'].apply(extract_species_name)
    result_df['Strain_ID'] = result_df['ncbi_strain_identifiers']
    result_df['Accession'] = result_df['accession']
    result_df['Isolation_Source'] = result_df['ncbi_isolation_source']

    output_df = result_df[[
        'Taxon_Matched', 'Genus', 'Species_Name', 'Strain_ID',
        'Accession', 'Isolation_Source'
    ]].fillna('-')
    return output_df, count


# ==============================================================================
# Part B: NCBI 隔离来源补全 (可选，逻辑与原脚本一致)
# ==============================================================================
def normalize_accession(acc):
    """RS_GCF_xxx / GB_GCA_xxx -> GCF_xxx / GCA_xxx"""
    m = re.match(r'^(?:RS_|GB_)?(GC[FA]_\d+)', str(acc))
    return m.group(1) if m else str(acc)


def batch_post(params, endpoint, data, sleep, timeout=60, retries=3):
    for attempt in range(1, retries + 1):
        try:
            r = requests.post(f"{NCBI_EUTILS}/{endpoint}",
                              data={**params, **data}, timeout=timeout)
            r.raise_for_status()
            time.sleep(sleep)
            return r
        except requests.RequestException as e:
            if attempt == retries:
                raise
            wait = 2 ** attempt
            print(f"  [重试 {attempt}/{retries}] {endpoint} 失败({e}),{wait}s 后重试 ...")
            time.sleep(wait)


def resolve_assembly_uids(asm_ids, params, sleep):
    uid_of = {}
    for i, acc in enumerate(asm_ids, 1):
        try:
            r = batch_post(params, 'esearch.fcgi',
                           {'db': 'assembly', 'term': f'{acc}[Assembly Accession]',
                            'retmode': 'json'}, sleep)
            idlist = r.json().get('esearchresult', {}).get('idlist', [])
            if idlist:
                uid_of[acc] = idlist[0]
        except Exception as e:
            print(f"  [警告] esearch {acc} 失败: {e}")
        if i % 20 == 0:
            print(f"  已解析 UID {i}/{len(asm_ids)} ...")
    print(f"  解析出数字 UID {len(uid_of)}/{len(asm_ids)} 个")
    return uid_of


def fetch_assembly_summary(asm_ids, params, sleep):
    uid_of = resolve_assembly_uids(asm_ids, params, sleep)
    biosample_of, bioproject_of = {}, {}
    acc_of_uid = {str(v): k for k, v in uid_of.items()}
    uid_list = list(uid_of.values())
    for i in range(0, len(uid_list), 150):
        chunk = uid_list[i:i + 150]
        try:
            r = batch_post(params, 'esummary.fcgi',
                           {'db': 'assembly', 'id': ','.join(chunk), 'retmode': 'json'}, sleep)
            res = r.json().get('result', {})
            if not res or not res.get('uids'):
                continue
            for uid in res['uids']:
                doc = res.get(str(uid), {})
                acc = acc_of_uid.get(str(uid))
                if acc is None:
                    continue
                bs = doc.get('biosampleaccn', '')
                if bs:
                    biosample_of[acc] = bs
                for lst_key in ('gb_bioprojects', 'rs_bioprojects'):
                    for item in doc.get(lst_key, []):
                        if item.get('bioprojectaccn'):
                            bioproject_of[acc] = item['bioprojectaccn']
                            break
                    if acc in bioproject_of:
                        break
        except Exception as e:
            print(f"  [警告] esummary 批次失败: {e}")
    return biosample_of, bioproject_of


def fetch_biosample_attrs(bs_ids, params, sleep):
    attr_of = {}
    for i in range(0, len(bs_ids), 150):
        chunk = bs_ids[i:i + 150]
        try:
            r = batch_post(params, 'efetch.fcgi',
                           {'db': 'biosample', 'id': ','.join(chunk), 'retmode': 'xml'}, sleep)
            root = ET.fromstring(r.text)
            for sample in root.iter('BioSample'):
                acc = sample.get('accession')
                attrs = {}
                for att in sample.iter('Attribute'):
                    name = (att.get('harmonized_name') or att.get('attribute_name') or '').lower()
                    name = re.sub(r'[^a-z0-9]+', '_', name)
                    attrs[name] = (att.text or '').strip()
                attr_of[acc] = attrs
        except Exception as e:
            print(f"  [警告] efetch biosample 批次失败: {e}")
    return attr_of


def fetch_bioproject_title(prj_ids, params, sleep):
    title_of = {}
    for i in range(0, len(prj_ids), 100):
        chunk = prj_ids[i:i + 100]
        try:
            r = batch_post(params, 'efetch.fcgi',
                           {'db': 'bioproject', 'id': ','.join(chunk), 'retmode': 'xml'}, sleep)
            root = ET.fromstring(r.text)
            for doc in root.iter('DocumentSummary') or root.iter('Project'):
                acc = doc.get('accession') or doc.findtext('.//ProjectID/ArchiveID')
                title = doc.findtext('.//Title') or ''
                if acc:
                    title_of[acc] = title.strip()
        except Exception as e:
            print(f"  [警告] efetch bioproject 批次失败: {e}")
    return title_of


def run_ncbi_enrichment(output_df, params, sleep):
    df = output_df.copy()
    df['NCBI_Asm'] = df['Accession'].map(normalize_accession)
    miss_mask = df['Isolation_Source'].map(is_missing)
    miss_asms = df.loc[miss_mask, 'NCBI_Asm'].unique().tolist()
    print(f"\n[Part B] 共 {len(df)} 条记录,其中 {len(miss_asms)} 条隔离来源缺失,开始查询 NCBI ...")

    biosample_of, bioproject_of = fetch_assembly_summary(miss_asms, params, sleep)
    bs_ids = sorted(set(biosample_of.values()))
    attr_of = fetch_biosample_attrs(bs_ids, params, sleep) if bs_ids else {}
    prj_ids = sorted(set(bioproject_of.values()))
    title_of = fetch_bioproject_title(prj_ids, params, sleep) if prj_ids else {}

    def best_isolation(asm):
        return attr_of.get(biosample_of.get(asm, ''), {}).get('isolation_source', '') or None

    fill_mask = miss_mask & df['NCBI_Asm'].isin(biosample_of)
    df.loc[fill_mask, 'Isolation_Source'] = df.loc[fill_mask, 'NCBI_Asm'].map(best_isolation)
    df['Isolation_Source'] = df['Isolation_Source'].fillna('none')
    df['BioSample'] = df['NCBI_Asm'].map(lambda a: biosample_of.get(a, '-'))
    df['BioProject'] = df['NCBI_Asm'].map(lambda a: bioproject_of.get(a, '-'))
    filled = (miss_mask & df['Isolation_Source'].map(lambda v: not is_missing(v))).sum()
    print(f"  成功补全 {filled}/{miss_mask.sum()} 条缺失的 Isolation_Source")
    return df.drop(columns=['NCBI_Asm'])


# ==============================================================================
# Part C: 提取 accession 列表
# ==============================================================================
def run_part_c(output_df, prefix):
    """提取去重后的 accession 列表并写入文件"""
    accs = []
    for acc in output_df['Accession']:
        n = normalize_accession(acc)
        if re.match(r'^GC[FA]_\d+', n) and n not in accs:
            accs.append(n)
    acc_file = f'{prefix}_accessions.txt'
    with open(acc_file, 'w') as f:
        f.write('\n'.join(accs) + '\n')
    print(f"[Part C] 提取到 {len(accs)} 个 accession,已保存至: {acc_file}")
    return accs, acc_file


# ==============================================================================
# Part D: 下载
# ==============================================================================
def parse_accession_url(acc):
    """GCA_963842765.1 -> https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/963/842/765"""
    m = re.match(r'^(GC[FA])_(\d+)', acc)
    if not m:
        return None
    num = m.group(2).zfill(9)
    return f"{NCBI_FTP}/{m.group(1)}/{num[0:3]}/{num[3:6]}/{num[6:9]}"


def find_assembly_dir(parent_url, acc, timeout=30):
    try:
        resp = requests.get(parent_url + '/', timeout=timeout)
        if resp.status_code == 404:
            return None, "父目录未找到 (404)"
        resp.raise_for_status()
        subdirs = [s.rstrip('/') for s in re.findall(r'href="([^"]+/)"', resp.text)
                   if s not in ('../', './')]
        acc_base = re.match(r'^(GC[FA]_\d+)', acc).group(1)
        for subdir in subdirs:
            if subdir.startswith(acc):
                return f"{parent_url}/{subdir}", None
        for subdir in subdirs:
            if subdir.startswith(acc_base):
                return f"{parent_url}/{subdir}", None
        return None, f"没有以 {acc} 开头的子目录"
    except Exception as e:
        return None, f"错误: {e}"


def list_dir_files(dir_url, timeout=30):
    try:
        resp = requests.get(dir_url + '/', timeout=timeout)
        if resp.status_code == 404:
            return None, "目录未找到 (404)"
        resp.raise_for_status()
        files = [f for f in re.findall(r'href="([^"]+)"', resp.text)
                 if f not in ('../', './') and not f.endswith('/')]
        return files, None
    except Exception as e:
        return None, f"错误: {e}"


def download_single_file(url, filepath, retries=5):
    for attempt in range(1, retries + 1):
        try:
            existing_size = os.path.getsize(filepath) if os.path.exists(filepath) else 0
            headers = {'Range': f'bytes={existing_size}-'} if existing_size > 0 else {}
            resp = requests.get(url, headers=headers, stream=True, timeout=60)
            resp.raise_for_status()
            mode = 'ab' if existing_size > 0 else 'wb'
            total = int(resp.headers.get('Content-Length', 0)) + existing_size
            with open(filepath, mode) as f:
                for chunk in resp.iter_content(chunk_size=1024 * 256):
                    f.write(chunk)
            if total > 0 and os.path.getsize(filepath) < total:
                raise IOError(f"文件不完整: {os.path.getsize(filepath)}/{total}")
            return True, None
        except Exception as e:
            if attempt < retries:
                time.sleep(3 * attempt)
            else:
                return False, str(e)


def download_with_python(url_file_pairs, jobs=8):
    print(f"\n[下载] Python 原生模式 ({jobs} 并发线程)")
    failed = []
    with ThreadPoolExecutor(max_workers=jobs) as executor:
        futures = {executor.submit(download_single_file, url, fp): (url, fp)
                   for url, fp in url_file_pairs}
        for i, future in enumerate(as_completed(futures), 1):
            url, fp = futures[future]
            fname = os.path.basename(fp)
            try:
                ok, err = future.result()
                if ok:
                    print(f"  [{i}/{len(futures)}] [成功] {fname} "
                          f"({os.path.getsize(fp)/(1024*1024):.1f} MB)")
                else:
                    print(f"  [{i}/{len(futures)}] [失败] {fname} - {err}")
                    failed.append((url, fp))
            except Exception as e:
                print(f"  [{i}/{len(futures)}] [失败] {fname} - {e}")
                failed.append((url, fp))
    return failed


def download_with_aria2c(url_list, out_dir, jobs=6, threads=16):
    aria2_path = shutil.which('aria2c')
    if not aria2_path:
        print("[警告] 未找到 aria2c，回退到 Python 原生下载。"
              "(安装: conda install -c conda-forge aria2)")
        return None
    input_file = os.path.join(out_dir, 'aria2_input.txt')
    with open(input_file, 'w') as f:
        for url, fname in url_list:
            f.write(f"{url}\n  out={fname}\n  dir={out_dir}\n")
    print(f"\n[下载] aria2c 模式 ({jobs} 并发 x {threads} 线程)")
    result = subprocess.run([
        aria2_path, '-j', str(jobs), '-x', str(threads), '-s', str(threads),
        '-c', '-m', '10', '--retry-wait=5', '--console-log-level=notice',
        '--summary-interval=10', '-i', input_file,
    ])
    return result.returncode == 0


# ==============================================================================
# Part E: 重命名 {属名}_{种名}_{菌株号}_{收录号}.fna
# ==============================================================================
def sanitize(s):
    """清理文件名中的非法字符: 空格/斜杠/分号等 -> 下划线"""
    s = str(s).strip()
    s = re.sub(r'\s+', '_', s)
    s = re.sub(r'[^\w.\-]', '_', s)
    s = re.sub(r'_+', '_', s).strip('_')
    return s if s else 'NA'


def build_target_name(entry, ext='fna'):
    """生成 属名_种名_菌株号_收录号.扩展名"""
    genus = sanitize(strip_rank_prefix(entry['Genus'])) \
        if entry['Genus'] not in ('-', '') else 'NA'
    species = sanitize(strip_rank_prefix(entry['Species_Name'])) \
        if entry['Species_Name'] not in ('-', '') else 'NA'
    strain_raw = entry['Strain_ID']
    if strain_raw in ('-', '') or is_missing(strain_raw):
        strain = 'NA'
    else:
        # 菌株号可能包含多个(分号分隔)，只取第一个
        strain = sanitize(strain_raw.split(';')[0])
    acc = normalize_accession(entry['Accession'])
    return f"{genus}_{species}_{strain}_{acc}.{ext}"


def run_part_e(df, out_dir, keep_gz):
    """将下载好的 {acc}.fna[.gz] 重命名为 属_种_菌株_收录号.fna[.gz]"""
    print(f"\n{'='*60}")
    print("[Part E] 重命名文件")
    print(f"{'='*60}")
    success, fail, used_names = 0, 0, set()
    rename_log = []

    for _, entry in df.iterrows():
        acc = normalize_accession(entry['Accession'])
        gz_src = os.path.join(out_dir, f'{acc}.fna.gz')
        fna_src = os.path.join(out_dir, f'{acc}.fna')

        if os.path.exists(gz_src):
            src, is_gz = gz_src, True
        elif os.path.exists(fna_src):
            src, is_gz = fna_src, False
        else:
            print(f"  [跳过] {acc} - 未找到已下载文件")
            fail += 1
            continue

        target_ext = 'fna.gz' if (keep_gz and is_gz) else 'fna'
        target_name = build_target_name(entry, target_ext)
        # 同名冲突保护(理论上 accession 保证唯一)
        stem, ext2 = os.path.splitext(target_name)
        dup = 0
        while target_name in used_names:
            dup += 1
            target_name = f"{stem}_dup{dup}{ext2}"
        used_names.add(target_name)
        dst = os.path.join(out_dir, target_name)

        try:
            if is_gz and not keep_gz:
                # 解压到目标名
                with gzip.open(src, 'rb') as f_in, open(dst, 'wb') as f_out:
                    shutil.copyfileobj(f_in, f_out)
                os.remove(src)
            else:
                shutil.move(src, dst)
            size_mb = os.path.getsize(dst) / (1024 * 1024)
            print(f"  [完成] {acc} -> {target_name} ({size_mb:.1f} MB)")
            rename_log.append(f"{acc}\t{target_name}")
            success += 1
        except Exception as e:
            print(f"  [失败] {acc} - {e}")
            fail += 1

    log_file = os.path.join(out_dir, 'rename_log.tsv')
    with open(log_file, 'w') as f:
        f.write("Accession\tFinal_Name\n")
        f.write('\n'.join(rename_log) + '\n')
    print(f"\n  重命名成功 {success} 个,失败/缺失 {fail} 个")
    print(f"  对应关系日志: {log_file}")
    return success, fail


# ==============================================================================
# 主流程
# ==============================================================================
def main():
    parser = argparse.ArgumentParser(
        description="GTDB 代表基因组一站式工具: 提取 -> NCBI补全(可选) -> 下载 -> 重命名",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument('--taxa', type=str, required=True, nargs='+',
                        help='目标分类单元(可混合等级),例如: --taxa f__Bacillaceae g__UBA1847')
    parser.add_argument('-i', '--input', type=str, required=True,
                        help='GTDB 元数据文件路径 (支持 .tsv 或 .tsv.gz)')
    parser.add_argument('-o', '--output', type=str, default='./genomes',
                        help='下载/输出目录 (默认: ./genomes)')
    parser.add_argument('--prefix', type=str, default=None,
                        help='TSV/accession 列表文件前缀 (默认: 用分类单元名)')
    # NCBI 补全相关
    parser.add_argument('--email', type=str, default=None,
                        help='NCBI 联系邮箱;提供后自动开启隔离来源补全')
    parser.add_argument('--api_key', type=str, default=None,
                        help='NCBI API key (无 key 限 3 次/秒)')
    parser.add_argument('--skip-ncbi', action='store_true', help='跳过 NCBI 补全')
    # 下载相关
    parser.add_argument('--no-download', action='store_true',
                        help='只生成清单和 accession 列表,不下载')
    parser.add_argument('--no-aria2c', action='store_true',
                        help='使用 Python 原生下载代替 aria2c')
    parser.add_argument('--keep-gz', action='store_true',
                        help='保留 .gz 压缩文件(重命名后仍为 .fna.gz)')
    parser.add_argument('-j', '--jobs', type=int, default=6, help='并发下载数 (默认 6)')
    parser.add_argument('-t', '--threads', type=int, default=16,
                        help='aria2c 每文件线程数 (默认 16)')
    args = parser.parse_args()

    # 校验分类单元前缀
    for t in args.taxa:
        if not t.startswith(GTDB_RANK_PREFIXES):
            print(f"错误: '{t}' 缺少 GTDB 等级前缀 (如 f__/g__/o__)。")
            sys.exit(1)

    prefix = args.prefix or '_'.join(strip_rank_prefix(t) for t in args.taxa)

    # ---------- Part A ----------
    print(f"\n{'='*60}")
    print("[Part A] 提取 GTDB 代表种")
    print(f"{'='*60}")
    output_df, count = run_part_a(args)
    print(f"找到 {count} 个代表种。")
    print(output_df['Taxon_Matched'].value_counts().to_string())

    # ---------- Part B (可选) ----------
    n_missing = output_df['Isolation_Source'].map(is_missing).sum()
    print(f"\n隔离来源缺失的记录: {n_missing}/{count}")
    if args.skip_ncbi:
        print("已按 --skip-ncbi 跳过 NCBI 补全。")
    elif args.email:
        params = {'tool': 'gtdb_taxa_download', 'email': args.email}
        if args.api_key:
            params['api_key'] = args.api_key
        sleep = 0.11 if args.api_key else 0.4
        output_df = run_ncbi_enrichment(output_df, params, sleep)
    elif n_missing:
        print("提示: 有缺失记录但未提供 --email,跳过 NCBI 补全。")

    # 保存主表
    tsv_file = f'{prefix}_representatives.tsv'
    output_df.to_csv(tsv_file, sep='\t', index=False)
    print(f"\n代表种清单已保存至: {tsv_file}")

    # ---------- Part C ----------
    accs, acc_file = run_part_c(output_df, prefix)
    if not accs:
        print("[错误] 没有有效 accession,退出。")
        sys.exit(1)

    if args.no_download:
        print("\n按 --no-download 结束,未进行下载。")
        return

    # ---------- Part D: 下载 ----------
    os.makedirs(args.output, exist_ok=True)
    print(f"\n{'='*60}")
    print("[Part D] 解析 NCBI 路径并下载")
    print(f"{'='*60}")

    download_list, not_found = [], []   # download_list: [(url, {acc}.fna.gz, entry)]
    for i, (_, entry) in enumerate(output_df.iterrows(), 1):
        acc = normalize_accession(entry['Accession'])
        parent_url = parse_accession_url(acc)
        if parent_url is None:
            not_found.append(acc)
            continue
        dir_url, err = find_assembly_dir(parent_url, acc)
        if dir_url is None:
            print(f"  [{i}/{count}] [失败] {acc} - {err}")
            not_found.append(acc)
            continue
        files, err = list_dir_files(dir_url)
        if files is None:
            print(f"  [{i}/{count}] [失败] {acc} - {err}")
            not_found.append(acc)
            continue
        fna_file = next((f for f in files if re.search(r'_genomic\.fna\.gz$', f)), None)
        if fna_file is None:
            print(f"  [{i}/{count}] [警告] {acc} - 未找到 *_genomic.fna.gz")
            not_found.append(acc)
            continue
        download_list.append((f"{dir_url}/{fna_file}", f"{acc}.fna.gz", entry))
        print(f"  [{i}/{count}] [成功] {acc}")

    if not_found:
        nf_file = os.path.join(args.output, 'not_found.txt')
        with open(nf_file, 'w') as f:
            f.write('\n'.join(not_found) + '\n')
        print(f"\n未找到列表已保存至: {nf_file}")

    if not download_list:
        print("[错误] 没有可下载的文件")
        sys.exit(1)

    if not args.no_aria2c and shutil.which('aria2c'):
        url_list = [(url, fname) for url, fname, _ in download_list]
        download_with_aria2c(url_list, args.output, jobs=args.jobs, threads=args.threads)
    else:
        pairs = [(url, os.path.join(args.output, fname)) for url, fname, _ in download_list]
        download_with_python(pairs, jobs=args.jobs)

    # ---------- Part E: 重命名 ----------
    # 只对实际下载成功的行执行重命名
    ok_mask = output_df['Accession'].map(
        lambda a: os.path.exists(os.path.join(args.output,
                                              normalize_accession(a) + '.fna.gz')))
    df_ok = output_df[ok_mask]
    success, fail = run_part_e(df_ok, args.output, keep_gz=args.keep_gz)

    # ---------- 汇总 ----------
    print(f"\n{'='*60}")
    print("汇总报告")
    print(f"{'='*60}")
    print(f" 查询分类单元: {', '.join(args.taxa)}")
    print(f" 代表种总数:   {count}")
    print(f" NCBI 未找到:  {len(not_found)}")
    print(f" 已下载:       {len(download_list)}")
    print(f" 重命名成功:   {success}")
    print(f" 重命名失败:   {fail}")
    print(f" 输出目录:     {args.output}")
    print(f" 清单文件:     {tsv_file}")
    print(f" accession 列表: {acc_file}")
    print(f"{'='*60}")


if __name__ == '__main__':
    main()
