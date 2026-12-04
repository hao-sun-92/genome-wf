#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# ==============================================================================
# Script name: gtdb_taxa_download.py
# Description: One-stop pipeline (GTDB metadata -> representative genome list -> download -> rename):
#
#   Part A: Extract representative species info from GTDB metadata by specified taxa (genus/family/order etc.)
#           (species name, strain ID, accession, isolation source)
#   Part B: (Optional) Fill in missing Isolation_Source via NCBI E-utilities
#   Part C: Extract the accession list (RS_/GB_ prefix -> GCF_/GCA_)
#   Part D: Batch-download genome FASTA from NCBI (aria2c preferred, or native Python)
#   Part E: Rename downloaded files to {genus}_{species}_{strain}_{accession}.fna
#
# Usage examples:
#   # Basic: extract + download + rename
#   python gtdb_taxa_download.py --taxa g__Photobacterium \
#       -i bac120_metadata_r232.tsv.gz -o ./Photobacterium
#
#   # Family-level query + NCBI completion + keep gz
#   python gtdb_taxa_download.py --taxa f__Bacillaceae \
#       -i bac120_metadata_r232.tsv.gz -o ./Bacillaceae \
#       --email you@example.com --api_key XXXX --keep-gz
#
#   # Only generate the list and accession list, no download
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
# Part A: GTDB metadata extraction
# ==============================================================================
def is_missing(v):
    return pd.isna(v) or str(v).strip().lower() in MISSING_TOKENS


def extract_species_name(taxonomy_string):
    """Extract the s__ species name from a GTDB taxonomy string"""
    if pd.isna(taxonomy_string) or taxonomy_string == '-':
        return '-'
    for part in taxonomy_string.split(';'):
        if part.strip().startswith('s__'):
            return part.strip()
    return '-'


def extract_genus_name(taxonomy_string):
    """Extract the g__ genus name from a GTDB taxonomy string"""
    if pd.isna(taxonomy_string) or taxonomy_string == '-':
        return '-'
    for part in taxonomy_string.split(';'):
        if part.strip().startswith('g__'):
            return part.strip()
    return '-'


def matched_taxa(tax_str, taxa_list):
    """Return all query taxa matched by this row (any rank: genus/family/order etc.)"""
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
    """Extract representative species, return (output_df, count)"""
    use_cols = [
        'accession', 'gtdb_taxonomy', 'gtdb_representative',
        'ncbi_strain_identifiers', 'ncbi_isolation_source'
    ]
    print(f"Reading file: {args.input} ...")
    df = pd.read_csv(args.input, sep='\t', usecols=use_cols, low_memory=False)
    print(f"Data loaded, {len(df)} records in total.")

    cond = df['gtdb_taxonomy'].apply(taxonomy_has_taxon, args=(args.taxa,)) \
        & (df['gtdb_representative'] == 't')
    result_df = df[cond].copy()
    count = len(result_df)
    taxa_str = ', '.join(args.taxa)

    if count == 0:
        print(f"Warning: no representative species found under {taxa_str}; check taxon names/prefixes/database version.")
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
# Part B: NCBI isolation-source completion (optional, same logic as the original script)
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
            print(f"  [retry {attempt}/{retries}] {endpoint} failed({e}), retrying in {wait}s ...")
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
            print(f"  [WARN] esearch {acc} failed: {e}")
        if i % 20 == 0:
            print(f"  Resolved UIDs {i}/{len(asm_ids)} ...")
    print(f"  Resolved numeric UIDs {len(uid_of)}/{len(asm_ids)}")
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
            print(f"  [WARN] esummary batch failed: {e}")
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
            print(f"  [WARN] efetch biosample batch failed: {e}")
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
            print(f"  [WARN] efetch bioproject batch failed: {e}")
    return title_of


def run_ncbi_enrichment(output_df, params, sleep):
    df = output_df.copy()
    df['NCBI_Asm'] = df['Accession'].map(normalize_accession)
    miss_mask = df['Isolation_Source'].map(is_missing)
    miss_asms = df.loc[miss_mask, 'NCBI_Asm'].unique().tolist()
    print(f"\n[Part B] {len(df)} records in total, {len(miss_asms)} with missing isolation source; querying NCBI ...")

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
    print(f"  Successfully filled {filled}/{miss_mask.sum()} missing Isolation_Source entries")
    return df.drop(columns=['NCBI_Asm'])


# ==============================================================================
# Part C: Extract the accession list
# ==============================================================================
def run_part_c(output_df, prefix):
    """Extract the deduplicated accession list and write it to a file"""
    accs = []
    for acc in output_df['Accession']:
        n = normalize_accession(acc)
        if re.match(r'^GC[FA]_\d+', n) and n not in accs:
            accs.append(n)
    acc_file = f'{prefix}_accessions.txt'
    with open(acc_file, 'w') as f:
        f.write('\n'.join(accs) + '\n')
    print(f"[Part C] Extracted {len(accs)} accessions, saved to: {acc_file}")
    return accs, acc_file


# ==============================================================================
# Part D: Download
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
            return None, "Parent directory not found (404)"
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
        return None, f"No subdirectory starting with {acc}"
    except Exception as e:
        return None, f"Error: {e}"


def list_dir_files(dir_url, timeout=30):
    try:
        resp = requests.get(dir_url + '/', timeout=timeout)
        if resp.status_code == 404:
            return None, "Directory not found (404)"
        resp.raise_for_status()
        files = [f for f in re.findall(r'href="([^"]+)"', resp.text)
                 if f not in ('../', './') and not f.endswith('/')]
        return files, None
    except Exception as e:
        return None, f"Error: {e}"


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
                raise IOError(f"File incomplete: {os.path.getsize(filepath)}/{total}")
            return True, None
        except Exception as e:
            if attempt < retries:
                time.sleep(3 * attempt)
            else:
                return False, str(e)


def download_with_python(url_file_pairs, jobs=8):
    print(f"\n[download] Python native mode ({jobs} concurrent threads)")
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
                    print(f"  [{i}/{len(futures)}] [success] {fname} "
                          f"({os.path.getsize(fp)/(1024*1024):.1f} MB)")
                else:
                    print(f"  [{i}/{len(futures)}] [failed] {fname} - {err}")
                    failed.append((url, fp))
            except Exception as e:
                print(f"  [{i}/{len(futures)}] [failed] {fname} - {e}")
                failed.append((url, fp))
    return failed


def download_with_aria2c(url_list, out_dir, jobs=6, threads=16):
    aria2_path = shutil.which('aria2c')
    if not aria2_path:
        print("[WARN] aria2c not found, falling back to native Python download."
              "(install: conda install -c conda-forge aria2)")
        return None
    input_file = os.path.join(out_dir, 'aria2_input.txt')
    with open(input_file, 'w') as f:
        for url, fname in url_list:
            f.write(f"{url}\n  out={fname}\n  dir={out_dir}\n")
    print(f"\n[download] aria2c mode ({jobs} concurrent x {threads} threads)")
    result = subprocess.run([
        aria2_path, '-j', str(jobs), '-x', str(threads), '-s', str(threads),
        '-c', '-m', '10', '--retry-wait=5', '--console-log-level=notice',
        '--summary-interval=10', '-i', input_file,
    ])
    return result.returncode == 0


# ==============================================================================
# Part E: Rename to {genus}_{species}_{strain}_{accession}.fna
# ==============================================================================
def sanitize(s):
    """Clean illegal characters in file names: spaces/slashes/semicolons etc. -> underscores"""
    s = str(s).strip()
    s = re.sub(r'\s+', '_', s)
    s = re.sub(r'[^\w.\-]', '_', s)
    s = re.sub(r'_+', '_', s).strip('_')
    return s if s else 'NA'


def build_target_name(entry, ext='fna'):
    """Generate genus_species_strain_accession.extension"""
    genus = sanitize(strip_rank_prefix(entry['Genus'])) \
        if entry['Genus'] not in ('-', '') else 'NA'
    species = sanitize(strip_rank_prefix(entry['Species_Name'])) \
        if entry['Species_Name'] not in ('-', '') else 'NA'
    strain_raw = entry['Strain_ID']
    if strain_raw in ('-', '') or is_missing(strain_raw):
        strain = 'NA'
    else:
        # Strain ID may contain multiple entries (semicolon-separated); take only the first
        strain = sanitize(strain_raw.split(';')[0])
    acc = normalize_accession(entry['Accession'])
    return f"{genus}_{species}_{strain}_{acc}.{ext}"


def run_part_e(df, out_dir, keep_gz):
    """Rename downloaded {acc}.fna[.gz] to genus_species_strain_accession.fna[.gz]"""
    print(f"\n{'='*60}")
    print("[Part E] Renaming files")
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
            print(f"  [skip] {acc} - downloaded file not found")
            fail += 1
            continue

        target_ext = 'fna.gz' if (keep_gz and is_gz) else 'fna'
        target_name = build_target_name(entry, target_ext)
        # Name-collision protection (in theory accessions are unique)
        stem, ext2 = os.path.splitext(target_name)
        dup = 0
        while target_name in used_names:
            dup += 1
            target_name = f"{stem}_dup{dup}{ext2}"
        used_names.add(target_name)
        dst = os.path.join(out_dir, target_name)

        try:
            if is_gz and not keep_gz:
                # Decompress to the target name
                with gzip.open(src, 'rb') as f_in, open(dst, 'wb') as f_out:
                    shutil.copyfileobj(f_in, f_out)
                os.remove(src)
            else:
                shutil.move(src, dst)
            size_mb = os.path.getsize(dst) / (1024 * 1024)
            print(f"  [done] {acc} -> {target_name} ({size_mb:.1f} MB)")
            rename_log.append(f"{acc}\t{target_name}")
            success += 1
        except Exception as e:
            print(f"  [failed] {acc} - {e}")
            fail += 1

    log_file = os.path.join(out_dir, 'rename_log.tsv')
    with open(log_file, 'w') as f:
        f.write("Accession\tFinal_Name\n")
        f.write('\n'.join(rename_log) + '\n')
    print(f"\n  Renamed successfully {success}, failed/missing {fail}")
    print(f"  Mapping log: {log_file}")
    return success, fail


# ==============================================================================
# Main flow
# ==============================================================================
def main():
    parser = argparse.ArgumentParser(
        description="One-stop GTDB representative genome tool: extract -> NCBI completion (optional) -> download -> rename",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument('--taxa', type=str, required=True, nargs='+',
                        help='target taxa (ranks can be mixed), e.g.: --taxa f__Bacillaceae g__UBA1847')
    parser.add_argument('-i', '--input', type=str, required=True,
                        help='path to the GTDB metadata file (supports .tsv or .tsv.gz)')
    parser.add_argument('-o', '--output', type=str, default='./genomes',
                        help='download/output directory (default: ./genomes)')
    parser.add_argument('--prefix', type=str, default=None,
                        help='prefix for TSV/accession list files (default: taxon names)')
    # NCBI completion related
    parser.add_argument('--email', type=str, default=None,
                        help='NCBI contact email; when provided, isolation-source completion is enabled automatically')
    parser.add_argument('--api_key', type=str, default=None,
                        help='NCBI API key (without a key, limited to 3 requests/second)')
    parser.add_argument('--skip-ncbi', action='store_true', help='skip NCBI completion')
    # Download related
    parser.add_argument('--no-download', action='store_true',
                        help='only generate the list and accession list, no download')
    parser.add_argument('--no-aria2c', action='store_true',
                        help='use native Python download instead of aria2c')
    parser.add_argument('--keep-gz', action='store_true',
                        help='keep .gz compressed files (still .fna.gz after renaming)')
    parser.add_argument('-j', '--jobs', type=int, default=6, help='concurrent downloads (default 6)')
    parser.add_argument('-t', '--threads', type=int, default=16,
                        help='aria2c threads per file (default 16)')
    args = parser.parse_args()

    # Validate taxon prefixes
    for t in args.taxa:
        if not t.startswith(GTDB_RANK_PREFIXES):
            print(f"Error: '{t}' lacks a GTDB rank prefix (e.g. f__/g__/o__).")
            sys.exit(1)

    prefix = args.prefix or '_'.join(strip_rank_prefix(t) for t in args.taxa)

    # ---------- Part A ----------
    print(f"\n{'='*60}")
    print("[Part A] Extracting GTDB representative species")
    print(f"{'='*60}")
    output_df, count = run_part_a(args)
    print(f"Found {count} representative species.")
    print(output_df['Taxon_Matched'].value_counts().to_string())

    # ---------- Part B (optional) ----------
    n_missing = output_df['Isolation_Source'].map(is_missing).sum()
    print(f"\nRecords with missing isolation source: {n_missing}/{count}")
    if args.skip_ncbi:
        print("NCBI completion skipped via --skip-ncbi.")
    elif args.email:
        params = {'tool': 'gtdb_taxa_download', 'email': args.email}
        if args.api_key:
            params['api_key'] = args.api_key
        sleep = 0.11 if args.api_key else 0.4
        output_df = run_ncbi_enrichment(output_df, params, sleep)
    elif n_missing:
        print("Note: there are missing records but no --email provided; skipping NCBI completion.")

    # Save the master table
    tsv_file = f'{prefix}_representatives.tsv'
    output_df.to_csv(tsv_file, sep='\t', index=False)
    print(f"\nRepresentative species list saved to: {tsv_file}")

    # ---------- Part C ----------
    accs, acc_file = run_part_c(output_df, prefix)
    if not accs:
        print("[ERROR] No valid accessions, exiting.")
        sys.exit(1)

    if args.no_download:
        print("\nExiting via --no-download; no download performed.")
        return

    # ---------- Part D: Download ----------
    os.makedirs(args.output, exist_ok=True)
    print(f"\n{'='*60}")
    print("[Part D] Resolving NCBI paths and downloading")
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
            print(f"  [{i}/{count}] [failed] {acc} - {err}")
            not_found.append(acc)
            continue
        files, err = list_dir_files(dir_url)
        if files is None:
            print(f"  [{i}/{count}] [failed] {acc} - {err}")
            not_found.append(acc)
            continue
        fna_file = next((f for f in files if re.search(r'_genomic\.fna\.gz$', f)), None)
        if fna_file is None:
            print(f"  [{i}/{count}] [WARN] {acc} - no *_genomic.fna.gz found")
            not_found.append(acc)
            continue
        download_list.append((f"{dir_url}/{fna_file}", f"{acc}.fna.gz", entry))
        print(f"  [{i}/{count}] [success] {acc}")

    if not_found:
        nf_file = os.path.join(args.output, 'not_found.txt')
        with open(nf_file, 'w') as f:
            f.write('\n'.join(not_found) + '\n')
        print(f"\nNot-found list saved to: {nf_file}")

    if not download_list:
        print("[ERROR] No downloadable files")
        sys.exit(1)

    if not args.no_aria2c and shutil.which('aria2c'):
        url_list = [(url, fname) for url, fname, _ in download_list]
        download_with_aria2c(url_list, args.output, jobs=args.jobs, threads=args.threads)
    else:
        pairs = [(url, os.path.join(args.output, fname)) for url, fname, _ in download_list]
        download_with_python(pairs, jobs=args.jobs)

    # ---------- Part E: Rename ----------
    # Rename only rows that were actually downloaded successfully
    ok_mask = output_df['Accession'].map(
        lambda a: os.path.exists(os.path.join(args.output,
                                              normalize_accession(a) + '.fna.gz')))
    df_ok = output_df[ok_mask]
    success, fail = run_part_e(df_ok, args.output, keep_gz=args.keep_gz)

    # ---------- Summary ----------
    print(f"\n{'='*60}")
    print("Summary report")
    print(f"{'='*60}")
    print(f" Queried taxa: {', '.join(args.taxa)}")
    print(f" Total representative species:   {count}")
    print(f" Not found on NCBI:  {len(not_found)}")
    print(f" Downloaded:       {len(download_list)}")
    print(f" Renamed successfully:   {success}")
    print(f" Rename failures:   {fail}")
    print(f" Output directory:     {args.output}")
    print(f" List file:     {tsv_file}")
    print(f" accession list: {acc_file}")
    print(f"{'='*60}")


if __name__ == '__main__':
    main()
