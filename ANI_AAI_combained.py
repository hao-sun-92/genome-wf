#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ANI_AAI_combined_xlsx.py
Automatically scans a folder for all ANI / AAI Upper Matrix files,
pairs them by prefix, and outputs a .xlsx file — two rows per cell:
the first row shows ANI, the second row shows AAI (displayed with text wrapping).

Dependency: pip install openpyxl
"""

import os
import re
import glob
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill


def read_upper(path):
    """Read an upper-triangular matrix, auto-fill symmetric values, skip empty fields and invalid characters"""
    with open(path) as f:
        lines = [l.rstrip('\n') for l in f if l.strip()]

    header = lines[0].lstrip('#').split('\t')
    names = [h.strip() for h in header[1:] if h.strip()]

    matrix = {}
    for line in lines[1:]:
        parts = [p.strip() for p in line.split('\t')]
        row_name = parts[0]
        if not row_name:
            continue
        for j, val in enumerate(parts[1:]):
            val = val.strip(';,')
            if not val:
                continue
            try:
                v = float(val)
            except ValueError:
                v = float(val.replace(',', '.'))
            matrix[(row_name, names[j])] = v
            matrix[(names[j], row_name)] = v
    return names, matrix


def find_pairs(folder):
    ani_files = glob.glob(os.path.join(folder, '*ANI*pper*.tsv'))
    aai_files = glob.glob(os.path.join(folder, '*AAI*pper*.tsv'))

    def get_prefix(path):
        base = os.path.basename(path)
        key = re.sub(r'(?i)[_ ]?(ani|aai)[_ ]?upper[_ ]?matrix', '', base)
        return os.path.splitext(key)[0].strip('_ .')

    ani_map = {get_prefix(f): f for f in ani_files}
    aai_map = {get_prefix(f): f for f in aai_files}
    return [(p, ani_map[p], aai_map[p]) for p in sorted(set(ani_map) & set(aai_map))]


def merge_pair(prefix, ani_path, aai_path):
    ani_names, ani = read_upper(ani_path)
    aai_names, aai = read_upper(aai_path)
    names = ani_names

    wb = Workbook()
    ws = wb.active
    ws.title = 'ANI_AAI'

    # ---------- Styles ----------
    wrap = Alignment(wrapText=True, horizontal='center', vertical='center')
    bold = Font(bold=True)
    header_fill = PatternFill('solid', fgColor='D9E1F2')

    # ---------- Header ----------
    ws.cell(row=1, column=1, value='Genome').font = bold
    ws.cell(row=1, column=1).fill = header_fill
    ws.cell(row=1, column=1).alignment = wrap
    for j, n in enumerate(names, start=2):
        c = ws.cell(row=1, column=j, value=n)
        c.font = bold
        c.fill = header_fill
        c.alignment = wrap

    # ---------- Data ----------
    for i, n1 in enumerate(names, start=2):
        c = ws.cell(row=i, column=1, value=n1)
        c.font = bold
        c.fill = header_fill
        c.alignment = wrap

        for j, n2 in enumerate(names, start=2):
            if n1 == n2:
                text = '100.00\n100.00'
            else:
                a = ani.get((n1, n2))
                b = aai.get((n1, n2))
                text = (f'{a:.2f}\n{b:.2f}' if a is not None and b is not None
                        else 'NA\nNA')
            cell = ws.cell(row=i, column=j, value=text)
            cell.alignment = wrap          # Key: wrap text within the cell

    # ---------- Column widths / row heights ----------
    ws.column_dimensions['A'].width = 12
    for j in range(2, len(names) + 2):
        col = ws.cell(row=1, column=j).column_letter
        ws.column_dimensions[col].width = 9
    for i in range(2, len(names) + 2):
        ws.row_dimensions[i].height = 28

    out_path = os.path.join(os.path.dirname(ani_path),
                            f'{prefix}_Merged_ANI_AAI.xlsx')
    wb.save(out_path)
    print(f'[OK] {prefix}: {len(names)} genomes -> {out_path}')


if __name__ == '__main__':
    folder = '.'
    pairs = find_pairs(folder)
    if not pairs:
        print('No pairable ANI/AAI files found. Please check the file naming.')
    else:
        print(f'Found {len(pairs)} group(s) of ANI+AAI files in total:')
        for prefix, _, _ in pairs:
            print(f'  - {prefix}')
        print('-' * 60)
        for prefix, ani_f, aai_f in pairs:
            merge_pair(prefix, ani_f, aai_f)
