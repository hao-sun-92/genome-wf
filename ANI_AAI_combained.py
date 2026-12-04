#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ANI_AAI_combined_xlsx.py
自动扫描文件夹中所有 ANI / AAI Upper Matrix 文件，
按前缀配对，输出 .xlsx——每个单元格内两行：
第一行 ANI，第二行 AAI（自动换行显示）。

依赖：pip install openpyxl
"""

import os
import re
import glob
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill


def read_upper(path):
    """读取上三角矩阵，自动补全对称值，跳过空字段和异常字符"""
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

    # ---------- 样式 ----------
    wrap = Alignment(wrapText=True, horizontal='center', vertical='center')
    bold = Font(bold=True)
    header_fill = PatternFill('solid', fgColor='D9E1F2')

    # ---------- 表头 ----------
    ws.cell(row=1, column=1, value='Genome').font = bold
    ws.cell(row=1, column=1).fill = header_fill
    ws.cell(row=1, column=1).alignment = wrap
    for j, n in enumerate(names, start=2):
        c = ws.cell(row=1, column=j, value=n)
        c.font = bold
        c.fill = header_fill
        c.alignment = wrap

    # ---------- 数据 ----------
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
            cell.alignment = wrap          # 关键：单元格内自动换行

    # ---------- 列宽 / 行高 ----------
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
        print('未找到可配对的 ANI/AAI 文件，请检查文件命名。')
    else:
        print(f'共找到 {len(pairs)} 组 ANI+AAI 文件：')
        for prefix, _, _ in pairs:
            print(f'  - {prefix}')
        print('-' * 60)
        for prefix, ani_f, aai_f in pairs:
            merge_pair(prefix, ani_f, aai_f)
