#!/usr/bin/env bash
# install.sh — 一键创建 genome_wf 全部 conda 环境
# 用法: bash install.sh            （创建全部环境）
#       bash install.sh genome_wf  （只创建指定环境）
set -e

CONDA="mamba"
command -v mamba >/dev/null 2>&1 || CONDA="conda"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

ENVS=(genome_wf genome_ov genome_egg genome_rgi genome_antismash)
# 只创建指定环境（可选参数）
if [ -n "$1" ]; then ENVS=("$1"); fi

echo "使用包管理器: $CONDA"
for env in "${ENVS[@]}"; do
    yml="$SCRIPT_DIR/envs/${env}.yml"
    if [ ! -f "$yml" ]; then
        echo "✖ 未找到环境定义文件: $yml"; exit 1
    fi
    if $CONDA env list | grep -qE "^${env} +"; then
        echo "⊘ 环境 $env 已存在，跳过"
    else
        echo "→ 创建环境 $env ..."
        $CONDA env create -f "$yml"
        echo "✔ 环境 $env 创建完成"
    fi
done

echo ""
echo "全部环境就绪。运行自检:"
echo "  python setup/check_install.py"
