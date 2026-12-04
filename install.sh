#!/usr/bin/env bash
# install.sh — 一键创建 genome_wf 全部 conda 环境
# 用法: bash install.sh            （创建全部环境）
#       bash install.sh genome_wf  （只创建指定环境）
# 优先使用 mamba 解析安装（比 conda 快 5-10 倍）；未安装时自动装进 base 环境
set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# ---------- 选择包管理器：mamba 优先，缺则自动安装 ----------
if command -v mamba >/dev/null 2>&1; then
    CONDA="mamba"
elif command -v conda >/dev/null 2>&1; then
    echo "未检测到 mamba，尝试自动安装到 base 环境（一次性，约 1 分钟）..."
    if conda install -n base -c conda-forge -y mamba >/dev/null 2>&1 \
       && command -v mamba >/dev/null 2>&1; then
        CONDA="mamba"
        echo "✔ mamba 安装成功"
    else
        CONDA="conda"
        echo "⚠ mamba 自动安装失败，回退到 conda（较慢）。建议手动执行后重跑本脚本："
        echo "  conda install -n base -c conda-forge mamba"
    fi
else
    echo "✖ 未找到 conda/mamba。请先安装 miniforge（自带 mamba）:"
    echo "  https://github.com/conda-forge/miniforge"
    exit 1
fi
echo "使用包管理器: $CONDA"
echo ""

ENVS=(genome_wf genome_ov genome_egg genome_rgi genome_antismash)
# 只创建指定环境（可选参数）
if [ -n "$1" ]; then ENVS=("$1"); fi

FAIL=0
for env in "${ENVS[@]}"; do
    yml="$SCRIPT_DIR/envs/${env}.yml"
    if [ ! -f "$yml" ]; then
        echo "✖ 未找到环境定义文件: $yml"; exit 1
    fi
    if $CONDA env list | grep -qE "^${env} +"; then
        echo "⊘ 环境 $env 已存在，跳过"
    else
        echo "→ 创建环境 $env ..."
        t0=$(date +%s)
        if $CONDA env create -f "$yml"; then
            t1=$(date +%s)
            echo "✔ 环境 $env 创建完成（用时 $(( (t1-t0)/60 )) 分 $(( (t1-t0)%60 )) 秒）"
        else
            echo "✖ 环境 $env 创建失败，继续处理其余环境"
            FAIL=1
        fi
    fi
done

echo ""
if [ "$FAIL" -eq 0 ]; then
    echo "全部环境就绪。运行自检:"
else
    echo "部分环境创建失败，修复网络/频道后重跑本脚本即可续建。自检命令:"
fi
echo "  conda run -n genome_wf python setup/check_install.py"
