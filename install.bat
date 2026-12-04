# install.bat — 一键创建 genome_wf 全部 conda 环境（Windows）
# 用法: install.bat            （创建全部环境）
#       install.bat genome_wf  （只创建指定环境）
@echo off
setlocal enabledelayedexpansion

where mamba >nul 2>nul
if %errorlevel%==0 (set CONDA=mamba) else (set CONDA=conda)
set SCRIPT_DIR=%~dp0

set ENVS=genome_wf genome_ov genome_egg genome_rgi genome_antismash
if not "%~1"=="" set ENVS=%~1

echo 使用包管理器: %CONDA%
for %%E in (%ENVS%) do (
    set YML=%SCRIPT_DIR%envs\%%E.yml
    if not exist "!YML!" (
        echo ✖ 未找到环境定义文件: !YML!
        exit /b 1
    )
    %CONDA% env list | findstr /B /C:"%%E " >nul
    if !errorlevel!==0 (
        echo ⊘ 环境 %%E 已存在，跳过
    ) else (
        echo → 创建环境 %%E ...
        %CONDA% env create -f "!YML!"
        if errorlevel 1 ( echo ✖ 环境 %%E 创建失败 & exit /b 1 )
        echo ✔ 环境 %%E 创建完成
    )
)

echo.
echo 全部环境就绪。运行自检:
echo   python setup/check_install.py
