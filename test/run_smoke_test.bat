@echo off
REM ============================================================
REM run_smoke_test.bat - genome_wf Windows 冒烟测试 (需已装 conda 环境)
REM 用法:
REM   test\run_smoke_test.bat            quick 模式 (自检 + Step 1-3)
REM   test\run_smoke_test.bat full       full 模式 (+ OrthoFinder/建树)
REM ============================================================
setlocal enabledelayedexpansion
cd /d "%~dp0.."

set MODE=%1
if "%MODE%"=="" set MODE=quick
set GENOMES=test\tiny_dataset\genomes
set OUT=test\smoke_out
set PASS=0
set FAIL=0

echo ==================================================
echo   0/6 安装自检
echo ==================================================
python setup\check_install.py
if errorlevel 1 (
    echo ✖ 环境自检未通过
    exit /b 1
)

echo ==================================================
echo   1/6 生成合成基因组
echo ==================================================
if exist "%GENOMES%\SYN1.fna" (
    echo 已存在, 跳过
) else (
    python test\tiny_dataset\make_synthetic_genomes.py --outdir %GENOMES%
    if errorlevel 1 exit /b 1
)

echo ==================================================
echo   2/6 Step 1 质量评估
echo ==================================================
python genome_wf.py -i %GENOMES% -o %OUT% --only 1 --force
if errorlevel 1 (set /a FAIL+=1) else (set /a PASS+=1)

echo ==================================================
echo   3/6 Step 2 基因预测
echo ==================================================
python genome_wf.py -i %GENOMES% -o %OUT% --only 2
if errorlevel 1 (set /a FAIL+=1) else (set /a PASS+=1)

echo ==================================================
echo   4/6 Step 3 ANI/AAI
echo ==================================================
python genome_wf.py -i %GENOMES% -o %OUT% --only 3
if errorlevel 1 (set /a FAIL+=1) else (set /a PASS+=1)

echo ==================================================
echo   5/6 Step 4 EggNOG ^(需 EGGNOG_DB_DIR^)
echo ==================================================
if defined EGGNOG_DB_DIR (
    python genome_wf.py -i %GENOMES% -o %OUT% --only 4 --eggnog-db-dir "%EGGNOG_DB_DIR%"
    if errorlevel 1 (set /a FAIL+=1) else (set /a PASS+=1)
) else (
    echo 未设置 EGGNOG_DB_DIR, 跳过
)

if "%MODE%"=="full" (
    echo ==================================================
    echo   6/6 full 模式 Step 6-8
    echo ==================================================
    for %%s in (6 7 8) do (
        python genome_wf.py -i %GENOMES% -o %OUT% --only %%s --metadata test\tiny_dataset\metadata.csv --calibration-file test\tiny_dataset\calibration.tsv
        if errorlevel 1 (set /a FAIL+=1) else (set /a PASS+=1)
    )
) else (
    echo full 模式步骤跳过 ^(bash test/run_smoke_test.sh full 或本脚本带 full 参数^)
)

echo ==================================================
echo   冒烟测试汇总: 通过 %PASS% / 失败 %FAIL%
echo ==================================================
if %FAIL% gtr 0 exit /b 1
