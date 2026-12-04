@echo off
REM ============================================================
REM run_smoke_test.bat - genome_wf Windows smoke test (conda environments required)
REM Usage:
REM   test\run_smoke_test.bat            quick mode (self-check + Step 1-3)
REM   test\run_smoke_test.bat full       full mode (+ OrthoFinder/tree inference)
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
echo   0/6 Install self-check
echo ==================================================
python setup\check_install.py
if errorlevel 1 (
    echo ✖ Environment self-check failed
    exit /b 1
)

echo ==================================================
echo   1/6 Generate synthetic genomes
echo ==================================================
if exist "%GENOMES%\SYN1.fna" (
    echo Already exists, skipping
) else (
    python test\tiny_dataset\make_synthetic_genomes.py --outdir %GENOMES%
    if errorlevel 1 exit /b 1
)

echo ==================================================
echo   2/6 Step 1 quality assessment
echo ==================================================
python genome_wf.py -i %GENOMES% -o %OUT% --only 1 --force
if errorlevel 1 (set /a FAIL+=1) else (set /a PASS+=1)

echo ==================================================
echo   3/6 Step 2 gene prediction
echo ==================================================
python genome_wf.py -i %GENOMES% -o %OUT% --only 2
if errorlevel 1 (set /a FAIL+=1) else (set /a PASS+=1)

echo ==================================================
echo   4/6 Step 3 ANI/AAI
echo ==================================================
python genome_wf.py -i %GENOMES% -o %OUT% --only 3
if errorlevel 1 (set /a FAIL+=1) else (set /a PASS+=1)

echo ==================================================
echo   5/6 Step 4 EggNOG ^(EGGNOG_DB_DIR required^)
echo ==================================================
if defined EGGNOG_DB_DIR (
    python genome_wf.py -i %GENOMES% -o %OUT% --only 4 --eggnog-db-dir "%EGGNOG_DB_DIR%"
    if errorlevel 1 (set /a FAIL+=1) else (set /a PASS+=1)
) else (
    echo EGGNOG_DB_DIR not set, skipping
)

if "%MODE%"=="full" (
    echo ==================================================
    echo   6/6 full mode Step 6-8
    echo ==================================================
    for %%s in (6 7 8) do (
        python genome_wf.py -i %GENOMES% -o %OUT% --only %%s --metadata test\tiny_dataset\metadata.csv --calibration-file test\tiny_dataset\calibration.tsv
        if errorlevel 1 (set /a FAIL+=1) else (set /a PASS+=1)
    )
) else (
    echo full mode step skipped ^(bash test/run_smoke_test.sh full, or run this script with the full argument^)
)

echo ==================================================
echo   Smoke test summary: passed %PASS% / failed %FAIL%
echo ==================================================
if %FAIL% gtr 0 exit /b 1
