# install.bat — create all genome_wf conda environments in one step (Windows)
# Usage: install.bat            (create all environments)
#        install.bat genome_wf  (create only the specified environment)
@echo off
setlocal enabledelayedexpansion

where mamba >nul 2>nul
if %errorlevel%==0 (set CONDA=mamba) else (set CONDA=conda)
set SCRIPT_DIR=%~dp0

set ENVS=genome_wf genome_ov genome_egg genome_rgi genome_antismash
if not "%~1"=="" set ENVS=%~1

echo Using package manager: %CONDA%
for %%E in (%ENVS%) do (
    set YML=%SCRIPT_DIR%envs\%%E.yml
    if not exist "!YML!" (
        echo ✖ Environment definition file not found: !YML!
        exit /b 1
    )
    %CONDA% env list | findstr /B /C:"%%E " >nul
    if !errorlevel!==0 (
        echo ⊘ Environment %%E already exists, skipping
    ) else (
        echo → Creating environment %%E ...
        %CONDA% env create -f "!YML!"
        if errorlevel 1 ( echo ✖ Environment %%E failed to create & exit /b 1 )
        echo ✔ Environment %%E created
    )
)

echo.
echo All environments ready. Running self-check:
echo   python setup/check_install.py
