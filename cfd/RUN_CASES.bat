@echo off
rem ---------------------------------------------------------------------------
rem  Runs every SU2 case listed in a text file, one after another.
rem  Usage: double-click RUN_GATE1.bat (or another RUN_*.bat), or from a prompt:
rem         RUN_CASES.bat cases_gate1.txt
rem  Each case folder gets log.txt, history.csv, surface_flow.csv, flow.vtu
rem  and a DONE marker; finished cases are skipped if the list is run again.
rem ---------------------------------------------------------------------------
setlocal enabledelayedexpansion
cd /d "%~dp0"
set "SU2=%~dp0..\bin\SU2_CFD.exe"
if not exist "%SU2%" (
  echo SU2_CFD.exe not found at %SU2%
  pause
  exit /b 1
)
set "LIST=%~1"
if "%LIST%"=="" set "LIST=cases_gate1.txt"
set /a THREADS=%NUMBER_OF_PROCESSORS%/2
if %THREADS% LSS 1 set THREADS=1
echo Using %THREADS% threads (one per physical core). Case list: %LIST%
for /f "usebackq eol=# tokens=*" %%c in ("%LIST%") do (
  if exist "%%c\DONE" (
    echo [skip] %%c already done
  ) else (
    echo [run ] %%c   started !date! !time!
    pushd "%%c"
    echo started !date! !time! > status.txt
    "%SU2%" -t !THREADS! config.cfg > log.txt 2>&1
    echo exit !errorlevel! !date! !time! >> status.txt
    type nul > DONE
    popd
    echo [done] %%c   finished !date! !time!
  )
)
echo All cases in %LIST% finished.
pause
