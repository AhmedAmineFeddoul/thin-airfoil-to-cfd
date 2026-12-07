@echo off
rem ---------------------------------------------------------------------------
rem  Runs a restart-chain sweep: every case listed in the text file, in order.
rem  Each case folder has config.cfg (restart from the file in restart_from.txt)
rem  and config_cold.cfg (freestream start). The restart config is used when the
rem  neighbour's restart file exists; if that run fails, the case is rerun cold.
rem  Finished cases (DONE marker) are skipped if the list is run again.
rem  Usage: double-click RUN_SWEEPS_L3.bat, or RUN_SWEEP_CASES.bat cases_sweeps_L3.txt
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
if "%LIST%"=="" set "LIST=cases_sweeps_L3.txt"
set /a THREADS=%NUMBER_OF_PROCESSORS%/2
if %THREADS% LSS 1 set THREADS=1
echo Using %THREADS% threads (one per physical core). Case list: %LIST%
for /f "usebackq eol=# tokens=*" %%c in ("%LIST%") do (
  if exist "%%c\DONE" (
    echo [skip] %%c already done
  ) else (
    pushd "%%c"
    set "SRC="
    if exist restart_from.txt set /p SRC=<restart_from.txt
    set "CFG=config_cold.cfg"
    if defined SRC if exist "!SRC!" set "CFG=config.cfg"
    echo [run ] %%c   !CFG!   started !date! !time!
    echo started !date! !time! !CFG! > status.txt
    "%SU2%" -t !THREADS! !CFG! > log.txt 2>&1
    set "RC=!errorlevel!"
    echo exit !RC! !date! !time! >> status.txt
    if not "!RC!"=="0" if "!CFG!"=="config.cfg" (
      echo [cold] %%c   restart run failed, rerunning from freestream
      echo cold-retry started !date! !time! >> status.txt
      "%SU2%" -t !THREADS! config_cold.cfg > log_cold.txt 2>&1
      echo exit_cold !errorlevel! !date! !time! >> status.txt
    )
    type nul > DONE
    popd
    echo [done] %%c   finished !date! !time!
  )
)
echo All cases in %LIST% finished.
pause
