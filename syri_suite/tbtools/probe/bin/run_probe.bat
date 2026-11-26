@echo off
rem ===========================================================================
rem  run_probe.bat  --  TBtools plugin entry (P0 probe)
rem  Keep GBK + CRLF: cmd parses batch files with the OEM code page.
rem  TBtools passes %1=workdir %2=port %3=open_browser, in element order.
rem ===========================================================================
setlocal enabledelayedexpansion

set "APPDIR=%~dp0"
set "WORKDIR=%~1"
set "PORT=%~2"
set "OPENBR=%~3"
set "MODE=%~4"
if "%WORKDIR%"=="" set "WORKDIR=."
if "%PORT%"=="" set "PORT=7800"
if "%OPENBR%"=="" set "OPENBR=1"
if "%MODE%"=="" set "MODE=bg"

rem ---- make the user library visible even when LOCALAPPDATA is missing ----
rem  When TBtools is launched from a stripped environment, R falls back to a
rem  bogus R_LIBS_USER like "/R/win-library/4.6" and every user package
rem  disappears. Rebuild it from LOCALAPPDATA (or USERPROFILE) instead.
if not defined LOCALAPPDATA set "LOCALAPPDATA=%USERPROFILE%\AppData\Local"
if not defined R_LIBS (
  for /d %%V in ("%LOCALAPPDATA%\R\win-library\*") do set "R_LIBS=%%~fV"
)

rem ---- locate Rscript: TBtools Rserver first, then PATH, then Program Files ----
set "RS="
set "RSNOTE="
if exist "%USERPROFILE%\\.TBtools\.Plugin\Rserver\bin\Rscript.exe" (
  set "RS=%USERPROFILE%\\.TBtools\.Plugin\Rserver\bin\Rscript.exe"
  set "RSNOTE=Rserver"
)
if not defined RS (
  for /f "delims=" %%D in ('where Rscript.exe 2^>nul') do (
    if not defined RS (
      set "RS=%%D"
      set "RSNOTE=PATH"
    )
  )
)
if not defined RS (
  for /d %%G in ("C:\Program Files\R\R-*") do (
    if exist "%%~fG\bin\Rscript.exe" (
      set "RS=%%~fG\bin\Rscript.exe"
      set "RSNOTE=ProgramFiles"
    )
  )
)

if not defined RS (
  echo [ERROR] Rscript.exe not found.
  echo         Install the TBtools Rserver plugin, or install R for Windows.
  exit /b 1
)

echo Rscript source : !RSNOTE!
echo Rscript        : !RS!
echo workdir        : %WORKDIR%
echo port           : %PORT%
echo open browser   : %OPENBR%
echo launch mode    : %MODE%
echo.

"!RS!" "%APPDIR%probe.R" "%WORKDIR%" "%PORT%" "%OPENBR%" "%MODE%"
set "RC=%ERRORLEVEL%"
echo.
echo launcher exit code: %RC%
exit /b %RC%
