@echo off
setlocal
set "WSL_SCRIPT="
for /f "delims=" %%I in ('wsl.exe -- wslpath -a "%~dp0MonitorCurRun.sh"') do set "WSL_SCRIPT=%%I"
if not defined WSL_SCRIPT (
    echo Could not resolve MonitorCurRun.sh in WSL.
    exit /b 1
)
wsl.exe -- bash "%WSL_SCRIPT%"
exit /b %ERRORLEVEL%
