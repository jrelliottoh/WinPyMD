@echo off
setlocal
pushd "%~dp0" || exit /b 1
wsl.exe -- python3 -m winpygromacs.simsum %*
set "rc=%ERRORLEVEL%"
popd
exit /b %rc%
