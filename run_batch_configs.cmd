@echo off
setlocal
powershell.exe -NoProfile -ExecutionPolicy Bypass -STA -File "%~dp0run_batch_configs.ps1" %*
set "runCode=%errorlevel%"
echo.
pause
exit /b %runCode%
