@echo off
setlocal
set "BF_INTERPRETER="
cd /d "%~dp0"
echo BioFinder - checking Python 3.10 or later...
if defined BIOFINDER_PYTHON call :check "%BIOFINDER_PYTHON%"
if not defined BF_INTERPRETER call :check "C:\msys64\ucrt64\bin\python.exe"
for /f "delims=" %%P in ('where.exe python.exe 2^>nul ^| findstr.exe /i /v "WindowsApps"') do if not defined BF_INTERPRETER call :check "%%P"
for /d %%D in ("%LocalAppData%\Programs\Python\Python3*" "%LocalAppData%\Python\pythoncore-*" "%USERPROFILE%\anaconda3" "%USERPROFILE%\miniconda3") do if not defined BF_INTERPRETER call :check "%%~fD\python.exe"
if not defined BF_INTERPRETER (
 echo Python not found. Set BIOFINDER_PYTHON to the full path of python.exe.
 pause
 exit /b 1
)
echo Starting with "%BF_INTERPRETER%"
"%BF_INTERPRETER%" -u app.py
if errorlevel 1 pause
exit /b
:check
if not exist "%~1" exit /b
"%~1" -c "import sys,http.server;sys.exit(sys.version_info < (3,10))" >nul 2>&1
if not errorlevel 1 set "BF_INTERPRETER=%~1"
exit /b
