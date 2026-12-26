@echo off
setlocal
chcp 65001 >nul
pushd "%~dp0"
if not exist "runtime\python.exe" goto missing
if not exist "app\launcher.py" goto missing
set "PYTHONHOME="
set "PYTHONPATH="
set "PYTHONSTARTUP="
set "OPENBLAS_NUM_THREADS=1"
set "MKL_NUM_THREADS=1"
set "OMP_NUM_THREADS=1"
"runtime\python.exe" -I -B -X utf8 -u "app\launcher.py" --verify
set "STATUS=%ERRORLEVEL%"
popd
if not "%STATUS%"=="0" pause
if "%STATUS%"=="0" pause
exit /b %STATUS%
:missing
echo Please extract the entire ZIP before opening CellTrace.
popd
pause
exit /b 1
