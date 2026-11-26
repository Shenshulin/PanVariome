@echo off
rem ============================================================================
rem  双击本文件即可启动 PanVariome（结构变异分析 + 泛基因组分析）
rem  默认地址 http://127.0.0.1:7800，会自动打开浏览器
rem  本文件必须存成 GBK：cmd 解析批处理时用的是系统代码页（中文 Windows = 936），
rem  存成 UTF-8 会把中文注释拆坏，整段命令都执行不了。
rem ============================================================================

set GB_PORT=7800
set GB_HOST=127.0.0.1
set GB_NO_BROWSER=0

cd /d "%~dp0"

rem ---- 找 Rscript，三层退让：
rem      1) PATH 里的（分发给别人时安装位置与版本都不确定）
rem      2) 开发机的默认安装路径
rem      3) 扫描 C://Program Files\R\R-*\bin\ 取一个
set "RSCRIPT="
for /f "delims=" %%D in ('where Rscript.exe 2^>nul') do (
  if not defined RSCRIPT set "RSCRIPT=%%D"
)
if not defined RSCRIPT if exist "C://Program Files//R//R-4.6.0//bin//Rscript.exe" set "RSCRIPT=C://Program Files\R\R-4.6.0\bin\Rscript.exe"
if not defined RSCRIPT (
  for /f "delims=" %%D in ('dir /b /o-n "C://Program Files//R//R-*//bin//Rscript.exe" 2^>nul') do (
    if not defined RSCRIPT set "RSCRIPT=%%D"
  )
)
if not defined RSCRIPT (
  echo [错误] 没有找到 Rscript.exe。
  echo        请先安装 R: https://cran.r-project.org/
  echo        并确保安装时勾选了「把 R 加入 PATH」，或装到 C://Program Files\R\
  pause
  exit /b 1
)

echo 正在启动 PanVariome ...
echo Rscript: %RSCRIPT%
echo 地址: http://%GB_HOST%:%GB_PORT%
echo 关闭本窗口即停止服务。
echo.

"%RSCRIPT%" run_app.R

echo.
echo 服务已停止。
pause
