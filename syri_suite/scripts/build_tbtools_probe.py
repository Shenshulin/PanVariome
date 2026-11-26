# -*- coding: utf-8 -*-
"""build_tbtools_probe.py -- 生成 / 安装 / 打包 TBtools P0 探测插件

为什么要有这个脚本
------------------
Windows 路径里的反斜杠在多层转义里非常容易被打成 "/"，而 cmd 对带 "/" 的程序
路径处理很差（for /d、if exist 都会静默失败）。所以这里所有路径都用
chr(92) 拼接，源码里不出现任何反斜杠字面量。

用法
----
    python scripts/build_tbtools_probe.py              # 只生成文件
    python scripts/build_tbtools_probe.py --install    # 生成并装进 .TBtools/.Plugin
    python scripts/build_tbtools_probe.py --zip        # 生成并打 dist/tbtools_probe_*.zip
    python scripts/build_tbtools_probe.py --all
"""

import io
import os
import shutil
import sys
import time
import zipfile

BS = chr(92)          # backslash
PLUGIN_NAME = "SYRI_Probe"

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(ROOT, "tbtools", "probe")
BIN = os.path.join(SRC, "bin")

TBTOOLS_HOME = os.path.join(os.path.expanduser("~"), ".TBtools")
PLUGIN_HOME = os.path.join(TBTOOLS_HOME, ".Plugin")
INSTALL_DIR = os.path.join(PLUGIN_HOME, PLUGIN_NAME)

# 已安装插件里的执行器样本（任何插件都带一份，内容不同但 Main-Class 相同）
JAR_NAME = "Plugin_BinaryPluginMaker.jar"


def win(*parts):
    return BS.join(parts)


BAT = r"""@echo off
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
if exist "%USERPROFILE%\@@TB@@\.Plugin\Rserver\bin\Rscript.exe" (
  set "RS=%USERPROFILE%\@@TB@@\.Plugin\Rserver\bin\Rscript.exe"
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
  for /d %%G in ("@@PF@@\R\R-*") do (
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
"""


def render_bat():
    """把占位符替换成真实路径。用 chr(92) 拼，避免任何转义层。"""
    tb = win("", ".TBtools")            # \.TBtools
    pf = win("C:", "Program Files")
    out = BAT.replace("@@TB@@", tb).replace("@@PF@@", pf)
    return out


def write_bat(path):
    text = render_bat()
    with io.open(path, "w", encoding="gbk", newline="\r\n") as f:
        f.write(text)
    # 自检：确保没有把反斜杠写成 "/"
    raw = io.open(path, "rb").read().decode("gbk")
    for ln in raw.splitlines():
        if "Program Files" in ln and "for /d" in ln:
            assert '"C:' + BS + 'Program Files' + BS + 'R' + BS + 'R-*"' in ln, ln
    return path


def write_config(path, exe_path):
    ## 列：Num / Arg / Type / Desc / Def.Val / StartX / EndX / StartY / EndY
    ## Arg=0 的元素（Note）不占命令行位置；其余按 1..n 顺序成为 %1..%n。
    ## 这套列与已安装的 MUMmer 插件逐列一致，是照实抄的，不要随手改。
    rows = [
        ("1", "0", "Note", "PanVariome - TBtools P0 probe", "10", "1", "2", "1", "1"),
        ("2", "1", "Text", "Working directory", ".", "1", "2", "2", "2"),
        ("3", "2", "Text", "Port (7800; 0 = auto)", "7800", "1", "2", "3", "3"),
        ("4", "3", "Text", "Open browser (1/0)", "1", "1", "2", "4", "4"),
        ("5", "4", "Text", "Launch mode (bg/fg)", "bg", "1", "2", "5", "5"),
    ]
    lines = ["#Exe" + chr(9) + exe_path]
    lines += [chr(9).join(r) for r in rows]
    with io.open(path, "w", encoding="utf-8", newline="\r\n") as f:
        f.write("\n".join(lines) + "\n")
    return path


def find_sample_jar():
    """从已安装插件里取一份 Plugin_BinaryPluginMaker.jar 作为执行器。"""
    local = os.path.join(SRC, JAR_NAME)
    if os.path.exists(local):
        return local
    if os.path.isdir(PLUGIN_HOME):
        for d in sorted(os.listdir(PLUGIN_HOME)):
            cand = os.path.join(PLUGIN_HOME, d, JAR_NAME)
            if os.path.exists(cand):
                return cand
    return None


def build():
    os.makedirs(BIN, exist_ok=True)
    os.makedirs(os.path.join(SRC, "lib"), exist_ok=True)

    write_bat(os.path.join(BIN, "run_probe.bat"))
    exe = win(INSTALL_DIR, "bin", "run_probe.bat")
    write_config(os.path.join(SRC, "GUI.config.txt"), exe)

    jar = find_sample_jar()
    if jar and os.path.abspath(jar) != os.path.abspath(os.path.join(SRC, JAR_NAME)):
        shutil.copy2(jar, os.path.join(SRC, JAR_NAME))

    print("built :", SRC)
    print("  bin/run_probe.bat   (GBK/CRLF)")
    print("  GUI.config.txt      (UTF-8/CRLF, #Exe -> %s)" % exe)
    print("  %s      %s" % (JAR_NAME, "copied" if jar else "MISSING (no sample found)"))
    return SRC


def install():
    if os.path.isdir(INSTALL_DIR):
        shutil.rmtree(INSTALL_DIR)
    shutil.copytree(SRC, INSTALL_DIR)
    print("installed to:", INSTALL_DIR)
    return INSTALL_DIR


def make_zip():
    os.makedirs(os.path.join(ROOT, "dist"), exist_ok=True)
    out = os.path.join(ROOT, "dist", "tbtools_probe_%s.zip" % time.strftime("%Y%m%d"))
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        for base, _dirs, files in os.walk(SRC):
            for fn in files:
                full = os.path.join(base, fn)
                rel = os.path.relpath(full, SRC).replace(os.sep, "/")
                z.write(full, PLUGIN_NAME + "/" + rel)
    print("zipped:", out, "(%.1f KB)" % (os.path.getsize(out) / 1024.0))
    return out


def main():
    build()
    args = sys.argv[1:]
    if "--install" in args or "--all" in args:
        install()
    if "--zip" in args or "--all" in args:
        make_zip()


if __name__ == "__main__":
    main()
