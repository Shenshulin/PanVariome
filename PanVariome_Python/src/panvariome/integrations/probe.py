"""外部可执行文件的探测与版本读取（`doctor` 与后续工具链共用）。

R 源
----
* `R/og_local.R::.og_diamond_find()` —— DIAMOND 的候选路径顺序：
  `Sys.which("diamond")` → orthologr 缓存 → `./bin/diamond(.exe)` → `$OG_APP_DIR/bin/`
* `R/external_tools.R::.pv_*` —— 其它工具（syri / mafft / hmmer）的发现逻辑

这里只做「找得到 + 能报版本」这一层；真正的调用封装（提交、轮询、取消）属于
第二阶段，见 `docs/R_TO_PYTHON_MAPPING.md` 第 9、10 节。

为什么把候选顺序写死成常量：`./bin/` 这条是给「随包分发自带工具」用的，
worker 会 `setwd()` 到任务目录导致相对路径失效，R 版因此额外用 `OG_APP_DIR`
兜底。Python 版同样认这个环境变量，行为保持一致。
"""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path
from typing import Iterable, Sequence


def exe_name(name: str) -> str:
    """Windows 上补 `.exe`（R 用 `.og_diamond_exe_name()` 做同一件事）。"""
    return f"{name}.exe" if os.name == "nt" and not name.lower().endswith(".exe") else name


def locate(
    name: str,
    *,
    env_var: str | None = None,
    extra: Sequence[Path] | None = None,
) -> Path | None:
    """按「PATH → 环境变量指定目录 → 调用方补充的候选」找可执行文件。

    `env_var` 指向一个**目录**（不是文件），里面应能直接找到 `name`；
    例：`locate("diamond", env_var="OG_APP_DIR", extra=[Path.cwd() / "bin"])`
    会依次试 `$OG_APP_DIR/bin/diamond`、`./bin/diamond`，与 R 版一致。
    """
    found = shutil.which(name)
    if found:
        return Path(found)

    cand: list[Path] = []
    # 随包工具目录优先于 cwd/bin：「程序自带」比「当前目录碰巧有」更可信
    try:
        from panvariome.core import apppaths

        for d in apppaths.tools_dirs():
            cand.append(d / exe_name(name))
            cand.append(d / "bin" / exe_name(name))
    except Exception:  # noqa: BLE001 - 路径层异常不该让探测整体失败
        pass

    app_dir = os.environ.get(env_var or "", "") if env_var else ""
    if app_dir:
        cand.append(Path(app_dir) / "bin" / exe_name(name))
    for p in extra or ():
        p = Path(p)
        cand.append(p / exe_name(name) if p.is_dir() else p)
    cand.append(Path.cwd() / "bin" / exe_name(name))

    for p in cand:
        if p.is_file():
            return p
    return None


def version(path: Path | str) -> str | None:
    """跑一次 `--version` 取版本号；拿不到就返回 `None`（不抛异常）。"""
    exe = str(path)
    for flag in ("--version", "-version", "version"):
        try:
            out = subprocess.run(
                [exe, flag],
                capture_output=True, text=True, timeout=10, check=False,
            )
        except (OSError, subprocess.SubprocessError):
            continue
        text = (out.stdout or "") + (out.stderr or "")
        for line in text.splitlines():
            line = line.strip()
            if line:
                return line[:120]
    return None


def locate_all(names: Iterable[str]) -> dict[str, Path | None]:
    """一批工具一起找（`doctor` 用）。"""
    return {name: locate(name) for name in names}


__all__ = ["exe_name", "locate", "version", "locate_all"]
