"""统一日志：控制台 + 文件双写，`--verbose` / `--quiet` 两级开关。

对应 R 版散落在各模块的 `say()` / `message()` 输出约定。

设计要点
--------
* 控制台走 `rich`（与 CLI 表格同一套渲染），文件走纯文本，便于 grep 与工单附日志；
* 幂等：重复调用 `setup_logging()` 不会叠加 handler（避免 CLI 里二次配置导致日志翻倍）；
* 库代码只 `get_logger(__name__)`，**不自己配置 handler**，配置权归入口（CLI/GUI）。
"""

from __future__ import annotations

import logging as _logging
from datetime import datetime
from pathlib import Path

from rich.console import Console
from rich.logging import RichHandler

_CONFIGURED = False
_ROOT_NAME = "panvariome"

_LEVELS = {
    "DEBUG": _logging.DEBUG,
    "INFO": _logging.INFO,
    "WARNING": _logging.WARNING,
    "ERROR": _logging.ERROR,
    "CRITICAL": _logging.CRITICAL,
}


def setup_logging(
    level: str = "INFO",
    log_file: str | Path | None = None,
    *,
    quiet: bool = False,
    verbose: bool = False,
    force: bool = False,
) -> _logging.Logger:
    """配置根 logger。`quiet` / `verbose` 优先级高于 `level`。

    Parameters
    ----------
    level:
        日志级别名（DEBUG/INFO/WARNING/ERROR/CRITICAL）。
    log_file:
        需要文件日志时给出路径；父目录不存在会自动创建。
    quiet:
        只保留 ERROR 及以上（CLI `--quiet`）。
    verbose:
        打开 DEBUG（CLI `--verbose`）。
    force:
        重新配置（测试或 GUI 切换日志文件时用）。
    """
    global _CONFIGURED
    root = _logging.getLogger(_ROOT_NAME)

    if _CONFIGURED and not force:
        return root

    root.handlers.clear()
    root.propagate = False

    if quiet:
        lvl = _logging.ERROR
    elif verbose:
        lvl = _logging.DEBUG
    else:
        lvl = _LEVELS.get(str(level).upper(), _logging.INFO)
    root.setLevel(lvl)

    console = Console(stderr=True, legacy_windows=False)
    rich_handler = RichHandler(
        console=console,
        show_path=bool(verbose),
        show_time=True,
        rich_tracebacks=False,
        markup=False,
    )
    rich_handler.setLevel(lvl)
    rich_handler.setFormatter(_logging.Formatter("%(message)s"))
    root.addHandler(rich_handler)

    if log_file is not None:
        path = Path(log_file)
        path.parent.mkdir(parents=True, exist_ok=True)
        file_handler = _logging.FileHandler(path, encoding="utf-8")
        file_handler.setLevel(lvl)
        file_handler.setFormatter(_logging.Formatter(
            "%(asctime)s %(levelname)-7s %(name)s: %(message)s",
            datefmt="%Y-%m-%d %H:%M:%S",
        ))
        root.addHandler(file_handler)

    _CONFIGURED = True
    return root


def default_log_file(log_dir: str | Path) -> Path:
    """按日期生成日志文件名：`logs/panvariome-20261118.log`。"""
    return Path(log_dir) / f"panvariome-{datetime.now():%Y%m%d}.log"


def get_logger(name: str | None = None) -> _logging.Logger:
    """取子 logger；未配置时也能用（默认 WARNING，不输出噪音）。"""
    if not name or name == _ROOT_NAME:
        return _logging.getLogger(_ROOT_NAME)
    if name.startswith(f"{_ROOT_NAME}."):
        return _logging.getLogger(name)
    return _logging.getLogger(f"{_ROOT_NAME}.{name}")


def is_configured() -> bool:
    return _CONFIGURED


def underscore_reset() -> None:
    """仅供测试：清空配置状态与 handler。"""
    global _CONFIGURED
    root = _logging.getLogger(_ROOT_NAME)
    for handler in list(root.handlers):
        root.removeHandler(handler)
        handler.close()
    _CONFIGURED = False


__all__ = ["setup_logging", "get_logger", "default_log_file", "is_configured"]
