"""外部工具用户配置（GUI 与 CLI 共用）。

配置文件：`%APPDATA%/PanVariome/tools.json`（可用 `PANVAR_CONFIG_DIR` 覆盖），
与 `gui.json` 分开，避免 GUI 状态耦合；CLI 也能直接读取同一份配置。

设计要点：
* 每次调用重新解析路径，不缓存 —— `PANVAR_CONFIG_DIR` 可在运行时改变，
  缓存会在测试与冻结环境里读到错误的目录（gui.json 曾踩过同样的坑）。
* 同一个键既接受**完整可执行文件**，也接受**工具所在目录**；目录时自动
  拼 `<dir>/<name>` 与 `<dir>/bin/<name>`，Windows 补 `.exe`。
* 只校验存在性与可执行性（Windows 只判 is_file，POSIX 加 X_OK），
  不做版本判断 —— 版本由各 integrations 的 status() 负责。
* 不写 `sys._MEIPASS` / `_internal`：配置目录永远是用户可写位置。
"""

from __future__ import annotations

import json
import os
import tempfile
from pathlib import Path
from typing import Any, Mapping

from . import apppaths

__all__ = [
    "TOOL_NAMES", "config_path", "load", "configured_tool_path",
    "bundled_tool_path", "set_tool_path", "clear_tool_path", "describe",
]

#: 允许配置的工具名（小写规范化键）。与 integrations / doctor 对齐。
TOOL_NAMES: tuple[str, ...] = (
    "diamond", "blastp", "makeblastdb", "hmmsearch", "hmmbuild", "hmmpress",
    "hmmstat", "mcscanx", "mafft", "iqtree", "iqtree2", "famsa",
    "syri", "orthofinder",
)

_SCHEMA = "panhomo-tools/1"


def config_path() -> Path:
    return apppaths.config_dir() / "tools.json"


def _normalize_name(name: str) -> str:
    return str(name or "").strip().lower()


def load(*, path: Path | str | None = None) -> dict[str, Any]:
    """读取配置；文件不存在/损坏时返回空配置，不抛异常。"""
    target = Path(path) if path else config_path()
    if not target.is_file():
        return {"schema": _SCHEMA, "tools": {}}
    try:
        # 容忍用户用记事本/PowerShell 编辑时写入的 UTF-8 BOM
        payload = json.loads(target.read_text(encoding="utf-8-sig"))
    except Exception:  # noqa: BLE001
        return {"schema": _SCHEMA, "tools": {}}
    if not isinstance(payload, Mapping):
        return {"schema": _SCHEMA, "tools": {}}
    tools = payload.get("tools") or {}
    if not isinstance(tools, Mapping):
        tools = {}
    return {"schema": _SCHEMA, "tools": dict(tools)}


def _is_executable(path: Path) -> bool:
    if not path.is_file():
        return False
    if os.name == "nt":
        return True
    return os.access(path, os.X_OK)


def configured_tool_path(name: str, *, path: Path | str | None = None) -> Path | None:
    """返回用户配置的完整可执行文件路径；无效配置返回 None。

    优先级：配置值作为完整文件 → 配置目录下的 `<name>` / `bin/<name>`。
    Windows 自动补 `.exe`。
    """
    key = _normalize_name(name)
    if not key:
        return None
    raw = str(load(path=path)["tools"].get(key) or "").strip()
    if not raw:
        return None
    raw_path = Path(raw).expanduser()
    variants = [raw_path]
    if os.name == "nt" and raw_path.suffix.lower() != ".exe":
        variants.append(Path(str(raw_path) + ".exe"))
    for candidate in variants:
        if _is_executable(candidate):
            return candidate.resolve()
    # 目录：拼 name 与 bin/name
    for base in variants:
        if not base.is_dir():
            continue
        for child in (base / key, base / "bin" / key):
            candidates = [child]
            if os.name == "nt" and child.suffix.lower() != ".exe":
                candidates.append(Path(str(child) + ".exe"))
            for candidate in candidates:
                if _is_executable(candidate):
                    return candidate.resolve()
    return None


def bundled_tool_path(name: str) -> Path | None:
    """返回软件随包分发的工具可执行文件。

    目录：
    * `app_dir()/external_tools/diamond/diamond.exe`
    * `app_dir()/external_tools/hmmer/bin/<tool>.exe`
    * `app_dir()/external_tools/mcscanx/*.exe`

    * 冻结版：`app_dir()` = EXE 所在目录，因此指向分发目录；
    * 开发版：`app_dir()` = 工程根；目录不存在时返回 None，
      仍走 PATH / 兼容目录，不影响开发态。

    HMMER 3.4 的 hmmsearch/hmmbuild/hmmpress/hmmstat 随包分发。
    """
    key = _normalize_name(name)
    bundled = {
        "diamond": ("diamond", "diamond.exe"),
        "hmmsearch": ("hmmer/bin", "hmmsearch.exe"),
        "hmmbuild": ("hmmer/bin", "hmmbuild.exe"),
        "hmmpress": ("hmmer/bin", "hmmpress.exe"),
        "hmmstat": ("hmmer/bin", "hmmstat.exe"),
        "mcscanx": ("mcscanx", "MCScanX.exe"),
        "duplicate_gene_classifier": ("mcscanx", "duplicate_gene_classifier.exe"),
    }
    if key not in bundled:
        return None
    subdir, exe_name = bundled[key]
    candidate = apppaths.app_dir() / "external_tools" / subdir / (
        exe_name if os.name == "nt" else Path(exe_name).stem)
    return candidate.resolve() if _is_executable(candidate) else None


def _atomic_write_json(target: Path, payload: Mapping[str, Any]) -> Path:
    target.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=f".{target.name}.", suffix=".tmp",
                                    dir=str(target.parent))
    tmp = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            json.dump(payload, fh, ensure_ascii=False, indent=2, sort_keys=True)
            fh.write("\n")
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, target)
    except Exception:  # noqa: BLE001
        tmp.unlink(missing_ok=True)
        raise
    return target


def set_tool_path(name: str, value: Path | str, *, path: Path | str | None = None) -> Path:
    """保存一个工具路径（完整文件或目录）；空串等价于清除。"""
    key = _normalize_name(name)
    if not key or key not in TOOL_NAMES:
        raise ValueError(f"不支持的工具名：{name!r}")
    text = str(value or "").strip()
    payload = load(path=path)
    if text:
        payload["tools"][key] = text
    else:
        payload["tools"].pop(key, None)
    target = Path(path) if path else config_path()
    return _atomic_write_json(target, payload)


def clear_tool_path(name: str, *, path: Path | str | None = None) -> Path:
    return set_tool_path(name, "", path=path)


def describe(*, path: Path | str | None = None) -> dict[str, dict[str, str]]:
    """给 GUI/CLI 展示：每个配置工具的原始值与解析后的可执行路径。"""
    payload = load(path=path)
    result: dict[str, dict[str, str]] = {}
    for key in TOOL_NAMES:
        raw = str(payload["tools"].get(key) or "").strip()
        if not raw:
            continue
        resolved = configured_tool_path(key, path=path)
        result[key] = {
            "configured": raw,
            "resolved": str(resolved) if resolved else "",
            "status": "OK" if resolved else "INVALID",
        }
    return result
