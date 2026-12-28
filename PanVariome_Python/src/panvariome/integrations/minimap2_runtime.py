"""minimap2 随包 Runtime 定位与最小调用服务（Phase 1A）。

只从安装目录定位 EXE，不做 PATH 回退；所有调用使用参数列表。
"""
from __future__ import annotations

import hashlib
import os
import subprocess
from pathlib import Path
from typing import Any, Sequence

from ..core import apppaths
from ..core.exceptions import PanVariomeError

__all__ = [
    "Minimap2Info", "locate_minimap2", "verify_minimap2",
    "get_minimap2_version", "build_minimap2_command",
    "run_minimap2_version_check",
]

EXPECTED_MINIMAP2_SHA256 = (
    "637bbc4b788cb4432f81ccc76573e990a3983f5eb8c4fb1cb7f29bd028a1c961"
)
EXPECTED_MINIMAP2_VERSION = "2.31-r1302"
_RELATIVE_EXE = Path("external_tools") / "minimap2" / "bin" / "minimap2.exe"


class Minimap2Info:
    """定位结果的轻量容器。"""

    __slots__ = ("exe", "root", "sha256", "version")

    def __init__(self, exe: Path, root: Path, sha256: str = "", version: str = ""):
        self.exe = exe
        self.root = root
        self.sha256 = sha256
        self.version = version

    def as_dict(self) -> dict[str, Any]:
        return {"exe": str(self.exe), "root": str(self.root),
                "sha256": self.sha256, "version": self.version}


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _root(root: str | Path | None) -> Path:
    return Path(root).expanduser().resolve() if root is not None else apppaths.app_dir()


def locate_minimap2(root: str | Path | None = None) -> Path:
    """返回随包 minimap2.exe；绝不回退到系统 PATH。"""
    base = _root(root)
    exe = base / _RELATIVE_EXE
    if not exe.is_file():
        raise PanVariomeError(
            f"随包 minimap2 不存在：{exe}；请检查安装目录的 external_tools/minimap2")
    return exe


def verify_minimap2(root: str | Path | None = None,
                    *, exe: str | Path | None = None) -> Minimap2Info:
    """校验 EXE 是否为 Phase 0-D 验证过的二进制。"""
    path = Path(exe).resolve() if exe is not None else locate_minimap2(root)
    actual = _sha256(path)
    if actual != EXPECTED_MINIMAP2_SHA256:
        raise PanVariomeError(
            f"minimap2 SHA256 不匹配：期望 {EXPECTED_MINIMAP2_SHA256}，实际 {actual}；"
            f"路径 {path}")
    return Minimap2Info(path, _root(root), sha256=actual)


def _minimal_env() -> dict[str, str]:
    """只保留系统目录，确保不依赖 MSYS2 / Conda / 用户 PATH。"""
    return {
        "SystemRoot": os.environ.get("SystemRoot", r"C:/Windows"),
        "PATH": r"C:/Windows/System32;C:/Windows",
        "PYTHONDONTWRITEBYTECODE": "1",
    }


def get_minimap2_version(root: str | Path | None = None,
                         *, exe: str | Path | None = None) -> str:
    info = verify_minimap2(root, exe=exe)
    try:
        result = subprocess.run(
            [str(info.exe), "--version"], capture_output=True, text=True,
            errors="replace", timeout=20, env=_minimal_env(), check=False)
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise PanVariomeError(f"minimap2 --version 执行失败：{exc}") from exc
    version = (result.stdout or "").strip().splitlines()
    if result.returncode != 0 or not version:
        raise PanVariomeError(
            f"minimap2 --version 失败（退出码 {result.returncode}）："
            f"{(result.stderr or '').strip()[:300]}")
    return version[0].strip()


def build_minimap2_command(
    reference: str | Path,
    query: str | Path,
    output: str | Path,
    *,
    preset: str = "asm5",
    threads: int = 1,
    sam: bool = False,
    eqx: bool = True,
    cs: str | None = "long",
    root: str | Path | None = None,
) -> list[str]:
    """构造参数列表（不经过 shell），路径支持中文、空格与反斜杠。"""
    info = verify_minimap2(root)
    ref, qry, out = Path(reference), Path(query), Path(output)
    for label, path in (("Reference FASTA", ref), ("Query FASTA", qry),
                        ("Output", out)):
        if not str(path).strip():
            raise PanVariomeError(f"{label} 不能为空")
    if not ref.is_file():
        raise PanVariomeError(f"Reference FASTA 不存在：{ref}")
    if not qry.is_file():
        raise PanVariomeError(f"Query FASTA 不存在：{qry}")
    if int(threads) < 1:
        raise PanVariomeError("threads 必须 >= 1")
    name = str(preset).strip()
    if not name:
        raise PanVariomeError("preset 不能为空")

    cmd: list[str] = [str(info.exe)]
    if sam:
        cmd.append("-a")
    else:
        cmd.append("-c")
    cmd.extend(["-x", name, "-t", str(int(threads))])
    if eqx:
        cmd.append("--eqx")
    if cs:
        cmd.append(f"--cs={cs}")
    cmd.extend(["-o", str(out), str(ref), str(qry)])
    return cmd


def run_minimap2_version_check(root: str | Path | None = None) -> dict[str, Any]:
    """Runtime 自检：定位 → SHA256 → --version。"""
    try:
        info = verify_minimap2(root)
        version = get_minimap2_version(root, exe=info.exe)
        ok = version == EXPECTED_MINIMAP2_VERSION
        return {
            "ok": ok,
            "exe": str(info.exe),
            "sha256": info.sha256,
            "version": version,
            "expected_version": EXPECTED_MINIMAP2_VERSION,
            "error": "" if ok else f"版本不匹配：{version}",
        }
    except Exception as exc:  # noqa: BLE001 - 自检要返回失败原因
        return {"ok": False, "exe": "", "sha256": "", "version": "",
                "expected_version": EXPECTED_MINIMAP2_VERSION,
                "error": f"{type(exc).__name__}: {exc}"}
