"""IQ-TREE 可执行文件探测与建树 runner。

命令口径：``iqtree2 -s <msa> -m <model> -B <bootstrap> --prefix <prefix> -T <threads>``。
优先找 `iqtree2`，再找旧版 `iqtree`；两者都没有才抛 `ToolNotFoundError`。
建树输出 ``<prefix>.treefile`` 用 `integrations.newick` 解析，**只抽取拓扑事实**
供证据层记录，不自动给出 ortholog / paralog / homeolog 标签。
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

from panvariome.core import process
from panvariome.core.exceptions import ExternalToolError, ParseError, ToolNotFoundError

from .newick import TreeInfo, parse_newick

IQTREE_NAMES: tuple[str, ...] = ("iqtree2", "iqtree")
IQTREE_ENV = ("PANVAR_IQTREE2", "PANVAR_IQTREE", "IQTREE_BIN")
VERSION_FLAGS = ("--version",)
DEFAULT_SEARCH_DIRS: tuple[str, ...] = (
    r"C:/Program Files/TBtools/bin",
    r"D:/syri/tools/windows/iqtree/bin",
)


def _extra_dirs(extra: Sequence[Path | str] | None) -> list[Path | str]:
    dirs: list[Path | str] = list(extra or ())
    try:
        from panvariome.core import apppaths

        for d in apppaths.tools_dirs():
            dirs.extend([d, d / "iqtree" / "bin"] if "iqtree" in d.name else [d])
    except Exception:  # noqa: BLE001
        pass
    dirs.extend(d for d in DEFAULT_SEARCH_DIRS if Path(d).is_dir())
    return dirs


def locate_iqtree(*, required: bool = False,
                  extra: Sequence[Path | str] | None = None) -> Path | None:
    """先找 iqtree2，再找旧版 iqtree。"""
    searched: list[str] = []
    for name in IQTREE_NAMES:
        p = process.resolve_tool(
            name, env_vars=IQTREE_ENV, extra=_extra_dirs(extra), required=False)
        if p is not None:
            return p
        searched.append(name)
    if required:
        raise ToolNotFoundError("iqtree2 / iqtree", searched=searched,
                                env_vars=IQTREE_ENV)
    return None


def locate() -> Path | None:
    return locate_iqtree(required=False)


def version() -> str | None:
    p = locate()
    return None if p is None else process.capture_version(p, flags=VERSION_FLAGS)


def version_info(*, extra: Sequence[Path | str] | None = None) -> dict[str, str | None]:
    p = locate_iqtree(required=False, extra=extra)
    return {"iqtree": None if p is None else process.capture_version(p, flags=VERSION_FLAGS)}


def status(*, extra: Sequence[Path | str] | None = None) -> dict[str, object]:
    p = locate_iqtree(required=False, extra=extra)
    return {
        "name": "iqtree",
        "found": p is not None,
        "path": None if p is None else str(p),
        "version": None if p is None else process.capture_version(p, flags=VERSION_FLAGS),
    }


def version_flags(exe: Path) -> dict[str, str]:
    """IQ-TREE 1.x 与 2.x 的参数名不同，按版本行选，不能写死一套。

    1.x：`-b <n>` / `-pre <prefix>` / `-nt <n>`；
    2.x：`-B <n>` / `--prefix <prefix>` / `-T <n>`。
    探测不到版本时按 2.x 处理（新安装默认版本）。
    """
    line = process.capture_version(exe, flags=VERSION_FLAGS) or ""
    m = re.search(r"version\s+(\d+)", line, flags=re.IGNORECASE)
    major = int(m.group(1)) if m else 2
    if major >= 2:
        return {"bootstrap": "-B", "prefix": "--prefix", "threads": "-T",
                "major": str(major)}
    return {"bootstrap": "-b", "prefix": "-pre", "threads": "-nt",
            "major": str(major)}


@dataclass
class TreeRun:
    """一次成功建树的可核对摘要。"""

    tree_file: Path
    prefix: Path
    tree: TreeInfo
    seconds: float
    returncode: int
    log_path: Path | None
    params: dict[str, object]


def tree_file(prefix: Path | str) -> Path:
    return Path(str(prefix) + ".treefile")


def run_tree(
    msa: Path | str,
    prefix: Path | str,
    *,
    model: str = "MFP",
    bootstrap: int = 1000,
    threads: int = 2,
    log_path: Path | None = None,
    timeout: float | None = None,
    extra: Sequence[Path | str] | None = None,
) -> TreeRun:
    """用 IQ-TREE 建树并解析 ``<prefix>.treefile``。

    `bootstrap<=0` 时不加 `-B`（例如已有 SH-aLRT 口径的场景）；
    支持值缺失时证据层写 `support: null`，不填 100 冒充。
    """
    src = Path(msa)
    if not src.is_file() or not src.stat().st_size:
        raise ExternalToolError(f"比对 FASTA 不存在或为空：{src}")
    exe = locate_iqtree(required=True, extra=extra)
    assert exe is not None
    pre = Path(prefix)
    pre.parent.mkdir(parents=True, exist_ok=True)
    out = tree_file(pre)
    flags = version_flags(exe)
    cmd: list[str | Path] = [exe, "-s", src, "-m", model]
    if bootstrap > 0:
        cmd += [flags["bootstrap"], str(int(bootstrap))]
    cmd += [flags["prefix"], pre, flags["threads"], str(max(1, threads))]
    params: dict[str, object] = {
        "program": Path(exe).name, "iqtree_major": flags["major"],
        "model": model, "bootstrap": bootstrap, "threads": threads, "msa": str(src),
    }
    res = process.run(cmd, timeout=timeout or process.DEFAULT_TIMEOUT,
                      log_path=log_path, check=False)
    if not res.ok:
        raise ExternalToolError("IQ-TREE 建树失败", cmd=res.cmd,
                                returncode=res.returncode, stderr_tail=res.stderr_tail)
    if not out.is_file():
        raise ExternalToolError("IQ-TREE 返回 0 但没有写出 .treefile",
                                cmd=res.cmd, returncode=res.returncode,
                                stderr_tail=res.stderr_tail)
    try:
        text = out.read_text(encoding="utf-8", errors="replace")
        tree = parse_newick(text)
    except (OSError, ParseError) as exc:
        raise ParseError(f"IQ-TREE 树文件无法解析：{out}（{exc}）") from exc
    return TreeRun(tree_file=out, prefix=pre, tree=tree, seconds=res.seconds,
                   returncode=res.returncode, log_path=res.log_path, params=params)


__all__ = [
    "IQTREE_NAMES", "IQTREE_ENV", "VERSION_FLAGS", "DEFAULT_SEARCH_DIRS",
    "locate_iqtree", "locate", "version", "version_info", "status", "version_flags",
    "TreeRun", "tree_file", "run_tree", "parse_newick",
]
