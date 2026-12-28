"""定位/检查冻结 OrthoFinder Windows Runtime 并构造 OG-only 命令。

本模块不修改 Runtime，不复制 DIAMOND，不调用系统 Python / Conda / WSL。
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
from dataclasses import dataclass
from pathlib import Path

from .orthofinder_exceptions import OutputPathError, RuntimeNotFoundError, RuntimeVersionError
from .orthofinder_models import OrthofinderRunRequest, RuntimeVersions

__all__ = [
    "RuntimeInfo", "default_runtime_root", "locate_runtime", "build_command",
    "build_environment", "collect_versions",
]

_PROJECT_ROOT = Path(__file__).resolve().parents[3]
DEV_RUNTIME_ROOT = _PROJECT_ROOT / "dev" / "orthofinder_windows" / "runtime"
DEFAULT_RUNTIME_ROOT = DEV_RUNTIME_ROOT


def default_runtime_root() -> Path:
    """冻结版优先使用 exe 旁随包分发的 OrthoFinder Runtime。"""
    from ..core import apppaths

    if apppaths.is_frozen():
        bundled = apppaths.app_dir() / "external_tools" / "orthofinder" / "runtime"
        if bundled.is_dir():
            return bundled
    return DEV_RUNTIME_ROOT
EXPECTED_DIAMOND_SHA256 = (
    "2b12bb41afcec428b6a86f747d0ea43046b0c8879cd72df2a2b342699d627a2e"
)


@dataclass(frozen=True, slots=True)
class RuntimeInfo:
    root: Path
    python_exe: Path
    launcher: Path
    of_entry: Path
    of_source: Path
    mcl_exe: Path
    mcl_dll: Path
    diamond_exe: Path
    manifest_path: Path
    manifest: dict[str, object]


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _require(path: Path, label: str) -> Path:
    if not path.is_file():
        raise RuntimeNotFoundError(f"{label} 不存在：{path}")
    return path


def locate_runtime(runtime_root: str | Path | None = None) -> RuntimeInfo:
    """检查冻结 Runtime 的必需文件、DIAMOND SHA256 与 MCL DLL。"""
    root = Path(runtime_root) if runtime_root is not None else default_runtime_root()
    manifest_path = _require(root / "runtime_manifest.json", "Runtime manifest")
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise RuntimeVersionError(f"Runtime manifest 无法解析：{manifest_path}（{exc}）") from exc

    python = _require(root / "python" / "python.exe", "Runtime Python")
    launcher = _require(root / "bin" / "run_orthofinder.py", "Runtime 启动入口")
    entry = _require(root / "bin" / "of_entry.py", "Runtime freeze_support 入口")
    source = _require(root / "orthofinder" / "orthofinder.py", "OrthoFinder 源码入口")

    mcl = _require(root / "bin" / "mcl" / "mcl.exe", "MCL")
    dll = _require(root / "bin" / "mcl" / "libwinpthread-1.dll", "MCL 运行库")

    # 优先使用随 exe 分发的 DIAMOND（app_dir/external_tools/diamond）；
    # manifest 里记录的是历史构建机路径，不能作为唯一依据。
    from ..core import toolconfig

    bundled = toolconfig.bundled_tool_path("diamond")
    if bundled is None or not bundled.is_file():
        # 开发态：app_dir() 是工程根，随包工具在 release 目录里；
        # 冻结态：app_dir() 是 EXE 目录，上面的 bundled 已能命中。
        from ..core import apppaths

        release_exe = (apppaths.app_dir() / "release" / "B1_MultiFamily_Release"
                       / "PanVariome" / "external_tools" / "diamond" / "diamond.exe")
        if release_exe.is_file():
            bundled = release_exe
    if bundled is not None and bundled.is_file():
        diamond = bundled
    else:
        raise RuntimeNotFoundError(
            f"DIAMOND 不存在：随包路径 {bundled or '（无）'}；"
            "请使用随 exe 分发的 external_tools/diamond")
    actual = _sha256(diamond)
    expected = str(manifest.get("diamond", {}).get("sha256", ""))
    if actual != EXPECTED_DIAMOND_SHA256 or (expected and actual != expected):
        raise RuntimeVersionError(
            f"DIAMOND SHA256 与 Phase 0.4 基线不一致：{actual}（路径 {diamond}）")

    return RuntimeInfo(root, python, launcher, entry, source, mcl, dll, diamond,
                       manifest_path, manifest)


def _check_output_path(request: OrthofinderRunRequest) -> None:
    out = request.output_dir
    if " " in str(out):
        raise OutputPathError(f"冻结 Runtime 不支持含空格的输出目录：{out}")
    if out.exists():
        raise OutputPathError(f"输出目录必须不存在，拒绝覆盖：{out}")
    if not out.parent.is_dir():
        raise OutputPathError(f"输出目录父目录不存在：{out.parent}")
    if " " in request.run_name or "/" in request.run_name or "\\" in request.run_name:
        raise OutputPathError(f"运行名称不能包含空格或路径分隔符：{request.run_name!r}")
    if request.threads < 1:
        raise OutputPathError(f"线程数必须 >= 1：{request.threads}")


def build_command(request: OrthofinderRunRequest, runtime: RuntimeInfo) -> list[str]:
    """构造 subprocess 参数列表；不做 shell 字符串拼接。"""
    _check_output_path(request)
    staging = Path(request.staging_dir)
    if not staging.is_dir():
        raise OutputPathError(f"staging 目录不存在：{staging}")
    if not any(staging.glob("*.fa")):
        raise OutputPathError(f"staging 目录没有 FASTA：{staging}")

    return [
        str(runtime.python_exe), str(runtime.launcher),
        "-f", str(staging),
        "-S", "diamond",
        "-og",
        "-t", str(request.threads),
        "-n", request.run_name,
        "-o", str(request.output_dir),
        *request.extra_args,
    ]


def build_environment(runtime: RuntimeInfo) -> dict[str, str]:
    """只保留系统目录与冻结工具目录，清除用户 Python 环境污染。"""
    if os.name == "nt":
        paths = [str(runtime.diamond_exe.parent), str(runtime.mcl_exe.parent),
                 r"C:\Windows\System32", r"C:\Windows"]
    else:  # 仅为测试/审计保留；正式目标为 Windows
        paths = [str(runtime.diamond_exe.parent), str(runtime.mcl_exe.parent),
                 "/usr/bin", "/bin"]
    env = {
        "PATH": os.pathsep.join(paths),
        "SystemRoot": os.environ.get("SystemRoot", r"C:\Windows"),
        "PYTHONIOENCODING": "utf-8",
        "PYTHONDONTWRITEBYTECODE": "1",
    }
    for key in ("TMP", "TEMP"):
        if os.environ.get(key):
            env[key] = os.environ[key]
    return env


def _probe(exe: Path, args: list[str], env: dict[str, str]) -> str:
    try:
        p = subprocess.run([str(exe), *args], capture_output=True, text=True,
                           errors="replace", timeout=20, env=env)
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise RuntimeVersionError(f"版本探测失败：{exe}（{exc}）") from exc
    text = (p.stdout or "") + (p.stderr or "")
    return " ".join(line.strip() for line in text.splitlines() if line.strip())


def collect_versions(runtime: RuntimeInfo) -> RuntimeVersions:
    """从 manifest + 实际可执行文件收集运行元数据。"""
    env = build_environment(runtime)
    of = runtime.manifest.get("orthofinder", {})
    wheels = {}
    for item in runtime.manifest.get("wheels", []):
        if isinstance(item, dict):
            wheels[str(item.get("name", "")).lower().replace("-", "_")] = str(item.get("version", ""))
    diamond_text = _probe(runtime.diamond_exe, ["version"], env)
    if "2.1.8" not in diamond_text:
        raise RuntimeVersionError(f"DIAMOND 版本不是 2.1.8：{diamond_text}")
    mcl_text = _probe(runtime.mcl_exe, ["--version"], env)
    return RuntimeVersions(
        python=_probe(runtime.python_exe, ["-V"], env),
        orthofinder=str(of.get("version", "")),
        orthofinder_commit=str(of.get("commit", "")),
        numpy=wheels.get("numpy", ""),
        scipy=wheels.get("scipy", ""),
        scikit_learn=wheels.get("scikit_learn", ""),
        biopython=wheels.get("biopython", ""),
        joblib=wheels.get("joblib", ""),
        threadpoolctl=wheels.get("threadpoolctl", ""),
        mcl=mcl_text,
        diamond=diamond_text,
        diamond_sha256=_sha256(runtime.diamond_exe),
    )
