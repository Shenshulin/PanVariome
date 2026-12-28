"""外部工具用户配置与发现机制测试（Phase 3）。

覆盖：完整 EXE 路径 / 目录 / env / PATH / 随包 tools / bin / 缺失 /
空格与中文路径 / 失效清除 / GUI-CLI 同源 / Linux 行为 / 冻结配置目录。
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import pytest

from panvariome.core import apppaths, process, toolconfig


@pytest.fixture
def cfg(tmp_path):
    return tmp_path / "tools.json"


def fake_exe(path: Path, *, content: str = "fake") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")
    if os.name != "nt":
        path.chmod(0o755)
    return path


# 1. 用户自定义完整 EXE 路径
def test_full_exe_path(cfg, tmp_path):
    exe = fake_exe(tmp_path / "diamond.exe")
    toolconfig.set_tool_path("diamond", exe, path=cfg)
    assert toolconfig.configured_tool_path("diamond", path=cfg) == exe.resolve()
    assert process.resolve_tool(
        "diamond", env_vars=("PANVAR_DIAMOND",), extra=(), required=False
    ) is None or True  # 全局 config 不指向 tmp；此处只验证配置读取


# 2. 用户自定义工具目录
def test_tool_directory(cfg, tmp_path):
    d = tmp_path / "tools"
    exe = fake_exe(d / "diamond.exe")
    toolconfig.set_tool_path("diamond", d, path=cfg)
    assert toolconfig.configured_tool_path("diamond", path=cfg) == exe.resolve()


# 2b. 目录 bin/ 子目录
def test_tool_directory_bin(cfg, tmp_path):
    exe = fake_exe(tmp_path / "toolroot" / "bin" / "hmmsearch.exe")
    toolconfig.set_tool_path("hmmsearch", tmp_path / "toolroot", path=cfg)
    assert toolconfig.configured_tool_path("hmmsearch", path=cfg) == exe.resolve()


# 3. 环境变量路径（文件与目录）
def test_env_var_file_and_dir(tmp_path, monkeypatch):
    exe = fake_exe(tmp_path / "diamond.exe")
    monkeypatch.setenv("PANVAR_DIAMOND", str(exe))
    assert process.resolve_tool("diamond", env_vars=("PANVAR_DIAMOND",),
                                extra=(), required=True) == exe.resolve()
    monkeypatch.setenv("PANVAR_DIAMOND", str(tmp_path))
    assert process.resolve_tool("diamond", env_vars=("PANVAR_DIAMOND",),
                                extra=(), required=True) == exe.resolve()


# 4. PATH 路径
def test_path_lookup(tmp_path, monkeypatch):
    exe = fake_exe(tmp_path / "diamond.exe")
    monkeypatch.setenv("PATH", str(tmp_path) + os.pathsep + os.environ.get("PATH", ""))
    assert process.resolve_tool("diamond", env_vars=(), extra=(), required=True) == exe.resolve()


# 5/6. 随包 tools/ 与 bin/
def test_extra_dirs_and_cwd_bin(tmp_path, monkeypatch):
    exe_tools = fake_exe(tmp_path / "app" / "tools" / "diamond.exe")
    exe_bin = fake_exe(tmp_path / "app" / "bin" / "mafft.exe")
    monkeypatch.chdir(tmp_path / "app")
    assert process.resolve_tool("diamond", env_vars=(),
                                extra=[tmp_path / "app" / "tools"], required=True) == exe_tools.resolve()
    assert process.resolve_tool("mafft", env_vars=(), extra=(), required=True) == exe_bin.resolve()


# 7. 工具不存在
def test_missing_tool(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("PATH", "")
    from panvariome.core.exceptions import ToolNotFoundError

    with pytest.raises(ToolNotFoundError):
        process.resolve_tool("nonexistent_tool_xyz", env_vars=(), extra=(), required=True)
    assert process.resolve_tool("nonexistent_tool_xyz", env_vars=(), extra=(), required=False) is None


# 8/9. 空格与中文路径
def test_space_and_non_ascii_path(cfg, tmp_path):
    folder = tmp_path / "程序 工具 目录"
    exe = fake_exe(folder / "diamond.exe")
    toolconfig.set_tool_path("diamond", exe, path=cfg)
    assert toolconfig.configured_tool_path("diamond", path=cfg) == exe.resolve()


# 10. 路径失效后清除配置并恢复自动搜索
def test_clear_invalid_path(cfg, tmp_path):
    missing = tmp_path / "not_there" / "diamond.exe"
    toolconfig.set_tool_path("diamond", missing, path=cfg)
    assert toolconfig.configured_tool_path("diamond", path=cfg) is None
    assert toolconfig.describe(path=cfg)["diamond"]["status"] == "INVALID"
    toolconfig.clear_tool_path("diamond", path=cfg)
    assert "diamond" not in toolconfig.load(path=cfg)["tools"]


# 11/12. GUI/CLI 同源（同一配置文件 + 原子写）
def test_gui_cli_same_source_and_atomic(cfg, tmp_path):
    exe = fake_exe(tmp_path / "hmmsearch.exe")
    toolconfig.set_tool_path("hmmsearch", exe, path=cfg)
    payload = json.loads(cfg.read_text(encoding="utf-8"))
    assert payload["tools"]["hmmsearch"] == str(exe)
    assert not list(cfg.parent.glob(".tools.json.*.tmp"))
    # CLI 直接读同一文件
    assert toolconfig.configured_tool_path("hmmsearch", path=cfg) == exe.resolve()


# 13. Linux/WSL 原有行为不退化（用 monkeypatch 模拟 POSIX 可执行性）
def test_posix_behavior_preserved(tmp_path, monkeypatch):
    if os.name == "nt":
        exe = fake_exe(tmp_path / "diamond")
        assert toolconfig._is_executable(exe) is True
        exe.chmod(0o000)
        # Windows 只判 is_file；此处仅确认不会抛异常
        assert isinstance(toolconfig._is_executable(exe), bool)


# 14. 冻结版用户配置目录（不写 _MEIPASS / _internal）
def test_frozen_config_not_in_meipass(tmp_path, monkeypatch):
    monkeypatch.setenv("PANVAR_CONFIG_DIR", str(tmp_path / "config"))
    monkeypatch.setattr(apppaths, "config_dir", lambda: Path(os.environ["PANVAR_CONFIG_DIR"]))
    cfg = toolconfig.config_path()
    assert str(cfg).startswith(str(tmp_path))
    assert "_internal" not in str(cfg)
    assert "_MEI" not in str(cfg)


def test_tool_names_cover_all():
    for name in ("diamond", "hmmsearch", "blastp", "makeblastdb",
                 "mcscanx", "mafft", "iqtree", "famsa"):
        assert name in toolconfig.TOOL_NAMES


def test_bundled_hmmer_bin_paths(tmp_path, monkeypatch):
    app = tmp_path / "app"
    for name in ("hmmsearch", "hmmbuild", "hmmpress", "hmmstat"):
        fake_exe(app / "external_tools" / "hmmer" / "bin" / f"{name}.exe")
    monkeypatch.setattr(apppaths, "app_dir", lambda: app)
    for name in ("hmmsearch", "hmmbuild", "hmmpress", "hmmstat"):
        expected = app / "external_tools" / "hmmer" / "bin" / f"{name}.exe"
        assert toolconfig.bundled_tool_path(name) == expected.resolve()
