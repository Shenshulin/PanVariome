"""内置 DIAMOND 发现与优先级测试（Phase 4.2）。"""

from __future__ import annotations

import os
from pathlib import Path

import pytest

from panvariome.core import apppaths, process, toolconfig


def _fake_exe(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("fake diamond", encoding="utf-8")
    if os.name != "nt":
        path.chmod(0o755)
    return path


def test_bundled_paths_diamond_and_hmmsearch(tmp_path, monkeypatch):
    dmnd = _fake_exe(tmp_path / "external_tools" / "diamond" / "diamond.exe")
    hmm = _fake_exe(tmp_path / "external_tools" / "hmmer" / "hmmsearch.exe")
    monkeypatch.setattr(apppaths, "app_dir", lambda: tmp_path)
    assert toolconfig.bundled_tool_path("diamond") == dmnd.resolve()
    assert toolconfig.bundled_tool_path("hmmsearch") == hmm.resolve()
    assert toolconfig.bundled_tool_path("hmmscan") is None
    assert toolconfig.bundled_tool_path("blastp") is None


def test_priority_user_config_over_bundled(tmp_path, monkeypatch):
    bundled = _fake_exe(tmp_path / "app" / "external_tools" / "diamond" / "diamond.exe")
    user_exe = _fake_exe(tmp_path / "user_diamond.exe")
    cfg = tmp_path / "tools.json"
    monkeypatch.setattr(apppaths, "app_dir", lambda: tmp_path / "app")
    toolconfig.set_tool_path("diamond", user_exe, path=cfg)
    monkeypatch.setattr(toolconfig, "config_path", lambda: cfg)
    assert process.resolve_tool("diamond", env_vars=(), extra=(), required=False) == user_exe.resolve()


def test_priority_env_over_bundled(tmp_path, monkeypatch):
    bundled = _fake_exe(tmp_path / "app" / "external_tools" / "diamond" / "diamond.exe")
    env_exe = _fake_exe(tmp_path / "env_diamond.exe")
    monkeypatch.setattr(apppaths, "app_dir", lambda: tmp_path / "app")
    monkeypatch.setenv("PANVAR_BUNDLED_TEST", str(env_exe))
    assert process.resolve_tool("diamond", env_vars=("PANVAR_BUNDLED_TEST",),
                                extra=(), required=False) == env_exe.resolve()


def test_priority_bundled_over_path(tmp_path, monkeypatch):
    bundled = _fake_exe(tmp_path / "app" / "external_tools" / "diamond" / "diamond.exe")
    path_dir = tmp_path / "onpath"
    path_exe = _fake_exe(path_dir / ("diamond.exe" if os.name == "nt" else "diamond"))
    monkeypatch.setattr(apppaths, "app_dir", lambda: tmp_path / "app")
    monkeypatch.setenv("PATH", str(path_dir) + os.pathsep + os.environ.get("PATH", ""))
    assert process.resolve_tool("diamond", env_vars=(), extra=(), required=False) == bundled.resolve()


def test_bundled_missing_falls_to_path(tmp_path, monkeypatch):
    path_dir = tmp_path / "onpath"
    path_exe = _fake_exe(path_dir / ("diamond.exe" if os.name == "nt" else "diamond"))
    monkeypatch.setattr(apppaths, "app_dir", lambda: tmp_path / "app")  # 无 external_tools
    monkeypatch.setenv("PATH", str(path_dir) + os.pathsep + os.environ.get("PATH", ""))
    assert process.resolve_tool("diamond", env_vars=(), extra=(), required=False) == path_exe.resolve()


def test_hmmsearch_bundled_over_path(tmp_path, monkeypatch):
    bundled = _fake_exe(tmp_path / "app" / "external_tools" / "hmmer" / "hmmsearch.exe")
    path_dir = tmp_path / "onpath"
    path_exe = _fake_exe(path_dir / ("hmmsearch.exe" if os.name == "nt" else "hmmsearch"))
    monkeypatch.setattr(apppaths, "app_dir", lambda: tmp_path / "app")
    monkeypatch.setenv("PATH", str(path_dir) + os.pathsep + os.environ.get("PATH", ""))
    assert process.resolve_tool("hmmsearch", env_vars=(), extra=(), required=False) == bundled.resolve()
