"""应用路径层测试：开发 / ONEDIR / ONEFILE 三种形态与可写性。

打包后最常见的两类事故都靠这层拦住：
1. 往只读资源目录写东西（ONEFILE 下还在临时目录里，退出即丢）；
2. 用 `__file__` 拼相对路径，打包后层级变了导致资源找不到。
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import pytest

from panvariome.core import apppaths


# =============================================================================
# 形态判定
# =============================================================================
def test_dev_mode_defaults(monkeypatch):
    monkeypatch.delenv("PANVAR_RESOURCE_DIR", raising=False)
    monkeypatch.delattr(sys, "frozen", raising=False)
    assert apppaths.is_frozen() is False
    assert apppaths.is_onefile() is False
    # 开发形态：资源根 = 工程根 = app_dir
    assert apppaths.resource_root() == apppaths.app_dir()


def test_frozen_onedir(monkeypatch, tmp_path):
    """ONEDIR：有 frozen、无 _MEIPASS，资源就在 exe 旁边。"""
    monkeypatch.delattr(sys, "_MEIPASS", raising=False)
    monkeypatch.setattr(sys, "frozen", True, raising=False)
    monkeypatch.setattr(sys, "executable", str(tmp_path / "PanVariome.exe"))
    assert apppaths.is_frozen() is True
    assert apppaths.is_onefile() is False
    assert apppaths.app_dir() == tmp_path
    assert apppaths.resource_root() == tmp_path


def test_frozen_onedir_with_internal_meipass(monkeypatch, tmp_path):
    """PyInstaller 6 的 ONEDIR 也设 _MEIPASS（指向 _internal），必须判成「非单文件」。

    这是实测踩到的：设置页把 ONEDIR 显示成了「打包（单文件）」。
    """
    exe_dir = tmp_path / "PanVariome"
    internal = exe_dir / "_internal"
    internal.mkdir(parents=True)
    monkeypatch.setattr(sys, "frozen", True, raising=False)
    monkeypatch.setattr(sys, "_MEIPASS", str(internal), raising=False)
    monkeypatch.setattr(sys, "executable", str(exe_dir / "PanVariome.exe"))

    assert apppaths.is_frozen() is True
    assert apppaths.is_onefile() is False
    assert apppaths.resource_root() == internal
    assert apppaths.app_dir() == exe_dir


def test_frozen_onefile(monkeypatch, tmp_path):
    """ONEFILE：资源在 _MEIPASS，但 app_dir 仍是 exe 所在目录（工具在那儿找）。"""
    meipass = tmp_path / "tmp_extract"      # 不在 exe 目录下 → 单文件
    exe_dir = tmp_path / "installed"
    meipass.mkdir()
    exe_dir.mkdir()
    monkeypatch.setattr(sys, "frozen", True, raising=False)
    monkeypatch.setattr(sys, "_MEIPASS", str(meipass), raising=False)
    monkeypatch.setattr(sys, "executable", str(exe_dir / "PanVariome.exe"))

    assert apppaths.is_onefile() is True
    assert apppaths.resource_root() == meipass
    assert apppaths.app_dir() == exe_dir
    assert apppaths.resource_root() != apppaths.app_dir()


def test_resource_dir_env_override(monkeypatch, tmp_path):
    monkeypatch.setenv("PANVAR_RESOURCE_DIR", str(tmp_path))
    assert apppaths.resource_root() == tmp_path.resolve()


# =============================================================================
# 用户目录
# =============================================================================
def test_config_and_data_are_separate(monkeypatch, tmp_path):
    """配置走漫游目录，数据/日志走本地目录 —— 两者不能是同一个。"""
    monkeypatch.setenv("PANVAR_CONFIG_DIR", str(tmp_path / "cfg"))
    monkeypatch.setenv("PANVAR_DATA_HOME", str(tmp_path / "data"))
    assert apppaths.config_dir() == tmp_path / "cfg"
    assert apppaths.data_home() == tmp_path / "data"
    assert apppaths.logs_dir() == tmp_path / "data" / "logs"


def test_defaults_under_appdata(monkeypatch):
    monkeypatch.delenv("PANVAR_CONFIG_DIR", raising=False)
    monkeypatch.delenv("PANVAR_DATA_HOME", raising=False)
    monkeypatch.setenv("APPDATA", r"C:\Users\u\AppData\Roaming")
    monkeypatch.setenv("LOCALAPPDATA", r"C:\Users\u\AppData\Local")
    assert str(apppaths.config_dir()).replace("\\", "/").endswith("Roaming/PanVariome")
    assert str(apppaths.data_home()).replace("\\", "/").endswith("Local/PanVariome")


def test_ensure_user_dirs_creates(tmp_path, monkeypatch):
    monkeypatch.setenv("PANVAR_CONFIG_DIR", str(tmp_path / "c"))
    monkeypatch.setenv("PANVAR_DATA_HOME", str(tmp_path / "d"))
    made = apppaths.ensure_user_dirs()
    assert made
    for d in (tmp_path / "c", tmp_path / "d", tmp_path / "d" / "logs",
              tmp_path / "d" / "cache"):
        assert d.is_dir()


def test_ensure_user_dirs_does_not_raise_on_failure(tmp_path, monkeypatch):
    """目录建不出来（例如指向一个文件）也不能让启动崩掉。"""
    blocker = tmp_path / "file.txt"
    blocker.write_text("x", encoding="utf-8")
    monkeypatch.setenv("PANVAR_CONFIG_DIR", str(blocker / "cfg"))
    monkeypatch.setenv("PANVAR_DATA_HOME", str(blocker / "data"))
    assert apppaths.ensure_user_dirs() == []


# =============================================================================
# 中文 / 空格路径
# =============================================================================
def test_chinese_and_space_paths(tmp_path, monkeypatch):
    d = tmp_path / "中文 目录" / "带 空格"
    monkeypatch.setenv("PANVAR_DATA_HOME", str(d))
    monkeypatch.setenv("PANVAR_CONFIG_DIR", str(d / "配置"))
    apppaths.ensure_user_dirs()
    assert (d / "logs").is_dir()
    assert (d / "配置").is_dir()
    assert apppaths.is_writable(d)


def test_is_writable_detects_readonly(tmp_path):
    ok = tmp_path / "ok"
    assert apppaths.is_writable(ok) is True
    blocker = tmp_path / "f.txt"
    blocker.write_text("x", encoding="utf-8")
    assert apppaths.is_writable(blocker / "sub") is False


# =============================================================================
# 工具目录
# =============================================================================
def test_tools_dirs_only_existing(monkeypatch, tmp_path):
    monkeypatch.setattr(sys, "frozen", True, raising=False)
    monkeypatch.setattr(sys, "executable", str(tmp_path / "PanVariome.exe"))
    monkeypatch.delattr(sys, "_MEIPASS", raising=False)
    assert apppaths.tools_dirs() == []           # 还没建 tools/

    (tmp_path / "tools").mkdir()
    assert apppaths.tools_dirs() == [tmp_path / "tools"]


def test_tools_dirs_prefers_app_dir(monkeypatch, tmp_path):
    exe_dir = tmp_path / "app"
    exe_dir.mkdir()
    (exe_dir / "tools").mkdir()
    (exe_dir / "resources").mkdir()
    (exe_dir / "resources" / "tools").mkdir()
    monkeypatch.setattr(sys, "frozen", True, raising=False)
    monkeypatch.setattr(sys, "executable", str(exe_dir / "PanVariome.exe"))
    dirs = apppaths.tools_dirs()
    assert dirs[0] == exe_dir / "tools"


# =============================================================================
# 诊断
# =============================================================================
def test_describe_has_all_keys():
    d = apppaths.describe()
    for k in ("frozen", "onefile", "app_dir", "resource_root",
              "config_dir", "data_home", "logs_dir", "tools_dirs"):
        assert k in d


# =============================================================================
# 示例资源能被路径层找到（回归：打包后「加载示例数据」按钮）
# =============================================================================
def test_example_dataset_resolves_through_resource_path():
    from panvariome.gui import services_b

    assert services_b.EXAMPLE_DIR == apppaths.resource_path(
        "data", "examples", "module_b")
    assert services_b.example_available() is True


def test_config_defaults_in_frozen_mode(monkeypatch, tmp_path):
    """打包形态下默认库/日志落到用户目录，而不是不存在的工程目录。"""
    from panvariome import config

    monkeypatch.setattr(sys, "frozen", True, raising=False)
    monkeypatch.setattr(sys, "executable", str(tmp_path / "PanVariome.exe"))
    monkeypatch.delattr(sys, "_MEIPASS", raising=False)
    monkeypatch.setenv("PANVAR_DATA_HOME", str(tmp_path / "data"))
    monkeypatch.delenv("PANVAR_DB_PATH", raising=False)
    monkeypatch.delenv("PANVAR_LOG_DIR", raising=False)
    monkeypatch.delenv("PANVAR_DATA_DIR", raising=False)

    st = config.Settings.load({})
    assert tmp_path / "data" in st.db_path.parents
    assert tmp_path / "data" / "logs" == st.log_dir
    assert st.data_dir == tmp_path / "data" / "data"
