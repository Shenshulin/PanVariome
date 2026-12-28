"""配置层：默认库路径的回退规则。

背景（Phase 8.1 发现 R1）：`doctor` 把默认库写死成 `db/gene_browser.db`，
而实际交付的库叫 `db/gene_browser.full.db`（按 edition 命名），
导致健康检查误报「数据库不存在」，用户以为装坏了。

回退规则刻意保守：**只有候选唯一时才回退**；若有多个候选，说明存在多个口径的库，
此时不猜，仍返回默认名，由调用方报错并要求 `--db` 明确指定。
"""

from __future__ import annotations

from pathlib import Path

import pytest

from panvariome import config


def _mk(root: Path, names: list[str]) -> Path:
    db = root / "db"
    db.mkdir(parents=True, exist_ok=True)
    for n in names:
        (db / n).write_bytes(b"")
    return db


def test_default_name_preferred_when_present(tmp_path, monkeypatch):
    """默认名存在时就用它，即使旁边还有别的候选。"""
    _mk(tmp_path, ["gene_browser.db", "gene_browser.full.db"])
    monkeypatch.setattr(config, "PROJECT_ROOT", tmp_path)

    assert config._default_db_path() == tmp_path / "db" / "gene_browser.db"


def test_fallback_to_single_candidate(tmp_path, monkeypatch):
    """只有默认名缺失、且候选唯一时，才回退到该候选。"""
    _mk(tmp_path, ["gene_browser.full.db"])
    monkeypatch.setattr(config, "PROJECT_ROOT", tmp_path)

    assert config._default_db_path() == tmp_path / "db" / "gene_browser.full.db"


def test_no_fallback_when_ambiguous(tmp_path, monkeypatch):
    """多个候选 + 默认名缺失：不猜，返回默认名。"""
    _mk(tmp_path, ["gene_browser.full.db", "gene_browser.len.db"])
    monkeypatch.setattr(config, "PROJECT_ROOT", tmp_path)

    assert config._default_db_path() == tmp_path / "db" / "gene_browser.db"


def test_no_db_dir_returns_default(tmp_path, monkeypatch):
    """db/ 不存在时不能抛异常（doctor 需要能报错而不是崩）。"""
    monkeypatch.setattr(config, "PROJECT_ROOT", tmp_path)

    assert config._default_db_path() == tmp_path / "db" / "gene_browser.db"


def test_env_var_overrides_fallback(tmp_path, monkeypatch):
    """显式配置优先于任何猜测。"""
    _mk(tmp_path, ["gene_browser.full.db"])
    monkeypatch.setattr(config, "PROJECT_ROOT", tmp_path)
    explicit = tmp_path / "custom.db"
    explicit.write_bytes(b"")

    st = config.Settings.load({"PANVAR_DB_PATH": str(explicit)})
    assert st.db_path == explicit


def test_load_uses_fallback_without_env(tmp_path, monkeypatch):
    """不设环境变量时，Settings.load() 走回退。"""
    _mk(tmp_path, ["gene_browser.full.db"])
    monkeypatch.setattr(config, "PROJECT_ROOT", tmp_path)

    st = config.Settings.load({})
    assert st.db_path.name == "gene_browser.full.db"


def test_legacy_env_alias_still_works(tmp_path, monkeypatch):
    """旧变量 GB_DB_PATH 仍生效（兼容 R 脚本时代的配置）。"""
    monkeypatch.setattr(config, "PROJECT_ROOT", tmp_path)
    legacy = tmp_path / "legacy.db"
    legacy.write_bytes(b"")

    st = config.Settings.load({"GB_DB_PATH": str(legacy)})
    assert st.db_path == legacy
