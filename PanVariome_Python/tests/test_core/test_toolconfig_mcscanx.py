"""toolconfig: MCScanX 随包工具解析。"""

from __future__ import annotations

from panvariome.core import apppaths, toolconfig


def _touch(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(b"MZ")


def test_bundled_mcscanx_paths(tmp_path, monkeypatch):
    exes = tmp_path / "external_tools" / "mcscanx"
    _touch(exes / "MCScanX.exe")
    _touch(exes / "duplicate_gene_classifier.exe")
    monkeypatch.setattr(apppaths, "app_dir", lambda: tmp_path)

    assert toolconfig.bundled_tool_path("mcscanx") == (exes / "MCScanX.exe").resolve()
    assert toolconfig.bundled_tool_path("duplicate_gene_classifier") == (
        exes / "duplicate_gene_classifier.exe").resolve()


def test_bundled_mcscanx_missing(tmp_path, monkeypatch):
    monkeypatch.setattr(apppaths, "app_dir", lambda: tmp_path)
    assert toolconfig.bundled_tool_path("mcscanx") is None
    assert toolconfig.bundled_tool_path("duplicate_gene_classifier") is None
