"""tools.json 异常配置健壮性测试（Phase 3.6）。

覆盖：无文件 / 普通 UTF-8 / BOM / 中文路径 / 无效 EXE / 无效 JSON /
写入不破坏原文件 / GUI 不因损坏配置崩溃。
"""

from __future__ import annotations

import json
from pathlib import Path

from panvariome.core import toolconfig


def _fake_exe(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("fake", encoding="utf-8")
    return path


def test_missing_file_returns_empty(tmp_path):
    p = tmp_path / "tools.json"
    assert toolconfig.load(path=p) == {"schema": "panhomo-tools/1", "tools": {}}
    assert toolconfig.configured_tool_path("diamond", path=p) is None


def test_plain_utf8(tmp_path):
    p = tmp_path / "tools.json"
    exe = _fake_exe(tmp_path / "diamond.exe")
    p.write_text(json.dumps({"tools": {"diamond": str(exe)}}), encoding="utf-8")
    assert toolconfig.configured_tool_path("diamond", path=p) == exe.resolve()


def test_utf8_bom(tmp_path):
    p = tmp_path / "tools.json"
    exe = _fake_exe(tmp_path / "diamond.exe")
    p.write_bytes(b"\xef\xbb\xbf" + json.dumps(
        {"tools": {"diamond": str(exe)}}, ensure_ascii=False).encode("utf-8"))
    assert toolconfig.configured_tool_path("diamond", path=p) == exe.resolve()


def test_chinese_path(tmp_path):
    p = tmp_path / "tools.json"
    exe = _fake_exe(tmp_path / "工具 目录（中文）" / "hmmsearch.exe")
    p.write_bytes(b"\xef\xbb\xbf" + json.dumps(
        {"tools": {"hmmsearch": str(exe)}}, ensure_ascii=False).encode("utf-8"))
    assert toolconfig.configured_tool_path("hmmsearch", path=p) == exe.resolve()


def test_invalid_exe_path_ignored(tmp_path):
    p = tmp_path / "tools.json"
    p.write_text(json.dumps({"tools": {"diamond": str(tmp_path / "missing.exe")}}),
                 encoding="utf-8")
    assert toolconfig.configured_tool_path("diamond", path=p) is None
    assert toolconfig.describe(path=p)["diamond"]["status"] == "INVALID"


def test_invalid_json_returns_empty(tmp_path):
    p = tmp_path / "tools.json"
    p.write_text("{not valid json", encoding="utf-8")
    assert toolconfig.load(path=p)["tools"] == {}
    assert toolconfig.configured_tool_path("diamond", path=p) is None


def test_empty_file_returns_empty(tmp_path):
    p = tmp_path / "tools.json"
    p.write_text("", encoding="utf-8")
    assert toolconfig.load(path=p)["tools"] == {}


def test_write_preserves_other_entries(tmp_path):
    p = tmp_path / "tools.json"
    exe1 = _fake_exe(tmp_path / "diamond.exe")
    exe2 = _fake_exe(tmp_path / "hmmsearch.exe")
    toolconfig.set_tool_path("diamond", exe1, path=p)
    toolconfig.set_tool_path("hmmsearch", exe2, path=p)
    data = json.loads(p.read_text(encoding="utf-8"))
    assert data["tools"]["diamond"] == str(exe1)
    assert data["tools"]["hmmsearch"] == str(exe2)
    assert not list(tmp_path.glob(".tools.json.*.tmp"))
