"""Phase 1A：minimap2 随包 Runtime 定位与自检。"""

from __future__ import annotations

from pathlib import Path

import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.integrations import minimap2_runtime as mm

PROJECT_ROOT = Path(__file__).resolve().parents[2]


def test_locate_and_version_check():
    exe = mm.locate_minimap2(PROJECT_ROOT)
    assert exe.is_file() and exe.name == "minimap2.exe"

    result = mm.run_minimap2_version_check(PROJECT_ROOT)
    assert result["ok"] is True
    assert result["version"] == "2.31-r1302"
    assert result["sha256"] == mm.EXPECTED_MINIMAP2_SHA256


def test_sha_mismatch_is_rejected(monkeypatch):
    monkeypatch.setattr(mm, "EXPECTED_MINIMAP2_SHA256", "0" * 64)
    with pytest.raises(PanVariomeError, match="SHA256 不匹配"):
        mm.verify_minimap2(PROJECT_ROOT)
    assert mm.run_minimap2_version_check(PROJECT_ROOT)["ok"] is False


def test_no_path_fallback(tmp_path, monkeypatch):
    monkeypatch.setattr(mm.apppaths, "app_dir", lambda: tmp_path)
    with pytest.raises(PanVariomeError, match="随包 minimap2 不存在"):
        mm.locate_minimap2()
    assert mm.locate_minimap2(PROJECT_ROOT).is_file()


def test_build_command_handles_chinese_and_spaces(tmp_path):
    ref = tmp_path / "参考 基因组.fa"
    query = tmp_path / "query with spaces.fa"
    ref.write_text(">r\nACGT\n", encoding="utf-8")
    query.write_text(">q\nACGT\n", encoding="utf-8")
    out = tmp_path / "结果 目录" / "alignment.paf"

    cmd = mm.build_minimap2_command(
        ref, query, out, preset="asm10", threads=4,
        root=PROJECT_ROOT)

    assert isinstance(cmd, list)
    assert cmd[0].endswith("minimap2.exe")
    assert cmd[1:5] == ["-c", "-x", "asm10", "-t"]
    assert "--eqx" in cmd and "--cs=long" in cmd
    assert str(ref) in cmd and str(query) in cmd and str(out) in cmd
    assert all(" " not in arg or arg in (str(ref), str(query), str(out))
               for arg in cmd[1:])
