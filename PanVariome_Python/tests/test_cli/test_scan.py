"""CLI 行为测试：只验「接得通、口径没写反」，渲染细节不做像素级断言。

用 Typer 自带的 `CliRunner`，不依赖真实终端宽度。
"""

from __future__ import annotations

from typer.testing import CliRunner

from panvariome.cli import app

runner = CliRunner()


def test_version_runs():
    result = runner.invoke(app, ["version"])
    assert result.exit_code == 0
    assert "PanVariome" in result.output


def test_scan_directory_summary(mini_dir):
    result = runner.invoke(app, ["scan", str(mini_dir)])
    assert result.exit_code == 0
    assert "合计 2 个文件" in result.output
    assert "失败 0" in result.output


def test_scan_single_file(mini_out):
    result = runner.invoke(app, ["scan", str(mini_out)])
    assert result.exit_code == 0
    assert "大类：SR 2" in result.output
    assert "类型 / 长度" in result.output
    # 没有长度的类型要明确提示，而不是从表里悄悄消失
    assert "无有效长度" in result.output


def test_scan_missing_path_exits_1(tmp_path):
    result = runner.invoke(app, ["scan", str(tmp_path / "nope.out")])
    assert result.exit_code == 1
    assert "错误" in result.output


def test_scan_empty_directory(tmp_path):
    result = runner.invoke(app, ["scan", str(tmp_path)])
    assert result.exit_code == 0
    assert "没有匹配" in result.output


def test_db_info_real(real_db):
    result = runner.invoke(app, ["db-info", str(real_db)])
    assert result.exit_code == 0
    assert "样本 15" in result.output
    assert "结构" in result.output
