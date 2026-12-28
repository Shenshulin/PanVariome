"""CLI 基础行为测试（Phase 1 唯一的真实命令：version）。

只断言真实可验证的事实：退出码为 0、输出包含版本号与 Python 版本。
"""

from typer.testing import CliRunner

from panvariome import __version__
from panvariome.cli import app

runner = CliRunner()


def test_version_exits_zero_and_prints_version():
    result = runner.invoke(app, ["version"])
    assert result.exit_code == 0
    assert __version__ in result.stdout


def test_version_prints_python_and_sqlite():
    result = runner.invoke(app, ["version"])
    assert "Python" in result.stdout
    assert "SQLite" in result.stdout


def test_help_lists_version_command():
    result = runner.invoke(app, ["--help"])
    assert result.exit_code == 0
    assert "version" in result.stdout


def test_unknown_command_fails():
    result = runner.invoke(app, ["no-such-command"])
    assert result.exit_code != 0
