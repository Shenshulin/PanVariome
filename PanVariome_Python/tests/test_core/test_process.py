"""外部进程层的单元测试。

被测对象是 `core/process.py`：路径解析、运行、超时、日志、返回码校验。

用 `sys.executable` 当被测「外部工具」而不是 blastp：这一层与具体工具无关，
用 Python 才能精确构造「输出到 stderr」「非零退出」「hang 住」这些分支。
真实的 blastp 调用由 `test_family_sequence_cli.py` 覆盖。
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

from panvariome.core import process as proc
from panvariome.core.exceptions import (
    ExternalToolError, ToolNotFoundError, ToolTimeoutError,
)

PY = Path(sys.executable)


# =============================================================================
# 路径解析
# =============================================================================


def test_resolve_finds_python_on_path():
    p = proc.resolve_tool(PY.name, required=False)
    assert p is not None
    assert p.is_file()


def test_resolve_missing_returns_none_when_optional():
    assert proc.resolve_tool("panvar_no_such_tool_xyz", required=False) is None


def test_resolve_missing_raises_with_searched_list():
    with pytest.raises(ToolNotFoundError) as ei:
        proc.resolve_tool("panvar_no_such_tool_xyz",
                          env_vars=("PANVAR_FAKE_TOOL",))
    exc = ei.value
    assert exc.tool == "panvar_no_such_tool_xyz"
    assert exc.env_vars == ("PANVAR_FAKE_TOOL",)
    assert exc.searched, "报错要带上搜索过哪些位置"
    assert "PANVAR_FAKE_TOOL" in str(exc)


def test_resolve_env_can_point_to_file(monkeypatch, tmp_path):
    """环境变量直接指向可执行文件（BLAST+ 装在非 PATH 目录时的常见用法）。"""
    fake = tmp_path / (PY.name)
    fake.write_text("", encoding="utf-8")
    fake.chmod(0o755)
    monkeypatch.setenv("PANVAR_FAKE_TOOL", str(fake))
    got = proc.resolve_tool("panvar_absent_xyz", env_vars=("PANVAR_FAKE_TOOL",),
                            required=False)
    assert got == fake


def test_resolve_env_can_point_to_dir(monkeypatch, tmp_path):
    fake = tmp_path / PY.name
    fake.write_text("", encoding="utf-8")
    fake.chmod(0o755)
    monkeypatch.setenv("PANVAR_FAKE_TOOL", str(tmp_path))
    got = proc.resolve_tool("python", env_vars=("PANVAR_FAKE_TOOL",),
                            required=False)
    assert got == fake


def test_resolve_env_dir_checks_bin_subdir(monkeypatch, tmp_path):
    bindir = tmp_path / "bin"
    bindir.mkdir()
    fake = bindir / PY.name
    fake.write_text("", encoding="utf-8")
    fake.chmod(0o755)
    monkeypatch.setenv("PANVAR_FAKE_TOOL", str(tmp_path))
    got = proc.resolve_tool("python", env_vars=("PANVAR_FAKE_TOOL",),
                            required=False)
    assert got == fake


# =============================================================================
# 运行
# =============================================================================


def test_run_success():
    r = proc.run([PY, "-c", "print('hello')"], timeout=60)
    assert r.ok
    assert r.returncode == 0
    assert "hello" in r.stdout_tail
    assert r.seconds > 0


def test_run_nonzero_raises_with_detail():
    with pytest.raises(ExternalToolError) as ei:
        proc.run([PY, "-c", "import sys; sys.stderr.write('boom\\n'); sys.exit(3)"],
                 timeout=60)
    exc = ei.value
    assert exc.returncode == 3
    assert "boom" in exc.stderr_tail
    detail = exc.detail()
    assert "返回码：3" in detail
    assert "boom" in detail


def test_run_nonzero_can_be_ignored():
    r = proc.run([PY, "-c", "import sys; sys.exit(7)"], timeout=60, check=False)
    assert r.returncode == 7
    assert not r.ok


def test_run_timeout_raises():
    with pytest.raises(ToolTimeoutError) as ei:
        proc.run([PY, "-c", "import time; time.sleep(10)"], timeout=0.6)
    assert "超时" in str(ei.value)


def test_run_writes_full_log(tmp_path):
    log = tmp_path / "logs" / "run.log"
    proc.run([PY, "-c", "print('out-line'); import sys; sys.stderr.write('err-line\\n')"],
             timeout=60, log_path=log)
    text = log.read_text(encoding="utf-8")
    assert "# 命令" in text
    assert "out-line" in text
    assert "err-line" in text
    assert str(PY) in text


def test_run_log_written_even_on_failure(tmp_path):
    """失败时日志更重要 —— 用户就是要靠它看出错在哪。"""
    log = tmp_path / "fail.log"
    with pytest.raises(ExternalToolError):
        proc.run([PY, "-c", "import sys; sys.stderr.write('fatal\\n'); sys.exit(2)"],
                 timeout=60, log_path=log)
    assert log.is_file()
    assert "fatal" in log.read_text(encoding="utf-8")


def test_run_respects_cwd(tmp_path):
    r = proc.run([PY, "-c", "import os; print(os.getcwd())"],
                 timeout=60, cwd=tmp_path)
    assert Path(r.stdout_tail.strip()).resolve() == tmp_path.resolve()


def test_run_merges_env(tmp_path):
    r = proc.run([PY, "-c", "import os; print(os.environ.get('PANVAR_X', ''))"],
                 timeout=60, env={"PANVAR_X": "42"})
    assert r.stdout_tail.strip() == "42"


def test_run_injects_stdin():
    r = proc.run([PY, "-c", "import sys; print(sys.stdin.read().strip())"],
                 timeout=60, stdin_text="from-stdin")
    assert r.stdout_tail.strip() == "from-stdin"


def test_run_missing_executable_raises_external_tool_error(tmp_path):
    with pytest.raises(ExternalToolError) as ei:
        proc.run([tmp_path / "no_such_binary_xyz"], timeout=10)
    assert "无法启动" in str(ei.value)


def test_stdout_tail_is_truncated(tmp_path):
    """内存里只留尾部若干行；完整内容在日志里。"""
    code = "for i in range(200): print(i)"
    r = proc.run([PY, "-c", code], timeout=60,
                 log_path=tmp_path / "many.log")
    assert len(r.stdout_tail.splitlines()) <= proc.TAIL_LINES
    assert len((tmp_path / "many.log").read_text(encoding="utf-8").splitlines()) > 200


# =============================================================================
# 版本与批量探测
# =============================================================================


def test_stdout_path_writes_complete_output(tmp_path):
    """MAFFT 只往 stdout 出结果；stdout_path 必须落完整内容（不截断）。"""
    dest = tmp_path / "alignment.fasta"
    proc.run([PY, "-c", "for i in range(200): print(i)"], timeout=60,
             stdout_path=dest)
    lines = dest.read_text(encoding="utf-8").splitlines()
    assert len(lines) == 200
    assert lines[0] == "0" and lines[-1] == "199"


def test_capture_version_takes_first_nonempty_line():
    v = proc.capture_version(PY, flags=("--version",))
    assert v is not None
    assert "Python" in v


def test_capture_version_returns_none_for_missing_binary(tmp_path):
    assert proc.capture_version(tmp_path / "nope") is None


def test_tool_spec_lazy_version(tmp_path):
    spec = proc.ToolSpec(name="python", path=PY, version_flags=("--version",))
    assert spec._version_done is False
    v = spec.probe_version()
    assert spec._version_done is True
    assert v and "Python" in v
    d = spec.as_dict()
    assert d["name"] == "python"
    assert d["path"] == str(PY)
    assert d["version"] == v


def test_probe_all_does_not_raise():
    rows = proc.probe_all([
        ("python", (), ("--version",)),
        ("panvar_no_such_tool_xyz", (), ("--version",)),
    ])
    by = {r["name"]: r for r in rows}
    assert by["python"]["found"] is True
    assert by["panvar_no_such_tool_xyz"]["found"] is False
    assert by["panvar_no_such_tool_xyz"]["searched"]
