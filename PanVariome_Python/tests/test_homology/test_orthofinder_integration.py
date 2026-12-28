"""Phase OG-2：OrthoFinder 工具管理 / WSL2 检测 / 任务执行接口测试。

全部 mock WSL 命令，不实际调用 wsl.exe，不依赖 OrthoFinder 安装。
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from panvariome.core import doctor
from panvariome.integrations import orthofinder as of


class FakeCompleted:
    def __init__(self, stdout: str = "", stderr: str = "", returncode: int = 0) -> None:
        self.stdout = stdout
        self.stderr = stderr
        self.returncode = returncode


def _fake_env(monkeypatch, *, ready: bool = True):
    payload = {
        "wsl": {"available": True, "default_distro": "Ubuntu", "version": "2",
                "distros": [{"name": "Ubuntu", "state": "Stopped", "version": "2"}],
                "error": ""},
        "distro": "Ubuntu", "distro_info": "Ubuntu 24.04",
        "tools": {
            "orthofinder": {"found": ready, "path": "/usr/bin/orthofinder" if ready else "",
                            "version": "OrthoFinder version 2.5.5" if ready else ""},
            "diamond": {"found": ready, "path": "/usr/bin/diamond" if ready else "",
                        "version": ""},
            "mcl": {"found": ready, "path": "/usr/bin/mcl" if ready else "", "version": ""},
            "famsa": {"found": False, "path": "", "version": ""},
            "fasttree": {"found": False, "path": "", "version": ""},
        },
        "ready": ready, "errors": [] if ready else ["缺少 orthofinder"],
    }
    monkeypatch.setattr(of, "wsl_status", lambda: payload["wsl"])
    monkeypatch.setattr(of, "linux_distro", lambda *a, **k: payload["distro_info"])
    monkeypatch.setattr(of, "detect_environment", lambda *a, **k: dict(payload))
    return payload


def test_wsl_status_parses_distro(monkeypatch):
    calls: list[list[str]] = []

    def fake_run(args, **kw):
        calls.append(list(args))
        if "--status" in args:
            return FakeCompleted("Default distribution: Ubuntu\nDefault version: 2\n")
        if "-l" in args:
            return FakeCompleted("  NAME STATE VERSION\n* Ubuntu Stopped 2\n")
        return FakeCompleted()

    monkeypatch.setattr(of, "_run_wsl", fake_run)
    st = of.wsl_status()
    assert st["available"] is True
    assert st["default_distro"] == "Ubuntu"
    assert st["distros"] == [{"name": "Ubuntu", "state": "Stopped", "version": "2"}]


def test_win_to_wsl_path():
    assert of.win_to_wsl_path("D:/data/faa") == "/mnt/d/data/faa"
    assert of.win_to_wsl_path(r"C:\a b\x.faa") == "/mnt/c/a b/x.faa"
    assert of.win_to_wsl_path("/mnt/d/x") == "/mnt/d/x"
    assert of.win_to_wsl_path("relative/x") == "relative/x"


def test_wsl_to_win_path():
    p = of.wsl_to_win_path("/mnt/d/a b/x.faa")
    assert str(p).lower().startswith("d:\\")


def test_shell_quote():
    assert of._q("a b'c") == "'a b'\\''c'"


def test_parse_progress():
    assert of.parse_progress("Command: orthofinder -f ...") == "start"
    assert of.parse_progress("Running MCL clustering") == "clustering"
    assert of.parse_progress("Writing results") == "writing"
    assert of.parse_progress("random noise") is None


def test_detect_environment_not_ready(monkeypatch):
    _fake_env(monkeypatch, ready=False)
    env = of.detect_environment()
    assert env["ready"] is False
    assert any("orthofinder" in e for e in env["errors"])


def test_status_includes_all_tools(monkeypatch):
    _fake_env(monkeypatch, ready=True)
    rows = of.status()
    for key in ("orthofinder", "diamond", "mcl", "famsa", "fasttree"):
        assert key in rows
        assert "found" in rows[key]
    assert "orthofinder" in [r[0] for r in doctor.OPTIONAL_TOOLS]


def test_locate_returns_wsl_path(monkeypatch):
    _fake_env(monkeypatch, ready=True)
    monkeypatch.setattr(of, "_which_in_wsl", lambda *a, **k: "/usr/bin/orthofinder")
    assert of.locate() == "/usr/bin/orthofinder"
    monkeypatch.setattr(of, "_which_in_wsl", lambda *a, **k: "")
    from panvariome.integrations.orthofinder import OrthoFinderError
    with pytest.raises(OrthoFinderError):
        of.locate(required=True)


def test_run_orthofinder_builds_command(monkeypatch, tmp_path):
    _fake_env(monkeypatch, ready=True)
    captured: dict[str, object] = {}

    class FakePopen:
        def __init__(self, cmd, **kw):
            captured["cmd"] = list(cmd)
            self.stdout = iter(["Command line\n", "MCL clustering\n"])

        def wait(self, timeout=None):
            return 0

        def terminate(self):
            pass

        def kill(self):
            pass

        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

        def communicate(self, *a, **k):
            return "", ""

    monkeypatch.setattr(of, "_env_prefix", lambda *a, **k: "")
    monkeypatch.setattr(subprocess, "Popen", FakePopen)
    fasta = tmp_path / "fasta"
    fasta.mkdir()
    out = tmp_path / "out"
    result = of.run_orthofinder(fasta, out, threads=4, extra_args=["--fast"])
    assert result.status == "completed"
    assert "clustering" in result.stages
    assert Path(result.log_path).is_file()
    cmd_args = captured["cmd"]
    assert "-d" in cmd_args and "Ubuntu" in cmd_args
    joined = " ".join(str(x) for x in cmd_args)
    assert "-t 4" in joined and "--fast" in joined


def test_run_orthofinder_env_not_ready(monkeypatch, tmp_path):
    from panvariome.integrations.orthofinder import OrthoFinderError

    _fake_env(monkeypatch, ready=False)
    with pytest.raises(OrthoFinderError) as exc:
        of.run_orthofinder(tmp_path, tmp_path / "out")
    assert exc.value.code == "ENV_NOT_READY"


def test_run_orthofinder_cancel(monkeypatch, tmp_path):
    _fake_env(monkeypatch, ready=True)

    class FakePopen:
        def __init__(self, cmd, **kw):
            self.stdout = iter(["Command line\n", "MCL clustering\n"])

        def wait(self, timeout=None):
            return -15

        def terminate(self):
            pass

        def kill(self):
            pass

        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

        def communicate(self, *a, **k):
            return "", ""

    monkeypatch.setattr(of, "_env_prefix", lambda *a, **k: "")
    monkeypatch.setattr(subprocess, "Popen", FakePopen)
    result = of.run_orthofinder(tmp_path, tmp_path / "out",
                                cancel=lambda: True)
    assert result.status == "cancelled"


def test_run_orthofinder_failure(monkeypatch, tmp_path):
    from panvariome.integrations.orthofinder import OrthoFinderError

    _fake_env(monkeypatch, ready=True)

    class FakePopen:
        def __init__(self, cmd, **kw):
            self.stdout = iter(["Command line\n", "ERROR something\n"])

        def wait(self, timeout=None):
            return 1

        def terminate(self):
            pass

        def kill(self):
            pass

        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

        def communicate(self, *a, **k):
            return "", ""

    monkeypatch.setattr(of, "_env_prefix", lambda *a, **k: "")
    monkeypatch.setattr(subprocess, "Popen", FakePopen)
    with pytest.raises(OrthoFinderError) as exc:
        of.run_orthofinder(tmp_path, tmp_path / "out")
    assert exc.value.code == "RUN_FAILED"
