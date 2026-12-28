"""DIAMOND 12 列输出（MCScanX 用），不改变默认 9 列行为。"""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest

from panvariome.core.exceptions import ParseError
from panvariome.integrations import diamond


MCSCANX_LINE = "q1\ts1\t90.0\t100\t2\t1\t5\t104\t10\t109\t1e-40\t200\n"


def test_read_mcscanx_table_ok(tmp_path):
    path = tmp_path / "x.blast"
    path.write_text(MCSCANX_LINE, encoding="utf-8")
    frame = diamond.read_mcscanx_table(path)
    assert list(frame.columns) == list(diamond.MCSCANX_COLS)
    assert frame.iloc[0]["qseqid"] == "q1"
    assert float(frame.iloc[0]["bitscore"]) == 200.0


def test_read_mcscanx_table_rejects_9_columns(tmp_path):
    path = tmp_path / "x.blast"
    path.write_text("q\ts\t90\t100\t1e-5\t200\n", encoding="utf-8")
    with pytest.raises(ParseError):
        diamond.read_mcscanx_table(path)


def test_run_mcscanx_blastp_uses_12_column_outfmt(tmp_path, monkeypatch):
    query = tmp_path / "q.fa"
    query.write_text(">q1\nMKL\n", encoding="utf-8")
    out = tmp_path / "out.blast"
    captured: dict[str, object] = {}

    monkeypatch.setattr(diamond, "locate_diamond",
                        lambda **kwargs: Path("diamond.exe"))

    def fake_run(cmd, **kwargs):
        captured["cmd"] = list(cmd)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(MCSCANX_LINE, encoding="utf-8")
        return SimpleNamespace(ok=True, seconds=0.1, returncode=0, log_path=None,
                               stderr_tail="", stdout_tail="", cmd=list(cmd))

    monkeypatch.setattr(diamond.process, "run", fake_run)

    run = diamond.run_mcscanx_blastp(query, tmp_path / "db", out)

    cmd = captured["cmd"]
    assert "blastp" in cmd
    outfmt_index = cmd.index("--outfmt")
    assert cmd[outfmt_index + 1] == "6"
    assert cmd[outfmt_index + 2: outfmt_index + 2 + 12] == list(diamond.MCSCANX_COLS)
    assert run.n_hits == 1
    assert run.params["outfmt"] == diamond.MCSCANX_OUTFMT


def test_default_run_blastp_keeps_nine_columns(tmp_path, monkeypatch):
    query = tmp_path / "q.fa"
    query.write_text(">q1\nMKL\n", encoding="utf-8")
    out = tmp_path / "out.blast"
    captured: dict[str, object] = {}

    monkeypatch.setattr(diamond, "locate_diamond",
                        lambda **kwargs: Path("diamond.exe"))

    def fake_run(cmd, **kwargs):
        captured["cmd"] = list(cmd)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text("", encoding="utf-8")
        return SimpleNamespace(ok=True, seconds=0.1, returncode=0, log_path=None,
                               stderr_tail="", stdout_tail="", cmd=list(cmd))

    monkeypatch.setattr(diamond.process, "run", fake_run)

    diamond.run_blastp(query, tmp_path / "db", out)

    cmd = captured["cmd"]
    outfmt_index = cmd.index("--outfmt")
    assert cmd[outfmt_index + 1] == "6"
    assert cmd[outfmt_index + 2: outfmt_index + 2 + len(diamond.DIAMOND_COLS)] == \
        list(diamond.DIAMOND_COLS)
