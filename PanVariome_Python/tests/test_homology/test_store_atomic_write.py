"""project.json 原子写入与短暂锁重试。"""

from __future__ import annotations

import json
import os

from panvariome.homology.core import store


def test_write_json_retries_permission_error(tmp_path, monkeypatch):
    target = tmp_path / "project.json"
    target.write_text('{"old": 1}', encoding="utf-8")
    real_replace = os.replace
    calls = {"n": 0}

    def flaky(src, dst):
        calls["n"] += 1
        if calls["n"] < 3:
            raise PermissionError("transient lock")
        return real_replace(src, dst)

    monkeypatch.setattr(store.os, "replace", flaky)

    store._write_json(target, {"new": 2})

    assert calls["n"] == 3
    assert json.loads(target.read_text(encoding="utf-8")) == {"new": 2}
    assert not list(tmp_path.glob("*.tmp.*"))
