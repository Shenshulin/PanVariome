"""doctor 自检的回归测试：外部工具必须与 runner 用同一套探测口径。"""

from __future__ import annotations

import importlib

import pytest

from panvariome.core import doctor


def test_optional_tools_declare_runner_module() -> None:
    """每个工具有明确的 status() 来源；没有模块的只允许 syri / orthofinder。"""
    names = {row[0] for row in doctor.OPTIONAL_TOOLS}
    assert names == {"syri", "diamond", "mafft", "famsa", "iqtree",
                     "iqtree2", "mcscanx", "hmmsearch", "hmmbuild",
                     "blastp", "makeblastdb", "orthofinder"}
    for name, _why, module in doctor.OPTIONAL_TOOLS:
        if module is None:
            assert name in {"syri", "orthofinder"}
        else:
            assert importlib.import_module(f"panvariome.integrations.{module}")


@pytest.mark.parametrize("rows,expected", [
    ({"name": "diamond", "found": True, "path": "/x/diamond", "version": "2.1.8"},
     {"diamond"}),
    ({"blastp": {"name": "blastp", "found": True, "path": "/x/blastp", "version": "2.12.0"},
      "makeblastdb": {"name": "makeblastdb", "found": False}},
     {"blastp", "makeblastdb"}),
])
def test_module_status_accepts_both_shapes(monkeypatch, rows, expected) -> None:
    """单工具模块返回一条记录；blast/hmmer 返回按名字索引的字典。"""
    seen: dict[str, object] = {}

    class FakeModule:
        @staticmethod
        def status():
            seen["called"] = True
            return rows

    monkeypatch.setattr(doctor.importlib, "import_module",
                        lambda _name: FakeModule)
    out = doctor._module_status("fake")
    assert seen.get("called") is True
    assert set(out) == expected


def test_tool_check_reuses_runner_status(monkeypatch) -> None:
    """runner 找到工具时 doctor 必须报 OK，且路径来自 status() 而非 probe。"""
    monkeypatch.setattr(doctor, "_module_status", lambda _name: {
        "diamond": {"name": "diamond", "found": True,
                    "path": r"C:\TBtools\bin\diamond.exe", "version": "diamond version 2.1.8"},
    })

    def forbidden(*_args, **_kwargs):
        raise AssertionError("有 status() 的工具不能再走 probe.locate")

    monkeypatch.setattr("panvariome.integrations.probe.locate", forbidden)
    check = doctor._tool_check("diamond", "泛基因组 RBH", "diamond")
    assert check.status == doctor.OK
    assert r"C:\TBtools\bin\diamond.exe" in check.detail
    assert "2.1.8" in check.detail


def test_iqtree2_marks_old_version_fallback(monkeypatch) -> None:
    """runner 只找到旧版 iqtree 时，iqtree2 行不能冒充新版已安装。"""
    row = {"name": "iqtree", "found": True,
           "path": r"C:\TBtools\bin\iqtree.exe", "version": "IQ-TREE 1.6.12"}
    monkeypatch.setattr(doctor, "_module_status", lambda _name: {"iqtree": row})
    check = doctor._tool_check("iqtree2", "IQ-TREE2 基因树", "iqtree")
    assert check.status == doctor.OK
    assert "旧版 iqtree" in check.detail


def test_tool_check_missing_is_warn_not_fail(monkeypatch) -> None:
    """可选工具缺失是 WARN（功能降级），不是 FAIL。"""
    monkeypatch.setattr(doctor, "_module_status", lambda _name: {
        "famsa": {"name": "famsa", "found": False},
    })
    check = doctor._tool_check("famsa", "可选比对器", "famsa")
    assert check.status == doctor.WARN
    assert "runner 同样找不到" in check.detail
