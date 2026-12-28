"""黄金测试：Python 扫描结果 vs R 版原始实现（逐项比对）。

黄金值由 `tests/golden/make_golden_scan.R` 生成（口径见 docs/DECISIONS.md Q7）：
    Rscript tests/golden/make_golden_scan.R "D:/syri/syri_out/zs_HTR001syri.out" \
        tests/golden/zs_HTR001.scan.json

规则
----
* 源文件大小/修改时间与黄金值不一致 -> **直接失败**（说明数据换了，黄金值已失效）；
* 不为了让测试通过去改 JSON，只能重新生成并在 CHANGELOG 记录原因；
* 计数字段要求**完全相等**；分位数允许 1e-9 相对误差（R 与 pandas 的浮点累加顺序不同）。
"""

from __future__ import annotations

import pytest

from panvariome.sv import parser as P

pytestmark = [pytest.mark.golden, pytest.mark.slow]


def _class_map(rows: list[dict]) -> dict[str, int]:
    return {str(r["Class"]): int(r["N"]) for r in rows}


def _type_map(rows: list[dict]) -> dict[tuple[str, str], int]:
    return {(str(r["Class"]), str(r["Type"])): int(r["N"]) for r in rows}


def _chr_map(rows: list[dict]) -> dict[tuple[str, str, str], int]:
    return {(str(r["ChrA"]), str(r["Class"]), str(r["Type"])): int(r["N"]) for r in rows}


def _len_map(rows: list[dict]) -> dict[tuple[str, str], dict[str, float]]:
    return {(str(r["Class"]), str(r["Type"])): r for r in rows}


@pytest.fixture(scope="module")
def scanned(real_out):
    res = P.scan_file(real_out, use_cache=False)
    assert res.ok, res.message
    return res


def test_source_file_unchanged(real_out, golden_scan):
    st = real_out.stat()
    assert st.st_size == golden_scan["source_size"], (
        "源文件大小与黄金值不一致：数据换过了，请重新生成 tests/golden/*.json"
    )
    assert abs(st.st_mtime - golden_scan["source_mtime"]) <= 2, (
        "源文件修改时间与黄金值不一致：黄金值已失效"
    )


def test_totals_match(scanned, golden_scan):
    assert scanned.n_raw == golden_scan["n_raw"]
    assert scanned.n_records == golden_scan["n_records"]
    assert scanned.n_snp == golden_scan["n_snp"]
    assert scanned.sample == golden_scan["sample"]


def test_by_class_matches(scanned, golden_scan):
    assert _class_map(scanned.by_class.to_dict("records")) == _class_map(golden_scan["by_class"])
    # 顺序也要一致（R 用 factor levels，Python 用 SYRI_CLASS_LEVELS）
    assert list(scanned.by_class["Class"]) == [r["Class"] for r in golden_scan["by_class"]]


def test_by_type_matches(scanned, golden_scan):
    assert _type_map(scanned.by_type.to_dict("records")) == _type_map(golden_scan["by_type"])
    assert list(scanned.by_type["Type"]) == [r["Type"] for r in golden_scan["by_type"]]


def test_by_dup_matches(scanned, golden_scan):
    golden = {str(r["DupType"]): int(r["N"]) for r in golden_scan["by_dup"]}
    got = {str(r["DupType"]): int(r["N"]) for r in scanned.by_dup.to_dict("records")}
    assert got == golden


def test_len_summary_matches(scanned, golden_scan):
    golden = _len_map(golden_scan["len_summary"])
    got = _len_map(scanned.len_summary.to_dict("records"))
    assert set(got) == set(golden), "长度汇总的类型集合不一致"
    for key, g in golden.items():
        row = got[key]
        assert int(row["N"]) == int(g["N"]), key
        for col in ("Min", "Q1", "Median", "Q3", "Max", "TotalBp"):
            assert float(row[col]) == pytest.approx(float(g[col]), rel=1e-9, abs=1e-6), (key, col)


def test_by_chr_matches(scanned, golden_scan):
    golden = _chr_map(golden_scan["by_chr"])
    got = _chr_map(scanned.by_chr.to_dict("records"))
    assert set(got) == set(golden), "染色体 × 类型分组不一致"
    for key, n in golden.items():
        assert got[key] == n, key


def test_grand_totals_matches(golden_scan):
    totals = P.grand_totals([P.scan_file(golden_scan["source_path"], use_cache=True)])
    assert totals["n_records"] == golden_scan["n_records"]
    assert totals["n_raw"] == golden_scan["n_raw"]
    assert totals["n_snp"] == golden_scan["n_snp"]
