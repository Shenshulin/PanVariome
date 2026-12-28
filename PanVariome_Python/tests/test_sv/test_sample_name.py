"""样本名推断测试。

R 版有两套名字，用途不同，**不能混用**：
* `syri_sample_name()`：只去扩展名与 `syri` 后缀，保留参考前缀（扫描/明细页用它）；
* `gb_sample_name()`：再去掉 `zs11_` / `zs_` / `ZS_` 前缀（建库与图表用它）。
"""

from __future__ import annotations

import pytest

from panvariome.sv.parser import gb_sample_name, sample_name


@pytest.mark.parametrize(
    ("filename", "expected"),
    [
        ("zs_HTR001syri.out", "zs_HTR001"),
        ("zs11_zs4syri.out", "zs11_zs4"),
        ("ZS_ZS9syri.out", "ZS_ZS9"),
        ("sampleA_syri.out", "sampleA"),
        ("syri.out", "syri"),
        ("some.analysis.out", "some.analysis"),
    ],
)
def test_syri_sample_name(filename: str, expected: str) -> None:
    assert sample_name(filename) == expected


def test_syri_sample_name_handles_gz_and_dirs():
    assert sample_name("/data/raw/zs_NYsyri.out.gz") == "zs_NY"


@pytest.mark.parametrize(
    ("filename", "expected"),
    [
        ("zs_HTR001syri.out", "HTR001"),
        ("zs11_zs4syri.out", "zs4"),
        ("ZS_ZS9syri.out", "ZS9"),
        ("sampleA_syri.out", "sampleA"),
        ("/tmp/zs_Tapis_SYRI.out", "Tapis"),
    ],
)
def test_gb_sample_name(filename: str, expected: str) -> None:
    assert gb_sample_name(filename) == expected


def test_gb_sample_name_never_returns_empty():
    # 去完扩展名后为空时必须退回原始文件名（R: ifelse(nzchar(b), b, basename(path))）
    assert gb_sample_name(".out") == ".out"
