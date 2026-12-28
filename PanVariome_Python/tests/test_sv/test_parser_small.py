"""解析层测试：小样本结构 + 聚合口径 + 缓存 + 文件发现。

小样本内容固定（`tests/conftest.py::MINI_ROWS`），预期值是**手算**的，
与 R 版口径逐条对应；真实大文件的逐值比对在 `test_scan_golden.py`。
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from panvariome.sv import parser as P


# -----------------------------------------------------------------------------
# 分层读取
# -----------------------------------------------------------------------------

def test_read_slim_columns_and_len(mini_out):
    df = P.read_slim(mini_out)
    assert list(df.columns) == ["ChrA", "StartA", "EndA", "Type", "DupType", "Len"]
    # 长序列列必须已经释放，否则 15 个样本会把内存吃满
    assert "RefSeq" not in df.columns and "AltSeq" not in df.columns
    got = dict(zip(df["Type"], df["Len"]))
    assert got["DEL"] == 7.0        # 10bp - 3bp
    assert got["INS"] == 5.0        # 6bp - 1bp
    assert got["SNP"] == 1.0
    assert got["INV"] == 51.0       # 400..450
    assert got["TRANS"] == 21.0     # 600..620
    assert np.isnan(got["NOTAL"])   # 参考侧无坐标


def test_read_detail_drops_sequences(mini_out):
    df = P.read_detail(mini_out)
    assert list(df.columns) == ["ChrA", "StartA", "EndA", "ChrB", "StartB",
                               "EndB", "ID", "Parent", "Type", "DupType"]
    assert len(df) == 7


def test_read_lengths_drops_missing_and_negative(mini_out):
    lengths = P.read_lengths(mini_out)
    assert set(lengths) == {"DEL", "INS", "INV", "SNP", "TRANS"}  # NOTAL 无长度，不入表
    assert lengths["SNP"].tolist() == [1, 1]
    assert lengths["DEL"].dtype == np.int32
    # 与 R 的 split() 一致：键按字典序
    assert list(lengths) == sorted(lengths)


def test_read_positions_keeps_id_and_len(mini_out):
    df = P.read_positions(mini_out)
    assert list(df.columns) == ["ChrA", "StartA", "EndA", "ID", "Type", "Len"]
    assert df.loc[df["Type"] == "NOTAL", "Len"].isna().all()


def test_read_detail_filtered_classes(mini_out):
    df = P.read_detail_filtered(mini_out, classes=("SR", "NOTAL"))
    assert set(df["Class"]) == {"SR", "NOTAL"}
    assert list(df.columns)[:6] == ["Class", "Type", "ChrA", "StartA", "EndA", "Span"]


def test_span_is_reference_span_not_len(mini_out):
    # Span 恒为参考跨度；INS 的 Span=1 而 Len=插入长度，两者不能混用
    df = P.read_detail_filtered(mini_out, classes=("SR", "AL", "NOTAL", "ShV"))
    ins = df[df["Type"] == "INS"].iloc[0]
    assert ins["Span"] == 1.0


# -----------------------------------------------------------------------------
# 单文件聚合
# -----------------------------------------------------------------------------

def test_scan_file_counts(mini_out):
    res = P.scan_file(mini_out, use_cache=False)
    assert res.ok is True
    assert res.sample == "zs_DEMO"
    assert res.n_raw == 7
    assert res.n_snp == 2
    assert res.n_records == 5          # 7 - 2 个 SNP

    by_class = dict(zip(res.by_class["Class"], res.by_class["N"]))
    assert by_class == {"SR": 2, "ShV": 2, "NOTAL": 1}
    # 大类顺序固定为 SR, AL, ShV, NOTAL, 其他（AL 无记录就不出现）
    assert list(res.by_class["Class"]) == ["SR", "ShV", "NOTAL"]

    by_type = dict(zip(res.by_type["Type"], res.by_type["N"]))
    assert by_type == {"DEL": 1, "INS": 1, "INV": 1, "TRANS": 1, "NOTAL": 1}


def test_scan_file_chr_uses_unplaced_label(mini_out):
    res = P.scan_file(mini_out, use_cache=False)
    assert "(B侧未比对)" in set(res.by_chr["ChrA"])
    assert set(res.by_chr["ChrA"]) == {"(B侧未比对)", "chr1"}


def test_scan_file_len_summary_excludes_zero_length(mini_out):
    res = P.scan_file(mini_out, use_cache=False)
    assert "NOTAL" not in set(res.len_summary["Type"])
    row = res.len_summary[res.len_summary["Type"] == "DEL"].iloc[0]
    assert (row["N"], row["Min"], row["Median"], row["Max"]) == (1, 7.0, 7.0, 7.0)


def test_scan_file_by_dup_empty_when_all_missing(mini_out):
    res = P.scan_file(mini_out, use_cache=False)
    assert list(res.by_dup.columns) == ["DupType", "N"]
    assert len(res.by_dup) == 0


def test_scan_file_cache_roundtrip(mini_out):
    P.clear_cache()
    first = P.scan_file(mini_out)
    assert first.from_cache is False
    second = P.scan_file(mini_out)
    assert second.from_cache is True
    assert second.n_records == first.n_records


def test_scan_file_no_cache_still_writes_back(mini_out):
    # R 版行为：use_cache=FALSE 只是绕过读取，结果仍回写，否则「刷新」后又要重读
    P.clear_cache()
    P.scan_file(mini_out, use_cache=False)
    assert P.scan_file(mini_out).from_cache is True


def test_scan_file_missing_path_returns_not_ok(tmp_path):
    res = P.scan_file(tmp_path / "nope.out")
    assert res.ok is False
    assert "不存在" in res.message


# -----------------------------------------------------------------------------
# 文件发现
# -----------------------------------------------------------------------------

def test_find_out_files_skips_empty_and_other_files(mini_dir):
    files = P.find_out_files(mini_dir)
    names = [p.name for p in files]
    assert names == ["zs_DEMOsyri.out", "zs_OTHERsyri.out"]  # 空文件与 note.txt 被排除


def test_find_out_files_bad_dir():
    assert P.find_out_files(None) == []
    assert P.find_out_files("D:/definitely/not/here") == []


# -----------------------------------------------------------------------------
# 长度过滤与跨文件汇总
# -----------------------------------------------------------------------------

def test_count_by_length_and_retained(mini_out):
    # 有长度的 6 个值：DEL 7、INS 5、INV 51、SNP 1、SNP 1、TRANS 21
    lengths = {"DEMO": P.read_lengths(mini_out)}

    out = P.count_by_length(lengths, ["DEL", "INS", "INV"], lo=1, hi=10)
    assert out is not None
    assert dict(zip(out["Type"], out["N"])) == {"DEL": 1, "INS": 1}  # INV 51 被上限排除，N=0 不入表
    assert list(out.columns) == ["Sample", "Type", "N", "Class"]

    retained = P.len_retained(lengths, lo=1, hi=10)
    assert retained == {"kept": 4, "total": 6}   # DEL7 / INS5 / SNP1 / SNP1 落在区间内


def test_len_retained_no_filter_keeps_all(mini_out):
    lengths = {"DEMO": P.read_lengths(mini_out)}
    assert P.len_retained(lengths) == {"kept": 6, "total": 6}
    assert P.count_by_length({}, ["DEL"]) is None
    assert P.count_by_length(lengths, []) is None


def test_grand_totals_and_type_matrix(mini_dir):
    results = P.scan_files(P.find_out_files(mini_dir), use_cache=False)
    totals = P.grand_totals(results)
    assert totals["n_files"] == 2
    assert totals["n_failed"] == 0
    assert totals["n_records"] == 5 + 2      # 第二个文件 3 行里含 1 个 SNP
    assert totals["n_raw"] == 7 + 3
    assert totals["n_snp"] == 2 + 1

    long = P.bind_types(results)
    assert long is not None
    assert list(long.columns) == ["Sample", "File", "Class", "Type", "N"]

    wide = P.type_matrix(long)
    assert wide is not None
    assert {"Total", "Pct"} <= set(wide.columns)
    assert wide["Total"].sum() == totals["n_records"]


def test_bind_classes_chr_len_summary(mini_dir):
    results = P.scan_files(P.find_out_files(mini_dir), use_cache=False)
    assert list(P.bind_classes(results).columns) == ["Sample", "File", "Class", "N"]
    assert list(P.bind_chr(results).columns) == ["Sample", "ChrA", "Class", "Type", "N"]
    assert "TotalBp" in P.bind_len_summary(results).columns
