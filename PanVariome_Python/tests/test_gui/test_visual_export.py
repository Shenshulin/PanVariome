"""P9.3 可视化 / 导出 / 报告的测试（主体不依赖 Qt）。

覆盖任务书 H 里能在无头环境验证的部分：空数据、缺列、unicode、Windows 文件名、
覆盖策略、大表、报告内嵌图、失败路径。Qt 部分（FigureView / 导出对话框）在末尾，
用 offscreen 平台。
"""

from __future__ import annotations

import csv
import io

import pandas as pd
import pytest

from panvariome.gui import charts, export as ex, report as rp


# =============================================================================
# 图
# =============================================================================
def _is_figure(obj) -> bool:
    return hasattr(obj, "savefig") and hasattr(obj, "axes")


@pytest.mark.parametrize("fn", [
    lambda: charts.type_distribution_figure(None),
    lambda: charts.chr_heatmap_figure(None),
    lambda: charts.gene_window_figure(None),
    lambda: charts.region_figure(None),
    lambda: charts.presence_matrix_figure(None),
    lambda: charts.gene_sv_matrix_figure(None),
    lambda: charts.sv_type_counts_figure(None),
    lambda: charts.module_b_clean_figure(None),
    lambda: charts.module_b_family_figure(None),
    lambda: charts.module_b_pfam_figure(None),
    lambda: charts.module_b_summary_figure(None),
    lambda: charts.placeholder_figure(),
])
def test_empty_input_returns_figure_not_exception(fn):
    """空数据必须出占位图 —— 界面上弹异常比显示「暂无数据」糟糕得多。"""
    fig = fn()
    assert _is_figure(fig)


def test_figure_png_bytes_is_png():
    fig = charts.placeholder_figure("x")
    data = charts.figure_png_bytes(fig)
    assert data[:8] == b"\x89PNG\r\n\x1a\n"
    assert len(data) > 500


def test_figure_bytes_exports_svg_and_pdf():
    fig = charts.placeholder_figure("export")
    svg = charts.figure_bytes(fig, "svg")
    pdf = charts.figure_bytes(fig, "pdf")
    assert b"<svg" in svg
    assert pdf[:4] == b"%PDF"
    assert len(svg) > 100 and len(pdf) > 100


def test_family_qc_heatmap_figure_cells_reference_and_exports():
    import matplotlib.pyplot as plt

    counts = {"4CL": {"G1": 3, "G2": 0}, "UGT": {"G1": 2, "G3": 7}}
    fig = charts.family_qc_heatmap_figure(counts)
    assert _is_figure(fig) and fig.axes
    ax = fig.axes[0]
    assert [t.get_text() for t in ax.get_yticklabels()] == ["4CL", "UGT"]
    assert [t.get_text() for t in ax.get_xticklabels()] == ["G1", "G2", "G3"]
    texts = {t.get_text() for t in ax.texts}
    assert {"3", "0", "2", "7", "–"} <= texts
    assert b"<svg" in charts.figure_bytes(fig, "svg")
    plt.close(fig)

    fig2 = charts.family_qc_heatmap_figure(
        counts, reference={"4CL": 5, "UGT": 8}, show_reference=True)
    ax2 = fig2.axes[0]
    assert [t.get_text() for t in ax2.get_xticklabels()] == [
        "G1", "G2", "G3", "Reference"]
    texts2 = {t.get_text() for t in ax2.texts}
    assert {"5", "8"} <= texts2
    assert len(ax2.lines) >= 1  # Reference 列前的竖分隔线
    assert charts.figure_bytes(fig2, "pdf")[:4] == b"%PDF"
    plt.close(fig2)

    frame = pd.DataFrame(counts).T
    fig3 = charts.family_qc_heatmap_figure(frame)
    assert _is_figure(fig3) and fig3.axes
    plt.close(fig3)

    empty = charts.family_qc_heatmap_figure(None)
    assert _is_figure(empty)
    plt.close(empty)


def test_type_distribution_with_real_columns():
    long = pd.DataFrame({
        "sample": ["S1", "S1", "S2", "S2"],
        "type": ["DEL", "INS", "DEL", "DUP"],
        "n": [10, 5, 7, 3],
    })
    fig = charts.type_distribution_figure(long)
    assert _is_figure(fig) and fig.axes


def test_chr_heatmap_with_real_columns():
    long = pd.DataFrame({
        "sample": ["S1", "S1", "S2"],
        "chr": ["chr1", "chr2", "chr1"],
        "type": ["DEL", "INS", "DEL"],
        "n": [10, 5, 7],
    })
    assert _is_figure(charts.chr_heatmap_figure(long))


def test_sv_type_counts_orders_known_types():
    fig = charts.sv_type_counts_figure({"INS": 3, "DEL": 9, "FOO": 1})
    ax = fig.axes[0]
    labels = [t.get_text() for t in ax.get_xticklabels()]
    assert labels[:2] == ["DEL", "INS"]      # 固定顺序，不按字典序


def test_gene_sv_matrix_missing_columns_is_safe():
    """少了 Gene/Sample 列时给占位图，不抛 KeyError。"""
    fig = charts.gene_sv_matrix_figure(pd.DataFrame({"foo": [1, 2]}))
    assert _is_figure(fig)


def test_gene_sv_matrix_real():
    hits = pd.DataFrame({
        "Gene": ["G1", "G1", "G2"],
        "Sample": ["S1", "S2", "S1"],
    })
    fig = charts.gene_sv_matrix_figure(hits)
    assert _is_figure(fig)


def test_module_b_family_figure_with_members():
    m = pd.DataFrame({
        "Reference_ID": ["AKT1", "AKT1", "SRC"],
        "Identity": [40.5, 55.0, 90.1],
        "Gene_ID": ["G1", "G2", "G3"],
    })
    assert _is_figure(charts.module_b_family_figure(m))


def test_module_b_pfam_figure_with_members():
    m = pd.DataFrame({
        "Protein_ID": ["P1", "P1", "P2"],
        "Pfam_ID": ["PF00069.32", "PF00069.32", "PF00069.32"],
        "E_value": [1e-30, 1e-20, 1e-5],
    })
    assert _is_figure(charts.module_b_pfam_figure(m))


# =============================================================================
# 文件名与覆盖
# =============================================================================
@pytest.mark.parametrize("raw,expect_not_in", [
    ("a/b", "/"),
    ("a\\b", "\\"),
    ("a:b*c?d", ":"),
    ("a<b>c|d", "<"),
])
def test_safe_filename_strips_illegal(raw, expect_not_in):
    out = ex.safe_filename(raw)
    assert expect_not_in not in out
    assert out


def test_safe_filename_keeps_unicode():
    """中文文件名要保留（Windows 支持），不能盲目转拼音。"""
    assert ex.safe_filename("清洗结果") == "清洗结果"


def test_safe_filename_reserved_name():
    out = ex.safe_filename("CON")
    assert out.upper() != "CON"


def test_safe_filename_trailing_dot_and_space():
    assert ex.safe_filename("abc. ") == "abc"


def test_safe_filename_long_name():
    out = ex.safe_filename("x" * 300 + ".csv")
    assert len(out) <= 120
    assert out.endswith(".csv")


def test_unique_path_rename(tmp_path):
    p = tmp_path / "a.csv"
    p.write_text("x", encoding="utf-8")
    assert ex.unique_path(p).name == "a_1.csv"


def test_unique_path_skip(tmp_path):
    p = tmp_path / "a.csv"
    p.write_text("x", encoding="utf-8")
    assert ex.unique_path(p, policy="skip") is None


def test_unique_path_overwrite(tmp_path):
    p = tmp_path / "a.csv"
    p.write_text("x", encoding="utf-8")
    assert ex.unique_path(p, policy="overwrite") == p


# =============================================================================
# 导出
# =============================================================================
def _df():
    return pd.DataFrame({
        "Gene": ["G1", "G2"],
        "Name": ["基因一", "gene-2"],     # 含中文
        "Value": [1.5, 2.0],
    })


def test_export_csv_and_tsv(tmp_path):
    plan = ex.ExportPlan(out_dir=tmp_path, prefix="p", items=[
        ex.ExportItem("t_csv", "csv表", "table", _df(), formats=("csv",)),
        ex.ExportItem("t_tsv", "tsv表", "table", _df(), formats=("tsv",)),
    ], choices={"t_csv": "csv", "t_tsv": "tsv"})
    written = ex.run_export(plan)
    assert len(written) == 2
    assert (tmp_path / "p_t_csv.csv").is_file()
    assert (tmp_path / "p_t_tsv.tsv").is_file()


def test_export_preserves_columns_and_unicode(tmp_path):
    plan = ex.ExportPlan(out_dir=tmp_path, items=[
        ex.ExportItem("t", "t", "table", _df(), formats=("csv",))],
        choices={"t": "csv"})
    out = ex.run_export(plan)[0]
    with open(out, encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.reader(fh))
    assert rows[0] == ["Gene", "Name", "Value"]
    assert rows[1][1] == "基因一"          # 中文未损坏
    assert rows[1][0] == "G1"             # ID 未被截断


def test_export_does_not_overwrite_by_default(tmp_path):
    plan = ex.ExportPlan(out_dir=tmp_path, items=[
        ex.ExportItem("t", "t", "table", _df(), formats=("csv",))],
        choices={"t": "csv"})
    first = ex.run_export(plan)[0]
    second = ex.run_export(plan)[0]
    assert first != second
    assert first.exists() and second.exists()


def test_export_figure_png_and_svg(tmp_path):
    fig = charts.placeholder_figure("x")
    plan = ex.ExportPlan(out_dir=tmp_path, items=[
        ex.ExportItem("f", "图", "figure", fig, formats=("png",)),
        ex.ExportItem("g", "图2", "figure", fig, formats=("svg",)),
    ], choices={"f": "png", "g": "svg"})
    written = ex.run_export(plan)
    assert len(written) == 2
    assert written[0].read_bytes()[:4] == b"\x89PNG"
    assert written[1].read_text(encoding="utf-8", errors="ignore")[:5].startswith("<?xml")


def test_export_file_copy_bytes_identical(tmp_path):
    src = tmp_path / "orig.tsv"
    src.write_text("a\tb\n1\t2\n", encoding="utf-8")
    plan = ex.ExportPlan(out_dir=tmp_path / "out",
                         items=[ex.ExportItem("orig.tsv", "原始", "file", src)])
    out = ex.run_export(plan)[0]
    assert out.read_bytes() == src.read_bytes()


def test_export_creates_missing_dir(tmp_path):
    target = tmp_path / "a" / "b" / "c"
    plan = ex.ExportPlan(out_dir=target, items=[
        ex.ExportItem("t", "t", "table", _df(), formats=("csv",))],
        choices={"t": "csv"})
    assert ex.run_export(plan)[0].parent == target


def test_export_bad_format_raises(tmp_path):
    plan = ex.ExportPlan(out_dir=tmp_path, items=[
        ex.ExportItem("t", "t", "table", _df(), formats=("csv",))],
        choices={"t": "png"})
    with pytest.raises(ValueError, match="不支持"):
        ex.run_export(plan)


def test_export_failure_when_dir_is_file(tmp_path):
    blocker = tmp_path / "file.txt"
    blocker.write_text("x", encoding="utf-8")
    plan = ex.ExportPlan(out_dir=blocker / "sub", items=[
        ex.ExportItem("t", "t", "table", _df(), formats=("csv",))],
        choices={"t": "csv"})
    with pytest.raises(OSError):
        ex.run_export(plan)


def test_export_large_table_streams(tmp_path):
    """大表不能因为拼字符串把内存打爆；这里只验 5 万行能落盘且行数对。"""
    big = pd.DataFrame({"i": range(50_000), "s": ["x"] * 50_000})
    plan = ex.ExportPlan(out_dir=tmp_path, items=[
        ex.ExportItem("big", "big", "table", big, formats=("csv",))],
        choices={"big": "csv"})
    out = ex.run_export(plan)[0]
    with open(out, encoding="utf-8-sig") as fh:
        n = sum(1 for _ in fh)
    assert n == 50_001


def test_collect_from_result_includes_figure_and_files(tmp_path):
    f = tmp_path / "x.tsv"
    f.write_text("a\n", encoding="utf-8")
    fig = charts.placeholder_figure("x")
    items = ex.collect_from_result({"rows": _df(), "files": {"x.tsv": f}}, figure=fig)
    kinds = [i.kind for i in items]
    assert "figure" in kinds and "table" in kinds and "file" in kinds


# =============================================================================
# 报告
# =============================================================================
def _report(**kw):
    base = dict(title="测试报告", analysis="蛋白清洗", version="0.9.0a1")
    base.update(kw)
    return rp.Report(**base)


def test_report_renders_core_sections():
    rep = _report(summary=[("基因数", "10")], methods=[("择长", "取最长转录本")])
    html = rp.render(rep)
    assert "测试报告" in html
    assert "结果摘要" in html and "方法说明" in html
    assert "0.9.0a1" in html


def test_report_synthetic_banner():
    html = rp.render(_report(synthetic=True))
    assert "synthetic demo data" in html
    assert "不代表任何真实基因位点" in html


def test_report_no_banner_when_not_synthetic():
    assert "synthetic demo data" not in rp.render(_report(synthetic=False))


def test_report_embeds_figure_as_base64():
    fig = charts.placeholder_figure("x")
    rep = _report(figures=[rp.figure_from_fig(fig, "占位图")])
    html = rp.render(rep)
    assert "data:image/png;base64," in html
    assert "占位图" in html


def test_report_truncates_large_table():
    big = pd.DataFrame({"a": range(200)})
    rep = _report(tables=[rp.Table(caption="大表", df=big, full_name="big.tsv")])
    html = rp.render(rep)
    assert f"仅显示前 {rp.TABLE_PREVIEW_ROWS}" in html
    assert "big.tsv" in html


def test_report_escapes_html_in_cells():
    df = pd.DataFrame({"x": ["<script>alert(1)</script>"]})
    html = rp.render(_report(tables=[rp.Table(caption="t", df=df)]))
    assert "<script>alert(1)</script>" not in html
    assert "&lt;script&gt;" in html


def test_report_write_file(tmp_path):
    out = rp.write(_report(), tmp_path / "r.html")
    assert out.is_file()
    assert out.read_text(encoding="utf-8").startswith("<!DOCTYPE html>")
