"""结构变异页「看板 / 类型统计 / 基因查询 / 明细」的数据层与图表测试。

这一组测试只碰服务层与图表层（不建 Qt 窗口），因为它们是「页面呈现是否正确」
的真正来源：
  · 扫描 payload 里必须带齐看板要用的四种聚合（大类 / 长度分位 / 长度样本 / 宽表）；
  · 基因查询的四个 KPI 数字必须与命中表一致（曾经因为列名大小写取不到而恒为 0）；
  · 共享表与明细要用中文表头、明细要按大类过滤（默认 SR）。
图表部分只断言「有图、有轴、不抛异常」——具体像素不在测试里赌。
"""

from __future__ import annotations

import sqlite3
from pathlib import Path

import pytest

from panvariome.gui import charts, services


class _Ctx:
    """服务层要的最小上下文（进度/提示都吞掉）。"""

    cancelled = False

    def note(self, _text: str) -> None:
        pass

    def step(self, *_a, **_k) -> None:
        pass

    def check(self) -> None:
        pass


# =============================================================================
# 扫描 payload
# =============================================================================
def test_scan_payload_carries_dashboard_blocks(mini_dir: Path) -> None:
    files = sorted(str(p) for p in mini_dir.glob("*.out"))
    payload = services.scan_files(_Ctx(), files=files, use_cache=False)

    for key in ("rows", "totals", "type_long", "chr_long", "sample_class",
                "sample_len", "len_samples", "type_wide"):
        assert key in payload, key

    # 样本名用展示名（去掉 zs_ 前缀），与建库、R 版图表一致
    assert "DEMO" in payload["sample_class"]["sample"].tolist()
    assert not any(str(s).startswith("zs_") for s in payload["sample_class"]["sample"])

    # 长度分位齐七个数：箱线图的须用 P10/P90，缺了就画不出来
    row = payload["sample_len"].iloc[0]
    for col in ("p0", "p10", "p25", "p50", "p75", "p90", "p100", "n"):
        assert col in payload["sample_len"].columns
        assert row[col] == row[col]  # 不是 NaN

    # 密度曲线要的「每样本每类型长度样本」也要有
    assert "DEMO" in payload["len_samples"]
    assert payload["len_samples"]["DEMO"], "长度样本为空，密度曲线画不出来"


def test_type_wide_matches_online_layout(mini_dir: Path) -> None:
    files = sorted(str(p) for p in mini_dir.glob("*.out"))
    payload = services.scan_files(_Ctx(), files=files, use_cache=False)
    wide = payload["type_wide"]

    # 前四列固定：类别 / 类型 / 说明 / 样本…
    assert list(wide.columns[:3]) == ["类别", "类型", "说明"]
    assert "DEL" in wide["类型"].tolist()
    # 说明列是中英混排的类型全称（在线版同名列表头）
    note = wide.loc[wide["类型"] == "DEL", "说明"].iloc[0]
    assert "缺失" in note


# =============================================================================
# 基因查询的汇总 / 逐基因切片
# =============================================================================
def _hits() -> "object":
    import pandas as pd

    return pd.DataFrame({
        "Gene": ["G1", "G1", "G2"],
        "Sample": ["S1", "S2", "S1"],
        "Type": ["DEL", "INS", "DEL"],
        "Region": ["CDS", "Flank", "Intron"],
        "n_samples": [2, 1, 1],
    })


def test_query_stats_count_genes_with_hits() -> None:
    """有 SV 的基因数曾因列名是大写 Gene 而恒为 0（与「命中 612 条」自相矛盾）。"""
    st = services.query_stats(payload_genes=None, hits=_hits(), n_genes=3,
                              not_found=["G3"])
    assert st == {"n_genes": 3, "n_found": 0, "n_not_found": 1,
                  "n_genes_with_hits": 2, "n_hits": 3, "n_samples": 2}


def test_focus_tables_slice_one_gene() -> None:
    tabs = services.focus_tables(_hits(), "G1")
    assert tabs["n"] == 2
    assert set(tabs["region"]["region"]) == {"CDS", "Flank"}
    assert set(tabs["counts"]["sample"]) == {"S1", "S2"}

    empty = services.focus_tables(_hits(), "NOPE")
    assert empty == {"region": None, "counts": None, "n": 0}


def test_regroup_after_shared_filter_keeps_numbers_consistent() -> None:
    """按 ≥N 样本过滤后必须重算汇总，否则图上的计数比明细多。"""
    hits = _hits()
    kept = hits[hits["n_samples"] >= 2]
    summary, region = services._regroup(kept)
    assert int(summary["n"].sum()) == len(kept) == 1
    assert int(region["n"].sum()) == 1


# =============================================================================
# 共享表 / 明细（要库）
# =============================================================================
@pytest.fixture()
def sv_detail_db(tmp_path: Path) -> Path:
    db = tmp_path / "detail.db"
    con = sqlite3.connect(db)
    con.executescript(
        """
        CREATE TABLE sv_detail (sample TEXT, ChrA TEXT, StartA INTEGER, EndA INTEGER,
            ChrB TEXT, StartB INTEGER, EndB INTEGER, ID TEXT, Parent TEXT,
            Type TEXT, DupType TEXT);
        CREATE TABLE sharing_hist (n_samples INTEGER, n_distinct INTEGER);
        CREATE TABLE sv_shared (chr TEXT, start INT, "end" INT, type TEXT,
            len REAL, n_samples INT);
        INSERT INTO sv_detail VALUES
            ('S1','chr1',100,200,'chr2',300,400,'INV1','p','INV','-'),
            ('S1',NULL,NULL,NULL,'chr3',10,20,'NOTAL1','p','NOTAL','-'),
            ('S1','chr1',500,900,'chr2',700,1100,'TRANS1','p','TRANS','-');
        INSERT INTO sharing_hist VALUES (1, 100), (2, 10);
        INSERT INTO sv_shared VALUES ('chr1', 100, 200, 'DEL', 101, 5);
        """
    )
    con.commit()
    con.close()
    return db


def test_detail_rows_defaults_to_sr_and_orders_placed_first(sv_detail_db: Path) -> None:
    """明细默认只看 SR；ChrA 为空（B 侧未比对区）的 NOTAL 不能顶在最前面。"""
    out = services.detail_rows(_Ctx(), db_path=str(sv_detail_db), sample="S1",
                               classes=["SR"])
    types = out["rows"]["Type"].tolist()
    assert types == ["INV", "TRANS"]
    assert out["n_total"] == 2

    every = services.detail_rows(_Ctx(), db_path=str(sv_detail_db), sample="S1",
                                 classes=None)
    assert "NOTAL" in every["rows"]["Type"].tolist()
    assert every["n_total"] == 3


def test_sharing_reads_hist_and_table_with_chinese_headers(sv_detail_db: Path) -> None:
    out = services.sharing(_Ctx(), db_path=str(sv_detail_db), min_samples=2)
    assert out["hist"] is not None and len(out["hist"]) == 2
    assert list(out["table"].columns) == ["染色体", "起点", "终点", "类型", "长度", "样本数"]
    assert len(out["table"]) == 1


# =============================================================================
# 图表（有图、有轴、不抛异常）
# =============================================================================
@pytest.fixture()
def payload(mini_dir: Path) -> dict:
    files = sorted(str(p) for p in mini_dir.glob("*.out"))
    return services.scan_files(_Ctx(), files=files, use_cache=False)


def test_dashboard_figures_render(payload: dict) -> None:
    for fig in (
        charts.sample_class_figure(payload["sample_class"]),
        charts.type_stack_figure(payload["type_long"], mode="stack", show_labels=True),
        charts.type_stack_figure(payload["type_long"], mode="percent", show_labels=False),
        charts.type_stack_figure(payload["type_long"], mode="dodge_log"),
        charts.chr_heatmap_figure(payload["chr_long"]),
        charts.length_box_figure(payload["sample_len"]),
        charts.length_density_figure(payload["len_samples"], ["DEL", "INS"]),
    ):
        assert fig is not None and fig.axes


def test_empty_inputs_give_placeholder_not_exception() -> None:
    for fig in (
        charts.sample_class_figure(None),
        charts.length_box_figure(None),
        charts.sharing_figure(None),
        charts.type_stack_figure(None),
        charts.length_density_figure(None, ["DEL"]),
        charts.gene_heatmap_figure(None),
        charts.gene_insdel_figure(None),
    ):
        assert fig is not None and fig.axes


def test_gene_heatmap_shows_gene_by_sample() -> None:
    import pandas as pd

    summary = pd.DataFrame({
        "Gene": ["G1", "G1", "G2"],
        "sample": ["S1", "S2", "S1"],
        "type": ["DEL", "INS", "DEL"],
        "n": [2, 1, 3],
    })
    fig = charts.gene_heatmap_figure(summary)
    ax = fig.axes[0]
    assert [t.get_text() for t in ax.get_yticklabels()] == ["G1", "G2"]


def test_chr_heatmap_uses_ascii_label_for_unplaced() -> None:
    """图里没有 CJK 字体，`(B侧未比对)` 必须换成 `(B unaligned)` 才进画布。"""
    import pandas as pd

    from panvariome.sv.filter import UNPLACED

    df = pd.DataFrame({"sample": ["S1", "S1"], "chr": [UNPLACED, "chr1"], "n": [3, 5]})
    ys = [t.get_text() for t in charts.chr_heatmap_figure(df).axes[0].get_yticklabels()]
    assert UNPLACED not in ys
    assert "(B unaligned)" in ys


def _figure_texts(fig) -> list[str]:
    """把一张图上所有会显示出来的文字收集起来（标题/轴/刻度/图例/注释）。"""
    out: list[str] = []
    for ax in fig.axes:
        out += [ax.get_title(), ax.get_xlabel(), ax.get_ylabel()]
        out += [t.get_text() for t in ax.get_xticklabels()]
        out += [t.get_text() for t in ax.get_yticklabels()]
        out += [t.get_text() for t in ax.texts]
        legend = ax.get_legend()
        if legend is not None:
            out += [t.get_text() for t in legend.get_texts()]
    return [s for s in out if s]


def test_insdel_track_keeps_empty_sample_lanes(tmp_path: Path) -> None:
    """INS/DEL 轨道要画样本全集（在线版 samples_r()），不能只画有事件的样本。

    曾经漏传 all_samples，结果是「15 个样本只剩 8 条泳道」：窗口里没有
    INS/DEL 的样本被悄悄丢掉，看起来像数据缺失。空泳道必须保留。
    """
    db = tmp_path / "lanes.db"
    con = sqlite3.connect(db)
    con.executescript(
        """
        CREATE TABLE gene (gene TEXT NOT NULL, chr TEXT NOT NULL,
                           start INTEGER NOT NULL, end INTEGER NOT NULL, strand TEXT);
        CREATE TABLE cds (gene TEXT, chr TEXT, start INTEGER, end INTEGER, strand TEXT);
        CREATE TABLE utr5 (gene TEXT, chr TEXT, start INTEGER, end INTEGER, strand TEXT);
        CREATE TABLE utr3 (gene TEXT, chr TEXT, start INTEGER, end INTEGER, strand TEXT);
        CREATE TABLE sv (sample TEXT NOT NULL, chr TEXT, start INTEGER, end INTEGER,
                         type TEXT NOT NULL, class TEXT NOT NULL, len REAL, id TEXT);
        CREATE TABLE agg_sample (sample TEXT);
        INSERT INTO gene VALUES ('G1', 'chr1', 1000, 2000, '+');
        INSERT INTO agg_sample VALUES ('S1'), ('S2'), ('S3');
        -- 只有 S1 在窗口里有 INS/DEL；S2/S3 必须是空泳道
        INSERT INTO sv VALUES ('S1', 'chr1', 1500, 1600, 'DEL', 'ShV', 100, 'd1');
        """
    )
    con.commit()
    con.close()

    out = services.gene_focus_insdel(_Ctx(), db_path=str(db), gene="G1",
                                     flank=2000, len_min=50)
    assert out["data"]["all_samples"] == ["S1", "S2", "S3"]

    from panvariome.visualization import genome as viz_genome
    geo = viz_genome.insdel_geometry(out["data"], len_min=50)
    assert geo is not None
    assert geo["n_lane"] == 3
    # 空泳道也要出现在 y 轴标签里（带 0 事件计数），参考轨道不算样本
    labels = " ".join(str(t) for t in geo["y_lab"])
    for s in ("S1", "S2", "S3"):
        assert s in labels, f"样本 {s} 的空泳道没有画出来"


def _has_cjk(text: str) -> bool:
    return any(0x2E80 <= ord(ch) <= 0x9FFF or 0xF900 <= ord(ch) <= 0xFAFF
               for ch in text)


def test_figures_never_render_cjk(payload: dict) -> None:
    """项目约定：画布上只出英文（matplotlib 默认字体没有汉字，出来是豆腐块）。

    界面文案（表格、按钮、空图提示）仍是中文，这里只查「进画布」的那部分。
    """
    figs = {
        "sample_class": charts.sample_class_figure(payload["sample_class"]),
        "type_stack": charts.type_stack_figure(payload["type_long"], mode="stack"),
        "chr_heatmap": charts.chr_heatmap_figure(payload["chr_long"]),
        "length_box": charts.length_box_figure(payload["sample_len"]),
        "length_density": charts.length_density_figure(payload["len_samples"], ["DEL"]),
    }
    for name, fig in figs.items():
        bad = [s for s in _figure_texts(fig) if _has_cjk(s)]
        assert not bad, f"{name} 图内出现中文，会渲染成豆腐块：{bad}"
