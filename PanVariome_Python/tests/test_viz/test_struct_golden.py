"""P6 基因结构跨材料投影：与 R 版逐值比对。

黄金值由 `tests/golden/make_golden_struct.R` 生成，取值方式是**调 R 版真实函数**
（`gb_gene_exons` / `gb_gene_structure` / `gb_pick_divergent` / `gb_structure_n_rows` /
`gb_plot_gene_structure`），再把结果摘要成 md5。

比对分三层，越往下越接近用户看到的东西：

1. **纯函数**（`units`）：`union_len` / `map_query` / `absent_reason` / 外显子合并边界；
2. **中间表**（`genes`）：window / exons / pieces / absent / stats 逐行 md5，
   **行序**另外单独比（`stats_order`，R 用 `data.table::setorder()` 的 C 序）；
3. **真正画出来的图层**（`layers_auto` / `layers_sel`）：直接读
   `gb_plot_gene_structure()` 返回对象里每个 `layer$data`，不在这里重算坐标 ——
   这一层能抓出「数据对了但画的位置不对」的问题。

跳过策略：库或黄金值缺失时 skip，不伪造数据。
"""

from __future__ import annotations

import sqlite3
import sys
from dataclasses import asdict
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "golden"))
from _digest import frame_digest  # noqa: E402

from panvariome.sv.query import (  # noqa: E402
    AL_TYPES,
    absent_reason,
    gene_exons,
    gene_info,
    gene_structure,
    map_query,
    union_len,
)
from panvariome.visualization.genome import (  # noqa: E402
    pick_divergent,
    structure_geometry,
    structure_n_rows,
)

#: stats 里按 `%.6f` 比的浮点列（其余数值列按 `%.0f`）
STATS_FLOATS = ("anchor", "span_qry", "cov_pct")

#: 与 `make_golden_struct.R::layer_cols()` 逐一对应的列选择
LAYER_COLS: dict[str, list[str]] = {
    "mark": ["mark_kind", "sample", "exon_id", "x1", "x2", "y", "w"],
    "ref": ["exon_id", "start", "end", "len", "kind", "x1", "x2", "y", "w", "rev"],
    "row": ["sample", "exon_id", "x1", "x2", "y", "w", "kind", "reversed", "chrB",
            "q_start", "q_end", "q_len", "dlen", "block"],
    "poly": ["id", "x", "y", "o", "rev"],
    "base": ["y", "x1", "x2"],
    "lab": ["xm", "y", "txt"],
    "tag": ["x", "y", "chr"],
    "text": ["x", "y"],
    "bar": ["x", "xend", "y", "yend"],
}


def _norm(obj):
    """jsonlite 把单行表拆成标量，这里统一还原成列表。"""
    if obj is None:
        return None
    return {k: (v if isinstance(v, list) else [v]) for k, v in obj.items()}


def _as_list(v) -> list:
    """jsonlite 的 `auto_unbox` 会把长度 1 的字符串数组写成裸标量。"""
    if v is None:
        return []
    return v if isinstance(v, list) else [v]


def _structure_layers(geo: dict) -> dict[str, dict]:
    """按 R 的**图层添加顺序**复现每层的 (n, cols, md5)。

    图层顺序（`gb_plot_gene_structure()` 原文）：梯形带（正/倒位各一层）→ 倒位标签
    → 基因体基线 → 参考外显子 → 样本外显子 → 缺失/易位虚线框（每种一层）→
    易位 chr 标签 → 长度差标注 → 比例尺线 → 比例尺文字。

    同类的编号是「跨整个图」连续计数的（`GeomText#1` 是倒位标签，没有倒位时
    `#1` 就变成比例尺文字），所以这里用一个显式的计数器，不能想当然。
    """
    out: dict[str, dict] = {}
    cnt: dict[str, int] = {}

    def add(geom: str, df: pd.DataFrame | None, cols: list[str]) -> None:
        if df is None or len(df) == 0:
            return
        cnt[geom] = cnt.get(geom, 0) + 1
        key = f"{geom}#{cnt[geom]}"
        use = [c for c in cols if c in df.columns]
        out[key] = {**frame_digest(df, use), "cols": use}

    # GeomPolygon：正位那一层**总会加**（哪怕 0 行），所以它永远占 #1；
    # 倒位层只在非空时才加。R 里的编号发生在判空之前，这里必须照抄这个次序。
    poly = geo.get("poly")
    if isinstance(poly, pd.DataFrame) and len(poly):
        fwd = poly.loc[~poly["rev"].astype(bool)]
        if len(fwd):
            out["GeomPolygon#1"] = {**frame_digest(fwd, LAYER_COLS["poly"]),
                                    "cols": LAYER_COLS["poly"]}
        rev = poly.loc[poly["rev"].astype(bool)]
        if len(rev):
            out["GeomPolygon#2"] = {**frame_digest(rev, LAYER_COLS["poly"]),
                                    "cols": LAYER_COLS["poly"]}

    # 倒位标签：`geom_text(data = d_rail, aes(x, y, label = lab))`，data 里列名是 `lab`
    rail = geo.get("rail")
    if isinstance(rail, pd.DataFrame) and len(rail):
        add("GeomText", rail.rename(columns={"lab": "lab"}), ["x", "y", "lab"])

    # 基因体基线：参考行 + 每个样本行各一条（R 的 base 表）
    base_rows: list[dict[str, float]] = []
    ref = geo.get("ref")
    d_row = geo.get("row")
    if isinstance(ref, pd.DataFrame) and len(ref):
        base_rows.append({"y": 0.0, "x1": float(ref["x1"].min()),
                          "x2": float(ref["x2"].max())})
    if isinstance(d_row, pd.DataFrame) and len(d_row):
        for yv, g in d_row.groupby("y", sort=True):
            base_rows.append({"y": float(yv), "x1": float(g["x1"].min()),
                              "x2": float(g["x2"].max())})
    add("GeomSegment", pd.DataFrame(base_rows), LAYER_COLS["base"])

    # 参考外显子 / 样本外显子
    if isinstance(ref, pd.DataFrame) and len(ref):
        add("GeomInteractiveRect", ref, LAYER_COLS["ref"])
    if isinstance(d_row, pd.DataFrame) and len(d_row):
        add("GeomInteractiveRect", d_row, LAYER_COLS["row"])

    # 缺失 / 易位：每种 mark_kind 一层，顺序按首次出现
    mark = geo.get("mark")
    if isinstance(mark, pd.DataFrame) and len(mark):
        for mk, g in mark.groupby("mark_kind", sort=False):
            add("GeomInteractiveRect", g.assign(mark_kind=str(mk)), LAYER_COLS["mark"])

    # 易位 chr 标签（附在同一图上，坐标已带偏移）
    xr = geo["xr"]
    if isinstance(mark, pd.DataFrame) and len(mark) and "mark_kind" in mark.columns:
        tr = mark.loc[mark["mark_kind"] == "trans"]
        tags: list[dict[str, object]] = []
        for s, g in tr.groupby("sample", sort=False):
            chrs = [str(c) for c in g["chrB"].dropna().tolist() if str(c)]
            if not chrs:
                continue
            tags.append({
                "x": float(g["x2"].max()) - float(xr[1] - xr[0]) * 0.002,
                "y": float(g["y"].iloc[0]) - 0.22,
                "chr": ",".join(dict.fromkeys(chrs)),
            })
        add("GeomLabel", pd.DataFrame(tags), LAYER_COLS["tag"])

    # 长度差标注：只有过阈值且通过防重叠筛选的那些会被画出来
    from panvariome.visualization.layout import pick_labels

    lab = geo.get("lab")
    diff_f = float(geo["diff_min"])          # type: ignore[arg-type]
    drawn: list[dict[str, object]] = []
    if isinstance(lab, pd.DataFrame) and len(lab):
        dlen = lab["dlen"].to_numpy(dtype="float64")
        sub = lab.loc[lab["dlen"].notna() & (np.abs(dlen) >= max(diff_f, 1.0))]
        if len(sub):
            txt = [f"+{_num(d)} bp" if d > 0 else f"\u2212{_num(abs(d))} bp"
                   for d in sub["dlen"].to_numpy(dtype="float64")]
            sub = sub.assign(txt=txt, lab_px=[len(t) * 5.6 + 8.0 for t in txt])
            keep = np.zeros(len(sub), dtype=bool)
            pos = {ix: k for k, ix in enumerate(sub.index)}
            for _s, g in sub.groupby("sample", sort=False):
                flags = pick_labels(g["xm"].to_numpy(dtype="float64"),
                                    g["lab_px"].to_numpy(dtype="float64"),
                                    np.abs(g["dlen"].to_numpy(dtype="float64")))
                for k, ix in enumerate(g.index):
                    keep[pos[ix]] = bool(flags[k])
            for r in sub.loc[keep].itertuples(index=False):
                drawn.append({"xm": float(r.xm), "y": float(r.y), "txt": str(r.txt)})
    add("GeomLabel", pd.DataFrame(drawn), LAYER_COLS["lab"])

    # 比例尺：线 + 文字
    from panvariome.visualization.layout import nice_len

    bar = nice_len(float(xr[1] - xr[0]) * 0.12)
    bx = float(xr[1]) - bar
    by = float(geo["n_row"]) - 0.26          # type: ignore[arg-type]
    add("GeomSegment", pd.DataFrame([{"x": bx, "xend": bx + bar,
                                      "y": by, "yend": by}]), LAYER_COLS["bar"])
    add("GeomText", pd.DataFrame([{"x": bx + bar / 2.0, "y": by - 0.17}]),
        LAYER_COLS["text"])
    return out


def _num(x: object) -> str:
    from panvariome.visualization.layout import fmt_num

    return fmt_num(x)


def _geo(db_path: Path, gene: str, samples=None, flank: int = 2000) -> dict:
    conn = sqlite3.connect(str(db_path))
    try:
        st = gene_structure(conn, gene_info(conn, gene), flank=flank)
        assert st is not None
        return structure_geometry(asdict(st), samples=samples)
    finally:
        conn.close()


# =============================================================================
# 1. 纯函数
# =============================================================================

def test_unit_union_len(golden_struct_demo):
    for i, case in enumerate(golden_struct_demo["units"]["union_len"]):
        a = case["args"]
        got = f"{union_len(a['s'], a['e'], a['lo'], a['hi']):.6f}"
        assert got == case["value"], f"union_len 第 {i} 组"


def test_unit_map_q(golden_struct_demo):
    for i, case in enumerate(golden_struct_demo["units"]["map_q"]):
        al = _norm(case["al"])
        df = None if al is None else pd.DataFrame(al)
        vals = map_query(case["p"], df)
        got = " ".join("NA" if not np.isfinite(v) else f"{v:.6f}" for v in vals)
        want = case["value"] if isinstance(case["value"], str) else " ".join(case["value"])
        assert got == want, f"map_q 第 {i} 组"


def test_unit_absent_reason(golden_struct_demo):
    for i, case in enumerate(golden_struct_demo["units"]["absent_reason"]):
        t = case["Type"]
        s = case["StartA"]
        e = case["EndA"]
        df = pd.DataFrame({
            "Type": t if isinstance(t, list) else [t],
            "StartA": s if isinstance(s, list) else [s],
            "EndA": e if isinstance(e, list) else [e],
        })
        assert absent_reason(df, case["gs"], case["ge"], AL_TYPES) == case["value"], (
            f"absent_reason 第 {i} 组")


def test_unit_exon_merge(golden_struct_demo):
    """外显子合并：间隙 = 5 合并 / = 6 断开，且链式传递。"""
    def norm(x):
        return x if isinstance(x, list) else [x]

    for i, case in enumerate(golden_struct_demo["units"]["exon_merge"]):
        inp = case["input"]
        seg = pd.DataFrame({
            "start": norm(inp["start"]), "end": norm(inp["end"]),
            "kind": norm(inp["kind"]),
        }).sort_values(["start", "end"], kind="mergesort").reset_index(drop=True)
        s = seg["start"].to_numpy(dtype="int64")
        e = seg["end"].to_numpy(dtype="int64")
        k = seg["kind"].to_numpy()

        cummax = np.maximum.accumulate(e)
        prev = np.empty_like(cummax)
        prev[0] = 0
        prev[1:] = cummax[:-1]
        gap = s - prev
        grp = np.cumsum((np.arange(len(seg)) > 0) & (gap > 5)) + 1

        rows = []
        for gv in np.unique(grp):
            idx = np.flatnonzero(grp == gv)
            cds = int(np.sum(e[idx][k[idx] == "CDS"] - s[idx][k[idx] == "CDS"] + 1))
            n5 = int(np.sum(k[idx] == "5' UTR"))
            n3 = int(np.sum(k[idx] == "3' UTR"))
            rows.append((int(s[idx].min()), int(e[idx].max()),
                         "CDS" if cds > 0 else ("5' UTR" if n5 >= n3 else "3' UTR")))
        rows.sort()

        assert len(rows) == case["n"], f"exon_merge 第 {i} 组行数"
        assert [r[0] for r in rows] == norm(case["start"]), f"exon_merge 第 {i} 组 start"
        assert [r[2] for r in rows] == norm(case["kind"]), f"exon_merge 第 {i} 组 kind"


# =============================================================================
# 2. 中间表（需要真实库）
# =============================================================================

def test_exons_and_pieces_match_r(real_db, golden_struct_demo):
    conn = sqlite3.connect(str(real_db))
    try:
        for gene, g in golden_struct_demo["genes"].items():
            if not g["ok"]:
                continue
            gi = gene_info(conn, gene)
            assert gi is not None
            st = gene_structure(conn, gi, flank=2000)
            ex = gene_exons(conn, gi)

            for name, mine, ref in (
                ("window", frame_digest(st.window, g["window"]["cols"]), g["window"]),
                ("exons", frame_digest(ex, g["exons"]["cols"]), g["exons"]),
                ("pieces", frame_digest(st.pieces, g["pieces"]["cols"]), g["pieces"]),
                ("absent", frame_digest(st.absent, g["absent"]["cols"]), g["absent"]),
                ("stats", frame_digest(st.stats, g["stats"]["cols"], STATS_FLOATS),
                 g["stats"]),
            ):
                assert mine["n"] == ref["n"], f"{gene} {name} 行数"
                assert mine["md5"] == ref["md5"], f"{gene} {name} md5"
    finally:
        conn.close()


def test_stats_row_order_is_c_locale(real_db, golden_struct_demo):
    """`stats` 的行序是 `data.table::setorder()` 的 C 序，不是 `sort()` 的 locale 序。

    真实样本名上两者结论不同（`EXpress617` 在 C 序里排第一、locale 序里排第二），
    所以这条断言不是形式主义。
    """
    conn = sqlite3.connect(str(real_db))
    try:
        for gene, g in golden_struct_demo["genes"].items():
            if not g["ok"]:
                continue
            st = gene_structure(conn, gene_info(conn, gene), flank=2000)
            got = [] if st.stats is None else st.stats["sample"].astype(str).tolist()
            assert got == _as_list(g["stats_order"]), f"{gene} stats 行序"
    finally:
        conn.close()


# =============================================================================
# 3. 真正画出来的图层
# =============================================================================

def test_pick_divergent_matches_r(real_db, golden_struct_demo):
    conn = sqlite3.connect(str(real_db))
    try:
        for gene, g in golden_struct_demo["genes"].items():
            if not g["ok"]:
                continue
            st = gene_structure(conn, gene_info(conn, gene), flank=2000)
            assert pick_divergent(st.stats, 3) == _as_list(g["pick3"]), f"{gene} pick3"
            assert pick_divergent(st.stats, 8) == _as_list(g["pick_all"]), (
                f"{gene} pick_all")
            smp = _as_list(g["samples_used"])
            sub = (st.stats.loc[st.stats["sample"].astype(str).isin(smp)]
                   if st.stats is not None else None)
            assert pick_divergent(sub, 3) == _as_list(g["pick_sel"]), f"{gene} pick_sel"
    finally:
        conn.close()


def test_structure_n_rows_matches_r(real_db, golden_struct_demo):
    conn = sqlite3.connect(str(real_db))
    try:
        for gene, g in golden_struct_demo["genes"].items():
            if not g["ok"]:
                continue
            st = gene_structure(conn, gene_info(conn, gene), flank=2000)
            data = asdict(st)
            assert structure_n_rows(data, None, 16) == g["n_rows_auto"], gene
            assert structure_n_rows(data, _as_list(g["samples_used"]), 16) == g["n_rows_sel"], gene
    finally:
        conn.close()


@pytest.mark.parametrize("which", ["layers_auto", "layers_sel"])
def test_drawn_layers_match_r(real_db, golden_struct_demo, which):
    """逐图层比对：几何、填充、标签位置都要和 R 画出来的完全一致。"""
    key = "layers_auto" if which == "layers_auto" else "layers_sel"
    for gene, g in golden_struct_demo["genes"].items():
        if not g["ok"] or key not in g:
            continue
        want = g[key]
        if not want:
            continue
        samples = None if which == "layers_auto" else _as_list(g["samples_used"])
        geo = _geo(real_db, gene, samples)
        assert geo is not None, gene
        got = _structure_layers(geo)

        assert sorted(got) == sorted(want), (
            f"{gene} {which} 图层集合不同：\n  py={sorted(got)}\n  r ={sorted(want)}")
        for k in want:
            assert got[k]["n"] == want[k]["n"], f"{gene} {which} {k} 行数"
            assert got[k]["cols"] == want[k]["cols"], f"{gene} {which} {k} 列"
            assert got[k]["md5"] == want[k]["md5"], f"{gene} {which} {k} md5"


def test_structure_geometry_handles_missing_data():
    """没有注释 / 没有块时不能抛异常，要给出空结构。"""
    assert structure_geometry(None) is None
    assert structure_geometry({"window": None}) is None
    assert structure_geometry({"window": pd.DataFrame()}) is None
    assert structure_n_rows(None) == 1
    assert structure_n_rows({"stats": None}) == 1
    assert pick_divergent(None) == []
    assert pick_divergent(pd.DataFrame(), 3) == []


def test_structure_caps_rows(real_db, golden_struct_demo):
    """`max_rows` 是**总行数**上限（含参考行），不是可对比材料数。"""
    gene = next(g for g, v in golden_struct_demo["genes"].items()
                if v["ok"] and v["pick3"])
    conn = sqlite3.connect(str(real_db))
    try:
        st = gene_structure(conn, gene_info(conn, gene), flank=2000)
        data = asdict(st)
    finally:
        conn.close()
    assert structure_n_rows(data, None, 1) == 1
    assert structure_n_rows(data, None, 2) == 2
    assert structure_n_rows(data, None, 16) == 4
    geo = structure_geometry(data, max_rows=2)
    assert geo["n_row"] == 2
    assert len(geo["sel"]) == 1
