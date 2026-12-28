"""P5 绘图的黄金比对：版式标量、INS/DEL 轨道几何、矩阵网格、长度密度。

黄金值由 `tests/golden/make_golden_plot.R` 用 **R 版原始实现** 生成：

* 标量与表（`GB_FACET_*`、`.gb_pick_labels`、`.gb_nice_len`、`.gb_fmt_num`、
  `gb_facet_height`、`gb_facet_pick`、`syri_chr_levels`、`.gb_sample_order`）
  直接调函数取值；
* 轨道几何与矩阵网格**从 ggplot 对象里取**（`p$layers[[i]]$data` 与
  `ggplot_build()$layout$panel_params`），拿到的是 R 真实绘制用的坐标；
* 密度曲线走 `syri_length_density_data()`，按相对容差比（R 用 FFT 分箱近似）。

两组输入：`plot_demo.json`（分发版库）与 `plot_full.json`（全量库，矩阵触发
行数预算、轨道 205 个事件）。
"""

from __future__ import annotations

import hashlib
import json
import sqlite3
from pathlib import Path

import numpy as np
import pytest

from panvariome.core.database import open_db
from panvariome.sv import matrix as M
from panvariome.sv import query as Q
from panvariome.visualization import genome, heatmap, layout, stats

GOLDEN_DIR = Path(__file__).resolve().parents[1] / "golden"

DEMO_GENES = ["BnaC03G0029800ZS", "BnaC03G0009600ZS", "BnaC03G0001300ZS"]


# -----------------------------------------------------------------------------
# 夹具
# -----------------------------------------------------------------------------

@pytest.fixture(scope="module", params=["demo", "full"])
def case(request: pytest.FixtureRequest):
    """(库路径, 黄金值, flank)：demo = 分发版 268 MB，full = 全量库 3.8 GB。"""
    name = request.param
    golden_path = GOLDEN_DIR / f"plot_{name}.json"
    if not golden_path.exists():
        pytest.skip(f"黄金值不存在，先运行 make_golden_plot.R：{golden_path}")
    golden = json.loads(golden_path.read_text(encoding="utf-8"))
    db_name = "gene_browser.db" if name == "demo" else "gene_browser.full.db"
    db = Path(r"D:\syri\syri_suite\db") / db_name
    if not db.exists():
        pytest.skip(f"库不存在，跳过：{db}")
    return db, golden


def _samples(conn: sqlite3.Connection) -> list[str]:
    """与 R 版 `sort(unique(sample))` 同序（en_US 大小写不敏感）。"""
    return Q.sort_sample_names(
        [r[0] for r in conn.execute("SELECT DISTINCT sample FROM agg_sample")]
    )


# -----------------------------------------------------------------------------
# 1. 标量工具
# -----------------------------------------------------------------------------

def test_fmt_num(case):
    _, golden = case
    got = [layout.fmt_num(v) for v in golden["fmt_num"]["input"]]
    assert got == list(golden["fmt_num"]["out"])


def test_nice_len(case):
    _, golden = case
    got = [layout.nice_len(float(v)) for v in golden["nice_len"]["input"]]
    assert got == pytest.approx([float(x) for x in golden["nice_len"]["out"]])


def test_pick_labels(case):
    _, golden = case
    for i, cs in enumerate(golden["pick_labels"]):
        got = layout.pick_labels(cs["cx"], cs["w"], cs["prio"])
        assert [bool(x) for x in got] == [bool(x) for x in cs["keep"]], f"第 {i} 组标签取舍不同"


def test_facet_height(case):
    _, golden = case
    got = [layout.facet_height(n) for n in golden["facet_height"]["n"]]
    assert got == [int(x) for x in golden["facet_height"]["out"]]


def test_facet_pick(case):
    _, golden = case
    inputs = [
        (["g1", "g2", "g3", "g4", "g5"], 12, None, None),
        (["g1", "g2", "g3", "g4", "g5"], 3, None, None),
        (["g1", "g2", "g3", "g4", "g5"], 12, [50, 80, 10, 200, 5], 120),
        (["g1", "g2", "g3", "g4", "g5"], 12, [50, 80, 10, 200, 5], 1000),
        (["a", "a", "b"], 12, None, None),
    ]
    for (genes, max_genes, sizes, max_total), exp in zip(inputs, golden["facet_pick"]):
        got = layout.facet_pick(genes, max_genes=max_genes, sizes=sizes, max_total=max_total)
        assert list(got["genes"]) == list(exp["genes"])
        for k in ("n_all", "n_show", "dropped"):
            assert got[k] == exp[k], f"facet_pick.{k}"
        assert bool(got["budget_hit"]) == bool(exp["budget_hit"])


def test_chr_levels(case):
    _, golden = case
    assert layout.chr_levels(golden["chr_levels"]["input"]) == list(golden["chr_levels"]["out"])


def test_sample_order(case):
    _, golden = case
    order = layout.sample_order(golden["sample_order"]["counts"])
    assert order == list(golden["sample_order"]["out"])


# -----------------------------------------------------------------------------
# 2. 长度密度
# -----------------------------------------------------------------------------

def _density_inputs(conn: sqlite3.Connection) -> tuple[dict, list[str]]:
    """按 `make_golden_plot.R` 的同一口径取真实长度向量。"""
    spec = conn.execute(
        "SELECT sample, type, COUNT(*) AS n FROM sv "
        "WHERE type IN ('DEL','INS') AND len > 500 "
        "GROUP BY sample, type HAVING n > 300 ORDER BY sample, type LIMIT 4"
    ).fetchall()
    len_by_file: dict[str, dict[str, list[float]]] = {}
    types: list[str] = []
    for sample, typ, _n in spec:
        rows = conn.execute(
            "SELECT len FROM sv WHERE sample = ? AND type = ? AND len > 500 "
            "ORDER BY rowid LIMIT 2000",
            (sample, typ),
        ).fetchall()
        len_by_file.setdefault(str(sample), {})[str(typ)] = [float(r[0]) for r in rows]
        if str(typ) not in types:
            types.append(str(typ))
    return len_by_file, types


def test_density_curves(case):
    db, golden = case
    exp = golden["density"]
    with open_db(db) as conn:
        len_by_file, types = _density_inputs(conn)
    got = stats.length_density_data(len_by_file, types, adjust=1.0, lo=1.0, hi=float("inf"))
    assert got["msg"] == exp["msg"]
    assert dict(got["n_by_type"]) == {k: int(v) for k, v in (exp["n_by_type"] or {}).items()}
    if exp["data"] is None:
        assert got["data"] is None
        return

    d = got["data"]
    peak = float(d["Dens"].max())
    checked = 0
    for row in exp["data"]:
        sub = d[(d["Sample"] == row["Sample"]) & (d["Type"] == row["Type"])]
        assert len(sub) == stats.DENSITY_N
        lens = sub["Len"].to_numpy(float)
        dens = sub["Dens"].to_numpy(float)
        pos = int(np.argmin(np.abs(lens - float(row["Len"]))))
        assert lens[pos] == pytest.approx(float(row["Len"]), rel=1e-9)
        exp_d = float(row["Dens"])
        # R 用 FFT 分箱近似（`density()` 默认 binned 路径），Python 用直接核对求和，
        # 两者在尾部相对差可到 1%，但绝对值始终 ≤ 峰值的 0.03%；峰值附近相对差 <0.5%。
        assert abs(dens[pos] - exp_d) <= 2e-3 * peak, (
            f"{row['Sample']}/{row['Type']} @ {row['Len']:.1f} bp: "
            f"{dens[pos]:.6g} != {exp_d:.6g}")
        if exp_d > 0.05 * peak:
            assert dens[pos] == pytest.approx(exp_d, rel=5e-3)
            checked += 1
    assert checked > 0


# -----------------------------------------------------------------------------
# 3. INS / DEL 轨道几何
# -----------------------------------------------------------------------------

def test_insdel_geometry(case):
    db, golden = case
    exp = golden["insdel"]
    flank = int(golden["args"]["flank"])
    with open_db(db) as conn:
        samples = _samples(conn)
        info = Q.gene_info(conn, exp["gene"])
        assert info is not None
        data = Q.gene_insdel(conn, [info], flank=flank, len_min=0, all_samples=samples)
    assert data is not None

    geo = genome.insdel_geometry(data, order_by="n", only_event=False, len_min=0,
                                plot_px=float(exp["plot_px"]), ref_name="ZS11")
    assert geo is not None
    assert int(geo["n_lane"]) == int(exp["n_lane"])
    assert list(geo["y_lab"]) == list(exp["y_lab"])

    ev = geo["events"]
    assert len(ev) == len(exp["events"]), "轨道事件数不同"
    by_did = {str(r["did"]): r for _, r in ev.iterrows()}
    for e in exp["events"]:
        assert e["did"] in by_did, f"缺少事件 {e['did']}"
        r = by_did[e["did"]]
        assert str(r["lab"]) == e["lab"]
        assert int(r["lab_rank"]) == int(e["lab_rank"])
        assert bool(r["show_lab"]) == bool(e["show_lab"])
        assert str(r["tip"]) == e["tip"]
        assert float(r["y"]) == pytest.approx(float(e["y"]))
        assert float(r["x1"]) == pytest.approx(float(e["x1"]), abs=1e-6)
        assert float(r["x2"]) == pytest.approx(float(e["x2"]), abs=1e-6)
        assert float(r["w_px"]) == pytest.approx(float(e["w_px"]), rel=1e-9)
        assert float(r["centre_px"]) == pytest.approx(float(e["centre_px"]), rel=1e-9)
        assert float(r["lab_px"]) == pytest.approx(float(e["lab_px"]), rel=1e-9)

    # 只比「哪些事件最终有标注」，比位置更贴近看得到的差别
    got_labelled = sorted(str(x) for x in ev.loc[ev["show_lab"].astype(bool), "lab"])
    exp_labelled = sorted(x["lab"] for x in exp["labelled"])
    assert got_labelled == exp_labelled


# -----------------------------------------------------------------------------
# 4. 存在 / 缺失矩阵的绘图网格
# -----------------------------------------------------------------------------

def _tiles_md5(rows: list[tuple[str, str, str, int]]) -> str:
    """与 R 侧同法：(Gene, label, sample) 升序、制表符、LF，取 md5。"""
    body = "".join(f"{g}\t{l}\t{s}\t{p}\n" for g, l, s, p in sorted(rows))
    return hashlib.md5(body.encode("utf-8")).hexdigest()


def test_matrix_grid(case):
    db, golden = case
    exp = golden["matrix"]
    flank = int(golden["args"]["flank"])
    with open_db(db) as conn:
        samples = _samples(conn)
        multi = Q.query_genes(conn, golden["args"]["genes"], flank=flank)
    m = M.build_presence_matrix(multi.hits, pos_tol=100, len_tol=100, all_samples=samples)
    assert m is not None
    assert int(m.n_sv) == int(exp["n_sv"])

    info = heatmap.matrix_grid(m)
    assert info is not None
    assert list(info["samples"]) == list(exp["x_lab"])
    grid = info["grid"]
    rows = [(str(r["Gene"]), str(r["label"]), str(r["sample"]), int(r["present"]))
            for _, r in grid.iterrows()]
    assert len(rows) == int(exp["n_tiles"])
    assert _tiles_md5(rows) == exp["tiles_md5"]
    if exp["tiles"]:
        got = {(g, l, s): p for g, l, s, p in rows}
        for t in exp["tiles"]:
            key = (t["Gene"], t["label"], t["sample"])
            assert key in got, f"缺少格子 {key}"
            assert got[key] == int(t["present"]), f"格子 {key} 的有无不同"
