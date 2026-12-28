"""查询层与矩阵的黄金比对（R 版生成的 `tests/golden/query_*.json`）。

两组输入：
* `query_demo.json` —— 分发版库（268 MB，画面小、跑得快）；
* `query_full.json` —— 全量库（3.8 GB，15 样本、单基因窗口近 800 条命中），标 `slow`。

比对口径与 `make_golden_query.R` 完全一致：格式化整行后按 C 序排序再取 md5。
逐项覆盖 `hits / summary / region_summary / svs / mat / wide(全量 + 按基因)`，
其中 `wide` 含列顺序（列顺序变了 md5 也会变）。
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "golden"))

from _digest import frame_digest  # noqa: E402

from panvariome.core.database import open_db  # noqa: E402
from panvariome.sv import matrix as M  # noqa: E402
from panvariome.sv import query as Q  # noqa: E402

HIT_COLS = ["sample", "chr", "start", "end", "type", "class", "len", "id", "n_samples", "region"]
MGENE_COLS = ["Gene", *HIT_COLS]
SVS_COLS = ["Gene", "chr", "cl", "start", "end", "type", "sv_ord", "label"]
MAT_COLS = ["Gene", "cl", "sample", "sv_ord", "label"]
EV_COLS = ["Gene", "chr", "sample", "type", "start", "end", "len", "region", "n_rec"]
WIN_COLS = ["Gene", "chr", "gene_start", "gene_end", "strand", "win_start", "win_end"]


def _check_insdel(conn, golden: dict, flank: int, samples: list[str]) -> None:
    """基因片段与 INS/DEL 轨道（`gb_gene_segments` / `gb_gene_insdel`）。"""
    gene = golden["gene"]
    seg = Q.gene_segments(conn, gene)
    _cmp("segments", frame_digest(seg, ["start", "end", "kind", "Gene"]), golden["segments"])

    info = Q.gene_info(conn, gene)
    for key, len_min in (("len_min0", 0), ("len_min100", 100)):
        exp = golden[key]
        out = Q.gene_insdel(conn, [info], flank=flank, len_min=len_min, all_samples=samples)
        assert out is not None
        _cmp(f"{key} events", frame_digest(out["events"], EV_COLS, ["len"]), exp["events"])
        _cmp(f"{key} window", frame_digest(out["window"], WIN_COLS), exp["window"])
        assert out["all_samples"] == list(exp["all_samples"])
        assert out["n_all"] == exp["n_all"]


def _cmp(label: str, got: dict, exp: dict) -> None:
    assert got["n"] == exp["n"], f"{label}: 行数 {got['n']} != {exp['n']}"
    assert got["md5"] == exp["md5"], f"{label}: md5 不一致"


def _check_gene(conn, gene: str, exp: dict, flank: int) -> None:
    r = Q.query_gene(conn, gene, flank)
    assert r.ok == exp["ok"]
    if not exp["ok"]:
        return
    _cmp(f"{gene} hits", frame_digest(r.hits, HIT_COLS, ["len"]), exp["hits"])
    if r.hits is None:
        assert exp["hits"]["n"] == 0
        return
    _cmp(f"{gene} summary", frame_digest(r.summary, ["sample", "type", "n"]), exp["summary"])
    _cmp(f"{gene} region", frame_digest(r.region_summary, ["region", "n"]),
         exp["region_summary"])


def _check_matrix(conn, hits, samples, tol: tuple[int, int], exp: dict) -> None:
    m = M.build_presence_matrix(hits, tol[0], tol[1], samples)
    assert m is not None
    assert m.n_sv == exp["n_sv"]
    _cmp("svs", frame_digest(m.svs, SVS_COLS), exp["svs"])
    _cmp("mat", frame_digest(m.mat, MAT_COLS), exp["mat"])
    wide = M.matrix_wide(m, merged=True)
    _cmp("wide", frame_digest(wide), exp["wide"])
    for gene, e in exp["by_gene"].items():
        _cmp(f"wide[{gene}]", frame_digest(M.matrix_wide(m, merged=False, gene=gene)), e)


def _run(golden: dict, db_path: Path) -> None:
    genes = golden["args"]["genes"]
    flank = golden["args"]["flank"]
    with open_db(db_path) as conn:
        for gene in genes:
            _check_gene(conn, gene, golden["genes"][gene], flank)

        multi = Q.query_genes(conn, genes, flank)
        assert multi.n_genes == golden["multi"]["n_genes"]
        assert multi.n_found == golden["multi"]["n_found"]
        exp_nf = golden["multi"]["not_found"]
        exp_nf = [exp_nf] if isinstance(exp_nf, str) else list(exp_nf)
        assert list(multi.not_found) == exp_nf
        _cmp("multi hits", frame_digest(multi.hits, MGENE_COLS, ["len"]), golden["multi"]["hits"])
        _cmp("multi summary",
             frame_digest(multi.summary, ["Gene", "sample", "type", "n"]),
             golden["multi"]["summary"])
        _cmp("multi region",
             frame_digest(multi.region_summary, ["Gene", "region", "n"]),
             golden["multi"]["region_summary"])

        samples = Q.sample_names(conn)
        assert samples == list(golden["samples"]), "样本全集（列顺序）与 R 版不同"

        _check_insdel(conn, golden["insdel"], flank, samples)
        _check_matrix(conn, multi.hits, samples, (100, 100), golden["matrix"])
        _check_matrix(conn, multi.hits, samples, (0, 0), golden["matrix_tol0"])


@pytest.mark.golden
def test_query_and_matrix_golden_demo(real_db, golden_query_demo):
    """分发版库：3 个有命中基因 + 1 个零命中 + 1 个不存在。"""
    _run(golden_query_demo, real_db)


@pytest.mark.golden
@pytest.mark.slow
def test_query_and_matrix_golden_full(full_db, golden_query_full):
    """全量库（15 样本）：单基因最多 791 条命中、403 个簇。"""
    _run(golden_query_full, full_db)


@pytest.mark.golden
def test_golden_covers_tricky_paths(golden_query_demo):
    """黄金值本身要覆盖到易错分支，否则「全绿」说明不了问题。"""
    hits = [v["hits"]["n"] for v in golden_query_demo["genes"].values()]
    assert max(hits) > 0, "至少要有一个基因有命中"
    assert 0 in hits, "至少要有一个零命中基因（空状态分支）"
    assert not all(v["ok"] for v in golden_query_demo["genes"].values()), \
        "至少要有一个不存在的基因（not_found 分支）"
    region_rows = sum(v["region_summary"]["n"] for v in golden_query_demo["genes"].values())
    assert region_rows > 0, "区域汇总不能全空"
    assert golden_query_demo["matrix"]["n_sv"] > 0
    # 容差 0 与 100 的簇数必须不同，否则这组黄金值验证不到「合并」这件事
    assert golden_query_demo["matrix"]["n_sv"] != golden_query_demo["matrix_tol0"]["n_sv"]
