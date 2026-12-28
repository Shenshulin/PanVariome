"""P6 泛基因组输入层：与 R 版逐值比对（黄金值由 `make_golden_og.R` 生成）。

覆盖三块：
1. **FASTA 读写与校验**（`pangenome.fasta`）—— R 的 `og_validate_fasta` 全族；
2. **RBH 聚类**（`pangenome.rbh`）—— `og_pairs_cluster` 的顺序口径；
3. **OrthoFinder 结果导入**（`pangenome.orthofinder`）—— 定位 / 解析 / 交叉校验 /
   写出 / 主转换。

比对口径说明：错误与提示文案里「字符×次数」的**排列顺序**两边不同（R 按 locale
排序 `table()` 的名字，Python 按码位），所以这类文案先做归一化再比 —— 字符与计数
本身仍逐项比对（`bad_chars` / `amb_chars` 按名字-值对比较，与顺序无关）。
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from panvariome.pangenome import fasta as F
from panvariome.pangenome import orthofinder as O
from panvariome.pangenome import family as F2
from panvariome.pangenome import rbh as R

from tests.golden._digest import frame_digest

# =============================================================================
# 辅助
# =============================================================================

_TOKEN = re.compile(r"[^\s：。]+×\d+")


def _as_list(v) -> list:
    """jsonlite 的 `auto_unbox` 会把长度 1 的数组写成裸标量。"""
    if v is None:
        return []
    return v if isinstance(v, list) else [v]


def _norm_chars(msg: str) -> str:
    """把文案里连续的「字符×次数」排成固定顺序（两边 locale 不同，只归一化顺序）。"""
    runs: list[list[re.Match]] = []
    cur: list[re.Match] = []
    last = None
    for m in _TOKEN.finditer(msg):
        if last is not None and m.start() == last + 1:
            cur.append(m)
        else:
            if cur:
                runs.append(cur)
            cur = [m]
        last = m.end()
    if cur:
        runs.append(cur)
    if not runs:
        return msg
    out, prev = [], 0
    for run in runs:
        out.append(msg[prev:run[0].start()])
        out.append(" ".join(sorted(m.group(0) for m in run)))
        prev = run[-1].end()
    out.append(msg[prev:])
    return "".join(out)


def _norm_msgs(v) -> list[str]:
    return [_norm_chars(m) for m in _as_list(v)]


def _fixture(og_fixtures: Path, name: str) -> str:
    return str(og_fixtures / name)


def _lim_str(v: float) -> str:
    return "Inf" if v == float("inf") else f"{v:.0f}"


def _lf(text: str) -> str:
    """R 在 Windows 上写 CRLF，这里统一成 LF 再比（Python 侧一律写 LF）。"""
    return text.replace("\r\n", "\n")


# =============================================================================
# 1. FASTA 读取
# =============================================================================

def test_limits_match_r(golden_og):
    g = golden_og["limits"]
    assert {k: _lim_str(v) for k, v in F.OG_LIMITS.items()} == g["og"]
    assert {k: _lim_str(v) for k, v in F.OG_FAMILY_LIMITS.items()} == g["family"]
    assert sorted(F.ALLOWED_AA) == sorted(_as_list(g["allowed_aa"]))
    assert list(F.AMBIGUOUS_AA) == _as_list(g["ambiguous"])
    # R 的 `.OG_STRUCTURAL_CHARS` 里 ">" 出现了两次（`strsplit(">|<>...")` 的原文），
    # 用集合比更贴近语义
    assert set(F.STRUCTURAL_CHARS) == set(_as_list(g["structural"]))
    assert list(F.RESERVED_NAMES) == _as_list(g["reserved"])
    assert list(F.FASTA_EXT) == _as_list(g["ext"])


@pytest.mark.parametrize("case", ["ok", "glued", "dup", "missing"])
def test_read_fasta_matches_r(golden_og, og_fixtures, case):
    g = golden_og["fasta_read"][case]
    path = _fixture(og_fixtures, str(g["path"]))
    fa = F.read_fasta(path)
    assert len(fa) == g["n"]
    assert fa.ids == _as_list(g["ids"])
    assert fa.seqs == _as_list(g["seqs"])
    assert F.fasta_ids(path) == (_as_list(g["ids_only"]))


def test_read_fasta_keeps_duplicate_ids(og_fixtures):
    """R 的带名字符向量允许重名，校验层要靠 `anyDuplicated(names())` 抓重复。"""
    fa = F.read_fasta(_fixture(og_fixtures, "dup.faa"))
    assert fa.ids == ["a|1", "a|2", "a|1"]
    assert fa.get("a|1") == "MKAVLQRTEDKR"        # 重复 ID 取第一个


def test_write_subset_matches_r(golden_og, og_fixtures, tmp_path):
    g = golden_og["subset"]
    out = tmp_path / "subset.faa"
    res = F.write_subset(_fixture(og_fixtures, "ok.faa"), ["r3", "r1", "zzz"], out)
    assert res["ok"] is g["res"]["ok"]
    assert res["n_written"] == g["res"]["n_written"]
    assert res["n_missing"] == g["res"]["n_missing"]
    want = (og_fixtures / str(g["file"])).read_text(encoding="utf-8")
    assert _lf(out.read_text(encoding="utf-8")) == _lf(want)


# =============================================================================
# 2. 蛋白 / 核酸判定
# =============================================================================

@pytest.mark.parametrize("case", ["ok", "ok2", "nucleic", "badchar", "amb", "glued", "tiny"])
def test_is_protein_matches_r(golden_og, og_fixtures, case):
    g = golden_og["protein"][case]
    got = F.is_protein(_fixture(og_fixtures, f"{case}.faa"))
    assert got["ok"] is g["ok"]
    assert got["nucleic"] is g["nucleic"]
    assert got["checked"] == g["checked"]
    if g["frac"] is None:
        assert "frac" not in got
    else:
        assert f'{float(got["frac"]):.10g}' == g["frac"]


# =============================================================================
# 3. 参考蛋白校验
# =============================================================================

@pytest.mark.parametrize("case", ["ok", "nucleic", "dup", "missing", "noheader"])
def test_validate_ref_matches_r(golden_og, og_fixtures, case):
    g = golden_og["ref"][case]
    name = "nope.faa" if case == "missing" else f"{case}.faa"
    if case == "noheader":
        name = "noheader.txt"
    got = F.validate_ref(_fixture(og_fixtures, name))
    assert got["ok"] is g["ok"]
    assert got["errors"] == _as_list(g["errors"])
    assert got["warnings"] == _as_list(g["warnings"])
    assert got["n_seq"] == g["n_seq"]
    assert got["ids"] == _as_list(g["ids"])
    assert got["nucleic"] is g["nucleic"]
    assert bool(got["path"] == "") is g["path_is_empty"]


# =============================================================================
# 4. 单文件深度扫描（全部 11 个样本）
# =============================================================================

SCAN_CASES = ["ok", "ok2", "glued", "dup", "nucleic", "empty", "badchar",
              "amb", "tiny", "noheader", "firstline"]


@pytest.mark.parametrize("case", SCAN_CASES)
def test_validate_fasta_matches_r(golden_og, og_fixtures, case):
    g = golden_og["scan"][case]
    path = _fixture(og_fixtures, str(g["file"]))
    got = F.validate_fasta(path, compute_hash=False)
    info = got["info"]

    assert got["ok"] is g["ok"]
    assert info["n_seq"] == g["n_seq"]
    assert info["n_dup"] == g["n_dup"]
    assert info["n_empty_seq"] == g["n_empty_seq"]
    assert info["len_min"] == g["len_min"]
    assert info["len_max"] == g["len_max"]
    assert (None if info["len_mean"] is None else f'{float(info["len_mean"]):.10g}') == g["len_mean"]
    assert f'{float(info["bytes"]):.0f}' == g["bytes"]
    assert info["glued"] is g["glued"]
    assert list(info["glued_at"]) == _as_list(_as_list(g["glued_at"]))
    assert info["n_bad"] == g["n_bad"]

    # 名字-计数对（与排列顺序无关）；R 侧是 NULL 时 JSON 里直接没有这个键
    assert dict(info["bad_chars"]) == dict(zip(_as_list(g.get("bad_names")),
                                               _as_list(g["bad_chars"])))
    assert dict(info["amb_chars"]) == dict(zip(_as_list(g.get("amb_names")),
                                               _as_list(g["amb_chars"])))

    assert _norm_msgs(got["errors"]) == _norm_msgs(g["errors"])
    assert _norm_msgs(got["warnings"]) == _norm_msgs(g["warnings"])


def test_validate_fasta_rejects_glued_header(og_fixtures):
    """header 粘连必须**硬拒绝**：diamond makedb 遇到它会静默卡死。"""
    got = F.validate_fasta(_fixture(og_fixtures, "glued.faa"))
    assert got["ok"] is False
    assert got["info"]["glued"] is True
    assert got["info"]["glued_at"] == [2]
    assert any("未独占一行" in e for e in got["errors"])


def test_validate_fasta_counts_header_only_sequence(og_fixtures):
    """只有 header 没有残基的序列要按 0 计入长度统计（否则会被漏计）。"""
    got = F.validate_fasta(_fixture(og_fixtures, "tiny.faa"))
    assert got["info"]["n_seq"] == 3
    assert got["info"]["len_min"] == 0
    assert got["info"]["n_empty_seq"] == 1


# =============================================================================
# 5. 物种名与文件名推断
# =============================================================================

def test_species_name_matches_r(golden_og):
    for g in golden_og["names"]:
        got = F.check_species_name(g["input"])
        assert got["ok"] is g["ok"], g["input"]
        assert got["name"] == g["name"]
        assert got["errors"] == _as_list(g["errors"])


def test_species_from_filename_matches_r(golden_og):
    for case in golden_og["filenames"]:
        assert F.species_from_filename(case["input"]) == case["out"], case["input"]


# =============================================================================
# 6. 批量校验
# =============================================================================

def _batch_cases(og_fixtures: Path):
    ok = _fixture(og_fixtures, "ok.faa")
    ok2 = _fixture(og_fixtures, "ok2.faa")
    return {
        "ok": dict(files=[ok, ok2], species=["SpA", "SpB"], threads=2, estimate=True),
        "dup": dict(files=[ok, ok2], species=["SpA", "spa"], threads=2, estimate=False),
        "infer": dict(files=[ok, ok2], species=None, threads=1, estimate=False),
        "one": dict(files=[ok], species=["SpA"], threads=2, estimate=True),
        "none": dict(files=[], species=None, threads=2, estimate=True),
        "thr": dict(files=[ok, ok2], species=["SpA", "SpB"], threads=99,
                    max_threads=8, estimate=False),
    }


@pytest.mark.parametrize("case", ["ok", "dup", "infer", "one", "none", "thr"])
def test_validate_inputs_matches_r(golden_og, og_fixtures, case):
    g = golden_og["batch"][case]
    got = F.validate_inputs(**_batch_cases(og_fixtures)[case])

    assert got["ok"] is g["ok"]
    assert got["errors"] == _norm_msgs(g["errors"])
    assert _norm_msgs(got["errors"]) == _norm_msgs(g["errors"])
    assert _norm_msgs(got["warnings"]) == _norm_msgs(g["warnings"])
    assert got["species"] == _as_list(g["species"])

    if g["totals"] is None:
        assert got["totals"] is None
    else:
        t = g["totals"]
        assert got["totals"]["n_files"] == t["n_files"]
        assert got["totals"]["n_seq"] == t["n_seq"]
        assert f'{float(got["totals"]["bytes"]):.0f}' == t["bytes"]
        assert got["totals"]["len_min"] == t["len_min"]
        assert got["totals"]["len_max"] == t["len_max"]

    assert _norm_chars(F.validate_report(got)) == _norm_chars(g["report"])

    man = F.input_manifest(got)
    if man is not None and len(man):
        cols = _as_list(g["manifest_cols"])
        assert frame_digest(man, cols, formats={"bytes": "%.0f", "len_mean": "%.1f"})["md5"] \
            == g["manifest"]
    else:
        assert g["manifest"] is None


def test_estimate_seconds_matches_r(golden_og):
    for case in golden_og["estimate"]:
        got = F.estimate_seconds(case["n"], case["sp"])
        assert got == case["text"], (case["n"], case["sp"])
        if case["n"] == 0:
            assert got is None


# =============================================================================
# 7. RBH 聚类
# =============================================================================

def test_pair_index_matches_r(golden_og):
    g = golden_og["pairs"]
    idx = R.pair_index(5)
    assert [[row.i, row.j] for row in idx.itertuples(index=False)] == [
        [v["i"], v["j"]] for v in g["n5"]]
    assert len(R.pair_index(0)) == g["n0"]
    assert len(R.pair_index(1)) == g["n1"]


def _rbh_nodes(golden_og) -> dict[str, str]:
    names = _as_list(golden_og["rbh"]["node_names"])
    vals = _as_list(golden_og["rbh"]["nodes"])
    return dict(zip(names, vals))


def _rbh_pairs(rows: list[tuple[str, str, str, str]]) -> pd.DataFrame:
    return pd.DataFrame(rows, columns=["q_sp", "q_id", "s_sp", "s_id"])


RBH_CASES = {
    "case1": [("SpA", "a1", "SpB", "b1"), ("SpA", "a2", "SpB", "b2"),
              ("SpB", "b1", "SpC", "c1")],
    "case2": [("SpA", "a1", "SpA", "a2"), ("SpA", "a2", "SpA", "a3"),
              ("SpA", "a3", "SpC", "c1"), ("SpC", "c1", "SpC", "c2")],
    "case3": [("Xx", "z1", "Yy", "z2")],
    "case4": [],
}


@pytest.mark.parametrize("case", ["case1", "case2", "case3", "case4"])
def test_cluster_pairs_matches_r(golden_og, case):
    g = golden_og["rbh"][case]
    got = R.cluster_pairs(_rbh_nodes(golden_og), _rbh_pairs(RBH_CASES[case]))
    assert got["clusters"] == [list(v) for v in _as_list(g["clusters"])]
    assert got["unassigned"] == _as_list(g["unassigned"])


def test_cluster_pairs_empty_nodes_matches_r(golden_og):
    g = golden_og["rbh"]["empty_nodes"]
    got = R.cluster_pairs({}, _rbh_pairs(RBH_CASES["case1"]))
    assert got["clusters"] == _as_list(g["clusters"])
    assert got["unassigned"] == _as_list(g["unassigned"])


def test_cluster_pairs_single_node_matches_r(golden_og):
    g = golden_og["rbh"]["single"]
    got = R.cluster_pairs({"SpA|a1": "SpA"}, _rbh_pairs([]))
    assert got["clusters"] == _as_list(g["clusters"])
    assert got["unassigned"] == _as_list(g["unassigned"])


def test_cluster_pairs_orders_by_species_first_seen():
    """组内先按物种**首次出现顺序**，再按基因名；组间先按大小、同大小按首元素 ——
    顺序一变 `OG%07d` 编号就全变，写出去的 Orthogroups.tsv 整张表都不同。"""
    nodes = {"SpB|b1": "SpB", "SpA|a1": "SpA", "SpB|b2": "SpB", "SpA|a2": "SpA"}
    pairs = _rbh_pairs([("SpA", "a1", "SpB", "b2"), ("SpB", "b1", "SpA", "a2")])
    got = R.cluster_pairs(nodes, pairs)
    # 两条边各自成组（b1—a2 / a1—b2），同大小按首元素："SpB|b1" < "SpB|b2"
    assert got["clusters"] == [["SpB|b1", "SpA|a2"], ["SpB|b2", "SpA|a1"]]
    assert got["unassigned"] == []


# =============================================================================
# 8. 写 OrthoFinder 同构目录
# =============================================================================

def _tree(d: Path) -> dict[str, str]:
    return {str(p.relative_to(d)).replace("\\", "/"): _lf(p.read_text(encoding="utf-8"))
            for p in sorted(d.rglob("*")) if p.is_file()}


@pytest.mark.parametrize("case", ["expected_orthofinder", "expected_orthofinder_empty",
                                  "expected_orthofinder_one"])
def test_write_results_matches_r(golden_og, og_fixtures, tmp_path, case):
    nodes = _rbh_nodes(golden_og)
    case_key = {"expected_orthofinder": "case1",
                "expected_orthofinder_empty": None,
                "expected_orthofinder_one": "case2"}[case]
    species = (["SpA", "SpB"] if case.endswith("_empty") else ["SpA", "SpB", "SpC"])
    if case_key is None:
        clusters, unassigned = [], []
    else:
        res = R.cluster_pairs(nodes, _rbh_pairs(RBH_CASES[case_key]))
        clusters = res["clusters"][:1] if case.endswith("_one") else res["clusters"]
        unassigned = [] if case.endswith("_one") else res["unassigned"]

    O.write_results(clusters, unassigned, species, tmp_path)
    assert _tree(tmp_path) == _tree(og_fixtures / case)


# =============================================================================
# 9. 结果目录定位 / 解析
# =============================================================================

@pytest.mark.parametrize("case", ["self", "sub", "missing", "parent"])
def test_find_results_dir_matches_r(golden_og, og_fixtures, case):
    g = golden_og["loc"][case]
    path = {
        "self": og_fixtures / "expected_orthofinder",
        "sub": og_fixtures / "expected_orthofinder" / "Orthogroups",
        "missing": og_fixtures / "nope_dir",
        "parent": og_fixtures / "results_parent",
    }[case]
    got = O.find_results_dir(path)
    assert got["ok"] is g["ok"]
    assert sorted(Path(p).name for p in got["all"]) == _as_list(g["all"])
    if g["dir"] is None:
        assert got["dir"] is None
    else:
        assert Path(str(got["dir"])).name == g["dir"]
    if case == "missing":
        assert Path(str(got["message"])).name in str(got["message"])
    else:
        assert got["message"] == g["message"]


def test_read_orthogroups_matches_r(golden_og, og_fixtures):
    g = golden_og["read"]["orthogroups"]
    got = O.read_orthogroups(og_fixtures / "expected_orthofinder")
    assert got["ok"] is g["ok"]
    assert got["og"] == _as_list(g["og"])
    assert got["species"] == _as_list(g["species"])
    long = pd.DataFrame(
        [{"Orthogroup": og, "Species": sp, "Members": "|".join(got["members"][sp][i])}
         for sp in got["species"] for i, og in enumerate(got["og"])],
        columns=["Orthogroup", "Species", "Members"])
    assert frame_digest(long)["md5"] == g["members"]


def test_read_gene_count_matches_r(golden_og, og_fixtures):
    g = golden_og["read"]["gene_count"]
    got = O.read_gene_count(og_fixtures / "expected_orthofinder")
    assert got is not None
    assert got["has_total"] is g["has_total"]
    assert got["species"] == _as_list(g["species"])
    assert got["total"].astype("int64").tolist() == _as_list(g["total"])
    mat = got["mat"]
    long = pd.DataFrame(
        [{"Orthogroup": og, "Species": sp, "N": int(mat.loc[og, sp])}
         for sp in got["species"] for og in mat.index],
        columns=["Orthogroup", "Species", "N"])
    assert frame_digest(long)["md5"] == g["mat"]


def test_read_unassigned_matches_r(golden_og, og_fixtures):
    g = golden_og["read"]["unassigned"]
    got = O.read_unassigned(og_fixtures / "expected_orthofinder")
    assert got["n"] == g["n"]
    assert got["by_species"] == g["by_species"]
    assert got["og"] == _as_list(g["og"])


@pytest.mark.parametrize("case", ["rooted", "noroot", "nohog"])
def test_find_hog_file_matches_r(golden_og, og_fixtures, case):
    g = golden_og["hog"][case]
    got = O.find_hog_file(og_fixtures / f"hog_{case}" if case != "nohog"
                          else og_fixtures / "hog_nohog")
    assert got["ok"] is g["ok"]
    assert (None if got["file"] is None else Path(str(got["file"])).name) == g["file"]
    assert got["level"] == g["level"]
    assert got["reason"] == g["reason"]


# =============================================================================
# 10. 计数与交叉校验
# =============================================================================

def test_count_matrix_matches_r(golden_og, og_fixtures):
    g = golden_og["cross"]
    rd = og_fixtures / "expected_orthofinder"
    og = O.read_orthogroups(rd)
    calc = O.count_matrix(og["og"], og["species"], og["members"])
    long = pd.DataFrame({"Orthogroup": calc.index})
    for sp in calc.columns:
        long[sp] = calc[sp].astype("int64").to_numpy()
    assert list(long.columns) == _as_list(g["count_cols"])
    assert frame_digest(long)["md5"] == g["count"]


def _calc(golden_og, og_fixtures):
    rd = og_fixtures / "expected_orthofinder"
    og = O.read_orthogroups(rd)
    return O.count_matrix(og["og"], og["species"], og["members"]), rd


def test_cross_check_ok_matches_r(golden_og, og_fixtures):
    g = golden_og["cross"]["ok"]
    calc, rd = _calc(golden_og, og_fixtures)
    got = O.cross_check(calc, O.read_gene_count(rd))
    assert got["ok"] is g["ok"]
    assert got["available"] is g["available"]
    assert got["n_mismatch"] == g["n_mismatch"]
    assert got["n_cells"] == g["n_cells"]
    assert got["message"] == g["message"]
    assert got["missing_og"] == _as_list(g["missing_og"])
    assert got["extra_og"] == _as_list(g["extra_og"])


def test_cross_check_mismatch_matches_r(golden_og, og_fixtures):
    g = golden_og["cross"]["bad"]
    calc, rd = _calc(golden_og, og_fixtures)
    off = O.read_gene_count(rd)
    assert off is not None
    mat = off["mat"].copy()
    mat.iloc[0, 0] = mat.iloc[0, 0] + 1
    got = O.cross_check(calc, {**off, "mat": mat})
    assert got["ok"] is g["ok"]
    assert got["n_mismatch"] == g["n_mismatch"]
    assert got["message"] == g["message"]
    det = got["details"]
    assert len(det) == 1
    assert frame_digest(det)["md5"] == g["details"]


def test_cross_check_no_common_matches_r(golden_og, og_fixtures):
    g = golden_og["cross"]["far"]
    calc, _ = _calc(golden_og, og_fixtures)
    far = {"mat": pd.DataFrame({"QQQ": [1]}, index=["ZZZ"]),
           "species": ["QQQ"], "has_total": False, "total": None}
    got = O.cross_check(calc, far)
    assert got["ok"] is g["ok"]
    assert got["n_mismatch"] is None
    assert got["message"] == g["message"]


def test_cross_check_unavailable_matches_r(golden_og, og_fixtures):
    g = golden_og["cross"]["none"]
    calc, _ = _calc(golden_og, og_fixtures)
    got = O.cross_check(calc, None)
    assert got["ok"] is g["ok"]
    assert got["available"] is g["available"]
    assert got["message"] == g["message"]


# =============================================================================
# 11. 主转换
# =============================================================================

def test_convert_result_matches_r(golden_og, og_fixtures, tmp_path):
    g = golden_og["convert"]["main"]
    got = O.convert_result(og_fixtures / "expected_orthofinder", tmp_path,
                           species_order=["SpA", "SpB", "SpC"],
                           params={"engine": "golden"})
    rp = got["report"]
    assert got["ok"] is g["ok"]
    assert _as_list(rp["errors"]) == _as_list(g["errors"])
    assert _norm_msgs(rp["warnings"]) == _norm_msgs(g["warnings"])
    assert rp["n_og"] == g["n_og"]
    assert rp["n_species"] == g["n_species"]
    assert rp["species"] == _as_list(g["species"])
    assert rp["n_genes_assigned"] == g["n_genes_assigned"]
    assert rp["n_genes_unassigned"] == g["n_genes_unassigned"]
    assert rp["per_species_genes"] == g["per_species_genes"]
    assert rp["hog"]["file"] == g["hog"]["file"]
    assert rp["hog"]["level"] == g["hog"]["level"]
    assert rp["hog"]["reason"] == g["hog"]["reason"]
    assert rp["hog"]["used_for_tables"] is g["hog"]["used_for_tables"]
    assert rp["cross_check"] == {
        "available": g["cross_check"]["available"], "ok": g["cross_check"]["ok"],
        "n_cells": g["cross_check"]["n_cells"], "n_mismatch": g["cross_check"]["n_mismatch"],
        "missing_og": _as_list(g["cross_check"]["missing_og"]),
        "message": g["cross_check"]["message"]}

    want = og_fixtures / "expected_convert"
    for f in _as_list(golden_og["convert"]["files"]):
        assert _lf((tmp_path / f).read_text(encoding="utf-8")) == \
            _lf((want / f).read_text(encoding="utf-8")), f


def test_convert_result_blocks_on_mismatch(golden_og, og_fixtures, tmp_path):
    g = golden_og["convert"]["bad"]
    got = O.convert_result(og_fixtures / "results_mismatch", tmp_path,
                           species_order=["SpA", "SpB", "SpC"])
    rp = got["report"]
    assert got["ok"] is g["ok"]
    assert _as_list(rp["errors"]) == _as_list(g["errors"])
    assert rp["cross_check"]["ok"] is g["cross_check"]["ok"]
    assert rp["cross_check"]["n_mismatch"] == g["cross_check"]["n_mismatch"]
    # 阻断时不写表
    assert not (tmp_path / "Orthogroups.GeneCount.tsv").exists()


def test_convert_result_warns_when_not_blocking(golden_og, og_fixtures, tmp_path):
    g = golden_og["convert"]["warn"]
    got = O.convert_result(og_fixtures / "results_mismatch", tmp_path,
                           species_order=["SpA", "SpB", "SpC"],
                           block_on_mismatch=False)
    rp = got["report"]
    assert got["ok"] is g["ok"]
    assert _as_list(rp["errors"]) == _as_list(g["errors"])
    assert _norm_msgs(rp["warnings"]) == _norm_msgs(g["warnings"])
    assert (tmp_path / "Orthogroups.GeneCount.tsv").exists()


def test_convert_result_trait_template_is_empty(og_fixtures, tmp_path):
    """表 C 只能给空模板：OrthoFinder 里没有表型来源，硬套示例表型就是伪造数据。"""
    O.convert_result(og_fixtures / "expected_orthofinder", tmp_path)
    text = (tmp_path / "trait_template.txt").read_text(encoding="utf-8")
    assert text.splitlines() == ["ID\tSpA\tSpB\tSpC", "Trait1\tNA\tNA\tNA"]


# =============================================================================
# 12. 参考家族：判定 / 汇总 / 矩阵 / 写出
# =============================================================================

FAM_FMT = {"pident": "%.2f", "evalue": "%.6g", "bitscore": "%.2f",
           "qcov": "%.1f", "qcovhsp": "%.1f", "best_bitscore": "%.2f",
           "seconds": "%.6g"}


def _fwd_fixture() -> pd.DataFrame:
    """与 `make_golden_og.R` 的 `fwd_fx` 逐值相同（正向全命中表）。"""
    return pd.DataFrame({
        "query_id": ["r1", "r1", "r2", "r3", "r2"],
        "subject_id": ["g1", "g2", "g2", "g3", "g4"],
        "perc_identity": [90.4, 50.2, 70.6, 95.0, 30.1],
        "alig_length": [120, 90, 110, 200, 60],
        "qcov": [95.5, 60.4, 80.2, 99.0, 40.5],
        "qcovhsp": [80.3, 40.1, 60.7, 90.9, 20.2],
        "evalue": [1e-30, 1e-5, 1e-12, 1e-50, 1e-3],
        "bit_score": [210.44, 55.16, 150.25, 320.99, 25.04],
    })


def _rev_fixture() -> pd.DataFrame:
    """反向最佳命中表；**g4 没有反向命中**（应是 forward_only）。"""
    return pd.DataFrame({
        "query_id": ["g1", "g2", "g3"],
        "subject_id": ["r1", "r2", "r1"],
        "perc_identity": [90.0, 70.0, 94.0],
        "alig_length": [120, 110, 200],
        "qcov": [95.0, 80.0, 99.0],
        "qcovhsp": [80.0, 60.0, 90.0],
        "evalue": [1e-30, 1e-12, 1e-48],
        "bit_score": [210.0, 150.0, 318.0],
    })


REF_IDS = ["r1", "r2", "r3"]

CLASSIFY_CASES = {
    "family": (0, 0, "family", True),
    "strict": (0, 0, "strict", True),
    "one2one": (0, 0, "family", False),
    "filtered": (60, 50, "family", True),
    "filtered_all": (99, 99, "family", True),
}


@pytest.mark.parametrize("case", list(CLASSIFY_CASES))
def test_family_classify_matches_r(golden_og, case):
    g = golden_og["family"]
    min_id, min_qc, mode, mtm = CLASSIFY_CASES[case]
    got, n_filtered = F2.classify(_fwd_fixture(), _rev_fixture(), REF_IDS,
                                  min_id, min_qc, mode, mtm)
    detail = g["classify"][case]
    assert n_filtered == detail["n_filtered"]
    assert list(got.columns) == _as_list(detail["cols"])
    if detail["table"] is None:
        assert len(got) == 0
    else:
        assert frame_digest(got, list(got.columns), formats=FAM_FMT)["md5"] == detail["table"]


def test_family_classify_labels_and_sets(golden_og):
    """逐条语义自检（不只比 md5）：strict / family / forward_only 三分与 in_set 口径。"""
    got, _ = F2.classify(_fwd_fixture(), _rev_fixture(), REF_IDS)
    by = {(r.gene_id, r.ref_id): r for r in got.itertuples(index=False)}
    assert by[("g1", "r1")].rbh_class == "strict" and by[("g1", "r1")].in_set
    assert by[("g2", "r2")].rbh_class == "strict" and by[("g2", "r2")].in_set
    # g2 相对 r1 是 family（反向最佳落到 r2），仍计入命中集
    assert by[("g2", "r1")].rbh_class == "family" and by[("g2", "r1")].in_set
    assert by[("g2", "r1")].best_ref_id == "r2"
    assert by[("g3", "r3")].rbh_class == "family" and by[("g3", "r3")].in_set
    # 反向无命中 → 单向，不计入
    assert by[("g4", "r2")].rbh_class == "forward_only"
    assert by[("g4", "r2")].in_set is False or not by[("g4", "r2")].in_set
    # n_ref_hits 是「该基因本次正向命中几个参考成员」
    assert by[("g2", "r1")].n_ref_hits == 2


def test_family_classify_strict_mode_excludes_family(golden_og):
    got, _ = F2.classify(_fwd_fixture(), _rev_fixture(), REF_IDS, rbh_mode="strict")
    kept = {(r.gene_id, r.ref_id) for r in got.itertuples(index=False) if r.in_set}
    assert kept == {("g1", "r1"), ("g2", "r2")}


def _family_hits():
    ga, _ = F2.classify(_fwd_fixture(), _rev_fixture(), REF_IDS)
    ga.insert(0, "genome", "GA")
    gb, _ = F2.classify(_fwd_fixture().iloc[:3], _rev_fixture().iloc[:2], REF_IDS)
    gb.insert(0, "genome", "GB")
    return pd.concat([ga, gb], ignore_index=True)


def test_family_summary_matches_r(golden_og):
    g = golden_og["family"]
    per = [
        {"genome": "GA", "ok": True, "error": "", "n_gene_total": 5,
         "n_forward_bh": 5, "n_reverse_bh": 3, "n_filtered": 0, "seconds": 1.25},
        {"genome": "GB", "ok": False, "error": "反向超时", "n_gene_total": 4,
         "n_forward_bh": 3, "n_reverse_bh": 2, "n_filtered": 0, "seconds": 0},
    ]
    got = F2.summary(_family_hits(), ["GA", "GB"], per)
    assert list(got.columns) == _as_list(g["summary_cols"])
    assert frame_digest(got, list(got.columns), formats=FAM_FMT)["md5"] == g["summary"]


def test_family_summary_counts_genes_vs_pairs(golden_og):
    """`n_hit` 是唯一基因数、`n_pair` 是关系数 —— 多对多下二者不等。"""
    got = F2.summary(_family_hits(), ["GA"], [{"genome": "GA", "ok": True,
                                               "n_gene_total": 5, "seconds": 0}])
    row = got.iloc[0]
    assert row["n_hit"] == 3          # g1 / g2 / g3
    assert row["n_pair"] == 4         # g1-r1, g2-r1, g2-r2, g3-r3
    assert row["n_strict"] == 2 and row["n_family"] == 2
    assert row["n_forward_only"] == 1
    assert bool(row["family_present"]) is True


def test_family_matrix_matches_r(golden_og):
    g = golden_og["family"]
    got = F2.matrix(_family_hits(), ["GA", "GB"], REF_IDS)
    assert list(got.columns) == _as_list(g["matrix_cols"])
    assert frame_digest(got)["md5"] == g["matrix"]


def test_family_matrix_column_collision_matches_r(golden_og):
    """参考蛋白 ID 万一叫 "genome"：`make.unique` 追加 `.1`（点号，不是下划线）。"""
    g = golden_og["family"]["matrix_collide"]
    got = F2.matrix(_family_hits(), ["GA", "GB"], ["genome", "r2"])
    assert list(got.columns) == _as_list(g["cols"])
    assert frame_digest(got)["md5"] == g["md5"]


def test_family_methods_matches_r(golden_og):
    g = golden_og["family"]
    p = F2.params({"threads": 4, "min_identity": 30, "eval": "1E-3"})
    got = "\n".join(F2.methods(p, {"orthologr": "0.99.0", "diamond_version": "2.1.9"},
                               len(REF_IDS)))
    assert got == g["methods"]
    assert {k: p[k] for k in g["methods_params"]} == g["methods_params"]


def test_family_write_matches_r(golden_og, og_fixtures, tmp_path):
    g = golden_og["family"]
    per = [
        {"genome": "GA", "ok": True, "error": "", "n_gene_total": 5,
         "n_forward_bh": 5, "n_reverse_bh": 3, "n_filtered": 0, "seconds": 1.25,
         "fasta": _fixture(og_fixtures, "family_GA.faa")},
        {"genome": "GB", "ok": True, "error": "", "n_gene_total": 4,
         "n_forward_bh": 3, "n_reverse_bh": 2, "n_filtered": 0, "seconds": 0,
         "fasta": _fixture(og_fixtures, "family_GB.faa")},
    ]
    hits = _family_hits()
    summ = F2.summary(hits, ["GA", "GB"], per)
    mat = F2.matrix(hits, ["GA", "GB"], REF_IDS)
    p = F2.params({"threads": 4, "min_identity": 30, "eval": "1E-3"})
    F2.write(hits, summ, mat, hits.loc[hits["rbh_class"] == "forward_only"], per, p,
             {"demo": True}, REF_IDS,
             {"orthologr": "0.99.0", "diamond_version": "2.1.9"},
             {"engine": "orthologr", "n_genomes": 2, "genomes": ["GA", "GB"]}, tmp_path)

    want = og_fixtures / str(g["write_dir"])
    for f in _as_list(g["write_files"]):
        assert _lf((tmp_path / f).read_text(encoding="utf-8")) == \
            _lf((want / f).read_text(encoding="utf-8")), f


def test_family_read_results_roundtrip(og_fixtures, tmp_path):
    """读回期望产物（`og_family_read_results` 的字段与列序）。"""
    src = og_fixtures / "expected_family"
    parent = tmp_path / "job"
    dst = parent / F2.RESULTS_DIRNAME
    dst.mkdir(parents=True)
    for f in ("hits.tsv", "summary.tsv", "matrix.tsv", "forward_only.tsv", "METHODS.txt"):
        dst.write_text("", encoding="utf-8") if False else None
        (dst / f).write_text((src / f).read_text(encoding="utf-8"), encoding="utf-8")

    res = F2.read_results(parent)
    assert res is not None
    assert list(res["hits"].columns) == list(F2.HITS_COLUMNS)
    assert list(res["summary"].columns) == list(F2.SUMMARY_COLUMNS)
    assert res["methods"].endswith("二次筛选后再进入下游分析。")
    assert res["fasta_all"].endswith("hits_all.faa")
    assert F2.read_results(tmp_path / "nope") is None
