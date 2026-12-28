"""P6 泛基因组输入层：不依赖外部工具与真实库的边界单测。

重点覆盖**黄金比对覆盖不到**的分支：外部比对器未注入、全部失败、取消、
进度回调时序、空表、参数规范化。数据全部是固定字面量（不用随机数）。
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from panvariome.pangenome import diamond as D
from panvariome.pangenome import family as F2
from panvariome.pangenome import fasta as F
from panvariome.pangenome import orthofinder as O
from panvariome.pangenome import rbh as R

# =============================================================================
# 小工具函数
# =============================================================================

def test_split_cell_variants():
    assert O.split_cell("") == []
    assert O.split_cell(None) == []
    assert O.split_cell("  ") == []
    assert O.split_cell("a") == ["a"]
    assert O.split_cell("a, b ,c") == ["a", "b", "c"]
    assert O.split_cell("a,,b,") == ["a", "b"]      # 末尾多余逗号
    assert O.split_cell("a b, c") == ["a b", "c"]   # 只按逗号切，不按空白


def test_rbh_species_and_gene_part():
    assert R.species_part("SpA|g1") == "SpA"
    assert R.gene_of("SpA|g1") == "g1"
    assert R.species_part("noSep") == "noSep"
    assert R.gene_of("noSep") == ""
    assert R.gene_of("a|b|c") == "b|c"      # 只切第一个分隔符


def test_fa_safe():
    assert F2.fa_safe("Bna C03/ZS11") == "Bna_C03_ZS11"
    assert F2.fa_safe("") == "genome"
    assert F2.fa_safe("正常名字") == "______" or len(F2.fa_safe("正常名字")) == 4


def test_family_params_normalized():
    p = F2.params({"threads": "6", "min_identity": "25.5", "rbh_mode": "nonsense",
                   "max_targets": "100", "many_to_many": 0})
    assert p["threads"] == 6 and isinstance(p["threads"], int)
    assert p["min_identity"] == 25.5
    assert p["max_targets"] == 100
    assert p["rbh_mode"] == "family"       # 非法值退回默认
    assert p["many_to_many"] is False
    # 不认识的键被忽略，不会污染参数表
    assert "nope" not in F2.params({"nope": 1})


def test_make_unique_uses_dots():
    """`make.unique` 用点号：`genome` → `genome.1`（不是 `genome_1`）。"""
    assert F2._make_unique(["genome", "genome", "r2"]) == ["genome", "genome.1", "r2"]
    assert F2._make_unique(["a", "a", "a"]) == ["a", "a.1", "a.2"]


# =============================================================================
# RBH 编排（run_rbh）
# =============================================================================

def _fake_runner(mapping):
    """按 (query_basename, subject_basename) 返回固定基因对；未登记的对返回空表。"""
    calls: list[tuple[str, str]] = []

    def runner(q, s, *, evalue, threads, method):
        calls.append((Path(q).name, Path(s).name))
        rows = mapping.get((Path(q).name, Path(s).name), [])
        return pd.DataFrame(rows, columns=["query_id", "subject_id"])

    runner.calls = calls        # type: ignore[attr-defined]
    return runner


def test_run_rbh_collects_pairs_and_dedups(tmp_path):
    paths = [str(tmp_path / f"g{i}.faa") for i in range(1, 4)]
    runner = _fake_runner({
        ("g1.faa", "g2.faa"): [("a1", "b1"), ("a2", "b2"), ("a1", "b1")],   # 含重复行
        ("g1.faa", "g3.faa"): [("a1", "c1")],
        ("g2.faa", "g3.faa"): [],
    })
    res = D.run_rbh(paths, ["SpA", "SpB", "SpC"], runner=runner)
    assert res.ok is True
    assert res.n_species_pairs == 3
    # 3 对里第 3 对为空 → 只有 3 条唯一基因对
    assert res.n_pairs == 3
    assert res.pairs is not None
    assert list(res.pairs.columns) == list(D.PAIR_COLUMNS)
    assert res.pairs[["q_sp", "q_id", "s_sp", "s_id"]].values.tolist() == [
        ["SpA", "a1", "SpB", "b1"], ["SpA", "a2", "SpB", "b2"],
        ["SpA", "a1", "SpC", "c1"]]
    # 物种对按 combn 顺序：(1,2) (1,3) (2,3)
    assert runner.calls == [("g1.faa", "g2.faa"), ("g1.faa", "g3.faa"), ("g2.faa", "g3.faa")]


def test_run_rbh_progress_and_log_order(tmp_path):
    paths = [str(tmp_path / f"g{i}.faa") for i in range(1, 3)]
    seen: list[tuple] = []
    logs: list[str] = []
    res = D.run_rbh(paths, ["SpA", "SpB"], runner=_fake_runner({}),
                    progress=lambda *a: seen.append(a), log=logs.append)
    assert res.ok is True and res.n_pairs == 0
    # 每对先报进度再跑，最后再报一次汇总
    assert [s[2] for s in seen] == ["SpA × SpB", "基因对汇总"]
    assert seen[0][0] == 0.0 and seen[0][1] == 1
    assert seen[-1][0] == 1.0
    assert logs[0].startswith("[1/1] SpA × SpB")


def test_run_rbh_cancel_before_first_pair(tmp_path):
    paths = [str(tmp_path / "g1.faa"), str(tmp_path / "g2.faa")]
    res = D.run_rbh(paths, ["SpA", "SpB"], runner=_fake_runner({}),
                    cancel=lambda: True)
    assert res.ok is False
    assert res.cancelled is True
    assert res.error == "已取消"


def test_run_rbh_requires_two_species(tmp_path):
    res = D.run_rbh([str(tmp_path / "g1.faa")], ["SpA"])
    assert res.ok is False and res.error == "至少需要 2 个物种"


def test_run_rbh_rejects_unknown_method(tmp_path):
    with pytest.raises(ValueError):
        D.run_rbh([str(tmp_path / "a"), str(tmp_path / "b")], ["A", "B"],
                  method="BLASTP")


def test_run_rbh_without_runner_fails_loudly(tmp_path):
    """不注入比对器时**不能**返回空表假装成功。"""
    paths = [str(tmp_path / f"g{i}.faa") for i in range(1, 3)]
    res = D.run_rbh(paths, ["SpA", "SpB"])
    assert res.ok is False
    assert res.pairs is None
    assert "全部 1 对物种比对都失败了" in str(res.error)
    assert "SpA × SpB" in res.errors


def test_run_rbh_all_failed_errors_keyed_by_pair(tmp_path):
    """失败对按「A × B」记账 —— 用物种名做 key 会互相覆盖、少算失败对数。"""
    paths = [str(tmp_path / f"g{i}.faa") for i in range(1, 4)]

    def boom(q, s, *, evalue, threads, method):
        raise RuntimeError(f"diamond failed: {Path(q).name}->{Path(s).name}")

    res = D.run_rbh(paths, ["SpA", "SpB", "SpC"], runner=boom)
    assert res.ok is False
    assert set(res.errors) == {"SpA × SpB", "SpA × SpC", "SpB × SpC"}
    assert "全部 3 对物种比对都失败了" in str(res.error)


def test_run_rbh_partial_failure_still_ok(tmp_path):
    paths = [str(tmp_path / f"g{i}.faa") for i in range(1, 4)]

    def flaky(q, s, *, evalue, threads, method):
        if Path(s).name == "g3.faa":
            raise RuntimeError("boom")
        return pd.DataFrame([("a1", "b1")], columns=["query_id", "subject_id"])

    res = D.run_rbh(paths, ["SpA", "SpB", "SpC"], runner=flaky)
    assert res.ok is True                     # 有成功的对就不整体失败
    assert res.errors == {"SpA × SpC": "boom", "SpB × SpC": "boom"}
    assert res.n_pairs == 1


# =============================================================================
# 参考家族编排（compute）
# =============================================================================

class _FakeAligner:
    """固定返回：正向 r1→g1 / r1→g2 / r2→g2，反向 g1→r1 / g2→r2。"""

    def __init__(self) -> None:
        self.calls: list[tuple[str, str]] = []

    def _bh(self, q, s):
        return pd.DataFrame({
            "query_id": q, "subject_id": s,
            "perc_identity": 88.0, "alig_length": 100,
            "qcov": 90.0, "qcovhsp": 85.0, "evalue": 1e-20, "bit_score": 200.0,
        }, columns=list(F2.BH_COLS))

    def all_hits(self, query_file, subject_file, params):
        self.calls.append(("fwd", Path(subject_file).name))
        return pd.DataFrame({
            "query_id": ["r1", "r1", "r2"],
            "subject_id": ["g1", "g2", "g2"],
            "perc_identity": [90.0, 70.0, 80.0], "alig_length": [100, 90, 95],
            "qcov": [95.0, 75.0, 85.0], "qcovhsp": [90.0, 70.0, 80.0],
            "evalue": [1e-20, 1e-8, 1e-15], "bit_score": [200.0, 120.0, 180.0],
        }, columns=list(F2.BH_COLS))

    def best_hits(self, query_file, subject_file, params):
        self.calls.append(("rev", Path(query_file).name))
        return pd.DataFrame({
            "query_id": ["g1", "g2"], "subject_id": ["r1", "r2"],
            "perc_identity": [90.0, 80.0], "alig_length": [100, 95],
            "qcov": [95.0, 85.0], "qcovhsp": [90.0, 80.0],
            "evalue": [1e-20, 1e-15], "bit_score": [200.0, 180.0],
        }, columns=list(F2.BH_COLS))


def _write_fa(path: Path, ids: list[str], seq: str = "MKAVLQRTEDKR") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(f">{i}\n{seq}\n" for i in ids), encoding="utf-8")
    return path


def test_family_compute_writes_products(tmp_path):
    ref = _write_fa(tmp_path / "ref.faa", ["r1", "r2"])
    g1 = _write_fa(tmp_path / "p1.faa", ["g1", "g2", "g3"])
    out = tmp_path / "out"
    res = F2.compute(ref, [g1], ["GA"], out, aligner=_FakeAligner(),
                     status={"orthologr": "0.99.0", "diamond_version": "2.1.9"})
    assert res.ok is True
    assert res.results_dir == str(out)

    for f in ("hits.tsv", "summary.tsv", "matrix.tsv", "forward_only.tsv",
              "hits_all.faa", "METHODS.txt", "run_report.json"):
        assert (out / f).is_file(), f
    assert (out / "hits" / "001_GA.faa").is_file()

    rep = res.report
    assert rep is not None
    assert rep["n_genomes"] == 1 and rep["n_ref"] == 2
    # g1→r1 strict、g2→r2 strict、g2→r1 family → 2 个基因、3 条关系
    assert rep["n_hit_total"] == 2
    assert rep["n_pair_total"] == 3
    assert rep["n_strict_total"] == 2
    assert rep["n_family_total"] == 1
    assert rep["n_forward_only_total"] == 0

    # hits_all.faa 的 header 带基因组前缀（便于追溯来源）
    assert (out / "hits_all.faa").read_text(encoding="utf-8").startswith(">GA|g1")


def test_family_compute_without_aligner_fails_loudly(tmp_path):
    ref = _write_fa(tmp_path / "ref.faa", ["r1"])
    g1 = _write_fa(tmp_path / "p1.faa", ["g1"])
    res = F2.compute(ref, [g1], ["GA"], tmp_path / "out")
    assert res.ok is False
    assert "全部 1 个基因组比对都失败了" in str(res.error)
    assert "未注入比对器" in str(res.error)


def test_family_compute_reverse_failure_degrades_to_forward_only(tmp_path):
    """反向失败**不整体判失败**：仍产出正向结果，全部标 forward_only。"""
    class HalfBroken(_FakeAligner):
        def best_hits(self, query_file, subject_file, params):
            raise RuntimeError("反向超时")

    ref = _write_fa(tmp_path / "ref.faa", ["r1", "r2"])
    g1 = _write_fa(tmp_path / "p1.faa", ["g1", "g2", "g3"])
    res = F2.compute(ref, [g1], ["GA"], tmp_path / "out", aligner=HalfBroken())
    assert res.ok is True
    hits = pd.read_csv(tmp_path / "out" / "hits.tsv", sep="\t", dtype=str,
                       keep_default_na=False)
    assert set(hits["rbh_class"]) == {"forward_only"}
    assert set(hits["in_set"]) == {"FALSE"}


def test_family_compute_rejects_reference_problems(tmp_path):
    g1 = _write_fa(tmp_path / "p1.faa", ["g1"])

    def run(ref_name: str, ref_text: str | None, tag: str):
        ref = tmp_path / ref_name
        if ref_text is not None:
            ref.write_text(ref_text, encoding="utf-8")
        return F2.compute(ref, [g1], ["GA"], tmp_path / tag)

    res = run("nope.faa", None, "out")
    assert res.ok is False and "参考文件无法复制" in str(res.error)

    res = run("dup.faa", ">r1\nMKAVL\n>r1\nGGHHI\n", "out2")
    assert res.ok is False and "重复的序列 ID" in str(res.error)

    res = run("empty.faa", "", "out3")
    assert res.ok is False and "没有读到任何序列" in str(res.error)


def test_family_compute_requires_genome(tmp_path):
    ref = _write_fa(tmp_path / "ref.faa", ["r1"])
    res = F2.compute(ref, [], [], tmp_path / "out")
    assert res.ok is False and res.error == "至少需要 1 个基因组 FASTA"


def test_family_compute_cancel(tmp_path):
    ref = _write_fa(tmp_path / "ref.faa", ["r1"])
    g1 = _write_fa(tmp_path / "p1.faa", ["g1"])
    res = F2.compute(ref, [g1], ["GA"], tmp_path / "out",
                     aligner=_FakeAligner(), cancel=lambda: True)
    assert res.ok is False and res.cancelled is True
