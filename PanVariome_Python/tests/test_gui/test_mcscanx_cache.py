"""MCScanX 按 Genome 缓存：命中、失效、cross 重算与 Flet 接线。"""

from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace

import flet as ft
import pandas as pd
import pytest

from panvariome.flet_app.app import McscanxView
from panvariome.gui import services_mcscanx as svc
from panvariome.gui.controllers import ProjectController

from test_project_b1 import DummyCtx

BLAST_LINE = "G1__t1\tG1__t2\t100\t10\t0\t0\t1\t10\t1\t10\t1e-10\t50\n"
GFF2 = (
    "##gff-version 3\n"
    "chr1\ttest\tgene\t1\t30\t.\t+\t.\tID=g1\n"
    "chr1\ttest\tmRNA\t1\t30\t.\t+\t.\tID=t1;Parent=g1\n"
    "chr1\ttest\tCDS\t1\t30\t.\t+\t0\tID=c1;Parent=t1\n"
    "chr1\ttest\tgene\t100\t130\t.\t+\t.\tID=g2\n"
    "chr1\ttest\tmRNA\t100\t130\t.\t+\t.\tID=t2;Parent=g2\n"
    "chr1\ttest\tCDS\t100\t130\t.\t+\t0\tID=c2;Parent=t2\n"
)
FASTA2 = ">t1\nMKAVLGGHHI\n>t2\nMKAVLGGHHM\n"


def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")
    return path


def _project(tmp_path: Path, gids=("G1", "G2")):
    """每个 Genome 至少 2 个基因，满足 self 分类前置条件。"""
    root = tmp_path / "project"
    controller = ProjectController()
    controller.create_project("P1", root, "MCScanX cache demo")
    for gid in gids:
        folder = tmp_path / "inputs" / gid
        controller.add_genome(
            genome_id=gid, gff3=_write(folder / f"{gid}.gff3", GFF2),
            protein_fasta=_write(folder / f"{gid}.pep.fa", FASTA2))
    controller.prepare(list(gids), force=True)
    return controller, root


@pytest.fixture
def fake_tools(monkeypatch, tmp_path):
    """替身：不执行 DIAMOND / MCScanX，但按真实文件名产出结果。"""
    state = {
        "diamond_db": 0, "diamond_blast": 0, "mcscanx": 0, "classifier": 0,
    }
    monkeypatch.setattr(svc, "_diamond_version", lambda: "2.1.0")

    def fake_make_db(_fasta, db_prefix, **_kwargs):
        state["diamond_db"] += 1
        Path(str(db_prefix) + ".dmnd").write_bytes(b"fake-diamond-db")

    monkeypatch.setattr(svc.diamond, "make_db", fake_make_db)

    def fake_blast(_query, _db, out, **_kwargs):
        state["diamond_blast"] += 1
        Path(out).write_text(BLAST_LINE, encoding="utf-8")
        return SimpleNamespace(n_hits=1)

    monkeypatch.setattr(svc.diamond, "run_mcscanx_blastp", fake_blast)

    tool_dir = tmp_path / "tools"
    tool_dir.mkdir()

    def fake_tool(name):
        path = _write(tool_dir / f"{name}.exe", name)
        return path

    monkeypatch.setattr(svc, "_tool", fake_tool)

    def fake_run_tool(_ctx, exe, args, **_kwargs):
        prefix = Path(args[0])
        if exe.name.lower().startswith("mcscanx"):
            state["mcscanx"] += 1
            _write(Path(str(prefix) + ".collinearity"),
                   "## Alignment 1: score=100 e_value=1e-10 N=2 "
                   "G1__chr1&G1__chr1 plus\n0-  G1__t1\tG1__t2\t1e-10\n")
            _write(Path(str(prefix) + ".tandem"), "G1__t1\tG1__t2\n")
        else:
            state["classifier"] += 1
            _write(Path(str(prefix) + ".gene_type"),
                   f"{prefix.name}__t1\t4\n{prefix.name}__t2\t3\n")

    monkeypatch.setattr(svc, "_run_tool", fake_run_tool)
    return state


def _run(root, *, params=None, reuse_cache=True):
    return svc.run_mcscanx_task(
        DummyCtx(), root=root, genome_ids=["G1", "G2"],
        params=params or {}, reuse_cache=reuse_cache)


def _cache_dir(root, summary, gid):
    fingerprint = summary["genome_cache"][gid]["fingerprint"]
    return svc.mcscanx_cache_dir(root, gid, fingerprint)


def test_stable_run_dir_and_whole_run_reuse(tmp_path, fake_tools):
    controller, root = _project(tmp_path)

    first = svc.run_mcscanx_task(
        DummyCtx(), root=root, genome_ids=["G1", "G2"],
        reuse_cache=True, reuse_run=True)
    assert first["reused_run"] is False
    assert Path(first["dir"]).name.startswith("MCScanX_")
    baseline = dict(fake_tools)

    second = svc.run_mcscanx_task(
        DummyCtx(), root=root, genome_ids=["G1", "G2"],
        reuse_cache=True, reuse_run=True)
    assert second["reused_run"] is True
    assert second["dir"] == first["dir"]
    assert second["cached_genomes"] == ["G1", "G2"]
    assert fake_tools == baseline
    assert (Path(second["dir"]) / "results" / "gene_classification.tsv").is_file()


def test_stable_run_dir_changes_when_genome_input_changes(tmp_path, fake_tools):
    controller, root = _project(tmp_path)
    first = _run(root)
    proteins = root / "genomes" / "G1" / "prepared" / "proteins.fasta"
    proteins.write_text(proteins.read_text(encoding="utf-8") + ">t3\nMKAVL\n",
                        encoding="utf-8")
    second = _run(root)
    assert Path(second["dir"]).name != Path(first["dir"]).name


def test_second_run_reuses_cache_and_results_are_correct(tmp_path, fake_tools):
    _controller, root = _project(tmp_path)

    first = _run(root)
    assert first["cached_genomes"] == []
    assert first["computed_genomes"] == ["G1", "G2"]
    assert fake_tools == {"diamond_db": 2, "diamond_blast": 2,
                          "mcscanx": 2, "classifier": 2}
    assert first["genome_cache"]["G1"]["published"] is True
    assert _cache_dir(root, first, "G1").is_dir()
    assert (_cache_dir(root, first, "G1") / "self" / "G1.collinearity").is_file()

    second = _run(root)
    assert second["cached_genomes"] == ["G1", "G2"]
    assert second["computed_genomes"] == []
    assert all(row["hit"] for row in second["genome_cache"].values())
    # 命中后不再调用任何昂贵子进程
    assert fake_tools == {"diamond_db": 2, "diamond_blast": 2,
                          "mcscanx": 2, "classifier": 2}

    table = pd.read_csv(Path(second["dir"]) / "results" / "gene_classification.tsv",
                        sep="\t", dtype=str, keep_default_na=False)
    assert len(table) == 4
    assert set(table["Genome"]) == {"G1", "G2"}
    assert (Path(second["dir"]) / "results" / "G1.gene_type").is_file()
    assert (Path(second["dir"]) / "results" / "G1.collinearity").is_file()
    assert (Path(second["dir"]) / "results" / "G2.collinearity").is_file()


def test_input_change_invalidates_only_that_genome(tmp_path, fake_tools):
    _c, root = _project(tmp_path)
    first = _run(root)
    proteins = root / "genomes" / "G1" / "prepared" / "proteins.fasta"
    proteins.write_text(proteins.read_text(encoding="utf-8") + ">t3\nMKAVL\n",
                        encoding="utf-8")

    second = _run(root)
    assert second["cached_genomes"] == ["G2"]
    assert second["computed_genomes"] == ["G1"]
    assert fake_tools["diamond_blast"] == 3
    assert second["genome_cache"]["G1"]["fingerprint"] != \
        first["genome_cache"]["G1"]["fingerprint"]


def test_gff3_change_invalidates_after_repreparation(tmp_path, fake_tools):
    _controller, root = _project(tmp_path)
    _run(root)
    project = json.loads((root / "project.json").read_text(encoding="utf-8"))
    gff3 = Path(project["genomes"][0]["gff3"])
    gff3.write_text(gff3.read_text(encoding="utf-8") + "# changed\n",
                    encoding="utf-8")

    # 原始输入变化后旧 prepared 变为 STALE，MCScanX 必须拒绝
    with pytest.raises(svc.PanVariomeError, match="stale"):
        _run(root)
    # 重新运行 Preparation 后才能继续；G2 仍命中 self 缓存
    _controller.prepare(["G1", "G2"], force=True)
    second = _run(root)
    assert second["cached_genomes"] == ["G2"]
    assert second["computed_genomes"] == ["G1"]


def test_parameter_change_invalidates_but_threads_do_not(tmp_path, fake_tools):
    _c, root = _project(tmp_path)
    _run(root, params={"min_block": 5, "evalue": 1e-5, "top": 5, "threads": 4})

    changed = _run(root, params={"min_block": 6, "evalue": 1e-5, "top": 5,
                                 "threads": 4})
    assert changed["cached_genomes"] == []
    assert changed["computed_genomes"] == ["G1", "G2"]

    # 仅 threads 不同 → 仍然命中
    threaded = _run(root, params={"min_block": 6, "evalue": 1e-5, "top": 5,
                                  "threads": 1})
    assert threaded["cached_genomes"] == ["G1", "G2"]
    assert threaded["computed_genomes"] == []


def test_missing_completion_invalidates(tmp_path, fake_tools):
    _c, root = _project(tmp_path)
    first = _run(root)
    ( _cache_dir(root, first, "G1") / svc.MCSCANX_CACHE_COMPLETION).unlink()

    second = _run(root)
    assert second["cached_genomes"] == ["G2"]
    assert second["computed_genomes"] == ["G1"]


def test_tampered_cache_file_invalidates(tmp_path, fake_tools):
    _c, root = _project(tmp_path)
    first = _run(root)
    victim = _cache_dir(root, first, "G1") / svc.MCSCANX_CACHE_SELF / "G1.gene_type"
    victim.write_text("G1__t1\t0\n", encoding="utf-8")

    valid, reason, _files = svc.validate_mcscanx_genome_cache(
        root, "G1", first["genome_cache"]["G1"]["fingerprint"])
    assert valid is False
    assert "SHA256" in reason

    second = _run(root)
    assert second["cached_genomes"] == ["G2"]
    assert second["computed_genomes"] == ["G1"]
    # 重新发布后恢复有效
    assert svc.validate_mcscanx_genome_cache(
        root, "G1", second["genome_cache"]["G1"]["fingerprint"])[0] is True


def test_cross_genome_still_runs_when_self_hits(tmp_path, fake_tools):
    _c, root = _project(tmp_path)
    params = {"cross_genome": True}
    first = _run(root, params=params)
    baseline = dict(fake_tools)

    second = _run(root, params=params)
    assert second["cached_genomes"] == ["G1", "G2"]
    # cross 的 makedb + blastp + MCScanX 仍然执行，classifier 不再执行
    assert fake_tools["diamond_db"] == baseline["diamond_db"] + 1
    assert fake_tools["diamond_blast"] == baseline["diamond_blast"] + 1
    assert fake_tools["mcscanx"] == baseline["mcscanx"] + 1
    assert fake_tools["classifier"] == baseline["classifier"]
    assert first["blocks_mode"] == "cross+self"


def test_reuse_cache_false_forces_recompute(tmp_path, fake_tools):
    _c, root = _project(tmp_path)
    _run(root)
    second = _run(root, reuse_cache=False)
    assert second["cached_genomes"] == []
    assert second["computed_genomes"] == ["G1", "G2"]
    assert fake_tools["diamond_blast"] == 4


def test_publish_failure_does_not_break_run(tmp_path, fake_tools, monkeypatch):
    _c, root = _project(tmp_path)

    def boom(*_a, **_k):
        raise OSError("模拟缓存目录只读")

    monkeypatch.setattr(svc, "publish_mcscanx_genome_cache", boom)
    result = _run(root)
    assert result["ok"] is True
    assert result["cached_genomes"] == []
    assert result["computed_genomes"] == ["G1", "G2"]
    assert all(row["published"] is False for row in result["genome_cache"].values())
    assert (Path(result["dir"]) / "results" / "gene_classification.tsv").is_file()


# ---------------------------------------------------------------------------
# Flet 接线
# ---------------------------------------------------------------------------

class _FakeController:
    root = "C:/fake_project"

    def has_project(self):
        return True

    def mcscanx_genomes(self):
        return [{"genome_id": "G1", "prepared": True, "error": ""},
                {"genome_id": "G2", "prepared": True, "error": ""}]

    def mcscanx_runs(self):
        return []

    def b1_output_runs(self):
        return []


def test_mcscanx_view_has_reuse_checkbox_default_true():
    view = McscanxView(_FakeController(), lambda *a, **k: None)
    assert view.reuse_cache.value is True
    assert "Reuse cached genome results" in view.reuse_cache.label


def test_flet_run_passes_reuse_cache_and_shows_counts(monkeypatch):
    calls: list[dict] = []

    def fake_task(_ctx, **kwargs):
        calls.append(kwargs)
        return {"ok": True, "n_genes": 4, "n_blocks": 2, "by_genome": [],
                "cached_genomes": ["G1"], "computed_genomes": ["G2"]}

    monkeypatch.setattr(svc, "run_mcscanx_task", fake_task)
    view = McscanxView(_FakeController(), lambda *a, **k: None)
    view.genome_checks = [("G1", ft.Checkbox(value=True)),
                          ("G2", ft.Checkbox(value=True))]

    import asyncio
    asyncio.run(view._run(None))
    assert calls[-1]["reuse_cache"] is True
    assert calls[-1]["reuse_run"] is True
    assert "Reused 1 genome" in view.status.value
    assert "computed 1 genome" in view.status.value
    assert "Reused 1 genome" in view.log.value

    view.reuse_cache.value = False
    view.reuse_run.value = False
    asyncio.run(view._run(None))
    assert calls[-1]["reuse_cache"] is False
    assert calls[-1]["reuse_run"] is False
