"""Flet front-end smoke tests (no desktop session required)."""
from __future__ import annotations

import pytest

from panvariome.gui.controllers import ProjectController


@pytest.mark.parametrize("name", [
    "ProjectView", "GenomeView", "PreparationView", "ResultsView",
    "SettingsView", "LogsView", "B1View", "B2View", "OGView",
    "SyriView", "McscanxView",
])
def test_flet_views_construct(name):
    from panvariome.flet_app import app as flet_app

    cls = getattr(flet_app, name)
    view = cls(ProjectController(), lambda *a, **k: None)
    assert view is not None
    assert hasattr(view, "content")


def test_flet_app_importable():
    from panvariome.flet_app.app import main
    assert callable(main)


def test_settings_view_has_dependency_table():
    from panvariome.flet_app.app import SettingsView

    view = SettingsView(ProjectController(), lambda *a, **k: None)
    assert len(view.dep_table.columns) == 4
    assert "Dependency check" in view.summary.value


def test_collect_dependency_rows_covers_required_tools():
    from panvariome.flet_app.app import collect_dependency_rows

    rows = collect_dependency_rows()
    by_name = {row["name"]: row for row in rows}
    for name in ("minimap2", "SyRI Runtime", "DIAMOND",
                 "HMMER · hmmsearch", "HMMER · hmmbuild", "HMMER · hmmpress",
                 "MCScanX", "OrthoFinder Runtime"):
        assert name in by_name
    assert all(row["status"] in {"OK", "WARN", "MISSING", "ERROR"}
               for row in rows)


def test_project_view_columns_match_table_rows():
    from panvariome.flet_app.app import ProjectView
    from panvariome.gui.models.project_view_models import GenomeRowVM

    view = ProjectView(ProjectController(), lambda *a, **k: None)
    assert len(view.table.columns) == 9
    row = GenomeRowVM(genome_id="G1", dna_fasta="exists", gff3="exists")
    values = row.table_row()
    assert len(values) == len(view.table.columns)
    view.table.rows = [__import__("flet").DataRow(
        cells=[__import__("flet").DataCell(__import__("flet").Text(str(v))) for v in values])]
    view.table.before_update()


def test_project_view_empty_rows_are_valid():
    from panvariome.flet_app.app import ProjectView

    view = ProjectView(ProjectController(), lambda *a, **k: None)
    view.table.rows = []
    view.table.before_update()


def test_b1_tables_have_matching_columns():
    from panvariome.flet_app.app import B1View

    view = B1View(ProjectController(), lambda *a, **k: None)
    assert len(view.status_table.columns) == 7
    assert len(view.history_table.columns) == 11
    assert len(view._history_row({
        "run_id": "B1Batch_test", "kind": "B1Batch", "status": "succeeded",
        "family_labels": ["A"], "genome_ids": ["G1"], "n_tasks": 1,
        "summary": {}, "warnings": [],
    }).cells) == 11
    view.status_table.before_update()
    view.history_table.before_update()


def test_b1_strategy_dropdown_default_refresh_and_save(monkeypatch):
    import asyncio
    from types import SimpleNamespace

    from panvariome.flet_app.app import B1View

    class Controller:
        def __init__(self):
            self.saved = None

        def has_project(self):
            return True

        def b1_prepared_genomes(self):
            return []

        def b1_config(self):
            return {
                "candidate_strategy": "strict_rbh_only",
                "params": {},
                "families": [],
                "reference_proteome": "P",
                "reference_proteome_label": "Demo",
            }

        def b1_output_dir(self):
            return ""

        def b1_runs(self):
            return []

        def save_b1_config(self, *args, **kwargs):
            self.saved = (args, kwargs)
            return {"ok": True}

    controller = Controller()
    view = B1View(controller, lambda *a, **k: None)
    forward_params = {
        "evalue", "max_target_seqs", "min_identity", "min_qcov", "min_scov",
    }
    reverse_params = {"reverse_evalue", "reverse_max_target_seqs"}
    assert set(view.param_edits) == forward_params | reverse_params
    for hidden in ("max_hsps", "threads", "seg", "timeout", "min_ref_seqs"):
        assert hidden not in view.param_edits
    assert [opt.key for opt in view.candidate_strategy.options] == [
        "family_candidate", "one_to_one_rbh_only"]
    assert [opt.text for opt in view.candidate_strategy.options] == [
        "Family Candidate (Strict RBH + Non-RBH Family)", "Strict RBH only"]
    assert view.candidate_strategy.value == "family_candidate"

    page = SimpleNamespace(update=lambda: None)
    monkeypatch.setattr(B1View, "page", property(lambda self: page))
    view.refresh()
    assert view.candidate_strategy.value == "one_to_one_rbh_only"

    view.family_entries = [{"family_name": "F3H", "reference_fasta": "x"}]
    view.ref_proteome = "P"
    view.candidate_strategy.value = "one_to_one_rbh_only"
    assert asyncio.run(view._save_config(None)) is True
    assert controller.saved[1]["candidate_strategy"] == "one_to_one_rbh_only"
    saved_params = dict(controller.saved[1].get("params") or {})
    saved_reverse = dict(controller.saved[1].get("reverse_params") or {})
    assert set(saved_params) == forward_params
    assert saved_params["evalue"] == 1e-10
    assert saved_params["max_target_seqs"] == 10
    assert saved_params["min_identity"] == 50.0
    assert saved_params["min_qcov"] == 50.0
    assert saved_params["min_scov"] == 50.0
    assert set(saved_reverse) == reverse_params
    assert saved_reverse["reverse_evalue"] == 1e-10
    assert saved_reverse["reverse_max_target_seqs"] == 1
    for key in ("reverse_min_identity", "reverse_min_qcov", "reverse_min_scov"):
        assert key not in saved_params and key not in saved_reverse


def test_results_family_qc_counts():
    from panvariome.flet_app.app import ResultsView

    view = ResultsView(ProjectController(), lambda *a, **k: None)
    view.qc_lengths = {"G1": [100, 200, 12000], "G2": [50, 300]}
    view.qc_min.value = "50"
    view.qc_max.value = "10000"
    original, retained, rows = view._qc_rows()
    assert (original, retained) == (5, 4)
    assert rows[0] == ["G1", 3, 2, 1, 100, 200]
    assert rows[1] == ["G2", 2, 2, 0, 50, 300]
    assert len(view.qc_table.columns) == 6


def test_og_view_has_eight_sections():
    from panvariome.flet_app.og_page import OGView

    view = OGView(ProjectController(), lambda *a, **k: None)
    assert set(view.panels) == {
        "homology", "data", "composition", "core_pan", "heatmap",
        "multi_assoc", "two_assoc", "single_og",
    }


# ---------------------------------------------------------------------------
# MCScanX Identified Genes（Flet）
# ---------------------------------------------------------------------------
import asyncio
import json
from pathlib import Path

import flet as ft
import pandas as pd

from panvariome.flet_app.app import (
    CLASS_COLUMNS, CLASS_TABLE_LIMIT, IDENT_COLUMNS, McscanxView,
)

B1_RUN = "B1Batch_test-aaaa"


class _FakeController:
    """只提供 McscanxView 需要的接口，避免读写真实项目。"""

    root = "C:/fake_project"

    def __init__(self, runs, b1_rows, payload=None):
        self.runs = runs
        self.b1_rows = b1_rows
        self.payload = payload
        self.calls = []

    def has_project(self):
        return True

    def mcscanx_genomes(self):
        return [{"genome_id": "G1", "prepared": True, "error": ""}]

    def mcscanx_runs(self):
        return self.runs

    def b1_output_runs(self):
        return self.b1_rows

    def analyze_identified_genes(self, mc_id, b1_id, family=None):
        self.calls.append((mc_id, b1_id, family))
        return self.payload


class _FakePicker:
    def __init__(self, target):
        self.target = target

    async def get_directory_path(self):
        if isinstance(self.target, Exception):
            raise self.target
        return self.target

    async def save_file(self, **kwargs):
        if isinstance(self.target, Exception):
            raise self.target
        if self.target is None:
            return None
        target = Path(self.target)
        if target.is_dir():
            target = target / str(kwargs.get("file_name") or "download.tsv")
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(bytes(kwargs.get("src_bytes") or b""))
        return str(target)

    async def pick_files(self, **kwargs):
        from types import SimpleNamespace
        if isinstance(self.target, Exception):
            raise self.target
        if self.target is None:
            return []
        paths = self.target if isinstance(self.target, (list, tuple)) else [self.target]
        return [SimpleNamespace(path=str(p)) for p in paths]


def test_results_family_qc_export_buttons_and_count_chart(tmp_path):
    from panvariome.flet_app.app import ResultsView

    notes: list[tuple[str, bool]] = []
    view = ResultsView(
        ProjectController(),
        lambda msg=None, error=False: notes.append((str(msg), bool(error))))
    view.qc_family.value = "4CL"
    view.qc_lengths = {"G1": [100, 200, 12000], "G2": [50, 300]}
    view.qc_min.value = "1"
    view.qc_max.value = "10000"
    # 初始无可导出数据：按钮禁用
    assert view.btn_qc_chart_svg.disabled is True
    assert view.btn_qc_count_svg.disabled is True
    assert view.btn_qc_table_csv.disabled is True

    view._render_qc()
    assert view._qc_counts == {"G1": 2, "G2": 2}
    assert view._qc_table_rows == [
        ["G1", 3, 2, 1, 100, 200],
        ["G2", 2, 2, 0, 50, 300],
    ]
    assert view.qc_count_chart.visible is True
    assert view.qc_chart.visible is True
    for btn in (view.btn_qc_chart_svg, view.btn_qc_chart_pdf,
                view.btn_qc_chart_csv, view.btn_qc_count_svg,
                view.btn_qc_count_pdf, view.btn_qc_count_csv,
                view.btn_qc_table_csv):
        assert btn.disabled is False

    view._pickers.append(_FakePicker(str(tmp_path)))
    asyncio.run(view._export_qc_chart_svg(None))
    asyncio.run(view._export_qc_chart_pdf(None))
    asyncio.run(view._export_qc_chart_csv(None))
    asyncio.run(view._export_qc_count_svg(None))
    asyncio.run(view._export_qc_count_pdf(None))
    asyncio.run(view._export_qc_count_csv(None))
    asyncio.run(view._export_qc_table_csv(None))

    svg = (tmp_path / "4CL_candidate_length.svg").read_text(encoding="utf-8")
    assert "<svg" in svg and "4CL candidate length" in svg
    assert (tmp_path / "4CL_candidate_length.pdf").read_bytes()[:4] == b"%PDF"
    length_csv = pd.read_csv(
        tmp_path / "4CL_candidate_length_data.csv", encoding="utf-8-sig")
    assert list(length_csv.columns) == ["Genome", "Length"]
    assert len(length_csv) == 5
    count_csv = pd.read_csv(
        tmp_path / "4CL_gene_count_data.csv", encoding="utf-8-sig")
    assert list(count_csv.columns) == ["Genome", "Retained_Count"]
    assert dict(zip(count_csv["Genome"], count_csv["Retained_Count"])) == {
        "G1": 2, "G2": 2}
    assert (tmp_path / "4CL_gene_count.svg").exists()
    assert (tmp_path / "4CL_gene_count.pdf").read_bytes()[:4] == b"%PDF"
    table_csv = pd.read_csv(
        tmp_path / "4CL_family_qc_summary.csv", encoding="utf-8-sig")
    assert list(table_csv.columns) == [
        "Genome", "Original", "Retained", "Removed", "Min", "Max"]
    assert [str(v) for v in table_csv.iloc[0].tolist()] == [
        "G1", "3", "2", "1", "100", "200"]
    assert [str(v) for v in table_csv.iloc[1].tolist()] == [
        "G2", "2", "2", "0", "50", "300"]

    # 调整 Min/Max 后柱状图与表格同步更新
    view.qc_min.value = "100"
    view.qc_max.value = "300"
    view._render_qc()
    assert view._qc_counts == {"G1": 2, "G2": 1}
    assert view._qc_table_rows[1] == ["G2", 2, 1, 1, 300, 300]
    after_dir = tmp_path / "after"
    after_dir.mkdir()
    view._pickers = [_FakePicker(str(after_dir))]
    asyncio.run(view._export_qc_count_csv(None))
    after = pd.read_csv(
        after_dir / "4CL_gene_count_data.csv", encoding="utf-8-sig")
    assert dict(zip(after["Genome"], after["Retained_Count"])) == {
        "G1": 2, "G2": 1}

    # 取消保存：不抛异常、不新增提示
    before_notes = len(notes)
    view._pickers = [_FakePicker(None)]
    asyncio.run(view._export_qc_table_csv(None))
    assert len(notes) == before_notes

    # 无数据：导出提示错误
    empty_notes: list[tuple[str, bool]] = []
    empty = ResultsView(
        ProjectController(),
        lambda msg=None, error=False: empty_notes.append((str(msg), bool(error))))
    empty._pickers.append(_FakePicker(str(tmp_path / "empty")))
    asyncio.run(empty._export_qc_table_csv(None))
    assert empty_notes and empty_notes[-1][1] is True


def _b1_tree(root: Path) -> str:
    for fam in ("4CL", "UGT"):
        (root / "filtered_candidates" / fam).mkdir(parents=True)
    return str(root)


def _payload(families=("4CL", "UGT")):
    table = pd.DataFrame([
        {"Family": "4CL", "Genome": "G1", "Protein_ID": "p1",
         "Gene_ID": "gene1", "Code": 4, "Class": "WGD/Segmental"},
        {"Family": "4CL", "Genome": "G1", "Protein_ID": "pX",
         "Gene_ID": "", "Code": -1, "Class": "Not classified"},
        {"Family": "UGT", "Genome": "G1", "Protein_ID": "p2",
         "Gene_ID": "gene2", "Code": 3, "Class": "Tandem"},
    ])
    summary = pd.DataFrame([
        {"Family": "4CL", "Total_Genes": 2, "Singleton": 0, "Dispersed": 0,
         "Proximal": 0, "Tandem": 0, "WGD/Segmental": 1, "Not_Classified": 1},
        {"Family": "ALL", "Total_Genes": 3, "Singleton": 0, "Dispersed": 0,
         "Proximal": 0, "Tandem": 1, "WGD/Segmental": 1, "Not_Classified": 1},
    ])
    return {"ok": True, "table": table, "summary": summary,
            "by_class": {}, "n_genes": len(table), "n_missing": 1,
            "families": list(families), "warnings": []}


def _view(tmp_path, payload=None):
    b1_dir = _b1_tree(tmp_path / "B1_out" / B1_RUN)
    controller = _FakeController(
        runs=[
            {"run_id": "MCScanX_new", "ok": True, "legacy": False},
            {"run_id": "MCScanX_legacy", "ok": True, "legacy": True},
            {"run_id": "MCScanX_broken", "ok": False, "legacy": False},
        ],
        b1_rows=[{"run_id": B1_RUN, "output_dir": b1_dir,
                  "families": ["4CL", "UGT"]}],
        payload=payload or _payload(),
    )
    view = McscanxView(controller, lambda *a, **k: None)
    view.refresh()
    return view, controller


def test_mcscanx_view_has_ident_controls():
    view = McscanxView(ProjectController(), lambda *a, **k: None)
    for name in ("ident_mc", "ident_b1", "ident_family", "btn_ident_analyze",
                 "btn_ident_export", "ident_hint", "ident_table", "ident_chart"):
        assert hasattr(view, name), name
    assert [c.label.value for c in view.ident_table.columns] == list(IDENT_COLUMNS)
    assert view.btn_ident_export.disabled is True


def test_mcscanx_ident_sources_and_families(tmp_path):
    view, _controller = _view(tmp_path)
    labels = [opt.text for opt in view.ident_mc.options]
    assert labels == ["MCScanX_new", "MCScanX_legacy (historical result)",
                      "MCScanX_broken (unavailable)"]
    assert view.ident_mc.value == "MCScanX_new"

    b1_labels = [opt.text for opt in view.ident_b1.options]
    assert b1_labels == [f"{B1_RUN}  [4CL, UGT]"]
    assert view.ident_b1.value == B1_RUN

    family_keys = [opt.key for opt in view.ident_family.options]
    assert family_keys == ["", "4CL", "UGT"]
    assert view.ident_family.options[0].text == "All families"
    assert view.ident_family.value == ""


def test_mcscanx_ident_family_selection_is_preserved(tmp_path):
    view, _controller = _view(tmp_path)
    view.ident_family.value = "UGT"
    view._refresh_ident_families()
    assert view.ident_family.value == "UGT"
    # 切到一个没有 filtered_candidates 的 B1 运行：回到 All families 并提示
    view.ident_b1_rows["B1_empty"] = {"run_id": "B1_empty", "output_dir": ""}
    view.ident_b1.options.append(
        ft.DropdownOption(key="B1_empty", text="B1_empty"))
    view.ident_b1.value = "B1_empty"
    view._refresh_ident_families()
    assert [opt.key for opt in view.ident_family.options] == [""]
    assert view.ident_family.value == ""
    assert "Export Filtered" in view.ident_hint.value


def test_mcscanx_analyze_calls_controller_and_fills_table(tmp_path):
    view, controller = _view(tmp_path)
    view.ident_family.value = "4CL"
    asyncio.run(view._analyze_identified(None))

    assert controller.calls == [("MCScanX_new", B1_RUN, "4CL")]
    assert [c.label.value for c in view.ident_table.columns] == list(IDENT_COLUMNS)
    assert len(view.ident_table.rows) == 3
    header = view.ident_hint.value
    assert "3 filtered genes" in header and "unclassified 1" in header
    assert "4CL, UGT" in header
    assert view.btn_ident_export.disabled is False
    assert "Code" in view._ident_frame.columns  # 导出仍保留旧版全部列
    assert view.ident_chart.visible is True
    assert view.ident_chart.src.startswith("data:image/png;base64,")


def test_mcscanx_analyze_all_families_passes_none(tmp_path):
    view, controller = _view(tmp_path)
    assert view.ident_family.value == ""
    asyncio.run(view._analyze_identified(None))
    assert controller.calls == [("MCScanX_new", B1_RUN, None)]


def test_mcscanx_analyze_empty_table_disables_export(tmp_path):
    empty = pd.DataFrame(columns=["Family", "Genome", "Protein_ID", "Gene_ID",
                                  "Code", "Class"])
    view, _controller = _view(tmp_path, {
        "ok": True, "table": empty, "summary": empty, "by_class": {},
        "n_genes": 0, "n_missing": 0, "families": [], "warnings": [],
    })
    asyncio.run(view._analyze_identified(None))
    assert view.ident_table.rows == []
    assert view.btn_ident_export.disabled is True


def test_mcscanx_export_writes_both_tsv(tmp_path):
    view, _controller = _view(tmp_path)
    asyncio.run(view._analyze_identified(None))
    target = tmp_path / "export"
    target.mkdir()
    view._pickers.append(_FakePicker(str(target)))
    asyncio.run(view._export_identified(None))

    table = pd.read_csv(target / "identified_gene_duplicates.tsv", sep="\t")
    assert len(table) == 3
    assert {"Family", "Genome", "Gene_ID", "Protein_ID", "Class"} <= set(table.columns)
    summary = pd.read_csv(target / "identified_gene_duplicate_summary.tsv", sep="\t")
    assert list(summary.columns)[:2] == ["Family", "Total_Genes"]
    assert summary["Family"].tolist() == ["4CL", "ALL"]
    assert summary.iloc[-1]["Total_Genes"] == 3


def test_mcscanx_export_failure_notifies_error(tmp_path):
    messages = []
    view, _controller = _view(tmp_path)
    view.notify = lambda text, error=False: messages.append((text, error))
    asyncio.run(view._analyze_identified(None))
    view._pickers.append(_FakePicker(str(tmp_path / "missing")))
    asyncio.run(view._export_identified(None))
    assert messages and messages[-1][1] is True
    assert "Export failed" in messages[-1][0]


def test_mcscanx_analyze_without_selection_hints(tmp_path):
    view = McscanxView(ProjectController(), lambda *a, **k: None)
    asyncio.run(view._analyze_identified(None))
    assert view.ident_hint.value == "Select MCScanX run and B1 run first"


def _mcscanx_run_fixture(root: Path, run_id: str, n_rows: int = 3) -> dict:
    run_dir = root / "runs" / run_id
    results = run_dir / "results"
    results.mkdir(parents=True)
    summary_rows = [
        {"Genome": "G1", "Total_Genes": n_rows, "Singleton": 1,
         "Dispersed": 0, "Proximal": 0, "Tandem": 1,
         "WGD/Segmental": max(0, n_rows - 2)},
    ]
    pd.DataFrame(summary_rows).to_csv(
        results / "duplicate_summary.tsv", sep="\t", index=False,
        encoding="utf-8", lineterminator="\n")
    classes = ["Singleton", "Tandem", "WGD/Segmental"]
    rows = [{"Genome": "G1", "Gene_ID": f"gene{i}", "Protein_ID": f"p{i}",
             "Code": i % 3, "Class": classes[i % 3]}
            for i in range(n_rows)]
    pd.DataFrame(rows).to_csv(
        results / "gene_classification.tsv", sep="\t", index=False,
        encoding="utf-8", lineterminator="\n")
    (run_dir / "summary.json").write_text(json.dumps({
        "ok": True, "run_id": run_id, "n_genes": n_rows,
        "n_blocks": 1, "by_genome": summary_rows, "by_class": {},
        "dir": str(run_dir), "output_dir": str(run_dir),
    }), encoding="utf-8")
    return {"run_id": run_id, "ok": True, "legacy": False,
            "dir": str(run_dir), "n_genes": n_rows, "n_blocks": 1}


def test_mcscanx_summary_and_classification_preview_and_download(tmp_path):
    run_id = "MCScanX_test_summary"
    run_row = _mcscanx_run_fixture(tmp_path, run_id, n_rows=3)
    controller = _FakeController(runs=[run_row], b1_rows=[])
    controller.root = str(tmp_path)
    messages = []
    view = McscanxView(
        controller, lambda text, error=False: messages.append((text, error)))
    view.refresh()

    assert len(view.summary.rows) == 1
    assert [c.label.value for c in view.class_table.columns] == list(CLASS_COLUMNS)
    assert len(view.class_table.rows) == 3
    assert view.btn_summary_download.disabled is False
    assert view.btn_class_download.disabled is False
    assert "download includes all rows" in view.class_hint.value

    summary_target = tmp_path / "summary_out"
    summary_target.mkdir()
    view._pickers = [_FakePicker(str(summary_target))]
    asyncio.run(view._download_summary(None))
    summary_file = summary_target / "duplicate_summary.tsv"
    assert summary_file.is_file()
    saved_summary = pd.read_csv(summary_file, sep="\t")
    assert len(saved_summary) == 1
    assert saved_summary.iloc[0]["Total_Genes"] == 3

    class_target = tmp_path / "class_out"
    class_target.mkdir()
    view._pickers = [_FakePicker(str(class_target))]
    asyncio.run(view._download_classification(None))
    class_file = class_target / "gene_classification.tsv"
    assert class_file.is_file()
    saved_class = pd.read_csv(class_file, sep="\t")
    assert len(saved_class) == 3
    assert list(saved_class.columns) == list(CLASS_COLUMNS)


def test_mcscanx_classification_preview_limit_and_download_full(tmp_path):
    run_id = "MCScanX_test_many"
    run_row = _mcscanx_run_fixture(tmp_path, run_id, n_rows=CLASS_TABLE_LIMIT + 5)
    controller = _FakeController(runs=[run_row], b1_rows=[])
    controller.root = str(tmp_path)
    view = McscanxView(controller, lambda *a, **k: None)
    view.refresh()

    assert len(view.class_table.rows) == CLASS_TABLE_LIMIT
    assert f"Showing first {CLASS_TABLE_LIMIT}" in view.class_hint.value

    target = tmp_path / "class_all"
    target.mkdir()
    view._pickers = [_FakePicker(str(target))]
    asyncio.run(view._download_classification(None))
    saved = pd.read_csv(target / "gene_classification.tsv", sep="\t")
    assert len(saved) == CLASS_TABLE_LIMIT + 5


def test_mcscanx_summary_download_cancel_and_empty_state(tmp_path):
    controller = _FakeController(runs=[], b1_rows=[])
    controller.root = str(tmp_path)
    messages = []
    view = McscanxView(
        controller, lambda text, error=False: messages.append((text, error)))
    view.refresh()
    assert view.btn_summary_download.disabled is True
    assert view.btn_class_download.disabled is True
    asyncio.run(view._download_summary(None))
    assert messages and messages[-1][1] is True

    run_id = "MCScanX_test_cancel"
    run_row = _mcscanx_run_fixture(tmp_path, run_id, n_rows=2)
    controller.runs = [run_row]
    view.refresh()
    view._pickers = [_FakePicker(None)]
    asyncio.run(view._download_summary(None))
    assert len(messages) == 1


def test_mcscanx_gene_query_controls_initial():
    view = McscanxView(ProjectController(), lambda *a, **k: None)
    for name in (
        "query_run", "query_source", "gene_id_input", "btn_gene_upload",
        "btn_gene_query", "btn_gene_export", "gene_query_hint",
        "gene_class_table", "gene_kaks_table", "gene_class_container",
        "gene_kaks_container",
    ):
        assert hasattr(view, name), name
    assert [opt.key for opt in view.query_source.options] == [
        "classification", "kaks", "both"]
    assert view.query_source.value == "both"
    assert view.btn_gene_export.disabled is True
    assert [c.label.value for c in view.gene_class_table.columns] == list(CLASS_COLUMNS)


def test_mcscanx_gene_query_upload_query_and_export(tmp_path):
    ids_file = tmp_path / "ids.txt"
    ids_file.write_text("gene1, p2\nG2__p3\ngene1\n", encoding="utf-8")
    view, controller = _view(tmp_path)
    view._pickers = [_FakePicker(str(ids_file))]
    asyncio.run(view._pick_gene_id_file(None))
    assert view.gene_id_input.value == "gene1\np2\nG2__p3"
    assert "Loaded 3 IDs" in view.gene_file_label.value

    captured = {}

    def fake_query(run_id, ids, *, source="both"):
        captured["run_id"] = run_id
        captured["ids"] = list(ids)
        captured["source"] = source
        cls_table = pd.DataFrame([{
            "Genome": "G1", "Gene_ID": "gene1", "Protein_ID": "p1",
            "Code": 4, "Class": "WGD/Segmental",
        }])
        kaks_cols = [
            "Block_ID", "Genome_A", "Gene_A", "Protein_A", "Genome_B",
            "Gene_B", "Protein_B", "Ka", "Ks", "Ka_Ks", "Codon_Pairs",
            "Method", "Status", "E_value", "Source_File", "Matched_Side",
        ]
        kaks_table = pd.DataFrame([{
            "Block_ID": 1, "Genome_A": "G1", "Gene_A": "gene1",
            "Protein_A": "p1", "Genome_B": "G1", "Gene_B": "gene2",
            "Protein_B": "p2", "Ka": 0.1, "Ks": 0.2, "Ka_Ks": 0.5,
            "Codon_Pairs": 100, "Method": "NG86", "Status": "ok",
            "E_value": 1e-20, "Source_File": "a.collinearity",
            "Matched_Side": "A",
        }], columns=kaks_cols)
        return {
            "ok": True, "run_id": run_id, "source": source,
            "n_input": len(ids), "n_unique": len(ids),
            "classification": {
                "table": cls_table, "n_rows": 1,
                "matched_ids": ["gene1"], "unmatched_ids": ["p2", "G2__p3"],
                "warnings": [],
            },
            "kaks": {
                "table": kaks_table, "n_rows": 1, "available": True,
                "matched_ids": ["gene1"], "unmatched_ids": ["p2", "G2__p3"],
                "warnings": [],
            },
            "matched_ids": ["gene1"], "unmatched_ids": ["p2", "G2__p3"],
            "warnings": [],
        }

    controller.query_mcscanx_by_ids = fake_query
    view.query_run.value = "MCScanX_new"
    view.query_source.value = "both"
    view.gene_id_input.value = "gene1, p2\nG2__p3"
    asyncio.run(view._query_genes(None))
    assert captured == {
        "run_id": "MCScanX_new", "ids": ["gene1", "p2", "G2__p3"],
        "source": "both",
    }
    assert len(view.gene_class_table.rows) == 1
    assert len(view.gene_kaks_table.rows) == 1
    assert "Classification: 1 rows" in view.gene_query_hint.value
    assert "Ka/Ks: 1 pairs" in view.gene_query_hint.value
    assert view.btn_gene_export.disabled is False
    assert view.gene_class_container.visible is True
    assert view.gene_kaks_container.visible is True

    target = tmp_path / "query_export"
    target.mkdir()
    view._pickers = [_FakePicker(str(target))]
    asyncio.run(view._export_gene_query(None))
    cls_out = pd.read_csv(target / "gene_query_classification.tsv", sep="\t")
    kaks_out = pd.read_csv(target / "gene_query_kaks.tsv", sep="\t")
    summary_out = pd.read_csv(target / "gene_query_summary.tsv", sep="\t")
    assert list(cls_out.columns) == list(CLASS_COLUMNS)
    assert len(cls_out) == 1
    assert "Matched_Side" in kaks_out.columns and len(kaks_out) == 1
    assert summary_out.iloc[0]["Source"] == "both"


def test_mcscanx_gene_query_empty_and_kaks_unavailable(tmp_path):
    view, controller = _view(tmp_path)
    view.query_run.value = "MCScanX_new"
    view.gene_id_input.value = "  , \n"
    asyncio.run(view._query_genes(None))
    assert view.gene_query_hint.value == "Enter at least one gene ID"

    def fake_query(run_id, ids, *, source="both"):
        return {
            "ok": True, "run_id": run_id, "source": source,
            "n_input": len(ids), "n_unique": len(ids),
            "classification": {"table": pd.DataFrame(columns=list(CLASS_COLUMNS)),
                               "n_rows": 0, "matched_ids": [],
                               "unmatched_ids": list(ids), "warnings": []},
            "kaks": {"table": pd.DataFrame(columns=["Block_ID"]), "n_rows": 0,
                     "available": False, "matched_ids": [],
                     "unmatched_ids": list(ids),
                     "warnings": ["Ka/Ks result not found; run Compute Ka/Ks first."]},
            "matched_ids": [], "unmatched_ids": list(ids), "warnings": [],
        }

    controller.query_mcscanx_by_ids = fake_query
    view.query_source.value = "kaks"
    view.gene_id_input.value = "gene1"
    asyncio.run(view._query_genes(None))
    assert "Compute Ka/Ks" in view.gene_query_hint.value
    assert view.btn_gene_export.disabled is True
    assert view.gene_class_container.visible is False
    assert view.gene_kaks_container.visible is True


# ---------------------------------------------------------------------------
# Minimap2 + SyRI：Reference 单选 + Query 多选
# ---------------------------------------------------------------------------
import types

from panvariome.flet_app import app as flet_app
from panvariome.flet_app.app import SyriView, _safe_dir_label, _unique_query_dirs


class _SyriController:
    def __init__(self, genomes, root):
        self.genomes = genomes
        self.root = root

    def has_project(self):
        return True

    def open_project(self, root):
        return {"ok": True, "root": str(root), "project": {"genomes": self.genomes}}


def _fasta(path: Path, name: str = "Chr1") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f">{name}\nACGTACGT\n", encoding="utf-8")
    return path


def _syri_view(tmp_path, n=3, missing=()):
    genomes = []
    for index in range(1, n + 1):
        gid = f"G{index}"
        path = (tmp_path / f"{gid}.fa" if gid in missing
                else _fasta(tmp_path / f"{gid}.fa", f"Chr{index}"))
        genomes.append({"genome_id": gid, "dna_fasta": str(path)})
    view = SyriView(_SyriController(genomes, tmp_path / "project"),
                    lambda *a, **k: None)
    view.refresh()
    return view


def _check_queries(view, ids):
    for gid, _path, cb in view.qry_checks:
        cb.value = gid in ids


def _cell(view, row, column):
    return view.result.rows[row].cells[column].content.value


def _ok_validation(reference, query, out_dir, *, prefix="sample"):
    return {"ok": True, "errors": [], "warnings": [], "out_dir": str(out_dir)}


class _SyriBackend:
    def __init__(self, view=None, status="SUCCESS"):
        self.calls = []
        self.view = view
        self.status = status

    def __call__(self, reference, query, out_dir, **kwargs):
        self.calls.append((str(reference), str(query), str(out_dir), kwargs))
        if self.view is not None:
            self.view._cancel.set()
        return {"status": self.status, "reference": str(reference),
                "query": str(query), "out_dir": str(out_dir),
                "paf": str(Path(out_dir) / "alignment.paf"),
                "warnings": [], "failure_reasons": [], "outputs": {}}


class _RecordingPicker:
    def __init__(self, files):
        self.files = files
        self.kwargs = None

    async def pick_files(self, **kwargs):
        self.kwargs = kwargs
        return [types.SimpleNamespace(path=p) for p in self.files]


def test_syri_refresh_without_project_does_not_crash():
    view = SyriView(ProjectController(), lambda *a, **k: None)
    view.refresh()
    assert view._project_rows == {}
    assert view.ref_project.options == []
    assert view.ref_project.value == ""


def test_syri_ref_dropdown_uses_genome_id(tmp_path):
    view = _syri_view(tmp_path)
    assert [opt.key for opt in view.ref_project.options] == ["G1", "G2", "G3"]
    assert view.ref_project.value == "G1"
    assert view._selected_ref() == str(tmp_path / "G1.fa")
    assert len(view.qry_checks) == 3


def test_syri_multiselect_queries_and_missing_fasta(tmp_path):
    view = _syri_view(tmp_path, missing=("G3",))
    labels = [cb.label for _gid, _path, cb in view.qry_checks]
    assert "G3  [MISSING]" in labels
    g3 = [cb for gid, _p, cb in view.qry_checks if gid == "G3"][0]
    assert g3.disabled is True

    _check_queries(view, {"G1", "G2"})
    assert view._selected_queries() == [
        ("G1", str(tmp_path / "G1.fa")), ("G2", str(tmp_path / "G2.fa"))]

    # refresh 后保留勾选状态
    view.refresh()
    checked = {gid for gid, _p, cb in view.qry_checks if cb.value}
    assert checked == {"G1", "G2"}


def test_syri_external_query_pick_multiple(tmp_path):
    view = _syri_view(tmp_path)
    first = _fasta(tmp_path / "external" / "qryA.fa")
    second = _fasta(tmp_path / "external" / "qryB.fa")
    picker = _RecordingPicker([str(first), str(second), str(first)])
    view._pickers.append(picker)
    view.qry_source.value = "external"
    view._toggle_sources()
    asyncio.run(view._pick_qry(None))

    assert picker.kwargs["allow_multiple"] is True
    assert view.qry_external_files == [str(first), str(second)]
    assert view._selected_queries() == [("qryA", str(first)), ("qryB", str(second))]
    assert [c.controls[0].value for c in view.qry_external_list.controls
            if isinstance(c, ft.Row)] == ["qryA.fa", "qryB.fa"]

    assert view.qry_hint.value == "Selected 2 queries"
    view._remove_external(str(first))
    assert view.qry_external_files == [str(second)]
    assert view.qry_hint.value == "Selected 1 queries"


def test_syri_run_two_queries(tmp_path, monkeypatch):
    view = _syri_view(tmp_path)
    out = Path(view.controller.root) / "sv_results"
    _check_queries(view, {"G2", "G3"})
    monkeypatch.setattr(flet_app.services_syri, "validate_syri_inputs", _ok_validation)
    backend = _SyriBackend()
    monkeypatch.setattr(flet_app.syri_backend, "run_syri_from_fasta", backend)

    asyncio.run(view._run(None))

    assert len(backend.calls) == 2
    assert [Path(call[2]) for call in backend.calls] == [out / "G2", out / "G3"]
    assert len(view.result.rows) == 2
    assert _cell(view, 0, 0) == "G2" and _cell(view, 0, 1) == "SUCCESS"
    assert _cell(view, 1, 0) == "G3"
    assert view.status.value == "Completed 2/2 (failed 0, skipped 0)"
    assert "===== G2 =====" in view.log.value and "===== G3 =====" in view.log.value
    assert view._busy is False and view.btn_run.disabled is False


def test_syri_run_skips_invalid_query(tmp_path, monkeypatch):
    view = _syri_view(tmp_path)
    view.out_dir.value = str(tmp_path / "out")
    _check_queries(view, {"G2", "G3"})

    def validate(reference, query, out_dir, *, prefix="sample"):
        if Path(query).name.startswith("G2"):
            return {"ok": False, "errors": ["Query FASTA 不存在"], "warnings": []}
        return {"ok": True, "errors": [], "warnings": []}

    monkeypatch.setattr(flet_app.services_syri, "validate_syri_inputs", validate)
    backend = _SyriBackend()
    monkeypatch.setattr(flet_app.syri_backend, "run_syri_from_fasta", backend)

    asyncio.run(view._run(None))

    assert len(backend.calls) == 1
    assert Path(backend.calls[0][2]).name == "G3"
    assert [row["status"] for row in view._result_rows] == ["SKIPPED", "SUCCESS"]
    assert "Query FASTA 不存在" in view._result_rows[0]["warnings"]
    assert view.status.value == "Completed 1/2 (failed 0, skipped 1)"


def test_syri_run_without_query_does_not_call_backend(tmp_path, monkeypatch):
    view = _syri_view(tmp_path)
    view.out_dir.value = str(tmp_path / "out")
    backend = _SyriBackend()
    monkeypatch.setattr(flet_app.syri_backend, "run_syri_from_fasta", backend)

    asyncio.run(view._run(None))

    assert backend.calls == []
    assert view.status.value == "Select a Reference, at least one Query, and an output directory"


def test_syri_run_out_dir_none_does_not_crash(tmp_path, monkeypatch):
    view = _syri_view(tmp_path)
    view.controller = None
    view.out_dir.value = None
    _check_queries(view, {"G2"})
    backend = _SyriBackend()
    monkeypatch.setattr(flet_app.syri_backend, "run_syri_from_fasta", backend)

    asyncio.run(view._run(None))

    assert backend.calls == []
    assert view.status.value == "Select a Reference, at least one Query, and an output directory"


def test_syri_single_query_uses_query_subdir(tmp_path, monkeypatch):
    view = _syri_view(tmp_path)
    out = Path(view.controller.root) / "sv_results"
    _check_queries(view, {"G2"})
    monkeypatch.setattr(flet_app.services_syri, "validate_syri_inputs", _ok_validation)
    backend = _SyriBackend()
    monkeypatch.setattr(flet_app.syri_backend, "run_syri_from_fasta", backend)

    asyncio.run(view._run(None))

    assert len(backend.calls) == 1
    assert Path(backend.calls[0][2]) == out / "G2"


def test_syri_output_root_follows_project(tmp_path):
    view = _syri_view(tmp_path)
    expected = Path(view.controller.root) / "sv_results"
    assert view._sv_output_root() == expected
    assert view.out_dir.value == str(expected)


def test_syri_cancel_stops_remaining_queries(tmp_path, monkeypatch):
    view = _syri_view(tmp_path)
    view.out_dir.value = str(tmp_path / "out")
    _check_queries(view, {"G2", "G3"})
    monkeypatch.setattr(flet_app.services_syri, "validate_syri_inputs", _ok_validation)
    backend = _SyriBackend(view=view)
    monkeypatch.setattr(flet_app.syri_backend, "run_syri_from_fasta", backend)

    asyncio.run(view._run(None))

    assert len(backend.calls) == 1
    assert [row["status"] for row in view._result_rows] == ["SUCCESS", "CANCELLED"]
    assert view._result_rows[1]["warnings"] == "Cancelled, not started"
    assert view.status.value.startswith("Cancelled")


def test_syri_busy_blocks_duplicate_run(tmp_path, monkeypatch):
    view = _syri_view(tmp_path)
    view.out_dir.value = str(tmp_path / "out")
    _check_queries(view, {"G2"})
    backend = _SyriBackend()
    monkeypatch.setattr(flet_app.syri_backend, "run_syri_from_fasta", backend)
    view._busy = True

    asyncio.run(view._run(None))

    assert backend.calls == []
    assert view.status.value == "Running; wait for the current batch to finish"


def test_syri_output_dir_label_sanitize_and_dedup(tmp_path):
    assert _safe_dir_label('Bna:ZS11*?') == "Bna_ZS11__"
    assert _safe_dir_label("G1.") == "G1"
    assert _safe_dir_label("") == "query"
    dirs = _unique_query_dirs(tmp_path / "out", ["G1", "G1", "g1"])
    assert [p.name for p in dirs] == ["G1", "G1_2", "g1_3"]
    assert all(p.parent == tmp_path / "out" for p in dirs)
    assert _unique_query_dirs(tmp_path / "out", ["G1"])[0] == tmp_path / "out" / "G1"


# ---------------------------------------------------------------------------
# Flet SV analysis：批次索引 → 四页签（Dashboard / Type / Gene / Details）
# ---------------------------------------------------------------------------
SV_BATCH_ROWS = (
    ("chr1", "100", "110", "ACGTACGTAC", "ACG", "chr1", "100", "102", "a1", "p1", "DEL", "-"),
    ("chr1", "200", "260", "-", "-", "chr1", "200", "260", "a2", "p2", "DEL", "-"),
    ("chr1", "400", "700", "-", "-", "chr1", "400", "700", "a3", "p3", "DEL", "-"),
    ("chr1", "800", "800", "A", "AAAAAA", "chr1", "800", "806", "a4", "p4", "INS", "-"),
    ("chr1", "900", "900", "A", "AAAAAAAAAAAA", "chr1", "900", "912", "a5", "p5", "INS", "-"),
    ("chr1", "1000", "1200", "-", "-", "chr1", "1000", "1200", "a6", "p6", "INV", "-"),
    ("chr1", "1400", "1500", "-", "-", "chr1", "1400", "1500", "a7", "p7", "TRANS", "-"),
    ("-", "-", "-", "-", "-", "chr1", "1600", "1700", "a8", "p8", "NOTAL", "-"),
    ("chr1", "300", "300", "A", "T", "chr1", "300", "300", "a9", "p9", "SNP", "-"),
)

SV_GFF_ROWS = (
    "##gff-version 3",
    "chr1\tt\tgene\t90\t130\t.\t+\t.\tID=g1",
    "chr1\tt\tCDS\t100\t110\t.\t+\t0\tID=cds1;Parent=g1",
    "chr1\tt\tgene\t790\t820\t.\t+\t.\tID=g2",
    "chr1\tt\tCDS\t800\t806\t.\t+\t0\tID=cds2;Parent=g2",
)

SV_ROWS_TEXT = "\n".join("\t".join(r) for r in SV_BATCH_ROWS) + "\n"


def _write_batch_outs(root: Path, labels=("G1", "G2")) -> list[dict[str, str]]:
    entries: list[dict[str, str]] = []
    for label in labels:
        out_dir = root / label
        out_dir.mkdir(parents=True)
        (out_dir / "samplesyri.out").write_text(SV_ROWS_TEXT, encoding="utf-8")
        entries.append({"label": label, "out": str(out_dir),
                        "prefix": "sample", "status": "SUCCESS"})
    return entries


@pytest.fixture()
def sv_batch(tmp_path: Path):
    from panvariome.flet_app.sv_page import build_batch_index

    out = tmp_path / "sv_batch"
    entries = _write_batch_outs(out)
    gff = tmp_path / "ref.gff3"
    gff.write_text("\n".join(SV_GFF_ROWS) + "\n", encoding="utf-8")
    res = build_batch_index(entries, out, gff_path=gff)
    assert res.ok, res.message
    return entries, res.db_path, gff


def _sv_view(entries, db_path, gff="", picker=None):
    from panvariome.flet_app.sv_page import SVResultView

    return SVResultView(db_path=db_path, entries=entries, gff_path=gff,
                        picker=picker, notify=lambda *a, **k: None)


def test_sv_result_view_has_four_tabs(sv_batch):
    entries, db, gff = sv_batch
    view = _sv_view(entries, db, gff)
    labels = [tab.label for tab in view.tabs.content.controls[0].tabs]
    assert labels == ["Dashboard", "Type statistics", "Gene query",
                      "Structural variant details"]
    assert view._gene_available is True
    assert view.btn_query.disabled is False


def test_sv_dashboard_kpis_figures_and_tables(sv_batch):
    entries, db, gff = sv_batch
    view = _sv_view(entries, db, gff)
    asyncio.run(view.load())

    assert view.kpi["samples"].value == "2"
    assert int(view.kpi["total"].value.replace(",", "")) > 0
    for key in ("dash_class", "dash_stack", "dash_chr", "dash_len", "dash_share"):
        assert view._figs[key]["fig"] is not None, key
        assert view._figs[key]["fig"].axes, key
        assert view._figs[key]["image"].visible is True

    # 共享表：min_samples 提高后行数减少（两个样本时 >=3 条为空）
    assert view._shared_raw is not None and len(view._shared_raw) > 0
    before = len(view._shared_raw)
    view.shared_min.value = "3"
    asyncio.run(view._reload_sharing(None))
    assert len(view._shared_raw) == 0
    assert before > 0
    assert view.type_matrix_body.controls


def test_sv_type_statistics_modes_and_density_csv(sv_batch):
    entries, db, gff = sv_batch
    view = _sv_view(entries, db, gff)
    asyncio.run(view.load())

    assert view._figs["type_stack"]["fig"] is not None
    for mode in ("stack", "percent", "dodge_log"):
        view.bar_mode.value = mode
        asyncio.run(view._on_bar_mode(None))
        assert view._figs["type_stack"]["fig"].axes

    data = view._figs["type_density"]["data"]
    assert isinstance(data, pd.DataFrame)
    assert list(data.columns) == ["Sample", "Type", "Len", "Dens"]
    assert len(data) > 0
    from panvariome.flet_app.sv_page import _csv_bytes

    payload = _csv_bytes(data)
    assert payload.startswith(b"\xef\xbb\xbf")   # UTF-8 BOM
    assert b"Sample,Type,Len,Dens" in payload


def test_sv_gene_query_figures_and_matrix(sv_batch):
    entries, db, gff = sv_batch
    view = _sv_view(entries, db, gff)
    asyncio.run(view.load())
    view.gene_input.value = "g1, g2"
    view.flank.value = "0"
    asyncio.run(view._run_gene_query(None))

    assert int(view.gkpi["genes"].value.replace(",", "")) == 2
    assert int(view.gkpi["hits"].value.replace(",", "")) > 0
    for key in ("gene_pooled", "gene_heat", "gene_region", "gene_counts",
                "gene_matrix"):
        assert view._figs[key]["fig"] is not None, key
        assert view._figs[key]["fig"].axes, key
    assert view._matrix_wide_cache is not None
    assert view.hits_body.controls

    # 按基因视图：只保留一个基因
    view.matrix_mode.value = "gene"
    view.matrix_gene.value = "g1"
    asyncio.run(view._render_matrix())
    assert set(view._matrix_wide_cache["Gene"].astype(str)) == {"g1"}


def test_sv_details_defaults_to_sr(sv_batch):
    from panvariome.gui import services

    entries, db, gff = sv_batch
    view = _sv_view(entries, db, gff)
    asyncio.run(view.load())
    assert view.detail_sample.value == "G1"
    assert view._detail_cache is not None and len(view._detail_cache) == 2
    assert list(view._detail_cache.columns) == list(services.DETAIL_COLUMNS)
    assert set(view._detail_cache["Type"]) == {"INV", "TRANS"}


class _SvRecordingPicker:
    def __init__(self):
        self.calls: list[dict] = []

    async def save_file(self, **kwargs):
        self.calls.append(kwargs)
        return None


def test_sv_exports_svg_pdf_csv_are_not_empty(sv_batch):
    entries, db, gff = sv_batch
    picker = _SvRecordingPicker()
    view = _sv_view(entries, db, gff, picker=picker)
    asyncio.run(view.load())

    asyncio.run(view.export_figure("dash_class", "svg"))
    asyncio.run(view.export_figure("dash_class", "pdf"))
    asyncio.run(view.export_table(view._shared_raw, "shared_sv"))
    assert len(picker.calls) == 3

    svg, pdf, csv = (c["src_bytes"] for c in picker.calls)
    assert svg.startswith(b"<?xml") and b"<svg" in svg and len(svg) > 1000
    assert pdf.startswith(b"%PDF-") and len(pdf) > 1000
    assert csv.startswith(b"\xef\xbb\xbf") and len(csv) > 20


def test_sv_gene_query_disabled_without_gff(tmp_path: Path):
    from panvariome.flet_app.sv_page import SVResultView, build_batch_index

    out = tmp_path / "nogff"
    entries = _write_batch_outs(out)
    res = build_batch_index(entries, out)          # 无 GFF 也能建库
    assert res.ok, res.message
    view = SVResultView(db_path=res.db_path, entries=entries,
                        notify=lambda *a, **k: None)
    assert view._gene_available is False
    assert view.btn_query.disabled is True
    assert "GFF" in view.gene_hint.value

    asyncio.run(view.load())
    # 其他页签照常可用
    assert view._figs["dash_class"]["fig"] is not None
    assert view._detail_cache is not None
    asyncio.run(view._run_gene_query(None))
    assert "GFF" in view.gene_hint.value


def test_sv_view_empty_data_does_not_crash(tmp_path: Path):
    from panvariome.flet_app.sv_page import SVResultView

    view = SVResultView(db_path=tmp_path / "missing.db", entries=[],
                        notify=lambda *a, **k: None)
    asyncio.run(view.load())
    assert view._payload is None
    assert view._figs["dash_class"]["fig"] is None
    asyncio.run(view._reload_sharing(None))
    asyncio.run(view._run_gene_query(None))
    assert view.detail_sample.options == []
    assert len(view.tabs.content.controls[0].tabs) == 4


def test_syri_run_requires_manual_sv_index_and_opens_sv_analysis(
        tmp_path: Path, monkeypatch):
    view = _syri_view(tmp_path)
    view.out_dir.value = str(tmp_path / "out")
    _check_queries(view, {"G1", "G2"})
    monkeypatch.setattr(flet_app.services_syri, "validate_syri_inputs", _ok_validation)

    def backend(reference, query, out_dir, **kwargs):
        target = Path(out_dir)
        target.mkdir(parents=True, exist_ok=True)
        prefix = str(kwargs.get("prefix") or "sample")
        (target / f"{prefix}syri.out").write_text(SV_ROWS_TEXT, encoding="utf-8")
        return {"status": "SUCCESS", "reference": str(reference),
                "query": str(query), "out_dir": str(out_dir),
                "paf": str(target / "alignment.paf"),
                "warnings": [], "failure_reasons": [], "outputs": {}}

    monkeypatch.setattr(flet_app.syri_backend, "run_syri_from_fasta", backend)

    asyncio.run(view._run(None))

    # 运行完成后不自动建库
    root = Path(view.controller.root) / "sv_results"
    db = root / "_panvariome" / "sv_index.sqlite"
    assert view._sv_db is None
    assert view.btn_open_sv.disabled is True
    assert not db.exists()
    assert {e["label"] for e in view._sv_candidate_entries} == {"G1", "G2"}
    assert "G3" not in {e["label"] for e in view._sv_candidate_entries}

    # Open SV 在没有索引时只提示，不自动建库
    asyncio.run(view._open_sv(None))
    assert view.sv_view is None
    assert not db.exists()
    assert "SV index not built" in view.sv_status.value

    # 未勾选任何基因组时拒绝建库
    asyncio.run(view._build_sv_clicked(None))
    assert not db.exists()
    assert "Select at least one genome" in view.sv_status.value

    # 用户手动只勾选 G1，索引只能包含 G1
    for entry, cb in view._sv_candidate_checks:
        cb.value = entry["label"] == "G1"
    result = asyncio.run(view._build_sv_clicked(None))
    assert result is not None and result.ok
    assert db.is_file()
    assert view._sv_db == db
    assert [e["label"] for e in view._sv_entries] == ["G1"]
    assert str(db) in view.sv_status.value
    import sqlite3
    with sqlite3.connect(db) as conn:
        samples = {r[0] for r in conn.execute("SELECT DISTINCT sample FROM sv")}
    assert samples == {"G1"}
    assert view.btn_open_sv.disabled is False

    asyncio.run(view._open_sv(None))
    assert view.sv_view is not None
    assert view.sv_view.kpi["samples"].value == "1"
    assert len(view.sv_view.tabs.content.controls[0].tabs) == 4

    view._close_sv(None)
    assert view.sv_view is None





def test_syri_upload_external_out_files_and_build(tmp_path: Path, monkeypatch):
    view = _syri_view(tmp_path)
    first = tmp_path / "up1" / "foo.out"
    second = tmp_path / "up2" / "foo.out"
    for path in (first, second):
        path.parent.mkdir(parents=True)
        path.write_text(SV_ROWS_TEXT, encoding="utf-8")

    picker = _RecordingPicker([str(first), str(second)])
    view._pickers = [picker]
    asyncio.run(view._pick_sv_out_files(None))

    assert picker.kwargs["allow_multiple"] is True
    assert "out" in picker.kwargs["allowed_extensions"]
    assert [e["label"] for e in view._sv_candidate_entries] == ["foo", "foo_2"]
    assert all(cb.value for _entry, cb in view._sv_candidate_checks)
    shown = [str(cb.label) for _entry, cb in view._sv_candidate_checks]
    assert any("foo.out · uploaded" in text for text in shown)

    # Refresh keeps uploaded entries in the same page session.
    view.refresh()
    assert [e["label"] for e in view._sv_candidate_entries] == ["foo", "foo_2"]

    gff = tmp_path / "ref.gff3"
    gff.write_text("\n".join(SV_GFF_ROWS) + "\n", encoding="utf-8")
    validation = asyncio.run(view._preflight_sv_gff(
        list(view._sv_candidate_entries), str(gff)))
    assert validation.ok is True

    result = asyncio.run(view._build_sv_clicked(None))
    assert result is not None and result.ok
    root = Path(view.controller.root) / "sv_results"
    db = root / "_panvariome" / "sv_index.sqlite"
    assert db.is_file()
    import sqlite3
    with sqlite3.connect(db) as conn:
        samples = {r[0] for r in conn.execute("SELECT DISTINCT sample FROM sv")}
    assert samples == {"foo", "foo_2"}
    assert "SV index: 2 samples" in view.sv_status.value

    asyncio.run(view._open_sv(None))
    assert view.sv_view is not None
    asyncio.run(view.sv_view.load())
    assert view.sv_view._payload is not None
    assert view.sv_view.kpi["samples"].value == "2"
    view._close_sv(None)


def test_syri_open_sv_finds_user_cache_index(tmp_path: Path, monkeypatch):
    from panvariome.flet_app import sv_page
    from panvariome.sv import index as sv_index

    cache_root = tmp_path / "cache"
    monkeypatch.setattr(sv_page.apppaths, "cache_dir", lambda: cache_root)
    view = _syri_view(tmp_path)
    root = Path(view.controller.root) / "sv_results"
    entries = _write_batch_outs(root)
    fallback = sv_page.user_sv_index_path(root)
    built = sv_index.build_index(
        paths=[Path(e["out"]) / "samplesyri.out" for e in entries],
        db_path=fallback,
        samples=[e["label"] for e in entries],
        edition="online",
    )
    assert built.ok, built.message

    view.refresh()
    assert view._sv_db == fallback
    assert view.btn_open_sv.disabled is False
    asyncio.run(view._open_sv(None))
    assert view.sv_view is not None
    assert view.sv_view.kpi["samples"].value == "2"


def test_syri_build_status_shows_user_cache_path(tmp_path: Path, monkeypatch):
    from panvariome.flet_app import sv_page
    from panvariome.sv.index import IndexBuildResult

    view = _syri_view(tmp_path)
    root = Path(view.controller.root) / "sv_results"
    _write_batch_outs(root)
    view.refresh()
    for _entry, cb in view._sv_candidate_checks:
        cb.value = True

    cache_root = tmp_path / "cache"
    monkeypatch.setattr(sv_page.apppaths, "cache_dir", lambda: cache_root)
    fallback = sv_page.user_sv_index_path(root)

    def fake_build(_entries, _out_root, **_kwargs):
        return IndexBuildResult(ok=True, db_path=fallback, n_samples=2,
                                n_total=10, n_shared=0,
                                message="项目目录建库失败，已回退到用户缓存")

    monkeypatch.setattr(flet_app, "build_batch_index", fake_build)
    result = asyncio.run(view._build_sv_clicked(None))
    assert result is not None and result.ok
    assert "User cache" in view.sv_status.value
    assert str(fallback) in view.sv_status.value


def test_syri_manual_gff_validate_embed_and_update(tmp_path: Path):
    view = _syri_view(tmp_path)
    root = Path(view.controller.root) / "sv_results"
    _write_batch_outs(root)

    good = tmp_path / "good.gff3"
    good.write_text(
        "##gff-version 3\n"
        "chr1\tt\tgene\t90\t130\t.\t+\t.\tID=g1\n"
        "chr1\tt\tCDS\t100\t110\t.\t+\t0\tID=c1;Parent=g1\n",
        encoding="utf-8",
    )
    view.controller.genomes[0]["genome_id"] = "Bna_ZS11"
    view.controller.genomes[0]["gff3"] = str(good)
    view.refresh()
    assert view.sv_gff.value == str(good)

    for _entry, cb in view._sv_candidate_checks:
        cb.value = True
    result = asyncio.run(view._build_sv_clicked(None))
    assert result is not None and result.ok, view.sv_status.value
    db = Path(view._sv_db)
    import sqlite3
    with sqlite3.connect(db) as conn:
        assert conn.execute("SELECT COUNT(*) FROM gene").fetchone()[0] == 1
        assert conn.execute("SELECT COUNT(*) FROM cds").fetchone()[0] == 1

    # 不合格 GFF：更新必须被拒绝，原注释保持不变
    bad = tmp_path / "bad.gff3"
    bad.write_text(
        "##gff-version 3\n"
        "chrX\tt\tgene\t10\t20\t.\t+\t.\tID=gx\n",
        encoding="utf-8",
    )
    view.sv_gff.value = str(bad)
    asyncio.run(view._update_sv_gff(None))
    assert "failed" in view.sv_gff_status.value
    with sqlite3.connect(db) as conn:
        assert conn.execute("SELECT COUNT(*) FROM gene").fetchone()[0] == 1

    # 换成匹配的新 GFF：原地更新，不需要重建 SV 表
    good2 = tmp_path / "good2.gff3"
    good2.write_text(
        "##gff-version 3\n"
        "chr1\tt\tgene\t90\t130\t.\t+\t.\tID=g1\n"
        "chr1\tt\tgene\t500\t600\t.\t-\t.\tID=g2\n"
        "chr1\tt\tCDS\t100\t110\t.\t+\t0\tID=c1;Parent=g1\n"
        "chr1\tt\tCDS\t520\t560\t.\t-\t0\tID=c2;Parent=g2\n",
        encoding="utf-8",
    )
    view.sv_gff.value = str(good2)
    asyncio.run(view._update_sv_gff(None))
    assert "GFF annotation updated" in view.sv_gff_status.value
    with sqlite3.connect(db) as conn:
        assert conn.execute("SELECT COUNT(*) FROM gene").fetchone()[0] == 2
        assert conn.execute("SELECT COUNT(*) FROM cds").fetchone()[0] == 2


def test_sv_rebuild_matrix_uses_display_hits(sv_batch):
    entries, db, gff = sv_batch
    view = _sv_view(entries, db, gff)
    asyncio.run(view.load())
    view.gene_input.value = "g1, g2"
    asyncio.run(view._run_gene_query(None))
    assert view._gene is not None
    asyncio.run(view._rebuild_matrix(None))
    assert "Matrix rebuilt with" in view.status.value
    assert view._gene.get("matrix") is not None


def test_genome_view_has_no_duplicate_open_project_entry():
    from panvariome.flet_app.app import GenomeView, ProjectView

    view = GenomeView(ProjectController(), lambda *a, **k: None)
    assert not hasattr(view, "_open_project")
    assert not hasattr(view, "project_label")
    assert view.update_id is not None
    assert view.batch_status is not None

    def texts(ctrl):
        out = []
        if ctrl is None:
            return out
        for attr in ("value", "label", "text"):
            v = getattr(ctrl, attr, None)
            if isinstance(v, str):
                out.append(v)
        content = getattr(ctrl, "content", None)
        if isinstance(content, str):
            out.append(content)
        elif content is not None and not isinstance(ctrl, type(content)):
            out.extend(texts(content))
        for child in getattr(ctrl, "controls", None) or []:
            out.extend(texts(child))
        return out

    assert "打开项目目录" not in texts(view.content)
    # Project Overview 的正式入口仍然保留
    project = ProjectView(ProjectController(), lambda *a, **k: None)
    assert hasattr(project, "_open") and hasattr(project, "_pick_root")


def test_genome_view_dropdown_switch_updates_edit_genome_info():
    import dataclasses
    import flet as ft
    from panvariome.flet_app.app import GenomeView

    field_names = {f.name for f in dataclasses.fields(ft.Dropdown)}
    assert "on_select" in field_names and "on_change" not in field_names

    view = GenomeView(ProjectController(), lambda *a, **k: None)
    assert callable(view.update_id.on_select)
    assert "on_select" in view.update_id._values
    view.rows = [
        {
            "genome_id": "Bna_ZS4", "input_kind": "dna+protein",
            "preparation": "prepared", "last_replaced_at": None,
            "files_info": {
                "dna_fasta": {"path": r"D:/x/ZS4.fa", "size": 100, "sha256": "aaaa1111"},
                "protein_fasta": {"path": r"D:/x/ZS4.faa", "size": 50, "sha256": "bbbb2222"},
            },
        },
        {
            "genome_id": "Bna_zheyou", "input_kind": "dna+protein",
            "preparation": "prepared", "last_replaced_at": None,
            "files_info": {
                "dna_fasta": {"path": r"D:/pan_genome/mummer/Bna_zheyou.fasta",
                              "size": 906641529, "sha256": "3c94263dac7f779d"},
                "protein_fasta": {"path": r"D:/pan_genome/pep/Bna_zheyou.fa",
                                  "size": 46490103, "sha256": "f0d6dae36403f105"},
                "gff3": {"path": r"D:/pan_genome/gff/Bna_zheyou.gff3",
                         "size": 131206503, "sha256": "d8bda0b128ed0610"},
            },
        },
    ]
    view.update_id.options = [__import__("flet").DropdownOption(key=r["genome_id"], text=r["genome_id"])
                              for r in view.rows]
    view.update_id.value = "Bna_ZS4"
    view._render_file_info()
    assert "Genome: Bna_ZS4" in view.genome_file_info.value
    assert "ZS4.fa" in view.genome_file_info.value

    view.update_dna.value = "old.fa"
    view.update_status.value = "old status"
    view.history_text.visible = True
    view.history_text.value = "old history"
    view._remove_armed_gid = "Bna_ZS4"

    view.update_id.value = "Bna_zheyou"
    view.update_id.on_select(None)

    info = view.genome_file_info.value
    assert "Genome: Bna_zheyou" in info
    assert "Bna_zheyou.fasta" in info
    assert "906,641,529 bytes" in info
    assert "SHA256 3c94263dac7f779d" in info
    assert "Bna_ZS4" not in info
    assert view._selected_gid() == "Bna_zheyou"
    assert view.update_dna.value == ""
    assert view.update_status.value == ""
    assert view.history_text.visible is False
    assert view.history_text.value == ""
    assert view._remove_armed_gid == ""


def test_genome_view_refresh_without_project_clears_selection():
    from panvariome.flet_app.app import GenomeView

    view = GenomeView(ProjectController(), lambda *a, **k: None)
    view.update_id.value = "stale"
    view.genome_file_info.value = "old"
    view.refresh()
    assert view.update_id.value == ""
    assert view.update_id.options == []
    assert "Select a genome" in view.genome_file_info.value



def test_syri_two_column_layout_and_source_panels(tmp_path):
    view = _syri_view(tmp_path)
    row = view.selection_row
    assert row.controls[0] is view.ref_column
    assert row.controls[2] is view.qry_column

    ref_controls = view.ref_column.content.controls
    assert ref_controls.index(view.ref_source) < ref_controls.index(view.ref_project_panel)
    assert ref_controls.index(view.ref_project_panel) < ref_controls.index(view.ref_external_panel)

    qry_controls = view.qry_column.content.controls
    assert qry_controls.index(view.qry_source) < qry_controls.index(view.qry_project_panel)
    assert qry_controls.index(view.qry_project_panel) < qry_controls.index(view.qry_external_panel)

    assert view.ref_project_panel.visible is True
    assert view.ref_external_panel.visible is False
    assert view.qry_project_panel.visible is True
    assert view.qry_external_panel.visible is False

    view.ref_source.value = "external"
    view.qry_source.value = "external"
    view._toggle_sources()
    assert view.ref_project_panel.visible is False
    assert view.ref_external_panel.visible is True
    assert view.gff_row.visible is True
    assert view.btn_pick_ref.disabled is False
    assert view.qry_project_panel.visible is False
    assert view.qry_external_panel.visible is True
    assert view.btn_pick_qry.disabled is False

    view.ref_source.value = "project"
    view.qry_source.value = "project"
    view._toggle_sources()
    assert view.ref_project_panel.visible is True
    assert view.ref_external_panel.visible is False
    assert view.gff_row.visible is False
    assert view.qry_project_panel.visible is True
    assert view.qry_external_panel.visible is False


def test_sv_export_passes_project_download_dir_and_fallback(sv_batch, tmp_path):
    from panvariome.flet_app.sv_page import SVResultView

    entries, db, gff = sv_batch
    picker = _SvRecordingPicker()
    view = SVResultView(
        db_path=db, entries=entries, gff_path=gff, picker=picker,
        notify=lambda *a, **k: None, download_dir=tmp_path)
    asyncio.run(view.load())
    asyncio.run(view.export_figure("dash_class", "svg"))
    assert picker.calls
    assert picker.calls[0]["initial_directory"] == str(tmp_path)

    class BrokenPicker:
        async def save_file(self, **kwargs):
            raise RuntimeError("file picker unavailable")

    view2 = SVResultView(
        db_path=db, entries=entries, gff_path=gff, picker=BrokenPicker(),
        notify=lambda *a, **k: None, download_dir=tmp_path)
    asyncio.run(view2.load())
    asyncio.run(view2.export_figure("dash_class", "svg"))
    target = tmp_path / "dash_class.svg"
    assert target.is_file() and target.stat().st_size > 0
    assert "Saved to project directory" in view2.status.value


def test_mcscanx_kaks_compute_and_export(tmp_path):
    from panvariome.gui import services_mcscanx
    view, controller = _view(tmp_path)
    table = pd.DataFrame([{
        "Block_ID": 0, "Genome_A": "G1", "Gene_A": "gene1", "Protein_A": "p1",
        "Genome_B": "G2", "Gene_B": "gene2", "Protein_B": "p2",
        "Ka": 0.01234, "Ks": 0.05678, "Ka_Ks": 0.2173,
        "Codon_Pairs": 100, "Method": "NG86", "Status": "ok",
        "E_value": 1e-50, "Source_File": "cross.collinearity",
    }])
    info = {
        "ok": True, "run_id": "MCScanX_new", "table": table,
        "n_pairs_total": 1, "n_pairs_with_cds": 1, "n_computed": 1,
        "n_skipped_missing_cds": 0, "n_skipped_missing_map": 0,
        "n_failed": 0, "cds_genomes": ["G1", "G2"],
        "missing_cds_genomes": [], "method": "NG86", "warnings": [],
    }
    controller.compute_mcscanx_kaks = lambda run_id, progress=None, force=False: info
    view.kaks_run.value = "MCScanX_new"

    asyncio.run(view._compute_kaks(None))

    assert len(view._kaks_frame) == 1
    assert len(view.kaks_table.rows) == 1
    assert "Computed and cached Ka/Ks" in view.kaks_hint.value
    assert "1 / 1 collinear pairs" in view.kaks_hint.value
    assert view.btn_kaks_export.disabled is False

    target = tmp_path / "kaks_out"
    target.mkdir()
    view._pickers.append(_FakePicker(str(target)))
    asyncio.run(view._export_kaks(None))
    out = target / "collinear_gene_kaks.tsv"
    assert out.is_file()
    exported = pd.read_csv(out, sep="\t")
    assert list(exported.columns) == list(services_mcscanx.KAKS_EXPORT_COLUMNS)
    assert exported.iloc[0]["Ka_Ks"] == pytest.approx(0.2173)
    assert (target / "collinear_gene_kaks_summary.tsv").is_file()


def test_mcscanx_family_kaks_compute_export_and_reset(tmp_path):
    from panvariome.gui import services_mcscanx
    view, controller = _view(tmp_path)
    assert view.btn_family_kaks.disabled is True

    # All families is rejected
    view.ident_family.value = ""
    asyncio.run(view._compute_family_kaks(None))
    assert "specific family" in view.family_kaks_hint.value

    view.ident_family.value = "4CL"
    view.ident_family.on_select(None)
    assert view.btn_family_kaks.disabled is False

    table = pd.DataFrame([{
        "Family": "4CL", "Block_ID": 0,
        "Genome_A": "G1", "Gene_A": "gene1", "Protein_A": "p1",
        "Class_A": "WGD/Segmental",
        "Genome_B": "G2", "Gene_B": "gene2", "Protein_B": "p2",
        "Class_B": "Tandem", "Ka": 0.0123, "Ks": 0.0567, "Ka_Ks": 0.2173,
        "Codon_Pairs": 100, "Method": "NG86", "Status": "ok",
        "E_value": 1e-50, "Source_File": "cross.collinearity",
    }])
    info = {
        "ok": True, "run_id": "MCScanX_new", "b1_run_id": B1_RUN,
        "family": "4CL", "table": table, "n_family_members": 2,
        "n_family_genomes": 2, "n_run_genomes_overlap": 2,
        "n_pairs_mcscanx": 4, "n_pairs_family_raw": 1,
        "n_pairs_family_unique": 1, "n_pairs_with_cds": 1,
        "n_computed": 1, "n_saturated": 0, "n_failed": 0,
        "n_skipped_missing_cds": 0, "n_skipped_missing_map": 0,
        "n_members_without_mcscanx": 0, "cds_genomes": ["G1", "G2"],
        "missing_cds_genomes": [], "method": "NG86", "warnings": [],
    }
    controller.query_family_collinear_kaks = (
        lambda mc_id, b1_id, family, progress=None, force=False: info)
    asyncio.run(view._compute_family_kaks(None))
    assert len(view._family_kaks_frame) == 1
    assert len(view.family_kaks_table.rows) == 1
    assert "Computed whole-run Ka/Ks" in view.family_kaks_hint.value
    assert "Family 4CL: 1 / 1" in view.family_kaks_hint.value
    assert view.btn_family_kaks_export.disabled is False

    target = tmp_path / "family_kaks_out"
    target.mkdir()
    view._pickers.append(_FakePicker(str(target)))
    asyncio.run(view._export_family_kaks(None))
    out = target / "family_collinear_kaks.tsv"
    assert out.is_file()
    exported = pd.read_csv(out, sep="\t")
    assert list(exported.columns) == list(services_mcscanx.FAMILY_KAKS_COLUMNS)
    assert exported.iloc[0]["Family"] == "4CL"
    assert (target / "family_collinear_kaks_summary.tsv").is_file()

    # Changing family clears stale results and disables export
    view.ident_family.value = "UGT"
    view.ident_family.on_select(None)
    assert view._family_kaks_frame.empty
    assert view.family_kaks_table.rows == []
    assert view.btn_family_kaks_export.disabled is True


def test_mcscanx_kaks_cache_force_and_family_hint(tmp_path):
    view, controller = _view(tmp_path)
    calls: list[tuple[str, bool]] = []
    full_table = pd.DataFrame([{
        "Block_ID": 0, "Genome_A": "G1", "Gene_A": "gene1", "Protein_A": "p1",
        "Genome_B": "G2", "Gene_B": "gene2", "Protein_B": "p2",
        "Ka": 0.0123, "Ks": 0.0567, "Ka_Ks": 0.2173,
        "Codon_Pairs": 100, "Method": "NG86", "Status": "ok",
        "E_value": 1e-50, "Source_File": "cross.collinearity",
    }])

    def fake_full(run_id, progress=None, force=False):
        calls.append(("full", bool(force)))
        return {
            "ok": True, "run_id": run_id, "table": full_table,
            "n_pairs_total": 1, "n_pairs_with_cds": 1, "n_computed": 1,
            "n_saturated": 0, "n_skipped_missing_cds": 0,
            "n_skipped_missing_map": 0, "n_failed": 0,
            "cds_genomes": ["G1", "G2"], "missing_cds_genomes": [],
            "method": "NG86", "warnings": [],
            "from_cache": not force, "cache_path": "x.sqlite",
            "cache_created_at": "2026-12-17 12:00:00",
        }

    controller.compute_mcscanx_kaks = fake_full
    view.kaks_run.value = "MCScanX_new"
    assert view.kaks_force.value is False
    asyncio.run(view._compute_kaks(None))
    assert calls[-1] == ("full", False)
    assert "Loaded cached Ka/Ks" in view.kaks_hint.value
    view.kaks_force.value = True
    asyncio.run(view._compute_kaks(None))
    assert calls[-1] == ("full", True)
    assert "Computed and cached Ka/Ks" in view.kaks_hint.value

    view.ident_family.value = "4CL"
    view.ident_family.on_select(None)
    fam_calls: list[bool] = []
    fam_table = full_table.copy()
    fam_table["Family"] = "4CL"
    fam_table["Class_A"] = "WGD/Segmental"
    fam_table["Class_B"] = "Tandem"

    def fake_family(mc_id, b1_id, family, progress=None, force=False):
        fam_calls.append(bool(force))
        return {
            "ok": True, "run_id": mc_id, "b1_run_id": b1_id, "family": family,
            "table": fam_table, "n_family_members": 2, "n_family_genomes": 2,
            "n_run_genomes_overlap": 2, "n_pairs_mcscanx": 1,
            "n_pairs_family_raw": 1, "n_pairs_family_unique": 1,
            "n_pairs_with_cds": 1, "n_computed": 1, "n_saturated": 0,
            "n_failed": 0, "n_skipped_missing_cds": 0,
            "n_skipped_missing_map": 0, "n_members_without_mcscanx": 0,
            "cds_genomes": ["G1", "G2"], "missing_cds_genomes": [],
            "method": "NG86", "warnings": [], "from_cache": not force,
            "from_full_cache": not force,
        }

    controller.query_family_collinear_kaks = fake_family
    assert view.family_kaks_force.value is False
    asyncio.run(view._compute_family_kaks(None))
    assert fam_calls == [False]
    assert "Loaded cached whole-run Ka/Ks" in view.family_kaks_hint.value
    view.family_kaks_force.value = True
    asyncio.run(view._compute_family_kaks(None))
    assert fam_calls == [False, True]
    assert "Computed whole-run Ka/Ks" in view.family_kaks_hint.value


def test_mcscanx_kaks_self_cache_hints(tmp_path):
    view, controller = _view(tmp_path)
    table = pd.DataFrame([{
        "Block_ID": 0, "Genome_A": "G1", "Gene_A": "gene1", "Protein_A": "p1",
        "Genome_B": "G2", "Gene_B": "gene2", "Protein_B": "p2",
        "Ka": 0.01, "Ks": 0.05, "Ka_Ks": 0.2, "Codon_Pairs": 100,
        "Method": "NG86", "Status": "ok", "E_value": 1e-10,
        "Source_File": "x.collinearity",
    }])
    states = [
        {"self_cache_genomes_hit": [], "self_cache_genomes_miss": ["G1", "G2"]},
        {"self_cache_genomes_hit": ["G1", "G2"], "self_cache_genomes_miss": []},
    ]

    def fake_full(run_id, progress=None, force=False):
        state = states.pop(0)
        return {
            "ok": True, "run_id": run_id, "table": table,
            "n_pairs_total": 1, "n_pairs_with_cds": 1, "n_computed": 1,
            "n_saturated": 0, "n_skipped_missing_cds": 0,
            "n_skipped_missing_map": 0, "n_failed": 0,
            "cds_genomes": ["G1", "G2"], "missing_cds_genomes": [],
            "method": "NG86", "warnings": [], "from_cache": False,
            "cache_path": "x.sqlite", "cache_created_at": "now", **state,
        }

    controller.compute_mcscanx_kaks = fake_full
    view.kaks_run.value = "MCScanX_new"
    asyncio.run(view._compute_kaks(None))
    assert "self cache computed: G1, G2" in view.kaks_hint.value
    asyncio.run(view._compute_kaks(None))
    assert "self cache hit: G1, G2" in view.kaks_hint.value

    view.ident_family.value = "4CL"
    view.ident_family.on_select(None)
    fam_table = table.copy()
    fam_table["Family"] = "4CL"
    fam_table["Class_A"] = "WGD/Segmental"
    fam_table["Class_B"] = "Tandem"

    def fake_family(mc_id, b1_id, family, progress=None, force=False):
        return {
            "ok": True, "run_id": mc_id, "b1_run_id": b1_id, "family": family,
            "table": fam_table, "n_family_members": 2, "n_family_genomes": 2,
            "n_run_genomes_overlap": 2, "n_pairs_mcscanx": 1,
            "n_pairs_family_raw": 1, "n_pairs_family_unique": 1,
            "n_pairs_with_cds": 1, "n_computed": 1, "n_saturated": 0,
            "n_failed": 0, "n_skipped_missing_cds": 0,
            "n_skipped_missing_map": 0, "n_members_without_mcscanx": 0,
            "cds_genomes": ["G1", "G2"], "missing_cds_genomes": [],
            "method": "NG86", "warnings": [], "from_cache": False,
            "from_full_cache": False,
            "self_cache_genomes_hit": ["G1", "G2"],
            "self_cache_genomes_miss": [],
        }

    controller.query_family_collinear_kaks = fake_family
    asyncio.run(view._compute_family_kaks(None))
    assert "self cache hit: G1, G2" in view.family_kaks_hint.value


def test_flet_family_qc_mixed_b1_b2_models_evidence_and_export():
    from panvariome.flet_app.app import ResultsView

    class QCController:
        def __init__(self):
            self.calls = []
            self.last_export = None

        def family_qc_runs(self, method="all"):
            assert method == "all"
            return [
                {"method": "b1", "run_id": B1_RUN, "families": ["4CL"],
                 "created_at": "2026-12-19 09:00:00"},
                {"method": "b2", "run_id": "RUN_B2_QC", "families": [],
                 "created_at": "2026-12-19 10:00:00"},
            ]

        def family_qc_families(self, method, run_id):
            self.calls.append(("families", method, run_id))
            if method == "b1":
                return [{"key": "4CL", "label": "4CL", "pfam_id": ""}]
            return [
                {"key": "Transferase", "label": "Transferase [PF02458.21]",
                 "pfam_id": "PF02458.21"},
                {"key": "OtherModel", "label": "OtherModel", "pfam_id": ""},
            ]

        def family_qc_lengths(self, method, run_id, family, evidence_levels=None):
            self.calls.append(("lengths", method, run_id, family, evidence_levels))
            if method == "b1":
                return {"G1": {"g1": 100, "g2": 200}}
            levels = list(evidence_levels or [])
            if levels == ["high_confidence", "partial_domain"]:
                return {"G1": {"p1": 120}, "G2": {"p1": 180}}
            if levels == ["high_confidence"]:
                return {"G1": {"p1": 120}, "G2": {"p1": 180}}
            return {"G1": {"p1": 120, "p2": 130}, "G2": {"p1": 180}}

        def family_qc_export_filtered(self, method, run_id, family,
                                      min_length, max_length, *,
                                      evidence_levels=None, out_dir=None):
            self.last_export = {
                "method": method, "run_id": run_id, "family": family,
                "min": min_length, "max": max_length,
                "evidence_levels": evidence_levels, "out_dir": out_dir,
            }
            return {"ok": True, "retained": 2, "removed": 1,
                    "out_dir": "C:/fake/family_qc_b2/Transferase"}

    controller = QCController()
    view = ResultsView(controller, lambda *a, **k: None)
    view._render_qc_chart = lambda: None
    view._refresh_qc_runs()
    keys = [str(opt.key) for opt in view.qc_run.options]
    labels = [str(opt.text) for opt in view.qc_run.options]
    assert keys == [f"b1::{B1_RUN}", "b2::RUN_B2_QC"]
    assert labels[0].startswith("B1 · ") and labels[1].startswith("B2 · ")

    view.qc_run.value = "b2::RUN_B2_QC"
    view._load_qc_families()
    assert view._qc_method == "b2"
    assert [str(opt.key) for opt in view.qc_family.options] == [
        "Transferase", "OtherModel"]
    assert str(view.qc_family.options[0].text) == "Transferase [PF02458.21]"
    assert view._qc_evidence_row.visible is True
    assert view.qc_ev_high.value and view.qc_ev_partial.value and view.qc_ev_low.value
    assert controller.calls[-1] == (
        "lengths", "b2", "RUN_B2_QC", "Transferase",
        ["high_confidence", "partial_domain", "low_confidence"])
    assert view.qc_lengths == {"G1": [120, 130], "G2": [180]}
    original, retained, rows = view._qc_rows()
    assert original == 3 and retained == 3

    # Optional evidence-level filter
    view.qc_ev_low.value = False
    view._on_qc_evidence_changed()
    assert controller.calls[-1] == (
        "lengths", "b2", "RUN_B2_QC", "Transferase",
        ["high_confidence", "partial_domain"])
    assert view.qc_lengths == {"G1": [120], "G2": [180]}

    # B2 export uses method/model/evidence/range
    view.qc_min.value = "100"
    view.qc_max.value = "500"
    asyncio.run(view._export_qc_filtered(None))
    assert controller.last_export == {
        "method": "b2", "run_id": "RUN_B2_QC", "family": "Transferase",
        "min": 100, "max": 500,
        "evidence_levels": ["high_confidence", "partial_domain"],
        "out_dir": None,
    }
    assert "Exported 2 rows" in view.qc_status.value

    # All evidence levels unchecked must block loading
    view.qc_ev_high.value = False
    view.qc_ev_partial.value = False
    view._load_qc_lengths()
    assert view.qc_status.value == "Select at least one evidence level"
    assert view.qc_lengths == {} and view.qc_table.rows == []

    # Switching back to B1 restores B1-only behavior and hides evidence controls
    view.qc_ev_high.value = True
    view.qc_ev_partial.value = True
    view.qc_ev_low.value = True
    view.qc_run.value = f"b1::{B1_RUN}"
    view._on_qc_run_changed()
    assert view._qc_method == "b1"
    assert view._qc_evidence_row.visible is False
    assert all(cb.disabled for cb in
               (view.qc_ev_high, view.qc_ev_partial, view.qc_ev_low))
    assert [str(opt.key) for opt in view.qc_family.options] == ["4CL"]
    assert controller.calls[-1] == ("lengths", "b1", B1_RUN, "4CL", None)


def test_flet_family_qc_multi_mode_heatmap_and_exports(tmp_path):
    from panvariome.flet_app.app import ResultsView

    class MultiQCController:
        def __init__(self):
            self.length_calls = []
            self.ref_calls = []

        def family_qc_runs(self, method="all"):
            return [
                {"method": "b1", "run_id": B1_RUN, "families": ["4CL", "UGT"],
                 "created_at": "2026-12-19 09:00:00"},
                {"method": "b2", "run_id": "RUN_B2_MULTI", "families": [],
                 "created_at": "2026-12-19 10:00:00"},
            ]

        def family_qc_families(self, method, run_id):
            if method == "b1":
                return [{"key": "4CL", "label": "4CL"},
                        {"key": "UGT", "label": "UGT"}]
            return [{"key": "Transferase", "label": "Transferase"}]

        def family_qc_lengths(self, method, run_id, family, evidence_levels=None):
            self.length_calls.append((method, run_id, family, evidence_levels))
            if method == "b1":
                if family == "4CL":
                    return {"G1": {"p1": 100, "p2": 200, "p3": 12000},
                            "G2": {"p1": 150}}
                return {"G1": {"q1": 300}, "G3": {"q1": 400}}
            return {"G1": {"h1": 120}}

        def family_qc_reference_counts(self, method, run_id):
            self.ref_calls.append((method, run_id))
            return {"4CL": 5, "UGT": 8} if method == "b1" else {}

    notes = []
    controller = MultiQCController()
    view = ResultsView(
        controller,
        lambda msg=None, error=False: notes.append((str(msg), bool(error))))
    assert view.qc_mode.value == "single"
    assert view._qc_single_section.visible is True
    assert view._qc_multi_section.visible is False

    view._refresh_qc_runs()
    assert view.qc_show_reference.visible is True
    assert set(view._qc_family_boxes) == {"4CL", "UGT"}
    assert all(cb.value for cb in view._qc_family_boxes.values())

    # 切换到多基因模式：仅显示热图 + 三个导出按钮
    view.qc_mode.value = "multi"
    view._on_qc_mode_changed()
    assert view._qc_single_section.visible is False
    assert view._qc_multi_section.visible is True
    assert view.qc_family.disabled is True
    assert view.btn_qc_export_filtered.disabled is True
    assert view.qc_heatmap.visible is True
    assert view.qc_heatmap.src.startswith("data:image/png;base64,")
    assert all(not btn.disabled for btn in (
        view.btn_qc_heatmap_svg, view.btn_qc_heatmap_pdf,
        view.btn_qc_heatmap_csv))
    assert all(btn.disabled for btn in (
        view.btn_qc_chart_svg, view.btn_qc_count_svg, view.btn_qc_table_csv))
    assert view._qc_multi_counts == {
        "4CL": {"G1": 2, "G2": 1}, "UGT": {"G1": 1, "G3": 1}}
    assert view._qc_multi_export["show_reference"] is True
    assert view._qc_multi_export["reference"] == {"4CL": 5, "UGT": 8}

    # Apply Filter 按当前长度范围本地重算
    view.qc_min.value = "100"
    view.qc_max.value = "220"
    asyncio.run(view._apply_qc_filter(None))
    assert view._qc_multi_counts == {
        "4CL": {"G1": 2, "G2": 1}, "UGT": {"G1": 0, "G3": 0}}
    view.qc_min.value = "abc"
    asyncio.run(view._apply_qc_filter(None))
    assert view.qc_status.value == "Min/Max Length must be integers"
    view.qc_min.value = "1"
    view.qc_max.value = "10000"
    asyncio.run(view._apply_qc_filter(None))

    # 复选框与参考列开关
    view._qc_family_boxes["UGT"].value = False
    view._on_qc_multi_family_toggled()
    assert list(view._qc_multi_counts) == ["4CL"]
    view.qc_show_reference.value = False
    view._on_qc_reference_toggled()
    assert view._qc_multi_export["show_reference"] is False

    view._pickers.append(_FakePicker(str(tmp_path)))
    asyncio.run(view._export_qc_heatmap_svg(None))
    asyncio.run(view._export_qc_heatmap_pdf(None))
    asyncio.run(view._export_qc_heatmap_csv(None))
    assert "<svg" in (tmp_path / "family_qc_multi_heatmap.svg").read_text(
        encoding="utf-8")
    assert (tmp_path / "family_qc_multi_heatmap.pdf").read_bytes()[:4] == b"%PDF"
    csv_text = (tmp_path / "family_qc_multi_counts.csv").read_text(
        encoding="utf-8-sig")
    assert csv_text.startswith("Family,G1,G2\n")
    assert "4CL,2,1" in csv_text

    view.qc_show_reference.value = True
    view._on_qc_reference_toggled()
    ref_dir = tmp_path / "ref"
    ref_dir.mkdir()
    view._pickers = [_FakePicker(str(ref_dir))]
    asyncio.run(view._export_qc_heatmap_csv(None))
    ref_csv = (ref_dir / "family_qc_multi_counts.csv").read_text(
        encoding="utf-8-sig")
    assert ref_csv.startswith("Family,G1,G2,Reference\n")
    assert "4CL,2,1,5" in ref_csv

    # 切换到 B2：无参考计数开关与参考列
    view.qc_run.value = "b2::RUN_B2_MULTI"
    view._on_qc_run_changed()
    assert view.qc_show_reference.visible is False
    assert view._qc_reference_counts == {}
    assert view.qc_heatmap.visible is True
    assert view._qc_multi_export["show_reference"] is False
    assert all(call[0] == "b1" for call in controller.ref_calls)

    # 全部取消勾选：隐藏热图并禁用导出
    view._qc_family_boxes["Transferase"].value = False
    view._on_qc_multi_family_toggled()
    assert view.qc_heatmap.visible is False
    assert view.btn_qc_heatmap_svg.disabled is True
    assert view.qc_summary.value == "Select at least one family"


def test_flet_integration_window_and_integrated_family_qc_flow():
    from panvariome.flet_app.app import ResultsView

    class IntegController:
        def __init__(self):
            self.integrated: list[dict] = []
            self.integ_calls = []
            self.export_calls = []
            self.length_calls = []

        def family_qc_runs(self, method="all"):
            rows = [
                {"method": "b1", "run_id": B1_RUN, "families": ["F3H"],
                 "created_at": "2026-12-20 09:00:00"},
                {"method": "b2", "run_id": "RUN_B2_QC", "families": [],
                 "created_at": "2026-12-20 09:01:00"},
                *self.integrated,
            ]
            if method == "all":
                return rows
            return [r for r in rows if r["method"] == method]

        def family_qc_families(self, method, run_id):
            if method == "b1":
                return [{"key": "F3H", "label": "F3H", "pfam_id": ""}]
            if method == "b2":
                return [{"key": "Transferase",
                         "label": "Transferase [PF02458.21]",
                         "pfam_id": "PF02458.21"}]
            return [{"key": "integrated",
                     "label": "B1: F3H × B2: Transferase (Intersection)",
                     "pfam_id": ""}]

        def check_integration_genomes(self, b1_run_id, b2_run_id):
            return {
                "ok": True, "genomes_b1": ["G1", "G2", "G3"],
                "genomes_b2": ["G1", "G2"], "common_genomes": ["G1", "G2"],
                "only_b1_genomes": ["G3"], "only_b2_genomes": [],
                "consistent": False,
                "warnings": ["Genomes only in B1 result (ignored): G3"],
            }

        def integrate_b1_b2_results(self, b1_run_id, b2_run_id, *,
                                    b1_family=None, b2_model=None,
                                    operation="intersection",
                                    evidence_levels=None):
            self.integ_calls.append({
                "b1": b1_run_id, "b2": b2_run_id,
                "b1_family": b1_family, "b2_model": b2_model,
                "operation": operation, "evidence_levels": list(evidence_levels or []),
            })
            rid = "IntegratedRun_fake"
            self.integrated.append({
                "method": "integrated", "run_id": rid,
                "families": ["B1: F3H × B2: Transferase (Union)"],
                "created_at": "2026-12-20 09:05:00"})
            return {
                "ok": True, "run_id": rid, "method": "integrated",
                "family_key": "integrated",
                "family_label": "B1: F3H × B2: Transferase (Union)",
                "operation": operation, "n_candidates": 4,
                "n_in_b1": 3, "n_in_b2": 3, "n_both": 2,
                "n_only_b1": 1, "n_only_b2": 1, "warnings": [],
            }

        def family_qc_lengths(self, method, run_id, family,
                              evidence_levels=None):
            self.length_calls.append((method, run_id, family, evidence_levels))
            if method == "integrated":
                return {"G1": {"p1": 50, "p3": 300}, "G2": {"p1": 50}}
            return {"G1": {"p1": 50}}

        def family_qc_export_filtered(self, method, run_id, family,
                                      min_length, max_length, *,
                                      evidence_levels=None, out_dir=None):
            self.export_calls.append({
                "method": method, "run_id": run_id, "family": family,
                "min": min_length, "max": max_length,
                "evidence_levels": evidence_levels, "out_dir": out_dir,
            })
            return {"ok": True, "retained": 2, "removed": 1,
                    "out_dir": "C:/fake/family_qc_integrated/integrated"}

    controller = IntegController()
    view = ResultsView(controller, lambda *a, **k: None)
    view._render_qc_chart = lambda: None
    controls = view.content.controls
    assert controls.index(view.table) < controls.index(view.integrate_expander)
    assert controls.index(view.integrate_expander) < controls.index(view.qc_expander)
    assert view.integrate_expander.title == "Integrate B1 + B2 Results"

    view._refresh_integration_sources()
    assert [str(o.key) for o in view.integ_b1_run.options] == [B1_RUN]
    assert [str(o.key) for o in view.integ_b2_run.options] == ["RUN_B2_QC"]
    assert str(view.integ_b1_run.options[0].text).startswith("B1 · ")
    assert str(view.integ_b2_run.options[0].text).startswith("B2 · ")
    assert [str(o.key) for o in view.integ_b1_family.options] == ["", "F3H"]
    assert [str(o.key) for o in view.integ_b2_model.options] == ["", "Transferase"]
    assert view.integ_b2_model.options[1].text == "Transferase [PF02458.21]"
    assert "only common genomes" in view.integ_genome_status.value
    assert "Only B1: G3" in view.integ_genome_status.value

    view.integ_b1_family.value = "F3H"
    view.integ_b2_model.value = "Transferase"
    view.integ_operation.value = "union"
    view.integ_ev_low.value = False
    asyncio.run(view._integrate_results(None))
    assert controller.integ_calls == [{
        "b1": B1_RUN, "b2": "RUN_B2_QC", "b1_family": "F3H",
        "b2_model": "Transferase", "operation": "union",
        "evidence_levels": ["high_confidence", "partial_domain"],
    }]
    assert "Integrated result created: IntegratedRun_fake" in view.integ_status.value
    assert "4 candidates" in view.integ_status.value
    # New result is automatically loaded in Family QC
    assert view.qc_run.value == "integrated::IntegratedRun_fake"
    assert view._qc_method == "integrated"
    assert [str(o.key) for o in view.qc_family.options] == ["integrated"]
    assert view._qc_evidence_row.visible is False
    assert view.qc_lengths == {"G1": [50, 300], "G2": [50]}
    assert controller.length_calls[-1] == (
        "integrated", "IntegratedRun_fake", "integrated", None)
    assert ("G1", [50, 300]) == (view.qc_table.rows[0].cells[0].content.value,
                                  view.qc_lengths["G1"])

    view.qc_min.value = "40"
    view.qc_max.value = "60"
    asyncio.run(view._export_qc_filtered(None))
    assert controller.export_calls[-1] == {
        "method": "integrated", "run_id": "IntegratedRun_fake",
        "family": "integrated", "min": 40, "max": 60,
        "evidence_levels": None, "out_dir": None,
    }
    assert "family_qc_integrated/integrated" in view.qc_status.value

    # All B2 evidence unchecked blocks integration before controller call
    view.qc_run.value = f"b2::RUN_B2_QC"
    view.integ_ev_high.value = False
    view.integ_ev_partial.value = False
    before = len(controller.integ_calls)
    asyncio.run(view._integrate_results(None))
    assert len(controller.integ_calls) == before
    assert view.integ_status.value == "Select at least one evidence level"


def test_flet_b2_history_controls_refresh_filter_and_detail(tmp_path):
    from panvariome.flet_app.app import B2View

    report = tmp_path / "project_pfam_report.html"
    report.write_text("<html></html>", encoding="utf-8")
    export_dir = tmp_path / "export"
    export_dir.mkdir()
    run_dir = tmp_path / "runs" / "RUN_B2_A"

    class B2Controller:
        def __init__(self):
            self.has = True
            self.rows = [
                {"method": "b2", "run_id": "RUN_B2_A", "status": "succeeded",
                 "display_status": "completed", "created_at": "2026-12-20 09:00",
                 "completed_at": "2026-12-20 09:05",
                 "genome_ids": ["G1", "G2"], "n_genomes": 2,
                 "n_completed": 2, "n_failed": 0, "n_hits": 4,
                 "n_hits_known": 2, "results_available_count": 2,
                 "has_results": True, "reports": {"project_pfam_report.html": str(report)},
                 "n_reports": 1, "has_html_report": True,
                 "run_dir": str(run_dir), "export_dir": str(export_dir),
                 "has_export": True, "warnings": [],
                 "genomes": [
                     {"genome_id": "G1", "status": "succeeded", "display_status": "completed",
                      "n_hits": 2, "results_available": True, "error": ""},
                     {"genome_id": "G2", "status": "succeeded", "display_status": "completed",
                      "n_hits": 2, "results_available": True, "error": ""},
                 ]},
                {"method": "b2", "run_id": "RUN_B2_B", "status": "failed",
                 "display_status": "failed", "created_at": "2026-12-19 09:00",
                 "completed_at": "", "genome_ids": ["G1"], "n_genomes": 1,
                 "n_completed": 0, "n_failed": 1, "n_hits": None,
                 "n_hits_known": 0, "results_available_count": 0,
                 "has_results": False, "reports": {}, "n_reports": 0,
                 "has_html_report": False, "run_dir": str(tmp_path / "runs" / "RUN_B2_B"),
                 "export_dir": str(tmp_path / "runs" / "RUN_B2_B" / "export"),
                 "has_export": False, "warnings": ["No project summary reports"],
                 "genomes": [{"genome_id": "G1", "status": "failed",
                              "display_status": "failed", "n_hits": None,
                              "results_available": False, "error": "boom"}]},
            ]
            self.export_calls = []
            self.delete_calls = []

        def has_project(self):
            return self.has

        def b2_prepared_genomes(self):
            return []

        def b2_config(self):
            return {}

        def b2_history_overview(self):
            return list(self.rows)

        def b2_run_output_dir(self, run_id):
            return run_dir

        def export_b2_results(self, run_id, export_dir=None):
            self.export_calls.append(run_id)
            self.rows[0]["has_export"] = True
            return {"ok": True, "export_dir": str(export_dir or (tmp_path / "runs" / run_id / "export"))}

        def delete_b2_run(self, run_id, *, force=False):
            self.delete_calls.append((run_id, force))
            self.rows = [r for r in self.rows if r["run_id"] != run_id]
            return {"ok": True, "deleted_record": True, "deleted_dir": True,
                    "warnings": []}

    controller = B2Controller()
    view = B2View(controller, lambda *a, **k: None)
    for name in ("history_status", "history_table", "history_detail",
                 "btn_refresh_history", "btn_open_report", "btn_open_run_dir",
                 "btn_export_results", "btn_open_exports"):
        assert hasattr(view, name), name
    assert len(view.history_table.columns) == 10
    assert len(view._history_row(controller.rows[0]).cells) == 10

    view._refresh_history()
    assert len(view.history_table.rows) == 2
    assert view._selected_run_id == "RUN_B2_A"
    assert "Run: RUN_B2_A" in view.history_detail.value
    assert "project_pfam_report.html" in view.history_detail.value
    assert str(run_dir) in view.history_detail.value
    assert "G1" in view.history_detail.value and "hits=2" in view.history_detail.value

    view.history_status.value = "failed"
    view._on_history_status_changed()
    assert len(view.history_table.rows) == 1
    assert view._selected_run_id == "RUN_B2_B"
    assert "Run: RUN_B2_B" in view.history_detail.value
    assert "No project summary reports" in view.history_detail.value

    view.history_status.value = "all"
    view._refresh_history()
    controller.has = False
    view._refresh_history()
    assert view.history_table.rows == []
    assert view.history_detail.value == "Open a project first"


def test_flet_b2_history_open_export_delete_and_run_refresh(tmp_path, monkeypatch):
    from panvariome.flet_app.app import B2View
    from panvariome.gui import services_project_b2

    report = tmp_path / "project_pfam_report.html"
    report.write_text("<html></html>", encoding="utf-8")
    export_dir = tmp_path / "export"
    export_dir.mkdir()
    run_dir = tmp_path / "runs" / "RUN_B2_A"

    class B2Controller:
        def __init__(self):
            self.root = str(tmp_path)
            self.rows = [{
                "method": "b2", "run_id": "RUN_B2_A", "status": "succeeded",
                "display_status": "completed", "created_at": "2026-12-20 09:00",
                "completed_at": "2026-12-20 09:05",
                "genome_ids": ["G1"], "n_genomes": 1, "n_completed": 1,
                "n_failed": 0, "n_hits": 2, "n_hits_known": 1,
                "results_available_count": 1, "has_results": True,
                "reports": {"project_pfam_report.html": str(report)},
                "n_reports": 1, "has_html_report": True,
                "run_dir": str(run_dir), "export_dir": str(export_dir),
                "has_export": True, "warnings": [], "genomes": [],
            }]
            self.export_calls = []
            self.delete_calls = []
            self.fail_delete = False
            self.save_calls = []

        def has_project(self):
            return True

        def b2_prepared_genomes(self):
            return [{"genome_id": "G1"}]

        def b2_config(self):
            return {"hmm_files": [], "validation": {"files": []}, "params": {}}

        def b2_history_overview(self):
            return list(self.rows)

        def b2_run_output_dir(self, run_id):
            return run_dir

        def export_b2_results(self, run_id, export_dir=None):
            self.export_calls.append(run_id)
            self.rows[0]["has_export"] = True
            return {"ok": True, "export_dir": str(export_dir or export_dir_path)}

        def delete_b2_run(self, run_id, *, force=False):
            self.delete_calls.append((run_id, force))
            if self.fail_delete:
                raise RuntimeError("locked")
            self.rows = [r for r in self.rows if r["run_id"] != run_id]
            return {"ok": True, "deleted_record": True, "deleted_dir": True,
                    "warnings": []}

        def save_b2_config(self, paths, params=None):
            self.save_calls.append((list(paths), dict(params or {})))

    export_dir_path = export_dir
    controller = B2Controller()
    messages = []
    view = B2View(controller, lambda text, error=False: messages.append((text, error)))
    opened: list[str] = []

    async def fake_open(path):
        opened.append(str(path))

    view._open_local = fake_open
    view._refresh_history()
    asyncio.run(view._open_report(None))
    asyncio.run(view._open_run_dir(None))
    asyncio.run(view._open_exports(None))
    assert opened == [str(report), str(run_dir), str(export_dir)]

    # Missing export dir gives a clear error
    controller.rows[0]["has_export"] = False
    controller.rows[0]["export_dir"] = str(tmp_path / "no_export")
    asyncio.run(view._open_exports(None))
    assert messages[-1][1] is True and "Export Results" in messages[-1][0]

    # Export Results calls controller and refreshes history
    asyncio.run(view._export_results(None))
    assert controller.export_calls == ["RUN_B2_A"]
    assert "Exported B2 results" in view.status.value

    # Run B2 refreshes history and selects the new run
    monkeypatch.setattr(view, "_save_config", _async_true)
    view.hmm_entries = [{"path": "x.hmm", "enabled": True, "status": "valid",
                         "enabled_box": ft.Checkbox(value=True)}]
    view.genome_checks = [("G1", ft.Checkbox(value=True))]
    def fake_run(ctx, root, *, genome_ids=None, **kwargs):
        controller.rows.insert(0, {
            "method": "b2", "run_id": "RUN_B2_NEW", "status": "succeeded",
            "display_status": "completed", "created_at": "2026-12-21 09:00",
            "completed_at": "2026-12-21 09:05", "genome_ids": ["G1"],
            "n_genomes": 1, "n_completed": 1, "n_failed": 0, "n_hits": 1,
            "n_hits_known": 1, "results_available_count": 1,
            "has_results": True, "reports": {}, "n_reports": 0,
            "has_html_report": False, "run_dir": str(tmp_path / "runs" / "RUN_B2_NEW"),
            "export_dir": str(tmp_path / "runs" / "RUN_B2_NEW" / "export"),
            "has_export": False, "warnings": [], "genomes": [],
        })
        return {"ok": True, "run_id": "RUN_B2_NEW"}
    monkeypatch.setattr(services_project_b2, "run_b2_task", fake_run)
    asyncio.run(view._run(None))
    assert view._busy is False
    assert view.status.value == "B2 complete: RUN_B2_NEW"
    assert view._selected_run_id == "RUN_B2_NEW"
    assert len(view.history_table.rows) == 2

    # Delete success removes row and refreshes
    asyncio.run(view._delete_run("RUN_B2_A", force=True))
    assert controller.delete_calls[-1] == ("RUN_B2_A", True)
    assert all(r["run_id"] != "RUN_B2_A" for r in controller.rows)
    assert "Deleted RUN_B2_A" in view.status.value

    # Delete failure keeps history and reports error
    controller.fail_delete = True
    before_rows = len(controller.rows)
    asyncio.run(view._delete_run("RUN_B2_NEW"))
    assert len(controller.rows) == before_rows
    assert messages[-1][1] is True and "Delete failed" in messages[-1][0]


async def _async_true(*args, **kwargs):
    return True


def test_flet_integrated_results_list_filter_open_load_qc_and_delete(tmp_path):
    from panvariome.flet_app.app import ResultsView

    run_i = tmp_path / "runs" / "IntegratedRun_I"
    run_u = tmp_path / "runs" / "IntegratedRun_U"
    for d in (run_i, run_u):
        d.mkdir(parents=True)
    (run_i / "candidates.tsv").write_text("x\n", encoding="utf-8")
    (run_i / "summary.json").write_text("{}\n", encoding="utf-8")
    (run_u / "candidates.tsv").write_text("x\n", encoding="utf-8")
    (run_u / "summary.json").write_text("{}\n", encoding="utf-8")
    export_i = run_i / "family_qc_integrated" / "integrated"
    export_i.mkdir(parents=True)

    class Controller:
        def __init__(self):
            self.rows = [
                {"method": "integrated", "run_id": "IntegratedRun_I",
                 "status": "succeeded", "display_status": "completed",
                 "created_at": "2026-12-20 10:00", "completed_at": "2026-12-20 10:00",
                 "operation": "intersection", "family_label": "B1: F3H × B2: M (Intersection)",
                 "families": ["B1: F3H × B2: M (Intersection)"],
                 "b1_run_id": "B1_RUN", "b2_run_id": "B2_RUN",
                 "b1_family": "F3H", "b2_model": "M", "evidence_levels": ["high_confidence"],
                 "genomes": ["G1"], "n_genomes": 1,
                 "only_b1_genomes": ["G3"], "only_b2_genomes": ["G4"],
                 "n_candidates": 2, "n_usable_candidates": 2, "n_in_b1": 2,
                 "n_in_b2": 1, "n_in_both": 1, "n_only_b1": 1, "n_only_b2": 0,
                 "run_dir": str(run_i), "candidates_path": str(run_i / "candidates.tsv"),
                 "summary_path": str(run_i / "summary.json"), "has_summary": True,
                 "export_dir": str(export_i), "has_export": True, "warnings": []},
                {"method": "integrated", "run_id": "IntegratedRun_U",
                 "status": "succeeded", "display_status": "completed",
                 "created_at": "2026-12-20 11:00", "completed_at": "2026-12-20 11:00",
                 "operation": "union", "family_label": "B1: F3H × B2: M (Union)",
                 "families": ["B1: F3H × B2: M (Union)"],
                 "b1_run_id": "B1_RUN", "b2_run_id": "B2_RUN",
                 "b1_family": "F3H", "b2_model": "M", "evidence_levels": ["high_confidence"],
                 "genomes": ["G1"], "n_genomes": 1,
                 "only_b1_genomes": [], "only_b2_genomes": [],
                 "n_candidates": 3, "n_usable_candidates": 3, "n_in_b1": 2,
                 "n_in_b2": 2, "n_in_both": 1, "n_only_b1": 1, "n_only_b2": 1,
                 "run_dir": str(run_u), "candidates_path": str(run_u / "candidates.tsv"),
                 "summary_path": str(run_u / "summary.json"), "has_summary": True,
                 "export_dir": str(run_u / "family_qc_integrated" / "integrated"),
                 "has_export": False, "warnings": ["Genome mismatch"]},
            ]
            self.deleted = []
            self.fail_delete = False

        def has_project(self):
            return True

        def family_qc_runs(self, method="all"):
            rows = [
                {"method": "b1", "run_id": "B1_RUN", "families": ["F3H"],
                 "created_at": "2026-12-19 09:00"},
                {"method": "b2", "run_id": "B2_RUN", "families": [],
                 "created_at": "2026-12-19 09:01"},
                *self.rows,
            ]
            if method == "all":
                return rows
            return [r for r in rows if r["method"] == method]

        def family_qc_families(self, method, run_id):
            if method == "b1":
                return [{"key": "F3H", "label": "F3H", "pfam_id": ""}]
            if method == "b2":
                return [{"key": "M", "label": "M [PF00001]", "pfam_id": "PF00001"}]
            row = next(r for r in self.rows if r["run_id"] == run_id)
            return [{"key": "integrated", "label": row["family_label"], "pfam_id": ""}]

        def family_qc_lengths(self, method, run_id, family, evidence_levels=None):
            if method == "integrated":
                return {"G1": {"p1": 50}}
            return {"G1": {"p1": 100}}

        def integrated_run_output_dir(self, run_id):
            return tmp_path / "runs" / run_id

        def delete_integrated_run(self, run_id, *, force=False):
            self.deleted.append(run_id)
            if self.fail_delete:
                raise RuntimeError("locked")
            self.rows = [r for r in self.rows if r["run_id"] != run_id]
            return {"ok": True, "deleted_record": True, "deleted_dir": True,
                    "warnings": []}

    controller = Controller()
    messages = []
    view = ResultsView(controller, lambda text, error=False: messages.append((text, error)))
    view._render_qc_chart = lambda: None
    controls = view.content.controls
    assert controls.index(view.table) < controls.index(view.integrate_expander)
    assert controls.index(view.integrate_expander) < controls.index(view.integrated_history_expander)
    assert controls.index(view.integrated_history_expander) < controls.index(view.qc_expander)
    for name in ("integ_hist_operation", "integrated_history_table",
                 "integrated_history_detail", "btn_integ_hist_refresh",
                 "btn_integ_hist_open_dir", "btn_integ_hist_open_candidates",
                 "btn_integ_hist_open_summary", "btn_integ_hist_open_export",
                 "btn_integ_hist_load_qc"):
        assert hasattr(view, name), name
    assert len(view.integrated_history_table.columns) == 11
    assert len(view._integrated_row(controller.rows[0]).cells) == 11

    view._refresh_qc_runs()
    view._refresh_integrated_results()
    assert len(view.integrated_history_table.rows) == 2
    assert view._integrated_selected_run_id == "IntegratedRun_I"
    detail = view.integrated_history_detail.value
    assert "Operation: Intersection" in detail and "Candidates: total 2" in detail
    assert str(run_i) in detail and "Genome mismatch" not in detail

    view.integ_hist_operation.value = "union"
    view._on_integrated_history_changed()
    assert len(view.integrated_history_table.rows) == 1
    assert view._integrated_selected_run_id == "IntegratedRun_U"
    assert "Operation: Union" in view.integrated_history_detail.value
    assert "Genome mismatch" in view.integrated_history_detail.value

    view.integ_hist_operation.value = "all"
    view._refresh_integrated_results()
    view._select_integrated_run("IntegratedRun_I")
    opened: list[str] = []

    async def fake_open(path):
        opened.append(str(path))

    view._open_local = fake_open
    asyncio.run(view._open_integrated_run_dir(None))
    asyncio.run(view._open_integrated_candidates(None))
    asyncio.run(view._open_integrated_summary(None))
    asyncio.run(view._open_integrated_export(None))
    assert opened == [str(run_i), str(run_i / "candidates.tsv"),
                      str(run_i / "summary.json"), str(export_i)]

    view._select_integrated_run("IntegratedRun_U")
    asyncio.run(view._open_integrated_export(None))
    assert messages[-1][1] is True and "Export Filtered" in messages[-1][0]

    # Load selected integrated run in Family QC
    view._load_integrated_in_family_qc(None)
    assert view.qc_run.value == "integrated::IntegratedRun_U"
    assert view._qc_method == "integrated"
    assert [str(o.key) for o in view.qc_family.options] == ["integrated"]
    assert view.qc_lengths == {"G1": [50]}
    assert view._qc_evidence_row.visible is False

    # Delete success removes row and refreshes Family QC options
    asyncio.run(view._delete_integrated_run("IntegratedRun_U"))
    assert controller.deleted == ["IntegratedRun_U"]
    assert "Deleted IntegratedRun_U" in view.status.value
    assert len(view.integrated_history_table.rows) == 1
    qc_keys = [str(o.key) for o in view.qc_run.options]
    assert "integrated::IntegratedRun_U" not in qc_keys
    assert "integrated::IntegratedRun_I" in qc_keys

    # Delete failure keeps history and reports error
    controller.fail_delete = True
    asyncio.run(view._delete_integrated_run("IntegratedRun_I"))
    assert "Delete failed" in view.status.value
    assert len(view.integrated_history_table.rows) == 1
    assert messages[-1][1] is True and "Delete failed" in messages[-1][0]

    # No project refresh clears integrated list/detail
    controller.has_project = lambda: False
    view.refresh()
    assert view.integrated_history_table.rows == []
    assert view.integrated_history_detail.value == "Open a project first"


def test_b2_view_update_calls_page_update(monkeypatch):
    from panvariome.flet_app.app import B2View

    class FakePage:
        def __init__(self):
            self.updates = 0

        def update(self):
            self.updates += 1

    page = FakePage()
    view = B2View(ProjectController(), lambda *a, **k: None)
    monkeypatch.setattr(B2View, "page", property(lambda self: page))
    view._update()
    assert page.updates == 1
