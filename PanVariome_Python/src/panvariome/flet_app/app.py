"""PanVariome Flet front-end: Genome Collection / Minimap2+SyRI / MCScanX.

This is the desktop GUI (PanVariomeFlet), reusing the shared services/runtime.
"""
from __future__ import annotations

import asyncio
import base64
import io
import os
import shutil
import threading
import time
from pathlib import Path
from typing import Any

import flet as ft
import pandas as pd

from panvariome.core import apppaths
from panvariome.core.exceptions import PanVariomeError
from panvariome.gui import services_mcscanx, services_syri
from panvariome.gui.controllers import ProjectController
from panvariome.integrations import syri as syri_backend
from panvariome.sv import index as sv_index
from panvariome.flet_app.og_page import OGView
from panvariome.flet_app.refresh_runner import safe_update, schedule_refresh
from panvariome.flet_app.sv_page import (
    SVResultView,
    build_batch_index,
    collect_batch_entries,
    discover_batch_entries,
    discover_sv_index,
    entry_out_path,
    sv_index_location_label,
)

__all__ = ["main"]

SV_RESULTS_DIRNAME = "sv_results"

FASTA_FILTER = ["fa", "fasta", "fna", "fa.gz", "fasta.gz",
                "FA", "FASTA", "FNA", "FA.GZ", "FASTA.GZ"]
SYRI_OUT_FILTER = ["out", "OUT"]
PROTEIN_FILTER = ["fa", "fasta", "faa", "pep",
                  "FA", "FASTA", "FAA", "PEP"]
CDS_FILTER = ["fa", "fasta", "fna", "cds",
              "FA", "FASTA", "FNA", "CDS"]
GFF_FILTER = ["gff", "gff3", "GFF", "GFF3"]
EMPTY_IMAGE_SRC = "data:image/gif;base64,R0lGODlhAQABAIAAAAAAAP///yH5BAEAAAAALAAAAAABAAEAAAIBRAA7"
#: 旧版 MCScanX「Identified Genes」页签展示的五列 (不含内部 Code)
IDENT_COLUMNS = ("Family", "Genome", "Gene_ID", "Protein_ID", "Class")
IDENT_CLASSES = ("Singleton", "Dispersed", "Proximal", "Tandem", "WGD/Segmental")
IDENT_TABLE_LIMIT = 1000
CLASS_COLUMNS = ("Genome", "Gene_ID", "Protein_ID", "Code", "Class")
CLASS_TABLE_LIMIT = 500
KAKS_TABLE_COLUMNS = (
    "Block_ID", "Genome_A", "Gene_A", "Genome_B", "Gene_B",
    "Ka", "Ks", "Ka/Ks", "Status",
)
KAKS_TABLE_LIMIT = 500
FAMILY_KAKS_TABLE_COLUMNS = (
    "Family", "Block_ID", "Genome_A", "Gene_A", "Genome_B", "Gene_B",
    "Ka", "Ks", "Ka/Ks", "Status",
)
IDENT_NO_FAMILIES_HINT = (
    "This B1 run has no filtered_candidates family directory; "
    "run Export Filtered in Family QC first")
B1_PARAM_DEFAULTS = {
    "evalue": "1e-10",
    "max_target_seqs": "10",
    "min_identity": "50",
    "min_qcov": "50",
    "min_scov": "50",
}
B1_PARAM_LABELS = {
    "evalue": "E-value",
    "max_target_seqs": "Retained Entries (Top N)",
    "min_identity": "Identity (%)",
    "min_qcov": "Query Coverage (%)",
    "min_scov": "Subject Coverage (%)",
}
# 隐藏的内部技术参数：不在表单展示，保存时保留当前配置值或默认值
B1_HIDDEN_FORWARD_PARAMS = ("max_hsps", "threads", "seg", "timeout", "min_ref_seqs")
B1_REVERSE_DEFAULTS = {
    "reverse_evalue": "1e-10", "reverse_max_target_seqs": "1",
}
B1_CANDIDATE_STRATEGY_DEFAULT = "family_candidate"
B1_CANDIDATE_STRATEGY_OPTIONS = (
    ("family_candidate", "Family Candidate (Strict RBH + Non-RBH Family)"),
    ("one_to_one_rbh_only", "Strict RBH only"),
)
B1_CANDIDATE_STRATEGY_ALIASES = {"strict_rbh_only": "one_to_one_rbh_only"}
B1_INT_PARAMS = {"max_target_seqs", "reverse_max_target_seqs"}
B2_PARAM_DEFAULTS = {
    "full_evalue": "1e-5", "dom_evalue": "1e-5", "partial_dom_evalue": "",
    "min_bit_score": "", "min_dom_bit_score": "", "min_hmm_coverage": "0.70",
    "min_protein_coverage": "0", "report_evalue": "10",
    "report_dom_evalue": "10", "threads": "2", "timeout": "",
    "ga_policy": "auto",
}
B1_FLOAT_PARAMS = {
    "evalue", "min_identity", "min_qcov", "min_scov", "reverse_evalue",
}


def _file_paths(files: list[Any] | None) -> list[str]:
    return [str(f.path) for f in (files or []) if getattr(f, "path", None)]


_CHART_LOCK = threading.Lock()


def _figure_png_data_uri(fig: Any, *, dpi: int = 100) -> str:
    """把 Figure 渲染为界面用 PNG data URI 并释放 Figure（需在 _CHART_LOCK 内）。"""
    import matplotlib.pyplot as plt

    try:
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=dpi, bbox_inches="tight")
    finally:
        plt.close(fig)
    return ("data:image/png;base64,"
            + base64.b64encode(buf.getvalue()).decode("ascii"))


def _render_length_box_chart_src(lengths: dict[str, list[int]], *,
                                 title: str) -> str:
    """在后台线程构建候选长度箱线图 PNG（data URI）。"""
    with _CHART_LOCK:
        import matplotlib
        matplotlib.use("Agg")
        from panvariome.gui import charts
        fig = charts.b1_protein_length_box_figure(lengths, title=title)
        return _figure_png_data_uri(fig)


def _render_count_bar_chart_src(counts: dict[str, int], *,
                                title: str) -> str:
    """在后台线程构建各 Genome 鉴定基因数柱状图 PNG（data URI）。"""
    with _CHART_LOCK:
        import matplotlib
        matplotlib.use("Agg")
        from panvariome.gui import charts
        fig = charts.family_qc_count_figure(counts, title=title)
        return _figure_png_data_uri(fig)


def _render_qc_heatmap_src(counts: dict[str, dict[str, int]], *,
                           reference: dict[str, int] | None = None,
                           show_reference: bool = False,
                           title: str) -> str:
    """在后台线程构建 Family × Genome 计数热图 PNG（data URI）。"""
    with _CHART_LOCK:
        import matplotlib
        matplotlib.use("Agg")
        from panvariome.gui import charts
        fig = charts.family_qc_heatmap_figure(
            counts, reference=reference, show_reference=show_reference,
            title=title)
        return _figure_png_data_uri(fig)


def _qc_figure_export_bytes(kind: str, payload: dict[str, Any], *,
                            title: str, fmt: str) -> bytes:
    """按当前数据重建 Family QC 图并导出矢量字节（svg/pdf）。"""
    with _CHART_LOCK:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from panvariome.gui import charts
        if kind == "count_bar":
            fig = charts.family_qc_count_figure(payload, title=title)
        elif kind == "family_heatmap":
            fig = charts.family_qc_heatmap_figure(
                payload.get("counts"),
                reference=payload.get("reference"),
                show_reference=bool(payload.get("show_reference")),
                title=title)
        else:
            fig = charts.b1_protein_length_box_figure(payload, title=title)
        try:
            return charts.figure_bytes(fig, fmt, dpi=150)
        finally:
            plt.close(fig)


_WINDOWS_BAD_CHARS = set('<>:"/\\|?*')
_WINDOWS_RESERVED = {
    "CON", "PRN", "AUX", "NUL",
    *(f"COM{i}" for i in range(1, 10)), *(f"LPT{i}" for i in range(1, 10)),
}


def _safe_dir_label(label: str) -> str:
    """把 genome_id / 文件名转成安全的 Windows 子目录名。"""
    text = "".join(
        "_" if (ch in _WINDOWS_BAD_CHARS or ord(ch) < 32) else ch
        for ch in str(label or ""))
    text = text.strip().rstrip(".").strip()[:120]
    if not text:
        return "query"
    if text.upper() in _WINDOWS_RESERVED:
        text += "_"
    return text


def _unique_query_dirs(out_root: str | Path, labels: list[str]) -> list[Path]:
    """为每个 Query 分配互不冲突的 <out_root>/<label>/ 目录 (大小写不敏感)。"""
    used: set[str] = set()
    paths: list[Path] = []
    for label in labels:
        base = _safe_dir_label(label)
        candidate = base
        index = 2
        while candidate.casefold() in used:
            candidate = f"{base}_{index}"
            index += 1
        used.add(candidate.casefold())
        paths.append(Path(out_root) / candidate)
    return paths


class GenomeView(ft.Container):
    def __init__(self, controller: ProjectController, notify) -> None:
        super().__init__(expand=True, padding=12)
        self.controller = controller
        self.notify = notify
        self.rows: list[dict[str, Any]] = []
        self.table = ft.DataTable(columns=[
            ft.DataColumn(ft.Text(c)) for c in
            ("Genome_ID", "DNA", "Protein", "CDS", "GFF3", "Preparation")
        ], rows=[])
        self.batch_status = ft.Text("")
        self.batch_preview: list[dict[str, Any]] = []
        self.preview_table = ft.DataTable(columns=[
            ft.DataColumn(ft.Text(c)) for c in
            ("Genome_ID", "DNA", "Protein", "GFF3", "CDS", "Status")
        ], rows=[])
        self.update_id = ft.Dropdown(label="Existing Genome_ID", options=[])
        self.update_dna = ft.TextField(label="Add missing DNA FASTA", read_only=True)
        self.update_protein = ft.TextField(label="Add missing Protein FASTA", read_only=True)
        self.update_gff = ft.TextField(label="Add missing GFF3", read_only=True)
        self.update_cds = ft.TextField(label="Add missing CDS FASTA", read_only=True)
        self.update_status = ft.Text("")
        self.genome_file_info = ft.Text("", selectable=True, size=11)
        self.history_text = ft.TextField(multiline=True, min_lines=3, max_lines=10,
                                         read_only=True, visible=False)
        self._remove_armed_gid = ""
        self._pickers: list[ft.FilePicker] = []
        self.preview_expander = ft.ExpansionTile(
            title="Import preview (0)",
            controls=[ft.Container(
                height=220,
                content=ft.Column(
                    [ft.Row([self.preview_table], scroll=ft.ScrollMode.ALWAYS)],
                    scroll=ft.ScrollMode.ALWAYS, spacing=0))],
            expanded=False,
            maintain_state=True,
        )

        self.content = ft.Column([
            ft.Text("Genome Collection", size=24, weight=ft.FontWeight.BOLD),
            ft.Text("Add new genomes or fill in missing files for existing genomes."),
            ft.Divider(),
            ft.Text("Batch import (pair files by name)", size=16, weight=ft.FontWeight.BOLD),
            ft.Row([
                ft.OutlinedButton("Select DNA FASTA", on_click=self._pick_dna),
                ft.OutlinedButton("Select Protein FASTA", on_click=self._pick_protein),
                ft.OutlinedButton("Select GFF3", on_click=self._pick_gff),
                ft.OutlinedButton("Select CDS FASTA", on_click=self._pick_cds),
            ], wrap=True),
            ft.Row([
                ft.FilledButton("Scan Pairs", on_click=self._scan),
                ft.FilledButton("Import Previewed Genomes", on_click=self._import),
            ], wrap=True),
            self.batch_status,
            self.preview_expander,
            ft.Divider(),
            ft.Text("Add files to existing genomes", size=16, weight=ft.FontWeight.BOLD),
            ft.Text("Only writes currently empty file slots; existing files are never silently overwritten."),
            self.update_id,
            ft.Row([
                ft.OutlinedButton("DNA", on_click=self._pick_update_dna),
                ft.OutlinedButton("Protein", on_click=self._pick_update_protein),
                ft.OutlinedButton("GFF3", on_click=self._pick_update_gff),
                ft.OutlinedButton("CDS", on_click=self._pick_update_cds),
                ft.FilledButton("Add / Update Files", on_click=self._update_existing),
            ], wrap=True),
            self.update_status,
            ft.Divider(),
            ft.Text("Edit Genome / Replace source files", size=16, weight=ft.FontWeight.BOLD),
            ft.Text("Replace existing files while keeping Genome_ID and unreplaced files. Old prepared status is marked STALE; rerun Preparation."),
            self.genome_file_info,
            ft.Row([
                ft.OutlinedButton("Replace DNA FASTA", on_click=self._replace_dna),
                ft.OutlinedButton("Replace Protein FASTA", on_click=self._replace_protein),
                ft.OutlinedButton("Replace CDS FASTA", on_click=self._replace_cds),
                ft.OutlinedButton("Replace GFF3", on_click=self._replace_gff),
                ft.OutlinedButton("Replace Multiple Files", on_click=self._replace_multiple),
                ft.OutlinedButton("Re-run Genome Preparation", on_click=self._rerun_preparation),
                ft.OutlinedButton("View Replacement History", on_click=self._view_history),
                ft.OutlinedButton("Remove Genome", on_click=self._remove_genome),
            ], wrap=True),
            self.history_text,
            ft.Divider(),
            ft.Text("Genomes in project", size=16, weight=ft.FontWeight.BOLD),
            ft.Container(
                height=240,
                content=ft.Column(
                    [ft.Row([self.table], scroll=ft.ScrollMode.ALWAYS)],
                    scroll=ft.ScrollMode.ALWAYS, spacing=0)),
        ], scroll=ft.ScrollMode.AUTO, spacing=10)
        self._batch = {"dna": [], "protein": [], "gff": [], "cds": []}
        self.update_id.on_select = self._on_update_id_changed

    def _attached_page(self):
        try:
            return self.page
        except RuntimeError:
            return None

    def _update(self) -> None:
        page = self._attached_page()
        if page is not None:
            page.update(self)

    def _selected_gid(self) -> str:
        row = self._current_row()
        return str(row.get("genome_id") or "") if row else ""

    def _on_update_id_changed(self, _e=None) -> None:
        self._remove_armed_gid = ""
        self.update_status.value = ""
        self.history_text.visible = False
        self.history_text.value = ""
        for field in (self.update_dna, self.update_protein, self.update_gff, self.update_cds):
            field.value = ""
        self._render_file_info()
        self._update()

    def _picker(self, *, multiple: bool = True, extensions: list[str] | None = None) -> ft.FilePicker:
        fp = ft.FilePicker()
        self._pickers.append(fp)
        self.page.services.append(fp)
        return fp

    async def _pick_multi(self, key: str, extensions: list[str]) -> None:
        fp = self._picker(multiple=True)
        files = await fp.pick_files(allow_multiple=True, allowed_extensions=extensions)
        self._batch[key] = _file_paths(files)
        self.batch_status.value = f"{key}: {len(self._batch[key])} files"
        self._update()

    async def _pick_dna(self, _e): await self._pick_multi("dna", FASTA_FILTER)
    async def _pick_protein(self, _e): await self._pick_multi("protein", PROTEIN_FILTER)
    async def _pick_gff(self, _e): await self._pick_multi("gff", GFF_FILTER)
    async def _pick_cds(self, _e): await self._pick_multi("cds", CDS_FILTER)

    async def _pick_single(self, field: ft.TextField, extensions: list[str]) -> None:
        fp = self._picker(multiple=False, extensions=extensions)
        files = await fp.pick_files(allow_multiple=False, allowed_extensions=extensions)
        paths = _file_paths(files)
        field.value = paths[0] if paths else ""
        self._update()

    async def _pick_update_dna(self, _e): await self._pick_single(self.update_dna, FASTA_FILTER)
    async def _pick_update_protein(self, _e): await self._pick_single(self.update_protein, PROTEIN_FILTER)
    async def _pick_update_gff(self, _e): await self._pick_single(self.update_gff, GFF_FILTER)
    async def _pick_update_cds(self, _e): await self._pick_single(self.update_cds, CDS_FILTER)

    def refresh(self) -> None:
        def load():
            if not self.controller.has_project():
                return None
            return self.controller.snapshot()

        def apply(vm) -> None:
            if vm is None:
                self.rows = []
                self.table.rows = []
                self.update_id.options = []
                self.update_id.value = ""
                self._render_file_info()
                self._update()
                return
            self.rows = [row.to_dict() for row in vm.genomes]
            self.table.rows = [ft.DataRow(cells=[
                ft.DataCell(ft.Text(str(row.get("genome_id", "")))),
                ft.DataCell(ft.Text(str(row.get("dna_fasta", "")))),
                ft.DataCell(ft.Text(str(row.get("protein_fasta", "")))),
                ft.DataCell(ft.Text(str(row.get("cds_fasta", "")))),
                ft.DataCell(ft.Text(str(row.get("gff3", "")))),
                ft.DataCell(ft.Text(str(row.get("preparation", "")))),
            ]) for row in self.rows]
            ids = [str(row.get("genome_id", "")) for row in self.rows]
            self.update_id.options = [ft.DropdownOption(key=i, text=i) for i in ids]
            if ids and str(self.update_id.value or "") not in ids:
                self.update_id.value = ids[0]
            elif not ids:
                self.update_id.value = ""
            self._render_file_info()
            self._update()

        def on_error(exc: Exception) -> None:
            self.update_status.value = f"Refresh failed: {exc}"
            safe_update(self, self.update_status)

        schedule_refresh(self, load, apply, on_error=on_error)

    def _current_row(self) -> dict[str, Any] | None:
        gid = str(self.update_id.value or "")
        for row in self.rows:
            if str(row.get("genome_id") or "") == gid:
                return row
        return None

    def _render_file_info(self) -> None:
        row = self._current_row()
        if not row:
            self.genome_file_info.value = "Select a genome to view current file information"
            return
        extra = " (Preparation must be rerun)" if row.get("needs_repreparation") else ""
        lines = [
            f"Genome: {row.get('genome_id', '')} · Input: {row.get('input_kind', '')} · "
            f"Preparation: {row.get('preparation', '')}{extra}",
            f"Last replaced: {row.get('last_replaced_at') or 'None'}",
        ]
        files_info = row.get("files_info") or {}
        for key, label in (("dna_fasta", "DNA"), ("protein_fasta", "Protein"),
                           ("cds_fasta", "CDS"), ("gff3", "GFF3")):
            info = files_info.get(key) or {}
            path = str(info.get("path") or "")
            if not path:
                lines.append(f"{label}: not set")
            else:
                lines.append(
                    f"{label}: {path} · {int(info.get('size') or 0):,} bytes · "
                    f"SHA256 {str(info.get('sha256') or '')[:16]}")
        self.genome_file_info.value = "\n".join(lines)

    async def _replace_fields(self, files: dict[str, str]) -> None:
        gid = self._selected_gid()
        if not gid:
            self.update_status.value = "Select a Genome_ID"; self._update(); return
        files = {k: str(v).strip() for k, v in files.items() if str(v or "").strip()}
        if not files:
            self.update_status.value = "Select files to replace"; self._update(); return
        try:
            result = await asyncio.to_thread(
                self.controller.replace_genome_files, gid, **files)
            self.update_status.value = (
                f"Replaced {', '.join(files)} in {gid}; old prepared status marked STALE. "
                "Run Re-run Genome Preparation.")
            for field in (self.update_dna, self.update_protein, self.update_gff, self.update_cds):
                field.value = ""
            self.history_text.visible = False
            self.refresh()
        except Exception as exc:  # noqa: BLE001
            self.update_status.value = f"Replace failed: {exc}"
            self._update()

    async def _replace_dna(self, _e):
        await self._replace_fields({"dna_fasta": self.update_dna.value})

    async def _replace_protein(self, _e):
        await self._replace_fields({"protein_fasta": self.update_protein.value})

    async def _replace_cds(self, _e):
        await self._replace_fields({"cds_fasta": self.update_cds.value})

    async def _replace_gff(self, _e):
        await self._replace_fields({"gff3": self.update_gff.value})

    async def _replace_multiple(self, _e):
        await self._replace_fields({
            "dna_fasta": self.update_dna.value,
            "protein_fasta": self.update_protein.value,
            "cds_fasta": self.update_cds.value,
            "gff3": self.update_gff.value,
        })

    async def _rerun_preparation(self, _e):
        gid = self._selected_gid()
        if not gid:
            self.update_status.value = "Select a Genome_ID"; self._update(); return
        self.update_status.value = f"Preparation running: {gid}"
        self._update()
        try:
            result = await asyncio.to_thread(
                self.controller.prepare, [gid], force=True)
            errors = result.get("errors") or {}
            if errors:
                self.update_status.value = f"Preparation failed: {errors.get(gid, '')}"
            else:
                self.update_status.value = f"Preparation complete: {gid}"
            self.refresh()
        except Exception as exc:  # noqa: BLE001
            self.update_status.value = f"Preparation failed: {exc}"
            self._update()

    async def _remove_genome(self, _e):
        gid = self._selected_gid()
        if not gid:
            self.update_status.value = "Select a Genome_ID"
            self._update()
            return
        armed = self._remove_armed_gid
        try:
            result = await asyncio.to_thread(self.controller.remove_genome, gid)
        except Exception as exc:  # noqa: BLE001
            msg = str(exc)
            if "Delete blocked" in msg and armed != gid:
                self._remove_armed_gid = gid
                self.update_status.value = (
                    f"Delete blocked: {gid} already has prepared data or analysis results; "
                    "click Remove Genome again to confirm forced deletion of project data "
                    "(original input files are kept)")
                self._update()
                return
            if "Delete blocked" in msg:
                try:
                    result = await asyncio.to_thread(
                        self.controller.remove_genome, gid, force=True)
                except Exception as exc2:  # noqa: BLE001
                    self.update_status.value = f"Failed to remove genome: {exc2}"
                    self._update()
                    return
            else:
                self.update_status.value = f"Failed to remove genome: {msg}"
                self._update()
                return
        self._remove_armed_gid = ""
        self.history_text.visible = False
        self.update_status.value = (
            f"Deleted genome: {gid} (project data archived; original input files were not deleted; "
            "re-import with the same Genome_ID)")
        for field in (self.update_dna, self.update_protein, self.update_gff, self.update_cds):
            field.value = ""
        self.refresh()

    async def _view_history(self, _e):
        row = self._current_row()
        self.history_text.visible = True
        if not row:
            self.history_text.value = "Select a genome"
        else:
            history = list(row.get("replacement_history") or [])
            if not history:
                self.history_text.value = f"{row.get('genome_id', '')}: no replacement history"
            else:
                lines = []
                for event in reversed(history):
                    parts = []
                    for kind, info in (event.get("replaced") or {}).items():
                        parts.append(
                            f"{kind}: {info.get('old_path', '')} -> "
                            f"{info.get('new_path', '')} "
                            f"(SHA256 {str(info.get('old_sha256', ''))[:8]} -> "
                            f"{str(info.get('new_sha256', ''))[:8]})")
                    lines.append(
                        f"{event.get('timestamp', '')} · {event.get('action', '')} · "
                        f"{event.get('preparation_status', '')} · " + "; ".join(parts))
                self.history_text.value = "\n".join(lines)
        self._update()

    async def _scan(self, _e):
        try:
            payload = self.controller.discover_batch_pairs(
                self._batch["dna"], self._batch["gff"],
                self._batch["protein"], self._batch["cds"])
            self.batch_preview = list(payload.get("rows") or [])
            self.preview_table.rows = [ft.DataRow(cells=[
                ft.DataCell(ft.Text(str(r.get(k, "")))) for k in
                ("genome_id", "dna_fasta", "protein_fasta", "gff3", "cds_fasta", "status")
            ]) for r in self.batch_preview]
            self.batch_status.value = (
                f"Pairs {payload.get('n_pairs', 0)} ; "
                + ("ready to import" if payload.get("ok") else "Issues: " + "; ".join(payload.get("issues") or [])))
            self.preview_expander.title = f"Import preview ({len(self.batch_preview)})"
            self.preview_expander.expanded = True
        except Exception as exc:  # noqa: BLE001
            self.batch_status.value = f"Scan failed: {exc}"
        self._update()

    async def _import(self, _e):
        if not self.batch_preview:
            self.batch_status.value = "Click Scan Pairs first"
            self._update()
            return
        try:
            result = self.controller.add_genomes_batch(self.batch_preview)
            if result.get("ok"):
                self.batch_status.value = f"Added {len(result.get('added') or [])}  Genome"
                self.preview_expander.expanded = False
                self.refresh()
            else:
                self.batch_status.value = "Import failed: " + "; ".join(
                    f"{k}: {v}" for k, v in (result.get("errors") or {}).items())
        except Exception as exc:  # noqa: BLE001
            self.batch_status.value = f"Import failed: {exc}"
        self._update()

    async def _update_existing(self, _e):
        gid = self._selected_gid()
        if not gid:
            self.update_status.value = "Select a Genome_ID"
            self._update()
            return
        files = {
            "dna_fasta": self.update_dna.value.strip(),
            "protein_fasta": self.update_protein.value.strip(),
            "gff3": self.update_gff.value.strip(),
            "cds_fasta": self.update_cds.value.strip(),
        }
        files = {k: v for k, v in files.items() if v}
        if not files:
            self.update_status.value = "Select at least one file to add"
            self._update()
            return
        try:
            self.controller.update_genome_files(gid, **files)
            self.update_status.value = f"Updated {gid}"
            for field in (self.update_dna, self.update_protein, self.update_gff, self.update_cds):
                field.value = ""
            self.history_text.visible = False
            self.refresh()
        except Exception as exc:  # noqa: BLE001
            self.update_status.value = f"Add files failed: {exc}"
        self._update()


class SyriView(ft.Container):
    RESULT_COLUMNS = ("Query", "Status", "Out dir", "PAF", "Warnings")

    def __init__(self, controller: ProjectController, notify) -> None:
        super().__init__(expand=True, padding=12)
        self.controller = controller
        self.notify = notify
        self._cancel = threading.Event()
        self._busy = False
        self._pickers: list[ft.FilePicker] = []
        self._project_rows: dict[str, str] = {}
        self._project_gff: dict[str, str] = {}
        self.qry_checks: list[tuple[str, str, ft.Checkbox]] = []
        self.qry_external_files: list[str] = []
        self._result_rows: list[dict[str, str]] = []
        self._log_blocks: list[str] = []
        self._sv_db: Path | None = None
        self._sv_entries: list[dict[str, str]] = []
        self._sv_out_root: Path | None = None
        self._sv_gff: str = ""
        self._main_content: ft.Control | None = None
        self.sv_view: SVResultView | None = None

        self.ref_source = ft.Dropdown(label="Reference source", width=180, value="project", options=[
            ft.DropdownOption(key="project", text="Project Genome"),
            ft.DropdownOption(key="external", text="External FASTA")],
            on_select=lambda _e: self._toggle_sources())
        self.qry_source = ft.Dropdown(label="Query source", width=180, value="project", options=[
            ft.DropdownOption(key="project", text="Project Genome"),
            ft.DropdownOption(key="external", text="External FASTA")],
            on_select=lambda _e: self._toggle_sources())
        self.ref_project = ft.Dropdown(label="Project Reference (single)", width=340, options=[])
        self.ref_external = ft.TextField(label="External Reference FASTA", read_only=True, width=340)
        self.btn_pick_ref = ft.OutlinedButton("Select external Reference", on_click=self._pick_ref)
        self.ref_gff = ft.TextField(label="Reference GFF3 (optional, for gene query)",
                                    read_only=True, width=340)
        self.btn_pick_gff = ft.OutlinedButton("Select Reference GFF3", on_click=self._pick_gff)
        self.gff_row = ft.Row([self.ref_gff, self.btn_pick_gff], wrap=True,
                              visible=False, spacing=12, run_spacing=12)

        self.qry_check_list = ft.Column([], spacing=2, scroll=ft.ScrollMode.AUTO)
        self.qry_external_list = ft.Column([], spacing=2, scroll=ft.ScrollMode.AUTO)
        self.qry_hint = ft.Text("Selected 0 queries")
        self.btn_all = ft.OutlinedButton("Select all", on_click=self._select_all_queries)
        self.btn_clear = ft.OutlinedButton("Clear", on_click=self._clear_queries)
        self.btn_pick_qry = ft.OutlinedButton("Select external Query FASTA (multiple)", on_click=self._pick_qry)

        self.preset = ft.Dropdown(label="preset", options=[ft.DropdownOption(key=p, text=p) for p in ("asm5", "asm10", "asm20")], value="asm5")
        self.threads = ft.TextField(label="Threads", value="4", width=110)
        self.prefix = ft.TextField(label="prefix", value="sample", width=140)
        self.out_dir = ft.TextField(label="Output directory", read_only=True)
        self.runtime_status = ft.Text("Runtime not checked")
        self.status = ft.Text("Ready")
        self.progress = ft.ProgressBar(value=0)
        self.log = ft.TextField(multiline=True, min_lines=5, max_lines=10, read_only=True)
        self.result = ft.DataTable(
            columns=[ft.DataColumn(ft.Text(c)) for c in self.RESULT_COLUMNS], rows=[])
        self.btn_run = ft.FilledButton("Run Analysis", on_click=self._run)
        self.btn_open_sv = ft.OutlinedButton("Open SV Analysis", on_click=self._open_sv,
                                             disabled=True)
        self.sv_status = ft.Text("Select genomes with .out output to build the SV index manually")
        self._sv_candidate_entries: list[dict[str, str]] = []
        self._sv_candidate_checks: list[tuple[dict[str, str], ft.Checkbox]] = []
        self._sv_uploaded_entries: list[dict[str, Any]] = []
        self._sv_uploaded_root = ""
        self.sv_candidate_hint = ft.Text("Indexable 0 / selected 0")
        self.sv_candidate_list = ft.Column([], spacing=2, scroll=ft.ScrollMode.AUTO)
        self.btn_sv_upload_out = ft.OutlinedButton(
            "Upload external .out files", on_click=self._pick_sv_out_files)
        self.btn_sv_select_all = ft.OutlinedButton(
            "Select all indexable genomes", on_click=self._select_all_sv_candidates)
        self.btn_sv_clear = ft.OutlinedButton(
            "Clear selection", on_click=self._clear_sv_candidates)
        self.btn_sv_refresh = ft.OutlinedButton(
            "Refresh indexable list", on_click=self._refresh_sv_clicked)
        self.btn_build_sv = ft.FilledButton(
            "Build SV Index", on_click=self._build_sv_clicked)
        self._sv_gff_external_paths: list[str] = []
        self._sv_gff = ""
        self._sv_gff_initialized = False
        self.sv_gff = ft.Dropdown(
            label="Reference GFF3 for SV index", width=560, options=[],
            on_select=lambda _e: self._on_sv_gff_changed())
        self.btn_sv_pick_gff = ft.OutlinedButton(
            "Select external GFF3", on_click=self._pick_sv_gff)
        self.btn_sv_update_gff = ft.OutlinedButton(
            "Update GFF", on_click=self._update_sv_gff, disabled=True)
        self.sv_gff_status = ft.Text("GFF not selected; Gene query will be unavailable")

        self.ref_project_panel = ft.Container(
            content=ft.Column([self.ref_project], spacing=6), visible=True)
        self.ref_external_panel = ft.Container(
            content=ft.Column([
                self.ref_external,
                ft.Row([self.btn_pick_ref], wrap=True),
                self.gff_row,
            ], spacing=6), visible=False)
        self.qry_project_panel = ft.Container(
            content=ft.Column([
                ft.Row([self.btn_all, self.btn_clear], wrap=True),
                ft.Container(height=170, content=self.qry_check_list),
            ], spacing=6), visible=True)
        self.qry_external_panel = ft.Container(
            content=ft.Column([
                ft.Row([self.btn_pick_qry], wrap=True),
                ft.Container(height=140, content=self.qry_external_list),
            ], spacing=6), visible=False)
        self.ref_column = ft.Container(
            expand=True,
            content=ft.Column([
                ft.Text("Reference (single)", size=16, weight=ft.FontWeight.BOLD),
                self.ref_source,
                self.ref_project_panel,
                self.ref_external_panel,
            ], spacing=8),
        )
        self.qry_column = ft.Container(
            expand=True,
            content=ft.Column([
                ft.Text("Query (multiple)", size=16, weight=ft.FontWeight.BOLD),
                self.qry_source,
                self.qry_hint,
                self.qry_project_panel,
                self.qry_external_panel,
            ], spacing=8),
        )
        self.selection_row = ft.Row(
            [self.ref_column, ft.VerticalDivider(width=1), self.qry_column],
            vertical_alignment=ft.CrossAxisAlignment.START,
            spacing=16,
        )
        self.content = ft.Column([
            ft.Text("Minimap2 + SyRI Analysis", size=24, weight=ft.FontWeight.BOLD),
            ft.Text("Select one Reference; select one or more Queries (project genomes or external FASTA files). "
                    "Project genomes use raw DNA FASTA and bypass Preparation."),
            self.selection_row,
            ft.Divider(),
            ft.Row([self.preset, self.threads, self.prefix], wrap=True),
            ft.Row([self.out_dir], wrap=True),
            ft.Row([ft.FilledButton("Check Runtime", on_click=self._check_runtime), self.runtime_status], wrap=True),
            ft.Row([self.btn_run,
                    ft.OutlinedButton("Cancel", on_click=self._cancel_run)], wrap=True),
            ft.Divider(),
            ft.Text("SV index (manual build)", size=16, weight=ft.FontWeight.BOLD),
            ft.Text("Lists genomes with an existing <out>/<prefix>syri.out plus any "
                    "external .out files uploaded in this session; select entries and "
                    "click Build SV Index. No automatic index build."),
            ft.Row([self.sv_gff, self.btn_sv_pick_gff, self.btn_sv_update_gff], wrap=True),
            ft.Row([self.sv_gff_status], wrap=True),
            ft.Row([self.btn_sv_upload_out, self.btn_sv_select_all,
                    self.btn_sv_clear, self.btn_sv_refresh,
                    self.sv_candidate_hint], wrap=True),
            ft.Container(height=120, content=self.sv_candidate_list),
            ft.Row([self.btn_build_sv, self.btn_open_sv, self.sv_status], wrap=True),
            self.progress, self.status, self.log,
            ft.Text("Results & Diagnostics", size=16, weight=ft.FontWeight.BOLD),
            self.result,
        ], scroll=ft.ScrollMode.AUTO, spacing=10)
        self._rebuild_external_list()
        self._toggle_sources()

    def _attached_page(self):
        """未挂到 Page 上时 flet in `self.page` 会抛 RuntimeError (测试里会走到)。"""
        try:
            return self.page
        except RuntimeError:
            return None

    def _update(self) -> None:
        page = self._attached_page()
        if page is not None:
            page.update(self)

    def _sv_output_root(self) -> Path | None:
        """SV 结果固定落在Project directory下的 sv_results/, 供反复调取。"""
        root = getattr(self.controller, "root", None)
        if root is not None and self.controller.has_project():
            return Path(root) / SV_RESULTS_DIRNAME
        value = str(self.out_dir.value or "").strip()
        return Path(value) if value else None

    def _toggle_sources(self):
        ref_project = str(self.ref_source.value or "project") == "project"
        qry_project = str(self.qry_source.value or "project") == "project"
        self.ref_project.disabled = not ref_project
        self.ref_external.disabled = ref_project
        self.btn_pick_ref.disabled = ref_project
        self.ref_project_panel.visible = ref_project
        self.ref_external_panel.visible = not ref_project
        # 外部 Reference 没有项目注释可查, 给一个Optional的 GFF3 选择框
        self.gff_row.visible = not ref_project
        self.btn_pick_gff.disabled = ref_project
        self.ref_gff.disabled = ref_project
        self.qry_check_list.disabled = not qry_project
        self.btn_all.disabled = not qry_project
        self.btn_clear.disabled = not qry_project
        self.qry_project_panel.visible = qry_project
        self.qry_external_list.disabled = qry_project
        self.btn_pick_qry.disabled = qry_project
        self.qry_external_panel.visible = not qry_project
        self.qry_hint.value = f"Selected {len(self._selected_queries())} queries"
        self._update()

    def _picker(self) -> ft.FilePicker:
        """复用同一个 FilePicker (Flet 服务需要在 page.services 里注册一次)。"""
        if not self._pickers:
            fp = ft.FilePicker()
            self._pickers.append(fp)
            page = self._attached_page()
            if page is not None:
                page.services.append(fp)
        return self._pickers[0]

    async def _pick_ref(self, _e):
        files = await self._picker().pick_files(
            allow_multiple=False, allowed_extensions=FASTA_FILTER)
        paths = _file_paths(files)
        if paths:
            self.ref_external.value = paths[0]
        self._update()

    async def _pick_qry(self, _e):
        files = await self._picker().pick_files(
            allow_multiple=True, allowed_extensions=FASTA_FILTER)
        for path in _file_paths(files):
            if path not in self.qry_external_files:
                self.qry_external_files.append(path)
        self._rebuild_external_list()
        self._on_query_checks_changed()

    async def _pick_gff(self, _e):
        files = await self._picker().pick_files(
            allow_multiple=False, allowed_extensions=GFF_FILTER)
        paths = _file_paths(files)
        if paths:
            self.ref_gff.value = paths[0]
        self._update()

    def _project_gff_map(self) -> dict[str, str]:
        """项目 genomes[].gff3: 建 SV 索引时作为参考注释 (缺省不影响建库)。"""
        if not self.controller.has_project():
            return {}
        try:
            payload = self.controller.open_project(self.controller.root)
        except Exception:  # noqa: BLE001 - 项目读不出来时照旧允许运行
            return {}
        project = dict(payload.get("project") or {})
        out: dict[str, str] = {}
        for genome in project.get("genomes") or ():
            gid = str(genome.get("genome_id") or "")
            gff = str(genome.get("gff3") or "")
            if gid and gff:
                out[gid] = gff
        return out

    def _selected_gff(self) -> str:
        """当前 Reference 对应的 GFF3 (项目 → genomes[].gff3; 外部 → 手选)。"""
        if str(self.ref_source.value or "project") == "project":
            gid = str(self.ref_project.value or "")
            path = str(self._project_gff.get(gid, "") or "")
        else:
            path = str(self.ref_gff.value or "").strip()
        return path if path and Path(path).is_file() else ""

    def _rebuild_external_list(self) -> None:
        controls: list[ft.Control] = []
        for path in self.qry_external_files:
            controls.append(ft.Row([
                ft.Text(Path(path).name, tooltip=path, expand=True),
                ft.IconButton(ft.Icons.CLOSE, tooltip="Remove",
                              on_click=lambda _e, p=path: self._remove_external(p)),
            ], spacing=4))
        if not controls:
            controls.append(ft.Text("No external Query FASTA selected"))
        self.qry_external_list.controls = controls

    def _remove_external(self, path: str) -> None:
        self.qry_external_files = [p for p in self.qry_external_files if p != path]
        self._rebuild_external_list()
        self._on_query_checks_changed()

    def _select_all_queries(self, _e):
        for _gid, _path, cb in self.qry_checks:
            if not cb.disabled:
                cb.value = True
        self._on_query_checks_changed()

    def _clear_queries(self, _e):
        for _gid, _path, cb in self.qry_checks:
            cb.value = False
        self._on_query_checks_changed()

    def _on_query_checks_changed(self) -> None:
        self.qry_hint.value = f"Selected {len(self._selected_queries())} queries"
        self._update()

    def refresh(self):
        checked = {gid for gid, _p, cb in self.qry_checks if cb.value}
        has_project = bool(self.controller.has_project())
        root = self._sv_output_root()
        root_key = str(root) if root is not None else ""
        has_entries = bool(self._sv_entries)

        def load():
            if not has_project:
                rows_dict: dict[str, str] = {}
                gff_map: dict[str, str] = {}
            else:
                rows, gff_map = services_syri.project_genome_rows(self.controller)
                rows_dict = {r["genome_id"]: r["path"] for r in rows}
            existing = discover_sv_index(root) if root is not None else None
            discovered: list[dict[str, str]] = []
            if (root is not None and existing is not None and existing.is_file()
                    and not has_entries):
                discovered = discover_batch_entries(root)
            return rows_dict, gff_map, existing, discovered

        def apply(data) -> None:
            rows_dict, gff_map, existing, discovered = data
            self._project_rows = rows_dict
            self._project_gff = gff_map
            gids = list(self._project_rows)
            self.ref_project.options = [ft.DropdownOption(key=g, text=g) for g in gids]
            current_ref = str(self.ref_project.value or "")
            self.ref_project.value = (
                current_ref if current_ref in self._project_rows
                else (gids[0] if gids else ""))

            self.qry_checks = []
            checkboxes: list[ft.Control] = []
            for gid, path in self._project_rows.items():
                exists = Path(path).is_file()
                cb = ft.Checkbox(
                    label=gid if exists else f"{gid}  [MISSING]",
                    value=bool(gid in checked and exists), disabled=not exists,
                    on_change=lambda _e: self._on_query_checks_changed())
                self.qry_checks.append((gid, path, cb)); checkboxes.append(cb)
            if not checkboxes:
                checkboxes.append(ft.Text("No available genomes in project"))
            self.qry_check_list.controls = checkboxes
            self._rebuild_external_list()
            self._toggle_sources()
            if self._sv_uploaded_root != root_key:
                self._sv_uploaded_entries = []
            self._sv_uploaded_root = root_key
            self.out_dir.value = root_key
            if root is not None:
                if existing is not None and existing.is_file():
                    self._sv_db = existing
                    self._sv_out_root = Path(root)
                    if not self._sv_entries:
                        self._sv_entries = discovered
                    self.btn_open_sv.disabled = False
                    if not str(self.sv_status.value or "").strip() or self.sv_status.value == "Select genomes with .out output to build the SV index manually":
                        self.sv_status.value = (
                            f"Existing SV index: {sv_index_location_label(root, existing)}"
                            " (Open SV Analysis is available)")
                elif self._sv_db is not None and not Path(self._sv_db).is_file():
                    self._sv_db = None
                    self.btn_open_sv.disabled = True
                self.btn_sv_update_gff.disabled = existing is None
            self._refresh_sv_gff_options()
            self._refresh_sv_candidates()

        def on_error(exc: Exception) -> None:
            self.sv_status.value = f"Refresh failed: {exc}"
            self._update()

        schedule_refresh(self, load, apply, on_error=on_error)

    def _selected_ref(self) -> str:
        """返回唯一的 Reference FASTA 路径 (Not selected时为空字符串)。"""
        if str(self.ref_source.value or "project") == "project":
            gid = str(self.ref_project.value or "")
            return str(self._project_rows.get(gid, "") or "")
        return str(self.ref_external.value or "").strip()

    def _selected_queries(self) -> list[tuple[str, str]]:
        """返回 [(label, path)]; 项目勾选按 genome_id, 外部按文件 stem。"""
        if str(self.qry_source.value or "project") == "project":
            return [(gid, path) for gid, path, cb in self.qry_checks
                    if cb.value and not cb.disabled]
        return [(Path(path).stem, path) for path in self.qry_external_files]

    def _append_log(self, text: str) -> None:
        if text:
            self._log_blocks.append(str(text))
        self.log.value = "\n\n".join(self._log_blocks)

    def _render_results(self) -> None:
        keys = {"Query": "label", "Status": "status", "Out dir": "out",
                "PAF": "paf", "Warnings": "warnings"}
        self.result.rows = [ft.DataRow(cells=[
            ft.DataCell(ft.Text(str(row.get(keys.get(col, col), ""))))
            for col in self.RESULT_COLUMNS
        ]) for row in self._result_rows]

    async def _check_runtime(self, _e):
        self.runtime_status.value = "Checking..."; self._update()
        try:
            info = await asyncio.to_thread(services_syri.check_syri_runtime)
            self.runtime_status.value = f"Runtime {info.get('overall', 'FAIL')}"
        except Exception as exc:  # noqa: BLE001
            self.runtime_status.value = f"Runtime check failed: {exc}"
        self._update()

    async def _run(self, _e):
        if self._busy:
            self.status.value = "Running; wait for the current batch to finish"
            self._update(); return
        self._cancel.clear()
        ref = self._selected_ref()
        queries = self._selected_queries()
        sv_root = self._sv_output_root()
        out_root = str(sv_root) if sv_root is not None else ""
        prefix = str(self.prefix.value or "").strip() or "sample"
        if not ref or not queries or not out_root:
            self.status.value = "Select a Reference, at least one Query, and an output directory"
            self._update(); return
        try:
            threads = int(str(self.threads.value or "").strip() or 4)
        except (TypeError, ValueError):
            threads = 4

        total = len(queries)
        out_dirs = [str(p) for p in _unique_query_dirs(out_root, [q[0] for q in queries])]
        self._busy = True
        self.btn_run.disabled = True
        self._result_rows = []
        self._log_blocks = []
        self.log.value = ""
        skipped = 0
        completed = 0
        failed = 0
        try:
            # 先只读取一次 Reference; 后续每个 Query Reused describe_input 的缓存。
            try:
                await asyncio.to_thread(services_syri.describe_input, ref)
            except Exception:
                pass

            plan = [
                {"label": label, "path": path, "out": q_out,
                 "status": "QUEUED", "paf": "", "warnings": ""}
                for (label, path), q_out in zip(queries, out_dirs)
            ]
            self._result_rows = plan
            self._render_results()
            self._update()

            for index, entry in enumerate(plan, 1):
                if self._cancel.is_set():
                    entry["status"] = "CANCELLED"
                    entry["warnings"] = "Cancelled, not started"
                    continue
                try:
                    validation = await asyncio.to_thread(
                        services_syri.validate_syri_inputs,
                        ref, entry["path"], entry["out"], prefix=prefix)
                except Exception as exc:  # noqa: BLE001
                    validation = {"ok": False, "errors": [f"Validation error: {exc}"],
                                  "warnings": []}
                if not validation.get("ok"):
                    entry["status"] = "SKIPPED"
                    entry["warnings"] = ("; ".join(list(validation.get("errors") or [])[:3])
                                         or "Input validation failed")
                    skipped += 1
                    self._append_log(f"===== {entry['label']} =====\nSKIPPED: {entry['warnings']}")
                    self.progress.value = index / total
                    self._render_results(); self._update()
                    continue

                entry["status"] = "RUNNING"
                self.status.value = f"Running {index}/{total}: {entry['label']}"
                self._render_results(); self._update()
                try:
                    result = await asyncio.to_thread(
                        syri_backend.run_syri_from_fasta, ref, entry["path"], entry["out"],
                        preset=self.preset.value, threads=threads,
                        prefix=prefix, cancel=self._cancel.is_set)
                except Exception as exc:  # noqa: BLE001
                    entry["status"] = "FAILED"
                    entry["warnings"] = f"Run failed: {exc}"
                    failed += 1
                    self._append_log(f"===== {entry['label']} =====\nRun failed: {exc}")
                else:
                    rows = dict(services_syri.result_to_rows(result))
                    status = str(result.get("status") or "UNKNOWN")
                    entry["status"] = status
                    entry["out"] = str(result.get("out_dir") or entry["out"])
                    entry["paf"] = rows.get("PAF", "")
                    entry["warnings"] = rows.get("Warning", "")
                    if status not in ("SUCCESS", "WARNING", "CANCELLED"):
                        failed += 1
                    self._append_log(f"===== {entry['label']} =====\n"
                                     + services_syri.run_result_summary(result))
                completed += 1
                self.progress.value = index / total
                self._render_results(); self._update()
                if self._cancel.is_set():
                    break

            if self._cancel.is_set():
                for entry in plan:
                    if entry["status"] == "QUEUED":
                        entry["status"] = "CANCELLED"
                        entry["warnings"] = "Cancelled, not started"
                self.status.value = (f"Cancelled: completed {completed}/{total}"
                                     f" (failed {failed}, skipped {skipped})")
            elif completed == 0 and skipped == total:
                self.status.value = f"All Query validation failed (skipped {skipped}), backend not run"
                self.progress.value = 0
            else:
                self.status.value = f"Completed {completed}/{total} (failed {failed}, skipped {skipped})"
            self._render_results()
            self._refresh_sv_candidates()
            if not self._cancel.is_set() and any(
                    row.get("status") in {"SUCCESS", "WARNING"} for row in plan):
                self.sv_status.value = (
                    "SyRI run complete: select genomes with .out output and click Build SV Index "
                    "(index is no longer built automatically)")
            elif not self._cancel.is_set():
                self.sv_status.value = "No genomes with successful .out output; cannot build SV index"
        finally:
            self._busy = False
            self.btn_run.disabled = False
            self._update()

    async def _cancel_run(self, _e):
        self._cancel.set()
        self.status.value = "Cancel requested; waiting for backend to stop"
        self._update()

    # ------------------------------------------------------------------
    # SV 索引 / 四页签
    # ------------------------------------------------------------------
    def _sv_gff_choices(self) -> list[tuple[str, str]]:
        """返回 (路径, 标签), 第一项为空路径(Do not use GFF)。"""
        out: list[tuple[str, str]] = [("", "(Do not use GFF)")]
        seen: set[str] = set()
        for gid, path in self._project_gff.items():
            if path and path not in seen:
                seen.add(path)
                out.append((path, f"{gid} · {Path(path).name}"))
        for path in self._sv_gff_external_paths:
            if path and path not in seen:
                seen.add(path)
                out.append((path, f"External · {Path(path).name}"))
        return out

    def _refresh_sv_gff_options(self) -> None:
        choices = self._sv_gff_choices()
        valid = {p for p, _ in choices}
        current = str(self.sv_gff.value or "")
        if (not self._sv_gff_initialized) or (current not in valid):
            default = ""
            ref_gid = str(self.ref_project.value or "")
            candidate = str(self._project_gff.get("Bna_ZS11", "") or "")
            if not (candidate and candidate in valid):
                candidate = str(self._project_gff.get(ref_gid, "") or "")
            if candidate and candidate in valid:
                default = candidate
            elif len(choices) > 1:
                default = choices[1][0]
            current = default
            if len(choices) > 1:
                self._sv_gff_initialized = True
        self.sv_gff.options = [ft.DropdownOption(key=p, text=label) for p, label in choices]
        self.sv_gff.value = current
        self._on_sv_gff_changed()

    def _on_sv_gff_changed(self) -> None:
        path = self._sv_gff_path()
        if not path:
            self.sv_gff_status.value = "GFF not selected; Gene query will be unavailable"
        else:
            self.sv_gff_status.value = (
                f"Selected GFF: {Path(path).name}; chromosomes will be validated against SVs before building")
        self._update()

    def _sv_gff_path(self) -> str:
        raw = str(self.sv_gff.value or "").strip()
        if not raw:
            return ""
        p = Path(raw)
        return str(p) if p.is_file() else ""

    async def _pick_sv_gff(self, _e=None):
        files = await self._picker().pick_files(
            allow_multiple=False, allowed_extensions=GFF_FILTER)
        paths = _file_paths(files)
        if not paths:
            return
        path = paths[0]
        if path not in self._sv_gff_external_paths:
            self._sv_gff_external_paths.append(path)
        choices = self._sv_gff_choices()
        self.sv_gff.options = [ft.DropdownOption(key=p, text=label) for p, label in choices]
        self.sv_gff.value = path
        self._on_sv_gff_changed()

    async def _preflight_sv_gff(self, entries: list[dict[str, Any]],
                                gff_path: str):
        out_files = [entry_out_path(entry) for entry in entries]
        out_files = [p for p in out_files if p.is_file()]
        if not out_files:
            return type("GffCheck", (), {
                "ok": False, "message": "No readable .out files selected for GFF validation",
                "matched": 0, "missing": 0, "sv_chromosomes": 0,
            })()
        chrs = await asyncio.to_thread(sv_index.sv_output_chromosomes, out_files)
        return await asyncio.to_thread(
            sv_index.validate_gff, gff_path, sv_chromosomes=chrs, use_cache=True)

    async def _update_sv_gff(self, _e=None):
        root = self._sv_output_root()
        db = self._sv_db if self._sv_db is not None and Path(self._sv_db).is_file() else (
            discover_sv_index(root) if root is not None else None)
        if db is None:
            self.sv_gff_status.value = "No SV index yet; build the SV index before updating GFF"
            self._update()
            return
        gff_path = self._sv_gff_path()
        if not gff_path:
            self.sv_gff_status.value = "Select a valid GFF3 file first"
            self._update()
            return
        self.sv_gff_status.value = "Validating and updating GFF annotation..."
        self._update()
        res = await asyncio.to_thread(
            sv_index.update_gff_annotation, db, gff_path)
        if not res.ok:
            self.sv_gff_status.value = f"GFF update failed: {res.message}"
            self.notify(self.sv_gff_status.value, error=True)
            self._update()
            return
        self._sv_db = Path(db)
        if root is not None:
            self._sv_out_root = Path(root)
        self._sv_gff = gff_path
        self.sv_gff_status.value = res.message
        self.btn_open_sv.disabled = False
        self.notify(res.message)
        self._update()

    def _sv_candidate_key(self, entry: dict[str, Any]) -> str:
        path = entry_out_path(entry)
        try:
            return str(path.expanduser().resolve())
        except OSError:
            return str(path.__str__())

    def _unique_sv_label(self, base: str, used: set[str]) -> str:
        label = str(base or "").strip() or "sample"
        if label not in used:
            return label
        index = 2
        while f"{label}_{index}" in used:
            index += 1
        return f"{label}_{index}"

    async def _pick_sv_out_files(self, _e):
        try:
            files = await self._picker().pick_files(
                allow_multiple=True, allowed_extensions=SYRI_OUT_FILTER)
        except Exception as exc:  # noqa: BLE001
            self.notify(f"Upload failed: {exc}", error=True)
            return
        paths = _file_paths(files)
        if not paths:
            return
        existing = {self._sv_candidate_key(e) for e in self._all_sv_candidates()}
        labels = {str(e.get("label") or "") for e in self._all_sv_candidates()}
        added: list[dict[str, Any]] = []
        skipped: list[str] = []
        for raw in paths:
            path = Path(raw).expanduser()
            try:
                resolved = str(path.resolve())
            except OSError:
                resolved = str(path)
            try:
                valid = (path.suffix.lower() == ".out" and path.is_file()
                         and path.stat().st_size > 0)
            except OSError:
                valid = False
            if not valid or resolved in existing:
                skipped.append(path.name)
                continue
            label = self._unique_sv_label(path.stem, labels)
            labels.add(label)
            existing.add(resolved)
            entry = {
                "label": label, "out": str(path.parent), "prefix": "",
                "path": resolved, "status": "SUCCESS", "source": "upload",
            }
            self._sv_uploaded_entries.append(entry)
            added.append(entry)
        if added:
            self._refresh_sv_candidates(
                extra_selected={self._sv_candidate_key(e) for e in added})
            self.notify(f"Added {len(added)} external .out file(s)")
        if skipped:
            self.notify(
                f"Skipped {len(skipped)} invalid/duplicate .out file(s): "
                + ", ".join(skipped[:5]), error=True)
        self._update()

    def _discover_sv_entries(self) -> list[dict[str, str]]:
        root = self._sv_output_root()
        if root is None or not Path(root).is_dir():
            return []
        return discover_batch_entries(root)

    def _all_sv_candidates(self) -> list[dict[str, Any]]:
        combined: list[dict[str, Any]] = []
        seen: set[str] = set()
        sources = [collect_batch_entries(self._result_rows),
                   self._discover_sv_entries(), list(self._sv_uploaded_entries)]
        for entries in sources:
            for entry in entries:
                path = entry_out_path(entry)
                if not path.is_file():
                    continue
                key = self._sv_candidate_key(entry)
                if key in seen:
                    continue
                seen.add(key)
                combined.append(dict(entry))
        return combined

    def _on_sv_candidates_changed(self) -> None:
        total = len(self._sv_candidate_checks)
        count = sum(1 for _entry, cb in self._sv_candidate_checks if cb.value)
        self.sv_candidate_hint.value = f"Indexable {total} / selected {count} "
        self._update()

    def _refresh_sv_candidates(
        self, extra_selected: set[str] | None = None,
    ) -> None:
        selected = {
            self._sv_candidate_key(entry)
            for entry, cb in self._sv_candidate_checks if cb.value
        }
        if extra_selected:
            selected |= set(extra_selected)
        entries = self._all_sv_candidates()
        self._sv_candidate_entries = entries
        checks: list[tuple[dict[str, Any], ft.Checkbox]] = []
        controls: list[ft.Control] = []
        for entry in entries:
            key = self._sv_candidate_key(entry)
            path = entry_out_path(entry)
            label = str(entry.get("label") or path.parent.name or "sample")
            if str(entry.get("source") or "") == "upload":
                shown = f"{label}  [{path.name} · uploaded]"
            else:
                out = Path(str(entry.get("out") or ""))
                prefix = str(entry.get("prefix") or "sample")
                shown = f"{label}  [{out.name}/{prefix}syri.out]"
            cb = ft.Checkbox(
                label=shown,
                value=key in selected,
                on_change=lambda _e: self._on_sv_candidates_changed())
            checks.append((entry, cb))
            controls.append(cb)
        self._sv_candidate_checks = checks
        self.sv_candidate_list.controls = controls or [
            ft.Text("No .out files available for indexing")]
        self._on_sv_candidates_changed()

    def _select_all_sv_candidates(self, _e):
        for _entry, cb in self._sv_candidate_checks:
            if not cb.disabled:
                cb.value = True
        self._on_sv_candidates_changed()

    def _clear_sv_candidates(self, _e):
        for _entry, cb in self._sv_candidate_checks:
            cb.value = False
        self._on_sv_candidates_changed()

    def _refresh_sv_clicked(self, _e):
        self._refresh_sv_candidates()
        self._update()

    async def _build_sv_clicked(self, _e=None):
        if self._busy:
            self.status.value = "Running; wait for the current batch to finish"
            self._update()
            return None
        entries = [entry for entry, cb in self._sv_candidate_checks if cb.value]
        if not entries:
            self.sv_status.value = "Select at least one genome with .out output"
            self.notify(self.sv_status.value, error=True)
            self._update()
            return None
        root = self._sv_output_root()
        if root is None:
            self.sv_status.value = "Open a project first; SV results are stored in sv_results/ under the project directory"
            self.notify(self.sv_status.value, error=True)
            self._update()
            return None
        gff_path = self._sv_gff_path()
        if gff_path:
            self.sv_status.value = "Validating GFF chromosome match against selected SVs..."
            self._update()
            val = await self._preflight_sv_gff(entries, gff_path)
            self.sv_gff_status.value = val.message
            if not val.ok:
                self.sv_status.value = (
                    "GFF validation failed: choose a matching GFF3 above, or select Do not use GFF before building")
                self.notify(self.sv_status.value, error=True)
                self._update()
                return None
            self.sv_status.value = "GFF validation passed; building SV index..."
            self._update()
        return await self._build_sv_index(entries, root, gff_path=gff_path)

    async def _build_sv_index(self, entries: list[dict[str, str]],
                              out_root: str | Path, *, gff_path: str | None = None):
        """后台建库 (保留全量 SV 数据); 已存在则覆盖, 锁住时退回带时间戳的新库名。"""
        out = Path(str(out_root or "")).expanduser()
        if not str(out_root or "").strip():
            self.sv_status.value = "Output directory is missing; cannot build SV index"
            self._update()
            return None
        self.sv_status.value = "Building SV index in background..."
        previous_progress = self.progress.value
        self.progress.value = None  # indeterminate
        self._update()
        gff = self._sv_gff_path() if gff_path is None else str(gff_path or "")
        names = ["sv_index.sqlite", f"sv_index_{time.strftime('%H%M%S')}.sqlite"]
        result = None
        error = ""
        for name in names:
            try:
                result = await asyncio.to_thread(
                    build_batch_index, entries, out, gff_path=gff,
                    overwrite=True, db_name=name)
            except Exception as exc:  # noqa: BLE001
                result, error = None, str(exc)
                continue
            if result.ok:
                break
            error = result.message
        self.progress.value = previous_progress if previous_progress is not None else 0
        if result is None or not result.ok:
            self.sv_status.value = f"SV index build failed: {error or 'Unknown error'}"
            self.notify(self.sv_status.value, error=True)
            self._update()
            return None
        self._sv_db = Path(result.db_path) if result.db_path else None
        self._sv_entries = entries
        self._sv_out_root = out
        self._sv_gff = gff
        self.btn_open_sv.disabled = False
        self.btn_sv_update_gff.disabled = False
        db_path = Path(result.db_path) if result.db_path else None
        if gff and db_path is not None:
            val = await asyncio.to_thread(
                sv_index.validate_gff, gff, db_path=db_path, use_cache=True)
            self.sv_gff_status.value = val.message
        elif not gff:
            self.sv_gff_status.value = (
                "No GFF embedded this time (Gene query unavailable); select a GFF3 above and click Update GFF")
        location = ("Unknown path" if db_path is None
                    else sv_index_location_label(out, db_path))
        self.sv_status.value = (
            f"SV index: {result.n_samples} samples / {result.n_total:,} records / "
            f"shared {result.n_shared:,} -> {location}")
        self.notify(f"SV index built: {result.n_samples} samples")
        self._update()
        return result

    async def _open_sv(self, _e=None):
        if self._busy:
            self.status.value = "Running; wait for the current batch to finish"
            self._update()
            return
        if self._sv_db is not None and Path(self._sv_db).is_file():
            if not self._sv_entries:
                root = self._sv_out_root or self._sv_output_root()
                if root is not None:
                    self._sv_entries = discover_batch_entries(root)
            await self._show_sv()
            return
        root = self._sv_output_root()
        if root is not None:
            existing = discover_sv_index(root)
            if existing is not None and existing.is_file():
                self._sv_db = existing
                self._sv_out_root = Path(root)
                self._sv_entries = discover_batch_entries(root)
                self.btn_open_sv.disabled = False
                await self._show_sv()
                return
        self.sv_status.value = (
            "SV index not built: select genomes with .out output and click Build SV Index")
        self.notify(self.sv_status.value, error=True)
        self._update()

    async def _show_sv(self) -> None:
        if self._sv_db is None:
            return
        if self._main_content is None:
            self._main_content = self.content
        title = f"SV analysis · {(self._sv_out_root or self._sv_db).name}"
        root = getattr(self.controller, "root", None)
        if root is not None and self.controller.has_project():
            download_dir = str(Path(root))
        else:
            download_dir = str(self._sv_out_root or self.out_dir.value or "")
        self.sv_view = SVResultView(
            db_path=self._sv_db,
            entries=self._sv_entries,
            gff_path=getattr(self, "_sv_gff", "") or self._selected_gff(),
            notify=self.notify,
            title=title,
            download_dir=download_dir,
        )
        self.content = ft.Column([
            ft.Row([ft.TextButton("← Back to SyRI", on_click=self._close_sv)], wrap=True),
            self.sv_view,
        ], expand=True, spacing=4)
        self._update()
        await self.sv_view.load()
        self._update()

    def _close_sv(self, _e=None) -> None:
        self.sv_view = None
        if self._main_content is not None:
            self.content = self._main_content
        self._update()


class McscanxView(ft.Container):
    def __init__(self, controller: ProjectController, notify) -> None:
        super().__init__(expand=True, padding=12)
        self.controller = controller
        self.notify = notify
        self.genome_checks: list[tuple[str, ft.Checkbox]] = []
        self.status = ft.Text("Ready")
        self.log = ft.TextField(multiline=True, min_lines=5, max_lines=12, read_only=True)
        self.summary = ft.DataTable(columns=[ft.DataColumn(ft.Text(c)) for c in ("Genome", "Total", "Singleton", "Dispersed", "Proximal", "Tandem", "WGD/Segmental")], rows=[])
        self._summary_run_id = ""
        self._summary_frame = pd.DataFrame(columns=list(services_mcscanx.SUMMARY_COLUMNS))
        self.summary_hint = ft.Text("Run MCScanX to load summary.", selectable=True)
        self.btn_summary_download = ft.TextButton(
            "Download Summary TSV", on_click=self._download_summary, disabled=True)
        self._class_run_id = ""
        self._class_preview_frame = pd.DataFrame(columns=list(CLASS_COLUMNS))
        self._class_total = 0
        self.class_hint = ft.Text(
            "Run MCScanX to load gene-level duplication classification.", selectable=True)
        self.btn_class_download = ft.TextButton(
            "Download Classification TSV", on_click=self._download_classification,
            disabled=True)
        self.class_table = ft.DataTable(
            columns=[ft.DataColumn(ft.Text(c)) for c in CLASS_COLUMNS], rows=[])
        self.min_block = ft.TextField(label="Min block size", value="5", width=130)
        self.threads = ft.TextField(label="Threads", value="4", width=110)
        self.cross = ft.Checkbox(label="Also compute cross-genome blocks (slow)", value=False)
        self.reuse_cache = ft.Checkbox(label="Reuse cached genome results", value=True)
        self.reuse_run = ft.Checkbox(label="Reuse completed project run", value=True)
        self.output_dir = ft.Text("Output directory: not run", selectable=True)
        self.btn_open_output = ft.OutlinedButton(
            "Open Output Folder", on_click=self._open_output_dir)
        # ---- Identified Genes (query duplication types by family)----
        self._pickers: list[ft.FilePicker] = []
        self.ident_runs: list[dict[str, Any]] = []
        self.ident_b1_rows: dict[str, dict[str, Any]] = {}
        self._ident_frame = pd.DataFrame(columns=list(IDENT_COLUMNS))
        self._ident_summary = pd.DataFrame()
        self.ident_mc = ft.Dropdown(label="MCScanX run", width=360, options=[])
        self.ident_b1 = ft.Dropdown(label="B1 run", width=320, options=[])
        self.ident_family = ft.Dropdown(
            label="Family", width=180,
            options=[ft.DropdownOption(key="", text="All families")], value="")
        self.btn_ident_analyze = ft.FilledButton(
            "Analyze", on_click=self._analyze_identified)
        self.btn_ident_export = ft.OutlinedButton(
            "Export TSV", on_click=self._export_identified, disabled=True)
        self.ident_hint = ft.Text(
            "Select MCScanX run, B1 run, and family, then click Analyze; "
            "genes come from filtered_candidates after B1 length filtering.", selectable=True)
        self.ident_table = ft.DataTable(
            columns=[ft.DataColumn(ft.Text(c)) for c in IDENT_COLUMNS], rows=[])
        self.ident_chart = ft.Image(src=EMPTY_IMAGE_SRC, width=900, height=340,
                                    fit=ft.BoxFit.CONTAIN, visible=False)
        self.ident_mc.on_select = lambda _e: self._on_ident_source_changed()
        self.ident_b1.on_select = lambda _e: self._on_ident_source_changed()
        self.ident_family.on_select = lambda _e: self._on_ident_source_changed()
        # ---- Gene ID Query (upload/paste arbitrary IDs) ----
        self._gene_query_info: dict[str, Any] = {}
        self._gene_query_class_frame = pd.DataFrame(columns=list(CLASS_COLUMNS))
        self._gene_query_kaks_frame = pd.DataFrame(columns=list(KAKS_TABLE_COLUMNS))
        self.query_run = ft.Dropdown(label="MCScanX run", width=360, options=[])
        self.query_source = ft.Dropdown(
            label="Data source", width=300, value="both",
            options=[
                ft.DropdownOption(key="classification",
                                  text="Gene duplication classification"),
                ft.DropdownOption(key="kaks", text="Collinear gene Ka/Ks"),
                ft.DropdownOption(key="both", text="Both"),
            ])
        self.gene_id_input = ft.TextField(
            label="Gene IDs (comma / space / newline separated)",
            multiline=True, min_lines=4, max_lines=10, width=620,
            hint_text="Paste Gene_ID / Protein_ID, or upload a TXT/TSV/CSV/FASTA file")
        self.btn_gene_upload = ft.OutlinedButton(
            "Upload Gene ID file", on_click=self._pick_gene_id_file)
        self.btn_gene_query = ft.FilledButton(
            "Query Genes", on_click=self._query_genes)
        self.btn_gene_export = ft.OutlinedButton(
            "Export TSV", on_click=self._export_gene_query, disabled=True)
        self.gene_file_label = ft.Text("No gene ID file loaded", size=11)
        self.gene_query_hint = ft.Text(
            "Paste Gene_ID / Protein_ID (Genome__ID also supported) or upload a file, "
            "choose data source, then click Query Genes. Ka/Ks reads existing results only.",
            selectable=True)
        self.gene_class_table = ft.DataTable(
            columns=[ft.DataColumn(ft.Text(c)) for c in CLASS_COLUMNS], rows=[])
        self.gene_kaks_table = ft.DataTable(
            columns=[ft.DataColumn(ft.Text(c)) for c in KAKS_TABLE_COLUMNS], rows=[])
        self.gene_class_container = ft.Container(height=220, content=ft.Column(
            [ft.Row([self.gene_class_table], scroll=ft.ScrollMode.ALWAYS)],
            scroll=ft.ScrollMode.ALWAYS))
        self.gene_kaks_container = ft.Container(height=240, content=ft.Column(
            [ft.Row([self.gene_kaks_table], scroll=ft.ScrollMode.ALWAYS)],
            scroll=ft.ScrollMode.ALWAYS))
        # ---- Collinear gene Ka/Ks (requires uploaded CDS FASTA) ----
        self._kaks_frame = pd.DataFrame(columns=list(services_mcscanx.KAKS_EXPORT_COLUMNS))
        self._kaks_info: dict[str, Any] = {}
        self.kaks_run = ft.Dropdown(label="MCScanX run", width=360, options=[])
        self.btn_kaks = ft.FilledButton(
            "Compute Ka/Ks", on_click=self._compute_kaks)
        self.btn_kaks_export = ft.OutlinedButton(
            "Export Ka/Ks TSV", on_click=self._export_kaks, disabled=True)
        self.kaks_hint = ft.Text(
            "Computes Ka/Ks (NG86) for collinear gene pairs when both genomes have "
            "uploaded CDS FASTA (Genome Collection -> CDS FASTA -> Preparation).",
            selectable=True)
        self.kaks_table = ft.DataTable(
            columns=[ft.DataColumn(ft.Text(c)) for c in KAKS_TABLE_COLUMNS], rows=[])
        self.kaks_force = ft.Checkbox(label="Force recompute", value=False)
        # ---- Family-internal collinear Ka/Ks (selected B1 family) ----
        self._family_kaks_frame = pd.DataFrame(
            columns=list(services_mcscanx.FAMILY_KAKS_COLUMNS))
        self._family_kaks_info: dict[str, Any] = {}
        self.btn_family_kaks = ft.FilledButton(
            "Compute Family Ka/Ks", on_click=self._compute_family_kaks, disabled=True)
        self.btn_family_kaks_export = ft.OutlinedButton(
            "Export Family Ka/Ks", on_click=self._export_family_kaks, disabled=True)
        self.family_kaks_hint = ft.Text(
            "Select a specific family above, then compute Ka/Ks for collinear pairs "
            "whose both genes belong to that family.", selectable=True)
        self.family_kaks_table = ft.DataTable(
            columns=[ft.DataColumn(ft.Text(c)) for c in FAMILY_KAKS_TABLE_COLUMNS], rows=[])
        self.family_kaks_force = ft.Checkbox(label="Force recompute", value=False)
        self.content = ft.Column([
            ft.Text("MCScanX Analysis", size=24, weight=ft.FontWeight.BOLD),
            ft.Text("Genome-wide blocks and duplication types within each genome; results are computed once and reused."),
            ft.Text("Select prepared genomes"),
            ft.Column([], spacing=2),
            ft.Row([self.min_block, self.threads, self.cross, self.reuse_cache,
                    self.reuse_run], wrap=True),
            ft.Row([ft.FilledButton("Run MCScanX", on_click=self._run),
                    self.btn_open_output], wrap=True),
            self.output_dir,
            self.status, self.log,
            ft.Row([ft.Text("Summary", size=16, weight=ft.FontWeight.BOLD),
                    self.btn_summary_download], wrap=True),
            self.summary_hint,
            self.summary,
            ft.Divider(),
            ft.Text("Gene Duplication Classification", size=16,
                    weight=ft.FontWeight.BOLD),
            ft.Text("Per-gene duplication class from duplicate_gene_classifier: "
                    "Code 0=Singleton, 1=Dispersed, 2=Proximal, 3=Tandem, "
                    "4=WGD/Segmental. The table previews the first rows; "
                    "Download Classification TSV exports all genes.", selectable=True),
            ft.Row([self.btn_class_download], wrap=True),
            self.class_hint,
            ft.Container(height=260, content=ft.Column(
                [ft.Row([self.class_table], scroll=ft.ScrollMode.ALWAYS)],
                scroll=ft.ScrollMode.ALWAYS)),
            ft.Divider(),
            ft.Text("Collinear Gene Ka/Ks", size=16, weight=ft.FontWeight.BOLD),
            ft.Text("Requires uploaded CDS FASTA for both genomes in a collinear gene pair; "
                    "upload CDS in Genome Collection and run Preparation first.", selectable=True),
            ft.Row([self.kaks_run, self.btn_kaks, self.btn_kaks_export,
                    self.kaks_force], wrap=True),
            self.kaks_hint,
            ft.Container(height=240, content=ft.Column(
                [ft.Row([self.kaks_table], scroll=ft.ScrollMode.ALWAYS)],
                scroll=ft.ScrollMode.ALWAYS)),
            ft.Divider(),
            ft.Text("Identified Genes (query duplication types by family)", size=16,
                    weight=ft.FontWeight.BOLD),
            ft.Row([self.ident_mc, self.ident_b1, self.ident_family], wrap=True),
            ft.Row([self.btn_ident_analyze, self.btn_ident_export], wrap=True),
            self.ident_hint,
            ft.Container(height=220, content=ft.Column(
                [ft.Row([self.ident_table], scroll=ft.ScrollMode.ALWAYS)],
                scroll=ft.ScrollMode.ALWAYS)),
            self.ident_chart,
            ft.Divider(),
            ft.Text("Gene ID Query (duplication classification & collinear Ka/Ks)",
                    size=16, weight=ft.FontWeight.BOLD),
            ft.Text("Upload or paste your own Gene_ID / Protein_ID (Genome__ID also "
                    "supported) and extract matching rows from existing MCScanX results. "
                    "Ka/Ks is read-only and does not trigger computation.", selectable=True),
            ft.Row([self.query_run, self.query_source], wrap=True),
            self.gene_id_input,
            ft.Row([self.btn_gene_upload, self.btn_gene_query,
                    self.btn_gene_export], wrap=True),
            self.gene_file_label,
            self.gene_query_hint,
            self.gene_class_container,
            self.gene_kaks_container,
            ft.Divider(),
            ft.Text("Family-internal Collinear Ka/Ks", size=14,
                    weight=ft.FontWeight.BOLD),
            ft.Text("Uses the MCScanX run, B1 run, and Family selected above. "
                    "Only collinear pairs whose both genes belong to the selected family are included; "
                    "select a specific family (All families is not supported).", selectable=True),
            ft.Row([self.btn_family_kaks, self.btn_family_kaks_export,
                    self.family_kaks_force], wrap=True),
            self.family_kaks_hint,
            ft.Container(height=240, content=ft.Column(
                [ft.Row([self.family_kaks_table], scroll=ft.ScrollMode.ALWAYS)],
                scroll=ft.ScrollMode.ALWAYS)),
        ], scroll=ft.ScrollMode.AUTO, spacing=10)

    def _attached_page(self):
        """未挂到 Page 上时 flet in `self.page` 会抛 RuntimeError (测试里会走到)。"""
        try:
            return self.page
        except RuntimeError:
            return None

    def _update(self) -> None:
        page = self._attached_page()
        if page is not None:
            page.update(self)

    def _picker(self) -> ft.FilePicker:
        """复用同一个 FilePicker (Flet 服务需要在 page.services 里注册一次)。"""
        if not self._pickers:
            fp = ft.FilePicker()
            self._pickers.append(fp)
            page = self._attached_page()
            if page is not None:
                page.services.append(fp)
        return self._pickers[0]

    def _set_summary(self, run_id: str, frame: pd.DataFrame) -> None:
        self._summary_run_id = str(run_id or "")
        if frame is None or frame.empty:
            self._summary_frame = pd.DataFrame(
                columns=list(services_mcscanx.SUMMARY_COLUMNS))
            self.summary.rows = []
            self.summary_hint.value = "Run MCScanX to load summary."
            self.btn_summary_download.disabled = True
            return
        self._summary_frame = frame.reset_index(drop=True)
        self.summary.rows = [ft.DataRow(cells=[
            ft.DataCell(ft.Text(str(row.get("Genome", "")))),
            *[ft.DataCell(ft.Text(str(row.get(k, 0)))) for k in
              ("Total_Genes", "Singleton", "Dispersed", "Proximal",
               "Tandem", "WGD/Segmental")],
        ]) for row in self._summary_frame.to_dict("records")]
        self.summary_hint.value = f"{self._summary_run_id} · {len(self._summary_frame)} genomes"
        self.btn_summary_download.disabled = not bool(self._summary_run_id)

    def _set_classification(self, run_id: str, frame: pd.DataFrame,
                            total: int = 0) -> None:
        self._class_run_id = str(run_id or "")
        if frame is None or frame.empty:
            self._class_preview_frame = pd.DataFrame(
                columns=list(CLASS_COLUMNS))
            self._class_total = 0
            self.class_table.rows = []
            self.class_hint.value = "No gene duplication classification available."
            self.btn_class_download.disabled = True
            return
        self._class_preview_frame = frame.head(CLASS_TABLE_LIMIT).reset_index(drop=True)
        self._class_total = int(total or len(self._class_preview_frame))
        self.class_table.rows = [ft.DataRow(cells=[
            ft.DataCell(ft.Text(str(row.get(col, "")))) for col in CLASS_COLUMNS
        ]) for row in self._class_preview_frame.to_dict("records")]
        self.class_hint.value = (
            f"Showing first {len(self._class_preview_frame)} of "
            f"{self._class_total or len(self._class_preview_frame)} genes; "
            "download includes all rows.")
        self.btn_class_download.disabled = not bool(self._class_run_id)

    def _load_run_summary_and_classification(self, run_id: str,
                                             *, total: int = 0) -> None:
        empty_summary = pd.DataFrame(
            columns=list(services_mcscanx.SUMMARY_COLUMNS))
        empty_class = pd.DataFrame(columns=list(CLASS_COLUMNS))
        if not run_id:
            self._set_summary("", empty_summary)
            self._set_classification("", empty_class, 0)
            return
        try:
            summary = services_mcscanx.load_mcscanx_summary(
                self.controller.root, run_id)
        except Exception:  # noqa: BLE001
            summary = empty_summary
        self._set_summary(run_id, summary)
        try:
            preview = services_mcscanx.load_mcscanx_classification_preview(
                self.controller.root, run_id, limit=CLASS_TABLE_LIMIT)
        except Exception:  # noqa: BLE001
            preview = empty_class
        self._set_classification(run_id, preview, total)

    async def _download_summary(self, _e):
        if not self._summary_run_id or self._summary_frame.empty:
            self.notify("No summary to download", error=True)
            return
        data = self._summary_frame.to_csv(
            sep="\t", index=False, encoding="utf-8",
            lineterminator="\n").encode("utf-8")
        try:
            path = await self._picker().save_file(
                dialog_title="Save duplicate_summary.tsv",
                file_name="duplicate_summary.tsv",
                file_type=ft.FilePickerFileType.CUSTOM,
                allowed_extensions=["tsv"],
                src_bytes=data,
            )
        except Exception as exc:  # noqa: BLE001
            self.notify(f"Export failed: {exc}", error=True)
            return
        if not path:
            return
        target = Path(path)
        try:
            if target.exists() and target.stat().st_size == 0:
                target.write_bytes(data)
            if not target.is_file():
                raise OSError(f"Exported file was not created: {target}")
        except Exception as exc:  # noqa: BLE001
            self.notify(f"Export failed: {exc}", error=True)
            return
        self.summary_hint.value = f"Exported: {target}"
        self.notify(f"Exported summary: {target.name}")
        self._update()

    async def _download_classification(self, _e):
        if not self._class_run_id or self._class_preview_frame.empty:
            self.notify("No gene classification to download", error=True)
            return
        try:
            target = await self._picker().get_directory_path()
        except Exception as exc:  # noqa: BLE001
            self.notify(f"Export failed: {exc}", error=True)
            return
        if not target:
            return
        try:
            dest = await asyncio.to_thread(
                services_mcscanx.export_mcscanx_classification,
                self.controller.root, self._class_run_id, target)
        except Exception as exc:  # noqa: BLE001
            self.notify(f"Export failed: {exc}", error=True)
            return
        self.class_hint.value = f"Exported: {dest}"
        self.notify(f"Exported gene classification: {Path(dest).name}")
        self._update()

    def refresh(self):
        has_project = bool(self.controller.has_project())
        mc_current = str(self.ident_mc.value or "")
        b1_current = str(self.ident_b1.value or "")
        kaks_current = str(self.kaks_run.value or "")
        query_current = str(self.query_run.value or "")
        root = str(getattr(self.controller, "root", "") or "")

        def load():
            rows = self.controller.mcscanx_genomes() if has_project else []
            recent: list[dict[str, Any]] = []
            b1_rows: list[dict[str, Any]] = []
            summary = pd.DataFrame(columns=list(services_mcscanx.SUMMARY_COLUMNS))
            preview = pd.DataFrame(columns=list(CLASS_COLUMNS))
            run_id = ""
            total = 0
            if has_project:
                try:
                    recent = list(self.controller.mcscanx_runs())
                except Exception:  # noqa: BLE001
                    recent = []
                try:
                    b1_rows = list(self.controller.b1_output_runs())
                except Exception:  # noqa: BLE001
                    b1_rows = []
                if recent:
                    run_id = str(recent[0].get("run_id") or "")
                    total = int(recent[0].get("n_genes") or 0)
                    try:
                        summary = services_mcscanx.load_mcscanx_summary(root, run_id)
                    except Exception:  # noqa: BLE001
                        summary = pd.DataFrame(columns=list(services_mcscanx.SUMMARY_COLUMNS))
                    try:
                        preview = services_mcscanx.load_mcscanx_classification_preview(
                            root, run_id, limit=CLASS_TABLE_LIMIT)
                    except Exception:  # noqa: BLE001
                        preview = pd.DataFrame(columns=list(CLASS_COLUMNS))
            return {
                "rows": rows, "recent": recent, "b1_rows": b1_rows,
                "summary": summary, "preview": preview, "run_id": run_id,
                "total": total,
            }

        def apply(data) -> None:
            self.genome_checks = []
            checkboxes = []
            for row in data["rows"]:
                cb = ft.Checkbox(
                    label=f"{row.get('genome_id')}  ({'ready' if row.get('prepared') else row.get('error')})",
                    value=bool(row.get("prepared")), disabled=not row.get("prepared"))
                self.genome_checks.append((str(row.get("genome_id")), cb)); checkboxes.append(cb)
            self.content.controls[3] = ft.Column(checkboxes, spacing=2)
            if has_project:
                recent = data["recent"]
                if recent:
                    self.output_dir.value = f"Output directory: {recent[0].get('dir') or ''}"
                    self._set_summary(data["run_id"], data["summary"])
                    self._set_classification(
                        data["run_id"], data["preview"], data["total"])
                else:
                    self._set_summary("", pd.DataFrame(
                        columns=list(services_mcscanx.SUMMARY_COLUMNS)))
                    self._set_classification("", pd.DataFrame(
                        columns=list(CLASS_COLUMNS)), 0)
            self._apply_identified_sources(
                data["recent"], data["b1_rows"],
                mc_current=mc_current, b1_current=b1_current,
                kaks_current=kaks_current, query_current=query_current)
            self._update()

        def on_error(exc: Exception) -> None:
            self.summary_hint.value = f"Refresh failed: {exc}"
            self._update()

        schedule_refresh(self, load, apply, on_error=on_error)

    # ---- Identified Genes: 数据来源 -----------------------------------
    def _refresh_identified_sources(self) -> None:
        """刷新 MCScanX run / B1 run下拉, 并重建 Family 下拉。"""
        mc_current = str(self.ident_mc.value or "")
        b1_current = str(self.ident_b1.value or "")
        kaks_current = str(self.kaks_run.value or "")
        query_current = str(self.query_run.value or "")
        runs: list[dict[str, Any]] = []
        b1_rows: list[dict[str, Any]] = []
        if self.controller.has_project():
            try:
                runs = list(self.controller.mcscanx_runs())
            except Exception:  # noqa: BLE001
                runs = []
            try:
                b1_rows = list(self.controller.b1_output_runs())
            except Exception:  # noqa: BLE001
                b1_rows = []
        self._apply_identified_sources(
            runs, b1_rows, mc_current=mc_current, b1_current=b1_current,
            kaks_current=kaks_current, query_current=query_current)

    def _apply_identified_sources(
        self, runs: list[dict[str, Any]], b1_rows: list[dict[str, Any]], *,
        mc_current: str, b1_current: str, kaks_current: str, query_current: str,
    ) -> None:
        self.ident_runs = runs
        self.ident_b1_rows = {str(row.get("run_id") or ""): row for row in b1_rows}

        mc_options: list[ft.DropdownOption] = []
        for row in runs:
            run_id = str(row.get("run_id") or "")
            label = run_id
            if row.get("legacy"):
                label += " (historical result)"
            if row.get("ok") is False:
                label += " (unavailable)"
            mc_options.append(ft.DropdownOption(key=run_id, text=label))
        self.ident_mc.options = mc_options
        keys = [str(opt.key) for opt in mc_options]
        self.ident_mc.value = mc_current if mc_current in keys else (keys[0] if keys else "")
        self.kaks_run.options = mc_options
        self.kaks_run.value = kaks_current if kaks_current in keys else (keys[0] if keys else "")
        self.query_run.options = mc_options
        self.query_run.value = query_current if query_current in keys else (keys[0] if keys else "")

        b1_options: list[ft.DropdownOption] = []
        for row in b1_rows:
            run_id = str(row.get("run_id") or "")
            families = ", ".join(row.get("families") or ())
            b1_options.append(ft.DropdownOption(
                key=run_id, text=run_id + (f"  [{families}]" if families else "")))
        self.ident_b1.options = b1_options
        keys = [str(opt.key) for opt in b1_options]
        self.ident_b1.value = b1_current if b1_current in keys else (keys[0] if keys else "")
        self._refresh_ident_families()

    def _ident_families(self, b1_run_id: str) -> list[str]:
        row = self.ident_b1_rows.get(str(b1_run_id or "")) or {}
        output_dir = str(row.get("output_dir") or "").strip()
        if not output_dir:
            return []
        filtered = Path(output_dir) / "filtered_candidates"
        try:
            if not filtered.is_dir():
                return []
            return sorted(p.name for p in filtered.iterdir() if p.is_dir())
        except OSError:
            return []

    def _refresh_ident_families(self) -> None:
        """按当前 B1 run的 filtered_candidates 子目录重建 Family 下拉。"""
        current = str(self.ident_family.value or "")
        families = self._ident_families(str(self.ident_b1.value or ""))
        self.ident_family.options = [ft.DropdownOption(key="", text="All families")] + [
            ft.DropdownOption(key=f, text=f) for f in families]
        self.ident_family.value = current if current in families else ""
        self._reset_family_kaks()
        if not self.ident_b1_rows:
            self.ident_hint.value = "No B1 output runs"
        elif not str(self.ident_b1.value or ""):
            self.ident_hint.value = ""
        elif not families:
            self.ident_hint.value = IDENT_NO_FAMILIES_HINT

    def _on_ident_source_changed(self) -> None:
        self._refresh_ident_families()
        self._update()

    # ---- Identified Genes: 分析 / 导出 ---------------------------------
    def _fill_ident_table(self, frame: pd.DataFrame) -> None:
        shown = frame.head(IDENT_TABLE_LIMIT)
        self.ident_table.rows = [ft.DataRow(cells=[
            ft.DataCell(ft.Text(str(row.get(col, "")))) for col in IDENT_COLUMNS
        ]) for _, row in shown.iterrows()]

    @staticmethod
    def _chart_image(fig) -> ft.Image:
        import matplotlib
        import matplotlib.pyplot as plt

        buf = io.BytesIO()
        with matplotlib.rc_context({
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
            "figure.facecolor": "white",
        }):
            fig.savefig(buf, format="png", dpi=100, bbox_inches="tight")
        plt.close(fig)
        src = "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode("ascii")
        return ft.Image(src=src, fit=ft.BoxFit.CONTAIN)

    def _render_ident_chart(self, frame: pd.DataFrame) -> None:
        try:
            from panvariome.gui import charts

            grouped = frame.groupby("Genome")["Class"].value_counts().unstack(fill_value=0)
            genomes = [str(g) for g in grouped.index]
            per_genome = [{label: int(row.get(label, 0)) for label in IDENT_CLASSES}
                          for _, row in grouped.iterrows()]
            fig = charts.duplicate_class_by_genome_figure(genomes, per_genome)
            image = self._chart_image(fig)
            self.ident_chart.src = image.src
            self.ident_chart.visible = True
            return ""
        except Exception as exc:  # noqa: BLE001
            self.ident_chart.visible = False
            return f"Chart generation failed: {exc}"

    async def _analyze_identified(self, _e):
        mc_id = str(self.ident_mc.value or "")
        b1_id = str(self.ident_b1.value or "")
        if not mc_id or not b1_id:
            self.ident_hint.value = "Select MCScanX run and B1 run first"
            self._update(); return
        family = str(self.ident_family.value or "") or None
        self.ident_hint.value = "Analyzing..."
        self._update()
        try:
            info = await asyncio.to_thread(
                self.controller.analyze_identified_genes, mc_id, b1_id, family)
        except Exception as exc:  # noqa: BLE001
            self.ident_hint.value = f"Analysis failed: {exc}"
            self._update(); return
        self._ident_frame = info["table"]
        self._ident_summary = info["summary"]
        self._fill_ident_table(info["table"])
        text = (f"{info['n_genes']} filtered genes; unclassified {info['n_missing']} ; "
                f"range: {', '.join(info['families'])}")
        if info.get("warnings"):
            text += "; " + "; ".join(info["warnings"])
        if len(info["table"]) > IDENT_TABLE_LIMIT:
            text += f"; table shows first {IDENT_TABLE_LIMIT} rows, export includes all"
        chart_error = self._render_ident_chart(info["table"])
        if chart_error:
            text += "; " + chart_error
        self.ident_hint.value = text
        self.btn_ident_export.disabled = info["table"].empty
        self._update()

    async def _export_identified(self, _e):
        if self._ident_frame.empty:
            self.ident_hint.value = "No results to export"
            self._update(); return
        try:
            target = await self._picker().get_directory_path()
        except Exception as exc:  # noqa: BLE001
            self.notify(f"Export failed: {exc}", error=True); return
        if not target:
            return
        try:
            table_path = Path(target) / "identified_gene_duplicates.tsv"
            self._ident_frame.to_csv(table_path, sep="\t", index=False,
                                     encoding="utf-8", lineterminator="\n")
            if not self._ident_summary.empty:
                self._ident_summary.to_csv(
                    Path(target) / "identified_gene_duplicate_summary.tsv",
                    sep="\t", index=False, encoding="utf-8", lineterminator="\n")
        except OSError as exc:
            self.notify(f"Export failed: {exc}", error=True); return
        self.ident_hint.value = f"Exported: {table_path}"
        self.notify(f"Exported Identified Genes: {Path(target).name}")
        self._update()

    async def _pick_gene_id_file(self, _e):
        try:
            files = await self._picker().pick_files(
                allow_multiple=False,
                allowed_extensions=[
                    "txt", "tsv", "csv", "list", "ids", "fa", "fasta",
                    "TXT", "TSV", "CSV", "LIST", "IDS", "FA", "FASTA",
                ])
        except Exception as exc:  # noqa: BLE001
            self.notify(f"Upload failed: {exc}", error=True)
            return
        paths = _file_paths(files)
        if not paths:
            return
        path = Path(paths[0])
        try:
            text = await asyncio.to_thread(
                path.read_text, encoding="utf-8-sig", errors="replace")
        except Exception as exc:  # noqa: BLE001
            self.gene_file_label.value = f"File read failed: {exc}"
            self.gene_query_hint.value = f"File read failed: {exc}"
            self._update()
            return
        ids = services_mcscanx.parse_mcscanx_gene_ids(text)
        self.gene_id_input.value = "\n".join(ids)
        if ids:
            self.gene_file_label.value = f"Loaded {len(ids)} IDs from {path.name}"
            self.gene_query_hint.value = (
                f"Loaded {len(ids)} gene IDs from {path.name}; click Query Genes.")
        else:
            self.gene_file_label.value = f"{path.name}: no gene IDs found"
            self.gene_query_hint.value = "No gene IDs found in selected file."
        self._update()

    def _fill_gene_query_tables(self, cls_frame: pd.DataFrame,
                                kaks_frame: pd.DataFrame) -> None:
        cls_rows = []
        for _, row in cls_frame.head(CLASS_TABLE_LIMIT).iterrows():
            cls_rows.append(ft.DataRow(cells=[
                ft.DataCell(ft.Text(str(row.get(col, "")))) for col in CLASS_COLUMNS
            ]))
        self.gene_class_table.rows = cls_rows
        kaks_rows = []
        for _, row in kaks_frame.head(KAKS_TABLE_LIMIT).iterrows():
            kaks_rows.append(ft.DataRow(cells=[
                ft.DataCell(ft.Text(str(row.get("Block_ID", "")))),
                ft.DataCell(ft.Text(str(row.get("Genome_A", "")))),
                ft.DataCell(ft.Text(str(row.get("Gene_A", "")))),
                ft.DataCell(ft.Text(str(row.get("Genome_B", "")))),
                ft.DataCell(ft.Text(str(row.get("Gene_B", "")))),
                ft.DataCell(ft.Text(self._format_kaks_value(row.get("Ka")))),
                ft.DataCell(ft.Text(self._format_kaks_value(row.get("Ks")))),
                ft.DataCell(ft.Text(self._format_kaks_value(row.get("Ka_Ks")))),
                ft.DataCell(ft.Text(str(row.get("Status", "")))),
            ]))
        self.gene_kaks_table.rows = kaks_rows

    async def _query_genes(self, _e):
        run_id = str(self.query_run.value or "")
        if not run_id:
            self.gene_query_hint.value = "Select a MCScanX run first"
            self._update()
            return
        ids = services_mcscanx.parse_mcscanx_gene_ids(
            str(self.gene_id_input.value or ""))
        if not ids:
            self.gene_query_hint.value = "Enter at least one gene ID"
            self._update()
            return
        source = str(self.query_source.value or "both")
        self.btn_gene_query.disabled = True
        self.gene_query_hint.value = f"Querying {len(ids)} gene IDs..."
        self._update()
        try:
            info = await asyncio.to_thread(
                self.controller.query_mcscanx_by_ids, run_id, ids, source=source)
        except Exception as exc:  # noqa: BLE001
            self.btn_gene_query.disabled = False
            self.gene_query_hint.value = f"Query failed: {exc}"
            self._update()
            return

        self._gene_query_info = dict(info or {})
        cls_info = dict(self._gene_query_info.get("classification") or {})
        kaks_info = dict(self._gene_query_info.get("kaks") or {})
        cls_frame = cls_info.get("table")
        if not isinstance(cls_frame, pd.DataFrame):
            cls_frame = pd.DataFrame(columns=list(CLASS_COLUMNS))
        kaks_frame = kaks_info.get("table")
        if not isinstance(kaks_frame, pd.DataFrame):
            kaks_frame = pd.DataFrame(columns=list(KAKS_TABLE_COLUMNS))
        self._gene_query_class_frame = cls_frame
        self._gene_query_kaks_frame = kaks_frame
        self._fill_gene_query_tables(cls_frame, kaks_frame)

        want_cls = source in ("classification", "both")
        want_kaks = source in ("kaks", "both")
        self.gene_class_container.visible = want_cls
        self.gene_kaks_container.visible = want_kaks
        lines = [f"Input: {self._gene_query_info.get('n_unique', len(ids))} unique IDs"]
        if want_cls:
            lines.append(
                f"Classification: {cls_info.get('n_rows', 0)} rows, "
                f"matched {len(cls_info.get('matched_ids') or [])}, "
                f"unmatched {len(cls_info.get('unmatched_ids') or [])}")
        if want_kaks:
            if not kaks_info.get("available", False):
                warn = "; ".join(kaks_info.get("warnings") or ["Ka/Ks not available"])
                lines.append(f"Ka/Ks: {warn}")
            else:
                lines.append(
                    f"Ka/Ks: {kaks_info.get('n_rows', 0)} pairs, "
                    f"matched {len(kaks_info.get('matched_ids') or [])}, "
                    f"unmatched {len(kaks_info.get('unmatched_ids') or [])}")
        unmatched = list(self._gene_query_info.get("unmatched_ids") or [])
        if unmatched:
            preview = ", ".join(unmatched[:10]) + (" ..." if len(unmatched) > 10 else "")
            lines.append(f"Unmatched IDs: {preview}")
        if (len(cls_frame) > CLASS_TABLE_LIMIT
                or len(kaks_frame) > KAKS_TABLE_LIMIT):
            lines.append(
                f"Table preview shows first {CLASS_TABLE_LIMIT}/"
                f"{KAKS_TABLE_LIMIT} rows; export includes all.")
        self.gene_query_hint.value = "\n".join(lines)
        self.btn_gene_export.disabled = bool(cls_frame.empty and kaks_frame.empty)
        self.btn_gene_query.disabled = False
        self._update()

    async def _export_gene_query(self, _e):
        cls_frame = self._gene_query_class_frame
        kaks_frame = self._gene_query_kaks_frame
        if cls_frame.empty and kaks_frame.empty:
            self.notify("No gene query results to export", error=True)
            return
        try:
            target = await self._picker().get_directory_path()
        except Exception as exc:  # noqa: BLE001
            self.notify(f"Export failed: {exc}", error=True)
            return
        if not target:
            return
        try:
            target_path = Path(target)
            source = str(self._gene_query_info.get("source")
                         or self.query_source.value or "both")
            written: list[str] = []
            if source in ("classification", "both") and not cls_frame.empty:
                path = target_path / "gene_query_classification.tsv"
                cols = [c for c in services_mcscanx.CLASSIFICATION_COLUMNS
                        if c in cls_frame.columns]
                cls_frame.loc[:, cols].to_csv(
                    path, sep="\t", index=False, encoding="utf-8",
                    lineterminator="\n")
                written.append(str(path))
            if source in ("kaks", "both") and not kaks_frame.empty:
                path = target_path / "gene_query_kaks.tsv"
                cols = list(services_mcscanx.KAKS_EXPORT_COLUMNS)
                if "Matched_Side" in kaks_frame.columns:
                    cols.append("Matched_Side")
                cols = [c for c in cols if c in kaks_frame.columns]
                kaks_frame.loc[:, cols].to_csv(
                    path, sep="\t", index=False, encoding="utf-8",
                    lineterminator="\n")
                written.append(str(path))
            cls_info = dict(self._gene_query_info.get("classification") or {})
            kaks_info = dict(self._gene_query_info.get("kaks") or {})
            summary = [{
                "Run_ID": self._gene_query_info.get("run_id", ""),
                "Source": source,
                "Input_IDs": self._gene_query_info.get("n_unique", 0),
                "Classification_Rows": (len(cls_frame)
                                        if source in ("classification", "both") else 0),
                "Classification_Matched_IDs": len(cls_info.get("matched_ids") or []),
                "Classification_Unmatched_IDs": len(cls_info.get("unmatched_ids") or []),
                "KaKs_Available": bool(kaks_info.get("available", False)),
                "KaKs_Rows": len(kaks_frame) if source in ("kaks", "both") else 0,
                "KaKs_Matched_IDs": len(kaks_info.get("matched_ids") or []),
                "KaKs_Unmatched_IDs": len(kaks_info.get("unmatched_ids") or []),
                "Unmatched_IDs": ",".join(
                    self._gene_query_info.get("unmatched_ids") or []),
                "Warnings": " | ".join(self._gene_query_info.get("warnings") or []),
            }]
            summary_path = target_path / "gene_query_summary.tsv"
            pd.DataFrame(summary).to_csv(
                summary_path, sep="\t", index=False, encoding="utf-8",
                lineterminator="\n")
            written.append(str(summary_path))
        except OSError as exc:
            self.notify(f"Export failed: {exc}", error=True)
            return
        self.gene_query_hint.value = f"Exported: {', '.join(written)}"
        self.notify(f"Exported gene query results: {Path(target).name}")
        self._update()

    def _reset_family_kaks(self) -> None:
        self._family_kaks_frame = pd.DataFrame(
            columns=list(services_mcscanx.FAMILY_KAKS_COLUMNS))
        self._family_kaks_info = {}
        self.family_kaks_table.rows = []
        self.family_kaks_hint.value = (
            "Select a specific family above, then compute Ka/Ks for collinear pairs "
            "whose both genes belong to that family.")
        self.btn_family_kaks_export.disabled = True
        ready = bool(str(self.ident_mc.value or "")
                     and str(self.ident_b1.value or "")
                     and str(self.ident_family.value or ""))
        self.btn_family_kaks.disabled = not ready

    def _fill_family_kaks_table(self, frame: pd.DataFrame) -> None:
        shown = frame.head(KAKS_TABLE_LIMIT)
        rows = []
        for _, row in shown.iterrows():
            rows.append(ft.DataRow(cells=[
                ft.DataCell(ft.Text(str(row.get("Family", "")))),
                ft.DataCell(ft.Text(str(row.get("Block_ID", "")))),
                ft.DataCell(ft.Text(str(row.get("Genome_A", "")))),
                ft.DataCell(ft.Text(str(row.get("Gene_A", "")))),
                ft.DataCell(ft.Text(str(row.get("Genome_B", "")))),
                ft.DataCell(ft.Text(str(row.get("Gene_B", "")))),
                ft.DataCell(ft.Text(self._format_kaks_value(row.get("Ka")))),
                ft.DataCell(ft.Text(self._format_kaks_value(row.get("Ks")))),
                ft.DataCell(ft.Text(self._format_kaks_value(row.get("Ka_Ks")))),
                ft.DataCell(ft.Text(str(row.get("Status", "")))),
            ]))
        self.family_kaks_table.rows = rows

    async def _compute_family_kaks(self, _e):
        mc_id = str(self.ident_mc.value or "")
        b1_id = str(self.ident_b1.value or "")
        family = str(self.ident_family.value or "")
        if not mc_id or not b1_id:
            self.family_kaks_hint.value = "Select MCScanX run and B1 run first"
            self._update()
            return
        if not family:
            self.family_kaks_hint.value = (
                "Select a specific family first; All families is not supported for family Ka/Ks")
            self._update()
            return
        self.btn_family_kaks.disabled = True
        self.family_kaks_hint.value = f"Computing family Ka/Ks for {family}..."
        self._update()
        loop = asyncio.get_running_loop()

        def on_progress(done: int, total: int) -> None:
            def apply() -> None:
                self.family_kaks_hint.value = (
                    f"Computing family Ka/Ks ({family})... {done:,} / {total:,} pairs")
                self._update()
            try:
                loop.call_soon_threadsafe(apply)
            except RuntimeError:
                pass

        try:
            info = await asyncio.to_thread(
                self.controller.query_family_collinear_kaks,
                mc_id, b1_id, family, progress=on_progress,
                force=bool(self.family_kaks_force.value))
        except Exception as exc:  # noqa: BLE001
            self.btn_family_kaks.disabled = False
            self.family_kaks_hint.value = f"Family Ka/Ks failed: {exc}"
            self._update()
            return
        self._family_kaks_info = dict(info or {})
        frame = self._family_kaks_info.get("table")
        if not isinstance(frame, pd.DataFrame):
            frame = pd.DataFrame(columns=list(services_mcscanx.FAMILY_KAKS_COLUMNS))
        self._family_kaks_frame = frame
        self._fill_family_kaks_table(frame)
        family_from_cache = bool(self._family_kaks_info.get("from_cache"))
        family_prefix = (
            "Loaded cached whole-run Ka/Ks and filtered family pairs"
            if family_from_cache else "Computed whole-run Ka/Ks and filtered family pairs"
        )
        parts = [
            f"{family_prefix}; Family {family}: "
            f"{int(self._family_kaks_info.get('n_computed') or 0):,} / "
            f"{int(self._family_kaks_info.get('n_pairs_family_raw') or 0):,} "
            f"family collinear pairs (unique pairs: "
            f"{int(self._family_kaks_info.get('n_pairs_family_unique') or 0):,})"
        ]
        if self._family_kaks_info.get("n_family_members"):
            parts.append(f"family members: {int(self._family_kaks_info['n_family_members']):,}")
        if self._family_kaks_info.get("n_saturated"):
            parts.append(f"saturated: {int(self._family_kaks_info['n_saturated']):,}")
        if self._family_kaks_info.get("n_failed"):
            parts.append(f"failed: {int(self._family_kaks_info['n_failed']):,}")
        if self._family_kaks_info.get("n_skipped_missing_cds"):
            parts.append(f"skipped without CDS: {int(self._family_kaks_info['n_skipped_missing_cds']):,}")
        if self._family_kaks_info.get("n_skipped_missing_map"):
            parts.append(f"skipped without mapping: {int(self._family_kaks_info['n_skipped_missing_map']):,}")
        if self._family_kaks_info.get("self_cache_genomes_hit"):
            parts.append("self cache hit: " + ", ".join(self._family_kaks_info["self_cache_genomes_hit"]))
        if self._family_kaks_info.get("self_cache_genomes_miss"):
            parts.append("self cache computed: " + ", ".join(self._family_kaks_info["self_cache_genomes_miss"]))
        if self._family_kaks_info.get("cds_genomes"):
            parts.append("CDS genomes: " + ", ".join(self._family_kaks_info["cds_genomes"]))
        if self._family_kaks_info.get("missing_cds_genomes"):
            parts.append("missing CDS: " + ", ".join(self._family_kaks_info["missing_cds_genomes"]))
        for warning in self._family_kaks_info.get("warnings") or []:
            parts.append(str(warning))
        if len(frame) > KAKS_TABLE_LIMIT:
            parts.append(f"table shows first {KAKS_TABLE_LIMIT} rows, export includes all")
        self.family_kaks_hint.value = "; ".join(parts)
        self.btn_family_kaks_export.disabled = frame.empty
        self.btn_family_kaks.disabled = False
        self._update()

    async def _export_family_kaks(self, _e):
        if self._family_kaks_frame.empty:
            self.family_kaks_hint.value = "No family Ka/Ks results to export"
            self._update()
            return
        try:
            target = await self._picker().get_directory_path()
        except Exception as exc:  # noqa: BLE001
            self.notify(f"Export failed: {exc}", error=True)
            return
        if not target:
            return
        try:
            table_path = Path(target) / "family_collinear_kaks.tsv"
            self._family_kaks_frame.to_csv(
                table_path, sep="\t", index=False, encoding="utf-8", lineterminator="\n")
            summary_keys = (
                "run_id", "b1_run_id", "family", "method", "n_family_members",
                "n_family_genomes", "n_run_genomes_overlap", "n_pairs_mcscanx",
                "n_pairs_family_raw", "n_pairs_family_unique", "n_computed",
                "n_saturated", "n_failed", "n_skipped_missing_cds",
                "n_skipped_missing_map", "n_members_without_mcscanx",
            )
            summary = {
                str(k): (
                    ",".join(self._family_kaks_info.get(k) or [])
                    if k in ("cds_genomes", "missing_cds_genomes")
                    else self._family_kaks_info.get(k, "")
                )
                for k in summary_keys
            }
            summary["cds_genomes"] = ",".join(self._family_kaks_info.get("cds_genomes") or [])
            summary["missing_cds_genomes"] = ",".join(
                self._family_kaks_info.get("missing_cds_genomes") or [])
            pd.DataFrame([summary]).to_csv(
                Path(target) / "family_collinear_kaks_summary.tsv",
                sep="\t", index=False, encoding="utf-8", lineterminator="\n")
        except OSError as exc:
            self.notify(f"Export failed: {exc}", error=True)
            return
        self.family_kaks_hint.value = f"Exported: {table_path}"
        self.notify(f"Exported Family Ka/Ks: {Path(target).name}")
        self._update()

    @staticmethod
    def _format_kaks_value(value: Any) -> str:
        try:
            if value is None or pd.isna(value):
                return ""
            return f"{float(value):.4f}"
        except (TypeError, ValueError):
            return str(value or "")

    def _fill_kaks_table(self, frame: pd.DataFrame) -> None:
        shown = frame.head(KAKS_TABLE_LIMIT)
        rows = []
        for _, row in shown.iterrows():
            rows.append(ft.DataRow(cells=[
                ft.DataCell(ft.Text(str(row.get("Block_ID", "")))),
                ft.DataCell(ft.Text(str(row.get("Genome_A", "")))),
                ft.DataCell(ft.Text(str(row.get("Gene_A", "")))),
                ft.DataCell(ft.Text(str(row.get("Genome_B", "")))),
                ft.DataCell(ft.Text(str(row.get("Gene_B", "")))),
                ft.DataCell(ft.Text(self._format_kaks_value(row.get("Ka")))),
                ft.DataCell(ft.Text(self._format_kaks_value(row.get("Ks")))),
                ft.DataCell(ft.Text(self._format_kaks_value(row.get("Ka_Ks")))),
                ft.DataCell(ft.Text(str(row.get("Status", "")))),
            ]))
        self.kaks_table.rows = rows

    async def _compute_kaks(self, _e):
        run_id = str(self.kaks_run.value or "")
        if not run_id:
            self.kaks_hint.value = "Select a MCScanX run first"
            self._update()
            return
        self.btn_kaks.disabled = True
        self.kaks_hint.value = "Computing Ka/Ks for collinear gene pairs..."
        self._update()
        loop = asyncio.get_running_loop()

        def on_progress(done: int, total: int) -> None:
            def apply() -> None:
                self.kaks_hint.value = f"Computing Ka/Ks... {done:,} / {total:,} collinear pairs"
                self._update()
            try:
                loop.call_soon_threadsafe(apply)
            except RuntimeError:
                pass

        try:
            info = await asyncio.to_thread(
                self.controller.compute_mcscanx_kaks, run_id,
                progress=on_progress, force=bool(self.kaks_force.value))
        except Exception as exc:  # noqa: BLE001
            self.btn_kaks.disabled = False
            self.kaks_hint.value = f"Ka/Ks failed: {exc}"
            self._update()
            return
        self._kaks_info = dict(info or {})
        frame = self._kaks_info.get("table")
        if not isinstance(frame, pd.DataFrame):
            frame = pd.DataFrame(columns=list(services_mcscanx.KAKS_EXPORT_COLUMNS))
        self._kaks_frame = frame
        self._fill_kaks_table(frame)
        from_cache = bool(self._kaks_info.get("from_cache"))
        prefix = (
            f"Loaded cached Ka/Ks from {self._kaks_info.get('cache_created_at') or 'previous run'}"
            if from_cache else "Computed and cached Ka/Ks"
        )
        parts = [
            f"{prefix}; "
            f"{int(self._kaks_info.get('n_computed') or 0):,} / "
            f"{int(self._kaks_info.get('n_pairs_total') or 0):,} collinear pairs "
            f"({self._kaks_info.get('method') or 'NG86'})"
        ]
        if self._kaks_info.get("n_skipped_missing_cds"):
            parts.append(f"skipped {int(self._kaks_info['n_skipped_missing_cds']):,} pairs without CDS")
        if self._kaks_info.get("n_failed"):
            parts.append(f"{int(self._kaks_info['n_failed']):,} failed")
        if self._kaks_info.get("self_cache_genomes_hit"):
            parts.append("self cache hit: " + ", ".join(self._kaks_info["self_cache_genomes_hit"]))
        if self._kaks_info.get("self_cache_genomes_miss"):
            parts.append("self cache computed: " + ", ".join(self._kaks_info["self_cache_genomes_miss"]))
        if self._kaks_info.get("cds_genomes"):
            parts.append("CDS genomes: " + ", ".join(self._kaks_info["cds_genomes"]))
        if self._kaks_info.get("missing_cds_genomes"):
            parts.append("missing CDS: " + ", ".join(self._kaks_info["missing_cds_genomes"]))
        for warning in self._kaks_info.get("warnings") or []:
            parts.append(str(warning))
        if len(frame) > KAKS_TABLE_LIMIT:
            parts.append(f"table shows first {KAKS_TABLE_LIMIT} rows, export includes all")
        self.kaks_hint.value = "; ".join(parts)
        self.btn_kaks_export.disabled = frame.empty
        self.btn_kaks.disabled = False
        self._update()

    async def _export_kaks(self, _e):
        if self._kaks_frame.empty:
            self.kaks_hint.value = "No Ka/Ks results to export"
            self._update()
            return
        try:
            target = await self._picker().get_directory_path()
        except Exception as exc:  # noqa: BLE001
            self.notify(f"Export failed: {exc}", error=True)
            return
        if not target:
            return
        try:
            table_path = Path(target) / "collinear_gene_kaks.tsv"
            self._kaks_frame.to_csv(table_path, sep="\t", index=False,
                                    encoding="utf-8", lineterminator="\n")
            summary = {
                "run_id": self._kaks_info.get("run_id", ""),
                "method": self._kaks_info.get("method", "NG86"),
                "n_pairs_total": self._kaks_info.get("n_pairs_total", 0),
                "n_computed": self._kaks_info.get("n_computed", 0),
                "n_skipped_missing_cds": self._kaks_info.get("n_skipped_missing_cds", 0),
                "n_failed": self._kaks_info.get("n_failed", 0),
                "cds_genomes": ",".join(self._kaks_info.get("cds_genomes") or []),
                "missing_cds_genomes": ",".join(self._kaks_info.get("missing_cds_genomes") or []),
            }
            pd.DataFrame([summary]).to_csv(
                Path(target) / "collinear_gene_kaks_summary.tsv",
                sep="\t", index=False, encoding="utf-8", lineterminator="\n")
        except OSError as exc:
            self.notify(f"Export failed: {exc}", error=True)
            return
        self.kaks_hint.value = f"Exported: {table_path}"
        self.notify(f"Exported Ka/Ks results: {Path(target).name}")
        self._update()

    async def _open_output_dir(self, _e):
        path = str(self.output_dir.value or "").replace("Output directory: ", "", 1).strip()
        if not path or path == "Not run":
            self.notify("Run MCScanX first or open an existing project", error=True)
            return
        page = self._attached_page()
        if page is None:
            self.notify("UI is not ready", error=True)
            return
        try:
            launcher = ft.UrlLauncher()
            page.services.append(launcher)
            await launcher.launch_url(Path(path).resolve().as_uri())
        except Exception as exc:  # noqa: BLE001
            self.notify(f"Failed to open output directory: {exc}", error=True)

    async def _run(self, _e):
        ids = [gid for gid, cb in self.genome_checks if cb.value]
        if not ids:
            self.status.value = "Select at least one prepared genome"; self._update(); return
        class Ctx:
            def __init__(self): self.cancelled = False; self.messages=[]
            def note(self, text): self.messages.append(text)
            def step(self, done, total, text=""): pass
            def check(self): pass
        ctx = Ctx()
        self.status.value = "MCScanX running..."; self._update()
        try:
            result = await asyncio.to_thread(
                services_mcscanx.run_mcscanx_task, ctx, root=self.controller.root,
                genome_ids=ids, params={"min_block": int(self.min_block.value or 5),
                                        "threads": int(self.threads.value or 4),
                                        "cross_genome": bool(self.cross.value)},
                reuse_cache=bool(self.reuse_cache.value),
                reuse_run=bool(self.reuse_run.value))
        except Exception as exc:  # noqa: BLE001
            self.status.value = f"Failed: {exc}"; self._update(); return
        output_dir = str(result.get("output_dir") or result.get("dir") or "")
        if output_dir:
            self.output_dir.value = f"Output directory: {output_dir}"
        self.status.value = f"Done: {result.get('n_genes', 0)} genes, {result.get('n_blocks', 0)} blocks"
        if result.get("reused_run"):
            self.status.value += "; reused existing project results"
        messages = list(ctx.messages[-50:])
        if "cached_genomes" in result:
            cached_n = len(result.get("cached_genomes") or [])
            computed_n = len(result.get("computed_genomes") or [])
            cached_label = "1 genome" if cached_n == 1 else f"{cached_n} genomes"
            computed_label = "1 genome" if computed_n == 1 else f"{computed_n} genomes"
            cache_text = f"Reused {cached_label}, computed {computed_label}"
            self.status.value += "; " + cache_text
            messages.append(cache_text)
        self.log.value = "\n".join(messages)
        run_id = str(result.get("run_id") or "")
        summary_rows = list(result.get("by_genome") or [])
        if summary_rows:
            summary_frame = pd.DataFrame(summary_rows).reindex(
                columns=list(services_mcscanx.SUMMARY_COLUMNS)).fillna(0)
        else:
            summary_frame = pd.DataFrame(
                columns=list(services_mcscanx.SUMMARY_COLUMNS))
        self._set_summary(run_id, summary_frame)
        if run_id:
            try:
                preview = await asyncio.to_thread(
                    services_mcscanx.load_mcscanx_classification_preview,
                    self.controller.root, run_id, limit=CLASS_TABLE_LIMIT)
            except Exception:  # noqa: BLE001
                preview = pd.DataFrame(columns=list(CLASS_COLUMNS))
        else:
            preview = pd.DataFrame(columns=list(CLASS_COLUMNS))
        self._set_classification(
            run_id, preview, int(result.get("n_genes") or 0))
        self._refresh_identified_sources()
        self._update()


class ProjectView(ft.Container):
    def __init__(self, controller: ProjectController, notify) -> None:
        super().__init__(expand=True, padding=12)
        self.controller = controller
        self.notify = notify
        self.project_label = ft.Text("No project open", selectable=True)
        self.summary = ft.Text("")
        self.table = ft.DataTable(columns=[ft.DataColumn(ft.Text(c)) for c in
            ("Genome_ID", "Input kind", "DNA", "Protein", "CDS", "GFF3",
             "Validation", "Preparation", "Error")], rows=[])
        self.project_id = ft.TextField(label="Project ID", value="panvariome_project", width=220)
        self.project_name = ft.TextField(label="Project name", width=220)
        self.project_root = ft.TextField(label="Project directory", read_only=True)
        self.message = ft.Text("")
        self._pickers: list[ft.FilePicker] = []
        self.content = ft.Column([
            ft.Text("Project Overview", size=24, weight=ft.FontWeight.BOLD),
            ft.Text("Create/open a MultiGenomeProject; Genome and Preparation share the same project.json."),
            ft.Row([ft.FilledButton("Open project", on_click=self._open),
                    ft.OutlinedButton("Create project", on_click=self._create)], wrap=True),
            ft.Row([self.project_id, self.project_name], wrap=True),
            ft.Row([self.project_root, ft.OutlinedButton("Select directory", on_click=self._pick_root)], wrap=True),
            self.project_label, self.summary, self.message,
            ft.Container(
                height=260,
                content=ft.Column(
                    [ft.Row([self.table], scroll=ft.ScrollMode.ALWAYS)],
                    scroll=ft.ScrollMode.ALWAYS, spacing=0)),
        ], scroll=ft.ScrollMode.AUTO, spacing=10)

    def _picker(self):
        fp = ft.FilePicker()
        self._pickers.append(fp)
        self.page.services.append(fp)
        return fp

    async def _pick_root(self, _e):
        fp = self._picker(); path = await fp.get_directory_path()
        if path: self.project_root.value = path
        self.page.update()

    def refresh(self):
        def load():
            if not self.controller.has_project():
                return None
            return self.controller.snapshot()

        def apply(vm) -> None:
            if vm is None:
                self.project_label.value = "No project open"
                self.summary.value = ""
                self.table.rows = []
                safe_update(self, self)
                return
            self.project_label.value = f"{vm.project_id} · {vm.root}"
            self.summary.value = f"Genomes: {vm.n_genomes} · warnings: {len(vm.warnings)}"
            self.table.rows = [ft.DataRow(cells=[ft.DataCell(ft.Text(str(v))) for v in row])
                               for row in vm.table_rows()]
            safe_update(self, self)

        def on_error(exc: Exception) -> None:
            self.message.value = f"Refresh failed: {exc}"
            safe_update(self, self.message)

        schedule_refresh(self, load, apply, on_error=on_error)

    async def _open(self, _e):
        path = self.project_root.value.strip()
        if not path:
            self.message.value = "Select a project directory first"; self.page.update(); return
        try:
            self.controller.open_project(path); self.message.value = "Opened"
            self.refresh()
        except Exception as exc:  # noqa: BLE001
            self.message.value = f"Open failed: {exc}"; self.page.update()

    async def _create(self, _e):
        path = self.project_root.value.strip()
        if not path:
            self.message.value = "Select a project directory first"; self.page.update(); return
        try:
            self.controller.create_project(self.project_id.value.strip() or "panvariome_project",
                                           path, self.project_name.value.strip())
            self.message.value = "Created"; self.refresh()
        except Exception as exc:  # noqa: BLE001
            self.message.value = f"Create failed: {exc}"; self.page.update()


class PreparationView(ft.Container):
    def __init__(self, controller: ProjectController, notify) -> None:
        super().__init__(expand=True, padding=12)
        self.controller = controller
        self.notify = notify
        self.checks: list[tuple[str, ft.Checkbox]] = []
        self.list_column = ft.Column()
        self.force = ft.Checkbox(label="Force rebuild prepared outputs", value=False)
        self.status = ft.Text("Ready")
        self.log = ft.TextField(multiline=True, min_lines=4, max_lines=10, read_only=True)
        self.content = ft.Column([
            ft.Text("Genome Preparation", size=24, weight=ft.FontWeight.BOLD),
            ft.Text("Normalize raw DNA/Protein/GFF into proteins.fasta, gene_protein_map.tsv, etc.; SyRI does not require Preparation."),
            ft.Row([ft.FilledButton("Run Preparation", on_click=self._run),
                    ft.OutlinedButton("Refresh", on_click=lambda _e: self.refresh()), self.force], wrap=True),
            self.status, self.list_column, self.log,
        ], scroll=ft.ScrollMode.AUTO, spacing=10)

    def refresh(self):
        def load():
            if not self.controller.has_project():
                return None
            return self.controller.snapshot()

        def apply(vm) -> None:
            self.checks = []
            if vm is None:
                self.list_column.controls = [ft.Text("Open a project first")]
                safe_update(self, self.list_column)
                return
            rows = []
            for row in vm.genomes:
                ok = row.input_validation in ("valid", "prepared") and not row.error
                cb = ft.Checkbox(label=f"{row.genome_id} · {row.input_validation} · {row.preparation}",
                                 value=ok, disabled=not ok)
                self.checks.append((row.genome_id, cb)); rows.append(cb)
            self.list_column.controls = rows or [ft.Text("No genomes")]
            safe_update(self, self.list_column)

        def on_error(exc: Exception) -> None:
            self.status.value = f"Refresh failed: {exc}"
            safe_update(self, self.status)

        schedule_refresh(self, load, apply, on_error=on_error)

    async def _run(self, _e):
        ids = [gid for gid, cb in self.checks if cb.value]
        if not ids:
            self.status.value = "No genomes to prepare"; self.page.update(); return
        self.status.value = "Preparation running..."; self.page.update()
        try:
            result = await asyncio.to_thread(self.controller.prepare, ids, force=bool(self.force.value))
            self.status.value = f"Done: {result.get('ok', False)}"
            self.log.value = str(result.get("summary") or result)[:3000]
        except Exception as exc:  # noqa: BLE001
            self.status.value = f"Failed: {exc}"
        self.refresh()


class ResultsView(ft.Container):
    def __init__(self, controller: ProjectController, notify) -> None:
        super().__init__(expand=True, padding=12)
        self.controller = controller
        self.notify = notify
        self._pickers: list[ft.FilePicker] = []
        self.table = ft.DataTable(columns=[ft.DataColumn(ft.Text("Info"))], rows=[])
        self.status = ft.Text("")
        self.qc_runs: list[dict[str, Any]] = []
        self._qc_run_by_key: dict[str, dict[str, Any]] = {}
        self._qc_method = ""
        self.qc_lengths: dict[str, list[int]] = {}
        self.qc_run_id = ""
        self.qc_family = ""
        self.qc_mode = ft.Dropdown(
            label="Display mode", width=190, value="single",
            options=[
                ft.DropdownOption(key="single", text="Single family"),
                ft.DropdownOption(key="multi", text="Multi-family (heatmap)"),
            ],
            on_select=lambda _e: self._on_qc_mode_changed())
        self.qc_run = ft.Dropdown(label="Run (B1/B2)", width=420)
        self.qc_family = ft.Dropdown(label="Family / Model", width=280)
        self.qc_min = ft.TextField(label="Min Length", value="1", width=120)
        self.qc_max = ft.TextField(label="Max Length", value="10000", width=120)
        self.qc_summary = ft.Text("")
        self.qc_chart = ft.Image(src=EMPTY_IMAGE_SRC, width=900, height=360, fit=ft.BoxFit.CONTAIN, visible=False)
        self.qc_table = ft.DataTable(columns=[ft.DataColumn(ft.Text(c)) for c in
            ("Genome", "Original", "Retained", "Removed", "Min", "Max")], rows=[])
        self.qc_status = ft.Text("")
        self.qc_count_chart = ft.Image(
            src=EMPTY_IMAGE_SRC, width=900, height=320,
            fit=ft.BoxFit.CONTAIN, visible=False)
        self._qc_counts: dict[str, int] = {}
        self._qc_table_rows: list[list[Any]] = []
        self.btn_qc_chart_svg = ft.TextButton(
            "Export SVG", on_click=self._export_qc_chart_svg, disabled=True)
        self.btn_qc_chart_pdf = ft.TextButton(
            "Export PDF", on_click=self._export_qc_chart_pdf, disabled=True)
        self.btn_qc_chart_csv = ft.TextButton(
            "Export Data CSV", on_click=self._export_qc_chart_csv, disabled=True)
        self.btn_qc_count_svg = ft.TextButton(
            "Export SVG", on_click=self._export_qc_count_svg, disabled=True)
        self.btn_qc_count_pdf = ft.TextButton(
            "Export PDF", on_click=self._export_qc_count_pdf, disabled=True)
        self.btn_qc_count_csv = ft.TextButton(
            "Export Data CSV", on_click=self._export_qc_count_csv, disabled=True)
        self.btn_qc_table_csv = ft.TextButton(
            "Export Table CSV", on_click=self._export_qc_table_csv, disabled=True)
        self.btn_qc_export_filtered = ft.OutlinedButton(
            "Export Filtered", on_click=self._export_qc_filtered)
        # ---- Multi-family mode ----
        self._qc_family_items: list[tuple[str, str]] = []
        self._qc_family_boxes: dict[str, ft.Checkbox] = {}
        self._qc_multi_family_column = ft.Column(spacing=2)
        self._qc_multi_family_container = ft.Container(
            height=150,
            content=ft.Column([self._qc_multi_family_column],
                              scroll=ft.ScrollMode.ALWAYS))
        self.qc_show_reference = ft.Checkbox(
            label="Show reference counts", value=True,
            on_change=lambda _e: self._on_qc_reference_toggled())
        self.qc_heatmap = ft.Image(
            src=EMPTY_IMAGE_SRC, width=900, height=420,
            fit=ft.BoxFit.CONTAIN, visible=False)
        self.btn_qc_heatmap_svg = ft.TextButton(
            "Export SVG", on_click=self._export_qc_heatmap_svg, disabled=True)
        self.btn_qc_heatmap_pdf = ft.TextButton(
            "Export PDF", on_click=self._export_qc_heatmap_pdf, disabled=True)
        self.btn_qc_heatmap_csv = ft.TextButton(
            "Export Data CSV", on_click=self._export_qc_heatmap_csv, disabled=True)
        self._qc_multi_lengths: dict[str, dict[str, list[int]]] = {}
        self._qc_reference_counts: dict[str, int] = {}
        self._qc_multi_counts: dict[str, dict[str, int]] = {}
        self._qc_multi_export: dict[str, Any] = {}
        self.qc_ev_high = ft.Checkbox(label="high_confidence", value=True)
        self.qc_ev_partial = ft.Checkbox(label="partial_domain", value=True)
        self.qc_ev_low = ft.Checkbox(label="low_confidence", value=True)
        self._qc_evidence_row = ft.Row([
            ft.Text("B2 evidence levels:"), self.qc_ev_high, self.qc_ev_partial,
            self.qc_ev_low,
        ], wrap=True, visible=False)
        self.qc_run.on_select = lambda _e: self._on_qc_run_changed()
        self.qc_family.on_select = lambda _e: self._on_qc_family_changed()
        self.qc_ev_high.on_change = lambda _e: self._on_qc_evidence_changed()
        self.qc_ev_partial.on_change = lambda _e: self._on_qc_evidence_changed()
        self.qc_ev_low.on_change = lambda _e: self._on_qc_evidence_changed()
        # ---- Integrate B1 + B2 Results (above Family QC) ----
        self._integ_b1_by_key: dict[str, dict[str, Any]] = {}
        self._integ_b2_by_key: dict[str, dict[str, Any]] = {}
        self.integ_b1_run = ft.Dropdown(label="B1 Run", width=360)
        self.integ_b1_family = ft.Dropdown(
            label="B1 Family", width=240,
            options=[ft.DropdownOption(key="", text="All families")], value="")
        self.integ_b2_run = ft.Dropdown(label="B2 Run", width=360)
        self.integ_b2_model = ft.Dropdown(
            label="B2 Model", width=280,
            options=[ft.DropdownOption(key="", text="All models")], value="")
        self.integ_operation = ft.Dropdown(
            label="Combine mode", width=270,
            options=[
                ft.DropdownOption(key="intersection", text="Intersection (B1 AND B2)"),
                ft.DropdownOption(key="union", text="Union (B1 OR B2)"),
            ], value="intersection")
        self.integ_ev_high = ft.Checkbox(label="high_confidence", value=True)
        self.integ_ev_partial = ft.Checkbox(label="partial_domain", value=True)
        self.integ_ev_low = ft.Checkbox(label="low_confidence", value=True)
        self.integ_genome_status = ft.Text("")
        self.integ_status = ft.Text("")
        self.integ_hint = ft.Text(
            "Select B1/B2 runs, optional family/model (All supported), review genome "
            "consistency, then integrate. Integration only combines candidate sets; "
            "length QC remains in Family QC.", selectable=True)
        self.btn_integ_check = ft.OutlinedButton(
            "Check Genome Consistency", on_click=self._on_integ_check)
        self.btn_integ_run = ft.FilledButton(
            "Integrate B1 + B2", on_click=self._integrate_results)
        self.integ_b1_run.on_select = lambda _e: self._on_integ_b1_run_changed()
        self.integ_b2_run.on_select = lambda _e: self._on_integ_b2_run_changed()
        self.integ_b1_family.on_select = lambda _e: self._on_integ_selection_changed()
        self.integ_b2_model.on_select = lambda _e: self._on_integ_selection_changed()
        self.integ_operation.on_select = lambda _e: self._on_integ_selection_changed()
        self.integ_ev_high.on_change = lambda _e: self._on_integ_selection_changed()
        self.integ_ev_partial.on_change = lambda _e: self._on_integ_selection_changed()
        self.integ_ev_low.on_change = lambda _e: self._on_integ_selection_changed()
        self.integrate_expander = ft.ExpansionTile(
            title="Integrate B1 + B2 Results",
            controls=[ft.Column([
                ft.Row([self.integ_b1_run, self.integ_b1_family], wrap=True),
                ft.Row([self.integ_b2_run, self.integ_b2_model], wrap=True),
                ft.Row([
                    ft.Text("B2 evidence levels:"), self.integ_ev_high,
                    self.integ_ev_partial, self.integ_ev_low,
                ], wrap=True),
                ft.Row([self.integ_operation, self.btn_integ_check,
                        self.btn_integ_run], wrap=True),
                self.integ_hint, self.integ_genome_status, self.integ_status,
            ], spacing=8)],
            expanded=True, maintain_state=True)
        self._integ_busy = False
        # ---- Integrated Results history (between integration form and Family QC) ----
        self._integrated_runs: list[dict[str, Any]] = []
        self._integrated_view: list[dict[str, Any]] = []
        self._integrated_selected_run_id = ""
        self.integ_hist_operation = ft.Dropdown(
            label="Operation", width=190, value="all",
            options=[
                ft.DropdownOption(key="all", text="All operations"),
                ft.DropdownOption(key="intersection", text="Intersection"),
                ft.DropdownOption(key="union", text="Union"),
            ])
        self.integrated_history_table = ft.DataTable(columns=[
            ft.DataColumn(ft.Text(c)) for c in (
                "Action", "Run ID", "Status", "Operation", "Family / Scope",
                "B1 Run", "B2 Run", "Genomes", "Candidates", "Created", "Export",
            )], rows=[])
        self.integrated_history_detail = ft.TextField(
            multiline=True, min_lines=5, max_lines=14, read_only=True)
        self.btn_integ_hist_refresh = ft.OutlinedButton(
            "Refresh Integrated Results", on_click=lambda _e: self._on_integrated_history_refresh())
        self.btn_integ_hist_open_dir = ft.OutlinedButton(
            "Open Run Folder", on_click=self._open_integrated_run_dir)
        self.btn_integ_hist_open_candidates = ft.OutlinedButton(
            "Open Candidates TSV", on_click=self._open_integrated_candidates)
        self.btn_integ_hist_open_summary = ft.OutlinedButton(
            "Open Summary", on_click=self._open_integrated_summary)
        self.btn_integ_hist_open_export = ft.OutlinedButton(
            "Open Family QC Export", on_click=self._open_integrated_export)
        self.btn_integ_hist_load_qc = ft.OutlinedButton(
            "Load in Family QC", on_click=self._load_integrated_in_family_qc)
        self.integ_hist_operation.on_change = lambda _e: self._on_integrated_history_changed()
        self.integrated_history_expander = ft.ExpansionTile(
            title="Integrated Results",
            controls=[ft.Column([
                ft.Row([
                    self.integ_hist_operation, self.btn_integ_hist_refresh,
                    self.btn_integ_hist_open_dir, self.btn_integ_hist_open_candidates,
                    self.btn_integ_hist_open_summary, self.btn_integ_hist_open_export,
                    self.btn_integ_hist_load_qc,
                ], wrap=True),
                ft.Container(height=180, content=ft.Column(
                    [ft.Row([self.integrated_history_table], scroll=ft.ScrollMode.ALWAYS)],
                    scroll=ft.ScrollMode.ALWAYS)),
                self.integrated_history_detail,
            ], spacing=8)],
            expanded=True, maintain_state=True)
        self._qc_single_section = ft.Column([
            self.qc_chart,
            ft.Row([
                self.btn_qc_chart_svg, self.btn_qc_chart_pdf,
                self.btn_qc_chart_csv,
            ], wrap=True),
            self.qc_count_chart,
            ft.Row([
                self.btn_qc_count_svg, self.btn_qc_count_pdf,
                self.btn_qc_count_csv,
            ], wrap=True),
            ft.Row([self.btn_qc_table_csv], wrap=True),
            ft.Container(height=180, content=ft.Column(
                [ft.Row([self.qc_table], scroll=ft.ScrollMode.ALWAYS)],
                scroll=ft.ScrollMode.ALWAYS)),
        ], spacing=8)
        self._qc_multi_section = ft.Column([
            ft.Row([ft.Text("Families:", weight=ft.FontWeight.BOLD),
                    self.qc_show_reference], wrap=True),
            self._qc_multi_family_container,
            self.qc_heatmap,
            ft.Row([
                self.btn_qc_heatmap_svg, self.btn_qc_heatmap_pdf,
                self.btn_qc_heatmap_csv,
            ], wrap=True),
        ], spacing=8, visible=False)
        self.qc_expander = ft.ExpansionTile(
            title="Family QC (B1/B2)",
            controls=[ft.Column([
                ft.Row([self.qc_mode, self.qc_run, self.qc_family,
                        self.qc_min, self.qc_max], wrap=True),
                self._qc_evidence_row,
                ft.Row([
                    ft.FilledButton("Apply Filter", on_click=self._apply_qc_filter),
                    self.btn_qc_export_filtered,
                    ft.OutlinedButton("Refresh QC", on_click=lambda _e: self.refresh()),
                ], wrap=True),
                self.qc_status, self.qc_summary,
                self._qc_single_section,
                self._qc_multi_section,
            ], spacing=8)],
            expanded=False, maintain_state=True)
        self.content = ft.Column([
            ft.Text("Unified Homology Results", size=24, weight=ft.FontWeight.BOLD),
            ft.Text("Summary of B1/B2 runs; Family QC reads B1 candidate lengths or B2 HMM model hit protein lengths and exports filtered results."),
            ft.Row([ft.FilledButton("Refresh", on_click=lambda _e: self.refresh())]),
            self.status, self.table,
            self.integrate_expander,
            self.integrated_history_expander,
            self.qc_expander,
        ], scroll=ft.ScrollMode.AUTO, spacing=10)

    def _reset_integration_panel(self) -> None:
        self._integ_b1_by_key = {}
        self._integ_b2_by_key = {}
        self.integ_b1_run.options = []
        self.integ_b1_run.value = ""
        self.integ_b1_family.options = [
            ft.DropdownOption(key="", text="All families")]
        self.integ_b1_family.value = ""
        self.integ_b2_run.options = []
        self.integ_b2_run.value = ""
        self.integ_b2_model.options = [
            ft.DropdownOption(key="", text="All models")]
        self.integ_b2_model.value = ""
        self.integ_operation.value = "intersection"
        for cb in (self.integ_ev_high, self.integ_ev_partial, self.integ_ev_low):
            cb.value = True
        self.integ_genome_status.value = ""
        self.integ_status.value = ""
        self.btn_integ_check.disabled = True
        self.btn_integ_run.disabled = True

    def _refresh_integration_sources(
        self, preloaded: list[dict[str, Any]] | None = None,
    ) -> None:
        old_b1 = str(self.integ_b1_run.value or "")
        old_b2 = str(self.integ_b2_run.value or "")
        old_f1 = str(self.integ_b1_family.value or "")
        old_f2 = str(self.integ_b2_model.value or "")

        def load():
            try:
                all_rows = (list(preloaded) if preloaded is not None
                            else list(self.controller.family_qc_runs("all")))
            except Exception as exc:  # noqa: BLE001
                return {"error": str(exc)}
            b1_rows = [r for r in all_rows
                       if str(r.get("method") or "") == "b1"]
            b2_rows = [r for r in all_rows
                       if str(r.get("method") or "") == "b2"]
            b1_rows = [r for r in b1_rows if str(r.get("run_id") or "")]
            b2_rows = [r for r in b2_rows if str(r.get("run_id") or "")]
            keys1 = [str(r.get("run_id")) for r in b1_rows]
            keys2 = [str(r.get("run_id")) for r in b2_rows]
            b1_id = old_b1 if old_b1 in keys1 else (keys1[0] if keys1 else "")
            b2_id = old_b2 if old_b2 in keys2 else (keys2[0] if keys2 else "")
            b1_families: list[Any] = []
            b2_models: list[Any] = []
            fam_err = ""
            mod_err = ""
            check: dict[str, Any] | None = None
            check_err = ""
            if b1_id:
                try:
                    b1_families = list(self.controller.family_qc_families("b1", b1_id))
                except Exception as exc:  # noqa: BLE001
                    fam_err = str(exc)
            if b2_id:
                try:
                    b2_models = list(self.controller.family_qc_families("b2", b2_id))
                except Exception as exc:  # noqa: BLE001
                    mod_err = str(exc)
            if b1_id and b2_id:
                try:
                    check = self.controller.check_integration_genomes(b1_id, b2_id)
                except Exception as exc:  # noqa: BLE001
                    check_err = str(exc)
            return {
                "error": "", "b1_rows": b1_rows, "b2_rows": b2_rows,
                "b1_id": b1_id, "b2_id": b2_id,
                "b1_families": b1_families, "b2_models": b2_models,
                "fam_err": fam_err, "mod_err": mod_err,
                "check": check, "check_err": check_err,
            }

        def _dropdown_options(items: list[Any], all_label: str) -> list[ft.DropdownOption]:
            options = [ft.DropdownOption(key="", text=all_label)]
            for item in items:
                if isinstance(item, dict):
                    key = str(item.get("key") or item.get("family") or "")
                    label = str(item.get("label") or key)
                else:
                    key = str(item)
                    label = str(item)
                if key:
                    options.append(ft.DropdownOption(key=key, text=label))
            return options

        def apply(data) -> None:
            if data.get("error"):
                self._integ_b1_by_key = {}
                self._integ_b2_by_key = {}
                self.integ_b1_run.options = []
                self.integ_b1_run.value = ""
                self.integ_b2_run.options = []
                self.integ_b2_run.value = ""
                self.btn_integ_check.disabled = True
                self.btn_integ_run.disabled = True
                self.integ_status.value = (
                    f"Integration sources unavailable: {data['error']}")
                self._qc_update()
                return
            self._integ_b1_by_key = {}
            b1_opts: list[ft.DropdownOption] = []
            for row in data["b1_rows"]:
                rid = str(row.get("run_id") or "")
                self._integ_b1_by_key[rid] = row
                fams = ", ".join(str(x) for x in (row.get("families") or ()))
                label = f"B1 · {rid}" + (f" [{fams}]" if fams else "")
                b1_opts.append(ft.DropdownOption(key=rid, text=label))
            self.integ_b1_run.options = b1_opts
            keys1 = [str(o.key) for o in b1_opts]
            self.integ_b1_run.value = (old_b1 if old_b1 in keys1
                                       else (keys1[0] if keys1 else ""))
            self._integ_b2_by_key = {}
            b2_opts: list[ft.DropdownOption] = []
            for row in data["b2_rows"]:
                rid = str(row.get("run_id") or "")
                self._integ_b2_by_key[rid] = row
                fams = ", ".join(str(x) for x in (row.get("families") or ()))
                label = f"B2 · {rid}" + (f" [{fams}]" if fams else "")
                b2_opts.append(ft.DropdownOption(key=rid, text=label))
            self.integ_b2_run.options = b2_opts
            keys2 = [str(o.key) for o in b2_opts]
            self.integ_b2_run.value = (old_b2 if old_b2 in keys2
                                       else (keys2[0] if keys2 else ""))
            options1 = _dropdown_options(data["b1_families"], "All families")
            self.integ_b1_family.options = options1
            keys_f1 = [str(o.key) for o in options1]
            self.integ_b1_family.value = old_f1 if old_f1 in keys_f1 else ""
            options2 = _dropdown_options(data["b2_models"], "All models")
            self.integ_b2_model.options = options2
            keys_f2 = [str(o.key) for o in options2]
            self.integ_b2_model.value = old_f2 if old_f2 in keys_f2 else ""
            if data["fam_err"]:
                self.integ_status.value = f"Failed to read B1 families: {data['fam_err']}"
            elif data["mod_err"]:
                self.integ_status.value = f"Failed to read B2 models: {data['mod_err']}"
            self.btn_integ_check.disabled = not bool(
                str(self.integ_b1_run.value or "") and str(self.integ_b2_run.value or ""))
            self.btn_integ_run.disabled = self.btn_integ_check.disabled
            if data["check_err"]:
                self.integ_genome_status.value = (
                    f"Genome consistency check unavailable: {data['check_err']}")
            elif data["check"] is not None:
                self.integ_genome_status.value = self._format_integration_genome_check(
                    data["check"])
            else:
                self.integ_genome_status.value = ""
            self._qc_update()

        def on_error(exc: Exception) -> None:
            self.integ_status.value = f"Integration sources unavailable: {exc}"
            self._qc_update()

        schedule_refresh(
            self, load, apply, on_error=on_error,
            token_attr="_integ_ui_token", busy_attr="_integ_ui_busy")

    def _load_integration_families(self) -> None:
        rid = str(self.integ_b1_run.value or "")
        old = str(self.integ_b1_family.value or "")
        options = [ft.DropdownOption(key="", text="All families")]
        if rid:
            try:
                items = list(self.controller.family_qc_families("b1", rid))
            except Exception as exc:  # noqa: BLE001
                items = []
                self.integ_status.value = f"Failed to read B1 families: {exc}"
            for item in items:
                if isinstance(item, dict):
                    key = str(item.get("key") or item.get("family") or "")
                    label = str(item.get("label") or key)
                else:
                    key = str(item)
                    label = str(item)
                if key:
                    options.append(ft.DropdownOption(key=key, text=label))
        self.integ_b1_family.options = options
        keys = [str(o.key) for o in options]
        self.integ_b1_family.value = old if old in keys else ""

    def _load_integration_models(self) -> None:
        rid = str(self.integ_b2_run.value or "")
        old = str(self.integ_b2_model.value or "")
        options = [ft.DropdownOption(key="", text="All models")]
        if rid:
            try:
                items = list(self.controller.family_qc_families("b2", rid))
            except Exception as exc:  # noqa: BLE001
                items = []
                self.integ_status.value = f"Failed to read B2 models: {exc}"
            for item in items:
                if isinstance(item, dict):
                    key = str(item.get("key") or item.get("family") or "")
                    label = str(item.get("label") or key)
                else:
                    key = str(item)
                    label = str(item)
                if key:
                    options.append(ft.DropdownOption(key=key, text=label))
        self.integ_b2_model.options = options
        keys = [str(o.key) for o in options]
        self.integ_b2_model.value = old if old in keys else ""

    def _integration_evidence_levels(self) -> list[str]:
        return [
            name for name, cb in (
                ("high_confidence", self.integ_ev_high),
                ("partial_domain", self.integ_ev_partial),
                ("low_confidence", self.integ_ev_low),
            ) if cb.value
        ]

    def _format_integration_genome_check(self, check: Mapping[str, Any]) -> str:
        common = list(check.get("common_genomes") or [])
        only_b1 = list(check.get("only_b1_genomes") or [])
        only_b2 = list(check.get("only_b2_genomes") or [])
        if not common:
            return ("Genome consistency: no common genomes; cannot integrate. "
                    f"Only B1: {', '.join(only_b1) or '-'}; "
                    f"Only B2: {', '.join(only_b2) or '-'}")
        if not only_b1 and not only_b2:
            return f"Genome consistency: OK ({len(common)} common genomes: {', '.join(common)})"
        return (
            f"Genome consistency: mismatch; only common genomes will be integrated. "
            f"Common: {', '.join(common)}; "
            f"Only B1: {', '.join(only_b1) or '-'}; "
            f"Only B2: {', '.join(only_b2) or '-'}")

    def _refresh_integ_genome_status(self) -> None:
        b1_id = str(self.integ_b1_run.value or "")
        b2_id = str(self.integ_b2_run.value or "")
        if not b1_id or not b2_id:
            self.integ_genome_status.value = ""
            self.btn_integ_check.disabled = True
            self.btn_integ_run.disabled = True
            return
        self.btn_integ_check.disabled = False
        self.btn_integ_run.disabled = False
        check = self.controller.check_integration_genomes(b1_id, b2_id)
        self.integ_genome_status.value = self._format_integration_genome_check(check)

    def _on_integ_b1_run_changed(self) -> None:
        b1_id = str(self.integ_b1_run.value or "")
        b2_id = str(self.integ_b2_run.value or "")
        old = str(self.integ_b1_family.value or "")

        def load():
            families: list[Any] = []
            fam_err = ""
            if b1_id:
                try:
                    families = list(self.controller.family_qc_families("b1", b1_id))
                except Exception as exc:  # noqa: BLE001
                    fam_err = str(exc)
            check: dict[str, Any] | None = None
            check_err = ""
            if b1_id and b2_id:
                try:
                    check = self.controller.check_integration_genomes(b1_id, b2_id)
                except Exception as exc:  # noqa: BLE001
                    check_err = str(exc)
            return families, fam_err, check, check_err

        def apply(data) -> None:
            families, fam_err, check, check_err = data
            options = [ft.DropdownOption(key="", text="All families")]
            for item in families:
                if isinstance(item, dict):
                    key = str(item.get("key") or item.get("family") or "")
                    label = str(item.get("label") or key)
                else:
                    key = str(item)
                    label = str(item)
                if key:
                    options.append(ft.DropdownOption(key=key, text=label))
            self.integ_b1_family.options = options
            keys = [str(o.key) for o in options]
            self.integ_b1_family.value = old if old in keys else ""
            if fam_err:
                self.integ_status.value = f"Failed to read B1 families: {fam_err}"
            self.btn_integ_check.disabled = not bool(b1_id and b2_id)
            self.btn_integ_run.disabled = self.btn_integ_check.disabled
            if check_err:
                self.integ_genome_status.value = (
                    f"Genome consistency check failed: {check_err}")
            elif check is not None:
                self.integ_genome_status.value = self._format_integration_genome_check(check)
            else:
                self.integ_genome_status.value = ""
            self._qc_update()

        def on_error(exc: Exception) -> None:
            self.integ_genome_status.value = f"Genome consistency check failed: {exc}"
            self._qc_update()

        schedule_refresh(
            self, load, apply, on_error=on_error,
            token_attr="_integ_ui_token", busy_attr="_integ_ui_busy")

    def _on_integ_b2_run_changed(self) -> None:
        b1_id = str(self.integ_b1_run.value or "")
        b2_id = str(self.integ_b2_run.value or "")
        old = str(self.integ_b2_model.value or "")

        def load():
            models: list[Any] = []
            mod_err = ""
            if b2_id:
                try:
                    models = list(self.controller.family_qc_families("b2", b2_id))
                except Exception as exc:  # noqa: BLE001
                    mod_err = str(exc)
            check: dict[str, Any] | None = None
            check_err = ""
            if b1_id and b2_id:
                try:
                    check = self.controller.check_integration_genomes(b1_id, b2_id)
                except Exception as exc:  # noqa: BLE001
                    check_err = str(exc)
            return models, mod_err, check, check_err

        def apply(data) -> None:
            models, mod_err, check, check_err = data
            options = [ft.DropdownOption(key="", text="All models")]
            for item in models:
                if isinstance(item, dict):
                    key = str(item.get("key") or item.get("family") or "")
                    label = str(item.get("label") or key)
                else:
                    key = str(item)
                    label = str(item)
                if key:
                    options.append(ft.DropdownOption(key=key, text=label))
            self.integ_b2_model.options = options
            keys = [str(o.key) for o in options]
            self.integ_b2_model.value = old if old in keys else ""
            if mod_err:
                self.integ_status.value = f"Failed to read B2 models: {mod_err}"
            self.btn_integ_check.disabled = not bool(b1_id and b2_id)
            self.btn_integ_run.disabled = self.btn_integ_check.disabled
            if check_err:
                self.integ_genome_status.value = (
                    f"Genome consistency check failed: {check_err}")
            elif check is not None:
                self.integ_genome_status.value = self._format_integration_genome_check(check)
            else:
                self.integ_genome_status.value = ""
            self._qc_update()

        def on_error(exc: Exception) -> None:
            self.integ_genome_status.value = f"Genome consistency check failed: {exc}"
            self._qc_update()

        schedule_refresh(
            self, load, apply, on_error=on_error,
            token_attr="_integ_ui_token", busy_attr="_integ_ui_busy")

    def _refresh_integration_check_async(self) -> None:
        b1_id = str(self.integ_b1_run.value or "")
        b2_id = str(self.integ_b2_run.value or "")

        def load():
            if not b1_id or not b2_id:
                return {"check": None, "error": ""}
            try:
                return {"check": self.controller.check_integration_genomes(b1_id, b2_id),
                        "error": ""}
            except Exception as exc:  # noqa: BLE001
                return {"check": None, "error": str(exc)}

        def apply(data) -> None:
            if not b1_id or not b2_id:
                self.integ_genome_status.value = ""
            elif data["error"]:
                self.integ_genome_status.value = (
                    f"Genome consistency check failed: {data['error']}")
            else:
                self.integ_genome_status.value = self._format_integration_genome_check(
                    data["check"])
            self.btn_integ_check.disabled = not bool(b1_id and b2_id)
            self.btn_integ_run.disabled = self.btn_integ_check.disabled
            self._qc_update()

        def on_error(exc: Exception) -> None:
            self.integ_genome_status.value = f"Genome consistency check failed: {exc}"
            self._qc_update()

        schedule_refresh(
            self, load, apply, on_error=on_error,
            token_attr="_integ_ui_token", busy_attr="_integ_ui_busy")

    def _on_integ_selection_changed(self) -> None:
        self._refresh_integration_check_async()

    def _on_integ_check(self, _e=None) -> None:
        self._refresh_integration_check_async()

    def _reset_integrated_results(self) -> None:
        self._integrated_runs = []
        self._integrated_view = []
        self._integrated_selected_run_id = ""
        self.integ_hist_operation.value = "all"
        self.integrated_history_table.rows = []
        self.integrated_history_detail.value = ""

    def _refresh_integrated_results(
        self, select_run_id: str | None = None,
        preloaded: list[dict[str, Any]] | None = None,
    ) -> None:
        has_project = getattr(self.controller, "has_project", None)
        if callable(has_project) and not has_project():
            self._reset_integrated_results()
            self.integrated_history_detail.value = "Open a project first"
            return
        try:
            if preloaded is not None:
                rows = [r for r in preloaded
                        if str(r.get("method") or "") == "integrated"]
            else:
                rows = list(self.controller.family_qc_runs("integrated"))
        except Exception as exc:  # noqa: BLE001
            self._integrated_runs = []
            self._integrated_view = []
            self._integrated_selected_run_id = ""
            self.integrated_history_table.rows = []
            self.integrated_history_detail.value = f"Failed to read integrated results: {exc}"
            return
        self._apply_integrated_rows(rows, select_run_id=select_run_id)

    def _apply_integrated_rows(
        self, rows: list[dict[str, Any]], select_run_id: str | None = None,
    ) -> None:
        self._integrated_runs = list(rows)
        op_filter = str(self.integ_hist_operation.value or "all").lower()
        if op_filter == "all":
            view = list(rows)
        else:
            view = [r for r in rows
                    if str(r.get("operation") or "").lower() == op_filter]
        self._integrated_view = view
        ids = [str(r.get("run_id") or "") for r in view]
        preferred = str(select_run_id or self._integrated_selected_run_id or "")
        if preferred in ids:
            self._integrated_selected_run_id = preferred
        elif ids:
            self._integrated_selected_run_id = ids[0]
        else:
            self._integrated_selected_run_id = ""
        self.integrated_history_table.rows = [self._integrated_row(r) for r in view]
        self._show_integrated_detail(self._integrated_selected_run_id)

    def _on_integrated_history_refresh(self) -> None:
        def load():
            try:
                return {"rows": list(self.controller.family_qc_runs("integrated")),
                        "error": ""}
            except Exception as exc:  # noqa: BLE001
                return {"rows": [], "error": str(exc)}

        def apply(data) -> None:
            if data["error"]:
                self._integrated_runs = []
                self._integrated_view = []
                self._integrated_selected_run_id = ""
                self.integrated_history_table.rows = []
                self.integrated_history_detail.value = (
                    f"Failed to read integrated results: {data['error']}")
            else:
                self._apply_integrated_rows(data["rows"])
            self._qc_update()

        def on_error(exc: Exception) -> None:
            self.integrated_history_detail.value = f"Failed to read integrated results: {exc}"
            self._qc_update()

        schedule_refresh(
            self, load, apply, on_error=on_error,
            token_attr="_integrated_hist_token", busy_attr="_integrated_hist_busy")

    def _on_integrated_history_changed(self) -> None:
        self._apply_integrated_rows(self._integrated_runs)
        self._qc_update()

    @staticmethod
    def _integ_operation_label(value: Any) -> str:
        key = str(value or "").lower()
        return {"intersection": "Intersection", "union": "Union"}.get(key, key or "-")

    def _integrated_row(self, row: dict[str, Any]) -> ft.DataRow:
        rid = str(row.get("run_id") or "")
        op_label = self._integ_operation_label(row.get("operation"))
        n_candidates = int(row.get("n_candidates") or 0)
        usable = int(row.get("n_usable_candidates") or 0)
        b1 = str(row.get("b1_run_id") or "") or "-"
        b2 = str(row.get("b2_run_id") or "") or "-"
        return ft.DataRow(
            cells=[
                ft.DataCell(ft.IconButton(
                    ft.Icons.DELETE_OUTLINE,
                    tooltip="Delete this integrated run and its run folder",
                    on_click=lambda _e, r=rid: self._confirm_delete_integrated_run(r))),
                ft.DataCell(ft.Text(rid)),
                ft.DataCell(ft.Text(str(row.get("display_status") or row.get("status") or ""))),
                ft.DataCell(ft.Text(op_label)),
                ft.DataCell(ft.Text(str(row.get("family_label") or ""))),
                ft.DataCell(ft.Text(b1)),
                ft.DataCell(ft.Text(b2)),
                ft.DataCell(ft.Text(str(int(row.get("n_genomes") or 0)))),
                ft.DataCell(ft.Text(f"{n_candidates} (usable {usable})")),
                ft.DataCell(ft.Text(str(row.get("created_at") or ""))),
                ft.DataCell(ft.Text("Yes" if row.get("has_export") else "-")),
            ],
            on_select_change=lambda _e, r=rid: self._select_integrated_run(r),
        )

    def _select_integrated_run(self, run_id: str) -> None:
        self._integrated_selected_run_id = str(run_id or "")
        self._show_integrated_detail(self._integrated_selected_run_id)
        self._qc_update()

    def _show_integrated_detail(self, run_id: str) -> None:
        if not run_id:
            self.integrated_history_detail.value = (
                "No integrated results match the current filter"
                if self._integrated_runs else "No integrated results")
            return
        row = next((r for r in self._integrated_runs
                    if str(r.get("run_id") or "") == str(run_id)), None)
        if row is None:
            self.integrated_history_detail.value = "Run not found"
            return
        genomes = [str(g) for g in (row.get("genomes") or [])]
        only_b1 = [str(g) for g in (row.get("only_b1_genomes") or [])]
        only_b2 = [str(g) for g in (row.get("only_b2_genomes") or [])]
        warnings = "; ".join(str(w) for w in (row.get("warnings") or [])) or "-"
        evidence = ", ".join(str(x) for x in (row.get("evidence_levels") or [])) or "-"
        lines = [
            f"Run: {row.get('run_id', '')}",
            f"Status: {row.get('display_status') or row.get('status') or ''} ({row.get('status') or ''})",
            f"Operation: {self._integ_operation_label(row.get('operation'))}",
            f"Family: {row.get('family_label') or '-'}",
            f"B1 Run: {row.get('b1_run_id') or '-'} "
            f"(family: {row.get('b1_family') or 'All families'})",
            f"B2 Run: {row.get('b2_run_id') or '-'} "
            f"(model: {row.get('b2_model') or 'All models'})",
            f"Evidence levels: {evidence}",
            f"Created: {row.get('created_at') or ''}  Completed: {row.get('completed_at') or ''}",
            f"Genomes: {int(row.get('n_genomes') or 0)} common ({', '.join(genomes) or '-'})",
            f"Only B1: {', '.join(only_b1) or '-'}  Only B2: {', '.join(only_b2) or '-'}",
            f"Candidates: total {int(row.get('n_candidates') or 0)} · "
            f"usable {int(row.get('n_usable_candidates') or 0)} · "
            f"in B1 {int(row.get('n_in_b1') or 0)} · in B2 {int(row.get('n_in_b2') or 0)} · "
            f"both {int(row.get('n_in_both') or 0)} · only B1 {int(row.get('n_only_b1') or 0)} · "
            f"only B2 {int(row.get('n_only_b2') or 0)}",
            f"Warnings: {warnings}",
            f"Run folder: {row.get('run_dir') or ''}",
            f"Candidates TSV: {row.get('candidates_path') or ''}",
            f"Summary: {row.get('summary_path') or ''}"
            + ("" if row.get("has_summary", True) else " (unavailable)"),
            f"Family QC export: {row.get('export_dir') or ''} "
            f"({'available' if row.get('has_export') else 'not created'})",
        ]
        self.integrated_history_detail.value = "\n".join(lines)

    def _active_integrated_run(self) -> dict[str, Any]:
        if self._integrated_selected_run_id:
            row = next((r for r in self._integrated_runs
                        if str(r.get("run_id") or "") == self._integrated_selected_run_id), None)
            if row is not None:
                return row
        if self._integrated_view:
            return self._integrated_view[0]
        return self._integrated_runs[0] if self._integrated_runs else {}

    async def _open_local(self, path: str | Path) -> None:
        p = Path(path)
        if not str(p) or not p.exists():
            self.notify(f"Path does not exist: {p}", error=True)
            self.status.value = f"Path does not exist: {p}"
            self._qc_update(); return
        try:
            launcher = ft.UrlLauncher()
            self.page.services.append(launcher)
            await launcher.launch_url(p.resolve().as_uri())
            self.status.value = f"Opened: {p}"
            self.notify(f"Opened: {p.name}")
        except Exception as exc:  # noqa: BLE001
            self.status.value = f"Open failed: {exc}"
            self.notify(f"Open failed: {exc}", error=True)
        self._qc_update()

    async def _open_integrated_run_dir(self, _e=None) -> None:
        row = self._active_integrated_run()
        if not row:
            self.notify("Select an integrated result first", error=True); return
        rid = str(row.get("run_id") or "")
        try:
            path = self.controller.integrated_run_output_dir(rid)
        except Exception as exc:  # noqa: BLE001
            path = Path(str(row.get("run_dir") or ""))
            if not str(path) or not path.exists():
                self.notify(f"Run directory unavailable: {exc}", error=True); return
        await self._open_local(path)

    async def _open_integrated_candidates(self, _e=None) -> None:
        row = self._active_integrated_run()
        if not row:
            self.notify("Select an integrated result first", error=True); return
        path = Path(str(row.get("candidates_path") or ""))
        if not str(path) or not path.is_file():
            self.notify(f"Candidates TSV not found: {path}", error=True); return
        await self._open_local(path)

    async def _open_integrated_summary(self, _e=None) -> None:
        row = self._active_integrated_run()
        if not row:
            self.notify("Select an integrated result first", error=True); return
        path = Path(str(row.get("summary_path") or ""))
        if not str(path) or not path.is_file():
            self.notify(f"Summary not found: {path}", error=True); return
        await self._open_local(path)

    async def _open_integrated_export(self, _e=None) -> None:
        row = self._active_integrated_run()
        if not row:
            self.notify("Select an integrated result first", error=True); return
        path = Path(str(row.get("export_dir") or ""))
        if row.get("has_export") and str(path) and path.is_dir():
            await self._open_local(path); return
        self.notify("No Family QC export yet; run Export Filtered in Family QC first",
                    error=True)

    def _load_integrated_in_family_qc(self, _e=None) -> None:
        row = self._active_integrated_run()
        if not row:
            self.notify("Select an integrated result first", error=True); return
        rid = str(row.get("run_id") or "")
        key = f"integrated::{rid}"
        if key not in self._qc_run_by_key:
            self.notify("Integrated result is not available in Family QC", error=True); return
        self.qc_run.value = key
        self.qc_expander.expanded = True
        self._load_qc_families()
        self._qc_update()

    def _confirm_delete_integrated_run(self, run_id: str) -> None:
        row = next((r for r in self._integrated_runs
                    if str(r.get("run_id") or "") == str(run_id)), None)
        if row is None:
            self.notify("Select a valid run first", error=True); return
        try:
            page = self.page
        except RuntimeError:
            self.notify("UI is not ready", error=True); return
        def cancel(_e):
            page.pop_dialog()
        async def confirm(_e):
            page.pop_dialog()
            await self._delete_integrated_run(run_id)
        dialog = ft.AlertDialog(
            modal=True,
            title=ft.Text("Delete integrated run record"),
            content=ft.Text(
                f"Delete integrated run {run_id}?\n\n"
                "This removes the project.json run record and the entire "
                "runs/<run_id>/ folder (summary.json, candidates.tsv, "
                "candidate_genes/ and the default family_qc_integrated/ export).\n\n"
                "B1/B2 source runs, other integrated runs and external custom "
                "exports are not deleted."),
            actions=[
                ft.TextButton("Cancel", on_click=cancel),
                ft.FilledButton("Delete", on_click=confirm),
            ],
        )
        page.show_dialog(dialog)

    async def _delete_integrated_run(self, run_id: str) -> None:
        has_project = getattr(self.controller, "has_project", None)
        if not run_id or (callable(has_project) and not has_project()):
            self.notify("Select a valid run first", error=True); return
        if self._integ_busy:
            self.notify("Integration is running; cannot delete a result now", error=True); return
        try:
            info = await asyncio.to_thread(
                self.controller.delete_integrated_run, str(run_id))
        except Exception as exc:  # noqa: BLE001
            self.status.value = f"Delete failed: {exc}"
            self.notify(f"Delete failed: {exc}", error=True)
            self._qc_update(); return
        if self._integrated_selected_run_id == str(run_id):
            self._integrated_selected_run_id = ""
        warnings = list(info.get("warnings") or [])
        self.status.value = f"Deleted {run_id}" + (
            " · " + "; ".join(str(w) for w in warnings) if warnings else "")
        self.notify(f"Deleted integrated run: {run_id}")
        self._refresh_integrated_results()
        self._refresh_qc_runs()
        self._qc_update()

    async def _integrate_results(self, _e=None):
        b1_id = str(self.integ_b1_run.value or "")
        b2_id = str(self.integ_b2_run.value or "")
        operation = str(self.integ_operation.value or "intersection")
        if not b1_id or not b2_id:
            self.integ_status.value = "Select B1 Run and B2 Run first"
            self._qc_update()
            return
        levels = self._integration_evidence_levels()
        if not levels:
            self.integ_status.value = "Select at least one evidence level"
            self._qc_update()
            return
        self._integ_busy = True
        self.btn_integ_run.disabled = True
        self.integ_status.value = "Checking genome consistency..."
        self._qc_update()
        try:
            check = self.controller.check_integration_genomes(b1_id, b2_id)
            self.integ_genome_status.value = self._format_integration_genome_check(check)
            if not list(check.get("common_genomes") or []):
                self.integ_status.value = "No common genomes; cannot integrate"
                self.btn_integ_run.disabled = False
                self._integ_busy = False
                self._qc_update()
                return
            self.integ_status.value = "Integrating B1 + B2 candidate sets..."
            self._qc_update()
            info = await asyncio.to_thread(
                self.controller.integrate_b1_b2_results,
                b1_id, b2_id,
                b1_family=str(self.integ_b1_family.value or "") or None,
                b2_model=str(self.integ_b2_model.value or "") or None,
                operation=operation,
                evidence_levels=levels)
        except Exception as exc:  # noqa: BLE001
            self.integ_status.value = f"Integration failed: {exc}"
            self.btn_integ_run.disabled = False
            self._integ_busy = False
            self._qc_update()
            return
        new_id = str(info.get("run_id") or "")
        self.integ_status.value = (
            f"Integrated result created: {new_id} · "
            f"{int(info.get('n_candidates') or 0)} candidates "
            f"(B1 {int(info.get('n_in_b1') or 0)}, B2 {int(info.get('n_in_b2') or 0)}, "
            f"both {int(info.get('n_both') or 0)})")
        self.btn_integ_run.disabled = False
        self._integ_busy = False
        self._refresh_qc_runs()
        key = f"integrated::{new_id}"
        if key in self._qc_run_by_key:
            self.qc_run.value = key
            self._load_qc_families()
        self._refresh_integrated_results(select_run_id=new_id)
        self._qc_update()

    def _attached_page(self):
        """未挂到 Page 上时 flet 的 `self.page` 会抛 RuntimeError（测试会走到）。"""
        try:
            return self.page
        except RuntimeError:
            return None

    def _picker(self) -> ft.FilePicker:
        """复用同一个 FilePicker（Flet 服务需要在 page.services 里注册一次）。"""
        if not self._pickers:
            fp = ft.FilePicker()
            self._pickers.append(fp)
            page = self._attached_page()
            if page is not None:
                page.services.append(fp)
        return self._pickers[0]

    def _set_qc_export_buttons(self, *, chart: bool, count: bool,
                               table: bool, heatmap: bool = False) -> None:
        for btn in (self.btn_qc_chart_svg, self.btn_qc_chart_pdf,
                    self.btn_qc_chart_csv):
            btn.disabled = not chart
        for btn in (self.btn_qc_count_svg, self.btn_qc_count_pdf,
                    self.btn_qc_count_csv):
            btn.disabled = not count
        self.btn_qc_table_csv.disabled = not table
        for btn in (self.btn_qc_heatmap_svg, self.btn_qc_heatmap_pdf,
                    self.btn_qc_heatmap_csv):
            btn.disabled = not heatmap

    def _clear_qc_visuals(self) -> None:
        """清空 Family QC 的图表、表格行缓存与导出按钮状态。"""
        self.qc_table.rows = []
        self.qc_chart.visible = False
        self.qc_count_chart.visible = False
        self.qc_heatmap.visible = False
        self._qc_counts = {}
        self._qc_table_rows = []
        self._qc_multi_lengths = {}
        self._qc_reference_counts = {}
        self._qc_multi_counts = {}
        self._qc_multi_export = {}
        self._set_qc_export_buttons(
            chart=False, count=False, table=False, heatmap=False)

    def _clear_qc_multi_cache(self) -> None:
        """清理多模式数据与控件（切 run / 无 family 时）。"""
        self._qc_family_items = []
        self._qc_family_boxes = {}
        self._qc_multi_family_column.controls = []
        self._qc_multi_lengths = {}
        self._qc_reference_counts = {}
        self._qc_multi_counts = {}
        self._qc_multi_export = {}
        self.qc_heatmap.visible = False
        for btn in (self.btn_qc_heatmap_svg, self.btn_qc_heatmap_pdf,
                    self.btn_qc_heatmap_csv):
            btn.disabled = True

    def _qc_update(self) -> None:
        controls = [
            self.status, self.table,
            self.integ_b1_run, self.integ_b1_family,
            self.integ_b2_run, self.integ_b2_model, self.integ_operation,
            self.integ_ev_high, self.integ_ev_partial, self.integ_ev_low,
            self.btn_integ_check, self.btn_integ_run,
            self.integ_genome_status, self.integ_status,
            self.integ_hist_operation, self.integrated_history_table,
            self.integrated_history_detail,
            self.qc_mode, self.qc_run, self.qc_family,
            self.qc_min, self.qc_max,
            self._qc_evidence_row, self.qc_ev_high, self.qc_ev_partial,
            self.qc_ev_low, self.qc_status, self.qc_summary,
            self._qc_single_section, self._qc_multi_section,
            self._qc_multi_family_container, self.qc_show_reference,
            self.qc_chart, self.qc_count_chart, self.qc_heatmap, self.qc_table,
            self.btn_qc_export_filtered,
            self.btn_qc_chart_svg, self.btn_qc_chart_pdf,
            self.btn_qc_chart_csv, self.btn_qc_count_svg,
            self.btn_qc_count_pdf, self.btn_qc_count_csv,
            self.btn_qc_table_csv, self.btn_qc_heatmap_svg,
            self.btn_qc_heatmap_pdf, self.btn_qc_heatmap_csv,
        ]
        safe_update(self, *controls)

    def _reset_results_ui(self) -> None:
        self.status.value = "Open a project first"
        self.table.rows = []
        self.qc_runs = []
        self._qc_run_by_key = {}
        self._qc_method = ""
        self.qc_run.options = []
        self.qc_run.value = ""
        self.qc_family.options = []
        self.qc_family.value = ""
        self.qc_lengths = {}
        self.qc_summary.value = ""
        self.qc_status.value = ""
        self.qc_mode.value = "single"
        self.qc_show_reference.visible = False
        self.qc_show_reference.value = True
        self._qc_single_section.visible = True
        self._qc_multi_section.visible = False
        self.qc_family.disabled = False
        self.btn_qc_export_filtered.disabled = False
        self._clear_qc_visuals()
        self._clear_qc_multi_cache()
        self._qc_evidence_row.visible = False
        for cb in (self.qc_ev_high, self.qc_ev_partial, self.qc_ev_low):
            cb.value = True
            cb.disabled = True
        self._reset_integration_panel()
        self._reset_integrated_results()
        self.integrated_history_detail.value = "Open a project first"

    def refresh(self):
        def load():
            has_project = bool(self.controller.has_project()) \
                if callable(getattr(self.controller, "has_project", None)) else True
            if not has_project:
                return {"has_project": False}
            rows = list(self.controller.unified_summary())
            qc_runs = list(self.controller.family_qc_runs("all"))
            return {"has_project": True, "rows": rows, "qc_runs": qc_runs}

        def apply(data) -> None:
            if not data["has_project"]:
                self._reset_results_ui()
                self._qc_update()
                return
            rows = data["rows"]
            keys = list(rows[0].keys()) if rows else ["info"]
            self.table.columns = [ft.DataColumn(ft.Text(str(k))) for k in keys]
            self.table.rows = [
                ft.DataRow(cells=[ft.DataCell(ft.Text(str(r.get(k, "")))) for k in keys])
                for r in rows
            ]
            self.status.value = f"{len(rows)} results"
            self._refresh_qc_runs(preloaded=data["qc_runs"])
            self._refresh_integration_sources(preloaded=data["qc_runs"])
            self._refresh_integrated_results(preloaded=data["qc_runs"])
            self._qc_update()

        def on_error(exc: Exception) -> None:
            self.status.value = f"Read failed: {exc}"
            self._qc_update()

        schedule_refresh(self, load, apply, on_error=on_error)

    def _qc_selected_run(self) -> dict[str, Any]:
        return self._qc_run_by_key.get(str(self.qc_run.value or "")) or {}

    def _qc_evidence_levels(self) -> list[str] | None:
        if self._qc_method != "b2":
            return None
        return [
            name for name, cb in (
                ("high_confidence", self.qc_ev_high),
                ("partial_domain", self.qc_ev_partial),
                ("low_confidence", self.qc_ev_low),
            ) if cb.value
        ]

    def _refresh_qc_runs(self, preloaded: list[dict[str, Any]] | None = None) -> None:
        try:
            self.qc_runs = (list(preloaded) if preloaded is not None
                            else list(self.controller.family_qc_runs("all")))
            self.qc_status.value = ""
        except Exception as exc:  # noqa: BLE001
            self.qc_runs = []
            self.qc_status.value = f"Failed to read B1/B2 output runs: {exc}"
        self._qc_run_by_key = {}
        current = str(self.qc_run.value or "")
        options: list[ft.DropdownOption] = []
        for row in self.qc_runs:
            method = str(row.get("method") or "")
            rid = str(row.get("run_id") or "")
            if method not in ("b1", "b2", "integrated") or not rid:
                continue
            key = f"{method}::{rid}"
            self._qc_run_by_key[key] = row
            fams = ", ".join(str(x) for x in (row.get("families") or ()))
            prefix = {"b1": "B1", "b2": "B2", "integrated": "Integrated"}[method]
            label = f"{prefix} · {rid}" + (f" [{fams}]" if fams else "")
            options.append(ft.DropdownOption(key=key, text=label))
        self.qc_run.options = options
        keys = [str(opt.key) for opt in options]
        if current in keys:
            self.qc_run.value = current
        elif keys:
            self.qc_run.value = keys[0]
        else:
            self.qc_run.value = ""
            self.qc_family.options = []
            self.qc_family.value = ""
            self.qc_lengths = {}
            self._clear_qc_visuals()
            self._clear_qc_multi_cache()
            self.qc_summary.value = ""
            self._qc_evidence_row.visible = False
            if not self.qc_status.value:
                self.qc_status.value = "No B1/B2/integrated output runs"
            return
        self._load_qc_families()

    def _load_qc_families(self) -> None:
        old_family = str(self.qc_family.value or "")
        run = self._qc_selected_run()
        rid = str(run.get("run_id") or "")
        method = str(run.get("method") or "")
        self._qc_method = method
        # 取消上一次 family/length 后台加载，避免旧结果写回新选择
        self._qc_lengths_token = int(getattr(self, "_qc_lengths_token", 0) or 0) + 1
        self._qc_lengths_busy = False
        self.qc_lengths = {}
        self._clear_qc_visuals()
        self._clear_qc_multi_cache()
        self.qc_summary.value = ""
        self.qc_family.options = []
        self.qc_family.value = ""
        self.qc_show_reference.visible = (method == "b1")
        is_b2 = method == "b2"
        self._qc_evidence_row.visible = is_b2
        for cb in (self.qc_ev_high, self.qc_ev_partial, self.qc_ev_low):
            cb.disabled = not is_b2
        if not rid or method not in ("b1", "b2", "integrated"):
            return

        def load():
            try:
                return {"items": list(self.controller.family_qc_families(method, rid)),
                        "error": ""}
            except Exception as exc:  # noqa: BLE001
                return {"items": [], "error": str(exc)}

        def apply(data) -> None:
            items = data["items"]
            self.qc_status.value = (
                f"Failed to read families: {data['error']}" if data["error"] else "")
            norm: list[tuple[str, str]] = []
            for item in items:
                if isinstance(item, dict):
                    key = str(item.get("key") or item.get("family") or "")
                    label = str(item.get("label") or key)
                else:
                    key = str(item)
                    label = str(item)
                if key:
                    norm.append((key, label))
            self.qc_family.options = [
                ft.DropdownOption(key=key, text=label) for key, label in norm]
            self._qc_family_items = list(norm)
            self._qc_family_boxes = {}
            self._qc_multi_family_column.controls = []
            for key, label in norm:
                cb = ft.Checkbox(
                    label=label, value=True, data=key,
                    on_change=lambda _e: self._on_qc_multi_family_toggled())
                self._qc_family_boxes[key] = cb
                self._qc_multi_family_column.controls.append(cb)
            self.qc_show_reference.visible = (method == "b1")
            keys = [key for key, _ in norm]
            if old_family in keys:
                self.qc_family.value = old_family
            elif keys:
                self.qc_family.value = keys[0]
            else:
                self.qc_family.value = ""
                self._clear_qc_multi_cache()
                if not self.qc_status.value:
                    self.qc_status.value = (
                        "This B2 run has no HMM model results" if method == "b2"
                        else ("This integrated run has no candidate family"
                              if method == "integrated"
                              else "This run has no candidate sequence output directory"))
                self._qc_update()
                return
            self._load_qc_lengths()
            self._qc_update()

        def on_error(exc: Exception) -> None:
            self.qc_status.value = f"Failed to read families: {exc}"
            self._qc_update()

        schedule_refresh(
            self, load, apply, on_error=on_error,
            token_attr="_qc_families_token", busy_attr="_qc_families_busy")

    def _on_qc_run_changed(self) -> None:
        self.qc_family.value = ""
        self.qc_status.value = ""
        self._load_qc_families()
        self._qc_update()

    def _on_qc_family_changed(self) -> None:
        self._load_qc_lengths()
        self._qc_update()

    def _on_qc_evidence_changed(self) -> None:
        if self._qc_method == "b2":
            self._load_qc_lengths()
            self._qc_update()

    def _qc_is_multi(self) -> bool:
        return str(self.qc_mode.value or "single") == "multi"

    def _on_qc_mode_changed(self) -> None:
        is_multi = self._qc_is_multi()
        self._qc_single_section.visible = not is_multi
        self._qc_multi_section.visible = is_multi
        self.qc_family.disabled = is_multi
        self.btn_qc_export_filtered.disabled = is_multi
        self._load_qc_lengths()
        self._qc_update()

    def _on_qc_multi_family_toggled(self) -> None:
        if not self._qc_is_multi():
            return
        if not any(cb.value for cb in self._qc_family_boxes.values()):
            self.qc_heatmap.visible = False
            for btn in (self.btn_qc_heatmap_svg, self.btn_qc_heatmap_pdf,
                        self.btn_qc_heatmap_csv):
                btn.disabled = True
            self._qc_multi_counts = {}
            self.qc_summary.value = "Select at least one family"
            self._qc_update()
            return
        self._render_qc_multi()

    def _on_qc_reference_toggled(self) -> None:
        if self._qc_is_multi() and self._qc_multi_lengths:
            self._render_qc_multi()

    def _load_qc_lengths(self) -> None:
        if self._qc_is_multi():
            self._load_qc_multi_lengths()
            return
        run = self._qc_selected_run()
        rid = str(run.get("run_id") or "")
        method = str(run.get("method") or self._qc_method or "")
        fam = str(self.qc_family.value or "")
        if not rid or not fam:
            return
        levels = self._qc_evidence_levels()
        if method == "b2" and not levels:
            self.qc_lengths = {}
            self._clear_qc_visuals()
            self.qc_summary.value = ""
            self.qc_status.value = "Select at least one evidence level"
            return
        chart_overridden = "_render_qc_chart" in getattr(self, "__dict__", {})
        title = f"{fam} candidate length"

        def load():
            try:
                pairs = self.controller.family_qc_lengths(
                    method, rid, fam,
                    evidence_levels=levels if method == "b2" else None)
            except Exception as exc:  # noqa: BLE001
                return {"error": str(exc), "lengths": {}, "chart_src": None,
                        "chart_error": ""}
            lengths = {str(g): list(v.values()) for g, v in pairs.items()}
            chart_src = None
            chart_error = ""
            if not chart_overridden and lengths:
                try:
                    chart_src = _render_length_box_chart_src(lengths, title=title)
                except Exception as exc:  # noqa: BLE001
                    chart_error = str(exc)
            return {"error": "", "lengths": lengths, "chart_src": chart_src,
                    "chart_error": chart_error}

        def apply(data) -> None:
            if data["error"]:
                self.qc_status.value = f"Failed to read candidate sequences: {data['error']}"
                self.qc_lengths = {}
                self._render_qc()
                return
            self.qc_lengths = data["lengths"]
            self.qc_status.value = ""
            self._render_qc(chart_src=data["chart_src"],
                            chart_error=data["chart_error"])

        def on_error(exc: Exception) -> None:
            self.qc_status.value = f"Failed to read candidate sequences: {exc}"
            self.qc_lengths = {}
            self._render_qc()

        schedule_refresh(
            self, load, apply, on_error=on_error,
            token_attr="_qc_lengths_token", busy_attr="_qc_lengths_busy")

    def _load_qc_multi_lengths(self) -> None:
        """后台读取所有 family 的候选长度与 B1 参考计数，供热图使用。"""
        run = self._qc_selected_run()
        rid = str(run.get("run_id") or "")
        method = str(run.get("method") or self._qc_method or "")
        if not rid or method not in ("b1", "b2", "integrated"):
            return
        levels = self._qc_evidence_levels()
        if method == "b2" and not levels:
            self._qc_multi_lengths = {}
            self._qc_reference_counts = {}
            self._qc_multi_counts = {}
            self._qc_multi_export = {}
            self.qc_heatmap.visible = False
            self._set_qc_export_buttons(
                chart=False, count=False, table=False, heatmap=False)
            self.qc_status.value = "Select at least one evidence level"
            self._qc_update()
            return
        family_items = list(self._qc_family_items)

        def load():
            lengths: dict[str, dict[str, list[int]]] = {}
            errors: list[str] = []
            for fam, _label in family_items:
                try:
                    pairs = self.controller.family_qc_lengths(
                        method, rid, fam,
                        evidence_levels=levels if method == "b2" else None)
                    lengths[fam] = {
                        str(g): list(v.values())
                        for g, v in (pairs or {}).items()}
                except Exception as exc:  # noqa: BLE001
                    errors.append(f"{fam}: {exc}")
            reference: dict[str, int] = {}
            if method == "b1":
                getter = getattr(
                    self.controller, "family_qc_reference_counts", None)
                if callable(getter):
                    try:
                        reference = dict(getter(method, rid) or {})
                    except Exception as exc:  # noqa: BLE001
                        errors.append(f"reference: {exc}")
            return {"lengths": lengths, "reference": reference,
                    "error": "; ".join(errors)}

        def apply(data) -> None:
            self._qc_multi_lengths = data["lengths"]
            self._qc_reference_counts = data["reference"]
            self.qc_status.value = (
                f"Failed to read some QC data: {data['error']}"
                if data["error"] else "")
            self._render_qc_multi()

        def on_error(exc: Exception) -> None:
            self._qc_multi_lengths = {}
            self._qc_reference_counts = {}
            self.qc_status.value = f"Failed to read candidate sequences: {exc}"
            self._render_qc_multi()

        schedule_refresh(
            self, load, apply, on_error=on_error,
            token_attr="_qc_lengths_token", busy_attr="_qc_lengths_busy")

    def _qc_length_bounds(self) -> tuple[int, int]:
        from panvariome.gui.services_project_b1 import validate_protein_length_filter
        try:
            low = int(self.qc_min.value or 1)
            high = int(self.qc_max.value or 10000)
        except ValueError as exc:
            raise ValueError("Min/Max Length must be integers") from exc
        error = validate_protein_length_filter(low, high)
        if error:
            raise ValueError(error)
        return low, high

    def _qc_multi_matrix(self) -> tuple[dict[str, dict[str, int]], int, int]:
        """按当前长度过滤计算选中 Family × Genome 的保留计数矩阵。"""
        low, high = self._qc_length_bounds()
        counts: dict[str, dict[str, int]] = {}
        for fam, cb in self._qc_family_boxes.items():
            if not cb.value:
                continue
            by_genome = self._qc_multi_lengths.get(fam) or {}
            counts[fam] = {
                str(genome): sum(1 for v in lengths if low <= v <= high)
                for genome, lengths in by_genome.items()
            }
        return counts, low, high

    def _render_qc_multi(self) -> None:
        if not self._qc_is_multi():
            return
        if not self._qc_multi_lengths:
            self._clear_qc_visuals()
            self.qc_summary.value = "No candidate sequence length data"
            self._qc_update()
            return
        try:
            counts, low, high = self._qc_multi_matrix()
        except ValueError as exc:
            self.qc_status.value = str(exc)
            self._qc_update()
            return
        if not counts:
            self.qc_heatmap.visible = False
            self._qc_multi_counts = {}
            self._qc_multi_export = {}
            self._set_qc_export_buttons(
                chart=False, count=False, table=False, heatmap=False)
            self.qc_summary.value = "Select at least one family"
            self._qc_update()
            return
        show_reference = (
            self._qc_method == "b1" and bool(self.qc_show_reference.value)
            and bool(self._qc_reference_counts))
        title = "Family QC identified genes (multi-family)"
        self._qc_multi_counts = counts
        self._qc_multi_export = {
            "counts": counts,
            "reference": dict(self._qc_reference_counts) if show_reference else None,
            "show_reference": show_reference,
            "title": title,
        }
        genome_count = len({g for row in counts.values() for g in row})
        self.qc_summary.value = (
            f"{len(counts)} families × {genome_count} genomes · "
            f"length {low}–{high}")
        if "_render_qc_chart" in self.__dict__:
            # 测试用 monkeypatch 跳过 matplotlib 绘制
            self.qc_heatmap.visible = False
            self._set_qc_export_buttons(
                chart=False, count=False, table=False, heatmap=False)
            self._qc_update()
            return
        try:
            self.qc_heatmap.src = _render_qc_heatmap_src(
                counts,
                reference=self._qc_reference_counts if show_reference else None,
                show_reference=show_reference,
                title=title)
            self.qc_heatmap.visible = True
            self._set_qc_export_buttons(
                chart=False, count=False, table=False, heatmap=True)
        except Exception as exc:  # noqa: BLE001
            self.qc_heatmap.visible = False
            self._set_qc_export_buttons(
                chart=False, count=False, table=False, heatmap=False)
            self.qc_status.value = f"Heatmap generation failed: {exc}"
        self._qc_update()

    def _qc_rows(self) -> tuple[int, int, list[list[int]]]:
        low, high = self._qc_length_bounds()
        rows: list[list[int]] = []
        original = retained = 0
        for genome, lengths in self.qc_lengths.items():
            kept = [v for v in lengths if low <= v <= high]
            original += len(lengths)
            retained += len(kept)
            rows.append([genome, len(lengths), len(kept), len(lengths) - len(kept),
                         min(kept) if kept else 0, max(kept) if kept else 0])
        return original, retained, rows

    def _render_qc(self, *, chart_src: str | None = None,
                   chart_error: str = "") -> None:
        if not self.qc_lengths:
            self._clear_qc_visuals()
            self.qc_summary.value = "No candidate sequence length data"
            return
        try:
            original, retained, rows = self._qc_rows()
        except ValueError as exc:
            self.qc_status.value = str(exc)
            return
        self._qc_table_rows = [list(row) for row in rows]
        self.qc_table.rows = [ft.DataRow(cells=[ft.DataCell(ft.Text(str(v))) for v in row])
                              for row in rows]
        self.qc_summary.value = (
            f"{self.qc_family.value} · raw {original} · kept {retained} hits · "
            f"removed {original - retained} hits")
        chart_ok = False
        if chart_src is not None:
            self.qc_chart.src = chart_src
            self.qc_chart.visible = True
            chart_ok = True
        elif chart_error:
            self.qc_chart.visible = False
            self.qc_status.value = f"Chart generation failed: {chart_error}"
        else:
            self._render_qc_chart()
            chart_ok = bool(self.qc_chart.visible)
        count_ok = self._render_qc_count_chart(rows)
        self._set_qc_export_buttons(chart=chart_ok, count=count_ok,
                                    table=bool(rows))
        self._qc_update()

    def _render_qc_count_chart(self, rows: list[list[Any]]) -> bool:
        """按当前表格的 Retained 计数绘制各 Genome 鉴定基因数柱状图。"""
        if "_render_qc_chart" in self.__dict__:
            # 测试用 monkeypatch 跳过 matplotlib 绘制（沿用箱线图的开关）
            self._qc_counts = {}
            self.qc_count_chart.visible = False
            return False
        counts: dict[str, int] = {}
        for row in rows:
            try:
                counts[str(row[0])] = int(row[2])
            except (IndexError, TypeError, ValueError):
                continue
        self._qc_counts = counts
        if not counts:
            self.qc_count_chart.visible = False
            return False
        try:
            self.qc_count_chart.src = _render_count_bar_chart_src(
                counts,
                title=f"{self.qc_family.value} identified genes per genome")
            self.qc_count_chart.visible = True
            return True
        except Exception as exc:  # noqa: BLE001
            self.qc_count_chart.visible = False
            self.qc_status.value = f"Count chart generation failed: {exc}"
            return False

    def _render_qc_chart(self) -> None:
        try:
            self.qc_chart.src = _render_length_box_chart_src(
                self.qc_lengths,
                title=f"{self.qc_family.value} candidate length")
            self.qc_chart.visible = True
        except Exception as exc:  # noqa: BLE001
            self.qc_chart.visible = False
            self.qc_status.value = f"Chart generation failed: {exc}"

    async def _apply_qc_filter(self, _e):
        if self._qc_is_multi():
            self._render_qc_multi()
        else:
            self._load_qc_lengths()
        self._qc_update()

    async def _export_qc_filtered(self, _e):
        run = self._qc_selected_run()
        rid = str(run.get("run_id") or "")
        method = str(run.get("method") or self._qc_method or "")
        fam = str(self.qc_family.value or "")
        if not rid or not fam or method not in ("b1", "b2", "integrated"):
            self.notify("Select Run and Family first", error=True); return
        try:
            low = int(self.qc_min.value or 1)
            high = int(self.qc_max.value or 10000)
        except ValueError:
            self.notify("Min/Max Length must be integers", error=True); return
        levels = self._qc_evidence_levels()
        if method == "b2" and not levels:
            self.notify("Select at least one evidence level", error=True); return
        try:
            info = await asyncio.to_thread(
                self.controller.family_qc_export_filtered,
                method, rid, fam, low, high,
                evidence_levels=levels if method == "b2" else None)
        except Exception as exc:  # noqa: BLE001
            self.notify(f"Export failed: {exc}", error=True); return
        out_dir = str(info.get("out_dir") or "")
        self.qc_status.value = (
            f"Exported {info.get('retained', 0)} rows ({method.upper()} {fam}):{out_dir}")
        self.notify(f"Exported filtered results ({method.upper()} {fam}): {out_dir}")
        self._qc_update()

    def _qc_family_slug(self) -> str:
        fam = str(self.qc_family.value or "").strip()
        slug = _safe_dir_label(fam) if fam else ""
        return slug or "family_qc"

    async def _save_qc_export(self, file_name: str, ext: str, data: bytes,
                              *, label: str) -> None:
        try:
            path = await self._picker().save_file(
                dialog_title=f"Save {label}",
                file_name=file_name,
                file_type=ft.FilePickerFileType.CUSTOM,
                allowed_extensions=[ext],
                src_bytes=data)
        except Exception as exc:  # noqa: BLE001
            self.qc_status.value = f"Export failed: {exc}"
            self.notify(f"Export failed: {exc}", error=True)
            self._qc_update()
            return
        if not path:
            return
        try:
            target = Path(path)
            if target.exists() and target.stat().st_size == 0:
                target.write_bytes(data)
            size = target.stat().st_size if target.exists() else len(data)
            if size <= 0:
                raise OSError("Exported file is still 0 bytes")
            self.qc_status.value = f"Exported {path} ({size} bytes)"
            self.notify(f"Exported {ext.upper()}: {target.name}")
        except Exception as exc:  # noqa: BLE001
            self.qc_status.value = f"Export failed: {exc}"
            self.notify(f"Export failed: {exc}", error=True)
        self._qc_update()

    async def _export_qc_chart_svg(self, _e):
        await self._export_qc_plot("svg")

    async def _export_qc_chart_pdf(self, _e):
        await self._export_qc_plot("pdf")

    async def _export_qc_plot(self, fmt: str) -> None:
        if not self.qc_lengths:
            self.notify("No Family QC length chart to export", error=True)
            return
        title = f"{self.qc_family.value} candidate length"
        try:
            data = await asyncio.to_thread(
                _qc_figure_export_bytes, "length_box", dict(self.qc_lengths),
                title=title, fmt=fmt)
        except Exception as exc:  # noqa: BLE001
            self.qc_status.value = f"Export failed: {exc}"
            self.notify(f"Export failed: {exc}", error=True)
            self._qc_update()
            return
        await self._save_qc_export(
            f"{self._qc_family_slug()}_candidate_length.{fmt}", fmt, data,
            label=f"Family QC length chart {fmt.upper()}")

    async def _export_qc_chart_csv(self, _e):
        if not self.qc_lengths:
            self.notify("No Family QC length chart data to export", error=True)
            return
        frame = pd.DataFrame(
            [(str(genome), int(length))
             for genome, lengths in self.qc_lengths.items()
             for length in lengths],
            columns=["Genome", "Length"])
        data = frame.to_csv(index=False).encode("utf-8-sig")
        await self._save_qc_export(
            f"{self._qc_family_slug()}_candidate_length_data.csv", "csv", data,
            label="Family QC length data CSV")

    async def _export_qc_count_svg(self, _e):
        await self._export_qc_count_plot("svg")

    async def _export_qc_count_pdf(self, _e):
        await self._export_qc_count_plot("pdf")

    async def _export_qc_count_plot(self, fmt: str) -> None:
        if not self._qc_counts:
            self.notify("No Family QC count chart to export", error=True)
            return
        title = f"{self.qc_family.value} identified genes per genome"
        try:
            data = await asyncio.to_thread(
                _qc_figure_export_bytes, "count_bar", dict(self._qc_counts),
                title=title, fmt=fmt)
        except Exception as exc:  # noqa: BLE001
            self.qc_status.value = f"Export failed: {exc}"
            self.notify(f"Export failed: {exc}", error=True)
            self._qc_update()
            return
        await self._save_qc_export(
            f"{self._qc_family_slug()}_gene_count.{fmt}", fmt, data,
            label=f"Family QC gene count chart {fmt.upper()}")

    async def _export_qc_count_csv(self, _e):
        if not self._qc_counts:
            self.notify("No Family QC count chart data to export", error=True)
            return
        frame = pd.DataFrame(
            [(str(genome), int(count)) for genome, count in self._qc_counts.items()],
            columns=["Genome", "Retained_Count"])
        data = frame.to_csv(index=False).encode("utf-8-sig")
        await self._save_qc_export(
            f"{self._qc_family_slug()}_gene_count_data.csv", "csv", data,
            label="Family QC gene count data CSV")

    async def _export_qc_table_csv(self, _e):
        if not self._qc_table_rows:
            self.notify("No Family QC table to export", error=True)
            return
        frame = pd.DataFrame(
            self._qc_table_rows,
            columns=["Genome", "Original", "Retained", "Removed", "Min", "Max"])
        data = frame.to_csv(index=False).encode("utf-8-sig")
        await self._save_qc_export(
            f"{self._qc_family_slug()}_family_qc_summary.csv", "csv", data,
            label="Family QC table CSV")

    async def _export_qc_heatmap_svg(self, _e):
        await self._export_qc_heatmap_plot("svg")

    async def _export_qc_heatmap_pdf(self, _e):
        await self._export_qc_heatmap_plot("pdf")

    async def _export_qc_heatmap_plot(self, fmt: str) -> None:
        payload = self._qc_multi_export
        if not payload.get("counts"):
            self.notify("No Family QC heatmap to export", error=True)
            return
        try:
            data = await asyncio.to_thread(
                _qc_figure_export_bytes, "family_heatmap", payload,
                title=str(payload.get("title") or "Family QC identified genes"),
                fmt=fmt)
        except Exception as exc:  # noqa: BLE001
            self.qc_status.value = f"Export failed: {exc}"
            self.notify(f"Export failed: {exc}", error=True)
            self._qc_update()
            return
        await self._save_qc_export(
            f"family_qc_multi_heatmap.{fmt}", fmt, data,
            label=f"Family QC multi-family heatmap {fmt.upper()}")

    async def _export_qc_heatmap_csv(self, _e):
        counts = self._qc_multi_counts
        if not counts:
            self.notify("No Family QC heatmap data to export", error=True)
            return
        payload = self._qc_multi_export
        show_ref = bool(payload.get("show_reference"))
        reference = payload.get("reference") or {}
        genomes = sorted({g for row in counts.values() for g in row})
        columns = ["Family"] + genomes + (["Reference"] if show_ref else [])
        rows = []
        for fam, row in counts.items():
            values: list[Any] = [fam] + [row.get(g, "") for g in genomes]
            if show_ref:
                values.append(reference.get(fam, ""))
            rows.append(values)
        frame = pd.DataFrame(rows, columns=columns)
        data = frame.to_csv(index=False).encode("utf-8-sig")
        await self._save_qc_export(
            "family_qc_multi_counts.csv", "csv", data,
            label="Family QC multi-family counts CSV")


def _dep_row(name: str, status: str, version: str, detail: str,
             group: str = "External tools") -> dict[str, str]:
    return {"name": name, "status": status, "version": version,
            "detail": detail, "group": group}


def collect_dependency_rows() -> list[dict[str, str]]:
    """返回 Settings 页依赖自检结果; 纯函数, 便于 CLI/测试复用。"""
    from panvariome.core import apppaths, toolconfig
    from panvariome.gui import services_syri
    from panvariome.integrations import (
        blast, diamond, famsa, hmmer, iqtree, mafft, mcscanx, minimap2_runtime,
    )
    from panvariome.integrations import orthofinder_runtime as ofr

    rows: list[dict[str, str]] = []
    app_dir = apppaths.app_dir().resolve()

    def bundled(path: str | Path | None) -> bool:
        if not path:
            return False
        try:
            Path(path).resolve().relative_to(app_dir)
            return True
        except (OSError, ValueError):
            return False

    # minimap2
    try:
        exe = minimap2_runtime.locate_minimap2()
        version = minimap2_runtime.get_minimap2_version()
        rows.append(_dep_row("minimap2", "OK", version,
                             f"{exe} · " + ("Bundled" if bundled(exe) else "External path"), "SV Analysis"))
    except Exception as exc:  # noqa: BLE001
        rows.append(_dep_row("minimap2", "MISSING", "", str(exc), "SV Analysis"))

    # syRI Runtime
    try:
        info = services_syri.check_syri_runtime()
        status = "OK" if info.get("overall") == "PASS" else "WARN"
        verification = info.get("verification") or {}
        detail = f"Python {info.get('python', '?')} · {verification.get('files', '?')} validation files"
        for check in info.get("checks") or []:
            if check.get("status") not in ("PASS", None):
                detail += f" · {check.get('name')}: {check.get('status')}"
        rows.append(_dep_row("SyRI Runtime", status, "1.8.2", detail, "SV Analysis"))
    except Exception as exc:  # noqa: BLE001
        rows.append(_dep_row("SyRI Runtime", "ERROR", "", str(exc), "SV Analysis"))

    # DIAMOND (B1/OG)
    try:
        info = diamond.status()
        if info.get("found"):
            p = info.get("path") or ""
            rows.append(_dep_row("DIAMOND", "OK", info.get("version") or "Unknown version",
                                 f"{p} · " + ("Bundled" if bundled(p) else "External path"), "Homology/OG"))
        else:
            rows.append(_dep_row("DIAMOND", "MISSING", "", "Not found", "Homology/OG"))
    except Exception as exc:  # noqa: BLE001
        rows.append(_dep_row("DIAMOND", "ERROR", "", str(exc), "Homology/OG"))

    # HMMER: B2 需要 hmmsearch / hmmbuild / hmmpress; hmmstat 用于模型长度兜底
    try:
        hm = hmmer.status()
    except Exception as exc:  # noqa: BLE001
        hm = {}
        rows.append(_dep_row("HMMER", "ERROR", "", str(exc), "B2 Pfam"))
    for name in ("hmmsearch", "hmmbuild", "hmmpress", "hmmstat"):
        info = (hm.get(name) or {}) if isinstance(hm, dict) else {}
        if info.get("found"):
            p = str(info.get("path") or "")
            rows.append(_dep_row(f"HMMER · {name}", "OK", info.get("version") or "Unknown version",
                                 f"{p} · " + ("Bundled" if bundled(p) else "External path"), "B2 Pfam"))
        else:
            status = "MISSING" if name in ("hmmsearch", "hmmbuild", "hmmpress") else "WARN"
            rows.append(_dep_row(f"HMMER · {name}", status, "", "Not found", "B2 Pfam"))

    # MCScanX 与 duplicate_gene_classifier
    try:
        info = mcscanx.status()
        if info.get("found"):
            p = str(info.get("path") or "")
            ver = info.get("version") or info.get("version_note") or "Unknown version"
            rows.append(_dep_row("MCScanX", "OK", ver,
                                 f"{p} · " + ("Bundled" if bundled(p) else "External path"), "Synteny"))
        else:
            rows.append(_dep_row("MCScanX", "MISSING", "", "Not found", "Synteny"))
    except Exception as exc:  # noqa: BLE001
        rows.append(_dep_row("MCScanX", "ERROR", "", str(exc), "Synteny"))
    try:
        exe = toolconfig.bundled_tool_path("duplicate_gene_classifier")
        if exe is not None:
            rows.append(_dep_row("duplicate_gene_classifier", "OK", "", str(exe), "Synteny"))
        else:
            rows.append(_dep_row("duplicate_gene_classifier", "WARN", "", "Not found", "Synteny"))
    except Exception as exc:  # noqa: BLE001
        rows.append(_dep_row("duplicate_gene_classifier", "ERROR", "", str(exc), "Synteny"))

    # OrthoFinder Runtime (Python + OrthoFinder + MCL + DIAMOND)
    try:
        root = ofr.default_runtime_root()
        info = ofr.locate_runtime()
        versions = ofr.collect_versions(info)
        detail = (f"{root} · Python {versions.python} · OF {versions.orthofinder}"
                  f" · MCL {str(versions.mcl).split()[0]}")
        rows.append(_dep_row("OrthoFinder Runtime", "OK", versions.orthofinder,
                             detail, "OG Analysis"))
    except Exception as exc:  # noqa: BLE001
        rows.append(_dep_row("OrthoFinder Runtime", "MISSING", "", str(exc), "OG Analysis"))

    # Optional工作流工具: 缺失不阻断 B1/OG/SV
    for group, module in (("Optional", blast), ("Optional", mafft), ("Optional", famsa), ("Optional", iqtree)):
        try:
            info = module.status()
            iterable = info.values() if isinstance(info, dict) and "name" not in info else [info]
            for entry in iterable:
                if not isinstance(entry, dict) or not entry.get("name"):
                    continue
                name = str(entry["name"])
                p = str(entry.get("path") or "")
                if entry.get("found"):
                    rows.append(_dep_row(name, "OK",
                                         entry.get("version") or entry.get("version_note") or "Unknown version",
                                         p + (" · bundled" if bundled(p) else " · external path"), group))
                else:
                    rows.append(_dep_row(name, "WARN", "", "Not found (optional workflow requirement)", group))
        except Exception as exc:  # noqa: BLE001
            rows.append(_dep_row(module.__name__.rsplit(".", 1)[-1], "WARN", "", str(exc), "Optional"))
    return rows


class SettingsView(ft.Container):
    def __init__(self, controller: ProjectController, notify) -> None:
        super().__init__(expand=True, padding=12)
        self.controller = controller
        self.notify = notify
        self.info = ft.Text("", selectable=True, size=11)
        self.summary = ft.Text("Dependency check: not run", size=13, weight=ft.FontWeight.BOLD)
        self.dep_table = ft.DataTable(
            columns=[
                ft.DataColumn(ft.Text("Component", weight=ft.FontWeight.BOLD)),
                ft.DataColumn(ft.Text("Status", weight=ft.FontWeight.BOLD)),
                ft.DataColumn(ft.Text("Version", weight=ft.FontWeight.BOLD)),
                ft.DataColumn(ft.Text("Location / Description", weight=ft.FontWeight.BOLD)),
            ],
            rows=[],
            column_spacing=12,
            width=1100,
        )
        self._checking = False
        self.content = ft.Column([
            ft.Text("Settings", size=24, weight=ft.FontWeight.BOLD),
            ft.Text("Automatically detect bundled dependencies; paths are read-only and tool editing is available in the stable release."),
            ft.FilledButton("Refresh", on_click=lambda _e: self.refresh()),
            self.info,
            self.summary,
            ft.Container(self.dep_table, expand=True),
        ], scroll=ft.ScrollMode.AUTO, spacing=10)

    def refresh(self):
        from panvariome.core import apppaths

        lines = [
            f"App dir: {apppaths.app_dir()}",
            f"Config dir: {apppaths.config_dir()}",
            f"Logs dir: {apppaths.logs_dir()}",
            f"Cache dir: {apppaths.cache_dir()}",
            f"Project root: {self.controller.root or 'Not open'}",
        ]
        self.info.value = "\n".join(lines)
        if self.page is None:
            self._apply_dependency_rows(collect_dependency_rows())
            return
        if self._checking:
            return
        self._checking = True
        self.summary.value = "Dependency check: checking..."
        self.summary.color = ft.Colors.BLUE_700
        self.page.update()
        self.page.run_task(self._refresh_dependencies)

    async def _refresh_dependencies(self):
        try:
            rows = await asyncio.to_thread(collect_dependency_rows)
            self._apply_dependency_rows(rows)
        except Exception as exc:  # noqa: BLE001
            self.summary.value = f"Dependency check failed: {exc}"
            self.summary.color = ft.Colors.RED_700
        finally:
            self._checking = False
            if self.page is not None:
                self.page.update()

    def _apply_dependency_rows(self, rows: list[dict[str, str]]):
        colors = {
            "OK": ft.Colors.GREEN_700,
            "WARN": ft.Colors.ORANGE_900,
            "MISSING": ft.Colors.RED_700,
            "ERROR": ft.Colors.RED_900,
        }
        self.dep_table.rows = [
            ft.DataRow(cells=[
                ft.DataCell(ft.Text(f"{row['group']} · {row['name']}", size=11)),
                ft.DataCell(ft.Text(row["status"], size=11, weight=ft.FontWeight.BOLD,
                                    color=colors.get(row["status"], ft.Colors.GREY_700))),
                ft.DataCell(ft.Text(row["version"], size=10, selectable=True)),
                ft.DataCell(ft.Text(row["detail"], size=10, selectable=True)),
            ])
            for row in rows
        ]
        missing = [r for r in rows if r["status"] in ("MISSING", "ERROR")]
        warn = [r for r in rows if r["status"] == "WARN"]
        ok = [r for r in rows if r["status"] == "OK"]
        self.summary.value = (
            f"Dependency check: {len(ok)} OK · {len(warn)} warnings · "
            f"{len(missing)} missing/error"
            + (f"; missing: {', '.join(r['name'] for r in missing)}" if missing else "")
        )
        self.summary.color = (ft.Colors.RED_700 if missing else
                              ft.Colors.ORANGE_900 if warn else ft.Colors.GREEN_700)
        if self.page is not None:
            self.page.update()


class LogsView(ft.Container):
    def __init__(self, controller: ProjectController, notify) -> None:
        super().__init__(expand=True, padding=12)
        self.controller = controller
        self.notify = notify
        self.choice = ft.Dropdown(label="Log file", options=[])
        self.text = ft.TextField(multiline=True, min_lines=15, max_lines=30, read_only=True)
        self.content = ft.Column([
            ft.Text("Run Logs", size=24, weight=ft.FontWeight.BOLD),
            ft.Row([self.choice, ft.FilledButton("Refresh", on_click=lambda _e: self.refresh())], wrap=True),
            self.text,
        ], expand=True, spacing=10)
        self.choice.on_select = lambda _e: self._load()

    def refresh(self):
        def load():
            from panvariome.core import apppaths
            d = apppaths.logs_dir()
            files = sorted(d.glob("*.log"), key=lambda p: p.stat().st_mtime, reverse=True)[:30] if d.is_dir() else []
            selected = str(self.choice.value or "") or (str(files[0]) if files else "")
            text = ""
            if selected:
                try:
                    text = Path(selected).read_text(encoding="utf-8", errors="replace")[-100000:]
                except Exception as exc:  # noqa: BLE001
                    text = f"Read failed: {exc}"
            return files, selected, text

        def apply(data) -> None:
            files, selected, text = data
            self.choice.options = [ft.DropdownOption(key=str(p), text=p.name) for p in files]
            self.choice.value = selected
            self.text.value = text
            safe_update(self, self.choice, self.text)

        def on_error(exc: Exception) -> None:
            self.text.value = f"Refresh failed: {exc}"
            safe_update(self, self.text)

        schedule_refresh(self, load, apply, on_error=on_error)

    def _load(self):
        path = Path(str(self.choice.value or ""))

        def load():
            try:
                return path.read_text(encoding="utf-8", errors="replace")[-100000:]
            except Exception as exc:  # noqa: BLE001
                return f"Read failed: {exc}"

        def apply(text: str) -> None:
            self.text.value = text
            safe_update(self, self.text)

        schedule_refresh(self, load, apply)


class B1View(ft.Container):
    def __init__(self, controller: ProjectController, notify) -> None:
        super().__init__(expand=True, padding=12)
        self.controller = controller
        self.notify = notify
        self.family_entries: list[dict[str, Any]] = []
        self.family_files: list[str] = []
        self.ref_proteome = ""
        self.ref_species = ft.TextField(label="Reference Species", width=240)
        self.proteome_label = ft.Text("No Reference Proteome selected (required for B1)")
        self.ref_info = ft.Text("")
        self.genome_checks: list[tuple[str, ft.Checkbox]] = []
        self._pickers: list[ft.FilePicker] = []
        self._busy = False
        self._cancel = threading.Event()
        self._runs: list[dict[str, Any]] = []
        self._history_view: list[dict[str, Any]] = []
        self._selected_run_id = ""
        self.status = ft.Text("Ready")
        self.log = ft.TextField(multiline=True, min_lines=5, max_lines=12, read_only=True)
        self.progress = ft.ProgressBar(value=0)

        self.family_list = ft.Column(spacing=4)
        self.family_container = ft.Container(
            height=190,
            content=ft.Column([self.family_list], scroll=ft.ScrollMode.ALWAYS, spacing=4))
        self.genome_list = ft.Column(spacing=2)
        self.output_dir = ft.TextField(label="Output Folder (leave empty to use <project>/B1_results)", expand=True)
        self.force = ft.Checkbox(label="Force Rerun", value=False)
        self.btn_select_all = ft.OutlinedButton("Select All Prepared Genomes", on_click=self._select_all_genomes)
        self.btn_add = ft.OutlinedButton("Add Family Files", on_click=self._pick_families)
        self.btn_validate = ft.FilledButton("Validate References", on_click=self._validate_families)
        self.btn_save = ft.OutlinedButton("Save B1 Config", on_click=self._save_config)
        self.btn_run = ft.FilledButton("Run B1", on_click=self._run)
        self.btn_cancel = ft.OutlinedButton("Cancel", on_click=self._cancel_run, disabled=True)

        self.param_edits: dict[str, ft.TextField] = {}
        for name, default in B1_PARAM_DEFAULTS.items():
            self.param_edits[name] = ft.TextField(
                label=B1_PARAM_LABELS.get(name, name), value=default, width=180)
        for name, default in B1_REVERSE_DEFAULTS.items():
            self.param_edits[name] = ft.TextField(label=name, value=default, width=190)
        self.params_expander = ft.ExpansionTile(
            title="Forward / Reverse BLASTP Parameters",
            controls=[ft.Column([
                ft.Text("Forward", weight=ft.FontWeight.BOLD),
                ft.Row([self.param_edits[n] for n in B1_PARAM_DEFAULTS], wrap=True),
                ft.Text("Reverse", weight=ft.FontWeight.BOLD),
                ft.Row([self.param_edits[n] for n in B1_REVERSE_DEFAULTS], wrap=True),
            ], spacing=6)], expanded=False, maintain_state=True)
        self.candidate_strategy = ft.Dropdown(
            label="Candidate Strategy",
            value=B1_CANDIDATE_STRATEGY_DEFAULT,
            width=390,
            options=[ft.DropdownOption(key=key, text=text)
                     for key, text in B1_CANDIDATE_STRATEGY_OPTIONS])
        self.candidate_strategy_hint = ft.Text(
            "Strict RBH only keeps Strict_RBH relations whose reverse best hit "
            "exactly equals the forward reference gene (not merely a member of "
            "the same family); one reference may match multiple candidates. Raw "
            "RBH classification remains available.",
            size=11, color=ft.Colors.GREY_700)

        self.status_table = ft.DataTable(columns=[
            ft.DataColumn(ft.Text(c)) for c in
            ("Genome_ID", "B1 Status", "Reference Family", "Hits",
             "Last Run", "Results", "Error")], rows=[])
        self.history_kind = ft.Dropdown(
            label="History type", value="batch",
            options=[ft.DropdownOption(key="batch", text="B1Batch (one Run = one Task ID)"),
                     ft.DropdownOption(key="all", text="All types")])
        self.history_status = ft.Dropdown(
            label="History status", value="all",
            options=[ft.DropdownOption(key=s, text=s) for s in
                     ("all", "succeeded", "failed", "running", "pending", "cancelled", "partial")])
        self.history_table = ft.DataTable(columns=[
            ft.DataColumn(ft.Text(c)) for c in
            ("Action", "Task ID", "Type", "Status", "Families", "Genomes",
             "Tasks", "Created", "Completed", "Summary", "Warnings")], rows=[])
        self.history_detail = ft.TextField(multiline=True, min_lines=5, max_lines=12, read_only=True)
        self.btn_open_report = ft.OutlinedButton("Open Report", on_click=self._open_report)
        self.btn_open_dir = ft.OutlinedButton("Open Run Folder", on_click=self._open_run_dir)
        self.btn_open_export = ft.OutlinedButton("Open Exports", on_click=self._open_exports)
        self.btn_refresh = ft.OutlinedButton("Refresh History", on_click=lambda _e: self.refresh())

        self.content = ft.Column([
            ft.Text("B1 Sequence", size=24, weight=ft.FontWeight.BOLD),
            ft.Text("Family Reference FASTA + Reference Proteome + prepared Genome; one FASTA is one family by default."),
            ft.Row([
                self.ref_species, self.proteome_label,
                ft.OutlinedButton("Select Reference Proteome", on_click=self._pick_proteome),
                self.btn_validate,
            ], wrap=True, vertical_alignment=ft.CrossAxisAlignment.CENTER),
            ft.Row([
                ft.Column([
                    ft.Text("Family Reference Files", weight=ft.FontWeight.BOLD),
                    ft.Row([self.btn_add], wrap=True),
                    self.family_container, self.ref_info,
                ], expand=3, expand_loose=True, spacing=6),
                ft.VerticalDivider(width=1),
                ft.Column([
                    ft.Text("Target genomes (prepared only)", weight=ft.FontWeight.BOLD),
                    ft.Row([self.btn_select_all], wrap=True),
                    ft.Container(height=190, content=ft.Column(
                        [self.genome_list], scroll=ft.ScrollMode.ALWAYS)),
                ], expand=1, expand_loose=True, spacing=6),
            ], expand=True, vertical_alignment=ft.CrossAxisAlignment.START),
            self.params_expander,
            ft.Row([self.candidate_strategy], wrap=True),
            self.candidate_strategy_hint,
            ft.Row([self.output_dir, ft.OutlinedButton("Select output directory", on_click=self._pick_output)]),
            ft.Row([self.btn_save, self.btn_run, self.btn_cancel, self.force], wrap=True),
            self.progress, self.status, self.log,
            ft.Text("B1 Run Status", size=16, weight=ft.FontWeight.BOLD),
            ft.Container(height=150, content=ft.Column(
                [ft.Row([self.status_table], scroll=ft.ScrollMode.ALWAYS)],
                scroll=ft.ScrollMode.ALWAYS)),
            ft.Text("B1 History (unified)", size=16, weight=ft.FontWeight.BOLD),
            ft.Row([self.history_kind, self.history_status, self.btn_refresh,
                    self.btn_open_report, self.btn_open_dir, self.btn_open_export], wrap=True),
            ft.Container(height=180, content=ft.Column(
                [ft.Row([self.history_table], scroll=ft.ScrollMode.ALWAYS)],
                scroll=ft.ScrollMode.ALWAYS)),
            self.history_detail,
        ], scroll=ft.ScrollMode.AUTO, spacing=10)

    def _picker(self):
        fp = ft.FilePicker(); self._pickers.append(fp)
        if fp not in self.page.services: self.page.services.append(fp)
        return fp

    async def _pick_families(self, _e):
        fp = self._picker(); files = await fp.pick_files(allow_multiple=True, allowed_extensions=PROTEIN_FILTER)
        existing = {Path(e["reference_fasta"]).resolve().as_posix().casefold()
                    for e in self.family_entries if e.get("reference_fasta")}
        for path in _file_paths(files):
            key = Path(path).resolve().as_posix().casefold()
            if key in existing:
                continue
            existing.add(key)
            self.family_entries.append({
                "family_id": Path(path).stem, "family_name": Path(path).stem,
                "reference_fasta": path, "n_records": 0, "n_matched": 0,
                "n_unmatched": 0, "validation_status": "Needs validation",
                "errors": [], "enabled": True,
            })
        self.family_files = [e["reference_fasta"] for e in self.family_entries]
        self._render_family_entries()
        self.page.update()

    async def _pick_proteome(self, _e):
        fp = self._picker(); files = await fp.pick_files(allow_multiple=False, allowed_extensions=PROTEIN_FILTER)
        self.ref_proteome = _file_paths(files)[0] if files else ""
        self.proteome_label.value = self.ref_proteome or "Not selected"
        self.page.update()
        if self.ref_proteome and self.family_entries:
            await self._validate_families(_e)

    async def _pick_output(self, _e):
        fp = self._picker(); path = await fp.get_directory_path()
        if path:
            self.output_dir.value = path
            self.page.update()

    def _family_values(self) -> list[dict[str, Any]]:
        out = []
        for entry in self.family_entries:
            edit = entry.get("name_edit")
            name = str(edit.value if edit is not None else entry.get("family_name") or "").strip()
            entry["family_name"] = name or Path(str(entry.get("reference_fasta") or "")).stem
            entry["family_id"] = entry["family_name"]
            out.append({**entry,
                        "family_id": entry["family_id"],
                        "family_name": entry["family_name"]})
        return out

    def _render_family_entries(self) -> None:
        controls = []
        for index, entry in enumerate(self.family_entries):
            enabled = ft.Checkbox(value=bool(entry.get("enabled", True)))
            entry["enabled_box"] = enabled
            name = str(entry.get("family_name") or "")
            edit = ft.TextField(value=name, width=150, dense=True)
            edit.on_change = lambda _e, e=entry: self._on_family_name_changed(e)
            entry["name_edit"] = edit
            status = str(entry.get("validation_status") or "")
            detail = f"{entry.get('n_records', 0)} seq · matched {entry.get('n_matched', 0)}/{entry.get('n_records', 0)} · {status}"
            errors = entry.get("errors") or []
            if errors:
                detail += f" · {str(errors[0])[:80]}"
            controls.append(ft.Row([
                enabled, edit,
                ft.Text(str(entry.get("reference_fasta") or ""), size=11,
                        color=ft.Colors.GREY_700, width=300),
                ft.Text(detail, size=11, width=330),
                ft.IconButton(ft.Icons.DELETE_OUTLINE, tooltip="Remove Family",
                              on_click=lambda _e, i=index: self._remove_family(i)),
            ], wrap=True))
        self.family_list.controls = controls or [ft.Text("No families added; select Family FASTA")]
        self.page.update()

    def _on_family_name_changed(self, entry: dict[str, Any]) -> None:
        entry["validation_status"] = "Needs validation"
        entry["family_name"] = str(entry["name_edit"].value or "")
        entry["family_id"] = entry["family_name"]
        self.page.update()

    def _remove_family(self, index: int) -> None:
        if 0 <= index < len(self.family_entries):
            self.family_entries.pop(index)
            self.family_files = [e["reference_fasta"] for e in self.family_entries]
            self._render_family_entries()
            self.page.update()

    def _select_all_genomes(self, _e):
        for _, cb in self.genome_checks:
            cb.value = True
        self.page.update()

    async def _validate_families(self, _e) -> bool:
        self.family_entries = self._family_values()
        if not self.family_entries:
            self.ref_info.value = "Add at least one Family FASTA first"
            self.page.update(); return False
        if not self.ref_proteome:
            self.ref_info.value = "Select a Reference Proteome before validation"
            self.page.update(); return False
        families = [{"family_name": e["family_name"], "reference_fasta": e["reference_fasta"]}
                    for e in self.family_entries]
        self.ref_info.value = "Checking Family ID and Reference Proteome..."
        self.page.update()
        try:
            checked = await asyncio.to_thread(
                self.controller.validate_b1_families, families, self.ref_proteome,
                reference_species_name=self.ref_species.value.strip())
            rows = list(checked.get("families") or [])
            for entry, row in zip(self.family_entries, rows):
                entry.update({k: row.get(k) for k in (
                    "n_records", "n_matched", "n_unmatched", "validation_status", "errors")})
                entry["errors"] = list(row.get("errors") or [])
            self._render_family_entries()
            if checked.get("ok"):
                matched = sum(int(e.get("n_matched") or 0) for e in self.family_entries)
                n = sum(int(e.get("n_records") or 0) for e in self.family_entries)
                self.ref_info.value = f"Valid · {len(self.family_entries)} families · reference matched {matched}/{n}"
            else:
                self.ref_info.value = "Invalid: " + "; ".join((checked.get("errors") or [])[:8])
            self.page.update()
            return bool(checked.get("ok"))
        except Exception as exc:  # noqa: BLE001
            self.ref_info.value = f"Family validation failed: {exc}"
            self.page.update(); return False

    def _params_from_form(self) -> tuple[dict[str, Any], dict[str, Any]]:
        forward: dict[str, Any] = {}
        reverse: dict[str, Any] = {}
        for name, edit in self.param_edits.items():
            raw = str(edit.value or "").strip()
            if raw == "":
                continue
            try:
                if name in B1_INT_PARAMS:
                    value: Any = int(raw)
                elif name in B1_FLOAT_PARAMS:
                    value = float(raw)
                else:
                    value = raw
            except ValueError as exc:
                raise ValueError(f"B1 parameter {name} is not a valid number: {raw}") from exc
            if name in {"evalue"} and not (value > 0):
                raise ValueError("B1 E-value must be > 0")
            if name == "max_target_seqs" and value < 1:
                raise ValueError("B1 retained entries must be an integer >= 1")
            if name in {"min_identity", "min_qcov", "min_scov"} and not (0 <= value <= 100):
                raise ValueError(f"B1 {name} must be between 0 and 100 (%)")
            if name.startswith("reverse_"):
                reverse[name] = value
            else:
                forward[name] = value
        return forward, reverse

    async def _save_config(self, _e) -> bool:
        self.family_entries = self._family_values()
        if not self.family_entries:
            self.status.value = "Add at least one Family FASTA first"
            self.page.update(); return False
        if not self.ref_proteome:
            self.status.value = "Reference Proteome FASTA is missing; required for B1"
            self.page.update(); return False
        try:
            forward, reverse = self._params_from_form()
            # 隐藏的技术参数保留当前配置值（或默认值），避免保存时被重置
            try:
                current_params = dict((self.controller.b1_config().get("params") or {}))
            except Exception:  # noqa: BLE001
                current_params = {}
            for hidden in B1_HIDDEN_FORWARD_PARAMS:
                if hidden in current_params and hidden not in forward:
                    forward[hidden] = current_params[hidden]
            families = [{"family_name": e["family_name"], "reference_fasta": e["reference_fasta"]}
                        for e in self.family_entries]
            await asyncio.to_thread(
                self.controller.save_b1_config,
                families[0]["reference_fasta"], families=families,
                reference_proteome=self.ref_proteome,
                reference_proteome_label=self.ref_species.value.strip(),
                params=forward, reverse_params=reverse,
                candidate_strategy=(
                    B1_CANDIDATE_STRATEGY_ALIASES.get(
                        str(self.candidate_strategy.value or "").strip(),
                        str(self.candidate_strategy.value or "").strip())
                    or B1_CANDIDATE_STRATEGY_DEFAULT))
            self.status.value = "B1 configuration and parameters saved"
            self.page.update(); return True
        except Exception as exc:  # noqa: BLE001
            self.status.value = f"Save failed: {exc}"
            self.page.update(); return False

    def refresh(self):
        def load():
            has_project = bool(self.controller.has_project())
            prepared = self.controller.b1_prepared_genomes() if has_project else []
            cfg = None
            runs: list[dict[str, Any]] = []
            history_error = ""
            default_out_dir = ""
            if has_project:
                try:
                    cfg = self.controller.b1_config()
                except Exception:  # noqa: BLE001
                    cfg = None
                try:
                    runs = list(self.controller.b1_runs())
                except Exception as exc:  # noqa: BLE001
                    history_error = str(exc)
                if not self.output_dir.value:
                    try:
                        default_out_dir = self.controller.b1_output_dir() or str(
                            Path(str(self.controller.root or "")) / "B1_results")
                    except Exception:  # noqa: BLE001
                        default_out_dir = ""
            return {
                "has_project": has_project,
                "prepared": prepared,
                "cfg": cfg,
                "runs": runs,
                "history_error": history_error,
                "default_out_dir": default_out_dir,
            }

        def apply(data) -> None:
            self.genome_checks = []
            self.genome_list.controls = [
                self._make_genome_check(str(row.get("genome_id")))
                for row in data["prepared"]
            ] or [ft.Text("No prepared genomes")]
            if data["has_project"] and data["cfg"] is not None:
                cfg = data["cfg"]
                try:
                    self.ref_species.value = str(cfg.get("reference_proteome_label") or self.ref_species.value or "")
                    rp = str(cfg.get("reference_proteome") or "")
                    if rp:
                        self.ref_proteome = rp
                        self.proteome_label.value = rp
                    if not self.family_entries:
                        self.family_entries = [{
                            "family_id": f.get("family_name") or f.get("family_id"),
                            "family_name": f.get("family_name") or "",
                            "reference_fasta": f.get("reference_fasta") or "",
                            "n_records": f.get("n_records", 0),
                            "n_matched": f.get("n_matched", 0),
                            "n_unmatched": f.get("n_unmatched", 0),
                            "validation_status": f.get("validation_status", ""),
                            "errors": list(f.get("errors") or []), "enabled": True,
                        } for f in cfg.get("families") or [] if f.get("reference_fasta")]
                        self._render_family_entries()
                    params = cfg.get("params") or {}
                    for name, edit in self.param_edits.items():
                        if params.get(name) not in (None, ""):
                            edit.value = str(params[name])
                    strategy = str(cfg.get("candidate_strategy") or "").strip()
                    strategy = B1_CANDIDATE_STRATEGY_ALIASES.get(strategy, strategy)
                    valid_strategies = {key for key, _text in B1_CANDIDATE_STRATEGY_OPTIONS}
                    self.candidate_strategy.value = (
                        strategy if strategy in valid_strategies
                        else B1_CANDIDATE_STRATEGY_DEFAULT)
                except Exception:
                    pass
            if data["default_out_dir"] and not self.output_dir.value:
                self.output_dir.value = data["default_out_dir"]
            self._refresh_history(
                preloaded_runs=data["runs"],
                history_error=data["history_error"])
            safe_update(self, self)

        def on_error(exc: Exception) -> None:
            self.status.value = f"Refresh failed: {exc}"
            safe_update(self, self.status)

        schedule_refresh(self, load, apply, on_error=on_error)

    def _make_genome_check(self, genome_id: str) -> ft.Checkbox:
        cb = ft.Checkbox(label=genome_id, value=True)
        self.genome_checks.append((genome_id, cb))
        return cb

    def _selected_families(self) -> list[str]:
        out = []
        for entry in self.family_entries:
            edit = entry.get("name_edit")
            if edit is not None:
                entry["family_name"] = str(edit.value or "").strip() or Path(
                    str(entry.get("reference_fasta") or "")).stem
                entry["family_id"] = entry["family_name"]
            box = entry.get("enabled_box")
            if box is not None and box.value and entry.get("validation_status") == "valid":
                out.append(str(entry["family_id"]))
        return out

    async def _run(self, _e):
        if self._busy:
            self.status.value = "B1 is running; duplicate submission ignored"
            self.page.update(); return
        genomes = [gid for gid, cb in self.genome_checks if cb.value]
        if not genomes:
            self.status.value = "Select at least one prepared genome"; self.page.update(); return
        self.family_entries = self._family_values()
        if not any(e.get("validation_status") == "valid" for e in self.family_entries):
            if not await self._validate_families(_e):
                return
        family_ids = self._selected_families()
        if not family_ids:
            self.status.value = "Select at least one validated family"; self.page.update(); return
        if not await self._save_config(_e):
            return
        try:
            self.controller.save_b1_output_dir(self.output_dir.value.strip())
        except Exception as exc:  # noqa: BLE001
            self.status.value = f"Failed to save output directory: {exc}"; self.page.update(); return
        self._cancel.clear()
        self._busy = True
        self.btn_run.disabled = True; self.btn_save.disabled = True; self.btn_cancel.disabled = False
        self.progress.value = 0.1
        self.status.value = f"B1 submitted: {len(genomes)} genomes x {len(family_ids)} families"
        self.page.update()
        try:
            from panvariome.gui import services_project_b1
            class Ctx:
                cancelled = False
                def __init__(self, event): self.event = event
                def note(self, text): pass
                def step(self, *a, **k): pass
                def check(self):
                    if self.event.is_set():
                        raise PanVariomeError("User cancelled: will stop after current step")
            result = await asyncio.to_thread(
                services_project_b1.run_b1_family_genome_batch,
                Ctx(self._cancel), self.controller.root,
                family_ids=family_ids, genome_ids=genomes,
                force=bool(self.force.value))
            self.progress.value = 1
            if result.get("ok"):
                self.status.value = f"B1 complete: {result.get('run_id', '')}"
            else:
                errors = result.get("reported_errors") or {}
                self.status.value = "B1 partially or fully failed: " + "; ".join(
                    f"{k}: {v}" for k, v in errors.items())
            self.log.value = str(result)[:8000]
        except Exception as exc:  # noqa: BLE001
            self.progress.value = 0
            self.status.value = f"B1 failed: {exc}"
        finally:
            self._busy = False
            self.btn_run.disabled = False; self.btn_save.disabled = False; self.btn_cancel.disabled = True
            self.refresh()

    def _cancel_run(self, _e):
        self._cancel.set()
        self.status.value = "Cancellation requested: will stop after current step"
        self.page.update()

    def _refresh_history(
        self,
        *,
        preloaded_runs: list[dict[str, Any]] | None = None,
        history_error: str = "",
    ) -> None:
        if not self.controller.has_project():
            self._runs = []; self.status_table.rows = []; self.history_table.rows = []
            self.history_detail.value = "Open a project first"
            return
        if preloaded_runs is not None:
            self._runs = list(preloaded_runs)
            if history_error:
                self.history_detail.value = f"Failed to read history: {history_error}"
                return
        else:
            try:
                self._runs = list(self.controller.b1_runs())
            except Exception as exc:  # noqa: BLE001
                self.history_detail.value = f"Failed to read history: {exc}"
                return
        kind = str(self.history_kind.value or "batch")
        status = str(self.history_status.value or "all")
        self._history_view = [
            r for r in self._runs
            if (kind == "all" or str(r.get("kind")) == kind)
            and (status == "all" or str(r.get("status")) == status)
        ]
        kinds = sorted({str(r.get("kind")) for r in self._runs} - {"None"})
        self.history_kind.options = [
            ft.DropdownOption(key="batch", text="B1Batch (one Run = one Task ID)"),
            ft.DropdownOption(key="all", text="All types"),
        ] + [ft.DropdownOption(key=k, text=k) for k in kinds if k != "batch"]
        self.history_table.rows = [self._history_row(r) for r in self._history_view]
        self.status_table.rows = self._status_rows()
        if self._history_view and not self._selected_run_id:
            self._selected_run_id = str(self._history_view[0].get("run_id") or "")
        self._show_detail(self._selected_run_id)
        safe_update(self, self.history_kind, self.history_table,
                    self.status_table, self.history_detail)

    def _history_row(self, entry: dict[str, Any]) -> ft.DataRow:
        summary = entry.get("summary") or {}
        values = [
            str(entry.get("run_id") or ""), str(entry.get("kind") or ""),
            str(entry.get("status") or ""),
            ", ".join(entry.get("family_labels") or ()),
            ", ".join(entry.get("genome_ids") or ()),
            str(entry.get("n_tasks", "")),
            str(entry.get("created_at") or ""), str(entry.get("completed_at") or ""),
            (f"success {summary.get('success', 0)} · cached {summary.get('cached', 0)} · "
             f"failed {summary.get('failed', 0)} · cancelled {summary.get('cancelled', 0)}"),
            str(len(entry.get("warnings") or ())),
        ]
        rid = str(entry.get("run_id") or "")
        cells = [ft.DataCell(ft.IconButton(
            ft.Icons.DELETE_OUTLINE, tooltip="Delete this run and its output folder",
            on_click=lambda _e, r=rid: self._confirm_delete_run(r)))]
        cells.extend(ft.DataCell(ft.Text(v)) for v in values)
        return ft.DataRow(cells=cells,
                          on_select_change=lambda _e, r=rid: self._select_run(r))

    def _status_rows(self) -> list[ft.DataRow]:
        if not self._runs:
            return []
        rid = str(self._runs[0].get("run_id") or "")
        try:
            detail = self.controller.b1_run_detail(rid)
        except Exception:
            return []
        rows = []
        for g in detail.get("genomes") or ():
            rows.append(ft.DataRow(cells=[ft.DataCell(ft.Text(str(v))) for v in (
                g.get("genome_id", ""), g.get("status", ""), g.get("family_name", ""),
                g.get("n_hits", ""), rid, g.get("results_available", ""), g.get("error", ""))]))
        return rows

    def _select_run(self, run_id: str) -> None:
        self._selected_run_id = run_id
        self._show_detail(run_id)
        self.page.update()

    def _show_detail(self, run_id: str) -> None:
        if not run_id:
            self.history_detail.value = "No run selected"
            return
        try:
            detail = self.controller.b1_run_detail(run_id)
        except Exception as exc:  # noqa: BLE001
            self.history_detail.value = f"Failed to read details: {exc}"
            return
        lines = [
            f"Run: {detail.get('run_id', '')}",
            f"Type: {detail.get('kind', '')}",
            f"Status: {detail.get('status', '')}",
            f"Families: {', '.join(detail.get('family_labels') or ()) or '-'}",
            f"Genomes: {', '.join(detail.get('genome_ids') or ()) or '-'}",
            f"Created: {detail.get('created_at', '')}",
            f"Completed: {detail.get('completed_at', '')}",
        ]
        for row in (detail.get("tasks") or ())[:50]:
            lines.append(f"{row.get('family_name') or row.get('family_id')} x "
                         f"{row.get('genome_id')} · {row.get('status')}"
                         + (f" · {row.get('error')}" if row.get("error") else ""))
        self.history_detail.value = "\n".join(lines)

    def _selected_run(self) -> dict[str, Any]:
        for entry in self._runs:
            if str(entry.get("run_id")) == self._selected_run_id:
                return entry
        return {}

    def _confirm_delete_run(self, run_id: str) -> None:
        cache_check = ft.Checkbox(
            label="Also delete the B1 cache for this run (will be recomputed next time)", value=False)
        async def confirm(_e):
            self.page.pop_dialog()
            await self._delete_run(run_id, delete_cache=bool(cache_check.value))
        def cancel(_e):
            self.page.pop_dialog()
        dlg = ft.AlertDialog(
            title=ft.Text("Delete run record"),
            content=ft.Column([
                ft.Text(
                    f"Confirm deletion of {run_id} run directory and result output directory?\n"
                    "Reports, logs, and Task records in the run directory will also be deleted; "
                    "the history list is scanned from disk, so this Task ID disappears after refresh."),
                cache_check,
            ], tight=True),
            actions=[ft.TextButton("Cancel", on_click=cancel),
                     ft.FilledButton("Delete", on_click=confirm)],
        )
        self.page.show_dialog(dlg)

    async def _delete_run(self, run_id: str, *, delete_cache: bool = False) -> None:
        if not run_id or not self.controller.has_project():
            self.notify("Select a valid run first", error=True); return
        root = Path(str(self.controller.root)).resolve()
        try:
            detail = self.controller.b1_run_detail(run_id)
            out_dir = Path(self.controller.b1_run_output_dir(run_id))
        except Exception as exc:  # noqa: BLE001
            self.notify(f"Failed to read run path: {exc}", error=True); return
        candidates = [Path(str(detail.get("path") or "")), out_dir]
        if delete_cache:
            for task in detail.get("tasks") or []:
                fp = str(task.get("cache_fingerprint") or "").strip()
                if fp:
                    candidates.append(root / "cache" / "b1" / fp)
        deleted: list[str] = []
        skipped: list[str] = []
        for raw in candidates:
            if not str(raw or ""):
                continue
            path = Path(raw).resolve()
            in_project = path == root or root in path.parents
            has_id = run_id in path.name or run_id in str(path)
            is_cache = ("cache" in path.parts and "b1" in path.parts)
            if not in_project or not (has_id or is_cache):
                skipped.append(str(path))
                continue
            if path.is_dir():
                try:
                    await asyncio.to_thread(shutil.rmtree, path)
                    deleted.append(str(path))
                except Exception as exc:  # noqa: BLE001
                    skipped.append(f"{path} ({exc})")
            elif path.exists():
                skipped.append(f"{path} (not a directory, not deleted)")
        self._selected_run_id = ""
        self.status.value = (f"Deleted {len(deleted)} directories: "
                             + "; ".join(deleted)
                             + ("; skipped: " + "; ".join(skipped) if skipped else ""))
        self.notify(f"Deleted {run_id} directories" if deleted else "No directories deleted",
                    error=not bool(deleted))
        self.refresh()

    async def _open_local(self, path: str | Path) -> None:
        p = Path(path)
        if not str(p) or not p.exists():
            self.notify(f"Path does not exist: {p}", error=True)
            self.status.value = f"Path does not exist: {p}"
            self.page.update(); return
        try:
            launcher = ft.UrlLauncher()
            self.page.services.append(launcher)
            await launcher.launch_url(p.resolve().as_uri())
            self.status.value = f"Opened: {p}"
            self.notify(f"Opened: {p.name}")
        except Exception as exc:  # noqa: BLE001
            self.status.value = f"Open failed: {exc}"
            self.notify(f"Open failed: {exc}", error=True)
        self.page.update()

    def _active_run_id(self) -> str:
        if self._selected_run_id:
            return self._selected_run_id
        return str(self._runs[0].get("run_id") or "") if self._runs else ""

    async def _open_report(self, _e):
        rid = self._active_run_id()
        if not rid:
            self.notify("Select a historical run first", error=True); return
        self._selected_run_id = rid
        try:
            detail = self.controller.b1_run_detail(rid)
        except Exception as exc:  # noqa: BLE001
            self.notify(f"Failed to read report: {exc}", error=True); return
        reports = detail.get("reports") or detail.get("report_paths") or {}
        for name, path in reports.items():
            if str(name).lower().endswith(".html"):
                await self._open_local(path); return
        self.notify("This run has no HTML report", error=True)

    async def _open_run_dir(self, _e):
        rid = self._active_run_id()
        if not rid:
            self.notify("Select a historical run first", error=True); return
        self._selected_run_id = rid
        try:
            path = self.controller.b1_run_output_dir(rid)
        except Exception as exc:  # noqa: BLE001
            self.notify(f"Run directory unavailable: {exc}", error=True); return
        await self._open_local(path)

    async def _open_exports(self, _e):
        await self._open_run_dir(_e)


class B2View(ft.Container):
    def __init__(self, controller: ProjectController, notify) -> None:
        super().__init__(expand=True, padding=12)
        self.controller = controller
        self.notify = notify
        self.hmm_entries: list[dict[str, Any]] = []
        self.hmm_list = ft.Column(spacing=4)
        self.hmm_info = ft.Text("")
        self.hmm_files: list[str] = []
        self.genome_checks: list[tuple[str, ft.Checkbox]] = []
        self.genome_list = ft.Column(spacing=2)
        self._pickers: list[ft.FilePicker] = []
        self._busy = False
        self.status = ft.Text("Ready")
        self.log = ft.TextField(multiline=True, min_lines=5, max_lines=12, read_only=True)
        self.progress = ft.ProgressBar(value=0)
        self.btn_add = ft.OutlinedButton("Add HMM Files", on_click=self._pick_hmm)
        self.btn_validate = ft.FilledButton("Validate HMM", on_click=self._validate_hmm)
        self.btn_save = ft.OutlinedButton("Save B2 Config", on_click=self._save_config)
        self.btn_run = ft.FilledButton("Run B2", on_click=self._run)
        self.btn_select_all = ft.OutlinedButton("Select All Prepared Genomes", on_click=self._select_all_genomes)
        self.param_edits: dict[str, ft.TextField] = {}
        for name, default in B2_PARAM_DEFAULTS.items():
            self.param_edits[name] = ft.TextField(label=name, value=default, width=160)
        self.params_expander = ft.ExpansionTile(
            title="B2 / HMMER Parameters",
            controls=[ft.Row(list(self.param_edits.values()), wrap=True)],
            expanded=False, maintain_state=True)
        # ---- B2 History ----
        self._runs: list[dict[str, Any]] = []
        self._history_view: list[dict[str, Any]] = []
        self._selected_run_id = ""
        self.history_status = ft.Dropdown(
            label="History status", width=200, value="all",
            options=[
                ft.DropdownOption(key="all", text="all"),
                ft.DropdownOption(key="completed", text="completed"),
                ft.DropdownOption(key="partial", text="partial"),
                ft.DropdownOption(key="failed", text="failed"),
                ft.DropdownOption(key="cancelled", text="cancelled"),
                ft.DropdownOption(key="running", text="running"),
                ft.DropdownOption(key="queued", text="queued"),
            ])
        self.history_table = ft.DataTable(columns=[
            ft.DataColumn(ft.Text(c)) for c in (
                "Action", "Task ID", "Status", "Genomes", "Hits", "Results",
                "Reports", "Created", "Completed", "Warnings",
            )], rows=[])
        self.history_detail = ft.TextField(
            multiline=True, min_lines=5, max_lines=14, read_only=True)
        self.btn_refresh_history = ft.OutlinedButton(
            "Refresh History", on_click=lambda _e: self.refresh())
        self.btn_open_report = ft.OutlinedButton(
            "Open Report", on_click=self._open_report)
        self.btn_open_run_dir = ft.OutlinedButton(
            "Open Run Folder", on_click=self._open_run_dir)
        self.btn_export_results = ft.OutlinedButton(
            "Export Results", on_click=self._export_results)
        self.btn_open_exports = ft.OutlinedButton(
            "Open Exports", on_click=self._open_exports)
        self.history_status.on_change = lambda _e: self._on_history_status_changed()

        self.content = ft.Column([
            ft.Text("B2 Pfam HMM", size=24, weight=ft.FontWeight.BOLD),
            ft.Text("One HMM file corresponds to one model set; add multiple HMMs and select one or more for identification."),
            ft.Row([
                ft.Column([
                    ft.Text("HMM Files", weight=ft.FontWeight.BOLD),
                    ft.Row([self.btn_add, self.btn_validate], wrap=True),
                    ft.Container(
                        height=190,
                        content=ft.Column([self.hmm_list], scroll=ft.ScrollMode.ALWAYS, spacing=4)),
                    self.hmm_info,
                ], expand=3, expand_loose=True, spacing=6),
                ft.VerticalDivider(width=1),
                ft.Column([
                    ft.Text("Target genomes (prepared only)", weight=ft.FontWeight.BOLD),
                    ft.Row([self.btn_select_all], wrap=True),
                    ft.Container(height=190, content=ft.Column(
                        [self.genome_list], scroll=ft.ScrollMode.ALWAYS)),
                ], expand=1, expand_loose=True, spacing=6),
            ], expand=True, vertical_alignment=ft.CrossAxisAlignment.START),
            self.params_expander,
            ft.Row([self.btn_save, self.btn_run], wrap=True),
            self.progress, self.status, self.log,
            ft.Divider(),
            ft.Text("B2 History", size=16, weight=ft.FontWeight.BOLD),
            ft.Row([
                self.history_status, self.btn_refresh_history,
                self.btn_open_report, self.btn_open_run_dir,
                self.btn_export_results, self.btn_open_exports,
            ], wrap=True),
            ft.Container(height=180, content=ft.Column(
                [ft.Row([self.history_table], scroll=ft.ScrollMode.ALWAYS)],
                scroll=ft.ScrollMode.ALWAYS)),
            self.history_detail,
        ], scroll=ft.ScrollMode.AUTO, spacing=10)

    def _update(self) -> None:
        try:
            self.page.update()
        except RuntimeError:
            pass

    def _refresh_history(self, preloaded_rows: list[dict[str, Any]] | None = None,
                         history_error: str = "") -> None:
        if not self.controller.has_project():
            self._runs = []
            self._history_view = []
            self._selected_run_id = ""
            self.history_table.rows = []
            self.history_detail.value = "Open a project first"
            return
        if preloaded_rows is not None:
            rows = list(preloaded_rows)
            if history_error:
                self._runs = []
                self._history_view = []
                self._selected_run_id = ""
                self.history_table.rows = []
                self.history_detail.value = f"Failed to read B2 history: {history_error}"
                return
        else:
            try:
                rows = list(self.controller.b2_history_overview())
            except Exception as exc:  # noqa: BLE001
                self._runs = []
                self._history_view = []
                self._selected_run_id = ""
                self.history_table.rows = []
                self.history_detail.value = f"Failed to read B2 history: {exc}"
                return
        self._apply_history_rows(rows)

    def _apply_history_rows(self, rows: list[dict[str, Any]]) -> None:
        self._runs = list(rows)
        status_filter = str(self.history_status.value or "all")
        if status_filter == "all":
            view = list(self._runs)
        else:
            view = [r for r in self._runs
                    if str(r.get("display_status") or r.get("status") or "") == status_filter]
        self._history_view = view
        ids = {str(r.get("run_id") or "") for r in view}
        if self._selected_run_id not in ids:
            self._selected_run_id = str(view[0].get("run_id") or "") if view else ""
        self.history_table.rows = [self._history_row(r) for r in view]
        self._show_history_detail(self._selected_run_id)

    def _on_history_status_changed(self) -> None:
        if self._runs:
            self._apply_history_rows(self._runs)
        else:
            self._refresh_history()
        self._update()

    def _history_row(self, row: dict[str, Any]) -> ft.DataRow:
        rid = str(row.get("run_id") or "")
        hits = row.get("n_hits")
        results = f"{int(row.get('results_available_count') or 0)}/{int(row.get('n_genomes') or 0)}"
        reports = "HTML" if row.get("has_html_report") else (
            str(int(row.get("n_reports") or 0)) if row.get("n_reports") else "-")
        warnings = list(row.get("warnings") or [])
        return ft.DataRow(
            cells=[
                ft.DataCell(ft.IconButton(
                    ft.Icons.DELETE_OUTLINE,
                    tooltip="Delete this B2 run and its run folder",
                    on_click=lambda _e, r=rid: self._confirm_delete_run(r))),
                ft.DataCell(ft.Text(rid)),
                ft.DataCell(ft.Text(str(row.get("display_status") or row.get("status") or ""))),
                ft.DataCell(ft.Text(", ".join(str(x) for x in (row.get("genome_ids") or [])))),
                ft.DataCell(ft.Text(str(hits) if hits is not None else "-")),
                ft.DataCell(ft.Text(results)),
                ft.DataCell(ft.Text(reports)),
                ft.DataCell(ft.Text(str(row.get("created_at") or ""))),
                ft.DataCell(ft.Text(str(row.get("completed_at") or ""))),
                ft.DataCell(ft.Text(f"{len(warnings)}" if warnings else "")),
            ],
            on_select_change=lambda _e, r=rid: self._select_history_run(r),
        )

    def _select_history_run(self, run_id: str) -> None:
        self._selected_run_id = str(run_id or "")
        self._show_history_detail(self._selected_run_id)
        self._update()

    def _show_history_detail(self, run_id: str) -> None:
        if not run_id:
            self.history_detail.value = "No run selected"
            return
        row = next((r for r in self._runs if str(r.get("run_id") or "") == str(run_id)), None)
        if row is None:
            self.history_detail.value = "Run not found"
            return
        reports = row.get("reports") or {}
        report_names = ", ".join(Path(str(p)).name for p in reports.values()) or "-"
        warnings = "; ".join(str(w) for w in (row.get("warnings") or [])) or "-"
        lines = [
            f"Run: {row.get('run_id', '')}",
            f"Status: {row.get('display_status') or row.get('status') or ''} ({row.get('status') or ''})",
            f"Created: {row.get('created_at') or ''}  Completed: {row.get('completed_at') or ''}",
            f"Genomes: {int(row.get('n_genomes') or 0)} "
            f"(completed {int(row.get('n_completed') or 0)}, failed {int(row.get('n_failed') or 0)})",
            f"Hits: {row.get('n_hits') if row.get('n_hits') is not None else '-'} "
            f"(known for {int(row.get('n_hits_known') or 0)}/{int(row.get('n_genomes') or 0)} genomes)",
            f"Results: {int(row.get('results_available_count') or 0)}/{int(row.get('n_genomes') or 0)}",
            f"Reports: {report_names}",
            f"Run folder: {row.get('run_dir') or ''}",
            f"Export folder: {row.get('export_dir') or ''} "
            f"({'available' if row.get('has_export') else 'not created'})",
            f"Warnings: {warnings}",
            "Per-genome:",
        ]
        for g in list(row.get("genomes") or [])[:50]:
            text = (f"  {g.get('genome_id', '')} · {g.get('display_status') or g.get('status') or ''}"
                    f" · hits={g.get('n_hits') if g.get('n_hits') is not None else '-'}"
                    f" · results={'yes' if g.get('results_available') else 'no'}")
            if g.get("error"):
                text += f" · error={g.get('error')}"
            lines.append(text)
        if len(list(row.get("genomes") or [])) > 50:
            lines.append(f"  ... ({len(list(row.get('genomes') or [])) - 50} more genomes)")
        self.history_detail.value = "\n".join(lines)

    def _active_history_run(self) -> dict[str, Any]:
        if self._selected_run_id:
            row = next((r for r in self._runs
                        if str(r.get("run_id") or "") == self._selected_run_id), None)
            if row is not None:
                return row
        if self._history_view:
            return self._history_view[0]
        return self._runs[0] if self._runs else {}

    async def _open_local(self, path: str | Path) -> None:
        p = Path(path)
        if not str(p) or not p.exists():
            self.notify(f"Path does not exist: {p}", error=True)
            self.status.value = f"Path does not exist: {p}"
            self._update(); return
        try:
            launcher = ft.UrlLauncher()
            self.page.services.append(launcher)
            await launcher.launch_url(p.resolve().as_uri())
            self.status.value = f"Opened: {p}"
            self.notify(f"Opened: {p.name}")
        except Exception as exc:  # noqa: BLE001
            self.status.value = f"Open failed: {exc}"
            self.notify(f"Open failed: {exc}", error=True)
        self._update()

    async def _open_report(self, _e=None) -> None:
        row = self._active_history_run()
        if not row:
            self.notify("Select a historical run first", error=True); return
        reports = row.get("reports") or {}
        for name, path in reports.items():
            if str(name).lower().endswith((".html", ".htm")):
                await self._open_local(path); return
        self.notify("This run has no HTML report", error=True)

    async def _open_run_dir(self, _e=None) -> None:
        row = self._active_history_run()
        if not row:
            self.notify("Select a historical run first", error=True); return
        rid = str(row.get("run_id") or "")
        try:
            path = self.controller.b2_run_output_dir(rid)
        except Exception as exc:  # noqa: BLE001
            self.notify(f"Run directory unavailable: {exc}", error=True); return
        await self._open_local(path)

    async def _open_exports(self, _e=None) -> None:
        row = self._active_history_run()
        if not row:
            self.notify("Select a historical run first", error=True); return
        path = Path(str(row.get("export_dir") or ""))
        if row.get("has_export") and str(path) and path.is_dir():
            await self._open_local(path); return
        self.notify("No export directory yet; click Export Results first", error=True)

    async def _export_results(self, _e=None) -> None:
        row = self._active_history_run()
        if not row:
            self.notify("Select a historical run first", error=True); return
        rid = str(row.get("run_id") or "")
        self.status.value = f"Exporting B2 results: {rid}"
        self._update()
        try:
            info = await asyncio.to_thread(self.controller.export_b2_results, rid)
        except Exception as exc:  # noqa: BLE001
            self.status.value = f"Export failed: {exc}"
            self.notify(f"Export failed: {exc}", error=True)
            self._update(); return
        out_dir = str(info.get("export_dir") or "")
        self.status.value = f"Exported B2 results: {out_dir}"
        self.notify(f"Exported B2 results: {Path(out_dir).name or out_dir}")
        self._refresh_history()
        self._update()

    def _confirm_delete_run(self, run_id: str) -> None:
        row = next((r for r in self._runs if str(r.get("run_id") or "") == str(run_id)), None)
        if row is None:
            self.notify("Select a valid run first", error=True); return
        try:
            page = self.page
        except RuntimeError:
            self.notify("UI is not ready", error=True); return
        force_check = ft.Checkbox(
            label="Force delete if marked running", value=False)
        def cancel(_e):
            page.pop_dialog()
        async def confirm(_e):
            page.pop_dialog()
            await self._delete_run(run_id, force=bool(force_check.value))
        dialog = ft.AlertDialog(
            modal=True,
            title=ft.Text("Delete B2 run record"),
            content=ft.Column([
                ft.Text(
                    f"Delete run {run_id}?\n\n"
                    "This removes the project.json run record and the entire "
                    "runs/<run_id>/ folder (results, project_summary reports, default "
                    "export/ and family_qc_b2/).\n\n"
                    "b2_config.json, prepared genomes, external custom exports and other "
                    "runs are kept. Existing integrated results are kept, but their "
                    "source reference will point to a deleted run."),
                force_check,
            ], tight=True, spacing=8),
            actions=[
                ft.TextButton("Cancel", on_click=cancel),
                ft.FilledButton("Delete", on_click=confirm),
            ],
        )
        page.show_dialog(dialog)

    async def _delete_run(self, run_id: str, *, force: bool = False) -> None:
        if not run_id or not self.controller.has_project():
            self.notify("Select a valid run first", error=True); return
        if self._busy:
            self.notify("B2 is running; cannot delete a run now", error=True); return
        try:
            info = await asyncio.to_thread(
                self.controller.delete_b2_run, run_id, force=bool(force))
        except Exception as exc:  # noqa: BLE001
            self.status.value = f"Delete failed: {exc}"
            self.notify(f"Delete failed: {exc}", error=True)
            self._update(); return
        if self._selected_run_id == run_id:
            self._selected_run_id = ""
        warnings = list(info.get("warnings") or [])
        self.status.value = f"Deleted {run_id}" + (
            " · " + "; ".join(str(w) for w in warnings) if warnings else "")
        self.notify(f"Deleted B2 run: {run_id}")
        self.refresh()

    def _picker(self):
        fp = ft.FilePicker(); self._pickers.append(fp)
        if fp not in self.page.services: self.page.services.append(fp)
        return fp

    async def _pick_hmm(self, _e):
        fp = self._picker()
        files = await fp.pick_files(allow_multiple=True, allowed_extensions=["hmm", "HMM"])
        existing = {Path(e["path"]).resolve().as_posix().casefold() for e in self.hmm_entries}
        for path in _file_paths(files):
            key = Path(path).resolve().as_posix().casefold()
            if key in existing:
                continue
            existing.add(key)
            self.hmm_entries.append({
                "path": path, "enabled": True, "status": "Needs validation",
                "n_models": 0, "errors": [],
            })
        self.hmm_files = [e["path"] for e in self.hmm_entries]
        self._render_hmm_entries()
        self._update()

    def _render_hmm_entries(self) -> None:
        controls = []
        for index, entry in enumerate(self.hmm_entries):
            enabled = ft.Checkbox(value=bool(entry.get("enabled", True)))
            entry["enabled_box"] = enabled
            status = str(entry.get("status") or "")
            detail = f"{entry.get('n_models', 0)} models · {status}"
            errors = entry.get("errors") or []
            if errors:
                detail += f" · {str(errors[0])[:70]}"
            controls.append(ft.Row([
                enabled,
                ft.Text(Path(str(entry.get("path"))).name, width=180),
                ft.Text(str(entry.get("path")), size=11, color=ft.Colors.GREY_700, width=300),
                ft.Text(detail, size=11, width=220),
                ft.IconButton(ft.Icons.DELETE_OUTLINE, tooltip="Remove HMM",
                              on_click=lambda _e, i=index: self._remove_hmm(i)),
            ], wrap=True))
        self.hmm_list.controls = controls or [ft.Text("No HMMs added; click Add HMM Files")]
        self._update()

    def _remove_hmm(self, index: int) -> None:
        if 0 <= index < len(self.hmm_entries):
            self.hmm_entries.pop(index)
            self.hmm_files = [e["path"] for e in self.hmm_entries]
            self._render_hmm_entries()

    def _select_all_genomes(self, _e):
        for _, cb in self.genome_checks:
            cb.value = True
        self._update()

    async def _validate_hmm(self, _e) -> bool:
        if not self.hmm_entries:
            self.hmm_info.value = "Add HMM files first"
            self._update(); return False
        paths = [e["path"] for e in self.hmm_entries]
        try:
            checked = await asyncio.to_thread(self.controller.validate_b2_hmm, paths)
            files = list(checked.get("files") or [])
            for entry, row in zip(self.hmm_entries, files):
                entry["status"] = "valid" if row.get("ok") else "invalid"
                entry["n_models"] = int(row.get("n_models") or 0)
                entry["errors"] = list(row.get("errors") or [])
            self._render_hmm_entries()
            self.hmm_info.value = (
                f"HMM: {checked.get('n_files', 0)} · models {checked.get('n_models', 0)} · "
                + ("All passed" if checked.get("ok") else "Invalid models present"))
            self._update()
            return bool(checked.get("ok"))
        except Exception as exc:  # noqa: BLE001
            self.hmm_info.value = f"HMM validation failed: {exc}"
            self._update(); return False

    def _selected_hmm(self) -> list[str]:
        out = []
        for entry in self.hmm_entries:
            box = entry.get("enabled_box")
            if box is not None and box.value and entry.get("status") == "valid":
                out.append(str(entry["path"]))
        return out

    async def _save_config(self, _e, *, selected_only: bool = False) -> bool:
        paths = self._selected_hmm() if selected_only else [e["path"] for e in self.hmm_entries]
        if not paths:
            self.status.value = "Select HMM"
            self._update(); return False
        try:
            params = {name: str(edit.value or "").strip()
                      for name, edit in self.param_edits.items()
                      if str(edit.value or "").strip()}
            await asyncio.to_thread(self.controller.save_b2_config, paths, params=params)
            self.status.value = f"B2 configuration and parameters saved: {len(paths)} HMMs"
            self._update(); return True
        except Exception as exc:  # noqa: BLE001
            self.status.value = f"Save failed: {exc}"
            self._update(); return False

    def refresh(self):
        def load():
            has_project = bool(self.controller.has_project())
            prepared = self.controller.b2_prepared_genomes() if has_project else []
            cfg = None
            if has_project and not self.hmm_entries:
                try:
                    cfg = self.controller.b2_config()
                except Exception:  # noqa: BLE001
                    cfg = None
            rows: list[dict[str, Any]] = []
            history_error = ""
            if has_project:
                try:
                    rows = list(self.controller.b2_history_overview())
                except Exception as exc:  # noqa: BLE001
                    history_error = str(exc)
            return {
                "has_project": has_project,
                "prepared": prepared,
                "cfg": cfg,
                "rows": rows,
                "history_error": history_error,
            }

        def apply(data) -> None:
            self.genome_checks = []
            cbs = []
            for row in data["prepared"]:
                cb = ft.Checkbox(label=str(row.get("genome_id")), value=True)
                self.genome_checks.append((str(row.get("genome_id")), cb)); cbs.append(cb)
            self.genome_list.controls = cbs or [ft.Text("No prepared genomes")]
            cfg = data["cfg"]
            if cfg is not None and not self.hmm_entries:
                try:
                    paths = [str(p) for p in cfg.get("hmm_files") or []]
                    validation = cfg.get("validation") or {}
                    rows = validation.get("files") or []
                    for path, row in zip(paths, rows):
                        self.hmm_entries.append({
                            "path": path, "enabled": True,
                            "status": "valid" if row.get("ok") else "invalid",
                            "n_models": int(row.get("n_models") or 0),
                            "errors": list(row.get("errors") or []),
                        })
                    if paths and not rows:
                        self.hmm_entries = [{"path": p, "enabled": True,
                                             "status": "Needs validation", "n_models": 0,
                                             "errors": []} for p in paths]
                    self.hmm_files = [e["path"] for e in self.hmm_entries]
                    self._render_hmm_entries()
                    params = cfg.get("params") or {}
                    for name, edit in self.param_edits.items():
                        if params.get(name) not in (None, ""):
                            edit.value = str(params[name])
                except Exception:
                    pass
            self._refresh_history(
                preloaded_rows=data["rows"],
                history_error=data["history_error"])
            self._update()

        def on_error(exc: Exception) -> None:
            self.status.value = f"Refresh failed: {exc}"
            self._update()

        schedule_refresh(self, load, apply, on_error=on_error)

    async def _run(self, _e):
        if self._busy:
            self.status.value = "B2 is running; duplicate submission ignored"; self._update(); return
        ids = [gid for gid, cb in self.genome_checks if cb.value]
        if not ids:
            self.status.value = "Select a genome"; self._update(); return
        if not any(e.get("status") == "valid" for e in self.hmm_entries):
            if not await self._validate_hmm(_e):
                return
        hmm_paths = self._selected_hmm()
        if not hmm_paths:
            self.status.value = "Select at least one validated HMM"; self._update(); return
        # B2 后端从项目配置读取 HMM; 一次 Run 只使用当前勾选的 HMM。
        if not await self._save_config(_e, selected_only=True):
            return
        self._busy = True
        self.btn_run.disabled = True; self.btn_save.disabled = True
        self.progress.value = 0.1
        self.status.value = f"B2 running: {len(ids)} Genome x {len(hmm_paths)} HMM"
        self._update()
        new_run_id = ""
        try:
            from panvariome.gui import services_project_b2
            class Ctx:
                cancelled = False
                def note(self, text): pass
                def step(self, *a, **k): pass
                def check(self): pass
            result = await asyncio.to_thread(services_project_b2.run_b2_task,
                Ctx(), self.controller.root, genome_ids=ids)
            self.progress.value = 1
            new_run_id = str(result.get("run_id") or "")
            if result.get("ok"):
                self.status.value = f"B2 complete: {new_run_id}"
            else:
                self.status.value = f"B2 failed: {result.get('reported_errors') or result.get('status')}"
            self.log.value = str(result)[:8000]
        except Exception as exc:  # noqa: BLE001
            self.progress.value = 0
            self.status.value = f"B2 failed: {exc}"
        finally:
            self._busy = False
            self.btn_run.disabled = False; self.btn_save.disabled = False
            self.refresh()
            if new_run_id and any(str(r.get("run_id") or "") == new_run_id for r in self._runs):
                self._selected_run_id = new_run_id
                self._show_history_detail(new_run_id)
                self._update()


def main(page: ft.Page) -> None:
    import matplotlib
    matplotlib.rcParams["font.family"] = "sans-serif"
    matplotlib.rcParams["font.sans-serif"] = ["Arial", "Liberation Sans", "DejaVu Sans"]
    page.title = "PanVariome Flet"
    page.theme_mode = ft.ThemeMode.LIGHT
    page.padding = 0
    controller = ProjectController()
    body = ft.Column(expand=True)

    def notify(text: str, error: bool = False):
        try:
            page.show_dialog(ft.SnackBar(
                ft.Text(text), bgcolor=ft.Colors.RED if error else None))
        except Exception:  # noqa: BLE001 - 通知失败不能影响主操作
            pass

    genome = GenomeView(controller, notify)
    syri = SyriView(controller, notify)
    mcscanx = McscanxView(controller, notify)
    project = ProjectView(controller, notify)
    preparation = PreparationView(controller, notify)
    results = ResultsView(controller, notify)
    settings = SettingsView(controller, notify)
    logs = LogsView(controller, notify)
    b1 = B1View(controller, notify)
    b2 = B2View(controller, notify)
    og = OGView(controller, notify)
    views = {"project": project, "genome": genome, "preparation": preparation,
             "b1": b1, "b2": b2, "results": results, "og": og, "syri": syri,
             "mcscanx": mcscanx, "settings": settings, "logs": logs}

    def show(key: str):
        body.controls = [views[key]]
        for k, btn in nav_buttons.items():
            btn.style = ft.ButtonStyle(bgcolor=ft.Colors.BLUE_50 if k == key else None)
        try:
            page.update(rail, body)
        except Exception:  # noqa: BLE001
            page.update()
        target = views[key]
        if hasattr(target, "refresh"):
            target.refresh()

    nav_buttons: dict[str, ft.TextButton] = {
        "project": ft.TextButton("Project Overview", on_click=lambda _e: show("project")),
        "genome": ft.TextButton("Genome Collection", on_click=lambda _e: show("genome")),
        "preparation": ft.TextButton("Genome Preparation", on_click=lambda _e: show("preparation")),
        "b1": ft.TextButton("B1 Sequence", on_click=lambda _e: show("b1")),
        "b2": ft.TextButton("B2 Pfam HMM", on_click=lambda _e: show("b2")),
        "results": ft.TextButton("Unified Results", on_click=lambda _e: show("results")),
        "og": ft.TextButton("OG Analysis", on_click=lambda _e: show("og")),
        "syri": ft.TextButton("Minimap2 + SyRI", on_click=lambda _e: show("syri")),
        "mcscanx": ft.TextButton("MCScanX", on_click=lambda _e: show("mcscanx")),
        "settings": ft.TextButton("Settings", on_click=lambda _e: show("settings")),
        "logs": ft.TextButton("Run Logs", on_click=lambda _e: show("logs")),
    }
    rail = ft.Container(width=220, bgcolor=ft.Colors.GREY_100, padding=10, content=ft.Column([
        ft.Text("PanVariome", size=22, weight=ft.FontWeight.BOLD),
        ft.Text("Flet migration", size=11, color=ft.Colors.GREY_700),
        ft.Divider(),
        *nav_buttons.values(),
    ], spacing=4))
    page.add(ft.Row([rail, ft.VerticalDivider(width=1), body], expand=True))
    show("project")
