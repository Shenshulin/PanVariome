"""Flet OG Analysis: eight sub-pages sharing one OGDataStore."""
from __future__ import annotations

import asyncio
import base64
import io
import matplotlib
import os
import threading
from pathlib import Path
from typing import Any, Callable

import flet as ft
import pandas as pd

from panvariome.core import apppaths
from panvariome.gui import og_charts
from panvariome.gui import services_og, services_og_inputs
from panvariome.gui.services_og import OGDataStore
from panvariome.gui.services_og_windows import run_orthofinder_windows_task, apply_converted_result
from panvariome.pangenome import association as pg_assoc
from panvariome.pangenome import og as pg_og

__all__ = ["OGView"]

FASTA_EXT = ["fa", "fasta", "faa", "pep", "FA", "FASTA", "FAA", "PEP"]
TABLE_PAGE = 500
COLORS = ["blue", "green", "orange", "red", "purple", "teal", "brown"]


def _table(df: pd.DataFrame | None, max_rows: int = TABLE_PAGE) -> ft.DataTable:
    if df is None or df.empty:
        return ft.DataTable(columns=[ft.DataColumn(ft.Text("Info"))],
                            rows=[ft.DataRow(cells=[ft.DataCell(ft.Text("No results"))])])
    shown = df.head(max_rows)
    cols = [str(c) for c in shown.columns]
    return ft.DataTable(
        columns=[ft.DataColumn(ft.Text(c)) for c in cols],
        rows=[ft.DataRow(cells=[ft.DataCell(ft.Text(str(row[c])))
                                for c in shown.columns])
              for _, row in shown.iterrows()],
    )


def _pie(summary: pd.DataFrame, title: str) -> fc.PieChart:
    sections = []
    if summary is not None and not summary.empty:
        for i, row in summary.iterrows():
            sections.append(fc.PieChartSection(
                value=max(float(row.get("n", 0)), 0.0001),
                title=str(row.get("Class", "")),
                color=COLORS[i % len(COLORS)],
            ))
    return fc.PieChart(sections=sections, center_space_radius=55,
                       height=300, tooltip=ft.Tooltip(message=title))


def _bar(labels: list[str], values: list[float], title: str,
         colors: list[str] | None = None) -> fc.BarChart:
    groups = []
    for i, (label, value) in enumerate(zip(labels, values)):
        groups.append(fc.BarChartGroup(
            x=i,
            rods=[fc.BarChartRod(to_y=max(float(value), 0.0), width=20,
                                 color=(colors or COLORS)[i % len(COLORS)],
                                 tooltip=ft.Tooltip(message=f"{label}: {value:g}"))],
        ))
    return fc.BarChart(groups=groups, max_y=max(values + [1.0]) * 1.15,
                       height=300, tooltip=ft.Tooltip(message=title))


def _line(series: list[tuple[str, list[tuple[float, float]]]], title: str) -> fc.LineChart:
    datas = [fc.LineChartData(
        color=COLORS[i % len(COLORS)],
        data=[fc.LineChartDataPoint(x=x, y=y) for x, y in points],
    ) for i, (_name, points) in enumerate(series)]
    max_y = max([y for _n, pts in series for _x, y in pts] + [1.0]) * 1.15
    return fc.LineChart(data_series=datas, min_y=0, max_y=max_y,
                        height=320, tooltip=ft.Tooltip(message=title))


def _fig_bytes(fig, fmt: str, dpi: int = 100) -> bytes:
    buf = io.BytesIO()
    with matplotlib.rc_context({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "figure.facecolor": "white",
    }):
        fig.savefig(buf, format=fmt, dpi=dpi, bbox_inches="tight")
    return buf.getvalue()


def _fig_data_bytes(df: pd.DataFrame) -> bytes:
    """把图对应的绘图数据写成带 UTF-8 BOM in CSV (首行列名)。"""
    return df.to_csv(index=False).encode("utf-8-sig")


def _fig_image(fig, height: int = 420) -> ft.Image:
    return ft.Image(
        src="data:image/png;base64," + base64.b64encode(
            _fig_bytes(fig, "png", dpi=100)).decode("ascii"),
        height=height, fit=ft.BoxFit.CONTAIN)


class _Panel(ft.Container):
    key = ""
    title = ""

    def __init__(self, store: OGDataStore, on_change: Callable[[], None],
                 notify=None) -> None:
        super().__init__(expand=True, padding=8)
        self.store = store
        self.on_change = on_change
        self.notify = notify or (lambda *a, **k: None)
        self.status = ft.Text("Ready")
        self.result: pd.DataFrame | None = None
        self.figures: list[tuple[str, Any]] = []
        self._pickers: list[ft.FilePicker] = []
        self.table = ft.DataTable(columns=[ft.DataColumn(ft.Text("Info"))], rows=[])
        self.chart_area = ft.Column(spacing=8)
        self.content = ft.Column([
            ft.Text(self.title, size=18, weight=ft.FontWeight.BOLD),
            self.status,
        ], scroll=ft.ScrollMode.AUTO, spacing=8)

    def _picker(self) -> ft.FilePicker:
        if not self._pickers:
            fp = ft.FilePicker()
            self._pickers.append(fp)
            self.page.services.append(fp)
        return self._pickers[0]

    def _add_figure(self, fig, name: str, height: int = 420,
                    data: pd.DataFrame | None = None) -> None:
        self.figures.append((name, fig))
        self.chart_area.controls.append(_fig_image(fig, height))
        buttons = [
            ft.Text(name, size=12, width=420),
            ft.TextButton("Export SVG",
                          on_click=lambda _e, f=fig, n=name: self._export_figure_async(f, n, "svg")),
            ft.TextButton("Export PDF",
                          on_click=lambda _e, f=fig, n=name: self._export_figure_async(f, n, "pdf")),
        ]
        if data is not None:
            buttons.append(ft.TextButton(
                "Export Data CSV",
                on_click=lambda _e, d=data.copy(), n=name: self._export_data_async(d, n)))
        self.chart_area.controls.append(ft.Row(buttons, wrap=True))

    async def _export_figure_async(self, fig, name: str, ext: str) -> None:
        safe = "".join(c if c.isalnum() or c in "-_" else "_" for c in name)
        try:
            data = _fig_bytes(fig, ext)
        except Exception as exc:  # noqa: BLE001
            self.status.value = f"Render {ext.upper()} failed: {exc}"
            self.notify(f"Export failed: {exc}", error=True)
            self.page.update()
            return
        path = await self._picker().save_file(
            file_name=f"{safe}.{ext}",
            file_type=ft.FilePickerFileType.CUSTOM,
            allowed_extensions=[ext],
            src_bytes=data)
        if not path:
            return
        try:
            target = Path(path)
            if target.exists() and target.stat().st_size == 0:
                target.write_bytes(data)
            size = target.stat().st_size if target.exists() else len(data)
            if size <= 0:
                raise OSError("Exported file is still 0 bytes")
            self.status.value = f"Exported {path} ({size} bytes)"
            self.notify(f"Exported {ext.upper()}: {target.name}")
        except Exception as exc:  # noqa: BLE001
            self.status.value = f"Export failed: {exc}"
            self.notify(f"Export failed: {exc}", error=True)
        self.page.update()

    async def _export_data_async(self, df: pd.DataFrame, name: str) -> None:
        safe = "".join(c if c.isalnum() or c in "-_" else "_" for c in name)
        try:
            payload = _fig_data_bytes(df)
        except Exception as exc:  # noqa: BLE001
            self.status.value = f"Failed to generate CSV: {exc}"
            self.notify(f"Export failed: {exc}", error=True)
            self.page.update()
            return
        path = await self._picker().save_file(
            file_name=f"{safe}_data.csv",
            file_type=ft.FilePickerFileType.CUSTOM,
            allowed_extensions=["csv"],
            src_bytes=payload)
        if not path:
            return
        try:
            target = Path(path)
            size = target.stat().st_size if target.exists() else len(payload)
            if size <= 0:
                raise OSError("Exported file is still 0 bytes")
            self.status.value = f"Exported {path} ({size} bytes)"
            self.notify(f"Exported CSV: {target.name}")
        except Exception as exc:  # noqa: BLE001
            self.status.value = f"Export failed: {exc}"
            self.notify(f"Export failed: {exc}", error=True)
        self.page.update()

    def _set_result(self, df: pd.DataFrame | None, *, message: str = "") -> None:
        self.result = df
        self.table = _table(df)
        self.status.value = message
        self.page.update()

    def _table_card(self) -> ft.Container:
        return ft.Container(height=220, content=ft.Column(
            [ft.Row([self.table], scroll=ft.ScrollMode.ALWAYS)],
            scroll=ft.ScrollMode.ALWAYS))

    def refresh(self) -> None:
        pass


class HomologyPanel(_Panel):
    key = "homology"
    title = "① Homology Inference"

    def __init__(self, store, on_change):
        super().__init__(store, on_change)
        self.fasta_files: list[str] = []
        self.b1_families: list[tuple[str, ft.Checkbox]] = []
        self.out_dir = ft.TextField(label="OrthoFinder output directory (no spaces)", expand=True)
        self.threads = ft.TextField(label="Threads", value="2", width=110)
        self.species = ft.TextField(label="Species IDs (comma separated, optional)")
        self.fasta_label = ft.Text("No FASTA selected")
        self.b1_dir = ft.TextField(label="B1 filtered_candidates directory", expand=True)
        self.merge = ft.Checkbox(label="Merge each genome into one FASTA", value=True)
        self.log = ft.TextField(multiline=True, min_lines=6, max_lines=14, read_only=True)
        self.btn_run = ft.FilledButton("Run OrthoFinder", on_click=self._run)
        self.btn_cancel = ft.OutlinedButton("Cancel", on_click=self._cancel, disabled=True)
        self.btn_import = ft.OutlinedButton("Import Existing Result", on_click=self._import_result)
        self._pickers: list[ft.FilePicker] = []
        self._cancel_event = threading.Event()
        self._busy = False
        self.content = ft.Column([
            ft.Text(self.title, size=18, weight=ft.FontWeight.BOLD),
            ft.Text("Generate FASTA from B1 candidate genes, or select multiple species FASTA files manually, then run Windows OrthoFinder."),
            ft.Row([self.b1_dir, ft.OutlinedButton("Select B1 directory", on_click=self._pick_b1),
                    ft.OutlinedButton("Generate OG input FASTA", on_click=self._build_b1)]),
            ft.Row([self.merge]), ft.Column(spacing=2),
            ft.Row([self.out_dir, ft.OutlinedButton("Select output directory", on_click=self._pick_out)]),
            ft.Row([self.threads, self.species,
                    ft.OutlinedButton("Select FASTA", on_click=self._pick_fasta),
                    self.btn_run, self.btn_cancel, self.btn_import], wrap=True),
            self.fasta_label, self.status, self.log,
        ], scroll=ft.ScrollMode.AUTO, spacing=8)
        self.family_list = self.content.controls[4]

    def _picker(self):
        fp = ft.FilePicker(); self._pickers.append(fp)
        self.page.services.append(fp); return fp

    async def _pick_b1(self, _e):
        fp = self._picker(); path = await fp.get_directory_path()
        if path:
            self.b1_dir.value = path
            try:
                names = services_og_inputs.families_in_filtered_dir(path)
            except Exception as exc:  # noqa: BLE001
                self.status.value = f"Failed to read B1 directory: {exc}"; names = []
            self.b1_families = []
            checks = []
            for name in names:
                cb = ft.Checkbox(label=name, value=True)
                self.b1_families.append((name, cb)); checks.append(cb)
            self.family_list.controls = checks or [ft.Text("No family subdirectories in this directory")]
            self.page.update()

    async def _build_b1(self, _e):
        families = [name for name, cb in self.b1_families if cb.value]
        if not self.b1_dir.value or not families:
            self.status.value = "Select a B1 directory and at least one family"; self.page.update(); return
        try:
            info = await asyncio.to_thread(
                services_og_inputs.build_og_fastas_from_dir,
                self.b1_dir.value, families,
                merge_per_genome=bool(self.merge.value and len(families) > 1))
            self.fasta_files = [str(p) for p in info.get("files", {}).values()]
            self.fasta_label.value = f"Generated {len(self.fasta_files)} FASTA files: {info.get('dir', '')}"
            self.status.value = f"Generated OG inputs: {info.get('dir', '')}"
            self.species.value = ", ".join(info.get("species") or ())
        except Exception as exc:  # noqa: BLE001
            self.status.value = f"Generation failed: {exc}"
        self.page.update()

    async def _pick_fasta(self, _e):
        fp = self._picker(); files = await fp.pick_files(allow_multiple=True, allowed_extensions=FASTA_EXT)
        self.fasta_files = [f.path for f in (files or []) if getattr(f, "path", None)]
        self.fasta_label.value = f"Selected {len(self.fasta_files)} FASTA files"
        self.page.update()

    async def _pick_out(self, _e):
        fp = self._picker(); path = await fp.get_directory_path()
        if path: self.out_dir.value = path
        self.page.update()

    async def _import_result(self, _e):
        fp = self._picker(); path = await fp.get_directory_path()
        if not path: return
        report, matrix = await asyncio.to_thread(services_og.import_orthofinder_results, path)
        self.log.value += report.text() + "\n"
        if matrix is None:
            self.status.value = "Import failed: Orthogroups.GeneCount.tsv not found in directory"
        else:
            self.store.gene_count = matrix
            self.store.reports.append(report)
            self.status.value = f"Imported {matrix.mat.shape[0]} OG x {matrix.mat.shape[1]} Genome"
            self.on_change()
        self.page.update()

    async def _run(self, _e):
        if self._busy: return
        if len(self.fasta_files) < 2:
            self.status.value = "Select at least 2 protein FASTA files"; self.page.update(); return
        out = self.out_dir.value.strip() or str(Path(self.controller.root if hasattr(self, "controller") else Path.cwd()) / "orthofinder_windows")
        if " " in out:
            self.status.value = "Output directory cannot contain spaces (OrthoFinder Runtime limitation)"; self.page.update(); return
        # OrthoFinder Runtime 的旧兜底路径指向已Remove的正式 release; 优先指定Bundled DIAMOND。
        bundled_diamond = apppaths.app_dir() / "external_tools" / "diamond" / "diamond.exe"
        if bundled_diamond.is_file():
            os.environ["PANVAR_DIAMOND_EXE"] = str(bundled_diamond)
        self._cancel_event.clear(); self._busy = True
        self.btn_run.disabled = True; self.btn_cancel.disabled = False
        self.status.value = "OrthoFinder running..."; self.page.update()
        class Ctx:
            cancelled = False
            def __init__(self, e): self.e = e
            def note(self, text): pass
            def step(self, *a, **k): pass
            def check(self):
                if self._e.is_set(): raise RuntimeError("Cancelled by user")
        try:
            converted = await asyncio.to_thread(
                run_orthofinder_windows_task, Ctx(self._cancel_event),
                fasta_paths=tuple(Path(p) for p in self.fasta_files),
                out_root=Path(out), species_text=self.species.value.strip(),
                threads=int(self.threads.value or 2))
            report = apply_converted_result(self.store, converted)
            self.store.reports.append(report)
            self.log.value += report.text() + "\n"
            self.status.value = f"Done: {converted.gene_count.mat.shape[0]} OG x {converted.gene_count.mat.shape[1]} Genome"
            self.on_change()
        except Exception as exc:  # noqa: BLE001
            self.status.value = f"OrthoFinder failed: {exc}"
        finally:
            self._busy = False; self.btn_run.disabled = False; self.btn_cancel.disabled = True
            self.page.update()

    def _cancel(self, _e):
        self._cancel_event.set()
        self.status.value = "Cancellation requested: will stop after current step"
        self.page.update()


class DataPanel(_Panel):
    key = "data"
    title = "② Data"

    def __init__(self, store, on_change):
        super().__init__(store, on_change)
        self.gc_label = ft.Text("GeneCount: not imported")
        self.trait_label = ft.Text("Trait: not imported")
        self.og_label = ft.Text("OrthoFinder Result: not imported")
        self.match = ft.Text("")
        self.log = ft.TextField(multiline=True, min_lines=8, max_lines=16, read_only=True)
        self._pickers: list[ft.FilePicker] = []
        self.content = ft.Column([
            ft.Text(self.title, size=18, weight=ft.FontWeight.BOLD),
            ft.Text("Import Orthogroups.GeneCount.tsv and trait table; analysis uses the intersection of genomes."),
            ft.Row([ft.OutlinedButton("Import GeneCount", on_click=self._pick_gc),
                    ft.OutlinedButton("Import Trait", on_click=self._pick_trait),
                    ft.OutlinedButton("Import Previous OG Result", on_click=self._pick_og_result)], wrap=True),
            self.gc_label, self.trait_label, self.og_label, self.match, self.status, self.log,
        ], scroll=ft.ScrollMode.AUTO, spacing=8)

    def _picker(self):
        fp = ft.FilePicker(); self._pickers.append(fp)
        self.page.services.append(fp); return fp

    def _og_initial_dir(self) -> str | None:
        meta = self.store.orthofinder or {}
        for key in ("converted_dir", "results_dir"):
            value = str(meta.get(key) or "")
            if value and Path(value).is_dir():
                return value
        return None

    async def _pick_gc(self, _e):
        fp = self._picker(); files = await fp.pick_files(
            allow_multiple=False, initial_directory=self._og_initial_dir(),
            allowed_extensions=["tsv", "txt", "TSV", "TXT"])
        if not files: return
        report, matrix = await asyncio.to_thread(services_og.import_gene_count, files[0].path)
        self.log.value += report.text() + "\n"
        if matrix is not None:
            self.store.gene_count = matrix; self.store.reports.append(report)
            self.gc_label.value = f"GeneCount: {matrix.mat.shape[0]} OG x {matrix.mat.shape[1]} Genome"
        self._update_match(); self.on_change(); self.page.update()

    async def _pick_og_result(self, _e):
        fp = self._picker(); files = await fp.pick_files(
            allow_multiple=False, initial_directory=self._og_initial_dir(),
            allowed_extensions=["tsv", "txt", "TSV", "TXT"])
        if not files:
            return
        path = Path(files[0].path)
        report, matrix = await asyncio.to_thread(services_og.import_gene_count, path)
        self.log.value += report.text() + "\n"
        if matrix is None:
            self.og_label.value = "OrthoFinder Result: import failed"
            self.status.value = "Cannot read selected GeneCount TSV"
            self.page.update(); return
        self.store.gene_count = matrix
        self.store.orthofinder = {"converted_dir": str(path.parent)}
        self.store.reports.append(report)
        self.og_label.value = (
            f"OrthoFinder Result: {matrix.mat.shape[0]} OG x "
            f"{matrix.mat.shape[1]} Genome")
        self.gc_label.value = self.og_label.value
        self._update_match()
        self.on_change()
        self.page.update()

    async def _pick_trait(self, _e):
        fp = self._picker(); files = await fp.pick_files(
            allow_multiple=False, initial_directory=self._og_initial_dir(),
            allowed_extensions=["tsv", "txt", "csv", "TSV", "TXT", "CSV"])
        if not files: return
        report, table = await asyncio.to_thread(services_og.import_trait, files[0].path)
        self.log.value += report.text() + "\n"
        if table is not None:
            self.store.trait = table; self.store.reports.append(report)
            self.trait_label.value = f"Trait: {len(table.genomes)} Genome · {table.df.shape[0]} traits"
        self._update_match(); self.on_change(); self.page.update()

    def _update_match(self):
        mat, trait = self.store.gene_count, self.store.trait
        if mat is None or trait is None:
            self.match.value = "Genome match: GeneCount and Trait are not both imported"
            return
        a = [str(x) for x in mat.mat.columns]
        b = [str(x) for x in trait.genomes]
        shared = [x for x in a if x in set(b)]
        self.match.value = f"Analyzable genomes: {len(shared)}; intersection: {', '.join(shared) or 'None'}"
        self.log.value += "[Genome match] " + self.match.value + "\n"

    def refresh(self):
        self._update_match()


class CompositionPanel(_Panel):
    key = "composition"
    title = "③ Pangenome Composition"

    def __init__(self, store, on_change):
        super().__init__(store, on_change)
        self.source = ft.Dropdown(label="Data source", value="gc", options=[
            ft.DropdownOption("gc", "GeneCount table"), ft.DropdownOption("og", "Derived OG matrix")])
        self.metric = ft.Dropdown(label="Statistic dimension", value="og", options=[
            ft.DropdownOption("og", "OG count"), ft.DropdownOption("gene", "Gene copy number")])
        self.softcore = ft.Checkbox(label="Separate Soft-core", value=True)
        self.shell_min = ft.TextField(label="Minimum genomes in shell", value="3", width=180)
        self.labels = ft.Checkbox(label="Show value labels", value=True)
        self.genomes = ft.Column(spacing=1)
        self.btn_run = ft.FilledButton("Run Composition", on_click=self._run)
        self.content = ft.Column([
            ft.Text(self.title, size=18, weight=ft.FontWeight.BOLD),
            ft.Row([self.source, self.metric, self.shell_min, self.softcore, self.labels], wrap=True),
            ft.Text("Include genomes"), self.genomes, self.btn_run, self.status,
            self.chart_area, self._table_card(),
        ], scroll=ft.ScrollMode.AUTO, spacing=8)

    def refresh(self):
        base = self.store.og if self.source.value == "og" else self.store.gene_count
        cols = [] if base is None else [str(c) for c in base.mat.columns]
        existing = [c.label for c in self.genomes.controls
                    if isinstance(c, ft.Checkbox)]
        if existing != cols or (not cols and not self.genomes.controls):
            self.genomes.controls = [
                ft.Checkbox(label=c, value=True) for c in cols
            ] or [ft.Text("Import GeneCount first")]

    def _run(self, _e):
        if self.store.gene_count is None:
            self.status.value = "Import GeneCount in ② Data first"; self.page.update(); return
        self.store.pan_source = "gc" if self.metric.value == "gene" else self.source.value
        self.store.pan_softcore = bool(self.softcore.value)
        self.store.pan_shell_min = int(self.shell_min.value or 3)
        chosen = [c.label for c in self.genomes.controls if isinstance(c, ft.Checkbox) and c.value]
        self.store.pan_genomes = chosen
        matrix = self.store.pan_matrix()
        if matrix is None or matrix.mat.shape[1] < 2:
            self.status.value = "At least 2 genomes required"; self.page.update(); return
        pan = pg_og.pan_classification(matrix.mat, softcore=self.store.pan_softcore,
                                       shell_min=self.store.pan_shell_min)
        og_sum = pg_og.class_summary(pan)
        gene_sum = pg_og.gene_summary(pan)
        per = pg_og.per_genome_class_counts(matrix.mat, pan)
        self.result = pan
        metric = self.metric.value
        if metric == "gene":
            chart_summary = gene_sum
            donut_title = "Pangenome gene composition"
            occ_metric = "gene"
            stacked_col = "Gene_number"
            stacked_label = "gene copies"
            metric_tag = "Gene copies"
        else:
            chart_summary = og_sum
            donut_title = "Pangenome OG composition"
            occ_metric = "og"
            stacked_col = "OG_number"
            stacked_label = "orthogroups"
            metric_tag = "OGs"
        self.chart_area.controls = []
        self._add_figure(og_charts.class_donut(
            chart_summary, show_label=bool(self.labels.value), title=donut_title),
            "composition_donut", 340, data=chart_summary)
        self._add_figure(og_charts.occupancy_bars(
            pan, matrix.mat.shape[1], metric=occ_metric),
            "composition_occupancy", 340,
            data=og_charts.occupancy_table(pan, matrix.mat.shape[1], metric=occ_metric))
        self._add_figure(og_charts.class_stacked(
            per, value_col=stacked_col, value_label=stacked_label),
            "composition_stacked", 340,
            data=per.loc[:, ["Genome", "Class", "OG_number", "Gene_number"]])
        shown = pd.DataFrame({
            "Class": og_sum["Class"], "OGs": og_sum["n"], "OG %": og_sum["percentage"].round(2),
            "Genes": gene_sum["n"], "Gene %": gene_sum["percentage"].round(2)})
        self._set_result(shown, message=f"{matrix.mat.shape[0]} OG x {matrix.mat.shape[1]} Genome")


class CorePanPanel(_Panel):
    key = "core_pan"
    title = "④ Core-Pan Curve"

    def __init__(self, store, on_change):
        super().__init__(store, on_change)
        self.perm = ft.TextField(label="Permutations", value="100", width=140)
        self.seed = ft.TextField(label="Random seed", value="123", width=140)
        self.ribbon = ft.Checkbox(label="Show 95% interval band", value=True)
        self.btn_run = ft.FilledButton("Run Core-Pan", on_click=self._run)
        self.content = ft.Column([
            ft.Text(self.title, size=18, weight=ft.FontWeight.BOLD),
            ft.Row([self.perm, self.seed, self.ribbon, self.btn_run], wrap=True),
            self.status, self.chart_area, self._table_card(),
        ], scroll=ft.ScrollMode.AUTO, spacing=8)

    def _run(self, _e):
        matrix = self.store.pan_matrix()
        if matrix is None or matrix.mat.shape[1] < 2:
            self.status.value = "Select at least 2 genomes in ③ first"; self.page.update(); return
        curve = pg_og.pan_accumulation(matrix.mat, n_perm=int(self.perm.value or 100),
                                       seed=int(self.seed.value or 123))
        summary = pg_og.summarise_curve(curve)
        if summary.empty:
            self.status.value = "Curve is empty"; self.page.update(); return
        self.result = summary
        long = pg_og.curve_to_long(summary)
        n = matrix.mat.shape[1]
        self.chart_area.controls = []
        self._add_figure(
            og_charts.accumulation_curve(long, n, ribbon=bool(self.ribbon.value)),
            "core_pan_curve", 400, data=long)
        shown = summary.copy()
        shown.columns = ["Genomes", "Pan mean", "Pan 2.5%", "Pan 97.5%",
                         "Core mean", "Core 2.5%", "Core 97.5%"]
        self._set_result(shown, message=f"{int(self.perm.value or 100)} permutations x {n} Genome")


class HeatmapPanel(_Panel):
    key = "heatmap"
    title = "⑤ Copy Number Heatmap"

    def __init__(self, store, on_change):
        super().__init__(store, on_change)
        self.max_og = ft.TextField(label="Max OGs to show", value="400", width=160)
        self.show_bar = ft.Checkbox(label="Show right stacked bar", value=True)
        self.bar_metric = ft.Dropdown(label="Right bar statistic", value="gene", options=[
            ft.DropdownOption("gene", "Gene count (sum of copies)"),
            ft.DropdownOption("og", "OG count (online edition scope)")])
        self.legend = ft.Dropdown(label="Legend position", value="right", options=[
            ft.DropdownOption("right", "Right"), ft.DropdownOption("bottom", "Bottom")])
        self.btn_run = ft.FilledButton("Run Heatmap", on_click=self._run)
        self.grid = ft.Column(spacing=1)
        self.content = ft.Column([
            ft.Text(self.title, size=18, weight=ft.FontWeight.BOLD),
            ft.Row([self.max_og, self.show_bar, self.bar_metric, self.legend, self.btn_run], wrap=True),
            self.status, self.chart_area,
            ft.Container(height=300, content=ft.Column([self.grid], scroll=ft.ScrollMode.ALWAYS)),
            self._table_card(),
        ], scroll=ft.ScrollMode.AUTO, spacing=8)

    def _run(self, _e):
        matrix = self.store.pan_matrix(); pan = self.store.pan_classification()
        if matrix is None or pan is None:
            self.status.value = "Select data source and genomes in ③ first"; self.page.update(); return
        order = pg_og.heatmap_order(matrix.mat, pan, max_og=int(self.max_og.value or 400))
        shown = matrix.mat.loc[order]
        self.result = shown.reset_index()
        self.chart_area.controls = []
        self._add_figure(
            og_charts.copy_number_heatmap(
                matrix.mat, pan, max_og=int(self.max_og.value or 400),
                show_bar=bool(self.show_bar.value),
                legend_position=str(self.legend.value or "right"),
                bar_metric=str(self.bar_metric.value or "gene")),
            "copy_number_heatmap", 480, data=self.result)
        self._set_result(self.result, message=f"Show {len(order)} / {matrix.mat.shape[0]} OG")


class MultiAssocPanel(_Panel):
    key = "multi_assoc"
    title = "⑥ Multi-state OG Association"

    def __init__(self, store, on_change):
        super().__init__(store, on_change)
        self.min_n = ft.TextField(label="Min valid samples", value="3", width=140)
        self.min_states = ft.TextField(label="Min copy states", value="3", width=140)
        self.adjust = ft.Dropdown(label="Multiple correction", value="BH", options=[
            ft.DropdownOption("BH", "FDR (BH)"), ft.DropdownOption("none", "P value")])
        self.pcut = ft.TextField(label="Significance threshold", value="0.05", width=140)
        self.labels = ft.TextField(label="Label OGs per trait", value="3", width=140)
        self.ncol = ft.TextField(label="Facet columns", value="3", width=120)
        self.free_y = ft.Checkbox(label="Independent Y axis", value=False)
        self.btn_run = ft.FilledButton("Run Multi-state", on_click=self._run)
        self.genomes = ft.Column(spacing=1)
        self.traits = ft.Column(spacing=1)
        self.content = ft.Column([
            ft.Text(self.title, size=18, weight=ft.FontWeight.BOLD),
            ft.Row([self.min_n, self.min_states, self.adjust, self.pcut, self.labels,
                    self.ncol, self.free_y, self.btn_run], wrap=True),
            ft.Text("Genome"), self.genomes, ft.Text("Trait"), self.traits,
            self.status, self.chart_area, self._table_card(),
        ], scroll=ft.ScrollMode.AUTO, spacing=8)

    def refresh(self):
        genomes = self.store.assoc_genomes()
        existing_g = [c.label for c in self.genomes.controls
                      if isinstance(c, ft.Checkbox)]
        if existing_g != genomes or (not genomes and not self.genomes.controls):
            self.genomes.controls = [
                ft.Checkbox(label=g, value=True) for g in genomes]
        traits = self.store.trait_ids()
        existing_t = [c.label for c in self.traits.controls
                      if isinstance(c, ft.Checkbox)]
        if existing_t != traits or (not traits and not self.traits.controls):
            self.traits.controls = [
                ft.Checkbox(label=t, value=True) for t in traits]

    def _run(self, _e):
        if self.store.trait is None or self.store.og is None:
            self.status.value = "Import GeneCount and Trait in ② first"; self.page.update(); return
        genomes = [c.label for c in self.genomes.controls if isinstance(c, ft.Checkbox) and c.value]
        traits = [c.label for c in self.traits.controls if isinstance(c, ft.Checkbox) and c.value]
        trait = self.store.trait if not traits else None
        if trait is None and traits:
            trait = services_og.subset_trait(self.store.trait, traits)
        res = pg_assoc.spearman_multi(self.store.og.mat, trait, genomes,
                                      min_n=int(self.min_n.value or 3),
                                      min_states=int(self.min_states.value or 3),
                                      adjust=self.adjust.value)
        if res is None or res.empty:
            self.status.value = "No results to compute"; self.page.update(); return
        res = res.assign(Direction=pg_assoc.direction_column(res, float(self.pcut.value or 0.05)))
        self.result = res
        self.chart_area.controls = []
        self._add_figure(og_charts.volcano(
            res, p_cut=float(self.pcut.value or 0.05),
            labels=int(self.labels.value or 3),
            ncol=int(self.ncol.value or 3),
            free_y=bool(self.free_y.value)),
            "multi_state_volcano", 460, data=res)
        self._set_result(res, message=f"{len(genomes)} Genome x {len(traits) or 'All'} Trait")


class TwoAssocPanel(_Panel):
    key = "two_assoc"
    title = "⑦ Two-state OG Association"

    def __init__(self, store, on_change):
        super().__init__(store, on_change)
        self.min_group = ft.TextField(label="Min samples per group", value="2", width=140)
        self.adjust = ft.Dropdown(label="Multiple correction", value="BH", options=[
            ft.DropdownOption("BH", "FDR (BH)"), ft.DropdownOption("none", "P value")])
        self.pcut = ft.TextField(label="Significance threshold", value="0.05", width=140)
        self.max_facet = ft.TextField(label="Max OGs to show", value="48", width=150)
        self.ncol = ft.TextField(label="Facet columns", value="8", width=120)
        self.btn_run = ft.FilledButton("Run Two-state", on_click=self._run)
        self.content = ft.Column([
            ft.Text(self.title, size=18, weight=ft.FontWeight.BOLD),
            ft.Row([self.min_group, self.adjust, self.pcut, self.max_facet,
                    self.ncol, self.btn_run], wrap=True),
            self.status, self.chart_area, self._table_card(),
        ], scroll=ft.ScrollMode.AUTO, spacing=8)

    def _run(self, _e):
        if self.store.trait is None or self.store.og is None:
            self.status.value = "Import GeneCount and Trait in ② first"; self.page.update(); return
        genomes = self.store.assoc_genomes()
        res = pg_assoc.ttest_two(self.store.og.mat, self.store.trait, genomes,
                                 min_group=int(self.min_group.value or 2),
                                 adjust=self.adjust.value)
        if res is None or res.empty:
            self.status.value = "No results to compute"; self.page.update(); return
        self.result = res
        p_cut = float(self.pcut.value or 0.05)
        sig = res.loc[pd.to_numeric(res["P_adj"], errors="coerce") < p_cut]
        plot_data = pg_assoc.two_state_plot_data(
            sig, self.store.og.mat, self.store.trait, self.store.assoc_genomes(),
            max_facet=int(self.max_facet.value or 48))
        figure = (og_charts.two_state_box(plot_data, ncol=int(self.ncol.value or 8))
                  if plot_data is not None else
                  og_charts.empty_figure("No results above the threshold"))
        self.chart_area.controls = []
        self._add_figure(figure, "two_state_box", 460,
                         data=(plot_data or {}).get("data"))
        self._set_result(res, message=f"{len(sig)} OGs below threshold {p_cut:g}")


class SingleOGPanel(_Panel):
    key = "single_og"
    title = "⑧ Single OG Search"

    def __init__(self, store, on_change):
        super().__init__(store, on_change)
        self.og = ft.Dropdown(label="Orthogroup", editable=True)
        self.trait = ft.Dropdown(label="Trait")
        self.btn_run = ft.FilledButton("Search", on_click=self._run)
        self.content = ft.Column([
            ft.Text(self.title, size=18, weight=ft.FontWeight.BOLD),
            ft.Row([self.og, self.trait, self.btn_run], wrap=True),
            self.status, self.chart_area, self._table_card(),
        ], scroll=ft.ScrollMode.AUTO, spacing=8)

    def refresh(self):
        og = self.store.og
        names = [] if og is None else [str(x) for x in og.mat.index][:2000]
        existing = [str(opt.key) for opt in self.og.options]
        if existing != names:
            self.og.options = [ft.DropdownOption(key=n, text=n) for n in names]
        if names and not self.og.value:
            self.og.value = names[0]
        traits = self.store.trait_ids()
        existing_t = [str(opt.key) for opt in self.trait.options]
        if existing_t != traits:
            self.trait.options = [ft.DropdownOption(key=t, text=t) for t in traits]
        if traits and not self.trait.value:
            self.trait.value = traits[0]

    def _run(self, _e):
        if self.store.trait is None or self.store.og is None:
            self.status.value = "Import GeneCount and Trait in ② first"; self.page.update(); return
        og_id, trait_name = str(self.og.value or ""), str(self.trait.value or "")
        detail = pg_assoc.single_og_detail(og_id, self.store.og.mat, self.store.trait,
                                            self.store.assoc_genomes(), trait_name)
        if detail.empty:
            self.status.value = "No valid data for this OG/Trait"; self.page.update(); return
        test = pg_assoc.single_og_test(detail["CopyNumber"].to_numpy(dtype="float64"),
                                       detail["Value"].to_numpy(dtype="float64"))
        self.result = detail
        figure = og_charts.single_og_box(
            detail, og_id, trait_name, p_value=float(test["p"]),
            method=str(test["method"]))
        self.chart_area.controls = []
        self._add_figure(figure, f"single_{og_id}_{trait_name}", 360, data=detail)
        self._set_result(detail, message=f"{og_id} vs {trait_name} · P={test['p']}")


class OGView(ft.Container):
    """Eight-page OG Analysis shell with one shared OGDataStore."""

    keys = ("homology", "data", "composition", "core_pan", "heatmap",
            "multi_assoc", "two_assoc", "single_og")

    def __init__(self, controller, notify) -> None:
        super().__init__(expand=True, padding=8)
        self.controller = controller
        self.notify = notify
        self.store = OGDataStore()
        self.panels = {
            "homology": HomologyPanel(self.store, self._on_store_change),
            "data": DataPanel(self.store, self._on_store_change),
            "composition": CompositionPanel(self.store, self._on_store_change),
            "core_pan": CorePanPanel(self.store, self._on_store_change),
            "heatmap": HeatmapPanel(self.store, self._on_store_change),
            "multi_assoc": MultiAssocPanel(self.store, self._on_store_change),
            "two_assoc": TwoAssocPanel(self.store, self._on_store_change),
            "single_og": SingleOGPanel(self.store, self._on_store_change),
        }
        for panel in self.panels.values():
            panel.notify = notify
        for panel in self.panels.values():
            panel.controller = controller
        self.hint = ft.Text("No data imported yet; use ① or ② first.")
        self.body = ft.Container(expand=True)
        self.nav_buttons: dict[str, ft.TextButton] = {}
        nav = []
        labels = {
            "homology": "① Homology Inference", "data": "② Data",
            "composition": "③ Composition", "core_pan": "④ Core-Pan",
            "heatmap": "⑤ Heatmap", "multi_assoc": "⑥ Multi-assoc",
            "two_assoc": "⑦ Two-assoc", "single_og": "⑧ Single OG",
        }
        for key in self.keys:
            btn = ft.TextButton(labels[key], on_click=lambda _e, k=key: self.show(k))
            self.nav_buttons[key] = btn; nav.append(btn)
        self.content = ft.Row([
            ft.Container(width=220, padding=6, content=ft.Column([
                ft.Text("OG Analysis", size=18, weight=ft.FontWeight.BOLD),
                self.hint, ft.Divider(), *nav,
            ], spacing=3)),
            ft.VerticalDivider(width=1), self.body,
        ], expand=True)
        self._current = ""

    def _on_store_change(self):
        n = 0 if self.store.gene_count is None else self.store.gene_count.mat.shape[0]
        self.hint.value = f"GeneCount: {n} OG · Trait: {0 if self.store.trait is None else len(self.store.trait.genomes)} genomes"
        if self._current in self.panels:
            self.panels[self._current].refresh()
        self.page.update()

    def show(self, key: str):
        self._current = key
        panel = self.panels[key]
        self.body.content = panel
        for k, btn in self.nav_buttons.items():
            btn.style = ft.ButtonStyle(bgcolor=ft.Colors.BLUE_50 if k == key else None)
        self.page.update()
        panel.refresh()

    def refresh(self):
        if not self._current:
            self.show("homology")
            return
        self.panels[self._current].refresh()
        self.page.update()
