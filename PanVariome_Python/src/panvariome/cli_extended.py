"""Extended CLI command groups that mirror the Flet desktop pages."""

from __future__ import annotations

import json
import shutil
import statistics
from pathlib import Path
from typing import Any

import typer
from rich import box as rich_box
from rich.table import Table

from panvariome.core.exceptions import PanVariomeError

_out = None
_out_json = None
_fail = None
_project_dir = None
_CliCtx = None


def _emit(payload: Any, json_out: bool) -> None:
    if json_out:
        _out_json(payload)
    else:
        _out(payload)


def _as_json(payload: Any, json_out: bool) -> bool:
    if json_out:
        _out_json(payload)
        return True
    return False


def _length_rows(lengths: dict[str, dict[str, int]]) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for genome, values in sorted(lengths.items()):
        items = list(values.values())
        rows.append({
            "Genome": genome,
            "Count": len(items),
            "Min": min(items) if items else "-",
            "Median": round(statistics.median(items), 1) if items else "-",
            "Max": max(items) if items else "-",
            "Total_AA": sum(items),
        })
    return rows


def _parse_params(raw_json: str, pairs: list[str]) -> dict[str, Any]:
    params: dict[str, Any] = {}
    if raw_json:
        try:
            loaded = json.loads(raw_json)
        except json.JSONDecodeError as exc:
            raise typer.BadParameter(f"--params-json 不是合法 JSON：{exc}") from exc
        if not isinstance(loaded, dict):
            raise typer.BadParameter("--params-json 必须是 JSON 对象")
        params.update(loaded)
    for item in pairs:
        if "=" not in item:
            raise typer.BadParameter(f"--param 需要 key=value：{item}")
        key, value = item.split("=", 1)
        key = key.strip()
        if not key:
            raise typer.BadParameter(f"--param key 不能为空：{item}")
        params[key] = value.strip()
    return params


def _print_rows(rows: list[dict[str, Any]], title: str = "") -> None:
    if not rows:
        _out("[yellow]没有数据[/yellow]")
        return
    columns = list(rows[0].keys())
    table = Table(title=title or None, box=rich_box.SIMPLE)
    for col in columns:
        table.add_column(str(col))
    for row in rows:
        table.add_row(*[str(row.get(col, "")) for col in columns])
    _out(table)


def _delete_path(path: Path, *, root: Path) -> bool:
    try:
        resolved = path.expanduser().resolve()
        if not resolved.exists() or resolved == root.resolve():
            return False
        shutil.rmtree(resolved)
        return True
    except OSError:
        return False


def register(
    app: typer.Typer,
    b1_app: typer.Typer,
    og_app: typer.Typer,
    out,
    out_json,
    fail,
    project_dir,
    cli_ctx,
) -> None:
    global _out, _out_json, _fail, _project_dir, _CliCtx
    _out, _out_json, _fail = out, out_json, fail
    _project_dir, _CliCtx = project_dir, cli_ctx

    # ------------------------------------------------------------------
    # project / genome / preparation
    # ------------------------------------------------------------------
    project_app = typer.Typer(add_completion=False, no_args_is_help=True,
                              help="项目创建、查看与保存。")
    genome_app = typer.Typer(add_completion=False, no_args_is_help=True,
                             help="Genome 集合管理：扫描、添加、替换、删除、历史。")
    preparation_app = typer.Typer(add_completion=False, no_args_is_help=True,
                                  help="Genome Preparation。")
    settings_app = typer.Typer(add_completion=False, no_args_is_help=True,
                               help="路径、依赖与工具路径设置。")
    logs_app = typer.Typer(add_completion=False, no_args_is_help=True,
                           help="查看运行日志。")
    app.add_typer(project_app, name="project")
    app.add_typer(genome_app, name="genome")
    app.add_typer(preparation_app, name="preparation")
    app.add_typer(settings_app, name="settings")
    app.add_typer(logs_app, name="logs")

    @project_app.command("create")
    def project_create(
        project_id: str = typer.Option(..., "--project-id", help="项目 ID。"),
        root: Path = typer.Option(Path("."), "--project-dir", "-d", help="项目目录。"),
        name: str = typer.Option("", "--name", help="项目名称。"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """创建新项目（目标目录必须为空）。"""
        from panvariome.gui import services_project as sp

        try:
            payload = sp.create_project(project_id=project_id, root=root, project_name=name)
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]项目已创建[/green] {payload.get('root')}")

    @project_app.command("show")
    def project_show(
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """查看项目快照（Genome 状态、准备状态、错误）。"""
        from panvariome.gui import services_project as sp

        try:
            root = _project_dir(project)
            payload = sp.project_snapshot(root)
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        rows = list(payload.get("genomes") or [])
        _print_rows(rows, title=f"项目 {root}")

    @project_app.command("save")
    def project_save(
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """保存项目。"""
        from panvariome.gui import services_project as sp

        try:
            root = _project_dir(project)
            payload = sp.save_project(root)
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]项目已保存[/green] {payload.get('path')}")

    @genome_app.command("list")
    def genome_list(
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """列出项目 Genome 与状态。"""
        from panvariome.gui import services_project as sp

        try:
            root = _project_dir(project)
            payload = sp.project_snapshot(root)
        except PanVariomeError as exc:
            _fail(exc); return
        rows = list(payload.get("genomes") or [])
        if _as_json(rows, json_out):
            return
        _print_rows(rows, title="Genome Collection")

    @genome_app.command("discover-batch")
    def genome_discover_batch(
        dna: list[Path] = typer.Option([], "--dna", help="DNA FASTA；可重复。"),
        gff: list[Path] = typer.Option([], "--gff", help="GFF3；可重复。"),
        protein: list[Path] = typer.Option([], "--protein", help="Protein FASTA；可重复。"),
        cds: list[Path] = typer.Option([], "--cds", help="CDS FASTA；可重复。"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """按同名规则扫描批量 Genome 输入并预览配对。"""
        from panvariome.gui import services_project as sp

        try:
            preview = sp.discover_batch_pairs(list(dna), list(gff), list(protein), list(cds))
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(preview, json_out):
            return
        _print_rows(list(preview.get("rows") or []), title="批量导入预览")
        for issue in preview.get("issues") or []:
            _out(f"[yellow]提示[/yellow] {issue}")

    @genome_app.command("add-batch")
    def genome_add_batch(
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        dna: list[Path] = typer.Option([], "--dna", help="DNA FASTA；可重复。"),
        gff: list[Path] = typer.Option([], "--gff", help="GFF3；可重复。"),
        protein: list[Path] = typer.Option([], "--protein", help="Protein FASTA；可重复。"),
        cds: list[Path] = typer.Option([], "--cds", help="CDS FASTA；可重复。"),
        species: str = typer.Option("", "--species"),
        assembly: str = typer.Option("", "--assembly"),
        subgenome: str = typer.Option("", "--subgenome"),
        annotation_source: str = typer.Option("", "--annotation-source"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """扫描并批量导入 Genome（整批校验失败则不写入）。"""
        from panvariome.gui import services_project as sp

        try:
            root = _project_dir(project)
            preview = sp.discover_batch_pairs(list(dna), list(gff), list(protein), list(cds))
            rows = [r for r in (preview.get("rows") or [])
                    if r.get("gff3") and (r.get("dna_fasta") or r.get("protein_fasta"))]
            payload = sp.add_genomes_batch(
                root, rows, species=species, assembly=assembly,
                subgenome=subgenome, annotation_source=annotation_source)
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]批量导入完成[/green] {len(payload.get('results') or [])} 个 Genome")

    @genome_app.command("add")
    def genome_add(
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        genome_id: str = typer.Option(..., "--genome-id"),
        gff3: Path = typer.Option(..., "--gff3"),
        dna: Path | None = typer.Option(None, "--dna"),
        protein: Path | None = typer.Option(None, "--protein"),
        cds: Path | None = typer.Option(None, "--cds"),
        species: str = typer.Option("", "--species"),
        assembly: str = typer.Option("", "--assembly"),
        subgenome: str = typer.Option("", "--subgenome"),
        annotation_source: str = typer.Option("", "--annotation-source"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """添加单个 Genome。"""
        from panvariome.gui import services_project as sp

        try:
            root = _project_dir(project)
            payload = sp.add_genome(
                root, genome_id=genome_id, gff3=gff3, dna_fasta=dna,
                protein_fasta=protein, cds_fasta=cds, species=species,
                assembly=assembly, subgenome=subgenome,
                annotation_source=annotation_source)
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]Genome 已添加[/green] {genome_id}")

    @genome_app.command("update-files")
    def genome_update_files(
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        genome_id: str = typer.Option(..., "--genome-id"),
        dna: Path | None = typer.Option(None, "--dna"),
        protein: Path | None = typer.Option(None, "--protein"),
        gff3: Path | None = typer.Option(None, "--gff3"),
        cds: Path | None = typer.Option(None, "--cds"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """给已有 Genome 补齐空文件槽位。"""
        from panvariome.gui import services_project as sp

        try:
            root = _project_dir(project)
            payload = sp.update_genome_files(
                root, genome_id, dna_fasta=dna, protein_fasta=protein,
                gff3=gff3, cds_fasta=cds)
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]Genome 文件已更新[/green] {genome_id}")

    @genome_app.command("replace-files")
    def genome_replace_files(
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        genome_id: str = typer.Option(..., "--genome-id"),
        dna: Path | None = typer.Option(None, "--dna"),
        protein: Path | None = typer.Option(None, "--protein"),
        gff3: Path | None = typer.Option(None, "--gff3"),
        cds: Path | None = typer.Option(None, "--cds"),
        rerun_preparation: bool = typer.Option(False, "--rerun-preparation"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """替换已有 Genome 的单个或多个文件。"""
        from panvariome.gui import services_project as sp

        try:
            root = _project_dir(project)
            payload = sp.replace_genome_files(
                root, genome_id, dna_fasta=dna, protein_fasta=protein,
                cds_fasta=cds, gff3=gff3,
                rerun_preparation=bool(rerun_preparation))
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]Genome 文件已替换[/green] {genome_id}")

    @genome_app.command("remove")
    def genome_remove(
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        genome_id: str = typer.Option(..., "--genome-id"),
        force: bool = typer.Option(False, "--force", help="强制删除已有 prepared/结果的 Genome。"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """从项目删除 Genome（不删除用户原始输入文件）。"""
        from panvariome.gui import services_project as sp

        try:
            root = _project_dir(project)
            payload = sp.remove_genome(root, genome_id, force=bool(force))
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]Genome 已删除[/green] {genome_id}")

    @genome_app.command("history")
    def genome_history(
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        genome_id: str = typer.Option(..., "--genome-id"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """查看 Genome 文件替换历史。"""
        from panvariome.gui import services_project as sp

        try:
            root = _project_dir(project)
            rows = sp.get_genome_file_history(root, genome_id)
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(rows, json_out):
            return
        _print_rows(rows, title=f"{genome_id} 替换历史")

    @genome_app.command("validate")
    def genome_validate(
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        genome_id: str = typer.Option(..., "--genome-id"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """校验项目中的 Genome 输入。"""
        from panvariome.gui import services_project as sp

        try:
            root = _project_dir(project)
            payload = sp.validate_genome(root, genome_id)
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"{genome_id}: {'valid' if payload.get('ok') else 'invalid'}")
        for issue in payload.get("issues") or []:
            _out(f"  - {issue.get('level')}: {issue.get('message')}")

    @preparation_app.command("run")
    def preparation_run(
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        genome: list[str] = typer.Option([], "--genome", "-g", help="Genome；可重复。留空=全部。"),
        force: bool = typer.Option(False, "--force", help="强制重建 prepared 产物。"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """运行 Genome Preparation。"""
        from panvariome.gui import services_project as sp

        try:
            root = _project_dir(project)
            payload = sp.prepare_selected(root, list(genome) or None, force=bool(force))
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]Preparation 完成[/green] {len(payload.get('results') or {})} 个 Genome")
        for gid, err in (payload.get("errors") or {}).items():
            _out(f"[red]{gid}[/red] {err}")

    # ------------------------------------------------------------------
    # settings / logs
    # ------------------------------------------------------------------
    @settings_app.command("paths")
    def settings_paths(
        project: Path | None = typer.Option(None, "--project", "-p", help="项目目录（可选）。"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """显示程序配置、日志、缓存与项目路径。"""
        from panvariome.core import apppaths

        payload = {
            "app_dir": str(apppaths.app_dir()),
            "config_dir": str(apppaths.config_dir()),
            "logs_dir": str(apppaths.logs_dir()),
            "cache_dir": str(apppaths.cache_dir()),
            "data_home": str(apppaths.data_home()),
            "project": str(_project_dir(project)) if project else "",
        }
        if _as_json(payload, json_out):
            return
        for key, value in payload.items():
            _out(f"{key}: {value}")

    @settings_app.command("doctor")
    def settings_doctor(
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """检查运行依赖（minimap2、SyRI Runtime、DIAMOND、HMMER、MCScanX、OrthoFinder 等）。"""
        try:
            from panvariome.flet_app.app import collect_dependency_rows
            rows = collect_dependency_rows()
        except Exception:
            from panvariome.core import doctor
            checked = doctor.run_checks()
            rows = checked.get("checks", checked) if isinstance(checked, dict) else checked
        if _as_json(rows, json_out):
            return
        _print_rows(list(rows), title="依赖检查")

    tools_app = typer.Typer(add_completion=False, no_args_is_help=True,
                            help="工具路径配置（tools.json）。")
    settings_app.add_typer(tools_app, name="tools")

    @tools_app.command("list")
    def tools_list(
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """列出已配置工具路径。"""
        from panvariome.core import toolconfig

        payload = toolconfig.load()
        if _as_json(payload, json_out):
            return
        _out_json(payload)

    @tools_app.command("set")
    def tools_set(
        name: str = typer.Argument(..., help="工具名（如 diamond/hmmsearch/blastp）。"),
        path: Path = typer.Argument(..., help="可执行文件或目录路径。"),
    ) -> None:
        """保存一个工具路径。"""
        from panvariome.core import toolconfig

        try:
            saved = toolconfig.set_tool_path(name, path)
        except Exception as exc:
            _fail(PanVariomeError(str(exc))); return
        _out(f"[green]已保存[/green] {name}: {saved}")

    @tools_app.command("clear")
    def tools_clear(name: str = typer.Argument(..., help="工具名。")) -> None:
        """清除一个工具路径配置。"""
        from panvariome.core import toolconfig

        try:
            toolconfig.clear_tool_path(name)
        except Exception as exc:
            _fail(PanVariomeError(str(exc))); return
        _out(f"[green]已清除[/green] {name}")

    @logs_app.command("list")
    def logs_list(
        limit: int = typer.Option(30, "--limit", help="最多显示最近多少个日志。"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """列出最近日志文件。"""
        from panvariome.core import apppaths

        folder = apppaths.logs_dir()
        rows: list[dict[str, Any]] = []
        if folder.is_dir():
            for path in sorted(folder.glob("*.log"), key=lambda p: p.stat().st_mtime,
                               reverse=True)[:max(1, int(limit))]:
                rows.append({"name": path.name, "path": str(path),
                             "size": path.stat().st_size,
                             "modified": path.stat().st_mtime})
        if _as_json(rows, json_out):
            return
        _print_rows(rows, title="Run Logs")

    @logs_app.command("show")
    def logs_show(
        name: str = typer.Argument(..., help="日志文件名或路径。"),
        tail: int = typer.Option(200, "--tail", help="显示末尾行数。"),
    ) -> None:
        """查看日志文件末尾。"""
        from panvariome.core import apppaths

        candidate = Path(name)
        if not candidate.is_file():
            candidate = apppaths.logs_dir() / name
        if not candidate.is_file():
            _fail(PanVariomeError(f"日志文件不存在：{name}")); return
        lines = candidate.read_text(encoding="utf-8", errors="replace").splitlines()
        for line in lines[-max(1, int(tail)):]:
            _out(line)

    # ------------------------------------------------------------------
    # B1 extras
    # ------------------------------------------------------------------
    b1_config_app = typer.Typer(add_completion=False, no_args_is_help=True,
                                help="B1 配置查看/保存（含候选策略）。")
    b1_app.add_typer(b1_config_app, name="config")

    @b1_config_app.command("show")
    def b1_config_show(
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """显示 B1 配置、正反向参数与候选策略。"""
        from panvariome.gui import services_project_b1 as b1

        try:
            root = _project_dir(project)
            payload = b1.b1_config(root)
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out_json(payload)

    @b1_config_app.command("save")
    def b1_config_save(
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        family_file: list[str] = typer.Option([], "--family-file",
                                              help="Family 名称=FASTA；可重复。留空=沿用已配置 Family。"),
        reference_proteome: Path | None = typer.Option(None, "--reference-proteome"),
        reference_species: str = typer.Option("", "--reference-species"),
        evalue: float | None = typer.Option(None, "--evalue"),
        max_target_seqs: int | None = typer.Option(
            None, "--max-target-seqs",
            help="保留的结果条目数：四个条件满足后每个参考保留 Bit_Score 前 N 条。"),
        min_identity: float | None = typer.Option(None, "--min-identity"),
        min_qcov: float | None = typer.Option(None, "--min-qcov"),
        min_scov: float | None = typer.Option(None, "--min-scov"),
        max_hsps: int | None = typer.Option(None, "--max-hsps"),
        threads: int | None = typer.Option(None, "--threads", "-t"),
        seg: str | None = typer.Option(None, "--seg"),
        timeout: float | None = typer.Option(None, "--timeout"),
        reverse_evalue: float | None = typer.Option(None, "--reverse-evalue"),
        reverse_max_target_seqs: int | None = typer.Option(None, "--reverse-max-target-seqs"),
        candidate_strategy: str | None = typer.Option(None, "--candidate-strategy",
                                                      help="family_candidate / one_to_one_rbh_only（标签 Strict RBH only；要求反向最佳精确等于正向参考基因）；写入项目配置。"),
        output_dir: Path | None = typer.Option(None, "--output-dir"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """保存 B1 配置（Family、Reference Proteome、正反向参数、候选策略）。"""
        from panvariome.gui import services_project_b1 as b1
        from panvariome.gui import services_project_b1_outputs as out_svc

        try:
            root = _project_dir(project)
            current = b1.b1_config(root)
            families = []
            if family_file:
                for raw in family_file:
                    name, value = _split_named(raw)
                    families.append({"family_name": name, "reference_fasta": value})
            else:
                families = list(current.get("families") or [])
            if not families:
                raise PanVariomeError("请提供 --family-file 或在项目中已有 Family 配置")
            params: dict[str, Any] = {}
            for key, value in {
                "evalue": evalue, "max_target_seqs": max_target_seqs,
                "min_identity": min_identity, "min_qcov": min_qcov,
                "min_scov": min_scov,
                "max_hsps": max_hsps, "threads": threads, "seg": seg,
                "timeout": timeout,
            }.items():
                if value is not None:
                    params[key] = value
            reverse: dict[str, Any] = {}
            for key, value in {
                "reverse_evalue": reverse_evalue,
                "reverse_max_target_seqs": reverse_max_target_seqs,
            }.items():
                if value is not None:
                    reverse[key] = value
            if not params:
                params = {
                    k: v for k, v in (current.get("params") or {}).items()
                    if k not in ("reference_proteome", "reference_proteome_label")
                    and not str(k).startswith("reverse_")
                }
            if not reverse:
                reverse = dict(current.get("reverse_params") or {})
            rp = str(reference_proteome or current.get("reference_proteome") or "")
            payload = b1.save_b1_config(
                root, families[0]["reference_fasta"], families=families,
                params=params or None, reverse_params=reverse or None,
                reference_proteome=rp,
                reference_proteome_label=reference_species or str(
                    current.get("reference_proteome_label") or ""),
                candidate_strategy=candidate_strategy)
            if output_dir is not None:
                out_svc.save_b1_output_dir(root, str(output_dir))
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]B1 配置已保存[/green] 策略={payload.get('candidate_strategy_label')}")

    @b1_app.command("validate")
    def b1_validate(
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        family_file: list[str] = typer.Option([], "--family-file", help="Family 名称=FASTA；可重复。"),
        reference_proteome: Path | None = typer.Option(None, "--reference-proteome"),
        reference_species: str = typer.Option("", "--reference-species"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """校验 Family Reference 与 Reference Proteome。"""
        from panvariome.gui import services_project_b1 as b1

        try:
            root = _project_dir(project)
            cfg = b1.b1_config(root)
            if family_file:
                families = []
                for raw in family_file:
                    name, value = _split_named(raw)
                    families.append({"family_name": name, "reference_fasta": value})
            else:
                families = list(cfg.get("families") or [])
            rp = str(reference_proteome or cfg.get("reference_proteome") or "")
            payload = b1.validate_b1_families(
                families, rp,
                reference_species_name=reference_species or str(cfg.get("reference_proteome_label") or ""))
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"{'校验通过' if payload.get('ok') else '校验失败'} · {len(payload.get('families') or [])} 个 Family")
        for err in payload.get("errors") or []:
            _out(f"[red]{err}[/red]")

    @b1_app.command("history")
    def b1_history_cmd(
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        kind: list[str] = typer.Option([], "--kind", help="历史类型过滤；可重复。"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """列出统一 B1 历史（B1Batch/B1Run/legacy）。"""
        from panvariome.gui import services_project_b1_history as hist

        try:
            root = _project_dir(project)
            rows = hist.list_b1_runs(root, kinds=list(kind) or None)
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(rows, json_out):
            return
        _print_rows(rows, title="B1 History")

    @b1_app.command("detail")
    def b1_detail_cmd(
        run_id: str = typer.Option(..., "--run", "-r", help="B1 运行号。"),
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """查看单次 B1 运行详情。"""
        from panvariome.gui import services_project_b1_history as hist

        try:
            root = _project_dir(project)
            payload = hist.get_b1_run_detail(root, run_id)
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out_json(payload)

    @b1_app.command("delete")
    def b1_delete_cmd(
        run_id: str = typer.Option(..., "--run", "-r", help="B1 运行号。"),
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        delete_cache: bool = typer.Option(False, "--delete-cache", help="同时删除 B1 任务缓存。"),
        force: bool = typer.Option(False, "--force", help="允许删除运行中的记录。"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """删除 B1 运行目录与输出目录（可选删除缓存）。"""
        from panvariome.gui import services_project_b1 as b1
        from panvariome.gui import services_project_b1_history as hist
        from panvariome.gui import services_project_b1_outputs as out_svc
        from panvariome.homology.core.store import ProjectPaths

        try:
            root = _project_dir(project)
            detail = hist.get_b1_run_detail(root, run_id)
            status = str(detail.get("status") or "")
            if status in ("running", "pending") and not force:
                raise PanVariomeError("运行仍在进行中；如确认删除请加 --force")
            run_dir = ProjectPaths(root).run_root(run_id)
            out_dir = out_svc.resolve_run_output_dir(root, run_id)
            removed = []
            if _delete_path(run_dir, root=root):
                removed.append(str(run_dir))
            if _delete_path(out_dir, root=root):
                removed.append(str(out_dir))
            cache_removed = 0
            if delete_cache:
                fingerprints = {str(t.get("cache_fingerprint") or "")
                                for t in detail.get("tasks") or []
                                if t.get("cache_fingerprint")}
                for fp in fingerprints:
                    cache_dir = b1.b1_cache_dir(root, fp)
                    if _delete_path(cache_dir, root=root):
                        cache_removed += 1
            payload = {"ok": True, "run_id": run_id, "removed": removed,
                       "cache_removed": cache_removed}
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]已删除 B1 运行[/green] {run_id}")

    # ------------------------------------------------------------------
    # B2
    # ------------------------------------------------------------------
    b2_app = typer.Typer(add_completion=False, no_args_is_help=True,
                         help="B2 Pfam HMM 项目工作流。")
    b2_config_app = typer.Typer(add_completion=False, no_args_is_help=True,
                                help="B2 配置查看/保存。")
    b2_app.add_typer(b2_config_app, name="config")
    app.add_typer(b2_app, name="b2")

    @b2_config_app.command("show")
    def b2_config_show(
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """显示 B2 配置。"""
        from panvariome.gui import services_project_b2 as b2

        try:
            payload = b2.b2_config(_project_dir(project))
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out_json(payload)

    @b2_config_app.command("save")
    def b2_config_save(
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        hmm: list[Path] = typer.Option([], "--hmm", help="HMM 文件；可重复。"),
        family_label: str = typer.Option("", "--family-label"),
        params_json: str = typer.Option("", "--params-json", help="B2 参数 JSON 对象。"),
        param: list[str] = typer.Option([], "--param", help="参数 key=value；可重复。"),
        hmmsearch_path: str = typer.Option("", "--hmmsearch-path"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """保存 B2 HMM 配置与参数。"""
        from panvariome.gui import services_project_b2 as b2

        try:
            root = _project_dir(project)
            files = list(hmm) or list(b2.b2_config(root).get("hmm_files") or [])
            params = _parse_params(params_json, param)
            payload = b2.save_b2_config(
                root, files, family_label=family_label,
                params=params or None, hmmsearch_path=hmmsearch_path)
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]B2 配置已保存[/green] {len(files)} 个 HMM")

    @b2_app.command("validate")
    def b2_validate(
        hmm: list[Path] = typer.Option([], "--hmm", help="HMM 文件；可重复。"),
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """校验 HMM 文件。"""
        from panvariome.gui import services_project_b2 as b2

        try:
            files = list(hmm)
            if not files:
                files = list(b2.b2_config(_project_dir(project)).get("hmm_files") or [])
            payload = b2.validate_b2_hmm(files)
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"{'校验通过' if payload.get('ok') else '校验失败'} · {len(payload.get('files') or [])} 个 HMM")
        for err in payload.get("errors") or []:
            _out(f"[red]{err}[/red]")

    @b2_app.command("run")
    def b2_run_cmd(
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        genome: list[str] = typer.Option([], "--genome", "-g", help="Genome；可重复。"),
        force: bool = typer.Option(False, "--force", help="忽略缓存强制重跑。"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
        verbose: bool = typer.Option(False, "--verbose", "-v"),
    ) -> None:
        """运行 B2 项目工作流。"""
        from panvariome.gui import services_project_b2 as b2

        try:
            root = _project_dir(project)
            payload = b2.run_b2_task(
                _CliCtx(verbose), root, genome_ids=list(genome) or None,
                force=bool(force))
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]B2 完成[/green] {payload.get('run_id', '')}")

    @b2_app.command("runs")
    def b2_runs_cmd(
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """列出 B2 运行历史。"""
        from panvariome.gui import services_project_b2 as b2

        try:
            rows = b2.b2_history_overview(_project_dir(project))
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(rows, json_out):
            return
        _print_rows(list(rows), title="B2 History")

    @b2_app.command("detail")
    def b2_detail_cmd(
        run_id: str = typer.Option(..., "--run", "-r", help="B2 运行号。"),
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """查看 B2 运行详情。"""
        from panvariome.gui import services_project_b2 as b2

        try:
            rows = b2.b2_history(_project_dir(project))
            payload = next((r for r in rows if r.get("run_id") == run_id), None)
            if payload is None:
                raise PanVariomeError(f"B2 run not found: {run_id}")
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out_json(payload)

    @b2_app.command("export")
    def b2_export_cmd(
        run_id: str = typer.Option(..., "--run", "-r", help="B2 运行号。"),
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        out_dir: Path | None = typer.Option(None, "--out-dir", "-o"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """导出 B2 结果。"""
        from panvariome.gui import services_project_b2 as b2

        try:
            payload = b2.export_b2_results(
                _project_dir(project), run_id,
                str(out_dir) if out_dir else None)
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]B2 结果已导出[/green] {payload.get('export_dir')}")

    @b2_app.command("delete")
    def b2_delete_cmd(
        run_id: str = typer.Option(..., "--run", "-r", help="B2 运行号。"),
        project: Path = typer.Option(Path("."), "--project", "-p", help="项目目录。"),
        force: bool = typer.Option(False, "--force", help="允许删除运行中的记录。"),
        json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    ) -> None:
        """删除 B2 运行记录与 runs/<run_id>/。"""
        from panvariome.gui import services_project_b2 as b2

        try:
            payload = b2.delete_b2_run(
                _project_dir(project), run_id, force=bool(force))
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]已删除 B2 运行[/green] {run_id}")

    @b2_app.command("qc")
    def b2_qc_cmd(
        run_id: str = typer.Option(..., "--run", "-r"),
        model: str = typer.Option(..., "--model", "-m"),
        evidence_level: list[str] = typer.Option([], "--evidence-level",
                                                 help="high_confidence/partial_domain/low_confidence；可重复。"),
        project: Path = typer.Option(Path("."), "--project", "-p"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """查看 B2 模型候选长度分布。"""
        from panvariome.gui import services_project_b2 as b2

        try:
            lengths = b2.b2_family_candidate_lengths(
                _project_dir(project), run_id, model,
                evidence_levels=list(evidence_level) or None)
        except PanVariomeError as exc:
            _fail(exc); return
        rows = _length_rows(lengths)
        if _as_json({"model": model, "genomes": rows}, json_out):
            return
        _print_rows(rows, title=f"{model} 候选长度")

    @b2_app.command("filter")
    def b2_filter_cmd(
        run_id: str = typer.Option(..., "--run", "-r"),
        model: str = typer.Option(..., "--model", "-m"),
        min_length: int = typer.Option(..., "--min"),
        max_length: int = typer.Option(..., "--max"),
        evidence_level: list[str] = typer.Option([], "--evidence-level"),
        project: Path = typer.Option(Path("."), "--project", "-p"),
        out_dir: Path | None = typer.Option(None, "--out-dir", "-o"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """按长度过滤 B2 模型候选并导出 FASTA。"""
        from panvariome.gui import services_project_b2 as b2

        try:
            payload = b2.filter_b2_family_candidates(
                _project_dir(project), run_id, model,
                int(min_length), int(max_length),
                evidence_levels=list(evidence_level) or None,
                out_dir=str(out_dir) if out_dir else None)
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]过滤完成[/green] 保留 {payload.get('retained')} 条，剔除 {payload.get('removed')} 条")
        _out(f"输出目录：{payload.get('out_dir')}")

    # ------------------------------------------------------------------
    # Results / integrated / Family QC
    # ------------------------------------------------------------------
    results_app = typer.Typer(add_completion=False, no_args_is_help=True,
                              help="统一结果、B1+B2 整合与 Family QC。")
    integrate_app = typer.Typer(add_completion=False, no_args_is_help=True,
                                help="B1+B2 整合一致性检查与运行。")
    integrated_app = typer.Typer(add_completion=False, no_args_is_help=True,
                                 help="Integrated Results 列表/详情/删除。")
    results_app.add_typer(integrate_app, name="integrate")
    results_app.add_typer(integrated_app, name="integrated")
    app.add_typer(results_app, name="results")

    @results_app.command("summary")
    def results_summary(
        project: Path = typer.Option(Path("."), "--project", "-p"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """统一结果概览。"""
        from panvariome.gui import services_project_results as results

        try:
            rows = results.unified_summary(_project_dir(project))
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(rows, json_out):
            return
        _print_rows(list(rows), title="Unified Results")

    @results_app.command("runs")
    def results_runs(
        project: Path = typer.Option(Path("."), "--project", "-p"),
        method: str = typer.Option("all", "--method", help="all/b1/b2"),
        keyword: str = typer.Option("", "--keyword"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """列出统一结果 Run。"""
        from panvariome.gui import services_project_results as results

        try:
            rows = results.unified_runs(
                _project_dir(project), method=method, keyword=keyword)
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(rows, json_out):
            return
        _print_rows(list(rows), title="Unified Runs")

    @results_app.command("detail")
    def results_detail(
        method: str = typer.Option(..., "--method", help="b1/b2"),
        run_id: str = typer.Option(..., "--run", "-r"),
        project: Path = typer.Option(Path("."), "--project", "-p"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """查看某 Run 的结果表。"""
        from panvariome.gui import services_project_results as results

        try:
            payload = results.method_result_tables(
                _project_dir(project), method, run_id)
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out_json(payload)

    @results_app.command("export")
    def results_export(
        method: str = typer.Option(..., "--method", help="b1/b2"),
        run_id: str = typer.Option(..., "--run", "-r"),
        project: Path = typer.Option(Path("."), "--project", "-p"),
        out_dir: Path | None = typer.Option(None, "--out-dir", "-o"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """导出某 Run 的结果。"""
        from panvariome.gui import services_project_results as results

        try:
            payload = results.export_method_results(
                _project_dir(project), method, run_id,
                str(out_dir) if out_dir else None)
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]结果已导出[/green] {payload}")

    @results_app.command("qc")
    def results_qc(
        method: str = typer.Option(..., "--method", help="b1/b2/integrated"),
        run_id: str = typer.Option(..., "--run", "-r"),
        family: str = typer.Option(..., "--family", "-f"),
        evidence_level: list[str] = typer.Option([], "--evidence-level"),
        project: Path = typer.Option(Path("."), "--project", "-p"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """统一 Family QC：查看候选长度分布。"""
        from panvariome.gui import services_project_b1_outputs as b1_out
        from panvariome.gui import services_project_b2 as b2
        from panvariome.gui import services_integrated_results as integ

        try:
            root = _project_dir(project)
            m = str(method).strip().lower()
            if m == "b1":
                lengths = b1_out.family_candidate_lengths(root, run_id, family)
            elif m == "b2":
                lengths = b2.b2_family_candidate_lengths(
                    root, run_id, family,
                    evidence_levels=list(evidence_level) or None)
            elif m == "integrated":
                lengths = integ.integrated_family_lengths(root, run_id, family)
            else:
                raise PanVariomeError(f"未知方法：{method}")
        except PanVariomeError as exc:
            _fail(exc); return
        rows = _length_rows(lengths)
        if _as_json({"method": m, "family": family, "genomes": rows}, json_out):
            return
        _print_rows(rows, title=f"{family} 候选长度")

    @results_app.command("filter")
    def results_filter(
        method: str = typer.Option(..., "--method", help="b1/b2/integrated"),
        run_id: str = typer.Option(..., "--run", "-r"),
        family: str = typer.Option(..., "--family", "-f"),
        min_length: int = typer.Option(..., "--min"),
        max_length: int = typer.Option(..., "--max"),
        evidence_level: list[str] = typer.Option([], "--evidence-level"),
        project: Path = typer.Option(Path("."), "--project", "-p"),
        out_dir: Path | None = typer.Option(None, "--out-dir", "-o"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """统一 Family QC：按长度过滤并导出候选 FASTA。"""
        from panvariome.gui import services_project_b1_outputs as b1_out
        from panvariome.gui import services_project_b2 as b2
        from panvariome.gui import services_integrated_results as integ

        try:
            root = _project_dir(project)
            m = str(method).strip().lower()
            if m == "b1":
                payload = b1_out.filter_b1_family_candidates(
                    root, run_id, family, int(min_length), int(max_length),
                    str(out_dir) if out_dir else None)
            elif m == "b2":
                payload = b2.filter_b2_family_candidates(
                    root, run_id, family, int(min_length), int(max_length),
                    evidence_levels=list(evidence_level) or None,
                    out_dir=str(out_dir) if out_dir else None)
            elif m == "integrated":
                payload = integ.filter_integrated_candidates(
                    root, run_id, family, int(min_length), int(max_length),
                    str(out_dir) if out_dir else None)
            else:
                raise PanVariomeError(f"未知方法：{method}")
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]过滤完成[/green] 保留 {payload.get('retained')} 条，剔除 {payload.get('removed')} 条")

    @integrate_app.command("check")
    def integrate_check(
        b1_run: str = typer.Option(..., "--b1-run"),
        b2_run: str = typer.Option(..., "--b2-run"),
        project: Path = typer.Option(Path("."), "--project", "-p"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """检查 B1/B2 Genome 一致性。"""
        from panvariome.gui import services_integrated_results as integ

        try:
            payload = integ.check_integration_genomes(
                _project_dir(project), b1_run, b2_run)
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out_json(payload)

    @integrate_app.command("run")
    def integrate_run(
        b1_run: str = typer.Option(..., "--b1-run"),
        b2_run: str = typer.Option(..., "--b2-run"),
        b1_family: str = typer.Option("", "--b1-family"),
        b2_model: str = typer.Option("", "--b2-model"),
        operation: str = typer.Option("intersection", "--operation",
                                      help="intersection/union"),
        evidence_level: list[str] = typer.Option([], "--evidence-level"),
        project: Path = typer.Option(Path("."), "--project", "-p"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """运行 B1+B2 整合。"""
        from panvariome.gui import services_integrated_results as integ

        try:
            payload = integ.integrate_b1_b2_results(
                _project_dir(project), b1_run, b2_run,
                b1_family=b1_family or None, b2_model=b2_model or None,
                operation=operation,
                evidence_levels=list(evidence_level) or None)
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]整合完成[/green] {payload.get('run_id')} · {payload.get('output_dir')}")

    @integrated_app.command("list")
    def integrated_list(
        project: Path = typer.Option(Path("."), "--project", "-p"),
        operation: str = typer.Option("", "--operation"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """列出 Integrated Results。"""
        from panvariome.gui import services_integrated_results as integ

        try:
            rows = integ.list_integrated_runs(_project_dir(project))
            if operation:
                rows = [r for r in rows if str(r.get("operation") or "") == operation]
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(rows, json_out):
            return
        _print_rows(list(rows), title="Integrated Results")

    @integrated_app.command("detail")
    def integrated_detail(
        run_id: str = typer.Option(..., "--run", "-r"),
        project: Path = typer.Option(Path("."), "--project", "-p"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """查看 Integrated Run 详情。"""
        from panvariome.gui import services_integrated_results as integ

        try:
            rows = integ.list_integrated_runs(_project_dir(project))
            payload = next((r for r in rows if r.get("run_id") == run_id), None)
            if payload is None:
                raise PanVariomeError(f"Integrated run not found: {run_id}")
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out_json(payload)

    @integrated_app.command("delete")
    def integrated_delete(
        run_id: str = typer.Option(..., "--run", "-r"),
        project: Path = typer.Option(Path("."), "--project", "-p"),
        force: bool = typer.Option(False, "--force"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """删除 Integrated Run 记录与 runs/<run_id>/。"""
        from panvariome.gui import services_integrated_results as integ

        try:
            payload = integ.delete_integrated_run(
                _project_dir(project), run_id, force=bool(force))
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]已删除 Integrated Run[/green] {run_id}")

    # ------------------------------------------------------------------
    # OG full workflow
    # ------------------------------------------------------------------
    def _og_session_path(project: Path | None, session: Path | None) -> Path:
        if session:
            return Path(session).expanduser().resolve()
        if project:
            return _project_dir(project) / "og_analysis" / "session.json"
        return Path("og_session.json").expanduser().resolve()

    def _load_og_session(path: Path) -> dict[str, Any]:
        if not path.is_file():
            return {}
        try:
            payload = json.loads(path.read_text(encoding="utf-8"))
            return payload if isinstance(payload, dict) else {}
        except (OSError, ValueError):
            return {}

    def _save_og_session(path: Path, payload: dict[str, Any]) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
                        encoding="utf-8")

    def _og_store(session: dict[str, Any]):
        from panvariome.gui import services_og as og

        store = og.OGDataStore()
        gc = session.get("gene_count")
        if gc and Path(gc).is_file():
            _report, matrix = og.import_gene_count(gc)
            store.gene_count = matrix
        tr = session.get("trait")
        if tr and Path(tr).is_file():
            _report, trait = og.import_trait(tr)
            store.trait = trait
        store.pan_source = str(session.get("pan_source") or "gc")
        store.pan_softcore = bool(session.get("pan_softcore", True))
        store.pan_shell_min = int(session.get("pan_shell_min") or 3)
        store.pan_genomes = list(session.get("pan_genomes") or [])
        return store

    def _og_import_paths(project: Path | None, session: Path | None) -> Path:
        return _og_session_path(project, session)

    @og_app.command("import-genecount")
    def og_import_genecount(
        file: Path = typer.Option(..., "--file", exists=True),
        project: Path | None = typer.Option(None, "--project", "-p"),
        session: Path | None = typer.Option(None, "--session"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """导入 Orthogroups.GeneCount 表到 OG session。"""
        from panvariome.gui import services_og as og

        try:
            report, _matrix = og.import_gene_count(file)
        except PanVariomeError as exc:
            _fail(exc); return
        path = _og_import_paths(project, session)
        data = _load_og_session(path)
        data["gene_count"] = str(Path(file).expanduser().resolve())
        _save_og_session(path, data)
        payload = {"session": str(path), "report": report.__dict__ if hasattr(report, "__dict__") else str(report)}
        if _as_json(payload, json_out):
            return
        _out(f"[green]已导入 GeneCount[/green] {file}")

    @og_app.command("import-trait")
    def og_import_trait(
        file: Path = typer.Option(..., "--file", exists=True),
        project: Path | None = typer.Option(None, "--project", "-p"),
        session: Path | None = typer.Option(None, "--session"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """导入性状表到 OG session。"""
        from panvariome.gui import services_og as og

        try:
            report, _trait = og.import_trait(file)
        except PanVariomeError as exc:
            _fail(exc); return
        path = _og_import_paths(project, session)
        data = _load_og_session(path)
        data["trait"] = str(Path(file).expanduser().resolve())
        _save_og_session(path, data)
        payload = {"session": str(path), "report": report.__dict__ if hasattr(report, "__dict__") else str(report)}
        if _as_json(payload, json_out):
            return
        _out(f"[green]已导入 Trait[/green] {file}")

    @og_app.command("import-orthofinder")
    def og_import_orthofinder(
        directory: Path = typer.Option(..., "--dir", exists=True, file_okay=False),
        project: Path | None = typer.Option(None, "--project", "-p"),
        session: Path | None = typer.Option(None, "--session"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """导入已有 OrthoFinder 结果目录到 OG session。"""
        from panvariome.gui import services_og as og

        try:
            report, matrix = og.import_orthofinder_results(directory)
        except PanVariomeError as exc:
            _fail(exc); return
        path = _og_import_paths(project, session)
        data = _load_og_session(path)
        data["orthofinder"] = str(Path(directory).expanduser().resolve())
        if matrix is not None and getattr(matrix, "file", None):
            data["gene_count"] = str(matrix.file)
        _save_og_session(path, data)
        payload = {"session": str(path), "ok": bool(getattr(report, "ok", True))}
        if _as_json(payload, json_out):
            return
        _out(f"[green]已导入 OrthoFinder 结果[/green] {directory}")

    @og_app.command("run-orthofinder")
    def og_run_orthofinder(
        fasta: list[Path] = typer.Option([], "--fasta", help="输入蛋白 FASTA；可重复。"),
        out_dir: Path = typer.Option(..., "--out-dir", "-o"),
        threads: int = typer.Option(2, "--threads", "-t"),
        species: str = typer.Option("", "--species", help="逗号分隔 Species ID。"),
        run_name: str = typer.Option("run", "--run-name"),
        timeout: float | None = typer.Option(None, "--timeout"),
        project: Path | None = typer.Option(None, "--project", "-p"),
        session: Path | None = typer.Option(None, "--session"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """运行 OrthoFinder。"""
        from panvariome.gui import services_og_windows as ogw

        try:
            paths = [Path(p).expanduser().resolve() for p in fasta]
            if not paths:
                raise PanVariomeError("至少提供一个 --fasta")
            payload = ogw.run_orthofinder_windows_task(
                _CliCtx(False), paths, out_dir, species, int(threads),
                timeout, run_name, str(project) if project else "",
                None)
            path = _og_import_paths(project, session)
            data = _load_og_session(path)
            data["orthofinder"] = str(out_dir)
            _save_og_session(path, data)
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]OrthoFinder 完成[/green] {payload.get('run_id', '')}")

    @og_app.command("composition")
    def og_composition(
        project: Path | None = typer.Option(None, "--project", "-p"),
        session: Path | None = typer.Option(None, "--session"),
        out_dir: Path = typer.Option(Path("og_out"), "--out-dir", "-o"),
        source: str = typer.Option("gc", "--source", help="gc/og"),
        softcore: bool = typer.Option(True, "--softcore/--no-softcore"),
        shell_min: int = typer.Option(3, "--shell-min"),
        genome: list[str] = typer.Option([], "--genome", "-g"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """计算泛基因组组成分类。"""
        from panvariome.pangenome import og as pg_og

        path = _og_import_paths(project, session)
        data = _load_og_session(path)
        store = _og_store(data)
        store.pan_source = source
        store.pan_softcore = bool(softcore)
        store.pan_shell_min = int(shell_min)
        store.pan_genomes = list(genome)
        matrix = store.pan_matrix()
        if matrix is None or matrix.mat.shape[1] < 2:
            _fail(PanVariomeError("至少需要 2 个 Genome 的 GeneCount 数据")); return
        pan = pg_og.pan_classification(matrix.mat, softcore=softcore, shell_min=shell_min)
        out_dir.mkdir(parents=True, exist_ok=True)
        pan.to_csv(out_dir / "composition_classification.csv", index=False)
        pg_og.class_summary(pan).to_csv(out_dir / "composition_class_summary.csv", index=False)
        pg_og.gene_summary(pan).to_csv(out_dir / "composition_gene_summary.csv", index=False)
        pg_og.per_genome_class_counts(matrix.mat, pan).to_csv(
            out_dir / "composition_per_genome.csv", index=False)
        payload = {"out_dir": str(out_dir)}
        if _as_json(payload, json_out):
            return
        _out(f"[green]组成分析完成[/green] {out_dir}")

    @og_app.command("core-pan")
    def og_core_pan(
        project: Path | None = typer.Option(None, "--project", "-p"),
        session: Path | None = typer.Option(None, "--session"),
        out_dir: Path = typer.Option(Path("og_out"), "--out-dir", "-o"),
        permutations: int = typer.Option(100, "--permutations"),
        seed: int = typer.Option(123, "--seed"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """计算 Core-Pan 曲线。"""
        from panvariome.pangenome import og as pg_og

        path = _og_import_paths(project, session)
        store = _og_store(_load_og_session(path))
        matrix = store.pan_matrix()
        if matrix is None or matrix.mat.shape[1] < 2:
            _fail(PanVariomeError("至少需要 2 个 Genome 的 GeneCount 数据")); return
        curve = pg_og.pan_accumulation(matrix.mat, n_perm=int(permutations), seed=int(seed))
        summary = pg_og.summarise_curve(curve)
        out_dir.mkdir(parents=True, exist_ok=True)
        summary.to_csv(out_dir / "core_pan_summary.csv", index=False)
        pg_og.curve_to_long(summary).to_csv(out_dir / "core_pan_long.csv", index=False)
        if _as_json({"out_dir": str(out_dir)}, json_out):
            return
        _out(f"[green]Core-Pan 完成[/green] {out_dir}")

    @og_app.command("heatmap")
    def og_heatmap(
        project: Path | None = typer.Option(None, "--project", "-p"),
        session: Path | None = typer.Option(None, "--session"),
        out_dir: Path = typer.Option(Path("og_out"), "--out-dir", "-o"),
        max_og: int = typer.Option(400, "--max-og"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """导出 Copy Number Heatmap 数据。"""
        from panvariome.pangenome import og as pg_og

        path = _og_import_paths(project, session)
        store = _og_store(_load_og_session(path))
        matrix = store.pan_matrix(); pan = store.pan_classification()
        if matrix is None or pan is None:
            _fail(PanVariomeError("需要先导入 GeneCount 数据")); return
        order = pg_og.heatmap_order(matrix.mat, pan, max_og=int(max_og))
        out_dir.mkdir(parents=True, exist_ok=True)
        matrix.mat.loc[order].reset_index().to_csv(out_dir / "copy_number_heatmap.csv", index=False)
        if _as_json({"out_dir": str(out_dir), "rows": len(order)}, json_out):
            return
        _out(f"[green]Heatmap 数据已导出[/green] {out_dir}")

    @og_app.command("multi-assoc")
    def og_multi_assoc(
        project: Path | None = typer.Option(None, "--project", "-p"),
        session: Path | None = typer.Option(None, "--session"),
        out_dir: Path = typer.Option(Path("og_out"), "--out-dir", "-o"),
        min_n: int = typer.Option(3, "--min-n"),
        min_states: int = typer.Option(3, "--min-states"),
        adjust: str = typer.Option("BH", "--adjust"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """多状态 OG 关联分析。"""
        from panvariome.pangenome import association as pg_assoc

        path = _og_import_paths(project, session)
        store = _og_store(_load_og_session(path))
        if store.og is None or store.trait is None:
            _fail(PanVariomeError("需要先导入 GeneCount 和 Trait")); return
        genomes = store.assoc_genomes()
        res = pg_assoc.spearman_multi(
            store.og.mat, store.trait, genomes,
            min_n=int(min_n), min_states=int(min_states), adjust=adjust)
        if res is None or res.empty:
            _fail(PanVariomeError("没有可计算的关联结果")); return
        out_dir.mkdir(parents=True, exist_ok=True)
        res.to_csv(out_dir / "multi_state_assoc.csv", index=False)
        if _as_json({"out_dir": str(out_dir), "rows": len(res)}, json_out):
            return
        _out(f"[green]多状态关联完成[/green] {out_dir}")

    @og_app.command("two-assoc")
    def og_two_assoc(
        project: Path | None = typer.Option(None, "--project", "-p"),
        session: Path | None = typer.Option(None, "--session"),
        out_dir: Path = typer.Option(Path("og_out"), "--out-dir", "-o"),
        min_group: int = typer.Option(2, "--min-group"),
        adjust: str = typer.Option("BH", "--adjust"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """二状态 OG 关联分析。"""
        from panvariome.pangenome import association as pg_assoc

        path = _og_import_paths(project, session)
        store = _og_store(_load_og_session(path))
        if store.og is None or store.trait is None:
            _fail(PanVariomeError("需要先导入 GeneCount 和 Trait")); return
        res = pg_assoc.ttest_two(
            store.og.mat, store.trait, store.assoc_genomes(),
            min_group=int(min_group), adjust=adjust)
        if res is None or res.empty:
            _fail(PanVariomeError("没有可计算的关联结果")); return
        out_dir.mkdir(parents=True, exist_ok=True)
        res.to_csv(out_dir / "two_state_assoc.csv", index=False)
        if _as_json({"out_dir": str(out_dir), "rows": len(res)}, json_out):
            return
        _out(f"[green]二状态关联完成[/green] {out_dir}")

    @og_app.command("single")
    def og_single(
        og_id: str = typer.Option(..., "--og"),
        trait_name: str = typer.Option(..., "--trait"),
        project: Path | None = typer.Option(None, "--project", "-p"),
        session: Path | None = typer.Option(None, "--session"),
        out_dir: Path = typer.Option(Path("og_out"), "--out-dir", "-o"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """单个 OG × Trait 查询。"""
        from panvariome.pangenome import association as pg_assoc

        path = _og_import_paths(project, session)
        store = _og_store(_load_og_session(path))
        if store.og is None or store.trait is None:
            _fail(PanVariomeError("需要先导入 GeneCount 和 Trait")); return
        detail = pg_assoc.single_og_detail(
            og_id, store.og.mat, store.trait, store.assoc_genomes(), trait_name)
        if detail.empty:
            _fail(PanVariomeError(f"没有 {og_id} / {trait_name} 的有效数据")); return
        test = pg_assoc.single_og_test(
            detail["CopyNumber"].to_numpy(dtype="float64"),
            detail["Value"].to_numpy(dtype="float64"))
        out_dir.mkdir(parents=True, exist_ok=True)
        detail.to_csv(out_dir / f"single_{og_id}_{trait_name}.csv", index=False)
        payload = {"og": og_id, "trait": trait_name,
                   "p": float(test.get("p", 0)), "method": test.get("method", ""),
                   "out_dir": str(out_dir)}
        if _as_json(payload, json_out):
            return
        _out(f"{og_id} vs {trait_name}: P={payload['p']} ({payload['method']})")

    # ------------------------------------------------------------------
    # SyRI / SV extras
    # ------------------------------------------------------------------
    syri_app = typer.Typer(add_completion=False, no_args_is_help=True,
                           help="Minimap2 + SyRI 运行与 SV 索引。")
    syri_index_app = typer.Typer(add_completion=False, no_args_is_help=True,
                                 help="SV 索引构建与更新。")
    syri_app.add_typer(syri_index_app, name="index")
    app.add_typer(syri_app, name="syri")

    sv_app = typer.Typer(add_completion=False, no_args_is_help=True,
                         help="SV 结果表导出（shared / details）。")
    app.add_typer(sv_app, name="sv")

    @syri_app.command("check")
    def syri_check(
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """检查 SyRI Runtime 与 minimap2。"""
        from panvariome.gui import services_syri as syri

        payload = syri.check_syri_runtime()
        if _as_json(payload, json_out):
            return
        _out_json(payload)

    @syri_app.command("run")
    def syri_run(
        project: Path | None = typer.Option(None, "--project", "-p"),
        reference: Path | None = typer.Option(None, "--reference"),
        query: list[Path] = typer.Option([], "--query", help="Query FASTA；可重复。"),
        reference_gff: Path | None = typer.Option(None, "--reference-gff"),
        preset: str = typer.Option("asm5", "--preset", help="asm5/asm10/asm20"),
        threads: int = typer.Option(4, "--threads", "-t"),
        prefix: str = typer.Option("sample", "--prefix"),
        out_dir: Path | None = typer.Option(None, "--out-dir", "-o"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """运行 Minimap2 + SyRI（支持项目 Reference/Query 或外部文件）。"""
        from panvariome.gui import services_syri as syri

        try:
            ref_path = Path(reference).expanduser().resolve() if reference else None
            queries = [Path(q).expanduser().resolve() for q in query]
            if project:
                from panvariome.gui.controllers import ProjectController
                ctrl = ProjectController()
                ctrl.open_project(_project_dir(project))
                fastas = syri.project_dna_fastas(ctrl)
                if ref_path is None and fastas:
                    ref_path = Path(fastas[0]["path"])
                if not queries:
                    queries = [Path(r["path"]) for r in fastas[1:]]
            if ref_path is None or not queries:
                raise PanVariomeError("请提供 --reference 与至少一个 --query，或使用已配置 DNA 的项目")
            out_root = (Path(out_dir).expanduser().resolve() if out_dir
                        else ((_project_dir(project) / "sv_results") if project
                              else Path("sv_results").resolve()))
            out_root.mkdir(parents=True, exist_ok=True)
            rows = []
            for q in queries:
                label = q.stem
                target = out_root / label
                result = syri.run_syri_task(
                    _CliCtx(False), reference=ref_path, query=q,
                    out_dir=target, preset=preset, threads=int(threads),
                    prefix=prefix)
                rows.append({"query": str(q), "label": label,
                             "status": result.get("status"),
                             "out": result.get("out_dir"),
                             "paf": result.get("paf")})
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(rows, json_out):
            return
        _print_rows(rows, title="SyRI 运行结果")

    @syri_index_app.command("build")
    def syri_index_build(
        out_root: Path = typer.Option(..., "--out-dir", "-o",
                                      help="SyRI 输出根目录（含各 Query 子目录）。"),
        gff: Path | None = typer.Option(None, "--gff"),
        db_name: str = typer.Option("sv_index.sqlite", "--db-name"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """从已有 SyRI 输出目录构建 SV 索引。"""
        from panvariome.flet_app.sv_page import build_batch_index, discover_batch_entries

        try:
            entries = discover_batch_entries(out_root)
            if not entries:
                raise PanVariomeError(f"没有找到 syri.out：{out_root}")
            result = build_batch_index(
                entries, out_root, gff_path=str(gff) if gff else None,
                overwrite=True, db_name=db_name)
            payload = {"db": str(getattr(result, "db_path", "")),
                       "entries": len(entries)}
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]SV 索引已构建[/green] {payload['db']}")

    @syri_index_app.command("list")
    def syri_index_list(
        out_root: Path = typer.Option(..., "--out-dir", "-o"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """发现已有 SV 索引。"""
        from panvariome.flet_app.sv_page import discover_sv_index

        db = discover_sv_index(out_root)
        payload = {"out_root": str(out_root), "db": str(db) if db else ""}
        if _as_json(payload, json_out):
            return
        _out(f"SV 索引：{payload['db'] or '未找到'}")

    @syri_index_app.command("update-gff")
    def syri_index_update_gff(
        db: Path = typer.Option(..., "--db"),
        gff: Path = typer.Option(..., "--gff"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """更新已有 SV 索引的 GFF 注释。"""
        from panvariome.sv import index as sv_index

        try:
            sv_index.update_gff_annotation(str(db), str(gff))
        except Exception as exc:
            _fail(PanVariomeError(str(exc))); return
        payload = {"db": str(db), "gff": str(gff), "ok": True}
        if _as_json(payload, json_out):
            return
        _out(f"[green]GFF 注释已更新[/green] {db}")

    @sv_app.command("sharing")
    def sv_sharing(
        db: Path = typer.Option(..., "--db"),
        min_samples: int = typer.Option(2, "--min-samples"),
        csv_path: Path | None = typer.Option(None, "--csv"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """导出跨样本共享 SV 表。"""
        from panvariome.gui import services as sv_services

        try:
            payload = sv_services.sharing(
                _CliCtx(False), db_path=str(db), min_samples=int(min_samples),
                limit=None)
            frame = payload.get("table")
            if csv_path and frame is not None:
                frame.to_csv(csv_path, index=False, encoding="utf-8-sig")
        except Exception as exc:
            _fail(PanVariomeError(str(exc))); return
        n = len(frame) if frame is not None else 0
        if _as_json({"rows": n, "total": payload.get("n_total", n),
                     "csv": str(csv_path) if csv_path else ""}, json_out):
            return
        _out(f"共享 SV：{n} 行" + (f" · {csv_path}" if csv_path else ""))

    @sv_app.command("detail")
    def sv_detail(
        db: Path = typer.Option(..., "--db"),
        sample: str = typer.Option(..., "--sample"),
        classes: list[str] = typer.Option(["SR"], "--class", help="SV 类型；可重复。"),
        csv_path: Path | None = typer.Option(None, "--csv"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """导出某样本 SV 明细。"""
        from panvariome.gui import services as sv_services

        try:
            payload = sv_services.detail_rows(
                _CliCtx(False), db_path=str(db), sample=sample,
                classes=list(classes), limit=None)
            frame = payload.get("rows")
            if csv_path and frame is not None:
                frame.to_csv(csv_path, index=False, encoding="utf-8-sig")
        except Exception as exc:
            _fail(PanVariomeError(str(exc))); return
        n = len(frame) if frame is not None else 0
        if _as_json({"rows": n, "total": payload.get("n_total", n),
                     "csv": str(csv_path) if csv_path else ""}, json_out):
            return
        _out(f"SV 明细：{n} 行" + (f" · {csv_path}" if csv_path else ""))

    # ------------------------------------------------------------------
    # MCScanX
    # ------------------------------------------------------------------
    mcscanx_app = typer.Typer(add_completion=False, no_args_is_help=True,
                              help="MCScanX 项目运行、Ka/Ks 与 Identified Genes。")
    app.add_typer(mcscanx_app, name="mcscanx")

    @mcscanx_app.command("run")
    def mcscanx_run(
        project: Path = typer.Option(Path("."), "--project", "-p"),
        genome: list[str] = typer.Option([], "--genome", "-g"),
        min_block: int = typer.Option(5, "--min-block"),
        threads: int = typer.Option(4, "--threads", "-t"),
        cross_genome: bool = typer.Option(False, "--cross-genome"),
        reuse_cache: bool = typer.Option(True, "--reuse-cache/--no-reuse-cache"),
        reuse_run: bool = typer.Option(False, "--reuse-run/--no-reuse-run"),
        json_out: bool = typer.Option(False, "--json"),
        verbose: bool = typer.Option(False, "--verbose", "-v"),
    ) -> None:
        """运行 MCScanX 项目分析。"""
        from panvariome.gui import services_mcscanx as mc

        try:
            root = _project_dir(project)
            ids = list(genome)
            if not ids:
                ids = [r["genome_id"] for r in mc.mcscanx_genomes(root) if r.get("prepared")]
            payload = mc.run_mcscanx_task(
                _CliCtx(verbose), root=root, genome_ids=ids,
                params={"min_block": int(min_block), "threads": int(threads),
                        "cross_genome": bool(cross_genome)},
                reuse_cache=bool(reuse_cache), reuse_run=bool(reuse_run))
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]MCScanX 完成[/green] {payload.get('run_id', '')}")

    @mcscanx_app.command("runs")
    def mcscanx_runs(
        project: Path = typer.Option(Path("."), "--project", "-p"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """列出 MCScanX 运行。"""
        from panvariome.gui import services_mcscanx as mc

        try:
            rows = mc.list_mcscanx_runs(_project_dir(project))
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(rows, json_out):
            return
        _print_rows(list(rows), title="MCScanX Runs")

    @mcscanx_app.command("kaks")
    def mcscanx_kaks(
        mc_run: str = typer.Option(..., "--mc-run"),
        project: Path = typer.Option(Path("."), "--project", "-p"),
        force: bool = typer.Option(False, "--force"),
        out_dir: Path | None = typer.Option(None, "--out-dir", "-o"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """计算并导出 MCScanX 共线性基因 Ka/Ks。"""
        from panvariome.gui import services_mcscanx as mc

        try:
            payload = mc.compute_collinear_kaks(
                _project_dir(project), mc_run, force=bool(force))
            frame = payload.get("table")
            if out_dir and frame is not None:
                out_dir.mkdir(parents=True, exist_ok=True)
                frame.to_csv(out_dir / "collinear_gene_kaks.tsv", sep="\t", index=False)
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]Ka/Ks 完成[/green] {len(frame) if frame is not None else 0} 对")

    @mcscanx_app.command("ident")
    def mcscanx_ident(
        mc_run: str = typer.Option(..., "--mc-run"),
        b1_run: str = typer.Option(..., "--b1-run"),
        family: str = typer.Option("", "--family", "-f"),
        project: Path = typer.Option(Path("."), "--project", "-p"),
        out_dir: Path | None = typer.Option(None, "--out-dir", "-o"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """按 B1 Family 鉴定重复类型并导出 TSV。"""
        from panvariome.gui import services_mcscanx as mc

        try:
            payload = mc.analyze_identified_genes(
                _project_dir(project), mc_run, b1_run, family or None)
            frame = payload.get("table")
            if out_dir and frame is not None:
                out_dir.mkdir(parents=True, exist_ok=True)
                frame.to_csv(out_dir / "identified_gene_duplicates.tsv",
                             sep="\t", index=False)
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]Identified Genes 完成[/green] {len(frame) if frame is not None else 0} 行")

    @mcscanx_app.command("family-kaks")
    def mcscanx_family_kaks(
        mc_run: str = typer.Option(..., "--mc-run"),
        b1_run: str = typer.Option(..., "--b1-run"),
        family: str = typer.Option(..., "--family", "-f"),
        project: Path = typer.Option(Path("."), "--project", "-p"),
        force: bool = typer.Option(False, "--force"),
        out_dir: Path | None = typer.Option(None, "--out-dir", "-o"),
        json_out: bool = typer.Option(False, "--json"),
    ) -> None:
        """计算并导出 B1 Family 内部共线性 Ka/Ks。"""
        from panvariome.gui import services_mcscanx as mc

        try:
            payload = mc.query_family_collinear_kaks(
                _project_dir(project), mc_run, b1_run, family, force=bool(force))
            frame = payload.get("table")
            if out_dir and frame is not None:
                out_dir.mkdir(parents=True, exist_ok=True)
                frame.to_csv(out_dir / "family_collinear_kaks.tsv",
                             sep="\t", index=False)
        except PanVariomeError as exc:
            _fail(exc); return
        if _as_json(payload, json_out):
            return
        _out(f"[green]Family Ka/Ks 完成[/green] {len(frame) if frame is not None else 0} 对")


def _split_named(raw: str) -> tuple[str, str]:
    text = str(raw or "").strip()
    if "=" not in text:
        p = Path(text)
        return p.stem, str(p)
    name, value = (x.strip() for x in text.split("=", 1))
    if not name or not value:
        raise PanVariomeError(f"Family 参数格式应为 名称=路径：{raw}")
    return name, value
