"""项目级 Controller：页面统一入口，不依赖 QWidget。

Controller 只负责业务编排、状态转换与后台任务提交参数；所有底层操作委托
`services_project`，不重新实现 Phase 2–5 的算法、状态机或目录逻辑。
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

from panvariome.core.exceptions import PanVariomeError

from .. import services_project as services
from .. import services_project_b1 as b1_services
from .. import services_project_b1_history as b1_history_services
from .. import services_project_b1_outputs as b1_output_services
from .. import services_mcscanx as mcscanx_services
from .. import services_project_b1_report as b1_report_services
from .. import services_project_b1_results as b1_results_services
from .. import services_project_b2 as b2_services
from .. import services_project_results as results_services
from .. import services_integrated_results as integrated_services
from ..models.project_view_models import ProjectOverviewVM


class ProjectController:
    """可脱离 QApplication 单测的项目控制器。"""

    def __init__(self, root: str | Path | None = None) -> None:
        self.root: Path | None = Path(root).expanduser().resolve() if root else None

    # -- project ---------------------------------------------------------
    def create_project(self, project_id: str, root: str | Path,
                       project_name: str = "") -> dict[str, Any]:
        payload = services.create_project(project_id=project_id, root=root,
                                          project_name=project_name)
        self.root = Path(payload["root"])
        return payload

    def open_project(self, root: str | Path) -> dict[str, Any]:
        payload = services.open_project(root)
        self.root = Path(payload["root"])
        return payload

    def save_project(self) -> dict[str, Any]:
        self._require_root()
        return services.save_project(self.root)  # type: ignore[arg-type]

    def has_project(self) -> bool:
        return self.root is not None and (self.root / "project.json").is_file()

    def snapshot(self) -> ProjectOverviewVM:
        self._require_root()
        return ProjectOverviewVM.from_dict(
            services.project_snapshot(self.root))  # type: ignore[arg-type]

    # -- genome ----------------------------------------------------------
    def validate_candidate(self, *, genome_id: str, gff3: str | Path,
                           dna_fasta: str | Path | None = None,
                           protein_fasta: str | Path | None = None,
                           cds_fasta: str | Path | None = None,
                           species: str = "", assembly: str = "",
                           subgenome: str = "", annotation_source: str = "") -> dict[str, Any]:
        return services.validate_genome_inputs(
            genome_id=genome_id, gff3=gff3, dna_fasta=dna_fasta,
            protein_fasta=protein_fasta, cds_fasta=cds_fasta,
            species=species, assembly=assembly,
            subgenome=subgenome, annotation_source=annotation_source)

    def validate_genome(self, genome_id: str) -> dict[str, Any]:
        self._require_root()
        return services.validate_genome(self.root, genome_id)  # type: ignore[arg-type]

    def add_genome(self, *, genome_id: str, gff3: str | Path,
                   dna_fasta: str | Path | None = None,
                   protein_fasta: str | Path | None = None,
                   cds_fasta: str | Path | None = None,
                   species: str = "", assembly: str = "",
                   subgenome: str = "", annotation_source: str = "") -> dict[str, Any]:
        self._require_root()
        return services.add_genome(
            self.root, genome_id=genome_id, gff3=gff3, dna_fasta=dna_fasta,  # type: ignore[arg-type]
            protein_fasta=protein_fasta, cds_fasta=cds_fasta,
            species=species, assembly=assembly,
            subgenome=subgenome, annotation_source=annotation_source)

    def discover_batch_pairs(
        self,
        genome_files: Sequence[str | Path] | None = None,
        gff_files: Sequence[str | Path] | None = None,
        protein_files: Sequence[str | Path] | None = None,
        cds_files: Sequence[str | Path] | None = None,
    ) -> dict[str, Any]:
        """只做文件名配对预览，不写项目文件。"""
        return services.discover_batch_pairs(
            genome_files, gff_files, protein_files, cds_files)

    def add_genomes_batch(
        self,
        rows: Sequence[Mapping[str, Any]],
        *,
        species: str = "",
        assembly: str = "",
        subgenome: str = "",
        annotation_source: str = "",
    ) -> dict[str, Any]:
        self._require_root()
        return services.add_genomes_batch(
            self.root, rows, species=species, assembly=assembly,  # type: ignore[arg-type]
            subgenome=subgenome, annotation_source=annotation_source)

    def update_genome_files(self, genome_id: str, **files: Any) -> dict[str, Any]:
        self._require_root()
        return services.update_genome_files(
            self.root, genome_id, **files)  # type: ignore[arg-type]

    def replace_genome_files(self, genome_id: str, **files: Any) -> dict[str, Any]:
        self._require_root()
        return services.replace_genome_files(
            self.root, genome_id, **files)  # type: ignore[arg-type]

    def genome_file_history(self, genome_id: str) -> list[dict[str, Any]]:
        self._require_root()
        return services.get_genome_file_history(self.root, genome_id)  # type: ignore[arg-type]

    def remove_genome(self, genome_id: str, *, force: bool = False) -> dict[str, Any]:
        self._require_root()
        return services.remove_genome(self.root, genome_id, force=force)  # type: ignore[arg-type]

    # -- preparation -----------------------------------------------------
    def prepare(self, genome_ids: Sequence[str] | None = None,
                *, force: bool = False) -> dict[str, Any]:
        self._require_root()
        return services.prepare_selected(self.root, genome_ids, force=force)  # type: ignore[arg-type]

    def submit_preparation(self, runner: Any,
                           genome_ids: Sequence[str] | None = None,
                           *, force: bool = False) -> Any:
        """把 preparation 提交到现有 TaskRunner；runner 只需提供 submit(fn, **kwargs)。"""
        self._require_root()
        payload = {
            "root": str(self.root),
            "genome_ids": list(genome_ids) if genome_ids is not None else None,
            "force": bool(force),
        }
        return runner.submit(services.run_preparation_task, **payload)

    # -- B1 sequence family ----------------------------------------------
    def validate_b1_reference(self, reference_fasta: str | Path,
                              *, family_label: str = "") -> dict[str, Any]:
        return b1_services.validate_b1_reference(reference_fasta, label=family_label)

    def validate_b1_inputs(self, reference_proteome: str | Path,
                           family_fasta: str | Path,
                           *, reference_species_name: str = "",
                           family_label: str = "") -> dict[str, Any]:
        return b1_services.validate_b1_inputs(
            reference_proteome, family_fasta,
            reference_species_name=reference_species_name,
            family_label=family_label)

    def validate_b1_families(self, families: Sequence[Mapping[str, Any]],
                             reference_proteome: str | Path = "", *,
                             reference_species_name: str = "") -> dict[str, Any]:
        return b1_services.validate_b1_families(
            families, reference_proteome,
            reference_species_name=reference_species_name)

    def b1_config(self) -> dict[str, Any]:
        self._require_root()
        return b1_services.b1_config(self.root)  # type: ignore[arg-type]

    def save_b1_config(self, reference_fasta: str | Path, *,
                       family_label: str = "",
                       families: Sequence[Mapping[str, Any]] | None = None,
                       params: dict[str, Any] | None = None,
                       reference_proteome: str | Path = "",
                       reference_proteome_label: str = "",
                       reverse_params: dict[str, Any] | None = None,
                       candidate_strategy: str | None = None) -> dict[str, Any]:
        self._require_root()
        return b1_services.save_b1_config(
            self.root, reference_fasta, family_label=family_label,  # type: ignore[arg-type]
            families=families,
            params=params, reference_proteome=reference_proteome,
            reference_proteome_label=reference_proteome_label,
            reverse_params=reverse_params,
            candidate_strategy=candidate_strategy)

    def b1_prepared_genomes(self) -> list[dict[str, Any]]:
        self._require_root()
        return b1_services.prepared_genomes(self.root)  # type: ignore[arg-type]

    def b1_history(self) -> list[dict[str, Any]]:
        self._require_root()
        return b1_services.b1_history(self.root)  # type: ignore[arg-type]

    def submit_b1(self, runner: Any, genome_ids: Sequence[str] | None = None,
                  *, family_ids: Sequence[str] | None = None,
                  force: bool = False) -> Any:
        self._require_root()
        b1_services.ensure_b1_ready(self.root)  # type: ignore[arg-type]
        payload = {
            "root": str(self.root),
            "genome_ids": list(genome_ids) if genome_ids is not None else None,
            "family_ids": list(family_ids) if family_ids is not None else None,
            "force": bool(force),
        }
        return runner.submit(b1_services.run_b1_task, **payload)

    def submit_b1_batch(self, runner: Any,
                        family_ids: Sequence[str] | None = None,
                        genome_ids: Sequence[str] | None = None,
                        *, force: bool = False) -> Any:
        self._require_root()
        payload = {
            "root": str(self.root),
            "family_ids": list(family_ids) if family_ids is not None else None,
            "genome_ids": list(genome_ids) if genome_ids is not None else None,
            "force": bool(force),
        }
        return runner.submit(b1_services.run_b1_family_genome_batch, **payload)

    def b1_batch_history(self) -> list[dict[str, Any]]:
        self._require_root()
        return b1_services.b1_batch_history(self.root)  # type: ignore[arg-type]

    def b1_runs(self, *, kinds: Sequence[str] | None = None,
                newest_first: bool = True) -> list[dict[str, Any]]:
        """统一历史列表（Run_* / B1Batch_* / B1Run_*），只读。"""
        self._require_root()
        return b1_history_services.list_b1_runs(
            self.root, kinds=kinds, newest_first=newest_first)  # type: ignore[arg-type]

    def b1_run_detail(self, run_id: str) -> dict[str, Any]:
        """统一历史详情（含任务明细与报告路径），只读。"""
        self._require_root()
        return b1_history_services.get_b1_run_detail(
            self.root, run_id)  # type: ignore[arg-type]

    def b1_output_dir(self) -> str:
        """项目级 B1 结果输出目录（空 = 默认 <项目>/B1_results）。"""
        self._require_root()
        return b1_output_services.load_b1_output_dir(self.root)  # type: ignore[arg-type]

    def save_b1_output_dir(self, path: str | Path | None) -> str:
        self._require_root()
        return b1_output_services.save_b1_output_dir(self.root, path)  # type: ignore[arg-type]

    def b1_run_output_dir(self, run_id: str) -> Path:
        self._require_root()
        return b1_output_services.b1_run_output_dir(self.root, run_id)  # type: ignore[arg-type]

    def b1_last_run(self) -> dict[str, str]:
        """最近一次 B1 运行（run_id / 输出目录），供 Unified Results 定位。"""
        self._require_root()
        return b1_output_services.load_b1_last_run(self.root)  # type: ignore[arg-type]

    def b1_output_runs(self) -> list[dict[str, Any]]:
        """所有已有输出目录的 B1 运行（最新在前），供 Family QC 下拉使用。"""
        self._require_root()
        return b1_output_services.list_b1_output_runs(self.root)  # type: ignore[arg-type]

    def b1_run_families(self, run_id: str) -> list[str]:
        self._require_root()
        return b1_output_services.list_b1_run_families(self.root, run_id)  # type: ignore[arg-type]

    def b1_family_lengths(self, run_id: str, family: str) -> dict[str, dict[str, int]]:
        self._require_root()
        return b1_output_services.family_candidate_lengths(
            self.root, run_id, family)  # type: ignore[arg-type]

    def b1_export_filtered_family(self, run_id: str, family: str,
                                  min_length: int, max_length: int) -> dict[str, Any]:
        self._require_root()
        return b1_output_services.filter_b1_family_candidates(
            self.root, run_id, family, min_length, max_length)  # type: ignore[arg-type]

    def _family_qc_method(self, method: str) -> str:
        value = str(method or "").strip().lower()
        if value not in ("b1", "b2", "integrated"):
            raise PanVariomeError(f"Unknown Family QC method: {method}")
        return value

    def family_qc_runs(self, method: str = "all") -> list[dict[str, Any]]:
        """Family QC 可选 Run：B1 output runs + B2 Pfam runs + 整合结果。"""
        self._require_root()
        wanted = str(method or "all").strip().lower()
        if wanted not in ("all", "b1", "b2", "integrated"):
            raise PanVariomeError(f"Unknown Family QC method: {method}")
        rows: list[dict[str, Any]] = []
        if wanted in ("all", "b1"):
            for row in self.b1_output_runs():
                item = dict(row)
                item["method"] = "b1"
                rows.append(item)
        if wanted in ("all", "b2"):
            for row in b2_services.list_b2_family_qc_runs(self.root):
                item = dict(row)
                item["method"] = "b2"
                rows.append(item)
        if wanted in ("all", "integrated"):
            for row in integrated_services.list_integrated_runs(self.root):
                item = dict(row)
                item["method"] = "integrated"
                rows.append(item)
        rank = {"integrated": 0, "b2": 1, "b1": 2}
        rows.sort(key=lambda r: (str(r.get("created_at") or ""),
                                 -rank.get(str(r.get("method") or ""), 9),
                                 str(r.get("run_id") or "")), reverse=True)
        return rows

    def family_qc_families(self, method: str, run_id: str) -> list[dict[str, str]]:
        m = self._family_qc_method(method)
        if m == "b1":
            return [{"key": str(f), "label": str(f), "pfam_id": ""}
                    for f in self.b1_run_families(str(run_id))]
        self._require_root()
        if m == "integrated":
            return integrated_services.integrated_families(self.root, str(run_id))
        return b2_services.list_b2_family_qc_models(
            self.root, str(run_id))  # type: ignore[arg-type]

    def family_qc_lengths(
        self, method: str, run_id: str, family: str,
        evidence_levels: Sequence[str] | None = None,
    ) -> dict[str, dict[str, int]]:
        m = self._family_qc_method(method)
        if m == "b1":
            return self.b1_family_lengths(str(run_id), str(family))
        self._require_root()
        if m == "integrated":
            return integrated_services.integrated_family_lengths(
                self.root, str(run_id), str(family))
        return b2_services.b2_family_candidate_lengths(
            self.root, str(run_id), str(family),
            evidence_levels=evidence_levels)  # type: ignore[arg-type]

    def family_qc_reference_counts(
        self, method: str, run_id: str,
    ) -> dict[str, int]:
        """B1 每个 Family 的 Reference 序列数；B2 / Integrated 无参考计数。"""
        m = self._family_qc_method(method)
        if m == "b1":
            self._require_root()
            return b1_output_services.b1_run_reference_counts(
                self.root, str(run_id))
        return {}

    def family_qc_export_filtered(
        self, method: str, run_id: str, family: str,
        min_length: int, max_length: int,
        *,
        evidence_levels: Sequence[str] | None = None,
        out_dir: str | Path | None = None,
    ) -> dict[str, Any]:
        m = self._family_qc_method(method)
        if m == "b1":
            return self.b1_export_filtered_family(
                str(run_id), str(family), min_length, max_length)
        self._require_root()
        if m == "integrated":
            return integrated_services.filter_integrated_candidates(
                self.root, str(run_id), str(family), min_length, max_length,
                out_dir=out_dir)  # type: ignore[arg-type]
        return b2_services.filter_b2_family_candidates(
            self.root, str(run_id), str(family), min_length, max_length,
            evidence_levels=evidence_levels, out_dir=out_dir)  # type: ignore[arg-type]

    def check_integration_genomes(
        self, b1_run_id: str, b2_run_id: str,
    ) -> dict[str, Any]:
        """核对 B1/B2 结果 Genome 一致性（只读）。"""
        self._require_root()
        return integrated_services.check_integration_genomes(
            self.root, str(b1_run_id), str(b2_run_id))  # type: ignore[arg-type]

    def integrate_b1_b2_results(
        self, b1_run_id: str, b2_run_id: str, *,
        b1_family: str | None = None, b2_model: str | None = None,
        operation: str = "intersection",
        evidence_levels: Sequence[str] | None = None,
    ) -> dict[str, Any]:
        """生成 B1+B2 候选交集/并集的派生整合结果。"""
        self._require_root()
        return integrated_services.integrate_b1_b2_results(
            self.root, str(b1_run_id), str(b2_run_id),
            b1_family=b1_family, b2_model=b2_model,
            operation=operation, evidence_levels=evidence_levels,
        )  # type: ignore[arg-type]

    def integrated_run_output_dir(self, run_id: str) -> Path:
        """返回 integrated Run 的运行目录。"""
        self._require_root()
        return integrated_services.integrated_run_output_dir(
            self.root, str(run_id))  # type: ignore[arg-type]

    def delete_integrated_run(
        self, run_id: str, *, force: bool = False,
    ) -> dict[str, Any]:
        """删除 integrated Run 记录及整个运行目录。"""
        self._require_root()
        return integrated_services.delete_integrated_run(
            self.root, str(run_id), force=force)  # type: ignore[arg-type]

    def mcscanx_genomes(self) -> list[dict[str, Any]]:
        self._require_root()
        return mcscanx_services.mcscanx_genomes(self.root)  # type: ignore[arg-type]

    def mcscanx_runs(self) -> list[dict[str, Any]]:
        """项目里已有的 MCScanX 运行（最新在前）。"""
        self._require_root()
        return mcscanx_services.list_mcscanx_runs(self.root)  # type: ignore[arg-type]

    def analyze_identified_genes(self, mcscanx_run_id: str, b1_run_id: str,
                                 family: str | None = None) -> dict[str, Any]:
        self._require_root()
        return mcscanx_services.analyze_identified_genes(
            self.root, mcscanx_run_id, b1_run_id, family)  # type: ignore[arg-type]

    def compute_mcscanx_kaks(self, mcscanx_run_id: str,
                             progress: Any | None = None,
                             force: bool = False) -> dict[str, Any]:
        """计算某个 MCScanX 运行中共线性基因对的 Ka/Ks。"""
        self._require_root()
        return mcscanx_services.compute_collinear_kaks(
            self.root, mcscanx_run_id, progress=progress, force=force)  # type: ignore[arg-type]

    def query_family_collinear_kaks(
        self, mcscanx_run_id: str, b1_run_id: str, family: str,
        progress: Any | None = None, force: bool = False,
    ) -> dict[str, Any]:
        """查询某个 B1 Family 内部共线性基因对的 Ka/Ks。"""
        self._require_root()
        return mcscanx_services.query_family_collinear_kaks(
            self.root, mcscanx_run_id, b1_run_id, family,
            progress=progress, force=force)  # type: ignore[arg-type]

    def query_mcscanx_by_ids(
        self, mcscanx_run_id: str, gene_ids: Sequence[str] | str,
        *, source: str = "both",
    ) -> dict[str, Any]:
        """按用户提供的 Gene_ID/Protein_ID 查询已有复制类型与 Ka/Ks 结果。"""
        self._require_root()
        return mcscanx_services.query_mcscanx_by_ids(
            self.root, mcscanx_run_id, gene_ids, source=source)  # type: ignore[arg-type]

    def submit_mcscanx(self, runner: Any, genome_ids: Sequence[str],
                       params: Mapping[str, Any] | None = None) -> Any:
        self._require_root()
        return runner.submit(
            mcscanx_services.run_mcscanx_task,
            root=str(self.root), genome_ids=list(genome_ids),
            params=dict(params or {}))

    def b1_genome_status(self, genome_ids: Sequence[str] | None = None, *,
                         entries: Sequence[dict[str, Any]] | None = None
                         ) -> list[dict[str, Any]]:
        """按 Genome 的统一状态（Phase 6.3），只读。"""
        self._require_root()
        return b1_history_services.aggregate_b1_genome_status(
            self.root, genome_ids, entries=entries)  # type: ignore[arg-type]

    def load_b1_batch(self, run_id: str) -> dict[str, Any]:
        self._require_root()
        return b1_services.load_b1_batch(self.root, run_id)  # type: ignore[arg-type]

    def b1_batch_results(self, run_id: str) -> Any:
        self._require_root()
        return b1_results_services.aggregate_b1_batch(self.root, run_id)  # type: ignore[arg-type]

    def export_b1_batch_results(self, run_id: str,
                                export_dir: str | Path | None = None) -> dict[str, str]:
        self._require_root()
        return b1_results_services.export_b1_batch_results(
            self.root, run_id, export_dir)  # type: ignore[arg-type]

    def b1_batch_statistics(self, run_id: str) -> Any:
        self._require_root()
        return b1_report_services.build_b1_statistics(self.root, run_id)  # type: ignore[arg-type]

    def submit_b1_batch_report(self, runner: Any, run_id: str) -> Any:
        self._require_root()
        return runner.submit(
            b1_report_services.generate_b1_batch_report_task,
            root=str(self.root), batch_run_id=run_id)

    def export_b1_statistics(self, run_id: str,
                             out_dir: str | Path | None = None) -> dict[str, str]:
        self._require_root()
        return b1_report_services.export_b1_statistics(
            self.root, run_id, out_dir)  # type: ignore[arg-type]

    def b1_result_tables(self, run_id: str) -> dict[str, Any]:
        self._require_root()
        return b1_services.b1_result_tables(self.root, run_id)  # type: ignore[arg-type]

    def export_b1_results(self, run_id: str,
                          export_dir: str | Path | None = None) -> dict[str, Any]:
        self._require_root()
        return b1_services.export_b1_results(
            self.root, run_id, export_dir)  # type: ignore[arg-type]

    # -- B2 Pfam HMM family ------------------------------------------------
    def validate_b2_hmm(self, hmm_files: str | Path | Sequence[str | Path],
                        *, require_ga: bool = False) -> dict[str, Any]:
        return b2_services.validate_b2_hmm(hmm_files, require_ga=require_ga)

    def hmmsearch_status(self, hmmsearch_path: str | Path = "") -> dict[str, Any]:
        return b2_services.hmmsearch_status(hmmsearch_path)

    def b2_config(self) -> dict[str, Any]:
        self._require_root()
        return b2_services.b2_config(self.root)  # type: ignore[arg-type]

    def save_b2_config(
        self,
        hmm_files: str | Path | Sequence[str | Path],
        *, family_label: str = "",
        params: dict[str, Any] | None = None,
        hmmsearch_path: str | Path = "",
    ) -> dict[str, Any]:
        self._require_root()
        return b2_services.save_b2_config(
            self.root, hmm_files, family_label=family_label,  # type: ignore[arg-type]
            params=params, hmmsearch_path=hmmsearch_path)

    def b2_prepared_genomes(self) -> list[dict[str, Any]]:
        self._require_root()
        return b2_services.b2_prepared_genomes(self.root)  # type: ignore[arg-type]

    def b2_history(self) -> list[dict[str, Any]]:
        self._require_root()
        return b2_services.b2_history(self.root)  # type: ignore[arg-type]

    def b2_history_overview(self) -> list[dict[str, Any]]:
        """B2 History 列表用派生概览（最新在前）。"""
        self._require_root()
        return b2_services.b2_history_overview(self.root)  # type: ignore[arg-type]

    def b2_run_output_dir(self, run_id: str) -> Path:
        """返回 B2 Run 的运行目录。"""
        self._require_root()
        return b2_services.b2_run_output_dir(
            self.root, str(run_id))  # type: ignore[arg-type]

    def delete_b2_run(self, run_id: str, *, force: bool = False) -> dict[str, Any]:
        """删除 B2 Run 记录及整个运行目录。"""
        self._require_root()
        return b2_services.delete_b2_run(
            self.root, str(run_id), force=force)  # type: ignore[arg-type]

    def b2_result_tables(self, run_id: str) -> dict[str, Any]:
        self._require_root()
        return b2_services.b2_result_tables(self.root, run_id)  # type: ignore[arg-type]

    def export_b2_results(self, run_id: str,
                          export_dir: str | Path | None = None) -> dict[str, Any]:
        self._require_root()
        return b2_services.export_b2_results(
            self.root, run_id, export_dir)  # type: ignore[arg-type]

    def submit_b2(self, runner: Any, genome_ids: Sequence[str] | None = None,
                  *, force: bool = False) -> Any:
        self._require_root()
        payload = {
            "root": str(self.root),
            "genome_ids": list(genome_ids) if genome_ids is not None else None,
            "force": bool(force),
        }
        return runner.submit(b2_services.run_b2_task, **payload)

    # -- unified results --------------------------------------------------
    def unified_runs(self, *, method: str = "all",
                     keyword: str = "") -> list[dict[str, Any]]:
        self._require_root()
        return results_services.unified_runs(
            self.root, method=method, keyword=keyword)  # type: ignore[arg-type]

    def unified_summary(self) -> list[dict[str, Any]]:
        self._require_root()
        return results_services.unified_summary(self.root)  # type: ignore[arg-type]

    def unified_result_tables(self, method: str,
                              run_id: str) -> dict[str, Any]:
        self._require_root()
        return results_services.method_result_tables(
            self.root, method, run_id)  # type: ignore[arg-type]

    def export_unified_results(self, method: str, run_id: str,
                               export_dir: str | Path | None = None) -> dict[str, Any]:
        self._require_root()
        return results_services.export_method_results(
            self.root, method, run_id, export_dir)  # type: ignore[arg-type]

    def _require_root(self) -> None:
        if self.root is None:
            raise PanVariomeError("尚未创建或打开项目")


__all__ = ["ProjectController"]
