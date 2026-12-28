"""项目目录骨架与 JSON 持久化（Phase 2）。

目录约定（每个基因组独立目录，互不串线）::

    Project/
      project.json
      reference/
      genomes/<Genome_ID>/input/  prepared/
      runs/<run_id>/config.json status.json
                    genomes/<Genome_ID>/results/ evidence/ logs/
                    project_summary/ reports/

`Genome_ID` 做路径标签时统一经 `safe_tag` 过滤（保留中英文与 `.` `_` `-`，
去掉 Windows 非法字符），但**模型里的 ID 保持用户原始值**，只做目录映射。
"""

from __future__ import annotations

import json
import os
import time
import uuid
from pathlib import Path
from typing import Any

from ..fasta import safe_tag
from .models import MultiGenomeProject

PROJECT_JSON = "project.json"
CONFIG_JSON = "config.json"
STATUS_JSON = "status.json"
VALIDATION_JSON = "input_validation.json"
PREPARATION_JSON = "preparation_report.json"

#: prepared/ 下的固定产物名（任务书 §4）
PREPARED_FILES: tuple[str, ...] = (
    "proteins.fasta", "gene_protein_map.tsv", "transcript_mapping.tsv",
    VALIDATION_JSON, PREPARATION_JSON,
)


def _write_json(path: Path, payload: dict[str, Any]) -> Path:
    """原子写 JSON：先写同目录临时文件再替换，避开 Windows 短暂文件锁。"""
    path.parent.mkdir(parents=True, exist_ok=True)
    data = json.dumps(payload, ensure_ascii=False, indent=2) + "\n"
    tmp = path.with_name(
        f"{path.name}.tmp.{os.getpid()}.{uuid.uuid4().hex[:8]}")
    try:
        for attempt in range(6):
            try:
                tmp.write_text(data, encoding="utf-8", newline="\n")
                os.replace(tmp, path)
                return path
            except PermissionError:
                tmp.unlink(missing_ok=True)
                if attempt == 5:
                    raise
                time.sleep(0.1 * (attempt + 1))
    finally:
        tmp.unlink(missing_ok=True)
    return path


def _read_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def genome_dir_name(genome_id: str) -> str:
    """Genome_ID → 安全的目录名；非法字符替换为 `_`。"""
    return safe_tag(genome_id)


class ProjectPaths:
    """一个项目的目录布局（只建目录与元数据，不执行分析）。"""

    def __init__(self, root: str | Path) -> None:
        self.root = Path(root)

    @property
    def project_json(self) -> Path:
        return self.root / PROJECT_JSON

    @property
    def reference_dir(self) -> Path:
        return self.root / "reference"

    @property
    def genomes_dir(self) -> Path:
        return self.root / "genomes"

    def genome_root(self, genome_id: str) -> Path:
        return self.genomes_dir / genome_dir_name(genome_id)

    def genome_input(self, genome_id: str) -> Path:
        return self.genome_root(genome_id) / "input"

    def genome_prepared(self, genome_id: str) -> Path:
        return self.genome_root(genome_id) / "prepared"

    def run_root(self, run_id: str) -> Path:
        return self.root / "runs" / safe_tag(run_id)

    def run_config(self, run_id: str) -> Path:
        return self.run_root(run_id) / CONFIG_JSON

    def run_status(self, run_id: str) -> Path:
        return self.run_root(run_id) / STATUS_JSON

    def run_genome_dir(self, run_id: str, genome_id: str) -> Path:
        return self.run_root(run_id) / "genomes" / genome_dir_name(genome_id)

    def run_genome_results(self, run_id: str, genome_id: str) -> Path:
        return self.run_genome_dir(run_id, genome_id) / "results"

    def run_genome_evidence(self, run_id: str, genome_id: str) -> Path:
        return self.run_genome_dir(run_id, genome_id) / "evidence"

    def run_genome_logs(self, run_id: str, genome_id: str) -> Path:
        return self.run_genome_dir(run_id, genome_id) / "logs"

    def project_summary(self, run_id: str) -> Path:
        return self.run_root(run_id) / "project_summary"

    def reports(self, run_id: str) -> Path:
        return self.run_root(run_id) / "reports"

    def create_skeleton(self, project: MultiGenomeProject) -> Path:
        """建项目目录骨架（幂等）。"""
        self.root.mkdir(parents=True, exist_ok=True)
        self.reference_dir.mkdir(parents=True, exist_ok=True)
        for gid in project.genome_collection.genome_ids():
            self.genome_input(gid).mkdir(parents=True, exist_ok=True)
            self.genome_prepared(gid).mkdir(parents=True, exist_ok=True)
        for run in project.project_runs:
            self.create_run_skeleton(project, run.run_id)
        return self.root

    def create_run_skeleton(self, project: MultiGenomeProject, run_id: str) -> Path:
        run = project.get_run(run_id)
        self.run_root(run_id).mkdir(parents=True, exist_ok=True)
        for gid in run.genome_runs:
            self.run_genome_results(run_id, gid).mkdir(parents=True, exist_ok=True)
            self.run_genome_evidence(run_id, gid).mkdir(parents=True, exist_ok=True)
            self.run_genome_logs(run_id, gid).mkdir(parents=True, exist_ok=True)
        self.project_summary(run_id).mkdir(parents=True, exist_ok=True)
        self.reports(run_id).mkdir(parents=True, exist_ok=True)
        return self.run_root(run_id)

    def save_project(self, project: MultiGenomeProject) -> Path:
        payload = project.to_dict()
        payload["root"] = str(self.root)
        return _write_json(self.project_json, payload)

    def load_project(self) -> MultiGenomeProject:
        if not self.project_json.is_file():
            raise FileNotFoundError(f"项目文件不存在：{self.project_json}")
        payload = _read_json(self.project_json)
        payload["root"] = str(self.root)
        return MultiGenomeProject.from_dict(payload)

    def save_run(self, project: MultiGenomeProject, run_id: str) -> tuple[Path, Path]:
        run = project.get_run(run_id)
        cfg = _write_json(self.run_config(run_id), {
            "run_id": run_id,
            "project_id": project.project_id,
            "analysis_mode": run.analysis_mode,
            "reference_dataset": run.reference_dataset.to_dict(),
            "config": project.analysis_config.to_dict(),
        })
        st = _write_json(self.run_status(run_id), {
            "run_id": run_id,
            "status": run.status,
            "created_at": run.created_at,
            "completed_at": run.completed_at,
            "genomes": {gid: gr.to_dict() for gid, gr in run.genome_runs.items()},
        })
        return cfg, st

    def write_validation(self, genome_id: str, payload: dict[str, Any]) -> Path:
        return _write_json(self.genome_prepared(genome_id) / VALIDATION_JSON, payload)

    def write_preparation(self, genome_id: str, payload: dict[str, Any]) -> Path:
        return _write_json(self.genome_prepared(genome_id) / PREPARATION_JSON, payload)


def load_project(root: str | Path) -> tuple[MultiGenomeProject, ProjectPaths]:
    """从项目目录恢复项目与路径对象（供暂停后继续 / GUI 重新打开）。"""
    paths = ProjectPaths(root)
    return paths.load_project(), paths


__all__ = [
    "PROJECT_JSON", "CONFIG_JSON", "STATUS_JSON", "VALIDATION_JSON",
    "PREPARATION_JSON", "PREPARED_FILES", "ProjectPaths", "genome_dir_name",
    "load_project",
]
