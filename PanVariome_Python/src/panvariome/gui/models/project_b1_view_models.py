"""项目级 B1 展示模型（纯 Python，不含 Qt）。"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

B1_RUN_COLUMNS: tuple[str, ...] = (
    "Genome_ID", "B1 Status", "Reference Family", "Hits",
    "Last Run", "Results", "Error",
)


@dataclass(slots=True)
class B1ConfigVM:
    reference_path: str = ""
    family_label: str = ""
    families: list[dict[str, Any]] = field(default_factory=list)
    params: dict[str, Any] = field(default_factory=dict)
    validation_ok: bool = False
    n_records: int | None = None
    errors: list[str] = field(default_factory=list)

    @classmethod
    def from_dict(cls, data: dict[str, Any] | None) -> "B1ConfigVM | None":
        if not data:
            return None
        validation = dict(data.get("validation") or {})
        return cls(
            reference_path=str(data.get("reference_path") or ""),
            family_label=str(data.get("family_label") or ""),
            families=[dict(row) for row in (data.get("families") or ())
                      if isinstance(row, dict)],
            params=dict(data.get("params") or {}),
            validation_ok=bool(validation.get("ok")),
            n_records=(int(validation["counts"]["records"])
                       if validation.get("counts", {}).get("records") else None),
            errors=[str(issue.get("message", ""))
                    for issue in (validation.get("issues") or ())
                    if isinstance(issue, dict) and issue.get("level") == "error"],
        )


@dataclass(slots=True)
class B1RunGenomeVM:
    genome_id: str
    status: str = ""
    display_status: str = "not_run"
    current_stage: str = ""
    error: str = ""
    n_hits: int | None = None
    results_available: bool = False
    result_files: dict[str, str] = field(default_factory=dict)
    output_dir: str = ""

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "B1RunGenomeVM":
        return cls(
            genome_id=str(data.get("genome_id") or ""),
            status=str(data.get("status") or ""),
            display_status=str(data.get("display_status") or "not_run"),
            current_stage=str(data.get("current_stage") or ""),
            error=str(data.get("error") or ""),
            n_hits=(int(data["n_hits"]) if data.get("n_hits") is not None else None),
            results_available=bool(data.get("results_available")),
            result_files={str(k): str(v) for k, v in
                          (data.get("result_files") or {}).items()},
            output_dir=str(data.get("output_dir") or ""),
        )


@dataclass(slots=True)
class B1RunVM:
    run_id: str
    status: str = ""
    display_status: str = "not_run"
    created_at: str = ""
    completed_at: str = ""
    genomes: list[B1RunGenomeVM] = field(default_factory=list)
    reports: dict[str, str] = field(default_factory=dict)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "B1RunVM":
        return cls(
            run_id=str(data.get("run_id") or ""),
            status=str(data.get("status") or ""),
            display_status=str(data.get("display_status") or "not_run"),
            created_at=str(data.get("created_at") or ""),
            completed_at=str(data.get("completed_at") or ""),
            genomes=[B1RunGenomeVM.from_dict(row)
                     for row in data.get("genomes") or ()],
            reports={str(k): str(v) for k, v in (data.get("reports") or {}).items()},
        )

    def get(self, genome_id: str) -> B1RunGenomeVM | None:
        for row in self.genomes:
            if row.genome_id == genome_id:
                return row
        return None


@dataclass(slots=True)
class B1PanelVM:
    config: B1ConfigVM | None = None
    prepared_genomes: list[dict[str, Any]] = field(default_factory=list)
    runs: list[B1RunVM] = field(default_factory=list)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "B1PanelVM":
        return cls(
            config=B1ConfigVM.from_dict(data.get("config")),
            prepared_genomes=[dict(row) for row in data.get("prepared_genomes") or ()],
            runs=[B1RunVM.from_dict(row) for row in data.get("runs") or ()],
        )

    def latest_run(self) -> B1RunVM | None:
        return self.runs[-1] if self.runs else None

    def genome_rows(self) -> list[tuple[str, str, str, str, str, str, str]]:
        """把 prepared 状态与最近一次 B1 状态拼成表格行。"""
        latest = self.latest_run()
        family = self.config.family_label if self.config else ""
        rows: list[tuple[str, str, str, str, str, str, str]] = []
        for prepared in self.prepared_genomes:
            gid = str(prepared.get("genome_id") or "")
            run_row = latest.get(gid) if latest else None
            rows.append((
                gid,
                run_row.display_status if run_row else "not_run",
                family,
                "" if run_row is None or run_row.n_hits is None else str(run_row.n_hits),
                latest.run_id if latest else "",
                ("available" if run_row and run_row.results_available
                 else "missing" if run_row else "N/A"),
                run_row.error if run_row else "",
            ))
        return rows

    def to_dict(self) -> dict[str, Any]:
        return {
            "config": None if self.config is None else {
                "reference_path": self.config.reference_path,
                "family_label": self.config.family_label,
                "families": [dict(row) for row in self.config.families],
                "params": dict(self.config.params),
            },
            "prepared_genomes": list(self.prepared_genomes),
            "runs": [{"run_id": r.run_id, "status": r.status,
                      "display_status": r.display_status,
                      "created_at": r.created_at, "completed_at": r.completed_at,
                      "genomes": [], "reports": dict(r.reports)} for r in self.runs],
        }


__all__ = [
    "B1_RUN_COLUMNS", "B1ConfigVM", "B1RunGenomeVM", "B1RunVM", "B1PanelVM",
]
