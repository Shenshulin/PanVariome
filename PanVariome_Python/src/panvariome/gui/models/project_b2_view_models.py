"""项目级 B2 Pfam/HMM 展示模型（纯 Python，不含 Qt）。"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

B2_RUN_COLUMNS: tuple[str, ...] = (
    "Genome_ID", "B2 Status", "HMM Search", "Hits", "Domains", "Last Run", "Results", "Error",
)
B2_RESULT_VIEW_NAMES: tuple[str, ...] = (
    "Hit Details", "Domain Evidence", "Presence Matrix",
    "Domain Matrix", "Genome Statistics",
)


@dataclass(slots=True)
class B2RunGenomeVM:
    genome_id: str
    status: str = ""
    display_status: str = "not_run"
    current_stage: str = ""
    error: str = ""
    n_hits: int | None = None
    n_domains: int | None = None
    results_available: bool = False
    output_dir: str = ""


@dataclass(slots=True)
class B2RunVM:
    run_id: str
    status: str = ""
    display_status: str = "not_run"
    created_at: str = ""
    completed_at: str = ""
    genomes: list[B2RunGenomeVM] = field(default_factory=list)
    reports: dict[str, str] = field(default_factory=dict)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "B2RunVM":
        return cls(
            run_id=str(data.get("run_id") or ""),
            status=str(data.get("status") or ""),
            display_status=str(data.get("display_status") or "not_run"),
            created_at=str(data.get("created_at") or ""),
            completed_at=str(data.get("completed_at") or ""),
            genomes=[B2RunGenomeVM(
                genome_id=str(g.get("genome_id") or ""),
                status=str(g.get("status") or ""),
                display_status=str(g.get("display_status") or "not_run"),
                current_stage=str(g.get("current_stage") or ""),
                error=str(g.get("error") or ""),
                n_hits=(int(g["n_hits"]) if g.get("n_hits") is not None else None),
                n_domains=(int(g["n_domains"]) if g.get("n_domains") is not None else None),
                results_available=bool(g.get("results_available")),
                output_dir=str(g.get("output_dir") or ""),
            ) for g in data.get("genomes") or ()],
            reports={str(k): str(v) for k, v in (data.get("reports") or {}).items()},
        )

    def get(self, genome_id: str) -> B2RunGenomeVM | None:
        return next((g for g in self.genomes if g.genome_id == genome_id), None)


@dataclass(slots=True)
class B2PanelVM:
    configured: bool = False
    hmm_files: list[str] = field(default_factory=list)
    labels: list[str] = field(default_factory=list)
    params: dict[str, Any] = field(default_factory=dict)
    validation_ok: bool = False
    validation_errors: list[str] = field(default_factory=list)
    validation_warnings: list[str] = field(default_factory=list)
    n_models: int = 0
    tool_found: bool = False
    tool_path: str = ""
    tool_version: str = ""
    tool_error: str = ""
    prepared_genomes: list[dict[str, Any]] = field(default_factory=list)
    runs: list[B2RunVM] = field(default_factory=list)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "B2PanelVM":
        config = dict(data.get("config") or {})
        validation = dict(config.get("validation") or {})
        tool = dict(config.get("hmmsearch") or {})
        errors = [str(x) for x in validation.get("errors") or ()]
        errors.extend(str(x) for x in (config.get("tool_errors") or ()))
        return cls(
            configured=bool(config.get("configured")),
            hmm_files=[str(x) for x in config.get("hmm_files") or ()],
            labels=[str(x) for x in config.get("labels") or ()],
            params=dict(config.get("params") or {}),
            validation_ok=bool(validation.get("ok")),
            validation_errors=errors,
            validation_warnings=[str(x) for x in validation.get("warnings") or ()],
            n_models=int(validation.get("n_models") or 0),
            tool_found=bool(tool.get("found")),
            tool_path=str(tool.get("path") or ""),
            tool_version=str(tool.get("version") or ""),
            tool_error=str(tool.get("error") or ""),
            prepared_genomes=[dict(g) for g in data.get("prepared_genomes") or ()],
            runs=[B2RunVM.from_dict(r) for r in data.get("runs") or ()],
        )

    def latest_run(self) -> B2RunVM | None:
        return self.runs[-1] if self.runs else None

    def genome_rows(self) -> list[tuple[str, str, str, str, str, str, str, str]]:
        latest = self.latest_run()
        rows: list[tuple[str, str, str, str, str, str, str, str]] = []
        for prepared in self.prepared_genomes:
            gid = str(prepared.get("genome_id") or "")
            run_row = latest.get(gid) if latest else None
            rows.append((
                gid,
                run_row.display_status if run_row else "not_run",
                self.tool_version or ("found" if self.tool_found else "missing"),
                "" if not run_row or run_row.n_hits is None else str(run_row.n_hits),
                "" if not run_row or run_row.n_domains is None else str(run_row.n_domains),
                latest.run_id if latest else "",
                ("available" if run_row and run_row.results_available
                 else "missing" if run_row else "N/A"),
                run_row.error if run_row else "",
            ))
        return rows


__all__ = ["B2_RUN_COLUMNS", "B2_RESULT_VIEW_NAMES",
           "B2RunGenomeVM", "B2RunVM", "B2PanelVM"]
