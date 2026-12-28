"""Module B Phase 7：结果汇总与 OG 衔接。

只读 B1/B2 既有产物（`family-sequence` / `family-pfam`），
不重跑任何外部工具，也不改写任何一次运行的结论。
"""

from .readers import (
    ALL_COLUMNS, DIAG_COLUMNS, TRACE_COLUMNS,
    METHOD_B1, METHOD_B2,
    SourceRun, SourceSpec, concat_runs, detect_mode, read_run,
)
from .aggregate import (
    MATRIX_MODES, UNASSIGNED, Bundle, Deliverables, build_bundle,
    build_count_summary, build_family_matrix, build_gene_id_map,
    write_deliverables, write_fastas, write_tables,
)
from .og_bridge import (
    OG_INPUT_CONTRACT, SCHEMA_VERSION, OgInput, build_og_input,
    validate_og_input, write_og_input,
)
from .report import HTML_NAME, JSON_NAME, build_report, write_report
from .workflow import SummaryConfig, SummaryOutput, run_summary

__all__ = [
    # readers
    "ALL_COLUMNS", "DIAG_COLUMNS", "TRACE_COLUMNS",
    "METHOD_B1", "METHOD_B2",
    "SourceRun", "SourceSpec", "concat_runs", "detect_mode", "read_run",
    # aggregate
    "MATRIX_MODES", "UNASSIGNED", "Bundle", "Deliverables", "build_bundle",
    "build_count_summary", "build_family_matrix", "build_gene_id_map",
    "write_deliverables", "write_fastas", "write_tables",
    # og_bridge
    "OG_INPUT_CONTRACT", "SCHEMA_VERSION", "OgInput", "build_og_input",
    "validate_og_input", "write_og_input",
    # report / workflow
    "HTML_NAME", "JSON_NAME", "build_report", "write_report",
    "SummaryConfig", "SummaryOutput", "run_summary",
]
