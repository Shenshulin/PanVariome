"""B1 批次统计、图表与独立 HTML 报告。"""
from __future__ import annotations

import base64
import html
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping

import pandas as pd
import matplotlib.pyplot as plt

from panvariome.gui.charts import figure_png_bytes
from panvariome.homology.core.store import ProjectPaths

from . import b1_charts
from .services_project_b1 import (
    B1_CANDIDATE_STRATEGY_DEFAULT,
    B1_CANDIDATE_STRATEGY_STRICT,
    b1_candidate_strategy_label,
    candidate_statuses_for_strategy,
    load_b1_batch,
)
from .services_project_b1_results import (
    B1BatchResults, CANDIDATE_COLUMNS, TASK_STATUS_COLUMNS,
    aggregate_b1_batch,
)

RBH_ORDER = (
    "Strict_RBH", "Non_RBH_Family", "Non_RBH_NonFamily",
    "Reverse_Unresolved", "Reverse_Low_Quality", "Forward_Only",
)
CANDIDATE_STATUSES = {"Strict_RBH", "Non_RBH_Family"}
FAMILY_STAT_COLUMNS = (
    "Family_ID", "Family_Name", "Genome_Count", "Completed_Task_Count",
    "Result_Available_Genome_Count", "Strict_RBH_Gene_Count",
    "Non_RBH_Family_Gene_Count", "Candidate_Gene_Count",
    "Per_Genome_Candidate_Counts", "Present_Genome_Count",
)
GENOME_STAT_COLUMNS = (
    "Genome_ID", "Genome_Name", "Family_Task_Count",
    "Result_Available_Task_Count", "Detected_Family_Count",
    "Strict_RBH_Gene_Count", "Non_RBH_Family_Gene_Count",
    "Candidate_Gene_Count",
)
RBH_STAT_COLUMNS = ("RBH_Status", "Count", "Percentage")
COPY_COLUMNS = ("Family_ID", "Family_Name", "Genome_ID",
                "Candidate_Gene_Count", "Result_Available")
STAT_EXPORT_FILES = {
    "family_statistics": "b1_family_statistics.csv",
    "genome_statistics": "b1_genome_statistics.csv",
    "rbh_classification_statistics": "b1_rbh_classification_statistics.csv",
    "candidate_copy_number": "b1_candidate_copy_number.csv",
}


@dataclass(slots=True)
class B1BatchStatistics:
    batch_overview: dict[str, Any]
    family_statistics: pd.DataFrame
    genome_statistics: pd.DataFrame
    rbh_global: pd.DataFrame
    rbh_by_family: pd.DataFrame
    rbh_family_wide: pd.DataFrame
    rbh_by_genome: pd.DataFrame
    rbh_genome_wide: pd.DataFrame
    copy_number_long: pd.DataFrame
    copy_number_matrix: pd.DataFrame


def _details(results: B1BatchResults) -> pd.DataFrame:
    return results.candidate_details.copy()


def _candidate_rows(details: pd.DataFrame,
                    candidate_strategy: str = B1_CANDIDATE_STRATEGY_DEFAULT) -> pd.DataFrame:
    if details.empty:
        return details
    statuses = candidate_statuses_for_strategy(candidate_strategy)
    return details[details["RBH_Status"].astype(str).isin(statuses)]


def _unique_genes(details: pd.DataFrame) -> pd.DataFrame:
    if details.empty:
        return details
    return details.drop_duplicates(["Family_ID", "Genome_ID", "Gene_ID"])


def _copy_number(results: B1BatchResults) -> tuple[pd.DataFrame, pd.DataFrame]:
    tasks = results.task_summary
    families = sorted(set(tasks["family_name"].astype(str)), key=str.casefold)
    genomes = sorted(set(tasks["genome_id"].astype(str)), key=str.casefold)
    matrix = pd.DataFrame("", index=families, columns=genomes, dtype=object)
    matrix.index.name = "Family"
    details = _candidate_rows(results.candidate_details,
                              results.candidate_strategy)
    if not details.empty:
        grouped = (details.drop_duplicates(["Family_ID", "Genome_ID", "Gene_ID"])
                   .groupby(["Family_Name", "Genome_ID"], dropna=False)
                   .size())
    else:
        grouped = pd.Series(dtype="int64")
    for _, task in tasks.iterrows():
        if str(task["result_status"]) != "ok":
            continue
        family = str(task["family_name"])
        genome = str(task["genome_id"])
        try:
            value = int(grouped.loc[(family, genome)])
        except KeyError:
            value = 0
        matrix.at[family, genome] = value
    rows: list[dict[str, Any]] = []
    for _, task in tasks.iterrows():
        family = str(task["family_name"])
        genome = str(task["genome_id"])
        value = matrix.at[family, genome]
        rows.append({
            "Family_ID": str(task["family_id"]),
            "Family_Name": family,
            "Genome_ID": genome,
            "Candidate_Gene_Count": value if value != "" else "",
            "Result_Available": str(task["result_status"]) == "ok",
        })
    return pd.DataFrame(rows, columns=COPY_COLUMNS), matrix


def build_b1_report_summary(results: B1BatchResults) -> dict[str, Any]:
    tasks = results.task_status
    status_counts = tasks["task_status"].value_counts().to_dict()
    total = int(len(tasks))
    terminal = sum(int(status_counts.get(k, 0))
                   for k in ("success", "cached", "failed", "cancelled"))
    usable = int(status_counts.get("success", 0)) + int(status_counts.get("cached", 0))
    details = _details(results)
    candidates = _unique_genes(_candidate_rows(details, results.candidate_strategy))
    strict = _unique_genes(details[details["RBH_Status"].astype(str) == "Strict_RBH"]) \
        if not details.empty else details
    non_family = _unique_genes(
        details[details["RBH_Status"].astype(str) == "Non_RBH_Family"]) \
        if not details.empty else details
    return {
        "Family_Count": int(results.task_summary["family_id"].nunique()),
        "Genome_Count": int(results.task_summary["genome_id"].nunique()),
        "Task_Count": total,
        "Success_Count": int(status_counts.get("success", 0)),
        "Cached_Count": int(status_counts.get("cached", 0)),
        "Failed_Count": int(status_counts.get("failed", 0)),
        "Cancelled_Count": int(status_counts.get("cancelled", 0)),
        "Pending_Count": int(status_counts.get("pending", 0)),
        "Running_Count": int(status_counts.get("running", 0)),
        "Terminal_Task_Count": terminal,
        "Completion_Rate": (terminal / total * 100.0) if total else 0.0,
        "Usable_Task_Count": usable,
        "Usable_Rate": (usable / total * 100.0) if total else 0.0,
        "Candidate_Record_Count": int(len(details)),
        "Candidate_Gene_Count": int(len(candidates)),
        "Strict_RBH_Gene_Count": int(len(strict)),
        "Non_RBH_Family_Gene_Count": int(len(non_family)),
    }


def build_b1_family_statistics(results: B1BatchResults) -> pd.DataFrame:
    tasks = results.task_summary
    details = results.candidate_details
    copy_long, copy_matrix = _copy_number(results)
    rows: list[dict[str, Any]] = []
    for family_id, group in tasks.groupby("family_id", sort=False):
        family_name = str(group["family_name"].iloc[0])
        fam_details = details[details["Family_ID"].astype(str) == str(family_id)]
        strict = _unique_genes(
            fam_details[fam_details["RBH_Status"].astype(str) == "Strict_RBH"])
        non_family = _unique_genes(
            fam_details[fam_details["RBH_Status"].astype(str) == "Non_RBH_Family"])
        candidates = _unique_genes(
            fam_details[fam_details["RBH_Status"].astype(str)
                        .isin(candidate_statuses_for_strategy(
                            results.candidate_strategy))])
        per_genome: dict[str, int | str] = {}
        present = 0
        if family_name in copy_matrix.index:
            for genome, value in copy_matrix.loc[family_name].items():
                per_genome[str(genome)] = value
                if value != "" and int(value) > 0:
                    present += 1
        rows.append({
            "Family_ID": str(family_id),
            "Family_Name": family_name,
            "Genome_Count": int(len(group)),
            "Completed_Task_Count": int(group["task_status"].isin(
                ("success", "cached")).sum()),
            "Result_Available_Genome_Count": int(
                (group["result_status"] == "ok").sum()),
            "Strict_RBH_Gene_Count": int(len(strict)),
            "Non_RBH_Family_Gene_Count": int(len(non_family)),
            "Candidate_Gene_Count": int(len(candidates)),
            "Per_Genome_Candidate_Counts": "; ".join(
                f"{k}={'NA' if v == '' else v}" for k, v in per_genome.items()),
            "Present_Genome_Count": present,
        })
    frame = pd.DataFrame(rows, columns=FAMILY_STAT_COLUMNS)
    if not frame.empty:
        frame = frame.sort_values("Family_Name", key=lambda s: s.str.casefold())
    return frame.reset_index(drop=True)


def build_b1_genome_statistics(results: B1BatchResults) -> pd.DataFrame:
    tasks = results.task_summary
    details = results.candidate_details
    copy_long, copy_matrix = _copy_number(results)
    rows: list[dict[str, Any]] = []
    for genome_id, group in tasks.groupby("genome_id", sort=False):
        genome_name = str(group["genome_name"].iloc[0])
        g_details = details[details["Genome_ID"].astype(str) == str(genome_id)]
        strict = _unique_genes(
            g_details[g_details["RBH_Status"].astype(str) == "Strict_RBH"])
        non_family = _unique_genes(
            g_details[g_details["RBH_Status"].astype(str) == "Non_RBH_Family"])
        candidates = _unique_genes(
            g_details[g_details["RBH_Status"].astype(str)
                      .isin(candidate_statuses_for_strategy(
                          results.candidate_strategy))])
        detected = 0
        if genome_name in copy_matrix.columns:
            detected = int(sum(1 for v in copy_matrix[genome_name]
                               if v != "" and int(v) > 0))
        rows.append({
            "Genome_ID": str(genome_id),
            "Genome_Name": genome_name,
            "Family_Task_Count": int(len(group)),
            "Result_Available_Task_Count": int((group["result_status"] == "ok").sum()),
            "Detected_Family_Count": detected,
            "Strict_RBH_Gene_Count": int(len(strict)),
            "Non_RBH_Family_Gene_Count": int(len(non_family)),
            "Candidate_Gene_Count": int(len(candidates)),
        })
    frame = pd.DataFrame(rows, columns=GENOME_STAT_COLUMNS)
    if not frame.empty:
        frame = frame.sort_values("Genome_ID", key=lambda s: s.str.casefold())
    return frame.reset_index(drop=True)


def build_b1_rbh_statistics(results: B1BatchResults) -> dict[str, pd.DataFrame]:
    details = results.candidate_details
    statuses = details["RBH_Status"].astype(str) if not details.empty else pd.Series(dtype=str)
    total = int(len(details))
    global_rows = []
    for status in RBH_ORDER:
        count = int((statuses == status).sum())
        global_rows.append({
            "RBH_Status": status, "Count": count,
            "Percentage": (count / total * 100.0) if total else 0.0,
        })
    global_df = pd.DataFrame(global_rows, columns=RBH_STAT_COLUMNS)

    families = sorted(set(results.task_summary["family_name"].astype(str)),
                      key=str.casefold)
    genomes = sorted(set(results.task_summary["genome_id"].astype(str)),
                     key=str.casefold)
    family_wide = pd.DataFrame(0, index=families, columns=list(RBH_ORDER), dtype="int64")
    genome_wide = pd.DataFrame(0, index=genomes, columns=list(RBH_ORDER), dtype="int64")
    for _, row in details.iterrows():
        status = str(row["RBH_Status"])
        if status not in RBH_ORDER:
            continue
        family = str(row["Family_Name"])
        genome = str(row["Genome_ID"])
        if family in family_wide.index:
            family_wide.at[family, status] += 1
        if genome in genome_wide.index:
            genome_wide.at[genome, status] += 1
    family_wide.index.name = "Family"
    genome_wide.index.name = "Genome"
    by_family = family_wide.reset_index().melt(
        id_vars="Family", var_name="RBH_Status", value_name="Count")
    by_genome = genome_wide.reset_index().melt(
        id_vars="Genome", var_name="RBH_Status", value_name="Count")
    return {
        "global": global_df,
        "by_family": by_family,
        "family_wide": family_wide,
        "by_genome": by_genome,
        "genome_wide": genome_wide,
    }


def build_b1_copy_number_statistics(results: B1BatchResults) -> dict[str, pd.DataFrame]:
    long, matrix = _copy_number(results)
    return {"long": long, "matrix": matrix}


def build_b1_statistics(root: str | Path, batch_run_id: str) -> B1BatchStatistics:
    results = aggregate_b1_batch(root, batch_run_id)
    rbh = build_b1_rbh_statistics(results)
    copy = build_b1_copy_number_statistics(results)
    return B1BatchStatistics(
        batch_overview=build_b1_report_summary(results),
        family_statistics=build_b1_family_statistics(results),
        genome_statistics=build_b1_genome_statistics(results),
        rbh_global=rbh["global"],
        rbh_by_family=rbh["by_family"],
        rbh_family_wide=rbh["family_wide"],
        rbh_by_genome=rbh["by_genome"],
        rbh_genome_wide=rbh["genome_wide"],
        copy_number_long=copy["long"],
        copy_number_matrix=copy["matrix"],
    )


def _png(fig: Any) -> str:
    return "data:image/png;base64," + base64.b64encode(
        figure_png_bytes(fig, dpi=130)).decode("ascii")


def _table(frame: pd.DataFrame) -> str:
    return frame.to_html(index=False, escape=True, classes="data", border=0,
                         na_rep="", float_format=lambda v: f"{v:.2f}")


def _table_index(frame: pd.DataFrame) -> str:
    return frame.to_html(index=True, escape=True, classes="data", border=0,
                         na_rep="", float_format=lambda v: f"{v:.2f}")


def export_b1_statistics(
    root: str | Path, batch_run_id: str,
    out_dir: str | Path | None = None,
) -> dict[str, str]:
    stats = build_b1_statistics(root, batch_run_id)
    target = (Path(out_dir) if out_dir is not None
              else ProjectPaths(root).run_root(batch_run_id) / "reports")
    target.mkdir(parents=True, exist_ok=True)
    paths = {key: target / name for key, name in STAT_EXPORT_FILES.items()}
    stats.family_statistics.to_csv(paths["family_statistics"], index=False,
                                   encoding="utf-8", lineterminator="\n")
    stats.genome_statistics.to_csv(paths["genome_statistics"], index=False,
                                   encoding="utf-8", lineterminator="\n")
    rbh_long = stats.rbh_by_family.rename(columns={"Family": "Family_Name"})
    rbh_long.to_csv(paths["rbh_classification_statistics"], index=False,
                    encoding="utf-8", lineterminator="\n")
    stats.copy_number_long.to_csv(paths["candidate_copy_number"], index=False,
                                  encoding="utf-8", lineterminator="\n")
    return {key: str(path) for key, path in paths.items()}


def generate_b1_batch_report(
    root: str | Path, batch_run_id: str,
    out_dir: str | Path | None = None,
) -> dict[str, Any]:
    results = aggregate_b1_batch(root, batch_run_id)
    stats = build_b1_statistics(root, batch_run_id)
    payload = load_b1_batch(root, batch_run_id)
    target = (Path(out_dir) if out_dir is not None
              else ProjectPaths(root).run_root(batch_run_id) / "reports")
    target.mkdir(parents=True, exist_ok=True)
    csv_paths = export_b1_statistics(root, batch_run_id, target)

    figures = {
        "Strict RBH Presence": b1_charts.presence_heatmap(
            results.strict_matrix, title="Strict RBH Presence"),
        "Candidate Presence": b1_charts.presence_heatmap(
            results.candidate_matrix, title="Candidate Presence"),
        "RBH Classification": b1_charts.rbh_stacked_bars(
            stats.rbh_family_wide, title="RBH Classification by Family"),
        "Candidate Copy Number": b1_charts.copy_number_heatmap(
            stats.copy_number_matrix, title="Candidate Copy Number"),
        "Genome Family Distribution": b1_charts.genome_family_distribution(
            stats.genome_statistics),
        "Family Candidate Distribution": b1_charts.family_candidate_distribution(
            stats.copy_number_matrix),
    }
    images = {name: _png(fig) for name, fig in figures.items()}
    for fig in figures.values():
        plt.close(fig)
    overview_rows = "".join(
        f"<tr><th>{html.escape(str(k))}</th><td>{html.escape(str(v))}</td></tr>"
        for k, v in stats.batch_overview.items())
    input_info = payload.get("params_snapshot") or {}
    batch_info = {
        "run_id": batch_run_id,
        "created_at": payload.get("created_at", ""),
        "completed_at": payload.get("completed_at", ""),
        "family_ids": payload.get("family_ids", []),
        "genome_ids": payload.get("genome_ids", []),
        "candidate_strategy": results.candidate_strategy,
        "candidate_strategy_label": b1_candidate_strategy_label(
            results.candidate_strategy),
    }
    body = f"""<!doctype html>
<html lang="zh-CN"><head><meta charset="utf-8">
<title>B1 Batch Report — {html.escape(batch_run_id)}</title>
<style>
body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif;
       margin: 28px; color: #111827; }}
h1, h2 {{ color: #1f2937; }}
table.data {{ border-collapse: collapse; margin: 10px 0 22px; font-size: 12px; }}
table.data th, table.data td {{ border: 1px solid #d1d5db; padding: 4px 7px; }}
table.data th {{ background: #f3f4f6; text-align: left; }}
img {{ max-width: 100%; border: 1px solid #e5e7eb; margin: 8px 0 20px; }}
.meta {{ background: #f9fafb; border: 1px solid #e5e7eb; padding: 10px 14px; }}
.note {{ color: #6b7280; font-size: 12px; }}
</style></head><body>
<h1>B1 Batch Report</h1>
<div class="meta">
<strong>Batch:</strong> {html.escape(batch_run_id)}<br>
<strong>Created:</strong> {html.escape(str(batch_info['created_at']))}<br>
<strong>Completed:</strong> {html.escape(str(batch_info['completed_at']))}<br>
<strong>Families:</strong> {html.escape(', '.join(map(str, batch_info['family_ids'])))}<br>
<strong>Genomes:</strong> {html.escape(', '.join(map(str, batch_info['genome_ids'])))}<br>
<strong>Candidate Strategy:</strong> {html.escape(str(batch_info['candidate_strategy_label']))}
</div>
<h2>Batch Overview</h2><table class="data">{overview_rows}</table>
<h2>Input Snapshot</h2><pre>{html.escape(json.dumps(input_info, ensure_ascii=False, indent=2))}</pre>
<h2>Family Statistics</h2>{_table(stats.family_statistics)}
<h2>Genome Statistics</h2>{_table(stats.genome_statistics)}
<h2>RBH Classification Statistics</h2>{_table(stats.rbh_global)}
<h2>Strict RBH Presence Matrix</h2>{_table_index(results.strict_matrix)}
<h2>Candidate Presence Matrix</h2>{_table_index(results.candidate_matrix)}
<h2>Candidate Copy Number</h2>{_table_index(stats.copy_number_matrix)}
<h2>Charts</h2>
"""
    for name, data_uri in images.items():
        body += f"<h3>{html.escape(name)}</h3><img src='{data_uri}' alt='{html.escape(name)}'>\n"
    body += (f"<h2>Task Status and Errors</h2>{_table(results.task_status)}"
             "<h2>Data Integrity</h2><p class='note'>"
             "0 = 任务成功且无候选；空 = 任务失败/取消/未运行/结果不完整。"
             "未将失败任务解释为家族缺失。</p></body></html>")
    report_path = target / "b1_batch_report.html"
    report_path.write_text(body, encoding="utf-8")
    return {
        "ok": True,
        "run_id": batch_run_id,
        "report_html": str(report_path),
        "statistics": csv_paths,
        "figures": list(figures),
    }


def generate_b1_batch_report_task(ctx: Any, root: str | Path,
                                  batch_run_id: str) -> dict[str, Any]:
    note = getattr(ctx, "note", lambda _text: None)
    check = getattr(ctx, "check", lambda: None)
    check()
    note(f"生成 B1 批次报告：{batch_run_id}")
    result = generate_b1_batch_report(root, batch_run_id)
    check()
    note(f"B1 批次报告完成：{result['report_html']}")
    return result



# ===========================================================================
# 运行级「候选基因数量」汇报（Phase 6.6）
#
# 一次运行只交一份汇报：按 Family 分组，给出该 Family 下每个 Genome 的候选
# 基因数量与 Family 合计；不输出统计/矩阵/图表，也不把失败任务当成 0。
# ===========================================================================

CANDIDATE_COUNT_COLUMNS = (
    "Family_ID", "Family_Name", "Genome_ID", "Task_Status", "Candidate_Gene_Count",
)
FAMILY_CANDIDATE_TOTAL_COLUMNS = (
    "Family_ID", "Family_Name", "Genome_Count", "Detected_Genome_Count",
    "Candidate_Gene_Count",
)
CANDIDATE_COUNT_FILES = {
    "counts": "b1_candidate_counts.tsv",
    "totals": "b1_family_candidate_totals.tsv",
    "report": "b1_candidate_report.html",
}


def build_b1_candidate_counts(results: B1BatchResults) -> pd.DataFrame:
    """Family × Genome 的候选基因数量（按 Genome 去重 Gene_ID）。

    仅 `success/cached` 且结果可读的任务计入；其余给空字符串，报表里显示 "-"，
    表示"未产出结果"，绝不解释为 0。
    """
    tasks = results.task_summary
    candidates = _unique_genes(_candidate_rows(
        results.candidate_details, results.candidate_strategy))
    counts: dict[tuple[str, str], int] = {}
    if not candidates.empty:
        for (fid, gid), group in candidates.groupby(["Family_ID", "Genome_ID"],
                                                    sort=False):
            counts[(str(fid), str(gid))] = int(group["Gene_ID"].astype(str).nunique())

    rows: list[dict[str, Any]] = []
    for _, task in tasks.iterrows():
        fid = str(task.get("family_id") or "")
        gid = str(task.get("genome_id") or "")
        status = str(task.get("task_status") or "")
        usable = status in ("success", "cached") and str(
            task.get("result_status") or "") == "ok"
        rows.append({
            "Family_ID": fid,
            "Family_Name": str(task.get("family_name") or fid),
            "Genome_ID": gid,
            "Task_Status": status,
            "Candidate_Gene_Count": counts.get((fid, gid), 0) if usable else "",
        })
    frame = pd.DataFrame(rows, columns=CANDIDATE_COUNT_COLUMNS)
    if not frame.empty:
        frame = (frame.drop_duplicates(["Family_ID", "Genome_ID"])
                 .sort_values(["Family_Name", "Genome_ID"],
                              key=lambda s: s.str.casefold())
                 .reset_index(drop=True))
    return frame


def build_b1_family_candidate_totals(counts: pd.DataFrame) -> pd.DataFrame:
    """每个 Family 一行：跨 Genome 的候选基因合计与检出 Genome 数。"""
    rows: list[dict[str, Any]] = []
    if not counts.empty:
        for fid, group in counts.groupby("Family_ID", sort=False):
            values = pd.to_numeric(group["Candidate_Gene_Count"], errors="coerce")
            numeric = values.dropna()
            rows.append({
                "Family_ID": str(fid),
                "Family_Name": str(group["Family_Name"].iloc[0]),
                "Genome_Count": int(len(group)),
                "Detected_Genome_Count": int((numeric > 0).sum()),
                "Candidate_Gene_Count": int(numeric.sum()),
            })
    frame = pd.DataFrame(rows, columns=FAMILY_CANDIDATE_TOTAL_COLUMNS)
    if not frame.empty:
        frame = frame.sort_values("Family_Name", key=lambda s: s.str.casefold()) \
            .reset_index(drop=True)
    return frame


def _candidate_count_table(counts: pd.DataFrame) -> str:
    shown = counts[["Genome_ID", "Candidate_Gene_Count", "Task_Status"]].copy()
    shown["Candidate_Gene_Count"] = shown["Candidate_Gene_Count"].astype(object)
    shown["Candidate_Gene_Count"] = shown["Candidate_Gene_Count"].map(
        lambda value: "-" if value == "" or pd.isna(value) else str(int(value)))
    return shown.to_html(index=False, escape=True, classes="data", border=0)


def generate_b1_candidate_report(
    root: str | Path, run_id: str, out_dir: str | Path | None = None,
) -> dict[str, Any]:
    """生成一份只含候选基因数量的运行级汇报（HTML + 两张 TSV）。"""
    results = aggregate_b1_batch(root, run_id)
    counts = build_b1_candidate_counts(results)
    totals = build_b1_family_candidate_totals(counts)
    payload = load_b1_batch(root, run_id)
    target = (Path(out_dir) if out_dir is not None
              else ProjectPaths(root).run_root(run_id) / "reports")
    target.mkdir(parents=True, exist_ok=True)
    paths = {key: target / name for key, name in CANDIDATE_COUNT_FILES.items()}

    if counts.empty:
        return {"ok": False, "status": "skipped", "run_id": run_id,
                "report_html": "", "tables": {},
                "error": "该运行没有任务记录"}

    counts.to_csv(paths["counts"], sep="\t", index=False, encoding="utf-8",
                  lineterminator="\n")
    totals.to_csv(paths["totals"], sep="\t", index=False, encoding="utf-8",
                  lineterminator="\n")

    sections: list[str] = []
    for _, row in totals.iterrows():
        family_counts = counts[counts["Family_ID"] == row["Family_ID"]]
        sections.append(
            f"<h2>Family: {html.escape(str(row['Family_Name']))}</h2>"
            f"<p class='note'>候选基因合计 {int(row['Candidate_Gene_Count'])}；"
            f"检出 Genome {int(row['Detected_Genome_Count'])} / "
            f"{int(row['Genome_Count'])}</p>"
            + _candidate_count_table(family_counts))
    total_candidates = int(totals["Candidate_Gene_Count"].sum())
    strategy_label = b1_candidate_strategy_label(results.candidate_strategy)
    if results.candidate_strategy == B1_CANDIDATE_STRATEGY_STRICT:
        candidate_definition = (
            "候选基因 = RBH_Status 为 Strict_RBH（反向最佳精确等于正向参考基因）"
            "的去重 Gene_ID，")
    else:
        candidate_definition = (
            "候选基因 = RBH_Status 为 Strict_RBH 或 Non_RBH_Family 的去重 Gene_ID，")
    body = f"""<!doctype html>
<html lang="zh-CN"><head><meta charset="utf-8">
<title>B1 候选基因数量 — {html.escape(run_id)}</title>
<style>
body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif;
       margin: 28px; color: #111827; }}
h1, h2 {{ color: #1f2937; }}
table.data {{ border-collapse: collapse; margin: 10px 0 22px; font-size: 13px; }}
table.data th, table.data td {{ border: 1px solid #d1d5db; padding: 4px 8px; }}
table.data th {{ background: #f3f4f6; text-align: left; }}
.meta {{ background: #f9fafb; border: 1px solid #e5e7eb; padding: 10px 14px; }}
.note {{ color: #6b7280; font-size: 12px; }}
</style></head><body>
<h1>B1 候选基因数量报告</h1>
<div class="meta">
<strong>Run:</strong> {html.escape(run_id)}<br>
<strong>Created:</strong> {html.escape(str(payload.get('created_at') or ''))}<br>
<strong>Completed:</strong> {html.escape(str(payload.get('completed_at') or ''))}<br>
<strong>Families:</strong> {html.escape(', '.join(map(str, payload.get('family_ids') or ())))}<br>
<strong>Genomes:</strong> {html.escape(', '.join(map(str, payload.get('genome_ids') or ())))}<br>
<strong>Candidate Strategy:</strong> {html.escape(strategy_label)}<br>
<strong>候选基因总数（按 Family 合计加总）:</strong> {total_candidates}
</div>
<h2>Family 汇总</h2>{_table(totals)}
{''.join(sections)}
<h2>口径说明</h2>
<p class='note'>{html.escape(candidate_definition)}
按 Genome 分别统计后按 Family 求和；"-" 表示该任务未成功或结果不完整，
不能当作 0。本报告只包含候选基因数量，不含其它统计与图表。</p>
</body></html>"""
    paths["report"].write_text(body, encoding="utf-8")
    return {
        "ok": True,
        "run_id": run_id,
        "report_html": str(paths["report"]),
        "tables": {"counts": str(paths["counts"]),
                   "totals": str(paths["totals"])},
        "candidate_gene_count": total_candidates,
        "candidate_strategy": results.candidate_strategy,
        "candidate_strategy_label": strategy_label,
        "family_count": int(len(totals)),
        "genome_count": int(counts["Genome_ID"].nunique()),
    }


__all__ = [
    "FAMILY_STAT_COLUMNS", "GENOME_STAT_COLUMNS", "RBH_STAT_COLUMNS",
    "COPY_COLUMNS", "STAT_EXPORT_FILES", "B1BatchStatistics",
    "build_b1_report_summary", "build_b1_family_statistics",
    "build_b1_genome_statistics", "build_b1_rbh_statistics",
    "build_b1_copy_number_statistics", "build_b1_statistics",
    "export_b1_statistics", "generate_b1_batch_report",
    "generate_b1_batch_report_task",
    "CANDIDATE_COUNT_COLUMNS", "FAMILY_CANDIDATE_TOTAL_COLUMNS",
    "CANDIDATE_COUNT_FILES", "build_b1_candidate_counts",
    "build_b1_family_candidate_totals", "generate_b1_candidate_report",
]
