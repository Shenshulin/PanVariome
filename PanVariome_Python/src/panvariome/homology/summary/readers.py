"""读取 B1/B2 两路产物，对齐成一张统一字段长表。

这里只做字段对齐：列名、类型、缺失值补空，外加记录来源与工具版本。
不做判定、不去重、不筛阈值、不跨算法合并；缺失字段留空并告警。
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from panvariome.core.exceptions import PanVariomeError
from panvariome.homology.family.pfam_search import PFAM_COLUMNS
from panvariome.homology.family.sequence_search import UNIFIED_COLUMNS, load_mapping

#: 诊断列：各来源自带的附加信息，原样搬运（不参与判定）。
DIAG_COLUMNS: tuple[str, ...] = (
    "Reference_Rank", "Evidence_Level", "Significant", "Candidate_Reason",
)

#: 溯源列：区分「这行来自哪一次运行、用哪种算法」。
TRACE_COLUMNS: tuple[str, ...] = ("Source_Run", "Source_Mode", "Source_Method")

#: 统一长表列序（超集）。各来源缺的列补空串。
ALL_COLUMNS: tuple[str, ...] = (
    UNIFIED_COLUMNS + PFAM_COLUMNS + DIAG_COLUMNS + TRACE_COLUMNS
)

#: B1/B2 的 `Method` 值。
METHOD_B1 = "blastp_family"
METHOD_B2 = "pfam_hmm"

#: 来源模式 → 报告文件名 / module 字段 / 成员表文件名。
_RUN_SIGNATURES: dict[str, tuple[str, str, str]] = {
    "family-sequence": ("family_report.json", "homology.family.sequence",
                        "family_members.tsv"),
    "family-pfam": ("pfam_report.json", "homology.family_pfam",
                    "family_members.tsv"),
}


@dataclass(slots=True)
class SourceSpec:
    """一次运行的输入描述（CLI 的 `--run` / `--species` / `--mapping` 汇总而来）。"""

    name: str
    path: Path
    #: B1/B2 产物通常自带 Species；此字段可用于显式指定或覆盖。
    species: str = ""
    #: Gene/Transcript 映射表（clean 产物），用于回填基因层级 ID。
    mapping: Path | None = None


@dataclass(slots=True)
class SourceRun:
    """一次已读取的运行。"""

    spec: SourceSpec
    mode: str
    module: str
    method: str
    report: dict[str, object]
    #: 统一字段长表（列 = ALL_COLUMNS）
    members: pd.DataFrame
    warnings: list[str] = field(default_factory=list)
    tools: dict[str, object] = field(default_factory=dict)
    params: dict[str, object] = field(default_factory=dict)
    thresholds: dict[str, object] = field(default_factory=dict)
    inputs: dict[str, object] = field(default_factory=dict)
    family_name: str = "family"
    #: 该运行可用于抽取同源蛋白序列的 FASTA（按物种优先）。
    fasta_by_species: dict[str, Path] = field(default_factory=dict)
    #: 全物种合并的成员 FASTA（B1/B2）。
    members_fasta: Path | None = None

    def as_report_row(self) -> dict[str, object]:
        return {
            "name": self.spec.name,
            "path": str(self.spec.path),
            "mode": self.mode,
            "module": self.module,
            "method": self.method,
            "species": self.spec.species,
            "mapping": str(self.spec.mapping) if self.spec.mapping else "",
            "version": self.report.get("version"),
            "elapsed_seconds": self.report.get("elapsed_seconds"),
            "family_name": self.family_name,
            "n_rows": int(len(self.members)),
            "tools": self.tools,
            "params": self.params,
            "thresholds": self.thresholds,
            "inputs": self.inputs,
            "warnings": list(self.warnings),
        }


def _read_tsv(path: Path) -> pd.DataFrame:
    """全字符串读 TSV，空单元格保留为空串。

    不用 pandas 的类型推断：蛋白 ID 里带 `.1`、前导零、纯数字串，推断成数值
    会静默改写原始 ID（任务书第九节第 7、10 条）。数值列在汇总表里也按原样
    搬运，不重新格式化 —— 避免把 `1.95e-143` 写成另一种精度。
    """
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False,
                       na_values=[], encoding="utf-8-sig")


def detect_mode(run_dir: Path) -> tuple[str, Path]:
    """按报告文件 + `module` 字段识别来源类型，不做「猜文件名」的模糊匹配。"""
    if not run_dir.is_dir():
        raise PanVariomeError(f"运行目录不存在：{run_dir}")
    found: list[str] = []
    for mode, (report_name, module, _member) in _RUN_SIGNATURES.items():
        rp = run_dir / report_name
        if not rp.is_file():
            continue
        try:
            import json

            d = json.loads(rp.read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:
            raise PanVariomeError(
                f"报告不是合法 JSON：{rp}（{exc}）") from None
        got = str(d.get("module", ""))
        if got != module:
            raise PanVariomeError(
                f"报告的 module 字段与文件名不符：{rp} 期望 {module!r}，实际 {got!r}。"
                "拒绝按文件名猜测来源类型。")
        found.append(mode)
        return mode, rp
    raise PanVariomeError(
        f"无法识别运行目录 {run_dir} 的来源类型：未找到 "
        "family_report.json / pfam_report.json 中的任何一个。"
        "请指向 `family-sequence` / `family-pfam` 的输出目录。")


def _put(df: pd.DataFrame, col: str, values: object) -> None:
    """给统一表填一列；标量广播、序列按位置对齐。

    序列必须是 list/tuple/Series —— 早期版本只认 Series，传 list 会被 `str()`
    成 `"['', '', ...]"` 再广播到每一行，等于把整列写坏。这里显式分支。
    """
    if values is None:
        df[col] = ""
    elif isinstance(values, str):
        df[col] = values
    elif isinstance(values, pd.Series):
        df[col] = values.reset_index(drop=True).astype(str).fillna("")
    elif isinstance(values, (list, tuple)):
        if len(values) != len(df):
            raise ValueError(
                f"列 {col} 长度 {len(values)} 与表 {len(df)} 不一致")
        df[col] = ["" if v is None else str(v) for v in values]
    else:
        df[col] = str(values)


def _from_family(raw: pd.DataFrame, spec: SourceSpec, mode: str,
                 warnings: list[str]) -> pd.DataFrame:
    """B1 / B2 的 `family_members.tsv` → 统一字段（本来就按统一列写出）。"""
    missing = [c for c in UNIFIED_COLUMNS if c not in raw.columns]
    if missing:
        raise PanVariomeError(
            f"{mode} 的 family_members.tsv 缺少统一字段 {missing}："
            f"{spec.path / 'family_members.tsv'}。")

    expected = METHOD_B1 if mode == "family-sequence" else METHOD_B2
    got = sorted(set(raw["Method"].astype(str)) - {""})
    if got and got != [expected]:
        warnings.append(
            f"运行 {spec.name!r} 的 Method 列出现非预期值 {got}（期望 {expected}），"
            "原样保留，不改写。")

    n_no_gene = int((raw["Gene_ID"].astype(str) == "").sum()) if "Gene_ID" in raw else 0
    if n_no_gene and spec.mapping is not None:
        mapping = load_mapping(spec.mapping)
        if mapping:
            def fill(row_gene: str, row_pid: str) -> str:
                return row_gene or mapping.get(row_pid, ("", ""))[0]

            def fill_t(row_trans: str, row_pid: str) -> str:
                return row_trans or mapping.get(row_pid, ("", ""))[1]

            raw = raw.copy()
            raw["Gene_ID"] = [fill(g, p) for g, p in
                              zip(raw["Gene_ID"].astype(str), raw["Protein_ID"].astype(str))]
            raw["Transcript_ID"] = [fill_t(t, p) for t, p in
                                    zip(raw["Transcript_ID"].astype(str),
                                        raw["Protein_ID"].astype(str))]
            warnings.append(
                f"运行 {spec.name!r} 用 --mapping 回填了原本为空的 Gene_ID / Transcript_ID。")
    elif n_no_gene:
        warnings.append(
            f"运行 {spec.name!r} 有 {n_no_gene} 行 Gene_ID 为空（该 run 未提供映射表）。"
            "保留空值，不回填、不猜测。")
    return raw.copy()


def read_run(spec: SourceSpec) -> SourceRun:
    """探测 → 读报告 → 读成员表 → 对齐字段 → 收集工具/参数/告警。"""
    import json

    mode, report_path = detect_mode(spec.path)
    report_name, module, member_name = _RUN_SIGNATURES[mode]
    report = json.loads(report_path.read_text(encoding="utf-8"))
    warnings: list[str] = []

    member_path = spec.path / member_name
    if not member_path.is_file():
        raise PanVariomeError(
            f"运行 {spec.name!r} 缺少成员表 {member_path}（报告 {report_name} 存在）。"
            "请确认该次运行完整结束。")
    raw = _read_tsv(member_path)

    aligned = _from_family(raw, spec, mode, warnings)
    method = METHOD_B1 if mode == "family-sequence" else METHOD_B2

    # 补齐超集列，并把溯源信息写进去
    for col in ALL_COLUMNS:
        if col not in aligned.columns:
            aligned[col] = ""
    aligned = aligned[list(ALL_COLUMNS)]
    aligned = aligned.fillna("")
    _put(aligned, "Source_Run", spec.name)
    _put(aligned, "Source_Mode", mode)
    _put(aligned, "Source_Method", method)

    tools = report.get("tools") if isinstance(report.get("tools"), dict) else {}
    params = report.get("params") if isinstance(report.get("params"), dict) else {}
    thresholds = (report.get("thresholds")
                  if isinstance(report.get("thresholds"), dict) else {})
    inputs = report.get("inputs") if isinstance(report.get("inputs"), dict) else {}
    family_name = str(report.get("family_name") or "family")

    fasta_by_species: dict[str, Path] = {}
    by_species_dir = spec.path / "by_species"
    if by_species_dir.is_dir():
        for f in sorted(by_species_dir.glob("*.family.fasta")):
            fasta_by_species[f.name[: -len(".family.fasta")]] = f
    mf = spec.path / "family_members.fasta"
    members_fasta = mf if mf.is_file() else None

    return SourceRun(
        spec=spec, mode=mode, module=str(report.get("module", module)),
        method=method, report=report, members=aligned, warnings=warnings,
        tools=dict(tools or {}), params=dict(params or {}),
        thresholds=dict(thresholds or {}), inputs=dict(inputs or {}),
        family_name=family_name, fasta_by_species=fasta_by_species,
        members_fasta=members_fasta,
    )


def concat_runs(runs: list[SourceRun]) -> pd.DataFrame:
    """按列拼接所有运行（不做任何筛选/去重）。

    行序固定：按运行给出顺序、运行内按原表顺序。这样同一批输入重跑得到的
    TSV 逐字一致，便于 diff 与回归。
    """
    if not runs:
        return pd.DataFrame({c: pd.Series(dtype=str) for c in ALL_COLUMNS},
                            columns=list(ALL_COLUMNS))
    out = pd.concat([r.members[list(ALL_COLUMNS)] for r in runs],
                    ignore_index=True)
    # concat 后列类型可能变成 object，统一回字符串空值语义
    for c in ALL_COLUMNS:
        out[c] = out[c].astype(str).fillna("")
    return out[list(ALL_COLUMNS)]


__all__ = [
    "DIAG_COLUMNS", "TRACE_COLUMNS", "ALL_COLUMNS",
    "METHOD_B1", "METHOD_B2",
    "SourceSpec", "SourceRun", "detect_mode", "read_run", "concat_runs",
]
