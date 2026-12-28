"""蛋白 FASTA 解析（PEP / FAA）。

关键要求（任务书 Stage 1）
--------------------------
1. **不用 FASTA 记录顺序推断转录本关系**。这里只负责「文件里有什么」，
   任何语义判断都留给 `transcript_selector`。
2. **`*` 必须分开统计**：末端连续 `*` 是正常终止符；内部 `*` 是严重异常，
   清理后**不得**直接当正常蛋白用。两个计数在建对象时就分开存
   （`Protein.n_terminal_stop` / `n_internal_stop`）。
3. **重复 ID / 空序列 / 异常字符都要记账**，不静默丢弃。

为什么不用 `pangenome/fasta.py::read_fasta`
--------------------------------------------
那一份是给 HMMER 输入校验用的，取 header 第一个 token 后就丢掉描述，也不区分
`*` 的位置。这里要保留完整 header（下游要按 header 反查 transcript ID 的各种写法），
所以另写一份；两者读同一份文件的 ID 口径保持一致（都是「第一个空白前的 token」）。

支持的输入
----------
`.fa` / `.faa` / `.fasta` / `.pep` / `.fas`，以及它们的 `.gz` 压缩版
（真实分发的蛋白组常常是 `*.pep.gz`，不支持会逼用户先解压）。
"""

from __future__ import annotations

import gzip
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import IO

from ..models import IssueLog, PepFile, Protein

#: 标准 20 种氨基酸
STANDARD_AA: frozenset[str] = frozenset("ACDEFGHIKLMNPQRSTVWY")

#: IUPAC 模糊/特殊氨基酸（B=Asx, J=Xle, O=Pyl, U=Sec, X=任意, Z=Glx）
AMBIGUOUS_AA: frozenset[str] = frozenset("BJOUXZ")

#: 终止符（唯一被特殊对待的字符）
STOP_CHAR = "*"

#: 允许出现在序列里的字符（不含 `*`，它单独计数）
ALLOWED_AA: frozenset[str] = STANDARD_AA | AMBIGUOUS_AA

#: 去掉空白后仍不允许的字符才算「异常」；空白在拼接时直接跳过
_WHITESPACE = frozenset(" \t\v\f\r\n")

#: `str.translate` 的删除表：把允许的字符与 `*` 全部映射为 None，
#: 剩下的就是异常字符。用 C 级调用做扫描，比逐字符 Python 循环快一到两个数量级。
_KEEP_TABLE: dict[int, None] = {ord(c): None for c in (ALLOWED_AA | {STOP_CHAR})}


@dataclass(slots=True)
class PepStats:
    """一个蛋白文件的解析统计（报告直接消费）。"""

    n_records: int = 0
    n_empty: int = 0
    n_dup_ids: int = 0
    n_bad_chars: int = 0
    n_internal_stop: int = 0
    n_terminal_stop: int = 0
    n_no_header_id: int = 0
    total_residues: int = 0
    #: 异常字符 -> 出现次数（按出现次数降序，报告里展示前若干项）
    bad_char_counts: dict[str, int] = field(default_factory=dict)
    #: 含内部终止符的序列 ID（最多保留 50 条，报告列样例）
    internal_stop_ids: list[str] = field(default_factory=list)

    def as_dict(self) -> dict[str, object]:
        return {
            "n_records": self.n_records,
            "n_empty": self.n_empty,
            "n_dup_ids": self.n_dup_ids,
            "n_bad_chars": self.n_bad_chars,
            "n_internal_stop": self.n_internal_stop,
            "n_terminal_stop": self.n_terminal_stop,
            "n_no_header_id": self.n_no_header_id,
            "total_residues": self.total_residues,
            "bad_char_counts": dict(self.bad_char_counts),
            "internal_stop_ids": list(self.internal_stop_ids),
        }


def _open_text(p: Path) -> IO[str]:
    """按扩展名决定是否解压；统一 UTF-8 + 容错解码。"""
    if p.suffix.lower() == ".gz":
        return gzip.open(p, "rt", encoding="utf-8", errors="replace")
    return p.open("r", encoding="utf-8", errors="replace")


def _count_stops(seq: str) -> tuple[int, int]:
    """返回 `(末端 * 个数, 内部 * 个数)`。

    末端 = 序列末尾连续的 `*`（可以有多个，也允许没有）；其余位置的 `*` 一律算内部。
    """
    total = seq.count(STOP_CHAR)
    if total == 0:
        return 0, 0
    stripped = seq.rstrip(STOP_CHAR)
    terminal = len(seq) - len(stripped)
    return terminal, total - terminal


def read_pep(path: str | Path, *, keep_stats: bool = True) -> tuple[PepFile, PepStats]:
    """解析蛋白 FASTA，返回 `(PepFile, PepStats)`。

    **不抛异常**：文件不存在或没有记录时返回空结果 + 告警，由调用方判断。

    参数
    ----
    path : 蛋白 FASTA 路径（支持 `.gz`）
    keep_stats : 是否统计异常字符（默认 True；关掉可省一次全序列扫描，
                 仅在「只想要 ID 列表」的快速场景用）
    """
    p = Path(str(path))
    pf = PepFile(path=str(p))
    st = PepStats()
    issues = pf.issues

    if not p.is_file():
        issues.add("file_missing", f"蛋白文件不存在：{p}", str(p))
        return pf, st

    cur_id: str | None = None
    cur_desc = ""
    cur_line = 0
    chunks: list[str] = []
    # 先占位一个临时记录，避免每条序列都新建 dataclass 再替换
    pending: list[Protein] = []
    id_count: Counter[str] = Counter()

    def flush() -> None:
        nonlocal cur_id, cur_desc, cur_line, chunks
        if cur_id is None:
            return
        seq = "".join(chunks)
        terminal, internal = _count_stops(seq)
        rec = Protein(protein_id=cur_id, description=cur_desc, seq=seq,
                      line_no=cur_line, n_terminal_stop=terminal,
                      n_internal_stop=internal)
        pending.append(rec)
        id_count[cur_id] += 1
        st.n_records += 1
        st.total_residues += len(seq)
        st.n_terminal_stop += terminal
        if terminal:
            pass
        if internal:
            st.n_internal_stop += internal
            if len(st.internal_stop_ids) < 50:
                st.internal_stop_ids.append(cur_id)
            issues.add("internal_stop",
                       f"{cur_id} 含 {internal} 个内部终止符（非末端），不得当正常蛋白",
                       f"{p.name}:{cur_line}")
        if not seq:
            st.n_empty += 1
            issues.add("empty_seq", f"{cur_id} 序列为空", f"{p.name}:{cur_line}")
        if keep_stats and seq:
            bad = seq.translate(_KEEP_TABLE)
            if bad:
                st.n_bad_chars += len(bad)
                for ch, n in Counter(bad).items():
                    st.bad_char_counts[ch] = st.bad_char_counts.get(ch, 0) + n
                issues.add("bad_chars",
                           f"{cur_id} 含 {len(bad)} 个异常字符：{_fmt_chars(Counter(bad))}",
                           f"{p.name}:{cur_line}")
        cur_id = None
        cur_desc = ""
        chunks = []

    try:
        with _open_text(p) as fh:
            for line_no, raw in enumerate(fh, start=1):
                line = raw.rstrip("\r\n")
                if not line:
                    continue
                if line[0] == ">":
                    flush()
                    header = line[1:].strip()
                    if not header:
                        st.n_no_header_id += 1
                        issues.add("no_header_id", "`>` 后没有 ID", f"{p.name}:{line_no}")
                        cur_id = None
                        continue
                    # 只按空白切一次，其余原样保留为描述
                    parts = header.split(None, 1)
                    cur_id = parts[0]
                    cur_desc = parts[1] if len(parts) > 1 else ""
                    cur_line = line_no
                else:
                    if cur_id is None:
                        # 文件开头就有序列行（缺 header）
                        if not pending and line_no <= 2:
                            issues.add("no_header",
                                       "文件首行不是 `>`，可能不是 FASTA",
                                       f"{p.name}:{line_no}")
                        continue
                    # 去掉行内空白（FASTA 允许折行，也偶见带空格的脏数据）
                    chunks.append("".join(ch for ch in line if ch not in _WHITESPACE))
    except OSError as exc:
        issues.add("read_error", f"读取失败：{exc}", str(p))
        return pf, st

    flush()

    # --- 重复 ID（保留全部记录，不合并） ------------------------------------
    dups = {k: v for k, v in id_count.items() if v > 1}
    st.n_dup_ids = len(dups)
    for k, v in list(dups.items())[:50]:
        issues.add("duplicate_id", f"蛋白 ID {k} 出现 {v} 次", f"{p.name}")

    if not pending:
        issues.add("no_records", "文件里没有任何 FASTA 记录", str(p))

    pf.records = pending
    st.bad_char_counts = dict(
        sorted(st.bad_char_counts.items(), key=lambda kv: (-kv[1], kv[0])))
    return pf, st


def _fmt_chars(tab: Counter) -> str:
    """把字符计数拍成 `X×12 B×3` 形式（与 `pangenome.fasta` 的报错口径一致）。"""
    items = sorted(tab.items(), key=lambda kv: (-kv[1], kv[0]))
    return " ".join(f"{_show(ch)}×{n}" for ch, n in items[:8])


def _show(ch: str) -> str:
    """不可打印字符转成 `\\xNN`，避免报告里出现乱码。"""
    if ch.isprintable() and ch != " ":
        return ch
    return "\\x%02x" % ord(ch)


__all__ = [
    "STANDARD_AA", "AMBIGUOUS_AA", "ALLOWED_AA", "STOP_CHAR",
    "PepStats", "read_pep",
]
