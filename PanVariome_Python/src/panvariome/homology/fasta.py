"""FASTA 读取、校验与子集抽取。**不依赖任何外部工具。**

这些底层操作由 B1/B2 家族检索共用，不与任何特定工作流耦合。
"""

from __future__ import annotations

from pathlib import Path
from typing import Iterable

from panvariome.core.exceptions import PanVariomeError

#: FASTA 文件名里允许的安全字符（`pangenome.family.fa_safe` 同口径）
_SAFE = set("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789._-")


def safe_tag(text: object) -> str:
    """把任意字符串压成可用作文件名 / 库前缀的 ASCII 标签。"""
    out = "".join(c if c in _SAFE else "_" for c in str(text))
    return out.strip("._") or "x"


def header_id(line: str) -> str:
    """从 `>...` 行取 ID：`>` 之后到第一个空白之前，与 BLAST 的取法一致。"""
    return line[1:].split(None, 1)[0] if len(line) > 1 else ""


def _open_text(path: Path | str):
    import gzip

    p = Path(path)
    if p.suffix.lower() == ".gz":
        return gzip.open(p, "rt", encoding="utf-8", errors="replace")
    return p.open("r", encoding="utf-8", errors="replace")


def fasta_ids(path: Path | str, *, limit: int | None = None) -> list[str]:
    """只读 header 取 ID 列表（支持 .gz；不解析序列）。"""
    ids: list[str] = []
    with _open_text(path) as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            ids.append(header_id(line))
            if limit is not None and len(ids) >= limit:
                break
    return ids


def duplicate_ids(path: Path | str) -> dict[str, int]:
    """统计重复 ID，返回 `{ID: 次数}`（只含次数 > 1 的）。"""
    seen: dict[str, int] = {}
    with _open_text(path) as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            i = header_id(line)
            seen[i] = seen.get(i, 0) + 1
    return {k: v for k, v in seen.items() if v > 1}


def check_fasta(
    path: Path | str,
    *,
    label: str = "FASTA",
    min_records: int = 1,
    allow_duplicates: bool = False,
) -> tuple[int, dict[str, int]]:
    """预检：存在、非空、有 header、记录数够、ID 不重复。

    Parameters
    ----------
    min_records
        最少记录数。家族检索的**参考集**要求 >= 1，但真实分析里一两条序列
        建出来的家族没有意义，调用方可以传 2 或更多。
    allow_duplicates
        默认 `False`。BLAST 库里同名记录会让 `sseqid` 指向两条不同的序列，
        判定层无法回答「这个基因的最佳到底是哪一条」。改名等于伪造 ID 映射
        （任务书第九节第 7 条），所以只能在入口拒绝。

    Returns
    -------
    `(记录数, {重复 ID: 次数})`

    Raises
    ------
    PanVariomeError
        文件不存在 / 为空 / 记录数不足 / 存在重复 ID（且未允许）。
    """
    p = Path(path)
    if not p.is_file():
        raise PanVariomeError(f"{label} 不存在：{p}")
    if p.stat().st_size == 0:
        raise PanVariomeError(f"{label} 是空文件：{p}")

    ids = fasta_ids(p)
    if not ids:
        raise PanVariomeError(
            f"{label} 里没有任何以 '>' 开头的记录：{p}（是不是传了注释文件？）")
    if len(ids) < min_records:
        raise PanVariomeError(
            f"{label} 只有 {len(ids)} 条记录，至少要 {min_records} 条：{p}")

    seen: dict[str, int] = {}
    for i in ids:
        seen[i] = seen.get(i, 0) + 1
    dup = {k: v for k, v in seen.items() if v > 1}
    if dup and not allow_duplicates:
        preview = "、".join(f"{k}×{v}" for k, v in sorted(dup.items())[:5])
        raise PanVariomeError(
            f"{label} 存在 {len(dup)} 个重复 ID（共 {sum(dup.values())} 条记录），"
            f"无法用于比对：BLAST 会把这些记录当成同一个名字，判定结果不可信。\n"
            f"  前几个：{preview}\n"
            f"  处理方式：先跑 `panvariome homology clean` 得到每基因一条的蛋白组，"
            f"或自行去重。本程序不会自动改名（那会破坏原始 ID 映射）。"
        )
    return len(ids), dup


def subset_fasta(src: Path, ids: Iterable[str], dst: Path) -> tuple[int, int]:
    """从 `src` 中抽出 `ids` 列出的记录写到 `dst`，返回 `(请求数, 写出数)`。

    流式一遍读写，不先建全量 dict —— 目标蛋白组十万条时，为了取几千条而
    全量解析（含序列拼接）是白花钱。

    写出的比请求的少说明 ID 在源文件里不存在。**不在这里抛错**：正常情况下
    不该发生（ID 都来自同一次读表），但真假判断留给调用方，因为它知道
    这批 ID 是从哪来的。
    """
    want = {str(i) for i in ids}
    dst = Path(dst)
    dst.parent.mkdir(parents=True, exist_ok=True)
    n_out = 0
    with open(src, "r", encoding="utf-8", errors="replace") as fin, \
            open(dst, "w", encoding="utf-8", newline="\n") as fout:
        keep = False
        for line in fin:
            if line.startswith(">"):
                keep = header_id(line) in want
                if keep:
                    n_out += 1
                    fout.write(line if line.endswith("\n") else line + "\n")
                continue
            if keep:
                fout.write(line if line.endswith("\n") else line + "\n")
    return len(want), n_out


def copy_records(src: Path, dst: Path, *, width: int = 60) -> int:
    """把 `src` 原样规范写出一份（序列按 `width` 折行）。返回记录数。

    `width <= 0` 不折行。用于「少量结果需要独立成文件」的场景：直接复制
    原文最省事，但原始文件可能一条序列一行（几十万字符），有些工具读起来
    会卡；重排一次更稳妥。
    """
    n = 0
    dst = Path(dst)
    dst.parent.mkdir(parents=True, exist_ok=True)
    with open(src, "r", encoding="utf-8", errors="replace") as fin, \
            open(dst, "w", encoding="utf-8", newline="\n") as fout:
        seq: list[str] = []
        header: str | None = None

        def flush() -> None:
            if header is None:
                return
            fout.write(header.rstrip("\r\n") + "\n")
            s = "".join(seq)
            if width > 0:
                for i in range(0, len(s), width):
                    fout.write(s[i:i + width] + "\n")
            elif s:
                fout.write(s + "\n")

        for line in fin:
            if line.startswith(">"):
                flush()
                header = line
                seq = []
                n += 1
            elif header is not None:
                seq.append(line.strip())
        flush()
    return n


def write_records(
    dst: Path,
    records: Iterable[tuple[str, str]],
    *,
    width: int = 60,
) -> int:
    """写出 `(header, sequence)` 记录，返回条数。header 不带 `>`。"""
    dst = Path(dst)
    dst.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with open(dst, "w", encoding="utf-8", newline="\n") as fout:
        for header, seq in records:
            fout.write(f">{header.rstrip()}\n")
            if width > 0:
                for i in range(0, len(seq), width):
                    fout.write(seq[i:i + width] + "\n")
            elif seq:
                fout.write(seq + "\n")
            n += 1
    return n


__all__ = [
    "safe_tag", "header_id", "fasta_ids", "duplicate_ids", "check_fasta",
    "subset_fasta", "copy_records", "write_records",
]
