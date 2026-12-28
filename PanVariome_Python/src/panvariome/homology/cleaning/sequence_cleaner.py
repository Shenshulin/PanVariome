"""蛋白序列清洗。

`*` 的处理是本模块唯一的实质逻辑，也是任务书反复强调的一条：

> 默认清除序列中的 `*`。清理前统计末端和内部 `*` 的数量。内部 `*` 必须单独标记
> 为异常。提供异常序列报告。**不得将内部终止符清理后直接视为正常蛋白。**

落地方式：`clean_sequence()` 返回带 `status` 的结果，`internal_stop` 的记录默认
**不进入** `cleaned_proteins.fasta`，而是进 `abnormal_sequences.tsv` 与报告。用户可以
用 `--keep-internal-stop` 强行保留，但报告里会一直标着这条序列可疑 —— 不提供
「静默洗掉当正常」的选项。

为什么不顺手做更多清理（去 X、截断到首个 `*`）
-----------------------------------------------
去 X 会改变序列长度与后续 BLAST 的 identity；截断到首个 `*` 等价于**代替用户判断**
「这个提前终止是测序错误还是真实无义突变」。两者都会让结果与原始数据对不上，
所以都不做，只统计并在报告里提示。
"""

from __future__ import annotations

from dataclasses import dataclass

from .pep_parser import ALLOWED_AA, STOP_CHAR

#: 清洗状态
STATUS_OK = "ok"
STATUS_TERMINAL_REMOVED = "terminal_stop_removed"
STATUS_INTERNAL = "internal_stop"
STATUS_EMPTY = "empty"
STATUS_EMPTY_AFTER = "empty_after_clean"

#: 状态的中文说明（报告用）
STATUS_LABEL: dict[str, str] = {
    STATUS_OK: "正常",
    STATUS_TERMINAL_REMOVED: "已去除末端终止符",
    STATUS_INTERNAL: "含内部终止符（异常）",
    STATUS_EMPTY: "序列为空",
    STATUS_EMPTY_AFTER: "清洗后为空",
}

#: 这些状态视为「可用于下游分析」
USABLE: frozenset[str] = frozenset({STATUS_OK, STATUS_TERMINAL_REMOVED})


@dataclass(slots=True)
class CleanResult:
    """单条序列的清洗结果。"""

    seq: str
    status: str
    n_terminal: int = 0
    n_internal: int = 0
    #: **非法**字符（不属于 20 标准氨基酸、也不属于 IUPAC 模糊码），如数字/标点
    unusual: str = ""
    #: **模糊码**（X/B/Z/J/O/U）—— 合法但不确定，单独统计以便报告提示
    ambiguous: str = ""

    @property
    def usable(self) -> bool:
        return self.status in USABLE

    @property
    def length(self) -> int:
        return len(self.seq)


def clean_sequence(seq: str, *, n_terminal: int | None = None,
                   n_internal: int | None = None) -> CleanResult:
    """清洗一条蛋白序列。

    `n_terminal` / `n_internal` 可由调用方传入解析阶段已算好的值，避免重复扫序列
    （`pep_parser` 已经精确统计过，两处口径必须一致，所以这里以传入值为准）。

    清洗动作**只有一件**：去掉末尾连续的 `*`。中间的 `*` 原样保留并标记异常，
    交由调用方决定是否使用。
    """
    if not seq:
        return CleanResult(seq="", status=STATUS_EMPTY)

    if n_internal is None and n_terminal is None:
        total = seq.count(STOP_CHAR)
        body = seq.rstrip(STOP_CHAR)
        n_terminal = len(seq) - len(body)
        n_internal = total - n_terminal
    else:
        n_terminal = n_terminal or 0
        n_internal = n_internal or 0

    if n_internal:
        # 内部的 `*` 留在序列里 —— 这样下游一眼能看出问题，也避免「清洗后
        # 看起来正常」的假象。status 已标记异常，是否使用由调用方决定。
        return CleanResult(seq=seq, status=STATUS_INTERNAL,
                           n_terminal=n_terminal, n_internal=n_internal,
                           **_chars(seq))

    body = seq.rstrip(STOP_CHAR)
    if not body:
        return CleanResult(seq="", status=STATUS_EMPTY_AFTER,
                           n_terminal=n_terminal, n_internal=0)
    return CleanResult(
        seq=body,
        status=STATUS_TERMINAL_REMOVED if n_terminal else STATUS_OK,
        n_terminal=n_terminal, n_internal=0,
        **_chars(body))


def _chars(seq: str) -> dict[str, str]:
    """一次扫出非法字符与模糊码（两者语义不同，报告里分列）。"""
    return {"unusual": _unusual_chars(seq), "ambiguous": _ambiguous_chars(seq)}


def _unusual_chars(seq: str) -> str:
    """**非法**字符：既不是 20 标准氨基酸，也不是 IUPAC 模糊码。

    真实蛋白组里 `X`（未知）很常见且合法，把它算成「异常字符」会让报告天天报警，
    用户很快就会忽略报警 —— 所以模糊码单独走 `_ambiguous_chars()`。
    """
    odd = {c for c in seq if c not in ALLOWED_AA and c != STOP_CHAR}
    return "".join(sorted(odd))


def _ambiguous_chars(seq: str) -> str:
    """模糊码（`X`/`B`/`Z`/`J`/`O`/`U`），合法但不确定，仅提示不处理。

    不做替换：把 `X` 改成 `A` 会凭空造出氨基酸，后续 BLAST 的 identity 就不再可信。
    """
    from .pep_parser import AMBIGUOUS_AA

    odd = {c for c in seq if c in AMBIGUOUS_AA}
    return "".join(sorted(odd))


def clean_all(records, *, keep_internal: bool = False):
    """批量清洗，返回 `(可用列表, 异常列表)`。

    参数
    ----
    records : `Iterable[Protein]`
    keep_internal : 为 True 时把 `internal_stop` 的记录也放进可用列表（报告仍标记）
    """
    ok: list[tuple[object, CleanResult]] = []
    bad: list[tuple[object, CleanResult, str]] = []
    for rec in records:
        r = clean_sequence(rec.seq, n_terminal=rec.n_terminal_stop,
                           n_internal=rec.n_internal_stop)
        if r.usable:
            ok.append((rec, r))
        elif r.status == STATUS_INTERNAL and keep_internal:
            ok.append((rec, r))
            bad.append((rec, r, "kept_by_user"))
        else:
            bad.append((rec, r, r.status))
    return ok, bad


__all__ = [
    "STATUS_OK", "STATUS_TERMINAL_REMOVED", "STATUS_INTERNAL",
    "STATUS_EMPTY", "STATUS_EMPTY_AFTER", "STATUS_LABEL", "USABLE",
    "CleanResult", "clean_sequence", "clean_all",
]
