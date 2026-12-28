"""HMM 模型文件（HMMER3/f 文本格式）的解析与校验。

为什么需要这一层
----------------
B2 与 B1 的差别不只是「换个工具」。HMM 模型自带两条信息，BLAST 参考序列没有：

1. **模型长度 `LENG`** —— domain coverage 的分母。用蛋白长度当分母会把
   「覆盖了模型 60%」算成「覆盖了模型 30%」，高置信判定直接失真。
2. **gathering threshold `GA`** —— 模型作者标定的、有生物学意义的纳入阈值。
   任务书第七节：「如果 Pfam 模型包含 gathering threshold，应支持优先使用
   模型自身的 GA 阈值。」Pfam 的 GA 是人工审校过的，比随手写 `-E 1e-5`
   更可信；能用就必须能用。

格式要点（都踩过）
------------------
- 文件由若干模型块组成，块之间用单独一行 `//` 分隔。**不按行号假设结构**，
  逐行走状态机，Pfam 全库 2 万个模型也能流式读完。
- 块内的键是 2–3 个大写字母后跟空白；序列行（`1  0.123 ...`）也含空白，
  但首 token 是数字，靠「键名白名单」而不是「看起来像键」来识别。
- `GA` 行有两个数（序列 GA、domain GA），但也见过只写一个的旧模型。少给
  一个时用同一个值，不编造第二个数。
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

#: HMMER3 文本模型的魔数。`HMMER3/b`..`HMMER3/f` 都能被 3.4 读，但只有
#: `HMMER3/f` 是本模块实际验证过的版本。
HMM_MAGIC = "HMMER3/f"

#: 只解析这几个键，其余（RF/MM/CONS/CS/MAP/DATE/CKSUM/STATS/HMM 矩阵）跳过。
#: 全解析没有意义，反而让 2 万模型的解析慢一个数量级。
_WANTED_KEYS = frozenset({"NAME", "ACC", "DESC", "LENG", "ALPH", "NSEQ", "GA"})

_NUM_RE = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")


@dataclass(frozen=True, slots=True)
class HmmModel:
    """一个模型块的头信息（不含 HMM 矩阵本身）。"""

    name: str
    length: int
    accession: str = ""
    description: str = ""
    alphabet: str = ""
    nseq: int | None = None
    #: `(序列 GA, domain GA)`；`None` 表示该模型没有 GA 行。
    ga: tuple[float, float] | None = None
    #: 文件内序号（1 起）。合并多文件后靠它 + 来源文件定位模型。
    index: int = 1

    @property
    def has_ga(self) -> bool:
        return self.ga is not None

    @property
    def seq_ga(self) -> float | None:
        return self.ga[0] if self.ga else None

    @property
    def dom_ga(self) -> float | None:
        return self.ga[1] if self.ga else None

    def as_dict(self) -> dict[str, object]:
        return {
            "name": self.name,
            "accession": self.accession,
            "description": self.description,
            "length": self.length,
            "alphabet": self.alphabet,
            "nseq": self.nseq,
            "ga": list(self.ga) if self.ga else None,
            "has_ga": self.has_ga,
            "index": self.index,
        }


@dataclass(slots=True)
class HmmParseResult:
    path: Path
    models: list[HmmModel]
    #: `//` 的个数（与 `models` 不等说明有块缺 NAME，属数据问题）
    n_blocks: int = 0
    #: 首行不是 `HMMER3/f` 时为 False（可能是二进制 .h3m 或 HMMER2）
    magic_ok: bool = False
    first_line: str = ""
    warnings: list[str] = field(default_factory=list)

    @property
    def n_models(self) -> int:
        return len(self.models)

    @property
    def names(self) -> list[str]:
        return [m.name for m in self.models]

    @property
    def lengths(self) -> dict[str, int]:
        """`{模型名: 模型长度}`，给 domain coverage 当分母用。"""
        return {m.name: m.length for m in self.models}

    @property
    def all_have_ga(self) -> bool:
        return bool(self.models) and all(m.has_ga for m in self.models)

    @property
    def ga_count(self) -> int:
        return sum(1 for m in self.models if m.has_ga)


def _parse_ga(text: str) -> tuple[float, float] | None:
    """解析 `GA 31.7 31.7;` 的值部分。

    两个数是 `(序列 GA, domain GA)`。只写一个时两者取同值 —— 这是旧模型的
    实际写法，不是我们编的第二数。一个数都没有返回 `None`（视为无 GA）。
    """
    vals: list[float] = []
    for tok in _NUM_RE.findall(text):
        try:
            vals.append(float(tok))
        except ValueError:  # pragma: no cover - 正则已排除非法形态
            continue
    if not vals:
        return None
    if len(vals) == 1:
        return (vals[0], vals[0])
    return (vals[0], vals[1])


def parse_hmm_file(path: Path | str) -> HmmParseResult:
    """流式解析一个 HMM 文件。

    不抛异常：坏文件由 `validate_hmm()` 汇总成人话错误。解析层只负责
    「能读的都读出来」，让上层决定要不要停。
    """
    p = Path(path)
    if not p.is_file():
        return HmmParseResult(path=p, models=[], first_line="",
                              warnings=[f"文件不存在：{p}"])

    models: list[HmmModel] = []
    cur: dict[str, str] = {}
    n_blocks = 0
    first_line = ""
    warnings: list[str] = []

    with open(p, "r", encoding="utf-8", errors="replace") as fh:
        for lineno, raw in enumerate(fh, 1):
            line = raw.rstrip("\r\n")
            if lineno == 1:
                first_line = line.strip()
            if line.startswith("//"):
                n_blocks += 1
                if cur:
                    model = _build(cur, len(models) + 1)
                    if model is not None:
                        models.append(model)
                    else:
                        warnings.append(
                            f"第 {lineno} 行前的模型块缺 NAME 或 LENG 非法，已跳过")
                cur = {}
                continue
            if not line or line[0] in " \t":
                # 序列/矩阵行都以空白开头，直接跳过可省掉 90% 的 split 开销
                continue
            parts = line.split(None, 1)
            if len(parts) != 2:
                continue
            key, val = parts[0], parts[1].strip()
            if key in _WANTED_KEYS:
                cur[key] = val

    # 文件末尾没写 `//`：HMMER 能容忍，我们要告警（截断的文件常这样）
    if cur:
        model = _build(cur, len(models) + 1)
        if model is not None:
            models.append(model)
        warnings.append("文件末尾缺少 '//' 结束标记（文件可能被截断）")

    names = [m.name for m in models]
    dup = sorted({n for n in names if names.count(n) > 1})
    if dup:
        warnings.append(f"模型名前 {len(dup)} 个重复：{'、'.join(dup[:5])}")

    return HmmParseResult(path=p, models=models, n_blocks=n_blocks,
                          magic_ok=first_line.startswith(HMM_MAGIC),
                          first_line=first_line, warnings=warnings)


def _build(cur: dict[str, str], index: int) -> HmmModel | None:
    name = cur.get("NAME", "").strip()
    try:
        length = int(cur.get("LENG", "").split()[0])
    except (ValueError, IndexError):
        length = 0
    if not name or length <= 0:
        return None
    nseq: int | None = None
    if "NSEQ" in cur:
        try:
            nseq = int(float(cur["NSEQ"].split()[0]))
        except (ValueError, IndexError):
            nseq = None
    ga_text = cur.get("GA", "")
    return HmmModel(
        name=name,
        length=length,
        accession=cur.get("ACC", ""),
        description=cur.get("DESC", ""),
        alphabet=cur.get("ALPH", ""),
        nseq=nseq,
        ga=_parse_ga(ga_text) if ga_text else None,
        index=index,
    )


def validate_hmm(path: Path | str, *, require_ga: bool = False) -> tuple[bool, list[str], list[str]]:
    """硬校验，返回 `(ok, errors, warnings)`。

    只拦「一定跑不对」的情况，不拦「可能不是你想要」的情况（后者进 warnings）。
    """
    p = Path(path)
    errors: list[str] = []
    if not p.is_file():
        return False, [f"[INPUT_MISSING] HMM 文件不存在：{p}"], []
    if p.stat().st_size == 0:
        return False, [f"HMM 文件为空：{p}"], []

    res = parse_hmm_file(p)
    warns = list(res.warnings)

    if not res.magic_ok:
        errors.append(
            f"{p.name} 首行不是 '{HMM_MAGIC}'（实际：{res.first_line[:60] or '(空)'}）。"
            f"二进制模型（.h3m/.h3i）或 HMMER2 格式请先用 `hmmconvert` 转成文本模型。")
    if res.n_blocks == 0:
        errors.append(f"{p.name} 里没有任何 '//' 结束标记，不是合法的 HMM 文件")
    if not res.models:
        errors.append(f"{p.name} 未解析到任何模型块（缺 NAME 或 LENG 非法）")

    for m in res.models:
        if m.alphabet and m.alphabet != "amino":
            errors.append(
                f"模型 {m.name} 的 ALPH={m.alphabet}，本模块只处理蛋白质模型")
        if m.length <= 0:
            errors.append(f"模型 {m.name} 的 LENG 非法：{m.length}")

    if require_ga:
        no_ga = [m.name for m in res.models if not m.has_ga]
        if no_ga:
            errors.append(
                f"{p.name} 有 {len(no_ga)} 个模型没有 GA 阈值"
                f"（前几个：{'、'.join(no_ga[:5])}），无法按 GA 筛选")
    elif res.models and 0 < res.ga_count < len(res.models):
        # 只有「部分有 GA」才在这里告警；「全都没有」由 decide_cut_ga 统一说明，
        # 否则同一条信息会在报告里出现两遍。
        warns.append(
            f"{p.name} 只有 {res.ga_count} / {len(res.models)} 个模型带 GA 阈值；"
            f"混合模型无法整体使用 --cut_ga（见 ga_policy）")

    return (len(errors) == 0), errors, warns


__all__ = [
    "HMM_MAGIC", "HmmModel", "HmmParseResult",
    "parse_hmm_file", "validate_hmm",
]
