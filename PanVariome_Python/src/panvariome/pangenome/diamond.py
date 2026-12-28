"""逐对 RBH 的**流程编排**（不重写比对算法）。

R 源：`R/og_local.R::og_local_rbh`。

R 版的做法是逐物种对调 `orthologr::orthologs(ortho_detection="DIAMOND_RBH")`，
由 orthologr 负责「建库 → blastp → 互为最佳命中」。Python 侧没有 orthologr 这个
依赖，也不能把 RBH 自己重写一遍（那是替换了被移植的算法本身，且无法与 R 逐值对账），
所以这里把**比对器做成注入点**：

```python
pairs = run_rbh(paths, species, runner=my_runner)   # my_runner 负责真正跑 DIAMOND
```

本模块负责的、与 R 版逐条对齐的部分：

* **物种对展开**用 `rbh.pair_index`（combn 顺序，`i<j` 只跑一次）；
* **进度 / 取消 / 日志**三个回调的时序与文案；
* **失败对单独记账**，key 是 `A × B` 而不是物种名 —— 同一 query 物种要和多个
  subject 比，用物种名当 key 会互相覆盖，失败对数被少算，全失败判定就失效；
* **全部对都失败时报错退出**，不能「成功」产出一份 0 个同源群的结果
  （DIAMOND 写不了临时目录时就是这样）。注意要能和「全部成功但确实没有同源」
  区分开：后者 `errors` 为空，是正常结果；
* 结果**去重** `unique()`。

未注入 `runner` 时**明确报错**（`RbhUnavailableError`），不返回空表假装成功。
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Protocol, Sequence

import pandas as pd

from panvariome.pangenome import rbh

#: 默认 E 值阈值（R 版 `og_local_rbh(eval = "1E-5")`）。
DEFAULT_EVALUE = "1E-5"

#: R 版支持的两种判定方式。
METHODS = ("DIAMOND_RBH", "RBH")

#: 基因对表的四列（顺序即输出列序）。
PAIR_COLUMNS = ("q_sp", "q_id", "s_sp", "s_id")


class RbhUnavailableError(RuntimeError):
    """没有可用的比对器（未注入 `runner`，或外部工具没装）。"""


class PairRunner(Protocol):
    """比对器接口：给一对 FASTA，返回带 `query_id` / `subject_id` 两列的表。"""

    def __call__(self, query_file: str, subject_file: str, *,
                 evalue: str, threads: int, method: str) -> pd.DataFrame: ...


@dataclass
class RbhResult:
    """`og_local_rbh()` 的返回结构（字段名一一对应）。"""

    ok: bool
    pairs: pd.DataFrame | None = None
    n_species_pairs: int = 0
    n_pairs: int = 0
    errors: dict[str, str] = field(default_factory=dict)
    cancelled: bool = False
    error: str | None = None


def _empty_pairs() -> pd.DataFrame:
    return pd.DataFrame({c: pd.Series(dtype=object) for c in PAIR_COLUMNS},
                        columns=list(PAIR_COLUMNS))


def run_rbh(paths: Sequence[str], species: Sequence[str], threads: int = 2,
            evalue: str = DEFAULT_EVALUE, method: str = "DIAMOND_RBH",
            runner: PairRunner | None = None,
            log: Callable[[str], None] | None = None,
            progress: Callable[[float, int, str, str], None] | None = None,
            cancel: Callable[[], bool] | None = None) -> RbhResult:
    """逐对跑 RBH，返回基因对（`og_local_rbh`）。

    `progress(done_ratio, total, phase, message)` 与 `cancel()` 的调用时序与 R 版一致：
    每对开始前先问一次 `cancel()`，再报进度。
    """
    paths = [str(p) for p in paths]
    species = [str(s) for s in species]
    if len(paths) != len(species):
        raise ValueError("paths 与 species 长度必须相同")
    n = len(species)
    if n < 2:
        return RbhResult(ok=False, error="至少需要 2 个物种")
    if method not in METHODS:
        raise ValueError(f"method 只能是 {METHODS}，收到 {method!r}")

    idx = rbh.pair_index(n)
    total = len(idx)
    say = (lambda *a: log("".join(str(v) for v in a))) if callable(log) else (lambda *a: None)

    acc: list[pd.DataFrame | None] = [None] * total
    errors: dict[str, str] = {}

    for k, row in enumerate(idx.itertuples(index=False)):
        i, j = int(row.i) - 1, int(row.j) - 1
        if callable(cancel) and cancel():
            return RbhResult(ok=False, cancelled=True, error="已取消",
                             n_species_pairs=total, n_pairs=0, errors=errors)
        if callable(progress):
            progress(k / total, total, f"{species[i]} × {species[j]}",
                     f"第 {k + 1}/{total} 对")
        say(f"[{k + 1}/{total}] {species[i]} × {species[j]}")

        label = f"{species[i]} × {species[j]}"
        try:
            if runner is None:
                raise RbhUnavailableError(
                    "未注入比对器：RBH 需要 orthologr（R）或外部 DIAMOND 驱动；"
                    "请传入 runner=callable(query_file, subject_file, ...)")
            tb = runner(paths[i], paths[j], evalue=evalue, threads=int(threads),
                        method=method)
        except Exception as exc:                       # noqa: BLE001 —— 与 R 的 tryCatch 等价
            errors[label] = str(exc) or exc.__class__.__name__
            say("  失败：", errors[label])
            continue

        if tb is None or len(tb) == 0 or tb.shape[1] < 2:
            say("  0 个基因对")
            continue
        acc[k] = pd.DataFrame({
            "q_sp": species[i],
            "q_id": tb.iloc[:, 0].astype(str),
            "s_sp": species[j],
            "s_id": tb.iloc[:, 1].astype(str),
        }, columns=list(PAIR_COLUMNS))
        say(f"  {len(acc[k])} 个基因对")

    if callable(progress):
        progress(1.0, total, "基因对汇总", "汇总")

    n_ok = sum(1 for a in acc if a is not None)
    if n_ok == 0 and len(errors) >= total:
        first = next(iter(errors.values()))
        return RbhResult(ok=False, n_species_pairs=total, n_pairs=0, errors=errors,
                         error=f"全部 {total} 对物种比对都失败了：{first}")

    frames = [a for a in acc if a is not None]
    pairs = pd.concat(frames, ignore_index=True) if frames else _empty_pairs()
    pairs = pairs.drop_duplicates(ignore_index=True)      # R 的 unique()
    return RbhResult(ok=True, pairs=pairs, n_species_pairs=total,
                     n_pairs=len(pairs), errors=errors)


__all__ = ["DEFAULT_EVALUE", "METHODS", "PAIR_COLUMNS", "RbhUnavailableError",
           "PairRunner", "RbhResult", "run_rbh"]
