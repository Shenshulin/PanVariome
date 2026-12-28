"""B2 的显著性 / 完整度分级。

两件事必须分开
--------------
「这个命中显不显著」和「这个命中覆盖了多少模型」是两个正交的问题：

- **显著性**：由 E-value（或模型自带的 GA 阈值）回答。问的是「像不像」。
- **完整度**：由 HMM coverage 回答。问的是「像了多少」。

把两者合成一个分数是常见做法，但后果是：一个只命中激酶域 C 端一半的蛋白，
和一个全长激酶的分数可能差不多，报告里再也分不开。这里保持两列独立，分级
只是把两者交叉后的名字：

| | coverage 达标 | coverage 不足 |
|---|---|---|
| **显著** | `high_confidence` | `partial_domain` |
| **不显著** | `low_confidence` | `low_confidence` |

`low_confidence` 不丢弃
-----------------------
HMMER 报告阈值故意放到 `-E 10`（R 版同口径），目的是把弱命中留在表里供人工
判读。直接丢掉会让用户以为「没有别的可能」。它们在结果里带
`evidence_level=low_confidence`，下游按需过滤。

GA 模式为什么不能再用 E-value 判显著
------------------------------------
Pfam 的 GA 是模型作者人工审校过的纳入阈值，`--cut_ga` 之后 HMMER **只报告**
score ≥ GA 的命中。此时再套一层 `E-value ≤ 1e-5`，等于用一个更随意的标准
否掉一个更权威的标准 —— 会出现「HMMER 说收录了，我们说它不显著」的自相矛盾。

所以 `classify(ga_applied=True)` 时，显著性判据由 GA 接管（HMMER 已裁决），
本层只保留 coverage 判据。这不是放宽，是把判据交给更可信的一方。
"""

from __future__ import annotations

from dataclasses import dataclass

import pandas as pd

from panvariome.core.exceptions import PanVariomeError

#: 三个证据等级（与 R 的 `evidence_level` 同词，便于对照）
LEVEL_HIGH = "high_confidence"
LEVEL_PARTIAL = "partial_domain"
LEVEL_LOW = "low_confidence"
LEVELS: tuple[str, ...] = (LEVEL_HIGH, LEVEL_PARTIAL, LEVEL_LOW)

#: 写进结果表的口径说明（R 的 `interpretation` 同义）
INTERPRETATION = (
    "high_confidence = 显著且模型覆盖度达标；"
    "partial_domain = 显著但只覆盖部分模型；"
    "low_confidence = 未达显著阈值，仅供参考。"
    "证据等级不等于功能已验证。"
)

#: GA 策略
GA_AUTO = "auto"        # 模型全带 GA 才用 --cut_ga，否则退回 E-value
GA_REQUIRE = "require"  # 必须用 GA，模型缺 GA 直接报错
GA_IGNORE = "ignore"    # 强制用 E-value / bitscore 阈值
GA_POLICIES: tuple[str, ...] = (GA_AUTO, GA_REQUIRE, GA_IGNORE)


@dataclass(slots=True)
class PfamParams:
    """B2 的全部可调参数，**每一项都进报告**（任务书第九节第 8 条）。"""

    # --- 显著性判据（GA 模式下由 HMMER 接管，这里仍记录以便复现）---------
    full_evalue: float = 1e-5
    dom_evalue: float = 1e-5
    #: Partial-domain 的 domain 显著性；`None` = 与 `dom_evalue` 相同
    partial_dom_evalue: float | None = None
    min_bit_score: float | None = None
    min_dom_bit_score: float | None = None

    # --- 完整度判据 ------------------------------------------------------
    #: High-confidence 需要的 HMM 覆盖度（并集），0..1
    min_hmm_coverage: float = 0.70
    #: 可选的蛋白覆盖度下限，0..1；0 = 不启用
    min_protein_coverage: float = 0.0

    # --- HMMER 报告阈值（故意放宽，保留 low_confidence）-------------------
    report_evalue: float = 10.0
    report_dom_evalue: float = 10.0

    # --- 运行参数 --------------------------------------------------------
    threads: int = 2
    timeout: float | None = None
    ga_policy: str = GA_AUTO

    # --- 元信息（不参与计算）---------------------------------------------
    family_name: str = "pfam_family"

    def __post_init__(self) -> None:
        self.validate()

    def validate(self) -> None:
        def need_pos(name: str, v: float) -> None:
            if not isinstance(v, (int, float)) or v != v or v <= 0:
                raise PanVariomeError(f"{name} 必须是正的数值（当前 {v!r}）")

        need_pos("full_evalue", self.full_evalue)
        need_pos("dom_evalue", self.dom_evalue)
        need_pos("report_evalue", self.report_evalue)
        need_pos("report_dom_evalue", self.report_dom_evalue)
        if self.partial_dom_evalue is None:
            self.partial_dom_evalue = self.dom_evalue
        need_pos("partial_dom_evalue", self.partial_dom_evalue)

        for name, v in (("min_hmm_coverage", self.min_hmm_coverage),
                        ("min_protein_coverage", self.min_protein_coverage)):
            if not isinstance(v, (int, float)) or not (0.0 <= float(v) <= 1.0):
                raise PanVariomeError(f"{name} 必须在 [0, 1]（当前 {v!r}）")

        for name, v in (("min_bit_score", self.min_bit_score),
                        ("min_dom_bit_score", self.min_dom_bit_score)):
            if v is not None and not isinstance(v, (int, float)):
                raise PanVariomeError(f"{name} 必须是数值或 None（当前 {v!r}）")

        if not isinstance(self.threads, int) or not (1 <= self.threads <= 64):
            raise PanVariomeError(f"threads 必须是 1..64 的整数（当前 {self.threads!r}）")
        if self.ga_policy not in GA_POLICIES:
            raise PanVariomeError(
                f"ga_policy 只能是 {' / '.join(GA_POLICIES)}（当前 {self.ga_policy!r}）")

    @property
    def evalue_enabled(self) -> bool:
        return True

    def as_dict(self) -> dict[str, object]:
        """报告用。阈值带 `enabled` 与中文口径，读者能看出「设过」还是「没设」。"""
        return {
            "family_name": self.family_name,
            "gate": {
                "full_evalue": {"value": self.full_evalue, "kind": "序列级 E-value 上限"},
                "dom_evalue": {"value": self.dom_evalue, "kind": "domain i-Evalue 上限"},
                "partial_dom_evalue": {"value": self.partial_dom_evalue,
                                       "kind": "partial_domain 的 domain 显著性"},
                "min_bit_score": {"value": self.min_bit_score,
                                  "enabled": self.min_bit_score is not None,
                                  "kind": "序列级 bit score 下限"},
                "min_dom_bit_score": {"value": self.min_dom_bit_score,
                                      "enabled": self.min_dom_bit_score is not None,
                                      "kind": "domain bit score 下限"},
            },
            "coverage": {
                "min_hmm_coverage": {"value": self.min_hmm_coverage,
                                     "kind": "HMM 覆盖度（domain 并集 / 模型长度）"},
                "min_protein_coverage": {"value": self.min_protein_coverage,
                                         "enabled": self.min_protein_coverage > 0,
                                         "kind": "蛋白覆盖度（domain 并集 / 蛋白长度）"},
            },
            "hmmer_report": {
                "report_evalue": self.report_evalue,
                "report_dom_evalue": self.report_dom_evalue,
                "note": "故意放宽，用于保留 low_confidence 供人工判读",
            },
            "ga_policy": self.ga_policy,
            "threads": self.threads,
            "timeout": self.timeout,
        }


def _num(df: pd.DataFrame, col: str, default: float) -> pd.Series:
    if col not in df.columns:
        return pd.Series(default, index=df.index, dtype="float64")
    return pd.to_numeric(df[col], errors="coerce").fillna(default)


def classify(
    seq_hits: pd.DataFrame,
    p: PfamParams,
    *,
    ga_applied: bool = False,
) -> pd.DataFrame:
    """给序列级命中加 `significant` / `evidence_level` / `interpretation`。

    `ga_applied=True` 时显著性命中由 HMMER 的 GA 裁决，本层不再看 E-value，
    只保留 coverage 与用户显式给出的 bitscore 下限（见模块文档）。
    """
    out = seq_hits.copy()
    if len(out) == 0:
        out["significant"] = pd.Series(dtype=bool)
        out["evidence_level"] = pd.Series(dtype=object)
        out["interpretation"] = pd.Series(dtype=object)
        return out

    full_e = _num(out, "full_evalue", float("inf"))
    dom_e = _num(out, "best_dom_evalue", float("inf"))
    prot_cov = _num(out, "protein_coverage", 0.0)
    hmm_cov = _num(out, "hmm_coverage", 0.0)
    n_dom = _num(out, "n_domains", 0.0)

    if ga_applied:
        # GA 已经裁决了显著性；这里只叠加用户显式要求的覆盖度/分值门槛
        sig = prot_cov >= p.min_protein_coverage
        if p.min_bit_score is not None:
            sig &= _num(out, "full_score", float("-inf")) >= p.min_bit_score
        if p.min_dom_bit_score is not None:
            sig &= _num(out, "max_domain_bit_score", float("-inf")) >= p.min_dom_bit_score
    else:
        sig = ((full_e <= p.full_evalue)
               & (dom_e <= p.dom_evalue)
               & (hmm_cov > 0)          # 见模块文档：R 里这条件是恒真的占位
               & (prot_cov >= p.min_protein_coverage))
        if p.min_bit_score is not None:
            sig &= _num(out, "full_score", float("-inf")) >= p.min_bit_score
        if p.min_dom_bit_score is not None:
            sig &= _num(out, "max_domain_bit_score", float("-inf")) >= p.min_dom_bit_score

    # partial_domain 还要求「至少一个 domain 本身显著」，否则只是弱命中被
    # 序列级 E-value 抬上去的假象
    dom_sig = (dom_e <= float(p.partial_dom_evalue or p.dom_evalue)) & (n_dom >= 1)
    cov_ok = hmm_cov >= p.min_hmm_coverage

    level = pd.Series(LEVEL_LOW, index=out.index, dtype=object)
    level = level.mask(sig & ~cov_ok & dom_sig, LEVEL_PARTIAL)
    level = level.mask(sig & cov_ok, LEVEL_HIGH)

    out["significant"] = sig.astype(bool)
    out["evidence_level"] = level
    out["interpretation"] = INTERPRETATION
    return out


def level_counts(df: pd.DataFrame) -> dict[str, int]:
    """各级别的行数（报告用，零命中时三项都出现，不省略）。"""
    if len(df) == 0 or "evidence_level" not in df.columns:
        return {lv: 0 for lv in LEVELS}
    vc = df["evidence_level"].value_counts()
    return {lv: int(vc.get(lv, 0)) for lv in LEVELS}


def filter_level(df: pd.DataFrame, minimum: str) -> pd.DataFrame:
    """按最低证据等级过滤（`high_confidence` 最严）。"""
    order = {LEVEL_HIGH: 2, LEVEL_PARTIAL: 1, LEVEL_LOW: 0}
    if minimum not in order:
        raise PanVariomeError(
            f"未知的证据等级 {minimum!r}，可选：{' / '.join(LEVELS)}")
    if len(df) == 0:
        return df
    keep = df["evidence_level"].map(order).fillna(0) >= order[minimum]
    return df.loc[keep].reset_index(drop=True)


__all__ = [
    "LEVEL_HIGH", "LEVEL_PARTIAL", "LEVEL_LOW", "LEVELS", "INTERPRETATION",
    "GA_AUTO", "GA_REQUIRE", "GA_IGNORE", "GA_POLICIES",
    "PfamParams", "classify", "level_counts", "filter_level",
]
