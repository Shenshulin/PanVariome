"""Module B Phase 7 的流程编排。

```
clean ─┬─ family-sequence (B1)┬─→ summarize ─┬─ 5 类交付物
       └─ family-pfam (B2) ───┘              ├─ og_input/（OG 统一接口）
                                             └─ homology_summary.{json,html}
```

`homology/workflow.py` 会 re-export 这里的 `SummaryConfig` / `run_summary`，
使「workflow.py 串联所有 stage」这一任务书要求保持单点入口。
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from ...logging import get_logger
from .aggregate import Bundle, Deliverables, build_bundle, write_deliverables
from .og_bridge import OgInput, build_og_input, write_og_input
from .readers import SourceSpec, read_run
from .report import HTML_NAME, JSON_NAME, build_report, write_report

log = get_logger(__name__)


@dataclass(slots=True)
class SummaryConfig:
    """`homology summarize` 的全部输入。"""

    runs: list[SourceSpec]
    out_dir: Path
    family_name: str | None = None


@dataclass(slots=True)
class SummaryOutput:
    ok: bool = False
    error: str = ""
    out_dir: Path | None = None
    files: dict[str, Path] = field(default_factory=dict)
    report: dict[str, object] = field(default_factory=dict)
    stats: dict[str, object] = field(default_factory=dict)
    bundle: Bundle | None = None
    deliverables: Deliverables | None = None
    og_input: OgInput | None = None


def run_summary(cfg: SummaryConfig) -> SummaryOutput:
    out = SummaryOutput(out_dir=cfg.out_dir)
    cfg.out_dir.mkdir(parents=True, exist_ok=True)

    runs = [read_run(s) for s in cfg.runs]
    log.info("读取 %d 次运行：%s", len(runs),
             "、".join(f"{r.spec.name}({r.mode})" for r in runs))
    bundle = build_bundle(runs, family_name=cfg.family_name)
    out.bundle = bundle

    d = write_deliverables(bundle, cfg.out_dir)
    out.deliverables = d

    og = build_og_input(bundle, d)
    og_files = write_og_input(og, cfg.out_dir / "og_input")
    out.og_input = og

    rep = build_report(bundle, d, og, cfg.out_dir)
    jp, hp = write_report(rep, cfg.out_dir)

    files = dict(d.files)
    files.update({f"og_input:{k}": v for k, v in og_files.items()})
    files["report_json"] = jp
    files["report_html"] = hp
    out.files = files
    out.report = rep
    out.stats = dict(rep.get("totals") or {})
    out.ok = True
    log.info("汇总完成：%d 行 → %s", len(bundle.table), cfg.out_dir)
    return out


__all__ = [
    "SummaryConfig", "SummaryOutput", "run_summary",
    "SourceSpec", "JSON_NAME", "HTML_NAME",
]
