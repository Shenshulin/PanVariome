"""PanHomo 项目层：统一数据模型、运行状态与项目持久化。

本包是产品化重构新增的编排基础（Phase 2）。职责边界：

* 只描述「项目里有什么、每个基因组跑到哪一步」，不调用外部工具，
  不重跑任何算法，不改动 `genome/`、`cleaning/`、`family/`。
* `MultiGenomeProject` 是项目容器；单基因组项目就是 `GenomeCollection`
  里只有一个 `GenomeInput` 的特例，**没有第二套工作流**。
* `Genome_ID` 由用户显式提供，禁止从文件名或染色体名推断。
"""

from .models import (
    ANALYSIS_MODES,
    GENOME_RUN_STATUSES,
    PROJECT_RUN_STATUSES,
    STATUS_CANCELLED,
    STATUS_FAILED,
    STATUS_PARTIAL,
    STATUS_PENDING,
    STATUS_PREPARED,
    STATUS_PREPARING,
    STATUS_READY,
    STATUS_RUNNING,
    STATUS_SUCCEEDED,
    AnalysisConfig,
    AnalysisRun,
    GenomeCollection,
    GenomeInput,
    GenomeRun,
    MultiGenomeProject,
    ReferenceDataset,
    new_run_id,
)

__all__ = [
    "ANALYSIS_MODES", "GENOME_RUN_STATUSES", "PROJECT_RUN_STATUSES",
    "STATUS_CANCELLED", "STATUS_FAILED", "STATUS_PARTIAL", "STATUS_PENDING", "STATUS_PREPARED",
    "STATUS_PREPARING", "STATUS_READY", "STATUS_RUNNING", "STATUS_SUCCEEDED",
    "AnalysisConfig", "AnalysisRun", "GenomeCollection", "GenomeInput",
    "GenomeRun", "MultiGenomeProject", "ReferenceDataset", "new_run_id",
]
