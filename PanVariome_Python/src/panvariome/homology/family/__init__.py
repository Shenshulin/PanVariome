"""Mode B · 基因家族鉴定。

两个子模式（任务书 Mode B）：

| 子模式 | 算法 | 模块 | 状态 |
|---|---|---|---|
| B1 | 参考家族蛋白 → BLASTP → 阈值筛选（保留全部候选） | `sequence_search` | 已实现 |
| B2 | Pfam HMM → `hmmsearch` → GA / domain coverage | `pfam_search` | 已实现 |

两者**不共用判定逻辑**（任务书第九节第 6 条）：B1 的证据是「序列相似」，
B2 的证据是「结构域存在」。一个蛋白可以有结构域但序列与参考家族差异很大
（B2 命中、B1 不命中），也可以序列高度相似但缺关键残基导致 HMM 不通过
（B1 命中、B2 不命中）。合并成一套阈值就是把两种证据混为一谈。

**同名符号说明**：B1 与 B2 都有 `METHOD` / `OUT_FILES` / `empty_members` /
`to_unified` / `build_summary`，语义按各自模块定义。本包只导出 B1 的同名符号
（保持既有 `from panvariome.homology.family import METHOD` 不破坏），
B2 的一律从 `family.pfam_search` 显式导入，避免「import 到另一个模式」。
"""

from . import domtblout, domain_filter, hmm_model, pfam_report, pfam_search
from .domain_filter import (
    GA_AUTO, GA_IGNORE, GA_REQUIRE, GA_POLICIES,
    LEVEL_HIGH, LEVEL_LOW, LEVEL_PARTIAL, LEVELS,
    PfamParams, classify, filter_level, level_counts,
)
from .hmm_model import HmmModel, HmmParseResult, parse_hmm_file, validate_hmm
from .pfam_search import (
    DOMAIN_COLUMNS as PFAM_DOMAIN_COLUMNS,
    PFAM_COLUMNS,
)
from .pfam_search import (
    PfamSearchConfig, PfamSearchOutput, SearchRecord, run_pfam_search,
)
from .sequence_search import (
    EXTRA_COLUMNS, FAMILY_SUMMARY_COLUMNS, HOMOLOGY_CLASS, METHOD, OUT_FILES,
    RBH_COLUMNS, UNIFIED_COLUMNS,
    FamilySearchConfig, FamilySearchOutput, FamilySearchParams, ReverseSearchParams,
    SpeciesSearch, TargetProteome, add_reference_rank, apply_rbh_status,
    apply_thresholds, build_family_summary, build_summary, classify_relation,
    dedup_pairs, deduplicate_relationships, empty_members, load_mapping,
    reverse_best_map, reverse_quality_passed, run_sequence_search,
    select_reverse_best, summarize_family_genes, summarize_family_proteins,
    summarize_family_relationships, to_unified,
)

__all__ = [
    # B1
    "UNIFIED_COLUMNS", "EXTRA_COLUMNS", "RBH_COLUMNS", "FAMILY_SUMMARY_COLUMNS",
    "METHOD", "HOMOLOGY_CLASS", "OUT_FILES",
    "FamilySearchParams", "ReverseSearchParams", "TargetProteome", "FamilySearchConfig",
    "FamilySearchOutput", "SpeciesSearch", "empty_members", "load_mapping",
    "dedup_pairs", "apply_thresholds", "add_reference_rank", "to_unified",
    "select_reverse_best", "reverse_quality_passed", "reverse_best_map",
    "classify_relation", "apply_rbh_status",
    "build_summary", "build_family_summary", "run_sequence_search",
    "summarize_family_relationships", "summarize_family_proteins",
    "summarize_family_genes", "deduplicate_relationships",
    # B2
    "pfam_search", "pfam_report", "hmm_model", "domtblout", "domain_filter",
    "PfamSearchConfig", "PfamSearchOutput", "SearchRecord", "run_pfam_search",
    "PFAM_COLUMNS", "PFAM_DOMAIN_COLUMNS", "PfamParams",
    "HmmModel", "HmmParseResult", "parse_hmm_file", "validate_hmm",
    "classify", "level_counts", "filter_level",
    "LEVEL_HIGH", "LEVEL_PARTIAL", "LEVEL_LOW", "LEVELS",
    "GA_AUTO", "GA_REQUIRE", "GA_IGNORE", "GA_POLICIES",
]
