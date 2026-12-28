"""GFF3 / GTF 解析：建立 Gene → Transcript → CDS/exon 的父子关系。

为什么不复用 `sv/gff.py::read_gff`
-----------------------------------
`read_gff` 服务于「SV 压在哪个区域」的判定，源码注释写明「不区分转录本」——
它把 CDS/UTR 拍平成 `(chr, start, end)` 三列，丢掉 Parent 关系。而「每个基因只保留
最长蛋白转录本」这件事，前提就是知道**哪个 CDS 属于哪个转录本**。所以这里另写一套。

解析策略
--------
**一遍扫描、顺序无关**。真实注释里 mRNA 出现在其 gene 之前、CDS 出现在 mRNA 之前
都合法。因此：

* `gene` / `mRNA` 行当场建对象；
* `CDS` / `exon` 行不要求父对象已存在，先累加到 `accum[parent_id]`；
* 扫描结束后统一把累加结果贴回转录本，此时谁先谁后已无影响。

这样避免了「读两遍」（真实注释有 140 万行，读两遍的代价没必要付）。

告警口径（任务书第九节第 10 条：不允许静默匹配）
------------------------------------------------
| code | 含义 |
|---|---|
| `bad_coordinate` | 坐标不是整数，或 start > end —— 该行跳过 |
| `missing_id` | gene/mRNA 行没有可用 ID —— 无法索引，跳过并告警 |
| `duplicate_gene_id` | 同一 gene ID 出现多次 —— 后出现的合并进已有记录，不覆盖 |
| `duplicate_transcript_id` | 同一 transcript ID 出现多次 —— 同上 |
| `orphan_transcript` | mRNA 的 Parent 指向不存在的 gene —— 建占位基因并告警 |
| `orphan_feature` | CDS/exon 的 Parent 指向不存在的转录本 —— 不丢弃，单独记账 |
| `transcript_no_cds` | 转录本有 mRNA 行但没有任何 CDS —— 后续会因长度 0 落选 |
| `multi_parent` | 一个 CDS/exon 声明了多个 Parent —— 逐父累加，并告警 |

Phase 2 追加（只增不改）
------------------------
* GFF 第 2 列 `source` 此前读出来后直接丢弃，现在写入 `Gene.source` /
  `Transcript.source`，并在 `GffIndex.source_values` 汇总；**只用于 provenance，
  不参与任何判定**。
* CDS 的精确坐标段写入 `Transcript.cds_segments`（此前的 `n_cds`/`cds_len`
  只有计数）。统一注释模型靠它还原 CDS 层级；既有计数语义不变。

格式兼容
--------
GFF3 属性是 `ID=x;Parent=y`；GTF 是 `gene_id "x"; transcript_id "y";`。真实项目里
两者混用很常见（EVM/AUGUSTUS 输出偶尔带 GTF 风格），所以 `parse_attributes()`
两种都认，`GffIndex.fmt` 记录主格式。
"""

from __future__ import annotations

import gzip

import re
from pathlib import Path
from typing import Iterator
from urllib.parse import unquote

from ..models import Gene, GffIndex, IssueLog, Transcript

#: 当作「基因」的 feature 名（小写比较）
GENE_FEATS: frozenset[str] = frozenset({"gene", "ncrna_gene", "pseudogene"})

#: 当作「转录本」的 feature 名（小写比较）
TRANSCRIPT_FEATS: frozenset[str] = frozenset({
    "mrna", "transcript", "ncrna", "trna", "rrna", "snrna", "snorna", "mirna",
    "lncrna", "pseudogenic_transcript", "primary_transcript",
})

#: 参与长度统计的 feature（小写）
CDS_FEATS: frozenset[str] = frozenset({"cds"})
EXON_FEATS: frozenset[str] = frozenset({"exon"})

#: GTF 风格的属性（`key "value";`），用于判定格式
_GTF_ATTR = re.compile(r'^\s*([A-Za-z_][A-Za-z0-9_.]*)\s+"([^"]*)"')


# =============================================================================
# 属性解析
# =============================================================================


def parse_attributes(attr: str) -> dict[str, str]:
    """解析 GFF3 或 GTF 的属性列，返回 `{key: value}`。

    两种风格自动识别：出现 `=` 的段落按 GFF3 解析，出现 `"` 的按 GTF 解析。
    同一个字符串里两种写法混着也能处理（真实文件里确实有这种脏数据）。

    GFF3 的 `%XX` 转义会解码（`ID=gene%3A001` → `gene:001`）—— NCBI 导出的注释
    普遍这么写，不解码就和 FASTA 里的 ID 对不上。
    """
    out: dict[str, str] = {}
    if not attr:
        return out
    text = attr.strip()
    if not text or text == ".":
        return out

    if "=" in text:
        for part in text.split(";"):
            part = part.strip()
            if not part or "=" not in part:
                continue
            k, _, v = part.partition("=")
            k = k.strip()
            if not k:
                continue
            # 同名键重复出现时按 GFF3 规范用逗号合并
            v = unquote(v.strip())
            if k in out:
                merged = {x for x in out[k].split(",")} | {x for x in v.split(",")}
                out[k] = ",".join(sorted(merged))
            else:
                out[k] = v
        if out:
            return out

    # GTF：`gene_id "x"; transcript_id "y";`
    for part in text.split(";"):
        m = _GTF_ATTR.match(part)
        if m:
            out.setdefault(m.group(1), m.group(2))
    return out


def _pick_id(attrs: dict[str, str], *keys: str) -> str:
    """按优先级取第一个非空 ID。"""
    for k in keys:
        v = attrs.get(k, "").strip()
        if v:
            return v
    return ""


def _split_parents(v: str) -> list[str]:
    """`Parent=a,b` → `["a", "b"]`（GFF3 允许多父，用逗号分隔）。"""
    return [x.strip() for x in v.split(",") if x.strip()]


# =============================================================================
# 主解析
# =============================================================================


def read_gff3(path: str | Path) -> GffIndex:
    """解析 GFF3/GTF，返回 `GffIndex`。

    **不抛异常**：文件不存在时返回空索引并在 `issues` 里记 `file_missing`，
    与项目其它读文件函数（`read_gff` / `read_fasta`）的取向一致——调用方先看
    `len(idx)` 与 `idx.issues`，再决定是报错还是降级。

    参数
    ----
    path : 注释文件路径
    """
    p = Path(str(path))
    idx = GffIndex(path=str(p))
    issues = idx.issues

    if not p.is_file():
        issues.add("file_missing", f"注释文件不存在：{p}", str(p))
        return idx

    feature_counts: dict[str, int] = {}
    #: parent_id -> [n_cds, cds_len, n_exon, 首行号, CDS 坐标段列表]
    accum: dict[str, list] = {}
    #: 还没有 mRNA 行的 gene（等待 mRNA 的 Parent 补齐）
    pending_parent: list[tuple[str, str, int]] = []
    fmt_votes = {"gff3": 0, "gtf": 0}
    #: GFF 第 2 列 source 的取值集合（只记录，不参与判定）
    source_seen: set[str] = set()

    opener = (gzip.open(p, "rt", encoding="utf-8", errors="replace")
              if p.suffix.lower() == ".gz"
              else p.open("r", encoding="utf-8", errors="replace"))
    with opener as fh:
        for line_no, line in enumerate(fh, start=1):
            if not line or line[0] == "#":
                idx.n_comment += 1
                continue
            line = line.rstrip("\r\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 9:
                # 列数不足：真实文件里偶见（制表符被编辑器换成空格），跳过但记账
                issues.add("bad_column_count", "列数不足 9 列，已跳过", f"{p.name}:{line_no}")
                continue

            chrom, source, feat, s, e, _score, strand, _frame, attr = parts[:9]
            source = source.strip()
            if source and source != ".":
                source_seen.add(source)
            key = feat.lower()
            feature_counts[key] = feature_counts.get(key, 0) + 1
            idx.n_rows += 1

            if "=" in attr:
                fmt_votes["gff3"] += 1
            elif '"' in attr:
                fmt_votes["gtf"] += 1

            # --- gene -----------------------------------------------------
            if key in GENE_FEATS:
                attrs = parse_attributes(attr)
                gid = _pick_id(attrs, "ID", "gene_id", "Name", "gene")
                if not gid:
                    issues.add("missing_id", "gene 行没有可用 ID", f"{p.name}:{line_no}")
                    continue
                try:
                    start, end = int(s), int(e)
                except ValueError:
                    issues.add("bad_coordinate", f"坐标不是整数：{s!r}/{e!r}",
                               f"{p.name}:{line_no}")
                    continue
                if start > end:
                    issues.add("bad_coordinate", f"start({start}) > end({end})",
                               f"{p.name}:{line_no}")
                    continue
                cur = idx.genes.get(gid)
                if cur is None:
                    idx.genes[gid] = Gene(
                        gene_id=gid, chr=chrom, start=start, end=end,
                        strand=_norm_strand(strand), feature=feat, line_no=line_no,
                        source=source)
                    idx.order.append(gid)
                else:
                    issues.add("duplicate_gene_id", f"gene ID 重复出现：{gid}",
                               f"{p.name}:{line_no}")
                    # 合并坐标：取并集，不覆盖首次出现的值
                    cur.start = min(cur.start, start)
                    cur.end = max(cur.end, end)
                    if cur.strand is None:
                        cur.strand = _norm_strand(strand)
                continue

            # --- mRNA / transcript ----------------------------------------
            if key in TRANSCRIPT_FEATS:
                attrs = parse_attributes(attr)
                tid = _pick_id(attrs, "ID", "transcript_id", "Name")
                if not tid:
                    issues.add("missing_id", "转录本行没有可用 ID", f"{p.name}:{line_no}")
                    continue
                parents = _split_parents(_pick_id(attrs, "Parent", "gene_id", "gene"))
                gid = parents[0] if parents else ""
                if len(parents) > 1:
                    issues.add("multi_parent",
                               f"转录本声明了 {len(parents)} 个 Parent，取第一个",
                               f"{p.name}:{line_no}")
                if not gid:
                    issues.add("orphan_transcript", f"转录本 {tid} 没有 Parent",
                               f"{p.name}:{line_no}")
                    gid = tid  # 自成一基因，保证不丢
                try:
                    start, end = int(s), int(e)
                except ValueError:
                    issues.add("bad_coordinate", f"坐标不是整数：{s!r}/{e!r}",
                               f"{p.name}:{line_no}")
                    continue
                if start > end:
                    issues.add("bad_coordinate", f"start({start}) > end({end})",
                               f"{p.name}:{line_no}")
                    continue

                tx = Transcript(transcript_id=tid, gene_id=gid, chr=chrom,
                                start=start, end=end,
                                strand=_norm_strand(strand), feature=feat,
                                line_no=line_no, source=source)
                gene = idx.genes.get(gid)
                if gene is None:
                    # gene 行还没出现（或根本缺失）→ 先建占位，后面对账时再判
                    gene = Gene(gene_id=gid, chr=chrom, start=start, end=end,
                                strand=_norm_strand(strand), feature="(synthetic)",
                                line_no=line_no, source=source)
                    idx.genes[gid] = gene
                    idx.order.append(gid)
                    pending_parent.append((gid, chrom, line_no))
                if tid in gene.transcripts:
                    issues.add("duplicate_transcript_id", f"转录本 ID 重复：{tid}",
                               f"{p.name}:{line_no}")
                else:
                    gene.add(tx)
                continue

            # --- CDS / exon（可能与父对象不同序，先累加） -------------------
            if key in CDS_FEATS or key in EXON_FEATS:
                attrs = parse_attributes(attr)
                parents = _split_parents(_pick_id(attrs, "Parent", "transcript_id"))
                if not parents:
                    issues.add("orphan_feature",
                               f"{feat} 行没有 Parent，无法归属",
                               f"{p.name}:{line_no}")
                    continue
                if len(parents) > 1:
                    issues.add("multi_parent",
                               f"{feat} 声明了 {len(parents)} 个 Parent，逐个累加",
                               f"{p.name}:{line_no}")
                try:
                    start, end = int(s), int(e)
                except ValueError:
                    issues.add("bad_coordinate", f"坐标不是整数：{s!r}/{e!r}",
                               f"{p.name}:{line_no}")
                    continue
                if start > end:
                    issues.add("bad_coordinate", f"start({start}) > end({end})",
                               f"{p.name}:{line_no}")
                    continue
                seg = end - start + 1
                for pid in parents:
                    slot = accum.get(pid)
                    if slot is None:
                        slot = [0, 0, 0, line_no, []]
                        accum[pid] = slot
                    if key in CDS_FEATS:
                        slot[0] += 1
                        slot[1] += seg
                        slot[4].append((chrom, start, end, _norm_strand(strand)))
                    else:
                        slot[2] += 1
                continue

            # 其它 feature（UTR / 启动子 / 五元组等）只计数，不参与结构

    # --- 把累加结果贴回转录本 ------------------------------------------------
    tx_index: dict[str, Transcript] = {}
    for gid in idx.order:
        for tx in idx.genes[gid]:
            tx_index[tx.transcript_id] = tx

    for pid, (n_cds, cds_len, n_exon, first_line, cds_segments) in accum.items():
        tx = tx_index.get(pid)
        if tx is None:
            issues.add("orphan_feature",
                       f"CDS/exon 的 Parent 找不到转录本：{pid}",
                       f"{p.name}:{first_line}")
            continue
        tx.n_cds = n_cds
        tx.cds_len = cds_len
        tx.n_exon = n_exon
        tx.cds_segments = cds_segments

    # --- 占位基因对账 -------------------------------------------------------
    for gid, _chrom, _ln in pending_parent:
        g = idx.genes.get(gid)
        if g is not None and g.feature == "(synthetic)":
            issues.add("orphan_transcript",
                       f"转录本的 Parent 基因 {gid} 在注释中不存在，已建占位基因",
                       f"{p.name}:{_ln}")

    # --- 没有 CDS 的转录本（后续会因长度 0 落选，必须让用户知道） -------------
    for gid in idx.order:
        for tx in idx.genes[gid]:
            if tx.n_cds == 0:
                issues.add("transcript_no_cds",
                           f"转录本 {tx.transcript_id} 没有任何 CDS",
                           f"{p.name}:{tx.line_no}")

    idx.feature_counts = feature_counts
    idx.fmt = "gtf" if fmt_votes["gtf"] > fmt_votes["gff3"] else "gff3"
    idx.source_values = sorted(source_seen)
    return idx


def _norm_strand(s: str) -> str | None:
    """只认 `+` / `-`，其余（`.`、`?`、空）一律 None（与 `sv/gff.py` 同口径）。"""
    s = (s or "").strip()
    return s if s in ("+", "-") else None


def iter_gene_lines(path: str | Path) -> Iterator[tuple[int, str, int, int, str | None]]:
    """极简流式迭代：只吐 `(line_no, chr, start, end, strand)` 的 gene 行。

    给「只想知道有多少基因」的快速检查用，避免为一次计数建整个索引。
    """
    p = Path(str(path))
    if not p.is_file():
        return
    opener = (gzip.open(p, "rt", encoding="utf-8", errors="replace")
              if p.suffix.lower() == ".gz"
              else p.open("r", encoding="utf-8", errors="replace"))
    with opener as fh:
        for line_no, line in enumerate(fh, start=1):
            if not line or line[0] == "#":
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 9 or parts[2].lower() not in GENE_FEATS:
                continue
            try:
                yield line_no, parts[0], int(parts[3]), int(parts[4]), _norm_strand(parts[6])
            except ValueError:
                continue


__all__ = [
    "GENE_FEATS", "TRANSCRIPT_FEATS", "CDS_FEATS", "EXON_FEATS",
    "parse_attributes", "read_gff3", "iter_gene_lines",
]
