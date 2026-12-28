"""MCScanX 共线性扫描：可执行文件探测与 runner。

命令口径（见 MCScanX 自带 help）::

    MCScanX [-k MATCH_SCORE] [-g GAP_PENALTY] [-s MATCH_SIZE] [-e E_VALUE]
            [-m MAX_GAPS] [-w OVERLAP_WINDOW] [-a] [-b 0|1|2] <prefix>

输入是两个**同前缀**的文件：``<prefix>.gff``（4 列：``chr  gene  start  end``，
按染色体分组且组内坐标升序）与 ``<prefix>.blast``（12 列制表符 BLAST 表，
基因名与 gff 同一命名空间）。输出 ``<prefix>.collinearity`` 与 ``<prefix>.tandem``。

两个实测坑，都在下面写死并加了测试：

1. **选项必须放在 prefix 之前。** 写成 ``MCScanX syn -s 3`` 时 MCScanX 不报错，
   但 ``-s 3`` 被静默忽略，``.collinearity`` 头里仍是默认的 ``MATCH_SIZE: 5``。
   因此 `run_mcscanx` 统一拼成 ``[exe, *flags, prefix]``，并且跑完**从文件头
   回读实际生效参数**，与请求值核对（`McscanxRun.param_warnings`）。
2. **MCScanX 会把 HTML 写进当前工作目录。** 这里用 `cwd=<输出目录>` 隔离，
   不污染用户的项目根目录。

MCScanX 没有 ``--version`` 也没有版本行（无参运行只打印 usage），所以
`version()` 返回 ``None`` 而不是编造一个版本号；``.collinearity`` 头里的
``# MCScanX: ...`` 注释才是可用的溯源信息（`parse_header`）。
"""

from __future__ import annotations

import re
import shutil
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Sequence

from panvariome.core import process
from panvariome.core.exceptions import ExternalToolError, ParseError, ToolNotFoundError

MCSCANX_NAMES: tuple[str, ...] = ("MCScanX", "MCScanX_h", "mcscanx")
MCSCANX_ENV: tuple[str, ...] = ("PANVAR_MCSCANX", "MCSCANX_BIN")
DEFAULT_SEARCH_DIRS: tuple[str, ...] = (
    r"C:/Program Files/TBtools/bin",
    r"D:/syri/tools/windows/mcscanx",
)

#: MCScanX 12 列 BLAST 表的最小列数（第 13 列起是可选的 qlen/slen 等）。
BLAST_MIN_COLS = 12

_HEADER_RE = re.compile(
    r"^#+\s*Alignment\s+(?P<id>\d+)\s*:\s*"
    r"(?:score=(?P<score>[-\d.eE+]+)\s*)?"
    r"(?:e_value=(?P<evalue>[-\d.eE+]+)\s*)?"
    r"(?:N=(?P<n>\d+)\s*)?"
    r"(?P<chr1>\S+?)&(?P<chr2>\S+)"
    r"(?:\s+(?P<orient>plus|minus))?\s*$",
    re.IGNORECASE,
)
_ROW_RE = re.compile(
    r"^\s*(?P<blk>\d+)\s*-\s*(?P<idx>\d+)\s*:\s*"
    r"(?P<g1>\S+)\s+(?P<g2>\S+)(?:\s+(?P<evalue>[-\d.eE+]+))?\s*$"
)
_PARAM_RE = re.compile(r"^#\s*(?P<key>[A-Z_ ]+?)\s*:\s*(?P<val>.+?)\s*$")


def _extra_dirs(extra: Sequence[Path | str] | None) -> list[Path | str]:
    dirs: list[Path | str] = list(extra or ())
    try:
        from panvariome.core import apppaths

        for d in apppaths.tools_dirs():
            dirs.extend([d, d / "mcscanx"] if "mcscanx" in d.name.lower() else [d])
    except Exception:  # noqa: BLE001
        pass
    dirs.extend(d for d in DEFAULT_SEARCH_DIRS if Path(d).is_dir())
    return dirs


def locate_mcscanx(*, required: bool = False,
                   extra: Sequence[Path | str] | None = None) -> Path | None:
    searched: list[str] = []
    for name in MCSCANX_NAMES:
        p = process.resolve_tool(
            name, env_vars=MCSCANX_ENV, extra=_extra_dirs(extra), required=False)
        if p is not None:
            return p
        searched.append(name)
    # MCScanX 在 Windows 上常带 .exe 后缀，resolve_tool 的 PATHEXT 处理不一定覆盖
    for name in MCSCANX_NAMES:
        hit = shutil.which(name + ".exe")
        if hit:
            return Path(hit)
    if required:
        raise ToolNotFoundError("MCScanX", searched=searched, env_vars=MCSCANX_ENV)
    return None


def locate() -> Path | None:
    return locate_mcscanx(required=False)


def version() -> str | None:
    """MCScanX 不提供版本输出；这里返回 `None`，不编造版本号。"""
    return None


def version_info(*, extra: Sequence[Path | str] | None = None) -> dict[str, str | None]:
    return {"mcscanx": None}


def status(*, extra: Sequence[Path | str] | None = None) -> dict[str, object]:
    p = locate_mcscanx(required=False, extra=extra)
    return {
        "name": "mcscanx",
        "found": p is not None,
        "path": None if p is None else str(p),
        "version": None,
        # MCScanX 无版本命令，显式说明，避免界面显示成「版本异常」
        "version_note": "MCScanX 不提供版本号",
    }


def collinearity_file(prefix: Path | str) -> Path:
    return Path(str(prefix) + ".collinearity")


def tandem_file(prefix: Path | str) -> Path:
    return Path(str(prefix) + ".tandem")


# =============================================================================
# 输入准备
# =============================================================================
def write_gff(genes: Iterable[Sequence[object]], path: Path | str) -> Path:
    """写 MCScanX 的 4 列 gff：``chr  gene  start  end``。

    **顺序有意义**：MCScanX 按行序给基因编号，不重新按坐标排序。所以这里按
    「染色体首次出现顺序 + 组内起点升序」稳定排序；同起点时保留输入顺序，
    不靠字典序乱序。
    """
    order: dict[str, int] = {}
    rows: list[tuple[int, int, int, str, str, str, str]] = []
    for i, raw in enumerate(genes):
        parts = list(raw)
        if len(parts) < 4:
            raise ParseError(f"gff 行少于 4 列：{parts}")
        chrom, gene = str(parts[0]).strip(), str(parts[1]).strip()
        try:
            start, end = int(float(parts[2])), int(float(parts[3]))
        except (TypeError, ValueError) as exc:
            raise ParseError(f"gff 坐标不是整数：{parts}") from exc
        if not chrom or not gene:
            raise ParseError(f"gff 行的染色体或基因名为空：{parts}")
        if start > end:
            start, end = end, start
        order.setdefault(chrom, len(order))
        rows.append((order[chrom], start, i, chrom, gene, str(start), str(end)))
    if not rows:
        raise ParseError("gff 为空：没有可写的基因")
    rows.sort(key=lambda r: (r[0], r[1], r[2]))
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    seen: set[str] = set()
    lines: list[str] = []
    for _o, _s, _i, chrom, gene, start, end in rows:
        # MCScanX 遇到重复基因名会算错编号，这里直接拒绝，不静默去重
        if gene in seen:
            raise ParseError(f"gff 中基因名重复：{gene}")
        seen.add(gene)
        lines.append(f"{chrom}\t{gene}\t{start}\t{end}")
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out


def read_gff_rows(path: Path | str) -> list[tuple[str, str, str, str]]:
    """读 MCScanX 4 列 gff，或从 GFF3/GTF 里抽 gene 行。

    9 列格式按特征类型过滤：优先 ``gene``，没有 gene 行时退回 ``mRNA`` /
    ``transcript``（用其 ID 作为基因名）。不猜坐标、不做父子关系推导。
    """
    p = Path(path)
    if not p.is_file():
        raise ParseError(f"gff 文件不存在：{p}")
    gff3: list[tuple[str, str, str, str]] = []
    tsv4: list[tuple[str, str, str, str]] = []
    mrna: list[tuple[str, str, str, str]] = []
    for line in p.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) == 4:
            tsv4.append((f[0].strip(), f[1].strip(), f[2].strip(), f[3].strip()))
        elif len(f) >= 9:
            feat = f[2].strip().lower()
            attrs = _attrs(f[8])
            gid = attrs.get("id") or attrs.get("gene_id") or attrs.get("name") or ""
            if not gid:
                continue
            row = (f[0].strip(), gid, f[3].strip(), f[4].strip())
            if feat == "gene":
                gff3.append(row)
            elif feat in ("mrna", "transcript"):
                mrna.append(row)
    rows = tsv4 or gff3 or mrna
    if not rows:
        raise ParseError(f"{p.name} 里找不到可用的基因行（4 列 gff 或 GFF3 gene/mRNA）")
    return rows


def _attrs(text: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for kv in text.split(";"):
        kv = kv.strip()
        if not kv:
            continue
        if "=" in kv:  # GFF3
            k, v = kv.split("=", 1)
            out.setdefault(k.strip().lower(), v.strip().strip('"'))
        elif " " in kv:  # GTF: key "value"
            k, v = kv.split(" ", 1)
            out.setdefault(k.strip().lower(), v.strip().strip('"'))
    return out


def check_blast_table(path: Path | str) -> tuple[int, int]:
    """校验 12 列制表符 BLAST 表；返回 ``(有效行数, 丢弃行数)``。

    MCScanX 对坏行是静默跳过的，最后只报「N matches imported」。这里先自己查，
    把空文件、逗号分隔、列数不足直接报出来，免得用户以为「没有共线性」。
    """
    p = Path(path)
    if not p.is_file() or not p.stat().st_size:
        raise ParseError(f"BLAST 表不存在或为空：{p}")
    good = bad = 0
    for i, line in enumerate(p.read_text(encoding="utf-8", errors="replace").splitlines()):
        if not line.strip():
            continue
        cols = line.split("\t")
        if len(cols) < BLAST_MIN_COLS:
            bad += 1
            if bad == 1:
                raise ParseError(
                    f"BLAST 表第 {i + 1} 行只有 {len(cols)} 列，需要 {BLAST_MIN_COLS} 列"
                    f"（是否用了空格而不是制表符？）：{line[:80]}")
            continue
        good += 1
    if good == 0:
        raise ParseError(f"BLAST 表没有有效数据行：{p}")
    return good, bad


# =============================================================================
# 输出解析
# =============================================================================
@dataclass
class CollinearPair:
    """共线性块内的一对锚定基因。"""

    gene_a: str
    gene_b: str
    index: int
    evalue: float | None = None


@dataclass
class CollinearBlock:
    """一个共线性块；只承载 MCScanX 自己的数值，不做打分或换算。"""

    block_id: int
    chr_a: str = ""
    chr_b: str = ""
    orientation: str = ""
    score: float | None = None
    e_value: float | None = None
    n_genes: int = 0
    pairs: list[CollinearPair] = field(default_factory=list)

    @property
    def same_chromosome(self) -> bool:
        return bool(self.chr_a) and self.chr_a == self.chr_b

    def pair_index(self, gene: str) -> int | None:
        for p in self.pairs:
            if p.gene_a == gene:
                return p.index
        return None


@dataclass
class McscanxHeader:
    """`.collinearity` 文件头：实际生效参数与统计。"""

    params: dict[str, str] = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)
    n_collinear_genes: int | None = None
    n_all_genes: int | None = None


def parse_header(path: Path | str) -> McscanxHeader:
    """读文件头的 ``# KEY: value`` 与 Statistics 段。"""
    p = Path(path)
    head = McscanxHeader()
    for line in p.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("## Alignment"):
            break
        if not line.startswith("#"):
            if line.strip():
                break
            continue
        body = line.lstrip("#").strip()
        if not body:
            continue
        if body.startswith("#"):
            body = body.lstrip("#").strip()
        m = re.match(r"Number of collinear genes:\s*([\d,]+)", body)
        if m:
            head.n_collinear_genes = int(m.group(1).replace(",", ""))
            continue
        m = re.match(r"Number of all genes:\s*([\d,]+)", body)
        if m:
            head.n_all_genes = int(m.group(1).replace(",", ""))
            continue
        if ":" in body:
            k, v = body.split(":", 1)
            key, val = k.strip(), v.strip()
            if key and val and not key.lower().startswith("parameters"):
                head.params.setdefault(key.upper().replace(" ", "_"), val)
        elif body:
            head.notes.append(body)
    return head


def parse_collinearity(path: Path | str) -> list[CollinearBlock]:
    """解析 ``.collinearity``。

    兼容两种 header 写法：``## Alignment 0: ...``（实测 2012 版）与
    ``# Alignment 0: ...``（部分移植版）。行格式为::

        0-  0:\tA1\tB1\t6e-89

    空文件或只有统计头（0 个 alignment）时返回空列表 —— 这是**真实的阴性结果**，
    不是解析失败，证据层据此写 `missing` 而不是 `not_run`。
    """
    p = Path(path)
    if not p.is_file():
        raise ParseError(f"collinearity 文件不存在：{p}")
    blocks: list[CollinearBlock] = []
    cur: CollinearBlock | None = None
    for line in p.read_text(encoding="utf-8", errors="replace").splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith("#"):
            m = _HEADER_RE.match(s)
            if m:
                cur = CollinearBlock(
                    block_id=int(m.group("id")),
                    chr_a=m.group("chr1"), chr_b=m.group("chr2"),
                    orientation=(m.group("orient") or "").lower(),
                    score=_num(m.group("score")),
                    e_value=_num(m.group("evalue")),
                    n_genes=int(m.group("n") or 0),
                )
                blocks.append(cur)
            continue
        m = _ROW_RE.match(line)
        if not m or cur is None:
            continue
        cur.pairs.append(CollinearPair(
            gene_a=m.group("g1"), gene_b=m.group("g2"),
            index=int(m.group("idx")), evalue=_num(m.group("evalue"))))
    for b in blocks:
        if not b.n_genes:
            b.n_genes = len(b.pairs)
    return blocks


def _num(raw: str | None) -> float | None:
    if raw is None or str(raw).strip() == "":
        return None
    try:
        return float(raw)
    except ValueError:
        return None


# =============================================================================
# 自比对（MCScanX 的前置输入）
# =============================================================================
def run_self_blast(
    pep: Path | str,
    out_path: Path | str,
    *,
    evalue: float = 1e-5,
    max_target_seqs: int = 25,
    max_hsps: int = 1,
    threads: int = 2,
    log_path: Path | None = None,
    timeout: float | None = None,
    extra: Sequence[Path | str] | None = None,
) -> Path:
    """蛋白组自比对，输出**标准 12 列** `-outfmt 6`，供 MCScanX 直接读。

    为什么不复用 `integrations.blast.run_blastp`：那个函数的 `OUTFMT6` 是项目
    自用的 10 列（`BLAST_COLS`，没有 mismatch/gapopen/坐标），列契约写死且有下游
    依赖。MCScanX 要的是 std 12 列，两者不能混用；这里也不去给缺的列填 0 冒充，
    而是直接让 BLAST 输出真实列。

    用 `-subject` 而不是建库：自比对规模可控，省掉 makeblastdb 一步和库文件。
    """
    from panvariome.integrations import blast as blast_mod

    query = Path(pep)
    if not query.is_file() or not query.stat().st_size:
        raise ParseError(f"蛋白 FASTA 不存在或为空：{query}")
    exe = blast_mod.locate_blastp(required=True, extra=extra)
    assert exe is not None
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    cmd: list[str] = [
        str(exe), "-query", str(query), "-subject", str(query),
        "-outfmt", "6", "-evalue", f"{float(evalue):g}",
        "-max_target_seqs", str(int(max_target_seqs)),
        "-max_hsps", str(max(1, int(max_hsps))),
        "-num_threads", str(max(1, int(threads))),
        "-out", str(out),
    ]
    res = process.run(cmd, timeout=timeout or process.DEFAULT_TIMEOUT,
                      log_path=log_path, check=False)
    if not res.ok:
        raise ExternalToolError("blastp 自比对失败", cmd=res.cmd,
                                returncode=res.returncode,
                                stderr_tail=res.stderr_tail)
    check_blast_table(out)
    return out


# =============================================================================
# 运行
# =============================================================================
@dataclass
class McscanxRun:
    """一次成功运行的摘要；参数以 MCScanX 回读的实际值为准。"""

    prefix: Path
    collinearity: Path
    tandem: Path | None
    blocks: list[CollinearBlock]
    header: McscanxHeader
    seconds: float
    returncode: int
    log_path: Path | None
    params: dict[str, object]
    param_warnings: list[str] = field(default_factory=list)


def build_command(
    exe: Path | str,
    prefix: Path | str,
    *,
    match_score: int = 50,
    gap_penalty: int = -1,
    match_size: int = 5,
    e_value: float = 1e-5,
    max_gaps: int = 25,
    overlap_window: int = 5,
    pairwise_only: bool = True,
) -> list[str]:
    """拼命令行：**选项一律在 prefix 之前**（放后面会被静默忽略）。"""
    cmd: list[str] = [str(exe),
                      "-k", str(int(match_score)),
                      "-g", str(int(gap_penalty)),
                      "-s", str(int(match_size)),
                      "-e", f"{float(e_value):g}",
                      "-m", str(int(max_gaps)),
                      "-w", str(int(overlap_window))]
    if pairwise_only:
        cmd.append("-a")
    cmd.append(str(prefix))
    return cmd


def _check_params(requested: dict[str, object], header: McscanxHeader) -> list[str]:
    """核对「请求值」与「MCScanX 文件头里的实际值」；不一致就告警，不改写。"""
    alias = {"match_score": "MATCH_SCORE", "gap_penalty": "GAP_PENALTY",
             "match_size": "MATCH_SIZE", "e_value": "E_VALUE",
             "max_gaps": "MAX_GAPS", "overlap_window": "OVERLAP_WINDOW"}
    warnings: list[str] = []
    for key, header_key in alias.items():
        if header_key not in header.params:
            continue
        want = float(str(requested[key]))
        got = _num(header.params[header_key])
        if got is None:
            continue
        if abs(want - got) > 1e-9:
            warnings.append(
                f"MCScanX 实际使用 {header_key}={got:g}，与请求的 {want:g} 不一致"
                "（选项必须放在 prefix 之前）")
    return warnings


def run_mcscanx(
    gff: Path | str,
    blast: Path | str,
    out_dir: Path | str,
    *,
    name: str = "mcscanx",
    match_score: int = 50,
    gap_penalty: int = -1,
    match_size: int = 5,
    e_value: float = 1e-5,
    max_gaps: int = 25,
    overlap_window: int = 5,
    timeout: float | None = None,
    extra: Sequence[Path | str] | None = None,
) -> McscanxRun:
    """跑 MCScanX 并解析 ``.collinearity``。

    `gff` 可以是 MCScanX 4 列格式，也可以直接给 GFF3（自动抽 gene 行）；
    两文件会被复制成 ``<out_dir>/<name>.gff`` / ``<name>.blast`` —— MCScanX 只认
    同前缀的两个文件。
    """
    src_gff, src_blast = Path(gff), Path(blast)
    if not src_gff.is_file():
        raise ParseError(f"gff 不存在：{src_gff}")
    check_blast_table(src_blast)
    rows = read_gff_rows(src_gff)

    # 必须用绝对路径：MCScanX 用 cwd 解析相对前缀，`cwd=out` + 相对前缀会拼成
    # `out/out/prefix`，然后报 "Can't open ... No such file or directory"。
    out = Path(out_dir).resolve()
    out.mkdir(parents=True, exist_ok=True)
    prefix = out / name
    write_gff(rows, str(prefix) + ".gff")
    shutil.copyfile(src_blast, str(prefix) + ".blast")

    exe = locate_mcscanx(required=True, extra=extra)
    assert exe is not None
    # Windows 实测：exe 在 D:、cwd 在 C: 时 MCScanX 写 .collinearity 会
    # Permission denied（与路径权限无关）。把 exe 复制到输出目录再执行，
    # 保证 exe 与 cwd 同盘。
    local_exe = Path(exe)
    target_exe = out / f".{name}.tool{exe.suffix}"
    if Path(exe).is_file() and Path(exe).resolve() != target_exe.resolve():
        shutil.copy2(exe, target_exe)
        local_exe = target_exe
    requested = {
        "match_score": match_score, "gap_penalty": gap_penalty,
        "match_size": match_size, "e_value": e_value,
        "max_gaps": max_gaps, "overlap_window": overlap_window,
    }
    cmd = build_command(local_exe, prefix, **requested)  # type: ignore[arg-type]
    log_path = out / f"{name}.log"
    res = process.run(cmd, timeout=timeout or process.DEFAULT_TIMEOUT,
                      cwd=out, log_path=log_path, check=False)
    if not res.ok:
        raise ExternalToolError("MCScanX 运行失败", cmd=res.cmd,
                                returncode=res.returncode,
                                stderr_tail=res.stderr_tail)
    col = collinearity_file(prefix)
    if not col.is_file():
        raise ExternalToolError("MCScanX 返回 0 但没有写出 .collinearity",
                                cmd=res.cmd, returncode=res.returncode,
                                stderr_tail=res.stderr_tail)
    blocks = parse_collinearity(col)
    header = parse_header(col)
    # 实测坑三：gff 名与 prefix 不一致（或格式 MCScanX 读不懂）时它不报错，
    # 只在文件头写 `Number of all genes: 0`，然后静默输出 0 个块。这里必须拦下，
    # 否则用户会以为「跑过了、没有共线性」，把配置错误当成阴性结果。
    if header.n_all_genes == 0:
        raise ParseError(
            f"MCScanX 没有读到任何基因（{col.name} 头部 all genes = 0）："
            "检查 gff 是否按 `<prefix>.gff` 命名、是否为 4 列 tab 格式")
    warnings = _check_params(requested, header)
    params: dict[str, object] = {
        "program": Path(exe).name,
        "local_exe": str(local_exe),
        "gff": str(prefix) + ".gff",
        "blast": str(prefix) + ".blast",
        **requested,
        "pairwise_only": True,
    }
    if header.params:
        params["effective"] = dict(header.params)
    tan = tandem_file(prefix)
    return McscanxRun(
        prefix=prefix, collinearity=col, tandem=tan if tan.is_file() else None,
        blocks=blocks, header=header, seconds=res.seconds,
        returncode=res.returncode, log_path=log_path, params=params,
        param_warnings=warnings,
    )


__all__ = [
    "MCSCANX_NAMES", "MCSCANX_ENV", "DEFAULT_SEARCH_DIRS", "BLAST_MIN_COLS",
    "locate_mcscanx", "locate", "version", "version_info", "status",
    "collinearity_file", "tandem_file", "write_gff", "read_gff_rows",
    "check_blast_table", "CollinearBlock", "CollinearPair", "McscanxHeader",
    "McscanxRun", "parse_collinearity", "parse_header", "build_command",
    "run_mcscanx", "run_self_blast",
]
