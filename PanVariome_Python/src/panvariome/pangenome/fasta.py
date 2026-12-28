"""蛋白 FASTA 读写与输入校验。

R 源：`R/og_family.R`（`.og_fa_read` / `og_fasta_subset` / `og_fasta_is_protein` /
`og_family_validate_ref`）、`R/og_validate.R`（`og_validate_fasta` 全族）、
`R/og_local.R`（`og_fasta_ids`）。逐条照搬口径，注释写明「为什么」。

这一层存在的三个理由（都是 R 版实测出来的，不是防御性编程）：

1. **header 粘连**：多个 FASTA 用 `cat` 拼接时上游文件末尾缺换行，下一条的 `>`
   会粘到上一条序列尾部。`diamond makedb` 会停在那里静默卡死（CPU 0%、`.dmnd`
   恒 0 字节、不报错不退出）。⇒ 必须**硬拒绝**。
2. **非标准字符**：数字/空格/竖线混进序列区，通常是同一个粘连问题的表征。
   结构性字符拒绝；`X/B/Z/U/O/J` 这类模糊残基只计数 + 提示。
3. **规模上限**：把机器能力边界变成产品边界，超限直接拒绝而不是让用户等 20 分钟。

一处**刻意差异**（只影响文案、不影响判定）：错误/提示里「字符×次数」的**排列顺序**
按码位（R 的 `table()` 按 locale 排序）。字符本身、计数、是否报错完全一致。
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass, field
from pathlib import Path

# =============================================================================
# 阈值（集中定义，测试与文档都以这里为准）
# =============================================================================

#: 全对全（all_vs_all）模式的规模上限：N 个物种要跑 N×(N−1)/2 次双向比对。
OG_LIMITS: dict[str, float] = {
    "max_seqs_per_file": 5000,
    "max_total_seqs": 30000,
    "max_bytes_file": 64 * 1024**2,
    "min_species": 2,
    "max_species": 50,
    "min_seqs_per_file": 1,
    "max_name_len": 40,
}

#: 参考基因家族检索（family / R×N）模式：每个基因组只跑 2 次 blastp，不像全对全
#: 那样按 N² 展开，所以基因组文件本来就该是整个预测蛋白组（5–15 万条、几十 MB）。
#: 序列数 / 总序列数 / 单文件字节**一律不设上限**，其余保护全部保留。
OG_FAMILY_LIMITS: dict[str, float] = {
    **OG_LIMITS,
    "max_seqs_per_file": float("inf"),
    "max_total_seqs": float("inf"),
    "max_bytes_file": float("inf"),
    "min_species": 1,
}

#: 允许的氨基酸字符（含常见模糊残基与终止符）。
ALLOWED_AA = frozenset("ACDEFGHIKLMNPQRSTVWYBXZUO*-")

#: 允许但需要提示的模糊残基：不阻断计算，但会降低比对特异性。
AMBIGUOUS_AA = ("X", "B", "Z", "U", "O", "J")

#: 结构上不可能出现在序列区的字符：出现即说明 header 没有独占一行。
STRUCTURAL_CHARS = frozenset(">|<>\'\"\\ 0123456789,;:\t")

#: 保留名：与 GeneCount / 性状表的列名冲突。
RESERVED_NAMES = ("total", "orthogroup", "id")

#: 可接受的扩展名。
FASTA_EXT = (".fa", ".faa", ".fasta", ".fas", ".pep", ".fna")

#: 蛋白判定阈值（`og_fasta_is_protein`）。
PROTEIN_HEAD = 20
PROTEIN_PIECE = 2000
PROTEIN_NUCLEIC_FRAC = 0.90
PROTEIN_EXTRA_FRAC = 0.06
PROTEIN_EXTRA_AA = frozenset("EDKRFYWHMQPSLVIBZX")

#: 短序列提示阈值（aa）。
TINY_SEQ = 30

#: 模糊残基占比超过这个百分比时提示「占比偏高」。
AMBIGUOUS_WARN_PCT = 5.0


# =============================================================================
# 读 FASTA
# =============================================================================

@dataclass
class Fasta:
    """FASTA 内容（**保留重复 ID 与文件顺序**）。

    R 的 `.og_fa_read()` 返回带名字符向量，`names()` 允许重复 —— 校验层要靠
    `anyDuplicated(names(fa))` 抓「文件内 ID 重复」，所以这里不能图省事用 dict。
    """

    ids: list[str] = field(default_factory=list)
    seqs: list[str] = field(default_factory=list)

    def __len__(self) -> int:
        return len(self.ids)

    def __bool__(self) -> bool:
        return bool(self.ids)

    def items(self):
        return zip(self.ids, self.seqs)

    def get(self, seq_id: str, default: str = "") -> str:
        """按 ID 取序列；重复 ID 取**第一个**（与 `fa[["id"]]` 一致）。"""
        try:
            return self.seqs[self.ids.index(seq_id)]
        except ValueError:
            return default

    def as_dict(self) -> dict[str, str]:
        """转 dict（重复 ID 会被后者覆盖，仅在已知无重复时使用）。"""
        return dict(self.items())


def _split_lines(text: str) -> list[str]:
    lines = [ln.rstrip("\r") for ln in text.split("\n")]
    if lines and lines[-1] == "":
        lines.pop()
    return lines


def read_fasta(path: str | Path) -> Fasta:
    """读 FASTA 为 (ID, 序列) 序列（`R/og_family.R::.og_fa_read`）。

    ID 取 header 第一个空白前的 token；序列内换行拼接成一条；文件不存在或没有
    任何 `>` 行都返回空 Fasta（R 版同样静默返回空，由调用方判空）。
    """
    p = Path(str(path))
    if not p.is_file():
        return Fasta()
    try:
        if p.suffix.lower() == ".gz":
            import gzip
            with gzip.open(p, "rt", encoding="utf-8", errors="replace") as fh:
                text = fh.read()
        else:
            text = p.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return Fasta()
    lines = _split_lines(text)
    heads = [i for i, ln in enumerate(lines) if ln.startswith(">")]
    if not heads:
        return Fasta()
    ids: list[str] = []
    seqs: list[str] = []
    for k, h in enumerate(heads):
        header = lines[h][1:].lstrip()
        parts = header.split()
        ids.append(parts[0] if parts else "")
        end = heads[k + 1] - 1 if k + 1 < len(heads) else len(lines) - 1
        seqs.append("".join(lines[h + 1:end + 1]) if end >= h + 1 else "")
    return Fasta(ids, seqs)


def fasta_ids(path: str | Path) -> list[str]:
    """只取 header 里的基因 ID（`R/og_local.R::og_fasta_ids`），保持文件顺序。"""
    p = Path(str(path))
    if not p.is_file():
        return []
    out: list[str] = []
    try:
        with p.open("r", encoding="utf-8", errors="replace", newline="") as fh:
            for ln in fh:
                ln = ln.rstrip("\r\n")
                if not ln.startswith(">"):
                    continue
                header = ln[1:].lstrip()
                parts = header.split()
                if parts and parts[0]:
                    out.append(parts[0])
    except OSError:
        return []
    return out


def write_subset(path: str | Path, ids, out_path: str | Path) -> dict[str, object]:
    """抽出指定 ID 另写一份 FASTA（`og_fasta_subset`），每行 60 aa。

    返回 `{ok, n_written, n_missing}`；`n_missing` 是「请求了但文件里没有」的个数。
    输出顺序跟随**请求顺序**（R 的 `intersect(ids, names(fa))` 亦然）。
    """
    wanted = [str(v) for v in ids]
    fa = read_fasta(path)
    present = set(fa.ids)
    hit = [g for g in dict.fromkeys(wanted) if g in present]
    out = Path(str(out_path))
    out.parent.mkdir(parents=True, exist_ok=True)
    if not hit:
        out.write_text("", encoding="utf-8")
        return {"ok": True, "n_written": 0, "n_missing": len(wanted)}
    chunks: list[str] = []
    for g in hit:
        s = fa.get(g)
        pieces = [s[i:i + 60] for i in range(0, len(s), 60)] if s else [""]
        chunks.append(f">{g}\n" + "\n".join(pieces) + "\n")
    out.write_text("".join(chunks), encoding="utf-8")
    return {"ok": True, "n_written": len(hit),
            "n_missing": len([g for g in wanted if g not in present])}


def is_protein(path: str | Path, n_head: int = PROTEIN_HEAD) -> dict[str, object]:
    """判定一份 FASTA 是不是蛋白（`og_fasta_is_protein`）。

    依据：`A/C/G/T/N/U` 占比 > 90% 且几乎不出现其它氨基酸字母 → 判为核酸。
    取**前 n_head 条序列的前 2000 个字符**做样本（不是全文），与 R 版一致。
    """
    fa = read_fasta(path)
    if not len(fa):
        return {"ok": True, "nucleic": False, "checked": 0}
    s = "".join(seq[:PROTEIN_PIECE] for seq in fa.seqs[:n_head]).upper()
    if not s:
        return {"ok": True, "nucleic": False, "checked": 0}
    n = len(s)
    frac = sum(1 for c in s if c in "ACGTNU") / n
    extra = sum(1 for c in s if c in PROTEIN_EXTRA_AA) / n
    return {"ok": True,
            "nucleic": frac > PROTEIN_NUCLEIC_FRAC and extra < PROTEIN_EXTRA_FRAC,
            "checked": n, "frac": frac}


def validate_ref(path: str | Path | None, label: str = "参考蛋白文件") -> dict[str, object]:
    """校验参考基因家族蛋白 FASTA（`og_family_validate_ref`，提交前调用）。

    首版只收蛋白：正向比对是 blastp，喂核酸会静默给出空结果，所以必须拦下。
    返回 `{ok, errors, warnings, n_seq, ids, nucleic, path}`。
    """
    if path is None or not str(path).strip() or not Path(str(path)).is_file():
        return {"ok": False,
                "errors": ["请先选择参考基因家族的蛋白 FASTA 文件（单选）"],
                "warnings": [], "n_seq": 0, "ids": [], "nucleic": False, "path": ""}
    path = str(path)
    fa = read_fasta(path)
    if not len(fa):
        return {"ok": False,
                "errors": [f"{label}里没有读到任何以 '>' 开头的序列；请确认是 FASTA 格式"],
                "warnings": [], "n_seq": 0, "ids": [], "nucleic": False, "path": path}

    errs: list[str] = []
    warns: list[str] = []
    seen: set[str] = set()
    dups: list[str] = []
    for i in fa.ids:
        if i in seen and i not in dups:
            dups.append(i)
        seen.add(i)
    if dups:
        errs.append(f"{label}里有重复的序列 ID：" + ", ".join(dups[:5])
                    + (" …" if len(dups) > 5 else ""))

    blank = sum(1 for s in fa.seqs if not s)
    if blank:
        warns.append(f"{label} 里有 {blank} 条空序列，比对时会被忽略。")

    prot = is_protein(path)
    if prot["nucleic"]:
        pct = 100 * float(prot.get("frac") or 0.0)
        errs.append(f"{label}看起来是核酸序列（A/C/G/T/N/U 占比 {pct:.0f}%）。"
                    "本功能只接受预测蛋白 FASTA；请先做基因预测并翻译成蛋白。")
    if not errs:
        warns.append(f"{label}：{len(fa)} 条参考蛋白序列，ID 唯一。")

    return {"ok": not errs, "errors": errs, "warnings": warns, "n_seq": len(fa),
            "ids": list(fa.ids), "nucleic": bool(prot["nucleic"]), "path": path}


# =============================================================================
# 物种名
# =============================================================================

def _is_name(s: str) -> bool:
    return bool(s) and all(c.isascii() and (c.isalnum() or c in "._-") for c in s)


def check_species_name(x: object,
                       max_len: int = int(OG_LIMITS["max_name_len"])) -> dict[str, object]:
    """校验并规范化物种名（`og_check_species_name`）：字母/数字/点/下划线/连字符，≤40 字符。"""
    raw = "" if x is None else str(x).strip()
    err = ""
    if not raw:
        err = "物种名为空"
    elif len(raw) > max_len:
        err = f"物种名过长（{len(raw)} 字符，上限 {max_len}）"
    elif not _is_name(raw):
        err = "物种名只能包含字母、数字、点、下划线、连字符（不能有空格或中文）"
    elif raw.lower() in RESERVED_NAMES:
        err = f'"{raw}" 是系统保留列名，不能用作物种名'
    return {"ok": not err, "name": raw, "errors": [] if not err else [err]}


def species_from_filename(path: str | Path) -> str:
    """从文件名推断物种名（`og_species_from_filename`）：去压缩扩展名再删最后一个扩展名。"""
    b = Path(str(path)).name
    low = b.lower()
    for suf in (".gz", ".bz2", ".xz"):
        if low.endswith(suf):
            b = b[: -len(suf)]
            break
    i = b.rfind(".")
    if i > 0:
        tail = b[i + 1:]
        if tail and all(c.isascii() and c.isalnum() for c in tail):
            b = b[:i]
    return b


# =============================================================================
# 单个 FASTA 的深度扫描
# =============================================================================

def _char_table(lines: list[str]) -> dict[str, int]:
    tab: dict[str, int] = {}
    for ln in lines:
        for c in ln.upper():
            tab[c] = tab.get(c, 0) + 1
    return tab


def _fmt_chars(tab: dict[str, int], keys: list[str]) -> str:
    """`paste(sprintf("%s×%d", ...), collapse=" ")`；keys 已按码位排好序。"""
    return " ".join(f"{k}×{tab[k]}" for k in keys)


def _mb(n: float, digits: int) -> str:
    """`round(n / 1024^2, digits)` 的显示形式（R 的 round 是银行家舍入，Python 同为银行家）。"""
    v = round(n / 1024**2, digits)
    return str(int(v)) if digits == 0 else f"{v:g}"


def _num(v: float) -> str:
    return str(int(v)) if float(v).is_integer() else f"{v:g}"


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def validate_fasta(path: str | Path, species: str | None = None,
                   limits: dict[str, float] | None = None,
                   compute_hash: bool = True) -> dict[str, object]:
    """扫描一个 FASTA 文件（`og_validate_fasta`）。

    返回 `{ok, errors, warnings, info}`；`info` 与 R 版字段一一对应。
    错误**全部扫完再一次性报**，不在第一个错误处中断（这样用户一轮就能改完）。
    """
    lim = OG_LIMITS if limits is None else limits
    errors: list[str] = []
    warnings: list[str] = []
    p = Path(str(path))
    info: dict[str, object] = {
        "file": p.name, "path": str(path), "species": species,
        "bytes": None, "sha256": None,
        "n_seq": 0, "n_dup": 0, "n_empty_seq": 0,
        "len_min": None, "len_mean": None, "len_max": None,
        "bad_chars": {}, "n_bad": 0, "amb_chars": {},
        "glued": False, "glued_at": [],
        "ok": False,
    }

    def done() -> dict[str, object]:
        info["ok"] = not errors
        return {"ok": not errors, "errors": errors, "warnings": warnings, "info": info}

    # -- 1. 存在性与基本属性 --------------------------------------------------
    if not p.is_file():
        errors.append(f"文件不存在：{p.name}")
        return done()
    size = p.stat().st_size
    info["bytes"] = float(size)

    ext = p.suffix[1:].lower() if p.suffix else ""
    if ext and f".{ext}" not in FASTA_EXT:
        errors.append(f"扩展名 .{ext} 不被识别（接受 {' / '.join(FASTA_EXT)}）")
    if size == 0:
        errors.append(f"空文件：{p.name}")
        return done()
    if size > lim["max_bytes_file"]:
        errors.append(f"文件过大：{_mb(size, 1)} MB，上限 {_mb(lim['max_bytes_file'], 0)} MB")

    # -- 2. 读入 ---------------------------------------------------------------
    try:
        text = p.read_text(encoding="utf-8", errors="strict")
    except (OSError, UnicodeDecodeError):
        try:
            text = p.read_bytes().decode("utf-8", errors="replace")
        except OSError:
            errors.append(f"无法读取文件内容：{p.name}")
            return done()
    lines = _split_lines(text)
    if not lines:
        errors.append(f"无法读取文件内容：{p.name}")
        return done()

    # -- 3. 粘连检测（最关键的一条）-------------------------------------------
    # 判定：全文 ">" 的出现次数 > 行首为 ">" 的行数 ⇒ 有 ">" 粘在序列尾部。
    hdr_row = [ln.startswith(">") for ln in lines]
    n_hdr = sum(hdr_row)
    gt_count = [ln.count(">") for ln in lines]
    n_gt = sum(gt_count)

    if n_gt > n_hdr:
        info["glued"] = True
        glued_lines = [k + 1 for k, g in enumerate(gt_count) if g > 0 and not hdr_row[k]]
        info["glued_at"] = glued_lines[:20]
        errors.append(
            "FASTA 格式错误：第 " + "/".join(str(v) for v in glued_lines[:5])
            + f' 行出现未独占一行的 ">"（共 {n_gt - n_hdr} 处）。'
              "通常是用 cat 拼接多个文件时上游文件末尾缺换行符，"
              "header 粘到了上一条序列尾部。diamond 建库会因此静默卡死，必须先修复。")

    if n_hdr == 0:
        errors.append('不是 FASTA：没有任何以 ">" 开头的行')
        return done()
    if not hdr_row[0]:
        errors.append('不是合法的 FASTA：第 1 行不是以 ">" 开头的序列名（实际为 "'
                      f'{lines[0][:40]}"）')

    # -- 4. 解析 ID 与序列 -----------------------------------------------------
    ids: list[str | None] = []
    for k, ln in enumerate(lines):
        if not hdr_row[k]:
            continue
        parts = ln[1:].lstrip().split()
        ids.append(parts[0] if parts else None)

    blank_ids = [k + 1 for k, v in enumerate(ids) if v is None]
    if blank_ids:
        errors.append(f"有 {len(blank_ids)} 条序列名为空（第 "
                      + "/".join(str(v) for v in blank_ids[:5]) + " 行）")

    seen: set[str] = set()
    dup_ids: list[str] = []
    n_dup = 0
    for v in ids:
        if v is None:
            continue
        if v in seen:
            n_dup += 1
            if v not in dup_ids:
                dup_ids.append(v)
        else:
            seen.add(v)
    info["n_dup"] = n_dup
    if n_dup:
        errors.append(f"文件内序列 ID 重复：{len(dup_ids)} 个（如 "
                      + ", ".join(dup_ids[:3]) + "）。"
                      "OrthoFinder 会把它当成不同基因，导致拷贝数虚高。")

    n_seq = len(ids)
    info["n_seq"] = n_seq

    # -- 5. 字符集与长度 -------------------------------------------------------
    seq_lines = [ln for k, ln in enumerate(lines) if not hdr_row[k]]
    tab = _char_table(seq_lines)
    if tab:
        total_chars = sum(tab.values())
        order = sorted(tab)          # R 按 locale 排序；这里按码位（刻意差异）

        amb = [c for c in order if c in AMBIGUOUS_AA]
        if amb:
            amb_chars = {c: tab[c] for c in amb}
            info["amb_chars"] = amb_chars
            n_amb = sum(amb_chars.values())
            pct = n_amb / total_chars * 100
            msg = (f"序列含模糊残基：{_fmt_chars(tab, amb)}（共 {n_amb} 个，"
                   f"占 {pct:.2f}%），会降低比对特异性。")
            warnings.append(msg + "占比偏高，建议确认序列来源。"
                            if pct > AMBIGUOUS_WARN_PCT else msg)

        bad = [c for c in order if c not in ALLOWED_AA]
        if bad:
            bad_chars = {c: tab[c] for c in bad}
            info["bad_chars"] = bad_chars
            info["n_bad"] = sum(bad_chars.values())
            structural = [c for c in bad if c in STRUCTURAL_CHARS]
            if structural:
                errors.append(f"序列区出现非法字符：{_fmt_chars(tab, structural)}。"
                              "这说明 header 或注释混进了序列行。")
            other = [c for c in bad if c not in STRUCTURAL_CHARS]
            if other:
                warnings.append(f"序列区有非标准字符：{_fmt_chars(tab, other)}，"
                                "计算前会被剔除。")

    # 长度统计：按 header 分段。**必须按序列补齐 0** —— 只有 header 没有残基的
    # 序列不会出现在分组里，不补就会漏计（实测过：`>e1` 紧跟 `>e2` 的情况）。
    len_by_seq = [0] * n_seq
    seg = 0
    for k, ln in enumerate(lines):
        if hdr_row[k]:
            seg += 1
        elif 1 <= seg <= n_seq:
            len_by_seq[seg - 1] += len(ln)
    if len_by_seq:
        info["len_min"] = min(len_by_seq)
        info["len_max"] = max(len_by_seq)
        info["len_mean"] = sum(len_by_seq) / len(len_by_seq)
        n_empty = sum(1 for v in len_by_seq if v == 0)
        info["n_empty_seq"] = n_empty
        if n_empty:
            warnings.append(f"有 {n_empty} 条序列长度为空（只有 header 没有残基），将被忽略。")
        tiny = sum(1 for v in len_by_seq if 0 < v < TINY_SEQ)
        if tiny:
            warnings.append(f"有 {tiny} 条序列短于 {TINY_SEQ} aa，很难产生有意义的比对。")

    # -- 6. 规模 ---------------------------------------------------------------
    if n_seq < lim["min_seqs_per_file"]:
        errors.append("文件内没有有效序列")
    elif n_seq > lim["max_seqs_per_file"]:
        errors.append(f"序列数过多：{n_seq} 条，单文件上限 "
                      f"{_num(lim['max_seqs_per_file'])} 条。请只上传目标基因家族的序列。")

    # -- 7. 哈希 ---------------------------------------------------------------
    if compute_hash:
        info["sha256"] = _sha256(p)

    return done()


# =============================================================================
# 整批校验
# =============================================================================

def validate_inputs(files, species=None, threads=2, limits=None, max_threads=None,
                    estimate: bool = True) -> dict[str, object]:
    """校验一次任务的完整输入（`og_validate_inputs`）。

    `species` 里的空串表示「从文件名推断」。逐文件全扫完再一次性报，不中途退出。
    """
    lim = OG_LIMITS if limits is None else limits
    errors: list[str] = []
    warnings: list[str] = []

    files = [str(f) for f in files]
    if not files:
        return {"ok": False, "errors": ["没有选择任何 FASTA 文件"], "warnings": warnings,
                "items": [], "totals": None, "species": [], "threads": threads}

    n = len(files)
    sp_in = [""] * n if species is None else [("" if s is None else str(s)) for s in species]
    sp_in = (sp_in + [""] * n)[:n]

    if n < lim["min_species"]:
        errors.append(f"至少需要 {_num(lim['min_species'])} 个物种的 FASTA（当前 {n} 个）。"
                      "单物种无法做泛基因组比较。")
    if n > lim["max_species"]:
        errors.append(f"物种数过多：{n}，上限 {_num(lim['max_species'])}")

    items: list[dict[str, object]] = []
    for i in range(n):
        sp = sp_in[i]
        inferred = not sp
        if inferred:
            sp = species_from_filename(files[i])
        chk = check_species_name(sp)
        res = validate_fasta(files[i], species=str(chk["name"]), limits=lim)
        if not chk["ok"]:
            res["errors"] = list(res["errors"]) + [                    # type: ignore[arg-type]
                "物种名无效：" + "；".join(chk["errors"])                  # type: ignore[arg-type]
                + ("（由文件名推断）" if inferred else "")]
            res["ok"] = False
        inf = res["info"]
        assert isinstance(inf, dict)
        inf["species_final"] = chk["name"]
        inf["species_inferred"] = inferred
        items.append(res)
        errors.extend(res["errors"])                                   # type: ignore[arg-type]
        warnings.extend(res["warnings"])                               # type: ignore[arg-type]

    final_names = []
    for it in items:
        inf = it["info"]
        assert isinstance(inf, dict)
        final_names.append(str(inf.get("species_final") or ""))

    low = [v.lower() for v in final_names]
    dups: list[str] = []
    for k, v in enumerate(low):
        if v in low[:k] and final_names[k] not in dups:
            dups.append(final_names[k])
    if dups:
        pairs = []
        for d in dups:
            hit = [k for k, v in enumerate(low) if v == d.lower()]
            pairs.append(f'"{d}"（' + " 与 ".join(Path(files[k]).name for k in hit) + "）")
        errors.append("物种名重复：" + "；".join(pairs) + "。每个物种只能有一个 FASTA。")

    def _info_num(it: dict[str, object], key: str) -> float:
        inf = it["info"]
        assert isinstance(inf, dict)
        v = inf.get(key)
        return 0.0 if v is None else float(v)                          # type: ignore[arg-type]

    n_total = sum(int(_info_num(it, "n_seq")) for it in items)
    bytes_total = sum(_info_num(it, "bytes") for it in items)
    if n_total > lim["max_total_seqs"]:
        errors.append(f"序列总数过多：{n_total} 条，单任务上限 "
                      f"{_num(lim['max_total_seqs'])} 条。")

    if threads is not None:
        if int(threads) < 1:
            errors.append("线程数必须 ≥ 1")
        elif max_threads is not None and int(threads) > int(max_threads):
            errors.append(f"线程数超过服务器核数（{max_threads}）")

    mins = [int(v) for v in (_info_num(it, "len_min") for it in items) if v > 0]
    maxs = [int(v) for v in (_info_num(it, "len_max") for it in items) if v > 0]
    totals = {"n_files": n, "n_seq": n_total, "bytes": bytes_total,
              "len_min": min(mins) if mins else None,
              "len_max": max(maxs) if maxs else None}

    # 规模提示（不阻断）。family 模式传 estimate=False：那是全对全的外推，
    # 对几万到几十万条的全蛋白组会给出荒谬的小时级数字。
    if estimate and n_total > 0 and not errors:
        est = estimate_seconds(n_total, n)
        if est is not None:
            warnings.append(f"预计计算耗时约 {est}（按 894 条 / 32 秒实测线性外推，仅供参考）")

    return {"ok": not errors, "errors": errors, "warnings": warnings, "items": items,
            "totals": totals, "species": final_names, "threads": threads}


def estimate_seconds(n_seq: float, n_species: int) -> str | None:
    """按实测点（894 条 / 3 物种 / 2 线程 → 32 s）做粗略外推（`.og_estimate_seconds`）。"""
    if n_seq is None or n_seq <= 0:
        return None
    base = 32 * (n_seq / 894) ** 1.05 * max(1.0, (n_species / 3) ** 0.5)
    secs = max(5.0, base)
    if secs < 90:
        return f"{round(secs)} 秒"
    return f"{secs / 60:.1f} 分钟"


# =============================================================================
# 报告
# =============================================================================

def validate_report(res: dict[str, object]) -> str:
    """生成可上屏的纯文本报告（`og_validate_report`）。"""
    out: list[str] = []
    errors = list(res.get("errors") or [])
    warnings = list(res.get("warnings") or [])
    if errors:
        out.append("【阻断问题】")
        out.extend(f"  · {e}" for e in errors)
    if warnings:
        if out:
            out.append("")
        out.append("【提示】")
        out.extend(f"  · {w}" for w in warnings)
    if not errors:
        out.append("")
        out.append(f"输入检查通过（有 {len(warnings)} 条提示，不影响计算）。" if warnings
                   else "输入检查通过。")
    return "\n".join(out)


def input_manifest(res: dict[str, object]):
    """输入清单（`og_input_manifest`，写进 `params.json`）。"""
    import pandas as pd

    rows = []
    for it in (res.get("items") or []):
        inf = it["info"]                        # type: ignore[index]
        assert isinstance(inf, dict)
        mean = inf.get("len_mean")
        rows.append({
            "species": inf.get("species_final") or "",
            "file": inf.get("file"),
            "bytes": inf.get("bytes"),
            "n_seq": inf.get("n_seq"),
            "len_min": inf.get("len_min"),
            "len_mean": None if mean is None else round(float(mean), 1),   # type: ignore[arg-type]
            "len_max": inf.get("len_max"),
            "sha256": inf.get("sha256"),
        })
    return pd.DataFrame(rows)


__all__ = [
    "OG_LIMITS", "OG_FAMILY_LIMITS", "ALLOWED_AA", "AMBIGUOUS_AA", "STRUCTURAL_CHARS",
    "RESERVED_NAMES", "FASTA_EXT", "Fasta",
    "read_fasta", "fasta_ids", "write_subset", "is_protein", "validate_ref",
    "check_species_name", "species_from_filename", "validate_fasta", "validate_inputs",
    "estimate_seconds", "validate_report", "input_manifest",
]
