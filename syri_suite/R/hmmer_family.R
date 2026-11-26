## =============================================================================
##  R/hmmer_family.R -- PanVariome HMMER 基因家族鉴定业务逻辑（阶段 E）
##
##  职责：两种独立的基因家族鉴定模式
##    模式 A "hmm"    : 用户已有 HMM 模型 + 一个或多个物种蛋白组
##    模式 B "family" : 用户提供参考家族蛋白 FASTA
##                      -> MAFFT -> Stockholm -> hmmbuild -> hmmsearch
##
##  架构约束（用户阶段 E 任务书）：
##    * 完全独立于原有 OG 分析：不引用任何 og_* / pg_* 函数，不写 rv$gc/rv$og，
##      不碰 orthologr / DIAMOND2 / GeneCount / strict·family·forward_only。
##    * 所有 HMMER / MAFFT 进程**必须**经阶段 D 的 pv_run_external() 调用，
##      不直接调 exe、不另起一套路径管理、不 Sys.which()、不依赖 PATH/WSL/Conda。
##    * 本阶段不注册任何 Shiny UI，不修改 og_module.R / ui.R。
##    * 只用 base R + R/external_tools.R；不引入 testthat / data.table 等新依赖。
##
##  科学边界（写进 METHODS，不得越界表述）：
##    High-confidence 只是「计算证据支持」，不等于功能已验证；
##    局部 HMM 命中不能据此认定蛋白属于完整基因家族。
## =============================================================================

## -- 依赖：阶段 D 的统一外部工具管理层 ---------------------------------------
.HF_MODULE_FILE <- local({
  for (i in rev(seq_len(sys.nframe()))) {
    of <- tryCatch(sys.frame(i)$ofile, error = function(e) NULL)
    if (!is.null(of) && length(of) == 1L && nzchar(of)) {
      p <- tryCatch(normalizePath(of, winslash = "/", mustWork = FALSE),
                    error = function(e) NULL)
      if (!is.null(p) && nzchar(p)) return(p)
    }
  }
  NULL
})

.hf_find_root <- function() {
  cands <- character(0)
  if (!is.null(.HF_MODULE_FILE))
    cands <- c(cands, dirname(dirname(.HF_MODULE_FILE)))
  cands <- c(cands, getwd())
  ov <- Sys.getenv("PV_ROOT", unset = "")
  if (nzchar(ov)) cands <- c(ov, cands)
  for (c0 in cands) {
    d <- tryCatch(normalizePath(c0, winslash = "/", mustWork = FALSE),
                  error = function(e) "")
    for (k in seq_len(6L)) {
      if (nzchar(d) && file.exists(file.path(d, "global.R")) && dir.exists(file.path(d, "R")))
        return(d)
      p <- dirname(d)
      if (identical(p, d)) break
      d <- p
    }
  }
  stop("[ROOT_NOT_FOUND] hmmer_family.R 无法定位 PanVariome 项目根", call. = FALSE)
}

if (!exists("pv_run_external", mode = "function", inherits = TRUE)) {
  source(file.path(.hf_find_root(), "R/external_tools.R"), encoding = "UTF-8")
}

## 私有判空：绝不使用/覆盖项目里多处自定义的 `%||%`
.hf_or <- function(a, b) if (is.null(a) || length(a) == 0L) b else a
.hf_num <- function(x) suppressWarnings(as.numeric(x))
.hf_int <- function(x) suppressWarnings(as.integer(x))

.HF_CFG <- list(
  evidence_levels = c("high_confidence", "partial_domain", "low_confidence"),
  interpretation  = "computational HMM evidence only; NOT functionally validated",
  results_subdir  = "results",
  work_subdir     = "work",
  raw_subdir      = "raw_hmmer",
  cancel_file     = "cancel",
  log_name        = "tool_log.jsonl",
  required_outputs = c(
    "all_hits.csv", "high_confidence.csv", "partial_domain.csv",
    "low_confidence.csv", "family_summary.csv", "identified_sequences.faa",
    "domain_hits.csv", "METHODS.txt", "run_report.txt"
  )
)

.HF_ERRORS <- c(
  BAD_PARAMS          = "运行参数非法",
  BAD_INPUTS          = "输入配置非法",
  INVALID_FASTA       = "FASTA 输入无效",
  INVALID_HMM         = "HMM 模型无效",
  INVALID_ALIGNMENT   = "多序列比对结果无效",
  STOCKHOLM_FAILED    = "Stockholm 格式转换失败",
  TOOL_FAILED         = "外部工具执行失败",
  PARSE_FAILED        = "HMMER 输出解析失败",
  EXPORT_FAILED       = "结果导出失败",
  CANCELLED           = "任务已取消",
  STAGE_ERROR         = "阶段内部错误"
)

## 逐行净化：HMMER 原生 PE 会把自身 exe 路径按本机 ANSI 代码页写入输出头，
## 中文目录下 R 按 UTF-8 读会拿到非法多字节串。复用阶段 D 的 .pv_safe_text()。
.hf_lines <- function(path) {
  if (!file.exists(path)) return(character(0))
  ln <- tryCatch(readLines(path, warn = FALSE), error = function(e) character(0))
  if (!length(ln)) return(character(0))
  vapply(ln, function(s) tryCatch(.pv_safe_text(s), error = function(e) ""),
         "", USE.NAMES = FALSE)
}

.hf_write_lines <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(x, path, useBytes = TRUE)
  invisible(path)
}

.hf_write_csv <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(df, path, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  invisible(path)
}

.hf_empty <- function(cols) {
  as.data.frame(setNames(rep(list(character(0)), length(cols)), cols),
                stringsAsFactors = FALSE)
}

## =============================================================================
## 1. 参数（所有筛选规则参数化，METHODS 逐项记录）
## =============================================================================

## 公开：默认参数。覆盖度与显著性阈值全部可由调用方调整。
hf_default_params <- function() list(
  full_evalue           = 1e-5,   # 序列级 full E-value 上限（显著性）
  dom_evalue            = 1e-5,   # domain i-Evalue 上限（显著性）
  partial_dom_evalue    = NULL,   # Partial-domain 的 domain 显著性；NULL = 同 dom_evalue
  min_hmm_coverage      = 0.70,   # High-confidence 需要的 HMM 覆盖度（并集）
  min_protein_coverage  = 0,      # 可选：High-confidence 需要的蛋白覆盖度下限
  min_bit_score         = NULL,   # 可选：full sequence bit score 下限
  min_dom_bit_score     = NULL,   # 可选：domain bit score 下限
  cpu                   = 2L,     # hmmsearch --cpu
  report_evalue         = 10,     # -E：HMMER 报告阈值，故意放宽以保留 low-confidence
  report_dom_evalue     = 10,     # --domE：同上
  min_ref_seqs          = 2L,     # 模式 B 参考序列数下限（MAFFT 至少 2 条）
  mafft_extra_args      = c("--auto", "--quiet"),
  cancel_poll_ms        = 300     # 进程级取消轮询间隔（毫秒）
)

## 公开：把用户 list 合并进默认参数并逐项校验
hf_normalize_params <- function(params = list()) {
  p <- utils::modifyList(hf_default_params(),
                         if (is.list(params)) params else list())
  err <- character(0)
  chk_pos <- function(nm, allow_zero = FALSE) {
    v <- p[[nm]]
    if (length(v) != 1L || !is.numeric(v) || is.na(v) || !is.finite(v) ||
        (if (allow_zero) v < 0 else v <= 0))
      err <<- c(err, sprintf("%s 必须是 %s 数值（当前 %s）", nm,
                             if (allow_zero) "非负" else "正",
                             paste(v, collapse = ",")))
  }
  chk_pos("full_evalue"); chk_pos("dom_evalue")
  chk_pos("report_evalue"); chk_pos("report_dom_evalue")
  chk_pos("min_hmm_coverage", TRUE); chk_pos("min_protein_coverage", TRUE)
  if (p$min_hmm_coverage > 1 || p$min_protein_coverage > 1)
    err <- c(err, "覆盖度阈值必须在 [0, 1]")
  for (nm in c("min_bit_score", "min_dom_bit_score")) {
    if (!is.null(p[[nm]]) &&
        (length(p[[nm]]) != 1L || !is.numeric(p[[nm]]) || is.na(p[[nm]]) ||
         !is.finite(p[[nm]])))
      err <- c(err, sprintf("%s 必须是单个数值或 NULL", nm))
  }
  if (is.null(p$partial_dom_evalue)) p$partial_dom_evalue <- p$dom_evalue
  chk_pos("partial_dom_evalue")
  if (length(p$cpu) != 1L || !is.numeric(p$cpu) || is.na(p$cpu) ||
      p$cpu < 1L || p$cpu > 64L)
    err <- c(err, "cpu 必须是 1..64 的整数")
  p$cpu <- as.integer(p$cpu)
  if (length(p$min_ref_seqs) != 1L || !is.numeric(p$min_ref_seqs) ||
      p$min_ref_seqs < 2L)
    err <- c(err, "min_ref_seqs 必须 >= 2")
  p$min_ref_seqs <- as.integer(p$min_ref_seqs)
  if (!is.character(p$mafft_extra_args)) err <- c(err, "mafft_extra_args 必须是字符向量")
  if (length(p$cancel_poll_ms) != 1L || !is.numeric(p$cancel_poll_ms) ||
      is.na(p$cancel_poll_ms) || p$cancel_poll_ms < 0)
    err <- c(err, "cancel_poll_ms 必须是非负数值")
  list(ok = length(err) == 0L, errors = err, params = p)
}

## =============================================================================
## 2. FASTA I/O 与校验
## =============================================================================

## 公开：读 FASTA（id / desc / sequence / length），对非法字节用阶段 D 净化
hf_read_fasta <- function(path) {
  ln <- .hf_lines(path)
  hdr <- grep("^>", ln)
  if (!length(hdr))
    return(data.frame(id = character(0), desc = character(0),
                      sequence = character(0), length = integer(0),
                      stringsAsFactors = FALSE))
  ends <- c(hdr[-1L] - 1L, length(ln))
  n <- length(hdr)
  ids <- character(n); descs <- character(n); seqs <- character(n)
  for (i in seq_len(n)) {
    h <- sub("^>\\s*", "", ln[hdr[i]])
    parts <- strsplit(trimws(h), "[ \t]+")[[1L]]
    ids[i] <- .hf_or(parts[1L], "")
    descs[i] <- if (length(parts) > 1L) paste(parts[-1L], collapse = " ") else ""
    body <- if (ends[i] >= hdr[i] + 1L) ln[(hdr[i] + 1L):ends[i]] else character(0)
    seqs[i] <- toupper(gsub("\\s", "", paste(body, collapse = "")))
  }
  data.frame(id = ids, desc = descs, sequence = seqs,
             length = nchar(seqs), stringsAsFactors = FALSE)
}

## 公开：写 FASTA（headers 为不含 ">" 的头串）
hf_write_fasta <- function(headers, sequences, path, width = 60L) {
  stopifnot(length(headers) == length(sequences))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  con <- file(path, open = "wb")
  on.exit(close(con), add = TRUE)
  for (i in seq_along(headers)) {
    writeBin(charToRaw(paste0(">", headers[i], "\n")), con)
    s <- as.character(sequences[i])
    for (k in seq.int(1L, max(1L, nchar(s)), by = width))
      writeBin(charToRaw(paste0(substr(s, k, k + width - 1L), "\n")), con)
  }
  invisible(path)
}

## 公开：蛋白组校验（复用阶段 D 的 pv_validate_fasta，不另写一套规则）
hf_validate_proteome <- function(path, label = NULL) {
  tag <- .hf_or(label, basename(path))
  v <- pv_validate_fasta(path, min_seqs = 1L, allow_gaps = FALSE, label = tag)
  tab <- if (isTRUE(v$ok)) hf_read_fasta(path) else NULL
  extra <- character(0)
  if (!is.null(tab)) {
    if (any(tab$length < 1L)) extra <- c(extra, sprintf("%s 存在零长度序列", tag))
    if (any(duplicated(tab$id))) extra <- c(extra, sprintf("%s 存在重复 ID", tag))
  }
  list(ok = isTRUE(v$ok) && !length(extra), errors = c(v$errors, extra),
       warnings = v$warnings, n_seq = .hf_or(v$n_seq, 0L), path = path,
       table = tab, label = tag)
}

## 公开：参考家族校验（模式 B）
##   MAFFT 至少 2 条；推荐 >= 3；全部同长度不是硬性要求但会记录警告。
hf_validate_reference <- function(path, min_seqs = 2L, label = NULL) {
  tag <- .hf_or(label, basename(path))
  v <- pv_validate_fasta(path, min_seqs = min_seqs, allow_gaps = FALSE, label = tag)
  warns <- v$warnings
  extra <- character(0)
  tab <- NULL
  if (isTRUE(v$ok)) {
    tab <- hf_read_fasta(path)
    if (nrow(tab) < 3L)
      warns <- c(warns, sprintf("%s 只有 %d 条参考序列，建议 >= 3 条以获得稳健 HMM",
                                tag, nrow(tab)))
    if (length(unique(tab$sequence)) < 2L)
      warns <- c(warns, sprintf("%s 全部参考序列完全相同，模型信息量很低", tag))
    rng <- range(tab$length)
    if (diff(rng) > max(20L, 0.5 * max(rng)))
      warns <- c(warns, sprintf("%s 参考序列长度差异很大（%d..%d aa），请人工复核",
                                tag, rng[1L], rng[2L]))
    if (any(tab$length < 20L))
      warns <- c(warns, sprintf("%s 有短于 20 aa 的参考序列", tag))
  }
  list(ok = isTRUE(v$ok), errors = v$errors, warnings = warns,
       n_seq = .hf_or(v$n_seq, 0L), path = path, table = tab, label = tag)
}

## =============================================================================
## 3. HMM 文件校验、解析与（可选）合并
## =============================================================================

## 公开：解析 HMMER3/f 文本模型的元数据（NAME / ACC / LENG / ALPH / NSEQ）
hf_parse_hmm_file <- function(path) {
  ln <- .hf_lines(path)
  if (!length(ln)) return(data.frame(name = character(0), acc = character(0),
                                     length = integer(0), alph = character(0),
                                     nseq = numeric(0), stringsAsFactors = FALSE))
  blocks <- list(); cur <- character(0)
  for (l in ln) {
    if (grepl("^//", trimws(l))) {
      if (length(cur)) { blocks[[length(blocks) + 1L]] <- cur; cur <- character(0) }
    } else cur <- c(cur, l)
  }
  if (length(cur)) blocks[[length(blocks) + 1L]] <- cur
  get1 <- function(b, key) {
    m <- grep(paste0("^", key, "[ \t]+"), b, value = TRUE)
    if (!length(m)) return("")
    trimws(sub(paste0("^", key, "[ \t]+"), "", m[1L]))
  }
  n <- length(blocks)
  out <- data.frame(name = character(n), acc = character(n), length = integer(n),
                    alph = character(n), nseq = numeric(n), stringsAsFactors = FALSE)
  for (i in seq_len(n)) {
    b <- blocks[[i]]
    out$name[i]   <- get1(b, "NAME")
    out$acc[i]    <- get1(b, "ACC")
    out$length[i] <- .hf_or(.hf_int(get1(b, "LENG")), 0L)
    out$alph[i]   <- get1(b, "ALPH")
    out$nseq[i]   <- .hf_or(.hf_num(get1(b, "NSEQ")), NA_real_)
  }
  out
}

## 公开：HMM 文件硬校验
hf_validate_hmm <- function(path, label = NULL) {
  tag <- .hf_or(label, basename(path))
  errs <- character(0); warns <- character(0)
  if (!file.exists(path))
    return(list(ok = FALSE, errors = sprintf("[INPUT_MISSING] %s 不存在：%s", tag, path),
                warnings = character(0), models = NULL, path = path, n_models = 0L))
  if (isTRUE(file.info(path)$size <= 0))
    return(list(ok = FALSE, errors = sprintf("%s 是空文件", tag),
                warnings = character(0), models = NULL, path = path, n_models = 0L))
  ln <- .hf_lines(path)
  if (!length(ln)) return(list(ok = FALSE, errors = sprintf("%s 无法读取", tag),
                               warnings = character(0), models = NULL, path = path, n_models = 0L))
  first <- trimws(ln[1L])
  if (!grepl("^HMMER3/f", first))
    errs <- c(errs, sprintf("%s 不是 HMMER3/f 文本模型（首行：%s）；二进制或旧版 HMM 请先转换",
                            tag, substr(first, 1L, 60L)))
  if (!any(grepl("^//", trimws(ln))))
    errs <- c(errs, sprintf("%s 缺少 '//' 模型结束标记", tag))
  m <- hf_parse_hmm_file(path)
  if (nrow(m) == 0L) errs <- c(errs, sprintf("%s 未解析到任何模型块", tag))
  if (nrow(m)) {
    if (any(!nzchar(m$name))) errs <- c(errs, sprintf("%s 存在无 NAME 的模型", tag))
    if (any(is.na(m$length) | m$length <= 0L))
      errs <- c(errs, sprintf("%s 存在非法 LENG（模型长度）", tag))
    bad_alph <- m$alph[nzchar(m$alph) & m$alph != "amino"]
    if (length(bad_alph))
      errs <- c(errs, sprintf("%s 含非氨基酸模型（ALPH=%s），本模块只处理蛋白",
                              tag, paste(unique(bad_alph), collapse = ",")))
    if (anyDuplicated(m$name))
      warns <- c(warns, sprintf("%s 内部含重名模型：%s", tag,
                                paste(unique(m$name[duplicated(m$name)]), collapse = ",")))
  }
  list(ok = length(errs) == 0L, errors = errs, warnings = warns,
       models = m, path = path, n_models = nrow(m), label = tag)
}

## 公开：合并多个 HMM 文件为一个（可选优化；主流程默认逐文件搜索以保留来源）
hf_merge_hmm <- function(paths, out_path) {
  errs <- character(0); mods <- NULL
  if (!length(paths)) return(list(ok = FALSE, errors = "没有 HMM 文件", path = out_path))
  chunks <- list()
  for (p in paths) {
    v <- hf_validate_hmm(p)
    if (!isTRUE(v$ok)) { errs <- c(errs, v$errors); next }
    txt <- .hf_lines(p)
    txt <- txt[nzchar(trimws(txt)) | grepl("^\\s", txt)]
    if (!any(grepl("^//", trimws(txt)))) txt <- c(txt, "//")
    chunks[[length(chunks) + 1L]] <- txt
    mm <- v$models; mm$source_file <- basename(p)
    mods <- rbind(mods, mm)
  }
  if (length(errs)) return(list(ok = FALSE, errors = errs, path = out_path))
  all <- unlist(chunks, use.names = FALSE)
  .hf_write_lines(all, out_path)
  v2 <- hf_validate_hmm(out_path)
  list(ok = isTRUE(v2$ok), errors = v2$errors, warnings = v2$warnings,
       path = out_path, models = mods, n_models = v2$n_models)
}

## =============================================================================
## 4. MAFFT 比对校验 与 Stockholm 转换
## =============================================================================

## 公开：比对 FASTA 有效性（等长、>=2 条、只含合法字符、至少一个非 gap 列）
hf_validate_alignment <- function(path, label = NULL, min_seqs = 2L) {
  tag <- .hf_or(label, basename(path))
  errs <- character(0); warns <- character(0)
  v <- pv_validate_fasta(path, min_seqs = min_seqs, allow_gaps = TRUE, label = tag)
  if (!isTRUE(v$ok))
    return(list(ok = FALSE, errors = v$errors, warnings = v$warnings,
                path = path, n_seq = .hf_or(v$n_seq, 0L), width = NA_integer_))
  tab <- hf_read_fasta(path)
  lens <- nchar(tab$sequence)
  if (length(unique(lens)) != 1L)
    errs <- c(errs, sprintf("%s 比对序列不等长（%s），不是合法 MSA",
                            tag, paste(unique(lens), collapse = ",")))
  legal <- "^[ACDEFGHIKLMNPQRSTVWYBXZJUO*.-]+$"
  bad <- which(!grepl(legal, tab$sequence))
  if (length(bad)) errs <- c(errs, sprintf("%s 第 %s 条含非法字符", tag,
                                           paste(head(bad, 5), collapse = ",")))
  width <- if (length(unique(lens)) == 1L) lens[1L] else NA_integer_
  if (!is.na(width)) {
    mat <- do.call(rbind, strsplit(tab$sequence, ""))
    keep <- apply(mat, 2L, function(col) any(col != "-" & col != "."))
    if (!any(keep)) errs <- c(errs, sprintf("%s 全是 gap 列，不是有效比对", tag))
    warns <- c(warns, sprintf("%s 有效比对列 %d / %d", tag, sum(keep), width))
  }
  list(ok = length(errs) == 0L, errors = errs, warnings = warns,
       path = path, n_seq = nrow(tab), width = width, table = tab)
}

## 公开：把 MAFFT 输出的 aligned FASTA 转成合法 Stockholm 1.0
##   - 名字去掉空格（Stockholm 名称列不允许空格）
##   - 行尾统一 LF；`//` 结束；附加 #=GC RF 参考列标注非 gap 列
hf_fasta_to_stockholm <- function(aln_path, sto_path, min_seqs = 2L) {
  v <- hf_validate_alignment(aln_path, min_seqs = min_seqs)
  if (!isTRUE(v$ok))
    return(list(ok = FALSE, error = "INVALID_ALIGNMENT",
                errors = v$errors, path = sto_path, n_seq = 0L, width = NA_integer_))
  tab <- v$table
  ids <- gsub("[^A-Za-z0-9_.:|\\-]", "_", tab$id)
  if (anyDuplicated(ids)) ids <- make.unique(ids, sep = "_")
  seqs <- gsub("\\.", "-", tab$sequence)
  w <- nchar(seqs[1L])
  mat <- do.call(rbind, strsplit(seqs, ""))
  rf <- apply(mat, 2L, function(col) if (any(col != "-")) "x" else ".")
  maxw <- max(nchar(ids))
  out <- c("# STOCKHOLM 1.0",
           "#=GF CC Converted from MAFFT aligned FASTA by PanVariome hmmer_family.R",
           sprintf("#=GF CC Source: %s", basename(aln_path)))
  for (i in seq_len(nrow(tab)))
    out <- c(out, sprintf("%-*s %s", maxw, ids[i], seqs[i]))
  out <- c(out, sprintf("%-*s %s", maxw, "#=GC RF", paste(rf, collapse = "")), "//")
  .hf_write_lines(out, sto_path)
  ## 回读校验
  back <- .hf_lines(sto_path)
  seq_lines <- back[grepl("^[^#]", back)]
  seq_lines <- seq_lines[trimws(seq_lines) != "//"]
  ok <- length(back) >= 4L && identical(trimws(back[1L]), "# STOCKHOLM 1.0") &&
        identical(trimws(back[length(back)]), "//") &&
        length(seq_lines) == nrow(tab)
  list(ok = ok, error = if (ok) NULL else "STOCKHOLM_FAILED",
       errors = if (ok) character(0) else "回读校验失败",
       path = sto_path, n_seq = nrow(tab), width = w,
       warnings = v$warnings)
}

## =============================================================================
## 5. HMMER 输出解析（tblout = 序列级，domtblout = domain 级）
## =============================================================================

.hf_split_row <- function(line, n_fixed) {
  f <- strsplit(trimws(line), "[[:space:]]+")[[1L]]
  if (length(f) < n_fixed) return(NULL)
  list(fixed = f[seq_len(n_fixed)],
       desc = if (length(f) > n_fixed) paste(f[(n_fixed + 1L):length(f)], collapse = " ") else "")
}

## 公开：解析 --domtblout（22 固定列 + description）
hf_parse_domtblout <- function(path) {
  cols <- c("target_name", "target_acc", "tlen", "query_name", "query_acc", "qlen",
            "full_evalue", "full_score", "full_bias", "dom_index", "dom_of",
            "dom_c_evalue", "dom_i_evalue", "dom_score", "dom_bias",
            "hmm_from", "hmm_to", "ali_from", "ali_to", "env_from", "env_to",
            "dom_accuracy", "description")
  ln <- .hf_lines(path)
  if (!length(ln)) return(list(ok = TRUE, table = .hf_empty(cols),
                               n_rows = 0L, skipped = 0L, errors = character(0), path = path))
  data <- grep("^[^#]", ln, value = TRUE)
  data <- data[nzchar(trimws(data))]
  skipped <- 0L; rows <- list()
  for (l in data) {
    z <- .hf_split_row(l, 22L)
    if (is.null(z)) { skipped <- skipped + 1L; next }
    rows[[length(rows) + 1L]] <- c(z$fixed, z$desc)
  }
  if (!length(rows))
    return(list(ok = TRUE, table = .hf_empty(cols), n_rows = 0L,
                skipped = skipped, errors = character(0), path = path))
  df <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(df) <- cols
  num <- c("tlen", "qlen", "full_evalue", "full_score", "full_bias",
           "dom_index", "dom_of", "dom_c_evalue", "dom_i_evalue", "dom_score",
           "dom_bias", "hmm_from", "hmm_to", "ali_from", "ali_to",
           "env_from", "env_to", "dom_accuracy")
  for (n in num) df[[n]] <- .hf_num(df[[n]])
  errs <- character(0)
  bad <- which(is.na(df$qlen) | df$qlen <= 0 | is.na(df$tlen) | df$tlen <= 0 |
                 is.na(df$hmm_from) | is.na(df$hmm_to) | is.na(df$ali_from) | is.na(df$ali_to))
  if (length(bad)) {
    errs <- c(errs, sprintf("domtblout 有 %d 行坐标/长度非法（已丢弃）", length(bad)))
    df <- df[-bad, , drop = FALSE]
    skipped <- skipped + length(bad)
  }
  list(ok = TRUE, table = df, n_rows = nrow(df), skipped = skipped,
       errors = errs, path = path)
}

## 公开：解析 --tblout（18 固定列 + description）
hf_parse_tblout <- function(path) {
  cols <- c("target_name", "target_acc", "query_name", "query_acc",
            "full_evalue", "full_score", "full_bias",
            "best_dom_evalue", "best_dom_score", "best_dom_bias",
            "exp", "reg", "clu", "ov", "env", "dom", "rep", "inc", "description")
  ln <- .hf_lines(path)
  if (!length(ln)) return(list(ok = TRUE, table = .hf_empty(cols), n_rows = 0L,
                               skipped = 0L, errors = character(0), path = path))
  data <- grep("^[^#]", ln, value = TRUE)
  data <- data[nzchar(trimws(data))]
  skipped <- 0L; rows <- list()
  for (l in data) {
    z <- .hf_split_row(l, 18L)
    if (is.null(z)) { skipped <- skipped + 1L; next }
    rows[[length(rows) + 1L]] <- c(z$fixed, z$desc)
  }
  if (!length(rows)) return(list(ok = TRUE, table = .hf_empty(cols), n_rows = 0L,
                                 skipped = skipped, errors = character(0), path = path))
  df <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(df) <- cols
  for (n in c("full_evalue", "full_score", "full_bias", "best_dom_evalue",
              "best_dom_score", "best_dom_bias", "exp"))
    df[[n]] <- .hf_num(df[[n]])
  list(ok = TRUE, table = df, n_rows = nrow(df), skipped = skipped,
       errors = character(0), path = path)
}

## 公开：解析 hmmstat 输出（取 M = 模型长度，交叉校验 qlen）
hf_parse_hmmstat <- function(path) {
  ln <- .hf_lines(path)
  d <- grep("^[^#]", ln, value = TRUE)
  d <- d[grepl("^\\s*[0-9]+\\s", d)]
  if (!length(d)) return(data.frame(idx = integer(0), name = character(0),
                                    M = integer(0), stringsAsFactors = FALSE))
  f <- lapply(d, function(x) strsplit(trimws(x), "[[:space:]]+")[[1L]])
  data.frame(idx = vapply(f, function(z) .hf_or(.hf_int(z[1L]), NA_integer_), integer(1)),
             name = vapply(f, function(z) .hf_or(z[2L], ""), ""),
             M = vapply(f, function(z) .hf_or(.hf_int(z[6L]), NA_integer_), integer(1)),
             stringsAsFactors = FALSE)
}

## =============================================================================
## 6. Coverage 计算 与 命中分级
## =============================================================================

## 公开：闭区间并集长度。多个重叠 domain 不能把同一段模型重复计数。
##   输入 c(30,50), c(70,90) -> 61；输入 c(1,50), c(51,100) -> 100。
hf_interval_union <- function(starts, ends) {
  ok <- is.finite(starts) & is.finite(ends) & ends >= starts & starts >= 0
  if (!any(ok)) return(0)
  s <- as.numeric(starts[ok]); e <- as.numeric(ends[ok])
  o <- order(s, e); s <- s[o]; e <- e[o]
  total <- 0; cs <- s[1L]; ce <- e[1L]
  if (length(s) > 1L) for (i in 2L:length(s)) {
    if (s[i] <= ce + 1) ce <- max(ce, e[i]) else {
      total <- total + (ce - cs + 1); cs <- s[i]; ce <- e[i]
    }
  }
  total + (ce - cs + 1)
}

## 公开：给 domain 表补 HMM Coverage / Protein Coverage（闭区间，各自用各自长度）
##   HMM Coverage     = (hmm_to - hmm_from + 1) / qlen        [HMM 模型长度]
##   Protein Coverage = (ali_to - ali_from + 1) / tlen        [蛋白质长度]
##   绝不用蛋白质长度代替 qlen；不同模型的 qlen 逐行取自 domtblout。
hf_add_domain_coverage <- function(dom) {
  if (!nrow(dom)) {
    dom$hmm_span <- numeric(0); dom$protein_span <- numeric(0)
    dom$hmm_coverage <- numeric(0); dom$protein_coverage <- numeric(0)
    return(dom)
  }
  dom$hmm_span     <- dom$hmm_to - dom$hmm_from + 1
  dom$protein_span <- dom$ali_to - dom$ali_from + 1
  dom$hmm_coverage     <- pmin(1, pmax(0, dom$hmm_span / dom$qlen))
  dom$protein_coverage <- pmin(1, pmax(0, dom$protein_span / dom$tlen))
  dom
}

## 公开：分级规则（参数化）。返回带 evidence_level 的 data.frame。
##   significant = full E-value、domain i-Evalue、bit score、protein coverage 全达标
##   High-confidence    : significant 且 HMM 覆盖度（并集）>= min_hmm_coverage
##   Partial-domain     : significant、至少 1 个显著 domain，但 HMM 覆盖度不足
##   Low-confidence     : 其余被 HMMER 报告的行（保留供人工参考）
##   注意：High-confidence 只是计算证据，不等于功能已验证。
hf_classify <- function(seq_hits, params) {
  if (!nrow(seq_hits)) {
    seq_hits$significant <- logical(0)
    seq_hits$evidence_level <- character(0)
    seq_hits$interpretation <- character(0)
    return(seq_hits)
  }
  p <- params
  e <- function(x, default) ifelse(is.na(x), default, x)
  sig <- e(seq_hits$full_evalue, Inf) <= p$full_evalue &
         e(seq_hits$best_dom_evalue, Inf) <= p$dom_evalue &
         e(seq_hits$hmm_coverage, 0) >= 0 &
         e(seq_hits$protein_coverage, 0) >= p$min_protein_coverage
  if (!is.null(p$min_bit_score))
    sig <- sig & e(seq_hits$full_score, -Inf) >= p$min_bit_score
  if (!is.null(p$min_dom_bit_score))
    sig <- sig & e(seq_hits$max_domain_bit_score, -Inf) >= p$min_dom_bit_score

  dom_sig <- e(seq_hits$best_dom_evalue, Inf) <= p$partial_dom_evalue &
             e(seq_hits$n_domains, 0) >= 1L
  cov_ok <- e(seq_hits$hmm_coverage, 0) >= p$min_hmm_coverage

  lvl <- ifelse(sig & cov_ok, "high_confidence",
                ifelse(sig & !cov_ok & dom_sig, "partial_domain", "low_confidence"))
  seq_hits$significant <- sig
  seq_hits$evidence_level <- unname(lvl)
  seq_hits$interpretation <- .HF_CFG$interpretation
  seq_hits
}

## 公开：把一次 hmmsearch 的 tblout + domtblout 组装成序列级 / domain 级结果
hf_build_hits <- function(tbl, dom, species, model_file, model_name = NULL,
                          model_lengths = NULL, params = hf_default_params(),
                          raw_output = "", source_fasta = "") {
  dom <- hf_add_domain_coverage(dom)
  keys <- c("target_name", "query_name")

  if (nrow(dom)) {
    sp <- split(seq_len(nrow(dom)),
                paste(dom$target_name, dom$query_name, sep = "\r"))
    agg <- do.call(rbind, lapply(sp, function(ix) {
      d <- dom[ix, , drop = FALSE]
      row <- d[1L, , drop = FALSE]
      data.frame(
        target_name = row$target_name, query_name = row$query_name,
        model_length = row$qlen, protein_length = row$tlen,
        n_domains = nrow(d),
        hmm_coverage = pmin(1, hf_interval_union(d$hmm_from, d$hmm_to) / row$qlen),
        protein_coverage = pmin(1, hf_interval_union(d$ali_from, d$ali_to) / row$tlen),
        hmm_coverage_max_domain = max(d$hmm_coverage, na.rm = TRUE),
        protein_coverage_max_domain = max(d$protein_coverage, na.rm = TRUE),
        max_domain_bit_score = max(d$dom_score, na.rm = TRUE),
        min_dom_i_evalue = min(d$dom_i_evalue, na.rm = TRUE),
        best_dom_score = max(d$dom_score, na.rm = TRUE),
        full_evalue_dom = min(d$full_evalue, na.rm = TRUE),
        full_score_dom = max(d$full_score, na.rm = TRUE),
        full_bias_dom = d$full_bias[1L],
        description_dom = d$description[1L],
        stringsAsFactors = FALSE)
    }))
  } else {
    agg <- data.frame(target_name = character(0), query_name = character(0),
                      model_length = numeric(0), protein_length = numeric(0),
                      n_domains = integer(0), hmm_coverage = numeric(0),
                      protein_coverage = numeric(0), hmm_coverage_max_domain = numeric(0),
                      protein_coverage_max_domain = numeric(0),
                      max_domain_bit_score = numeric(0), min_dom_i_evalue = numeric(0),
                      best_dom_score = numeric(0), full_evalue_dom = numeric(0),
                      full_score_dom = numeric(0), full_bias_dom = numeric(0),
                      description_dom = character(0), stringsAsFactors = FALSE)
  }

  ## 序列级以 tblout 为准；domtblout 补 domain 聚合信息
  t2 <- tbl[, intersect(c("target_name", "query_name", "full_evalue", "full_score",
                          "full_bias", "best_dom_evalue", "best_dom_score",
                          "best_dom_bias", "description"), names(tbl)), drop = FALSE]
  if (!nrow(t2)) t2 <- .hf_empty(c("target_name", "query_name", "full_evalue",
                                   "full_score", "full_bias", "best_dom_evalue",
                                   "best_dom_score", "best_dom_bias", "description"))
  hits <- merge(t2, agg, by = keys, all = TRUE)
  if (!nrow(hits)) hits <- .hf_empty(c(keys, "full_evalue", "full_score", "full_bias",
                                       "best_dom_evalue", "best_dom_score", "best_dom_bias",
                                       "description", "model_length", "protein_length",
                                       "n_domains", "hmm_coverage", "protein_coverage",
                                       "hmm_coverage_max_domain",
                                       "protein_coverage_max_domain",
                                       "max_domain_bit_score", "min_dom_i_evalue",
                                       "best_dom_score_dom", "full_evalue_dom",
                                       "full_score_dom", "full_bias_dom", "description_dom"))
  ## 兜底：tblout 缺列时从 domtblout 聚合补
  if (!"full_evalue" %in% names(hits)) hits$full_evalue <- NA_real_
  if (!"full_score" %in% names(hits)) hits$full_score <- NA_real_
  if (!"full_bias" %in% names(hits)) hits$full_bias <- NA_real_
  if (!"best_dom_evalue" %in% names(hits)) hits$best_dom_evalue <- NA_real_
  if (!"best_dom_score" %in% names(hits)) hits$best_dom_score <- NA_real_
  if (!"best_dom_bias" %in% names(hits)) hits$best_dom_bias <- NA_real_
  ## 注意：0 行时也必须用长度 0 的向量赋值（标量会给 0 行 data.frame 报
  ## "replacement has 1 row, data has 0"，从而让"没有命中"变成阶段错误）。
  if (!"description" %in% names(hits)) hits$description <- rep("", nrow(hits))
  for (n in c("n_domains", "hmm_coverage", "protein_coverage",
              "hmm_coverage_max_domain", "protein_coverage_max_domain",
              "max_domain_bit_score", "model_length", "protein_length"))
    if (!n %in% names(hits)) hits[[n]] <- NA_real_
  hits$n_domains[is.na(hits$n_domains)] <- 0L
  for (n in c("hmm_coverage", "protein_coverage", "hmm_coverage_max_domain",
              "protein_coverage_max_domain"))
    hits[[n]][is.na(hits[[n]])] <- 0
  hits$full_evalue[is.na(hits$full_evalue)] <- ifelse(
    is.na(hits$full_evalue_dom[is.na(hits$full_evalue)]), Inf,
    hits$full_evalue_dom[is.na(hits$full_evalue)])
  ix <- is.na(hits$full_score)
  if (any(ix) && "full_score_dom" %in% names(hits)) hits$full_score[ix] <- hits$full_score_dom[ix]
  ix <- is.na(hits$best_dom_evalue)
  if (any(ix) && "min_dom_i_evalue" %in% names(hits))
    hits$best_dom_evalue[ix] <- hits$min_dom_i_evalue[ix]
  ix <- is.na(hits$best_dom_score)
  if (any(ix) && "best_dom_score_dom" %in% names(hits))
    hits$best_dom_score[ix] <- hits$best_dom_score_dom[ix]
  if (!"description" %in% names(hits)) hits$description <- rep("", nrow(hits))

  ## 无 domain 行时模型长度从 HMM 元数据补齐
  if (!is.null(model_lengths) && length(model_lengths)) {
    ix <- is.na(hits$model_length) | hits$model_length <= 0
    if (any(ix)) {
      ml <- model_lengths[hits$query_name[ix]]
      ml[is.na(ml)] <- NA_real_
      hits$model_length[ix] <- ml
    }
  }

  nr <- nrow(hits)
  hits$species <- rep(species, nr)
  hits$model_file <- rep(model_file, nr)
  hits$model_name <- hits$query_name
  ## protein_id 必须在 hf_build_hits 里就补上：否则 hf_run()$seq_hits 与
  ## $dom_hits 无法直接按 (protein_id, model_name) 关联（导出时才补太晚）。
  hits$protein_id <- hits$target_name
  hits$source_fasta <- rep(source_fasta, nr)
  hits$raw_hmmer_output <- rep(raw_output, nr)
  if (!is.null(model_name) && nzchar(model_name)) hits$model_label <- rep(model_name, nr)

  nd <- nrow(dom)
  dom$species <- rep(species, nd)
  dom$model_file <- rep(model_file, nd)
  dom$source_fasta <- rep(source_fasta, nd)
  dom$raw_hmmer_output <- rep(raw_output, nd)
  dom$protein_id <- dom$target_name
  dom$model_name <- dom$query_name
  dom$model_length <- dom$qlen
  dom$protein_length <- dom$tlen
  names(dom)[names(dom) == "dom_index"] <- "domain_index"
  names(dom)[names(dom) == "dom_of"] <- "domain_of"
  names(dom)[names(dom) == "hmm_from"] <- "hmm_start"
  names(dom)[names(dom) == "hmm_to"] <- "hmm_end"
  names(dom)[names(dom) == "ali_from"] <- "ali_start"
  names(dom)[names(dom) == "ali_to"] <- "ali_end"
  names(dom)[names(dom) == "env_from"] <- "env_start"
  names(dom)[names(dom) == "env_to"] <- "env_end"
  names(dom)[names(dom) == "dom_c_evalue"] <- "dom_c_evalue"
  names(dom)[names(dom) == "dom_i_evalue"] <- "dom_i_evalue"
  names(dom)[names(dom) == "dom_score"] <- "dom_score"
  names(dom)[names(dom) == "dom_bias"] <- "dom_bias"
  names(dom)[names(dom) == "dom_accuracy"] <- "dom_accuracy"

  list(sequence_hits = hf_classify(hits, params), domain_hits = dom,
       n_sequence_hits = nrow(hits), n_domain_hits = nrow(dom))
}

## =============================================================================
## 7. 结果导出（所有 CSV / FAA / METHODS / run_report）
## =============================================================================

.HF_SEQ_COLS <- c(
  "task_id", "species", "protein_id", "model_name", "model_file",
  "model_length", "protein_length", "full_evalue", "full_score", "full_bias",
  "best_dom_evalue", "best_dom_score", "n_domains",
  "hmm_coverage", "protein_coverage", "hmm_coverage_max_domain",
  "protein_coverage_max_domain", "max_domain_bit_score",
  "evidence_level", "significant", "description", "source_fasta",
  "raw_hmmer_output", "interpretation")

.HF_DOM_COLS <- c(
  "task_id", "species", "protein_id", "model_name", "model_file",
  "model_length", "protein_length", "domain_index", "domain_of",
  "hmm_start", "hmm_end", "ali_start", "ali_end", "env_start", "env_end",
  "full_evalue", "full_score", "full_bias", "dom_c_evalue", "dom_i_evalue",
  "dom_score", "dom_bias", "dom_accuracy", "hmm_span", "protein_span",
  "hmm_coverage", "protein_coverage", "description", "source_fasta",
  "raw_hmmer_output")

.HF_SUM_COLS <- c(
  "task_id", "species", "model_name", "model_file", "model_length",
  "n_proteins_in_proteome", "n_reported", "n_high_confidence",
  "n_partial_domain", "n_low_confidence", "n_domains",
  "min_full_evalue", "max_full_score", "source_fasta")

.hf_pick_cols <- function(df, cols, extra = list()) {
  out <- data.frame(task_id = rep(NA_character_, nrow(df)), stringsAsFactors = FALSE)
  for (n in setdiff(cols, c("task_id", names(extra))))
    out[[n]] <- if (n %in% names(df)) df[[n]] else NA_character_
  for (n in names(extra)) out[[n]] <- rep(extra[[n]], nrow(df))
  out <- out[, c("task_id", setdiff(cols, "task_id")), drop = FALSE]
  out$task_id <- if ("task_id" %in% names(df)) as.character(df$task_id) else
    rep(.hf_or(extra$task_id, ""), nrow(df))
  out
}

## 公开：导出全套结果。always 生成全部文件（无命中时写仅表头的空表）。
hf_export_results <- function(task_id, results_dir, seq_hits, dom_hits,
                              proteome_tables, model_files, params,
                              mode, commands, warnings = character(0)) {
  dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
  p <- function(x) file.path(results_dir, x)

  if (!nrow(seq_hits)) seq_hits <- .hf_empty(c(.HF_SEQ_COLS, "model_label"))
  if (!nrow(dom_hits)) dom_hits <- .hf_empty(.HF_DOM_COLS)
  seq_hits$protein_id <- as.character(seq_hits$target_name)
  ## 一律按行数复制：0 行结果（无命中）时标量赋值会报
  ## "replacement has 1 row, data has 0"，把"没有命中"变成任务失败。
  if (!"task_id" %in% names(seq_hits)) seq_hits$task_id <- rep(task_id, nrow(seq_hits))
  if (!"task_id" %in% names(dom_hits)) dom_hits$task_id <- rep(task_id, nrow(dom_hits))
  seq_hits$task_id <- rep(task_id, nrow(seq_hits))
  dom_hits$task_id <- rep(task_id, nrow(dom_hits))

  seq_out <- .hf_pick_cols(seq_hits, .HF_SEQ_COLS, list(task_id = task_id))
  dom_out <- .hf_pick_cols(dom_hits, .HF_DOM_COLS, list(task_id = task_id))
  .hf_write_csv(seq_out, p("all_hits.csv"))
  .hf_write_csv(seq_out[seq_out$evidence_level == "high_confidence", , drop = FALSE],
                p("high_confidence.csv"))
  .hf_write_csv(seq_out[seq_out$evidence_level == "partial_domain", , drop = FALSE],
                p("partial_domain.csv"))
  .hf_write_csv(seq_out[seq_out$evidence_level == "low_confidence", , drop = FALSE],
                p("low_confidence.csv"))
  .hf_write_csv(dom_out, p("domain_hits.csv"))

  ## family_summary：按 (species, model) 汇总
  if (nrow(seq_out)) {
    key <- paste(seq_out$species, seq_out$model_name, sep = "\r")
    sp <- split(seq_len(nrow(seq_out)), key)
    sumrows <- do.call(rbind, lapply(sp, function(ix) {
      d <- seq_out[ix, , drop = FALSE]
      data.frame(
        task_id = task_id, species = d$species[1L], model_name = d$model_name[1L],
        model_file = d$model_file[1L],
        model_length = .hf_or(suppressWarnings(max(as.numeric(d$model_length), na.rm = TRUE)), NA_real_),
        n_proteins_in_proteome = NA_integer_, n_reported = nrow(d),
        n_high_confidence = sum(d$evidence_level == "high_confidence"),
        n_partial_domain = sum(d$evidence_level == "partial_domain"),
        n_low_confidence = sum(d$evidence_level == "low_confidence"),
        n_domains = suppressWarnings(sum(as.numeric(d$n_domains), na.rm = TRUE)),
        min_full_evalue = suppressWarnings(min(as.numeric(d$full_evalue), na.rm = TRUE)),
        max_full_score = suppressWarnings(max(as.numeric(d$full_score), na.rm = TRUE)),
        source_fasta = d$source_fasta[1L], stringsAsFactors = FALSE)
    }))
    for (i in seq_len(nrow(sumrows))) {
      spc <- sumrows$species[i]
      if (spc %in% names(proteome_tables))
        sumrows$n_proteins_in_proteome[i] <- nrow(proteome_tables[[spc]])
    }
  } else sumrows <- .hf_empty(.HF_SUM_COLS)
  sumrows$min_full_evalue[is.infinite(sumrows$min_full_evalue)] <- NA_real_
  sumrows$max_full_score[is.infinite(sumrows$max_full_score)] <- NA_real_
  .hf_write_csv(sumrows[, .HF_SUM_COLS, drop = FALSE], p("family_summary.csv"))

  ## 序列 FASTA：全部报告蛋白 + 已鉴定子集，保证任何 CSV 行都能追到原始序列
  seqmap <- list()
  for (spc in names(proteome_tables)) {
    t <- proteome_tables[[spc]]
    for (i in seq_len(nrow(t))) seqmap[[paste0(spc, "|", t$id[i])]] <- t$sequence[i]
  }
  mk_faa <- function(rows, path) {
    if (!nrow(rows)) { .hf_write_lines(character(0), path); return(invisible(path)) }
    keys <- unique(paste0(rows$species, "|", rows$protein_id))
    hdr <- character(0); sq <- character(0)
    for (k in keys) {
      if (is.null(seqmap[[k]])) next
      spc_k <- sub("\\|.*$", "", k)
      pid_k <- sub("^[^|]*\\|", "", k)
      rr <- rows[rows$species == spc_k & rows$protein_id == pid_k, , drop = FALSE]
      models <- paste(unique(rr$model_name), collapse = ",")
      lvls <- paste(unique(rr$evidence_level), collapse = ",")
      hdr <- c(hdr, sprintf("%s|%s model=%s evidence=%s", spc_k, pid_k, models, lvls))
      sq <- c(sq, seqmap[[k]])
    }
    hf_write_fasta(hdr, sq, path)
  }
  mk_faa(seq_out, p("all_protein_sequences.faa"))
  mk_faa(seq_out[seq_out$evidence_level %in% c("high_confidence", "partial_domain"), ,
                 drop = FALSE], p("identified_sequences.faa"))

  hf_write_methods(task_id, results_dir, params, mode, model_files,
                   commands, warnings, seq_out, dom_out)
  invisible(list(
    all_hits = p("all_hits.csv"),
    high_confidence = p("high_confidence.csv"),
    partial_domain = p("partial_domain.csv"),
    low_confidence = p("low_confidence.csv"),
    family_summary = p("family_summary.csv"),
    domain_hits = p("domain_hits.csv"),
    identified_sequences = p("identified_sequences.faa"),
    all_protein_sequences = p("all_protein_sequences.faa"),
    methods = p("METHODS.txt")
  ))
}

## 公开：METHODS —— 参数、公式、分级规则、命令、科学边界全部逐项记录
hf_write_methods <- function(task_id, results_dir, params, mode, model_files,
                             commands, warnings, seq_out, dom_out) {
  p <- params
  L <- c(
    "PanVariome / HMMER gene-family identification -- METHODS",
    "==========================================================",
    sprintf("task_id        : %s", task_id),
    sprintf("generated      : %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    sprintf("mode           : %s (%s)", mode,
            if (identical(mode, "hmm")) "Mode A: user-supplied HMM model(s)" else
              "Mode B: reference FASTA -> MAFFT -> hmmbuild -> hmmsearch"),
    "",
    "1. SOFTWARE (Windows x64 native, bundled with PanVariome)",
    "   HMMER 3.4 (Aug 2023), MAFFT 7.526. All binaries are located by",
    "   R/external_tools.R::pv_get_tool_path() and executed through",
    "   R/external_tools.R::pv_run_external(); no PATH / WSL / Conda / network.",
    "",
    "2. FILTERING PARAMETERS (all parameterised; values used in this run)",
    sprintf("   full_evalue          = %s   (max full-sequence E-value for significance)",
            format(p$full_evalue, scientific = TRUE)),
    sprintf("   dom_evalue           = %s   (max domain i-Evalue for significance)",
            format(p$dom_evalue, scientific = TRUE)),
    sprintf("   partial_dom_evalue   = %s   (max domain i-Evalue for partial-domain)",
            format(p$partial_dom_evalue, scientific = TRUE)),
    sprintf("   min_hmm_coverage     = %.4f (min HMM model coverage for high-confidence)",
            p$min_hmm_coverage),
    sprintf("   min_protein_coverage = %.4f (0 = not applied)", p$min_protein_coverage),
    sprintf("   min_bit_score        = %s   (NULL = not applied)",
            .hf_or(p$min_bit_score, "NULL")),
    sprintf("   min_dom_bit_score    = %s   (NULL = not applied)",
            .hf_or(p$min_dom_bit_score, "NULL")),
    sprintf("   cpu                  = %d", p$cpu),
    sprintf("   report_evalue / report_dom_evalue = %s / %s (HMMER -E / --domE;",
            format(p$report_evalue), format(p$report_dom_evalue)),
    "        deliberately permissive so low-confidence hits are retained,",
    "        NOT used as the acceptance threshold)",
    "",
    "3. COVERAGE DEFINITIONS (HMMER coordinates are CLOSED intervals)",
    "   Per domain:",
    "     HMM Coverage     = (hmm_to - hmm_from + 1) / qlen",
    "     Protein Coverage = (ali_to - ali_from + 1) / tlen",
    "   qlen = HMM MODEL length (domtblout column 6 / hmmstat M);",
    "   tlen = PROTEIN length (domtblout column 3).",
    "   Protein length is NEVER used as the HMM model length.",
    "   For several domains of one protein against one model, aggregate coverage",
    "   is the UNION of closed intervals / model length (or protein length),",
    "   so overlapping / repeated domains are not double counted.",
    "   Coverage for different models is computed separately with each qlen.",
    "",
    "4. EVIDENCE GRADING (rule applied to each species x protein x model row)",
    "   significant := full_evalue <= full_evalue",
    "                  AND best_dom_evalue <= dom_evalue",
    "                  AND protein_coverage >= min_protein_coverage",
    "                  AND [optional] full_score >= min_bit_score",
    "                  AND [optional] max_domain_bit_score >= min_dom_bit_score",
    "   high_confidence := significant AND hmm_coverage >= min_hmm_coverage",
    "   partial_domain  := significant AND hmm_coverage <  min_hmm_coverage",
    "                      AND n_domains >= 1",
    "                      AND best_dom_evalue <= partial_dom_evalue",
    "   low_confidence  := any other HMMER-reported row (kept for review)",
    "",
    "5. SCIENTIFIC LIMITATIONS (do NOT over-interpret)",
    "   * 'high_confidence' is COMPUTATIONAL HMM EVIDENCE ONLY; it does NOT",
    "     mean the gene function has been experimentally validated.",
    "   * A protein with a partial / local domain hit is NOT automatically a",
    "     full member of the gene family. Check hmm_coverage, n_domains and",
    "     domain_hits.csv before drawing biological conclusions.",
    "   * Domain coordinates, bit scores and E-values are HMMER heuristic",
    "     estimates; results should be confirmed by phylogeny / experiment.",
    "",
    "6. OUTPUT FILES",
    "   all_hits.csv              sequence-level x model, all reported hits",
    "   high_confidence.csv       subset: evidence_level = high_confidence",
    "   partial_domain.csv        subset: evidence_level = partial_domain",
    "   low_confidence.csv        subset: evidence_level = low_confidence",
    "   domain_hits.csv           ONE ROW PER DOMAIN (positions + scores kept)",
    "   family_summary.csv        per species x model counts",
    "   identified_sequences.faa  high-confidence + partial-domain proteins",
    "   all_protein_sequences.faa every reported protein (traceability)",
    "   raw_hmmer/                original HMMER stdout, --tblout, --domtblout",
    "   METHODS.txt / run_report.txt",
    "",
    "7. MODELS USED",
    paste(sprintf("   - %s", .hf_or(model_files, "(none)")), collapse = "\n"),
    "",
    "8. COMMANDS (via pv_run_external, cwd = task work directory)",
    paste(sprintf("   %s", .hf_or(commands, "(none)")), collapse = "\n"),
    "",
    "9. RUN STATISTICS",
    sprintf("   sequence-level rows = %d ; domain rows = %d",
            if (is.null(seq_out)) 0L else nrow(seq_out),
            if (is.null(dom_out)) 0L else nrow(dom_out)),
    "",
    "10. WARNINGS",
    paste(sprintf("   - %s", .hf_or(warnings, "(none)")), collapse = "\n"),
    ""
  )
  .hf_write_lines(L, file.path(results_dir, "METHODS.txt"))
  invisible(file.path(results_dir, "METHODS.txt"))
}

## 公开：run_report 由 hf_run() 的 ctx 生成（含逐阶段状态与取消能力）
hf_write_run_report <- function(ctx) {
  p <- file.path(ctx$results, "run_report.txt")
  L <- c(
    "PanVariome HMMER family -- RUN REPORT",
    "=====================================",
    sprintf("task_id        : %s", ctx$task_id),
    sprintf("mode           : %s", ctx$mode),
    sprintf("status         : %s", if (isTRUE(ctx$ok)) "SUCCESS" else "FAILED"),
    sprintf("error          : %s", .hf_or(ctx$error, "NULL")),
    sprintf("message        : %s", .hf_or(ctx$message, "")),
    sprintf("started        : %s", format(ctx$started, "%Y-%m-%d %H:%M:%S")),
    sprintf("finished       : %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    sprintf("elapsed_sec    : %.2f", as.numeric(difftime(Sys.time(), ctx$started, units = "secs"))),
    sprintf("task_dir       : %s", ctx$task_dir),
    sprintf("work_dir       : %s", ctx$work),
    sprintf("results_dir    : %s", ctx$results),
    sprintf("cancelled      : %s", isTRUE(ctx$cancelled)),
    sprintf("process_level_cancel : %s", isTRUE(ctx$process_level_cancel)),
    sprintf("cancel_poll_ms : %s", ctx$params$cancel_poll_ms),
    "",
    "STAGES",
    "------")
  st <- ctx$stages
  if (length(st)) for (nm in names(st)) {
    z <- st[[nm]]
    L <- c(L, sprintf("  [%-22s] %-8s %s", nm,
                      if (isTRUE(z$ok)) "OK" else "FAILED",
                      .hf_or(z$message, "")))
  } else L <- c(L, "  (no stage completed)")
  L <- c(L, "", "COUNTS", "------",
         sprintf("  sequence_hits = %s", .hf_or(ctx$counts$sequence_hits, 0L)),
         sprintf("  domain_hits   = %s", .hf_or(ctx$counts$domain_hits, 0L)),
         sprintf("  high_confidence = %s", .hf_or(ctx$counts$high_confidence, 0L)),
         sprintf("  partial_domain  = %s", .hf_or(ctx$counts$partial_domain, 0L)),
         sprintf("  low_confidence  = %s", .hf_or(ctx$counts$low_confidence, 0L)),
         "", "WARNINGS", "--------",
         paste(sprintf("  - %s", .hf_or(ctx$warnings, "(none)")), collapse = "\n"),
         "", "DIAGNOSTICS", "-----------",
         sprintf("  tool_log.jsonl : %s", file.path(ctx$work, .HF_CFG$log_name)),
         "  On failure all stdout/stderr, raw HMMER output and intermediate",
         "  files are retained (no cleanup performed).", "")
  .hf_write_lines(L, p)
  invisible(p)
}

## =============================================================================
## 8. 任务编排（模式 A / 模式 B）
## =============================================================================

.hf_emit <- function(ctx, step, pct, msg) {
  if (is.function(ctx$progress))
    tryCatch(ctx$progress(step, pct, msg), error = function(e) NULL)
  pv_tool_log(list(event = "stage", task_id = ctx$task_id, step = step,
                   pct = pct, ok = TRUE, message = msg, wd = ctx$work), ctx$work)
  invisible(NULL)
}

## 取消判定（不抛错），供阶段间检查与进程轮询共用同一套语义
.hf_cancel_hit <- function(ctx) {
  f <- file.path(ctx$task_dir, .HF_CFG$cancel_file)
  hit <- FALSE
  if (file.exists(f)) {
    ## 只认本轮提交之后写入的标记：遗留标记（上一轮同名 task_id 留下的）
    ## 不能误伤新任务；而提交后立刻取消（尚未进入任何阶段）必须生效。
    mt <- tryCatch(file.info(f)$mtime, error = function(e) NA)
    hit <- is.na(mt) || as.numeric(mt) >= as.numeric(ctx$started) - 1
  }
  if (!isTRUE(hit) && is.function(ctx$cancel_check))
    hit <- isTRUE(tryCatch(ctx$cancel_check(), error = function(e) FALSE))
  isTRUE(hit)
}

.hf_check_cancel <- function(ctx) {
  if (isTRUE(.hf_cancel_hit(ctx)))
    stop(sprintf("[%s] 任务已取消", "CANCELLED"), call. = FALSE)
  invisible(FALSE)
}

.hf_stage <- function(ctx, name, pct, msg, fn) {
  .hf_check_cancel(ctx)
  .hf_emit(ctx, name, pct, msg)
  r <- tryCatch(fn(), error = function(e) {
    ## 保留内层错误码（TOOL_FAILED / CANCELLED / INVALID_HMM ...），
    ## 不能一律拍平成 STAGE_ERROR —— 否则"工具失败"无法与"阶段内部错误"区分。
    m <- conditionMessage(e)
    code <- if (grepl("^\\[[A-Z_]+\\]", m)) sub("^\\[([A-Z_]+)\\].*", "\\1", m) else
      "STAGE_ERROR"
    list(ok = FALSE, error = code, message = m)
  })
  if (!is.list(r)) r <- list(ok = TRUE, result = r)
  r$ok <- isTRUE(r$ok)
  ctx$stages[[name]] <- list(ok = r$ok, error = .hf_or(r$error, ""),
                             message = .hf_or(r$message, msg))
  if (!r$ok) stop(sprintf("[%s] %s", .hf_or(r$error, "STAGE_ERROR"),
                          .hf_or(r$message, msg)), call. = FALSE)
  .hf_emit(ctx, paste0(name, "_done"), pct, .hf_or(r$message, "done"))
  r
}

.hf_stage_input <- function(src, wd, name) {
  if (!file.exists(src)) stop(sprintf("[INPUT_MISSING] %s", src), call. = FALSE)
  dst <- file.path(wd, name)
  same <- identical(normalizePath(src, winslash = "/", mustWork = FALSE),
                    normalizePath(dst, winslash = "/", mustWork = FALSE))
  if (!same && !file.copy(src, dst, overwrite = TRUE))
    stop(sprintf("[INPUT_MISSING] 无法复制输入到任务目录：%s", src), call. = FALSE)
  name
}

.hf_run_tool <- function(ctx, tool, args, out_file = NULL, tag = "",
                         extra = list(), validate_fasta = character()) {
  .hf_check_cancel(ctx)
  call <- c(list(
    tool = tool, args = args, wd = ctx$work,
    task_id = ctx$task_id, out_file = out_file,
    ## 取消统一交给 .hf_cancel_hit()：既认 cancel 标记（按 mtime 排除遗留），
    ## 也认上层 cancel_check 闭包。这样进程轮询与阶段间检查语义完全一致。
    cancel_file = NULL,
    cancel_poll_ms = if (isTRUE(ctx$process_level_cancel)) ctx$params$cancel_poll_ms else NULL,
    cancel_check = if (isTRUE(ctx$process_level_cancel))
      function() .hf_cancel_hit(ctx) else NULL,
    root = ctx$root,
    validate_fasta = validate_fasta
  ), extra)
  r <- do.call(pv_run_external, call)
  ctx$tool_calls[[length(ctx$tool_calls) + 1L]] <- list(
    tool = tool, args = args, ok = isTRUE(r$ok), error = .hf_or(r$error, ""),
    status = .hf_or(r$status, NA_integer_), elapsed_sec = .hf_or(r$elapsed_sec, NA_real_),
    command = .hf_or(r$command, ""), stdout_file = .hf_or(r$stdout_file, ""))
  if (!is.null(r$command) && nzchar(r$command)) ctx$commands <- c(ctx$commands, r$command)
  if (!isTRUE(r$ok)) {
    ctx$process_killed <- isTRUE(r$process_killed)
    stop(sprintf("[TOOL_FAILED] %s %s：%s", tool, .hf_or(r$error, ""),
                 .hf_or(r$message, "")), call. = FALSE)
  }
  r
}

## 公开：模式 A/B 的主入口
##   mode            : "hmm"（已有模型）或 "family"（参考 FASTA 建模型）
##   hmm_files       : 模式 A 的 .hmm 文件路径向量（可多个）
##   reference_fasta : 模式 B 的参考家族蛋白 FASTA
##   proteomes       : 命名字符向量/列表，names = 物种名，values = 蛋白组 FASTA 路径
##   params          : list，见 hf_default_params()
##   task_id         : NULL 时由阶段 D 生成唯一 ID
##   progress        : function(step, pct, message) 进度回调
##   cleanup         : 成功后清理中间文件（失败一律不清理）
##   cancel_check    : 可选回调，返回 TRUE 表示请求取消
hf_run <- function(mode = c("hmm", "family"),
                   hmm_files = character(), reference_fasta = NULL,
                   proteomes = NULL, params = list(), task_id = NULL,
                   progress = NULL, cleanup = TRUE, cancel_check = NULL,
                   root = NULL) {
  mode <- match.arg(mode)
  .hf_check_root <- NULL
  t_start <- Sys.time()

  ## --- ctx：全部状态放进独立环境，函数之间不靠全局变量传递 ---
  ctx <- new.env(parent = emptyenv())
  ctx$mode <- mode; ctx$root <- .hf_or(root, pv_get_root())
  ctx$progress <- progress; ctx$cancel_check <- cancel_check
  ctx$started <- t_start; ctx$ok <- FALSE; ctx$error <- NULL; ctx$message <- ""
  ctx$cancelled <- FALSE; ctx$process_killed <- FALSE
  ctx$stages <- list(); ctx$tool_calls <- list(); ctx$commands <- character(0)
  ctx$warnings <- character(0); ctx$counts <- list()
  ctx$seq_hits <- NULL; ctx$dom_hits <- NULL; ctx$model_files <- character(0)
  ctx$proteome_tables <- list(); ctx$files <- list()

  np <- hf_normalize_params(params)
  if (!isTRUE(np$ok)) {
    ctx$error <- "BAD_PARAMS"; ctx$message <- paste(np$errors, collapse = "; ")
    ## 仍需一个可用的结果目录来落盘诊断
    ctx$params <- hf_default_params()
  } else ctx$params <- np$params
  ctx$process_level_cancel <- isTRUE(ctx$params$cancel_poll_ms > 0)

  ## --- 任务目录：复用阶段 D 的 pv_get_task_tmpdir（唯一 task_id、独立隔离）---
  td <- tryCatch(pv_get_task_tmpdir(task_id, root = ctx$root),
                 error = function(e) NULL)
  if (is.null(td)) {
    return(list(ok = FALSE, error = "ROOT_NOT_FOUND",
                message = "无法创建阶段 D 任务目录", task_id = task_id))
  }
  ctx$task_id <- attr(td, "task_id")
  ctx$task_dir <- td
  ctx$work <- file.path(td, .HF_CFG$work_subdir)
  ctx$results <- file.path(td, .HF_CFG$results_subdir)
  ctx$raw <- file.path(ctx$results, .HF_CFG$raw_subdir)
  for (d in c(ctx$work, ctx$results, ctx$raw))
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  ## 不清除 cancel 标记：由 .hf_check_cancel() 按 mtime 判定是否属于本轮
  ## （上一轮同名任务留下的旧标记会被忽略，本轮提交后的取消请求会立即生效）。

  run <- tryCatch({
    if (!isTRUE(np$ok)) stop(sprintf("[BAD_PARAMS] %s", ctx$message), call. = FALSE)
    .hf_execute(ctx, mode = mode, hmm_files = hmm_files,
                reference_fasta = reference_fasta, proteomes = proteomes)
    TRUE
  }, error = function(e) {
    msg <- conditionMessage(e)
    ctx$message <<- msg
    ctx$error <<- if (grepl("^\\[[A-Z_]+\\]", msg))
      sub("^\\[([A-Z_]+)\\].*", "\\1", msg) else "STAGE_ERROR"
    ctx$cancelled <<- grepl("CANCELLED", msg) || file.exists(file.path(ctx$task_dir, "cancel"))
    FALSE
  })

  ctx$ok <- isTRUE(run)
  if (!isTRUE(ctx$ok) && is.null(ctx$seq_hits)) {
    ctx$seq_hits <- .hf_empty(c(.HF_SEQ_COLS, "model_label", "target_name",
                                "query_name", "evidence_level", "protein_id",
                                "species", "model_name"))
    ctx$dom_hits <- .hf_empty(c(.HF_DOM_COLS, "task_id"))
  }
  ## 失败时 METHODS 也要落盘（含部分参数与已执行命令）
  if (!file.exists(file.path(ctx$results, "METHODS.txt")))
    hf_write_methods(ctx$task_id, ctx$results, ctx$params, mode,
                     .hf_or(ctx$model_source_files, ctx$model_files),
                     ctx$commands, ctx$warnings, ctx$seq_hits, ctx$dom_hits)
  if (!isTRUE(ctx$ok))
    ctx$warnings <- c(ctx$warnings, "任务失败：中间文件与日志全部保留供排查")
  hf_write_run_report(ctx)
  if (!isTRUE(ctx$ok)) {
    ## 失败：保留全部诊断文件，明确不清理
  } else if (isTRUE(cleanup)) {
    hf_cleanup_intermediates(ctx$task_id, ctx$work, root = ctx$root)
  }

  list(
    ok = ctx$ok, error = ctx$error, message = ctx$message,
    task_id = ctx$task_id, mode = mode, params = ctx$params,
    task_dir = ctx$task_dir, work_dir = ctx$work, results_dir = ctx$results,
    stages = ctx$stages, tool_calls = ctx$tool_calls, commands = ctx$commands,
    warnings = ctx$warnings, counts = ctx$counts,
    seq_hits = ctx$seq_hits, dom_hits = ctx$dom_hits,
    models = ctx$model_files, files = ctx$files,
    cancelled = ctx$cancelled, process_level_cancel = ctx$process_level_cancel,
    process_killed = ctx$process_killed,
    elapsed_sec = as.numeric(difftime(Sys.time(), t_start, units = "secs"))
  )
}

## 内部：完整流程（按阶段拆分，每阶段前后都检查取消）
.hf_execute <- function(ctx, mode, hmm_files, reference_fasta, proteomes) {
  p <- ctx$params
  W <- ctx$work; R <- ctx$raw

  ## ---------- 阶段 1：输入配置与校验 ----------
  val <- .hf_stage(ctx, "validate_inputs", 5, "校验输入文件", function() {
    if (is.null(proteomes) || !length(proteomes))
      return(list(ok = FALSE, error = "BAD_INPUTS", message = "proteomes 不能为空"))
    nm <- names(proteomes)
    if (is.null(nm) || any(!nzchar(nm)) || anyDuplicated(nm))
      return(list(ok = FALSE, error = "BAD_INPUTS",
                  message = "proteomes 必须有唯一非空的物种名"))
    for (spc in nm) {
      v <- hf_validate_proteome(as.character(proteomes[[spc]]), label = spc)
      if (!isTRUE(v$ok))
        return(list(ok = FALSE, error = "INVALID_FASTA",
                    message = paste(v$errors, collapse = "; ")))
      ctx$warnings <- c(ctx$warnings, sprintf("[%s] %s", spc,
                        paste(.hf_or(v$warnings, "(无警告)"), collapse = " ")))
      ctx$proteome_tables[[spc]] <- v$table
    }
    if (identical(mode, "family")) {
      if (is.null(reference_fasta) || length(reference_fasta) != 1L)
        return(list(ok = FALSE, error = "BAD_INPUTS",
                    message = "模式 B 必须给且只给一个 reference_fasta"))
      v <- hf_validate_reference(reference_fasta, min_seqs = p$min_ref_seqs)
      if (!isTRUE(v$ok))
        return(list(ok = FALSE, error = "INVALID_FASTA",
                    message = paste(v$errors, collapse = "; ")))
      ctx$warnings <- c(ctx$warnings, sprintf("[reference] %s",
                        paste(.hf_or(v$warnings, "(无警告)"), collapse = " ")))
    } else {
      if (!length(hmm_files))
        return(list(ok = FALSE, error = "BAD_INPUTS",
                    message = "模式 A 必须给至少一个 .hmm 文件"))
      for (f in hmm_files) {
        v <- hf_validate_hmm(f)
        if (!isTRUE(v$ok))
          return(list(ok = FALSE, error = "INVALID_HMM",
                      message = paste(v$errors, collapse = "; ")))
        ctx$warnings <- c(ctx$warnings, sprintf("[%s] %s", basename(f),
                          paste(.hf_or(v$warnings, "(无警告)"), collapse = " ")))
      }
    }
    list(ok = TRUE, message = sprintf("%d 个物种 / %s", length(proteomes),
                                     if (identical(mode, "family")) "参考 FASTA" else
                                       sprintf("%d 个 HMM 文件", length(hmm_files))))
  })

  ## ---------- 阶段 2：把所有输入 stage 进任务目录（纯文件名）----------
  .hf_stage(ctx, "stage_inputs", 10, "复制输入到任务独立目录（纯文件名）", function() {
    staged <- list()
    for (spc in names(proteomes))
      staged[[spc]] <- .hf_stage_input(as.character(proteomes[[spc]]), W,
                                       paste0("proteome_", .pv_safe_task_id(spc), ".faa"))
    ctx$staged_proteomes <- staged
    if (identical(mode, "family")) {
      ctx$staged_reference <- .hf_stage_input(reference_fasta, W, "reference.faa")
      ctx$model_files <- "family.hmm"
      ctx$hmm_source_files <- sprintf("family.hmm (built from %s)", basename(reference_fasta))
      ctx$model_source_files <- ctx$hmm_source_files
    } else {
      ctx$staged_hmm <- character(0)
      for (i in seq_along(hmm_files))
        ctx$staged_hmm <- c(ctx$staged_hmm,
                            .hf_stage_input(hmm_files[i], W, sprintf("model_%02d.hmm", i)))
      ctx$model_files <- ctx$staged_hmm
      ctx$hmm_source_files <- as.character(hmm_files)
      ctx$model_source_files <- as.character(hmm_files)
    }
    ## 结果自包含：把 HMM 模型原文也复制进 results/models/（模式 A 为输入模型，
    ## 模式 B 在 hmmbuild 后再复制），保证任何一行结果都能追到模型本身。
    dir.create(file.path(ctx$results, "models"), recursive = TRUE, showWarnings = FALSE)
    if (!identical(mode, "family"))
      for (f in ctx$staged_hmm)
        file.copy(file.path(W, f), file.path(ctx$results, "models", f), overwrite = TRUE)
    list(ok = TRUE, message = "输入已按纯文件名 stage")
  })

  ## ---------- 模式 B：MAFFT -> Stockholm -> hmmbuild ----------
  if (identical(mode, "family")) {
    .hf_stage(ctx, "mafft", 20, "MAFFT 多序列比对", function() {
      ## 进入 MAFFT 前再次硬校验（阶段 D 的 pv_validate_fasta 也由统一接口调用）
      v <- pv_validate_fasta(file.path(W, ctx$staged_reference), min_seqs = p$min_ref_seqs)
      if (!isTRUE(v$ok))
        return(list(ok = FALSE, error = "INVALID_FASTA",
                    message = paste(v$errors, collapse = "; ")))
      r <- .hf_run_tool(ctx, "mafft",
                        c(p$mafft_extra_args, ctx$staged_reference),
                        out_file = "reference.aln.faa", tag = "mafft",
                        validate_fasta = file.path(W, ctx$staged_reference),
                        extra = list(stdout_file = file.path(W, "mafft.stdout"),
                                     stderr_file = file.path(W, "mafft.stderr"),
                                     timeout = 600))
      if (!file.exists(file.path(R, "reference.aln.faa")))
        file.copy(file.path(W, "reference.aln.faa"), file.path(R, "reference.aln.faa"))
      list(ok = TRUE, message = sprintf("MAFFT 完成 %.1fs", r$elapsed_sec))
    })

    .hf_stage(ctx, "validate_alignment", 35, "校验比对结果", function() {
      v <- hf_validate_alignment(file.path(W, "reference.aln.faa"))
      if (!isTRUE(v$ok))
        return(list(ok = FALSE, error = "INVALID_ALIGNMENT",
                    message = paste(v$errors, collapse = "; ")))
      ctx$warnings <- c(ctx$warnings, paste(v$warnings, collapse = " "))
      list(ok = TRUE, message = sprintf("%d 条序列 / 宽度 %d", v$n_seq, v$width))
    })

    .hf_stage(ctx, "stockholm", 45, "转换合法 Stockholm 1.0", function() {
      s <- hf_fasta_to_stockholm(file.path(W, "reference.aln.faa"),
                                 file.path(W, "reference.sto"))
      if (!isTRUE(s$ok))
        return(list(ok = FALSE, error = "STOCKHOLM_FAILED",
                    message = paste(.hf_or(s$errors, "未知错误"), collapse = "; ")))
      file.copy(file.path(W, "reference.sto"), file.path(R, "reference.sto"),
                overwrite = TRUE)
      list(ok = TRUE, message = sprintf("%d 条 / %d 列 Stockholm", s$n_seq, s$width))
    })

    .hf_stage(ctx, "hmmbuild", 55, "hmmbuild 构建 profile HMM", function() {
      r <- .hf_run_tool(ctx, "hmmbuild",
                        c("--amino", "-n", "PanVariomeFamily",
                          "family.hmm", "reference.sto"),
                        out_file = "family.hmm", tag = "hmmbuild",
                        extra = list(stdout_file = file.path(W, "hmmbuild.stdout"),
                                     stderr_file = file.path(W, "hmmbuild.stderr"),
                                     timeout = 300))
      if (!file.exists(file.path(R, "family.hmm")))
        file.copy(file.path(W, "family.hmm"), file.path(R, "family.hmm"))
      file.copy(file.path(W, "family.hmm"),
                file.path(ctx$results, "models", "family.hmm"), overwrite = TRUE)
      list(ok = TRUE, message = sprintf("hmmbuild 完成 %.1fs", r$elapsed_sec))
    })
  }

  ## ---------- 阶段：hmmstat 校验全部模型（真实进程，不只看文件存在）----------
  .hf_stage(ctx, "validate_models", 62, "hmmstat 校验 HMM 模型", function() {
    hs <- data.frame()
    for (i in seq_along(ctx$model_files)) {
      f <- ctx$model_files[i]
      so <- file.path(W, sprintf("hmmstat_%02d.stdout", i))
      se <- file.path(W, sprintf("hmmstat_%02d.stderr", i))
      r <- .hf_run_tool(ctx, "hmmstat", f, tag = "hmmstat",
                        extra = list(stdout_file = so, stderr_file = se, timeout = 120))
      t <- hf_parse_hmmstat(.hf_or(r$stdout_file, so))
      if (!nrow(t))
        return(list(ok = FALSE, error = "INVALID_HMM",
                    message = sprintf("hmmstat 未能解析 %s 的模型长度", f)))
      t$model_file <- f
      hs <- rbind(hs, t)
      file.copy(so, file.path(R, sprintf("hmmstat_%02d.stdout", i)), overwrite = TRUE)
    }
    ctx$hmmstat <- hs
    v <- hf_validate_hmm(file.path(W, ctx$model_files[1L]))
    if (!isTRUE(v$ok))
      return(list(ok = FALSE, error = "INVALID_HMM",
                  message = paste(v$errors, collapse = "; ")))
    list(ok = TRUE, message = sprintf("%d 个模型通过 hmmstat", sum(!is.na(hs$M))))
  })

  ## ---------- 阶段：逐（模型文件 × 物种）hmmsearch ----------
  .hf_stage(ctx, "hmmsearch", 70, "hmmsearch 搜索各物种蛋白组", function() {
    all_seq <- list(); all_dom <- list(); nsearch <- 0L
    n_total <- max(1L, length(ctx$model_files) * length(ctx$staged_proteomes))
    for (mi in seq_along(ctx$model_files)) {
      mf <- ctx$model_files[mi]
      meta <- hf_parse_hmm_file(file.path(W, mf))
      ml <- setNames(meta$length, meta$name)
      mlabel <- if (length(meta$name)) paste(meta$name, collapse = ",") else basename(mf)
      for (spc in names(ctx$staged_proteomes)) {
        ## 阶段内细粒度进度：界面要显示「当前处理的物种和模型」。
        ## 只发事件、不写 ctx$stages —— 阶段边界仍由 .hf_stage() 记录，
        ## 阶段 E 的 stages 语义与顺序完全不变。
        .hf_emit(ctx, "hmmsearch", 70 + 18 * nsearch / n_total,
                 sprintf("模型 %s × 物种 %s（%d/%d）", mlabel, spc,
                         nsearch + 1L, n_total))
        pf <- ctx$staged_proteomes[[spc]]
        tag <- sprintf("s%02d_%s", mi, .pv_safe_task_id(spc))
        tbl_n <- paste0(tag, ".tblout")
        dom_n <- paste0(tag, ".domtblout")
        so <- file.path(W, paste0(tag, ".stdout"))
        se <- file.path(W, paste0(tag, ".stderr"))
        args <- c("--tblout", tbl_n, "--domtblout", dom_n, "--notextw",
                  "-E", format(p$report_evalue, scientific = FALSE, trim = TRUE),
                  "--domE", format(p$report_dom_evalue, scientific = FALSE, trim = TRUE),
                  "--cpu", as.character(p$cpu), mf, pf)
        r <- .hf_run_tool(ctx, "hmmsearch", args, out_file = dom_n, tag = tag,
                          extra = list(stdout_file = so, stderr_file = se,
                                       timeout = 1800))
        ## 原始 HMMER 输出全部保留
        for (f in c(tbl_n, dom_n)) {
          src <- file.path(W, f)
          if (file.exists(src)) file.copy(src, file.path(R, f), overwrite = TRUE)
        }
        if (file.exists(so)) file.copy(so, file.path(R, basename(so)), overwrite = TRUE)
        if (file.exists(se)) file.copy(se, file.path(R, basename(se)), overwrite = TRUE)
        .hf_emit(ctx, "parse", 70 + 18 * (nsearch + 0.5) / n_total,
                 sprintf("解析 %s × %s 的 tblout / domtblout", mlabel, spc))
        tp <- hf_parse_tblout(file.path(W, tbl_n))
        dp <- hf_parse_domtblout(file.path(W, dom_n))
        if (length(dp$errors)) ctx$warnings <- c(ctx$warnings, dp$errors)
        z <- hf_build_hits(tp$table, dp$table, species = spc,
                           model_file = if (!is.null(ctx$hmm_source_files))
                             ctx$hmm_source_files[mi] else basename(mf),
                           model_lengths = ml, params = p,
                           raw_output = file.path(.HF_CFG$raw_subdir, dom_n),
                           source_fasta = as.character(proteomes[[spc]]))
        ## 用 rep(..., nrow) 而不是标量：无命中时是 0 行表
        z$sequence_hits$task_id <- rep(ctx$task_id, nrow(z$sequence_hits))
        z$domain_hits$task_id <- rep(ctx$task_id, nrow(z$domain_hits))
        all_seq[[length(all_seq) + 1L]] <- z$sequence_hits
        all_dom[[length(all_dom) + 1L]] <- z$domain_hits
        nsearch <- nsearch + 1L
      }
    }
    ctx$seq_hits <- if (length(all_seq)) do.call(.hf_rbind_fill, all_seq) else
      .hf_empty(c(.HF_SEQ_COLS, "target_name", "query_name", "protein_id"))
    ctx$dom_hits <- if (length(all_dom)) do.call(.hf_rbind_fill, all_dom) else
      .hf_empty(c(.HF_DOM_COLS, "task_id"))
    list(ok = TRUE, message = sprintf("%d 次 hmmsearch；%d 序列级 / %d domain 行",
                                     nsearch, nrow(ctx$seq_hits), nrow(ctx$dom_hits)))
  })

  ## ---------- 阶段：导出 ----------
  .hf_stage(ctx, "export", 92, "导出结果 / METHODS / run_report", function() {
    ctx$files <- hf_export_results(
      ctx$task_id, ctx$results, ctx$seq_hits, ctx$dom_hits,
      ctx$proteome_tables, .hf_or(ctx$model_source_files, ctx$model_files),
      ctx$params, mode, ctx$commands, ctx$warnings)
    ctx$counts <- list(
      sequence_hits = nrow(ctx$seq_hits), domain_hits = nrow(ctx$dom_hits),
      high_confidence = sum(ctx$seq_hits$evidence_level == "high_confidence"),
      partial_domain = sum(ctx$seq_hits$evidence_level == "partial_domain"),
      low_confidence = sum(ctx$seq_hits$evidence_level == "low_confidence"))
    miss <- .HF_CFG$required_outputs[
      !file.exists(file.path(ctx$results, .HF_CFG$required_outputs))]
    ## run_report 由 hf_run() 在最后写，这里只校验其余项
    miss <- setdiff(miss, "run_report.txt")
    if (length(miss))
      return(list(ok = FALSE, error = "EXPORT_FAILED",
                  message = paste("缺失输出：", paste(miss, collapse = ", "))))
    list(ok = TRUE, message = sprintf("导出完成：%d 个必需文件", length(.HF_CFG$required_outputs)))
  })
  invisible(TRUE)
}

## 列数不一致时按列名合并（补 NA），避免多次 hmmsearch 结果 rbind 报错
##
## 注意：补齐必须按 nrow(d) 复制。用标量 NA 时，若某次 hmmsearch 零命中
## （d 是 0 行 data.frame），`d[[n]] <- NA` 会抛
## "replacement has 1 row, data has 0"，把「某个物种没有命中」变成整个任务失败
## —— 阶段 G 的「多模型 × 多物种」用例就是这么暴露出来的。
.hf_rbind_fill <- function(...) {
  ds <- list(...)
  if (!length(ds)) return(NULL)
  cols <- unique(unlist(lapply(ds, names)))
  out <- do.call(rbind, lapply(ds, function(d) {
    nr <- nrow(d)
    for (n in setdiff(cols, names(d))) d[[n]] <- rep(NA, nr)
    d[, cols, drop = FALSE]
  }))
  rownames(out) <- NULL
  out
}

## 公开：中间文件清理（只删白名单外的临时文件；结果与诊断文件一律保留）
##   刻意不调用 pv_cleanup_task_tmpdir()：阶段 D 该函数 keep_logs=TRUE 会删除
##   .faa/.hmm/.csv/.domtblout 等结果文件（见 docs/stageE_interface_audit.md §3.4）。
hf_cleanup_intermediates <- function(task_id, work_dir, root = NULL) {
  if (is.null(work_dir) || !dir.exists(work_dir)) return(invisible(list(removed = 0L)))
  keep <- c("tool_log.jsonl", "cancel")
  files <- list.files(work_dir, all.files = TRUE, no.. = TRUE, recursive = FALSE)
  ## 保留：日志、所有 stdout/stderr、原始表、比对/HMM/Stockholm、worker 诊断
  keep_pat <- "\\.(jsonl|stdout|stderr|tblout|domtblout|faa|sto|hmm|rds|pid|done|R|txt|log)$"
  rm <- setdiff(files, keep)
  rm <- rm[!grepl(keep_pat, rm)]
  for (f in rm) {
    p <- file.path(work_dir, f)
    if (dir.exists(p)) unlink(p, recursive = TRUE) else unlink(p)
  }
  invisible(list(removed = length(rm), kept = length(files) - length(rm), dir = work_dir))
}

## 公开：请求取消（写阶段 D 的 cancel 标记；父进程轮询后会真实杀进程树）
hf_cancel <- function(task_id, root = NULL) {
  r <- .hf_or(root, pv_get_root())
  invisible(pv_request_cancel(task_id, root = r))
}

## 公开：列出某任务的结果目录
hf_results_dir <- function(task_id, root = NULL) {
  file.path(pv_get_task_tmpdir(task_id, create = FALSE, root = .hf_or(root, pv_get_root())),
            .HF_CFG$results_subdir)
}
