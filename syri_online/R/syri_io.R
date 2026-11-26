## =============================================================================
##  syri_io.R  --  SYRI .out 文件的发现、解析、汇总与缓存
##
##  SYRI .out 固定 12 列、无表头、制表符分隔，缺失值写作 "-"：
##    1 ChrA    2 StartA   3 EndA    4 RefSeq   5 AltSeq
##    6 ChrB    7 StartB   8 EndB    9 ID      10 Parent  11 Type  12 DupType
##
##  ChrA 为 "-"（读入后是 NA）的记录表示「非参考基因组一侧的未比对区」，
##  这类记录只存在于 .out，VCF 表达不了。
## =============================================================================

SYRI_COLNAMES <- c("ChrA", "StartA", "EndA", "RefSeq", "AltSeq",
                   "ChrB", "StartB", "EndB", "ID", "Parent", "Type", "DupType")

## ---- 变异类型分四大类 --------------------------------------------------------
SYRI_SR  <- c("SYN", "INV", "TRANS", "INVTR", "DUP", "INVDP", "HDR")
SYRI_AL  <- c("SYNAL", "INVAL", "TRANSAL", "INVTRAL", "DUPAL", "INVDPAL")
SYRI_SHV <- c("SNP", "INS", "DEL", "CPG", "CPL", "TDM")
SYRI_CLASS_LEVELS <- c("SR", "AL", "ShV", "NOTAL", "Other")

SYRI_CLASS_OF <- c(stats::setNames(rep("SR",    length(SYRI_SR)),  SYRI_SR),
                   stats::setNames(rep("AL",    length(SYRI_AL)),  SYRI_AL),
                   stats::setNames(rep("ShV",   length(SYRI_SHV)), SYRI_SHV),
                   NOTAL = "NOTAL")

## 界面用的中文说明
SYRI_TYPE_LABEL <- c(
  SYN      = "SYN syntenic region",
  INV      = "INV inversion",
  TRANS    = "TRANS translocation",
  INVTR    = "INVTR inverted translocation",
  DUP      = "DUP duplication",
  INVDP    = "INVDP inverted duplication",
  HDR      = "HDR highly diverged region",
  SYNAL    = "SYNAL syntenic alignment",
  INVAL    = "INVAL inverted alignment",
  TRANSAL  = "TRANSAL translocation alignment",
  INVTRAL  = "INVTRAL inverted translocation alignment",
  DUPAL    = "DUPAL duplication alignment",
  INVDPAL  = "INVDPAL inverted duplication alignment",
  SNP      = "SNP single-base variant",
  INS      = "INS insertion",
  DEL      = "DEL deletion",
  CPG      = "CPG copy gain",
  CPL      = "CPL copy loss",
  TDM      = "TDM tandem duplication",
  NOTAL    = "NOTAL unaligned region")

SYRI_CLASS_LABEL <- c(SR = "SR structural rearrangement", AL = "AL alignment block",
                      ShV = "ShV short variant", NOTAL = "NOTAL unaligned region", Other = "Other")

## 界面里类型勾选框的显示顺序：先结构重排，再短变异，再比对块，最后未比对区
SYRI_TYPE_DISPLAY_ORDER <- c(SYRI_SR, SYRI_SHV, SYRI_AL, "NOTAL")

## 长度密度曲线的默认勾选类型
SYRI_DEFAULT_TYPES <- c("DUP", "INS", "DEL", "INV", "TRANS")

## B 侧未比对区在按染色体汇总时的占位标签
SYRI_UNPLACED <- "(B unaligned)"

SYRI_DEFAULT_PATTERN <- "\\.out$"


## ---- 小工具 ----------------------------------------------------------------

syri_class <- function(type) {
  out <- unname(SYRI_CLASS_OF[as.character(type)])
  out[is.na(out)] <- "Other"
  out
}

## 由文件名推断样本名： zs_HTR001syri.out -> zs_HTR001 ; syri.out -> syri
syri_sample_name <- function(path) {
  b0 <- basename(path)
  b  <- sub("\\.gz$", "", b0, ignore.case = TRUE)
  b  <- sub("\\.(out|txt|tsv)$", "", b, ignore.case = TRUE)   # 只去掉扩展名
  b2 <- sub("syri$", "", b, ignore.case = TRUE)               # 再去掉冗余的 syri 后缀
  b2 <- sub("[_.[:space:]-]+$", "", b2)
  ifelse(nzchar(b2), b2, b)                                   # 若被清空则退回 b
}

## 列出目录下待分析的 .out 文件（只做 list.files + file.size，开销可忽略）
syri_find_files <- function(dir, pattern = SYRI_DEFAULT_PATTERN, recursive = FALSE) {
  if (is.null(dir) || length(dir) != 1L || is.na(dir) || !nzchar(dir)) return(character(0))
  if (!dir.exists(dir)) return(character(0))
  pat <- if (is.null(pattern) || !nzchar(pattern)) SYRI_DEFAULT_PATTERN else pattern
  f <- tryCatch(
    list.files(dir, pattern = pat, full.names = TRUE, recursive = isTRUE(recursive),
               ignore.case = TRUE, all.files = FALSE),
    error = function(e) character(0))
  if (!length(f)) return(character(0))
  f <- f[!dir.exists(f)]
  sz <- suppressWarnings(file.size(f))
  f[!is.na(sz) & sz > 0]
}

## ---- 缓存 ------------------------------------------------------------------
## 以「用途|绝对路径|大小|修改时间」为键，文件一变键就变，自动失效。
.syri_cache <- new.env(parent = emptyenv())

syri_cache_key <- function(path, what) {
  fi <- file.info(path)
  paste(what,
        normalizePath(path, winslash = "/", mustWork = FALSE),
        fi$size, as.numeric(fi$mtime), sep = "|")
}
syri_cache_get <- function(key) {
  if (exists(key, envir = .syri_cache, inherits = FALSE)) get(key, envir = .syri_cache) else NULL
}
syri_cache_set <- function(key, value) assign(key, value, envir = .syri_cache)
syri_cache_clear <- function() {
  if (length(ls(.syri_cache))) rm(list = ls(.syri_cache), envir = .syri_cache)
  invisible(TRUE)
}


## ---- 变异长度的统一定义 ------------------------------------------------------
## 不能直接用参考跨度 EndA - StartA + 1：
##   * SYRI 对 INS 把 StartA/EndA 写成同一个锚点位置，参考跨度恒为 1，
##     真正的插入长度只存在于 AltSeq 里（本数据中 1 ~ 99,381 bp）；
##   * DEL 的参考跨度比实际缺失碱基数多 1。
## 所以 ShV 按等位基因差计算，其余类型用参考基因组上的跨度：
##   SNP -> 1；DEL -> nchar(RefSeq) - nchar(AltSeq)；INS -> nchar(AltSeq) - nchar(RefSeq)
## 注意：nchar(NA) 在 R 里返回 2 而不是 NA，缺失判断必须用原始列。
.syri_variant_len <- function(type, start, end, ref, alt) {
  ty  <- as.character(type)
  len <- as.numeric(end) - as.numeric(start) + 1

  has_allele <- !is.na(ref) & !is.na(alt)
  nR <- nchar(ref)
  nA <- nchar(alt)

  i_snp <- ty == "SNP"
  i_del <- ty == "DEL" & has_allele
  i_ins <- ty == "INS" & has_allele

  len[i_snp] <- 1
  len[i_del] <- nR[i_del] - nA[i_del]
  len[i_ins] <- nA[i_ins] - nR[i_ins]

  len[!is.na(len) & len <= 0] <- NA_real_
  len
}


## ---- 分层读取 ---------------------------------------------------------------

## 保证坐标列是数值型（fread 的类型推断在极端文件上可能给出 character）
.syri_coerce_numeric <- function(dt, cols) {
  for (cl in cols) {
    if (!is.null(dt[[cl]]) && !is.numeric(dt[[cl]])) {
      data.table::set(dt, j = cl, value = suppressWarnings(as.numeric(dt[[cl]])))
    }
  }
  invisible(dt)
}

## 第一层：扫描用的列。为了把长度算对，必须带上 RefSeq/AltSeq，
## 算完 Len 后立刻把两个序列列删掉以释放内存。
## 实测 267 MB 文件读取 + 聚合约 2 s、峰值约 130 MB。
syri_read_slim <- function(path) {
  dt <- suppressWarnings(data.table::fread(
    path, sep = "\t", header = FALSE,
    select = c(1L, 2L, 3L, 4L, 5L, 11L, 12L),
    col.names = c("ChrA", "StartA", "EndA", "RefSeq", "AltSeq", "Type", "DupType"),
    na.strings = c("-", "."),
    showProgress = FALSE, data.table = TRUE))
  .syri_coerce_numeric(dt, c("StartA", "EndA"))
  dt[, Len := .syri_variant_len(Type, StartA, EndA, RefSeq, AltSeq)]
  dt[, c("RefSeq", "AltSeq") := NULL]
  dt
}

## 第二层：完整 10 列（不含 RefSeq/AltSeq），仅在需要看结构变异明细时调用
syri_read_detail <- function(path) {
  dt <- suppressWarnings(data.table::fread(
    path, sep = "\t", header = FALSE,
    select = c(1L, 2L, 3L, 6L, 7L, 8L, 9L, 10L, 11L, 12L),
    col.names = c("ChrA", "StartA", "EndA", "ChrB", "StartB", "EndB",
                  "ID", "Parent", "Type", "DupType"),
    na.strings = c("-", "."),
    showProgress = FALSE, data.table = TRUE))
  .syri_coerce_numeric(dt, c("StartA", "EndA", "StartB", "EndB"))
  dt
}

## 第三层：只保留长度，供长度密度曲线使用。
## 返回具名 list：类型 -> 整数长度向量。实测约 0.73 s / 峰值 118 MB，
## 但缓存下来的只是长度向量本身（本数据约 13 MB），比缓存原始列小得多。
syri_read_lengths <- function(path, use_cache = TRUE) {
  key <- syri_cache_key(path, "len")
  if (isTRUE(use_cache)) {
    hit <- syri_cache_get(key)
    if (!is.null(hit)) return(hit)
  }
  dt <- suppressWarnings(data.table::fread(
    path, sep = "\t", header = FALSE,
    select = c(2L, 3L, 4L, 5L, 11L),
    col.names = c("StartA", "EndA", "RefSeq", "AltSeq", "Type"),
    na.strings = c("-", "."),
    showProgress = FALSE, data.table = TRUE))
  .syri_coerce_numeric(dt, c("StartA", "EndA"))

  len <- .syri_variant_len(dt$Type, dt$StartA, dt$EndA, dt$RefSeq, dt$AltSeq)
  ty  <- as.character(dt$Type)
  keep <- !is.na(len) & len > 0 & !is.na(ty)
  len  <- len[keep]
  ## 基因组长度的量级远小于 2^31，用整数存储省一半内存；超大跨度则退回 double
  if (length(len) && max(len) <= .Machine$integer.max) len <- as.integer(len)

  out <- split(len, ty[keep])
  syri_cache_set(key, out)
  out
}


## ---- 单个文件的汇总扫描（第一层） -------------------------------------------
## 返回值只是一个纯 list，仅含聚合结果（几十 KB），可以长期缓存。
syri_scan_file <- function(path, use_cache = TRUE) {
  key <- syri_cache_key(path, "scan")
  if (isTRUE(use_cache)) {
    hit <- syri_cache_get(key)
    if (!is.null(hit)) { hit$from_cache <- TRUE; return(hit) }
  }

  res <- tryCatch({
    fi <- file.info(path)
    dt <- syri_read_slim(path)
    dt[, Class := syri_class(Type)]
    ## SNP 不纳入分析（见 gb_util.R 的 GB_DROP_SNP）：这里只留条数，后面的类型计数、
    ## 染色体分布、长度汇总一律不含 SNP，才能与索引库/看板的口径对齐。
    n_raw <- nrow(dt)
    n_snp <- if (isTRUE(get0("GB_DROP_SNP", ifnotfound = TRUE))) sum(dt$Type == "SNP", na.rm = TRUE) else 0L
    if (n_snp > 0L) dt <- dt[Type != "SNP"]
    n <- nrow(dt)

    ## 类型计数
    by_type <- dt[, .(N = .N), keyby = .(Class, Type)][order(-N)]

    ## 大类计数
    by_class <- dt[, .(N = .N), keyby = Class]
    by_class[, Class := factor(Class, levels = SYRI_CLASS_LEVELS)]
    by_class <- by_class[order(Class)][, Class := as.character(Class)]

    ## 按参考染色体 × 类型
    chr <- dt$ChrA
    chr[is.na(chr)] <- SYRI_UNPLACED
    by_chr <- data.table::data.table(ChrA = chr, Type = dt$Type, Class = dt$Class)[
      , .(N = .N), keyby = .(ChrA, Class, Type)]

    ## DupType 计数
    by_dup <- dt[!is.na(DupType), .(N = .N), keyby = DupType][order(-N)]

    ## 长度（用 .syri_variant_len 的统一定义，与密度曲线一致）
    len  <- dt$Len
    keep <- !is.na(len) & len > 0
    ld   <- data.table::data.table(Type = dt$Type[keep], Class = dt$Class[keep], Len = len[keep])

    len_summary <- ld[, .(N = .N,
                          Min = min(Len),
                          Q1 = as.numeric(stats::quantile(Len, 0.25)),
                          Median = as.numeric(stats::median(Len)),
                          Q3 = as.numeric(stats::quantile(Len, 0.75)),
                          Max = max(Len),
                          TotalBp = sum(Len)),
                      keyby = .(Class, Type)][order(-N)]

    list(ok = TRUE, message = "",
         path = path,
         sample = syri_sample_name(path),
         file = basename(path),
         size_mb = round(fi$size / 1024^2, 1),
         mtime = fi$mtime,
         n_records = n,
         n_raw = n_raw,
         n_snp = as.integer(n_snp),
         by_type = by_type,
         by_class = by_class,
         by_chr = by_chr,
         by_dup = by_dup,
         len_summary = len_summary,
         from_cache = FALSE)
  }, error = function(e) {
    list(ok = FALSE, message = conditionMessage(e),
         path = path, sample = syri_sample_name(path), file = basename(path),
         size_mb = round(suppressWarnings(file.size(path)) / 1024^2, 1),
         mtime = NA, n_records = 0L, n_raw = 0L, n_snp = 0L,
         by_type = NULL, by_class = NULL, by_chr = NULL,
         by_dup = NULL, len_summary = NULL,
         from_cache = FALSE)
  })

  ## use_cache = FALSE 表示「绕过缓存重新读」，但结果仍要回写缓存
  if (isTRUE(res$ok)) syri_cache_set(key, res)
  res
}


## ---- 结构变异 / 比对块 / 未比对区 明细（第二层，按需） ----------------------
syri_read_detail_filtered <- function(path, classes = c("SR", "AL", "NOTAL"),
                                      use_cache = TRUE) {
  key <- syri_cache_key(path, paste0("detail:", paste(sort(classes), collapse = ",")))
  if (isTRUE(use_cache)) {
    hit <- syri_cache_get(key)
    if (!is.null(hit)) return(hit)
  }
  dt <- syri_read_detail(path)
  dt[, Class := syri_class(Type)]
  dt <- dt[Class %in% classes]
  dt[, Span := as.numeric(EndA) - as.numeric(StartA) + 1]
  data.table::setcolorder(dt, c("Class", "Type", "ChrA", "StartA", "EndA",
                                "Span", "ChrB", "StartB", "EndB", "ID", "Parent", "DupType"))
  syri_cache_set(key, dt)   # 同样：绕过缓存时也要回写
  dt
}


## 第四层：坐标 + ID + 长度，供基因区域注释使用。
## 需要 ID 才能把注释结果对应回具体变异；同时算好 Len，
## 这样注释可以沿用与图一致的类型勾选和长度过滤。
## RefSeq / AltSeq 只在算长度时用一下，算完立即释放。
syri_read_positions <- function(path, use_cache = TRUE) {
  key <- syri_cache_key(path, "pos")
  if (isTRUE(use_cache)) {
    hit <- syri_cache_get(key)
    if (!is.null(hit)) return(hit)
  }
  dt <- suppressWarnings(data.table::fread(
    path, sep = "\t", header = FALSE,
    select = c(1L, 2L, 3L, 4L, 5L, 9L, 11L),
    col.names = c("ChrA", "StartA", "EndA", "RefSeq", "AltSeq", "ID", "Type"),
    na.strings = c("-", "."),
    showProgress = FALSE, data.table = TRUE))
  .syri_coerce_numeric(dt, c("StartA", "EndA"))
  dt[, Len := .syri_variant_len(Type, StartA, EndA, RefSeq, AltSeq)]
  dt[, c("RefSeq", "AltSeq") := NULL]
  syri_cache_set(key, dt)
  dt
}


## ---- 长度过滤 ----------------------------------------------------------------

## 是否真的在过滤：lo = 1 且无上限视为「不过滤」。
## 这样"把范围设成 1 到不限"不会意外改变 NOTAL 的数字
## （参考基因组上无坐标的记录没有长度，一旦过滤就会被排除）。
syri_is_filtering <- function(lo, hi) {
  (is.finite(lo) && lo > 1) || is.finite(hi)
}

## 按长度区间 [lo, hi] 精确统计每个样本每个类型的条数。
## 过滤后没有长度的记录（ChrA 为空的 B 侧未比对区）会被排除。
syri_count_by_length <- function(len_by_file, types, lo = 1, hi = Inf) {
  if (is.null(len_by_file) || !length(len_by_file)) return(NULL)
  if (is.null(types) || !length(types)) return(NULL)
  rows <- list()
  for (s in names(len_by_file)) {
    per <- len_by_file[[s]]
    if (is.null(per)) next
    for (t in types) {
      v <- per[[t]]
      if (is.null(v) || !length(v)) next
      rows[[length(rows) + 1L]] <- data.table::data.table(
        Sample = s, Type = t, N = sum(v >= lo & v <= hi))
    }
  }
  if (!length(rows)) return(NULL)
  out <- data.table::rbindlist(rows)
  out <- out[N > 0]
  if (!nrow(out)) return(NULL)
  out[, Class := syri_class(Type)]
  out[]
}

## 长度区间内保留了多少条，用于侧栏反馈
syri_len_retained <- function(len_by_file, lo = 1, hi = Inf) {
  if (is.null(len_by_file) || !length(len_by_file)) return(c(kept = 0, total = 0))
  kept <- 0; total <- 0
  for (per in len_by_file) {
    if (is.null(per)) next
    for (v in per) {
      if (is.null(v) || !length(v)) next
      total <- total + length(v)
      kept  <- kept + sum(v >= lo & v <= hi)
    }
  }
  c(kept = kept, total = total)
}


## ---- 跨文件汇总 -------------------------------------------------------------

## 全部文件的按类型长表：Sample / File / Class / Type / N
syri_bind_types <- function(results) {
  results <- Filter(function(x) isTRUE(x$ok), results)
  if (!length(results)) return(NULL)
  out <- data.table::rbindlist(lapply(results, function(x) {
    d <- data.table::copy(x$by_type)
    d[, `:=`(Sample = x$sample, File = x$file)]
    d
  }), use.names = TRUE, fill = TRUE)
  data.table::setcolorder(out, c("Sample", "File", "Class", "Type", "N"))
  out[]
}

## 全部文件的按大类长表
syri_bind_classes <- function(results) {
  results <- Filter(function(x) isTRUE(x$ok), results)
  if (!length(results)) return(NULL)
  out <- data.table::rbindlist(lapply(results, function(x) {
    d <- data.table::copy(x$by_class)
    d[, `:=`(Sample = x$sample, File = x$file)]
    d
  }), use.names = TRUE, fill = TRUE)
  out[]
}

## 全部文件的按染色体长表
syri_bind_chr <- function(results) {
  results <- Filter(function(x) isTRUE(x$ok), results)
  if (!length(results)) return(NULL)
  out <- data.table::rbindlist(lapply(results, function(x) {
    d <- data.table::copy(x$by_chr)
    d[, Sample := x$sample]
    d
  }), use.names = TRUE, fill = TRUE)
  out[]
}

## 全部文件的长度汇总
syri_bind_lensummary <- function(results) {
  results <- Filter(function(x) isTRUE(x$ok), results)
  if (!length(results)) return(NULL)
  out <- data.table::rbindlist(lapply(results, function(x) {
    d <- data.table::copy(x$len_summary)
    d[, Sample := x$sample]
    d
  }), use.names = TRUE, fill = TRUE)
  out[]
}

## 宽表：Class + Type 为行，每个样本一列，外加合计与占比
syri_type_matrix <- function(long) {
  if (is.null(long) || !nrow(long)) return(NULL)
  w <- data.table::dcast(long, Class + Type ~ Sample, value.var = "N",
                         fun.aggregate = sum, fill = 0)
  num_cols <- setdiff(names(w), c("Class", "Type"))
  w[, Total := rowSums(.SD), .SDcols = num_cols]
  w[, Pct := round(100 * Total / sum(Total), 4)]
  w[order(-Total)]
}

## 全样本总计（用于指标卡）
syri_grand_totals <- function(results) {
  ok <- Filter(function(x) isTRUE(x$ok), results)
  bc <- syri_bind_classes(ok)
  get_n <- function(cl) if (is.null(bc)) 0L else sum(bc[Class == cl]$N)
  list(n_files   = length(ok),
       n_failed  = length(results) - length(ok),
       n_records = sum(vapply(ok, function(x) x$n_records, numeric(1))),
       n_raw     = sum(vapply(ok, function(x) if (is.null(x$n_raw)) x$n_records else x$n_raw, numeric(1))),
       n_snp     = sum(vapply(ok, function(x) if (is.null(x$n_snp)) 0L else x$n_snp, numeric(1))),
       SR    = get_n("SR"),
       AL    = get_n("AL"),
       ShV   = get_n("ShV"),
       NOTAL = get_n("NOTAL"))
}
