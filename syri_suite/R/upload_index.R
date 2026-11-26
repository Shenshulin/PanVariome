## =============================================================================
##  upload_index.R  --  「上传自有数据」的现场索引构建
##
##  为什么要有这个文件：模式 A（已有油菜数据）的所有页面 —— 数据总看板、类型统计、
##  基因查询、INS/DEL 轨道、基因结构对比 —— 都是对着 db/gene_browser.db 里的
##  sv / sv_detail / gene / cds / utr5 / utr3 / agg_* / sv_shared / sharing_hist
##  这几张表写的（见 query.R）。要让「上传自有数据」的功能与模式 A 完全一致，
##  最可靠的做法不是再写一套并行的查询实现，而是**按同一个表结构在建一个库**，
##  然后把同一批 gb_* 查询函数指过去。
##
##  于是本文件承担唯一的建库实现：
##    · App 里上传 .out 后点「构建分析索引」→ 建到 tempdir()/syri_index/ 下；
##    · 命令行 scripts/index_build.R → 建到 db/gene_browser.db（同一函数）。
##  两边表结构、索引、共享 SV 口径必须一模一样，否则「对齐」就是空话。
##
##  实测（单文件 3.19 M 行 / 284 MB）：读 5.2 s + 写 2.9 s，库约 172 MB。
##
##  SNP 默认不入库（见 gb_util.R 的 GB_DROP_SNP）：单文件 2.31 M 条 SNP 被丢掉，
##  sv 表从 3.19 M 行降到 0.88 M 行，库从 172 MB 降到约 60 MB；15 个样本的正式库
##  则从 9.6 GB 降到 1.6 GB 量级。被丢掉的只是「行」，条数仍记在
##  agg_sample.n_SNP 与 meta.n_snp 里，页面照常显示「已排除多少条」。
## =============================================================================

## 建表 DDL —— 与 scripts/index_build.R 原先内联的语句逐字一致，
## 任何改动都会让两边的查询行为分叉，改这里等于改库格式。
.GB_INDEX_DDL <- c(
  "CREATE TABLE sv (
     sample TEXT NOT NULL,
     chr    TEXT,
     start  INTEGER,
     end    INTEGER,
     type   TEXT NOT NULL,
     class  TEXT NOT NULL,
     len    REAL,
     id     TEXT)",
  "CREATE TABLE gene (
     gene   TEXT NOT NULL,
     chr    TEXT NOT NULL,
     start  INTEGER NOT NULL,
     end    INTEGER NOT NULL,
     strand TEXT)",
  "CREATE TABLE cds  (chr TEXT, start INTEGER, end INTEGER)",
  "CREATE TABLE utr5 (chr TEXT, start INTEGER, end INTEGER)",
  "CREATE TABLE utr3 (chr TEXT, start INTEGER, end INTEGER)",
  "CREATE TABLE agg_sample (
     sample TEXT NOT NULL, n_total INTEGER, n_SR INTEGER, n_AL INTEGER,
     n_ShV INTEGER, n_NOTAL INTEGER, n_SNP INTEGER)",
  "CREATE TABLE agg_sample_type_chr (
     sample TEXT, class TEXT, type TEXT, chr TEXT, n INTEGER)",
  "CREATE TABLE agg_sample_type_len (
     sample TEXT, type TEXT, n INTEGER, min REAL, q1 REAL, median REAL,
     q3 REAL, max REAL, total_bp REAL)",
  "CREATE TABLE agg_sample_len (
     sample TEXT, n INTEGER, p0 REAL, p10 REAL, p25 REAL, p50 REAL,
     p75 REAL, p90 REAL, p100 REAL)",
  "CREATE TABLE sv_detail (
     sample TEXT, ChrA TEXT, StartA INTEGER, EndA INTEGER,
     ChrB TEXT, StartB INTEGER, EndB INTEGER,
     ID TEXT, Parent TEXT, Type TEXT, DupType TEXT)",
  "CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)")

## SR / AL / NOTAL 明细用的 10 列（不含 RefSeq/AltSeq），不缓存、用完即丢
.gb_read_detail_nocache <- function(path) {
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

## ---------------------------------------------------------------------------
##  建索引
##    paths    : .out 文件路径向量
##    samples  : 与 paths 等长、同序的样本名（App 传扫描得到的名字，保证与侧栏一致）
##    db_path  : 输出库路径（存在则覆盖）
##    gff      : syri_read_gff() 的返回；NULL 表示没有注释（基因查询/结构对比不可用，
##               其余看板功能照常）
##    progress : function(frac, detail) 进度回调，可为 NULL
##    len_rds_path : 非 NULL 时顺带把「样本 -> 类型 -> 长度向量」存成 RDS（CLI 用）
##    drop_snp : 是否把 SNP 排除在分析范围外（默认取 GB_DROP_SNP，即 TRUE）。
##               排除的是「行」不是「信息」：每个样本的 SNP 条数仍记进 agg_sample.n_SNP
##               与 meta.n_snp，页面照常告诉你「有多少条 SNP 被排除」。
##  返回 list(ok, message, db_path, ...)
## ---------------------------------------------------------------------------
gb_build_index <- function(paths, samples, db_path, gff = NULL,
                           progress = NULL, len_rds_path = NULL,
                           drop_snp = get0("GB_DROP_SNP", ifnotfound = TRUE)) {
  t_start <- Sys.time()
  report <- function(frac, detail = "") {
    if (is.function(progress)) try(progress(frac, detail), silent = TRUE)
    invisible(NULL)
  }
  drop_snp <- isTRUE(drop_snp)

  paths   <- as.character(paths)
  samples <- as.character(samples)
  if (!length(paths)) return(list(ok = FALSE, message = "没有可建索引的 .out 文件"))
  if (length(paths) != length(samples)) {
    return(list(ok = FALSE, message = "文件数与样本名数不一致"))
  }
  miss <- !file.exists(paths)
  if (any(miss)) {
    return(list(ok = FALSE, message = paste0("文件不存在：", basename(paths[miss][1L]))))
  }
  if (anyDuplicated(samples)) samples <- make.unique(samples)

  d <- dirname(db_path)
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  if (file.exists(db_path)) unlink(db_path)
  if (file.exists(db_path)) {
    return(list(ok = FALSE,
      message = "无法覆盖旧的索引文件（可能仍被占用），请先清除索引或重启服务"))
  }

  con <- DBI::dbConnect(RSQLite::SQLite(), db_path)
  con_open <- TRUE
  on.exit(if (con_open) try(DBI::dbDisconnect(con), silent = TRUE), add = TRUE)

  exe <- function(...) invisible(DBI::dbExecute(con, ...))
  wrt <- function(...) invisible(DBI::dbWriteTable(con, ...))

  res <- tryCatch({
    exe("PRAGMA journal_mode = MEMORY")
    exe("PRAGMA synchronous = OFF")
    for (sql in .GB_INDEX_DDL) exe(sql)

    ## ---- 注释表 -------------------------------------------------------------
    gff_ok <- !is.null(gff) && isTRUE(gff$ok) &&
              !is.null(gff$genes) && nrow(gff$genes) > 0L
    n_genes <- 0L
    if (gff_ok) {
      wrt("gene", data.frame(
        gene = gff$genes$gene, chr = gff$genes$chr,
        start = as.integer(gff$genes$start), end = as.integer(gff$genes$end),
        strand = gff$genes$strand), append = TRUE, row.names = FALSE)
      for (t in c("cds", "utr5", "utr3")) {
        x <- gff[[t]]
        if (!is.null(x) && nrow(x)) {
          wrt(t, data.frame(chr = x$chr, start = as.integer(x$start),
                            end = as.integer(x$end)),
              append = TRUE, row.names = FALSE)
        }
      }
      n_genes <- nrow(gff$genes)
    }

    ## ---- 逐个文件：sv + 聚合 + 明细 -----------------------------------------
    agg_sample <- vector("list", length(paths))
    agg_stc    <- vector("list", length(paths))
    agg_stl    <- vector("list", length(paths))
    agg_slen   <- vector("list", length(paths))
    len_by_file <- if (is.null(len_rds_path)) NULL else list()
    n_total <- 0
    n_snp_total <- 0

    for (i in seq_along(paths)) {
      report((i - 1) / length(paths), sprintf("(%d/%d) %s", i, length(paths), samples[i]))
      s <- samples[i]

      dt <- gb_read_sv(paths[i], s)
      ## SNP 只留一个计数，行本身丢掉 —— 它在下面所有查询里都用不上，
      ## 却是库文件体积的绝大部分（实测占 ShV 的 9 成以上）。
      n_snp_i <- if ("type" %in% names(dt)) sum(dt$type == "SNP", na.rm = TRUE) else 0L
      if (drop_snp && n_snp_i > 0L) dt <- dt[type != "SNP"]
      n_snp_total <- n_snp_total + n_snp_i

      wrt("sv", dt, append = TRUE, row.names = FALSE)
      n_total <- n_total + nrow(dt)

      bc <- dt[, .(n = .N), keyby = class]
      agg_sample[[i]] <- data.frame(
        sample = s, n_total = nrow(dt),
        n_SR    = sum(bc[class == "SR"]$n),
        n_AL    = sum(bc[class == "AL"]$n),
        n_ShV   = sum(bc[class == "ShV"]$n),
        n_NOTAL = sum(bc[class == "NOTAL"]$n),
        n_SNP   = as.integer(n_snp_i))

      ## 样本 × 类型 × 染色体（无坐标的记录不参与任何区间查询，直接排除）
      agg_stc[[i]] <- dt[!is.na(chr),
        .(sample = s, class = class, type = type, chr = chr, n = .N),
        by = .(class, type, chr)][, .(sample, class, type, chr, n)]

      ld <- dt[!is.na(len) & len > 0]
      if (nrow(ld)) {
        agg_stl[[i]] <- ld[, .(sample = s, type = type, n = .N,
            min = min(len), q1 = as.numeric(stats::quantile(len, 0.25)),
            median = as.numeric(stats::median(len)),
            q3 = as.numeric(stats::quantile(len, 0.75)),
            max = max(len), total_bp = sum(len)), by = type]
        if (!is.null(len_by_file)) {
          len_by_file[[s]] <- split(as.integer(ld$len), ld$type)
        }
      }
      ## 样本级长度分位数：跨类型合并，只看非 SNP（SNP 恒为 1 bp 会把分布压平）
      ld2 <- dt[!is.na(len) & len > 0 & type != "SNP"]
      if (nrow(ld2)) {
        agg_slen[[i]] <- data.frame(sample = s, n = nrow(ld2),
          p0 = min(ld2$len), p10 = as.numeric(stats::quantile(ld2$len, 0.10)),
          p25 = as.numeric(stats::quantile(ld2$len, 0.25)),
          p50 = as.numeric(stats::median(ld2$len)),
          p75 = as.numeric(stats::quantile(ld2$len, 0.75)),
          p90 = as.numeric(stats::quantile(ld2$len, 0.90)),
          p100 = max(ld2$len))
      }
      rm(dt); invisible(gc(FALSE))

      ## 结构重排 / 比对块 / 未比对区 明细：基因结构投影与「结构变异明细」都要它
      dd <- .gb_read_detail_nocache(paths[i])
      dd <- dd[syri_class(Type) %in% c("SR", "AL", "NOTAL")]
      if (nrow(dd)) {
        dd[, sample := s]
        wrt("sv_detail", dd[, .(sample, ChrA, StartA, EndA, ChrB, StartB, EndB,
                                ID, Parent, Type, DupType)],
            append = TRUE, row.names = FALSE)
      }
      rm(dd); invisible(gc(FALSE))
      report(i / length(paths), samples[i])
    }

    ## ---- 聚合表 -------------------------------------------------------------
    rbind_nz <- function(l) {
      l <- Filter(function(x) !is.null(x) && nrow(x) > 0L, l)
      if (!length(l)) return(NULL)
      data.table::rbindlist(l, use.names = TRUE, fill = TRUE)
    }
    for (nm in c("agg_sample", "agg_sample_type_chr",
                 "agg_sample_type_len", "agg_sample_len")) {
      src <- switch(nm,
        agg_sample           = agg_sample,
        agg_sample_type_chr  = agg_stc,
        agg_sample_type_len  = agg_stl,
        agg_sample_len       = agg_slen)
      x <- rbind_nz(src)
      if (!is.null(x)) wrt(nm, x, append = TRUE, row.names = FALSE)
    }

    if (!is.null(len_rds_path)) {
      saveRDS(len_by_file, len_rds_path)
    }

    ## ---- 索引 ---------------------------------------------------------------
    exe("CREATE INDEX idx_sv_chr    ON sv(chr, start, end)")
    exe("CREATE INDEX idx_sv_sample ON sv(sample)")
    exe("CREATE INDEX idx_sv_len    ON sv(len)")
    exe("CREATE INDEX idx_gene_id   ON gene(gene)")
    exe("CREATE INDEX idx_gene_chr  ON gene(chr, start, end)")
    exe("CREATE INDEX idx_detail_sm ON sv_detail(sample)")

    ## ---- 共享 SV ------------------------------------------------------------
    ## 位置(chr,start,end) + 长度(len) + 类型(type) 一致即视为同一条 SV；
    ## 只物化 n>=2 的，私有的用「有坐标总数 - 共享记录贡献」反推（省时省空间）。
    exe("CREATE TABLE sv_shared AS
         SELECT chr, start, end, type, len, COUNT(DISTINCT sample) AS n_samples
         FROM sv
         WHERE chr IS NOT NULL AND start IS NOT NULL AND end IS NOT NULL AND len IS NOT NULL
         GROUP BY chr, start, end, type, len
         HAVING COUNT(DISTINCT sample) >= 2")
    exe("CREATE INDEX idx_shared_n   ON sv_shared(n_samples)")
    exe("CREATE INDEX idx_shared_chr ON sv_shared(chr, start, end)")

    n_shared_rows  <- DBI::dbGetQuery(con, "SELECT COUNT(*) n FROM sv_shared")$n
    shared_records <- DBI::dbGetQuery(con, "SELECT SUM(n_samples) s FROM sv_shared")$s
    n_coord <- DBI::dbGetQuery(con,
      "SELECT COUNT(*) n FROM sv
        WHERE chr IS NOT NULL AND start IS NOT NULL AND end IS NOT NULL AND len IS NOT NULL")$n
    private_count <- n_coord - if (is.na(shared_records)) 0 else shared_records
    if (is.na(private_count) || private_count < 0) private_count <- 0

    hist_shared <- DBI::dbGetQuery(con,
      "SELECT n_samples, COUNT(*) n_distinct FROM sv_shared
        GROUP BY n_samples ORDER BY n_samples")
    sharing_hist <- data.frame(
      n_samples  = c(1L, as.integer(hist_shared$n_samples)),
      n_distinct = c(private_count, hist_shared$n_distinct))
    wrt("sharing_hist", sharing_hist, append = TRUE, row.names = FALSE)

    n_distinct <- private_count + n_shared_rows

    exe("PRAGMA synchronous = NORMAL")

    meta <- data.frame(
      key = c("n_samples", "n_total_sv", "n_genes", "n_shared_sv",
              "n_distinct_sv", "data_dir", "gff_path", "build_time", "chr_list",
              "n_snp", "drop_snp"),
      value = c(length(paths), n_total, n_genes, n_shared_rows, n_distinct,
                dirname(paths[1L]),
                if (gff_ok) paste0("uploaded:", basename(if (is.null(gff$path)) "gff" else gff$path)) else "",
                as.character(Sys.time()),
                if (gff_ok) paste(sort(unique(as.character(gff$genes$chr))),
                                  collapse = ",") else "",
                as.character(n_snp_total),
                if (drop_snp) "1" else "0"))
    wrt("meta", meta, append = TRUE, row.names = FALSE)

    list(ok = TRUE, message = "", db_path = db_path,
         n_samples = length(paths), n_total = n_total, n_genes = n_genes,
         n_shared = n_shared_rows, n_distinct = n_distinct,
         n_coord = n_coord, gff_ok = gff_ok, n_snp = n_snp_total,
         elapsed = as.numeric(difftime(Sys.time(), t_start, units = "secs")))
  }, error = function(e) {
    list(ok = FALSE, message = conditionMessage(e))
  })

  if (con_open) {
    try(DBI::dbDisconnect(con), silent = TRUE)
    con_open <- FALSE
  }
  if (!isTRUE(res$ok)) {
    ## 建到一半失败：把半成品删掉，免得下次误连到残缺库
    try(unlink(db_path), silent = TRUE)
  }
  res
}
