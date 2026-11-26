## =============================================================================
##  demo_data.R  --  打包自带的示例数据（油菜 15 个基因组）
##
##  背景：从 2026-10-31 起本地版不再有「已有油菜数据」这个独立页签。
##  那份数据改成一个「载入示例数据」按钮：点一下就把 15 个基因组挂到
##  「结构变异分析」页上，与上传自有数据走完全相同的下游代码。
##
##  为什么不再依赖 .out 文件
##  ------------------------
##  全量版本要 3.8 GB 索引库 + 6.6 GB 的 15 个 .out，装不进安装包。
##  现在示例数据只有三样东西，全部随包分发：
##      db/gene_browser.db              裁剪后的索引库（约 268 MB）
##      db/gene_browser.len_by_file.rds 长度向量（约 0.12 MB，密度曲线秒开）
##      data/demo/Bna_ZS11.gff3.gz      参考注释（约 12 MB）
##  .out 里真正被用到的只有「文件名 / 大小 / 修改时间」这类元信息，
##  建库时已抄进 demo_file 表；内容则全部落在索引库里，不再需要原文件。
##
##  口径：与在线版 scripts/build_online_db.py 同一套（见本地版
##  scripts/build_demo_db.py）——sv 只留 5 类结构变异且 len >= 10。
##  所以两版的看板数字可以直接对账。
## =============================================================================

## 示例数据目录（随包分发，含参考注释）
gb_demo_dir <- function() {
  d <- get0("GB_DEMO_DIR", envir = globalenv(), ifnotfound = NULL)
  if (is.null(d) || !nzchar(d)) d <- file.path(getwd(), "data", "demo")
  d
}

## 示例数据是否齐备：库在、且库里有 agg_sample（只查文件大小会把半截库当可用）
gb_demo_available <- function(db_path = GB_DB_PATH) {
  if (!file.exists(db_path) || file.size(db_path) < 1024^2) return(FALSE)
  isTRUE(tryCatch({
    con <- gb_open_db(db_path)
    on.exit(try(DBI::dbDisconnect(con), silent = TRUE), add = TRUE)
    "agg_sample" %in% DBI::dbListTables(con) &&
      DBI::dbGetQuery(con, "SELECT COUNT(*) AS n FROM agg_sample")$n > 0
  }, error = function(e) FALSE))
}

## 示例数据的 .out 清单：sample / file / size_mb / mtime
##   demo_file 表由 scripts/build_demo_db.py 建库时写入（从源机器的 .out 扫一遍）；
##   老库没有这张表时退回「样本名 + NA」，页面照样能跑，只是没有文件名。
gb_demo_files <- function(con) {
  if ("demo_file" %in% DBI::dbListTables(con)) {
    d <- DBI::dbGetQuery(con,
      "SELECT sample, file, size_mb, mtime FROM demo_file ORDER BY sample")
    if (nrow(d)) {
      ## mtime 存的是 "%Y-%m-%d %H:%M:%S" 文本，转回 POSIXct 给扫描表格式化
      d$mtime <- as.POSIXct(d$mtime)
      return(d)
    }
  }
  s <- DBI::dbGetQuery(con, "SELECT sample FROM agg_sample ORDER BY rowid")$sample
  data.frame(sample = s, file = paste0(s, "syri.out"), size_mb = NA_real_,
             mtime = as.POSIXct(NA), stringsAsFactors = FALSE)
}

## 示例数据的参考注释：优先随包分发的 data/demo，其次 GB_DATA_DIR
## 按 gff3.gz > gff3 > gff > gtf 取第一个（gb_find_gff 在多份时会报错，这里自己排）
gb_demo_gff <- function(dirs = c(gb_demo_dir(), GB_DATA_DIR)) {
  for (d in dirs) {
    if (is.null(d) || is.na(d) || !nzchar(d) || !dir.exists(d)) next
    f <- list.files(d, pattern = "\\.(gff3|gff|gtf)(\\.gz)?$", full.names = TRUE,
                    ignore.case = TRUE)
    f <- f[!dir.exists(f)]
    if (!length(f)) next
    pri <- ifelse(grepl("\\.gff3(\\.gz)?$", f, ignore.case = TRUE), 1L,
           ifelse(grepl("\\.gff(\\.gz)?$", f, ignore.case = TRUE), 2L, 3L))
    return(f[order(pri, basename(f))[1]])
  }
  character(0)
}

## 从预建索引合成扫描结果：返回结构与 syri_scan_file() 完全一致
##   con : 已打开的示例索引库（db/gene_browser.db）
gb_demo_scan <- function(con) {
  fl <- gb_demo_files(con)
  if (!nrow(fl)) return(list())

  .tab <- function(nm) data.table::as.data.table(DBI::dbReadTable(con, nm))
  agg  <- .tab("agg_sample")
  agg_chr <- .tab("agg_sample_type_chr")
  agg_len <- .tab("agg_sample_type_len")

  lapply(seq_len(nrow(fl)), function(i) {
    smp  <- as.character(fl$sample[i])
    base <- list(
      path = NA_character_,                  # 没有 .out 文件了；下游按 demo 分支走库
      sample = smp,
      file = as.character(fl$file[i]),
      size_mb = if (is.na(fl$size_mb[i])) NA_real_ else as.numeric(fl$size_mb[i]),
      mtime = fl$mtime[i],
      from_cache = FALSE, demo = TRUE)

    a <- agg[sample == smp]
    if (!nrow(a)) {
      return(c(base, list(ok = FALSE, n_records = 0L, n_raw = 0L, n_snp = 0L,
                          message = sprintf("索引库里没有样本「%s」，请重建示例库", smp),
                          by_type = NULL, by_class = NULL, by_chr = NULL,
                          by_dup = NULL, len_summary = NULL)))
    }

    ## 大类计数：与扫描一致，按 SYRI_CLASS_LEVELS 排序后转回字符
    ## 老索引库可能没有 n_SNP 列（测试用的 db/test.db 就是），缺列按 0 处理
    num <- function(col) {
      if (!col %in% names(a)) return(0L)
      v <- suppressWarnings(as.numeric(a[[col]]))
      if (!length(v) || is.na(v[1])) 0L else as.integer(v[1])
    }
    by_class <- data.table::data.table(
      Class = c("SR", "AL", "ShV", "NOTAL"),
      N     = c(num("n_SR"), num("n_AL"), num("n_ShV"), num("n_NOTAL")))
    by_class <- by_class[N > 0]
    by_class[, Class := factor(Class, levels = SYRI_CLASS_LEVELS)]
    by_class <- by_class[order(Class)][, Class := as.character(Class)]

    ## 类型 × 染色体：NA 染色体与扫描一致记成 SYRI_UNPLACED
    chr0 <- agg_chr[sample == smp]
    by_type <- chr0[, .(N = sum(n)), keyby = .(Class = class, Type = type)][order(-N)]
    chr0[, ChrA := { x <- chr; x[is.na(x)] <- SYRI_UNPLACED; x }]
    by_chr <- chr0[, .(ChrA, Type = type, Class = class, N = n)]

    ## 建库时 chr 为空的那些行（全部是 NOTAL / NOTAL）没有进 agg_sample_type_chr，
    ## 这里按总数差补齐，才能与逐文件扫描的 by_chr 逐行相同。
    gap <- num("n_total") - as.integer(sum(by_chr$N))
    if (!is.na(gap) && gap > 0L) {
      by_chr <- data.table::rbindlist(list(
        by_chr,
        data.table::data.table(ChrA = SYRI_UNPLACED, Type = "NOTAL",
                               Class = "NOTAL", N = gap)))
    }
    data.table::setcolorder(by_chr, c("ChrA", "Type", "Class", "N"))
    data.table::setkeyv(by_chr, c("ChrA", "Class", "Type"))

    ## 长度汇总：索引里存的就是当初算好的分位数，直接搬
    l0 <- agg_len[sample == smp]
    len_summary <- if (nrow(l0)) {
      d <- data.table::data.table(
        Class = syri_class(l0$type), Type = l0$type,
        N = as.integer(l0$n), Min = l0$min, Q1 = l0$q1, Median = l0$median,
        Q3 = l0$q3, Max = l0$max, TotalBp = l0$total_bp)
      data.table::setkeyv(d, c("Class", "Type"))
      d[order(-N)]
    } else NULL

    c(base, list(
      ok = TRUE, message = "",
      n_records = num("n_total"),
      n_raw     = num("n_total") + num("n_SNP"),
      n_snp     = num("n_SNP"),
      by_type = by_type, by_class = by_class, by_chr = by_chr,
      by_dup = NULL,          # DupType 计数只在逐文件扫描里有，索引不存，页面也未使用
      len_summary = len_summary))
  })
}

## 示例数据的「位置表」：替掉 syri_read_positions(path) 对 .out 的依赖。
## 返回列与 syri_read_positions() 一致（ChrA/StartA/EndA/ID/Type/Len），
## 供「基因注释」做区间重叠；没有 .out 时靠索引库的 sv 表合成。
gb_demo_positions <- function(con, sample) {
  q <- DBI::dbGetQuery(con,
    "SELECT chr AS ChrA, start AS StartA, end AS EndA, id AS ID,
            type AS Type, len AS Len
       FROM sv WHERE sample = ?",
    params = list(as.character(sample)))
  dt <- data.table::as.data.table(q)
  if (!nrow(dt)) return(dt)
  dt[, `:=`(StartA = as.numeric(StartA), EndA = as.numeric(EndA),
            Len = as.numeric(Len))]
  data.table::setkeyv(dt, c("ChrA", "StartA", "EndA"))
  dt
}
