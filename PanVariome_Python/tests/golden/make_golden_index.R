#!/usr/bin/env Rscript
## =============================================================================
##  make_golden_index.R -- 用 **R 版原始实现** 建一次索引，并把结果摘要成 JSON
##
##  用法:
##     Rscript tests/golden/make_golden_index.R <输出.json> <GFF> <样本1.out> [样本2.out ...]
##
##  做法:
##     · 调 `gb_build_index()` 把样本建到临时库（真实实现，不是重写一份）；
##     · 逐表导出「行数 + md5」，md5 口径固定为「按全列排序、制表符分隔、无表头、
##       数值 %.0f / 浮点 %.6f / 缺失 NA」，Python 侧用相同格式化重算即可逐表比对；
##     · 临时库用完即删，仓库里只留 JSON（避免提交几百 MB 的 .db）。
##
##  为什么不用行数+求和这种「轻量校验」：求和会漏掉行序、编码、错位这类错误，
##  而 md5 对每一行都敏感，且体积只有几百字节。
## =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) {
  stop("用法: Rscript make_golden_index.R <输出.json> <GFF> <样本1.out> [样本2.out ...]",
       call. = FALSE)
}

out_json <- args[1]
gff_file <- normalizePath(args[2], winslash = "/", mustWork = TRUE)
out_files <- normalizePath(args[-(1:2)], winslash = "/", mustWork = TRUE)
rproj <- Sys.getenv("PANVAR_R_PROJECT", "D:/syri/syri_suite")

suppressPackageStartupMessages({
  library(data.table)
  library(DBI)
  library(RSQLite)
})
source(file.path(rproj, "R", "syri_io.R"), encoding = "UTF-8")
source(file.path(rproj, "R", "syri_gff.R"), encoding = "UTF-8")
source(file.path(rproj, "R", "gb_util.R"), encoding = "UTF-8")
source(file.path(rproj, "R", "upload_index.R"), encoding = "UTF-8")

gff <- syri_read_gff(gff_file, use_cache = FALSE)
if (!isTRUE(gff$ok)) stop("R 版 GFF 解析失败: ", gff$msg, call. = FALSE)

samples <- vapply(out_files, gb_sample_name, character(1))
tmp_db <- tempfile(fileext = ".db")
on.exit(unlink(tmp_db), add = TRUE)

t0 <- Sys.time()
res <- gb_build_index(paths = out_files, samples = samples, db_path = tmp_db,
                      gff = gff, drop_snp = TRUE)
elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
if (!isTRUE(res$ok)) stop("R 版建库失败: ", res$message, call. = FALSE)

con <- DBI::dbConnect(RSQLite::SQLite(), tmp_db)
on.exit(try(DBI::dbDisconnect(con), silent = TRUE), add = TRUE)

## 表 -> 列（顺序必须与 Python 侧完全一致）
TABLES <- list(
  sv                   = c("sample", "chr", "start", "end", "type", "class", "len", "id"),
  sv_detail            = c("sample", "ChrA", "StartA", "EndA", "ChrB", "StartB", "EndB",
                           "ID", "Parent", "Type", "DupType"),
  gene                 = c("gene", "chr", "start", "end", "strand"),
  cds                  = c("chr", "start", "end"),
  utr5                 = c("chr", "start", "end"),
  utr3                 = c("chr", "start", "end"),
  agg_sample           = c("sample", "n_total", "n_SR", "n_AL", "n_ShV", "n_NOTAL", "n_SNP"),
  agg_sample_type_chr  = c("sample", "class", "type", "chr", "n"),
  agg_sample_type_len  = c("sample", "type", "n", "min", "q1", "median", "q3", "max", "total_bp"),
  agg_sample_len       = c("sample", "n", "p0", "p10", "p25", "p50", "p75", "p90", "p100"),
  sv_shared            = c("chr", "start", "end", "type", "len", "n_samples"),
  sharing_hist         = c("n_samples", "n_distinct")
)

FLOATS <- list(
  sv                  = "len",
  agg_sample_type_len = c("min", "q1", "median", "q3", "max", "total_bp"),
  agg_sample_len      = c("p0", "p10", "p25", "p50", "p75", "p90", "p100"),
  sv_shared           = "len"
)

## 全部读成字符：整数 %.0f、浮点 %.6f、缺失 NA，再取 md5。
## 行序由 **SQL 的 CAST(... AS TEXT) 排序**决定，而不是在 R 里 sort()：
## 这样 Python 侧跑同一条 SQL 就能得到逐字节相同的行序，不受两边语言
## 的字符串排序规则（locale）影响。排序键与写出内容分开，两件事互不干扰。
read_fmt <- function(con, table, cols) {
  ord <- paste(sprintf('CAST("%s" AS TEXT)', cols), collapse = ", ")
  sql <- sprintf('SELECT %s FROM %s ORDER BY %s',
                 paste(sprintf('"%s"', cols), collapse = ","), table, ord)
  d <- DBI::dbGetQuery(con, sql)
  if (!nrow(d)) return(d)
  fl <- FLOATS[[table]]
  for (nm in names(d)) {
    v <- d[[nm]]
    d[[nm]] <- if (nm %in% fl) {
      ifelse(is.na(v), "NA", sprintf("%.6f", as.numeric(v)))
    } else if (is.numeric(v) || is.integer(v)) {
      ifelse(is.na(v), "NA", sprintf("%.0f", as.numeric(v)))
    } else {
      ifelse(is.na(v), "NA", as.character(v))
    }
  }
  d
}

md5_df <- function(d) {
  if (is.null(d) || !nrow(d)) return(NA_character_)
  f <- tempfile(fileext = ".tsv")
  on.exit(unlink(f), add = TRUE)
  data.table::fwrite(d, f, sep = "\t", col.names = FALSE, quote = FALSE, na = "NA", eol = "\n")
  unname(tools::md5sum(f))
}

summary_tbl <- list()
for (nm in names(TABLES)) {
  d <- read_fmt(con, nm, TABLES[[nm]])
  summary_tbl[[nm]] <- list(n = nrow(d), md5 = md5_df(d))
}

## meta：只留 11 个 R 版键（build_time / data_dir 每次都不同，不能进黄金值）
meta <- DBI::dbGetQuery(con, "SELECT key, value FROM meta")
meta_keep <- c("n_samples", "n_total_sv", "n_genes", "n_shared_sv", "n_distinct_sv",
               "chr_list", "n_snp", "drop_snp", "gff_path")
meta_out <- as.list(setNames(meta$value[match(meta_keep, meta$key)], meta_keep))

payload <- list(
  generator    = "R/upload_index.R::gb_build_index",
  generated_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  r_version    = paste(R.version$major, R.version$minor, sep = "."),
  gff_file     = basename(gff_file),
  gff_size     = as.numeric(file.size(gff_file)),
  gff_mtime    = as.numeric(file.info(gff_file)$mtime),
  sources      = lapply(out_files, function(f) list(
                   file = basename(f), size = as.numeric(file.size(f)),
                   mtime = as.numeric(file.info(f)$mtime))),
  samples      = as.character(samples),
  drop_snp     = TRUE,
  r_elapsed    = round(elapsed, 2),
  build        = list(n_total = as.integer(res$n_total), n_genes = as.integer(res$n_genes),
                      n_shared = as.integer(res$n_shared), n_distinct = as.integer(res$n_distinct),
                      n_coord = as.integer(res$n_coord), n_snp = as.integer(res$n_snp)),
  tables       = summary_tbl,
  meta         = meta_out
)

jsonlite::write_json(payload, out_json, auto_unbox = TRUE, digits = NA,
                     pretty = TRUE, na = "null", null = "null")

cat(sprintf("已写出建库黄金值: %s\n  样本 %d / SV %s / 共享 %s / 不同 %s（R 侧 %.1f s）\n",
            out_json, length(out_files), format(res$n_total, big.mark = ","),
            format(res$n_shared, big.mark = ","), format(res$n_distinct, big.mark = ","),
            elapsed))
