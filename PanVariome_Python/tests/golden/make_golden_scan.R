#!/usr/bin/env Rscript
## =============================================================================
##  make_golden_scan.R -- 用 **R 版原始实现** 生成单文件扫描黄金值（JSON）
##
##  黄金值只能由 R 版产出（见 docs/DECISIONS.md Q7），Python 侧只做比对，
##  不允许为了过测去改这个文件的输出。
##
##  用法:
##    Rscript tests/golden/make_golden_scan.R <SYRI .out> <输出 .json>
##
##  依赖: data.table, jsonlite（R 4.6 环境已确认可用）
##  源:   R/syri_io.R + R/gb_util.R（GB_DROP_SNP 等口径常量）
## =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("用法: Rscript make_golden_scan.R <SYRI .out> <输出 .json>", call. = FALSE)
}

out_file <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
out_json <- args[2]
rproj <- Sys.getenv("PANVAR_R_PROJECT", "D:/syri/syri_suite")

source(file.path(rproj, "R", "syri_io.R"), encoding = "UTF-8")
source(file.path(rproj, "R", "gb_util.R"), encoding = "UTF-8")

res <- syri_scan_file(out_file, use_cache = FALSE)
if (!isTRUE(res$ok)) stop("R 版扫描失败: ", res$message, call. = FALSE)

as_df <- function(x) if (is.null(x)) NULL else as.data.frame(x)

payload <- list(
  generator      = "R/syri_io.R::syri_scan_file",
  generated_at   = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  r_version      = paste(R.version$major, R.version$minor, sep = "."),
  source_file    = basename(out_file),
  source_path    = out_file,
  source_size    = as.numeric(file.size(out_file)),
  source_mtime   = as.numeric(file.info(out_file)$mtime),
  drop_snp       = isTRUE(get0("GB_DROP_SNP", ifnotfound = TRUE)),
  sample         = res$sample,
  n_raw          = as.integer(res$n_raw),
  n_records      = as.integer(res$n_records),
  n_snp          = as.integer(res$n_snp),
  by_class       = as_df(res$by_class),
  by_type        = as_df(res$by_type),
  by_dup         = as_df(res$by_dup),
  len_summary    = as_df(res$len_summary),
  by_chr         = as_df(res$by_chr)
)

jsonlite::write_json(payload, out_json, auto_unbox = TRUE, digits = NA,
                     pretty = TRUE, na = "null", null = "null")

cat(sprintf("已写出黄金值: %s\n  文件: %s\n  记录: %d (原始 %d, SNP %d)\n",
            out_json, basename(out_file), res$n_records, res$n_raw, res$n_snp))
