#!/usr/bin/env Rscript
## =============================================================================
##  index_build.R  --  命令行建索引（一次性，产出 db/gene_browser.db）
##
##  真正的建库逻辑在 R/upload_index.R 的 gb_build_index() 里 —— App 里
##  「上传自有数据 → 构建分析索引」用的是同一个函数，保证两边表结构与
##  共享 SV 口径完全一致（否则同一个页面对两份数据会给出不同的数字）。
##
##  用法（在 syri_suite 目录下运行）：
##     Rscript scripts/index_build.R [数据目录] [gff路径] [输出db路径]
##   默认数据目录 ../syri_out，GFF 自动在数据目录里找，DB 写到 db/gene_browser.db
## =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(DBI)
  library(RSQLite)
})

## ---- 路径与参数 --------------------------------------------------------------
.script_dir <- (function() {
  a <- commandArgs(trailingOnly = FALSE)
  m <- a[startsWith(a, "--file=")]
  if (length(m)) return(normalizePath(dirname(sub("^--file=", "", m[[1L]]))))
  getwd()
})()
base_dir <- normalizePath(dirname(.script_dir))

source(file.path(base_dir, "R", "syri_io.R"),      encoding = "UTF-8")
source(file.path(base_dir, "R", "syri_gff.R"),     encoding = "UTF-8")
source(file.path(base_dir, "R", "gb_util.R"),      encoding = "UTF-8")
source(file.path(base_dir, "R", "upload_index.R"), encoding = "UTF-8")

args     <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1L) args[1L] else normalizePath(file.path(base_dir, "..", "syri_out"))
gff_path <- if (length(args) >= 2L) args[2L] else gb_find_gff(data_dir)
db_path  <- if (length(args) >= 3L) args[3L] else file.path(base_dir, "db", "gene_browser.db")

if (!dir.exists(data_dir)) stop("数据目录不存在：", data_dir)
if (!length(gff_path) || !file.exists(gff_path)) {
  stop("找不到参考 GFF/GTF：", if (length(gff_path)) gff_path else data_dir)
}

cat("数据目录:", data_dir, "\n")
cat("参考注释:", gff_path, "\n")
cat("输出 DB :", db_path, "\n\n")

## ---- 1. 解析 GFF -------------------------------------------------------------
cat("== 解析 GFF ==\n")
t0  <- Sys.time()
gff <- syri_read_gff(gff_path, use_cache = FALSE)
if (!isTRUE(gff$ok)) stop("GFF 解析失败：", gff$msg)
cat(sprintf("  基因 %s / CDS %s / 5'UTR %s / 3'UTR %s（%.1f s）\n",
            format(nrow(gff$genes), big.mark = ","),
            format(if (is.null(gff$cds))  0L else nrow(gff$cds),  big.mark = ","),
            format(if (is.null(gff$utr5)) 0L else nrow(gff$utr5), big.mark = ","),
            format(if (is.null(gff$utr3)) 0L else nrow(gff$utr3), big.mark = ","),
            as.numeric(Sys.time() - t0, units = "secs")))

## ---- 2. 列 .out 文件并核对样本名 --------------------------------------------
files <- syri_find_files(data_dir)
if (!length(files)) stop("数据目录里没有 .out 文件")
samples <- vapply(files, gb_sample_name, character(1))
if (anyDuplicated(samples)) stop("样本名重复，请检查文件名")
cat(sprintf("\n== 发现 %d 个 .out 文件 ==\n", length(files)))
for (i in seq_along(files)) cat(sprintf("  %-14s %s\n", samples[i], basename(files[i])))

## ---- 3. 建库 -----------------------------------------------------------------
cat("\n== 读入 .out ==\n")
len_rds <- paste0(sub("\\.db$", "", db_path), ".len_by_file.rds")
res <- gb_build_index(
  paths = files, samples = samples, db_path = db_path, gff = gff,
  len_rds_path = len_rds,
  progress = function(frac, detail) {
    if (nzchar(detail)) cat(sprintf("\r  [%3.0f%%] %-40s", 100 * frac, detail))
  })
cat("\n")

if (!isTRUE(res$ok)) stop("建库失败：", res$message)

## ---- 4. 汇报 -----------------------------------------------------------------
cat("\n== 完成 ==\n")
cat(sprintf("  样本数   : %d\n", res$n_samples))
cat(sprintf("  SV 总数  : %s\n", format(res$n_total, big.mark = ",")))
cat(sprintf("  SNP 排除 : %s 条（不写入索引）\n", format(res$n_snp, big.mark = ",")))
cat(sprintf("  基因数   : %s\n", format(res$n_genes, big.mark = ",")))
cat(sprintf("  共享 SV  : %s 条（≥2 样本）\n", format(res$n_shared, big.mark = ",")))
cat(sprintf("  不同 SV  : %s 条\n", format(res$n_distinct, big.mark = ",")))
cat(sprintf("  耗时     : %.1f s\n", res$elapsed))
cat(sprintf("  DB 大小  : %.1f MB\n", file.size(db_path) / 1024^2))
if (file.exists(len_rds)) {
  cat(sprintf("  长度向量 : %s (%.1f MB)\n", len_rds, file.size(len_rds) / 1024^2))
}
cat(sprintf("  位置     : %s\n", db_path))
