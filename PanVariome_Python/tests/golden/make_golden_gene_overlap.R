#!/usr/bin/env Rscript
## =============================================================================
##  make_golden_gene_overlap.R
##  用 **R 版原始实现** `R/syri_gff.R::syri_gene_sv_overlap()` 生成黄金值，
##  并把同一份构造输入写成 TSV 供 Python 测试读取（保证两边输入逐字一致）。
##
##  用法（必须在 C locale 下跑，与项目其它黄金值脚本一致）：
##    env -u LC_ALL -u LC_COLLATE -u LC_CTYPE \
##      Rscript tests/golden/make_golden_gene_overlap.R <R项目根> <输出目录>
##
##  产出：
##    <输出目录>/gene_overlap_fixtures/genes.tsv
##    <输出目录>/gene_overlap_fixtures/sv.tsv
##    <输出目录>/gene_overlap_fixtures/gene_ids.txt
##    <输出目录>/gene_overlap.json
##
##  这份夹具刻意覆盖：基因体命中、仅启动子命中、同一 SV 同时压到两者、
##  + / - / 未知链、起点为 1 因而无启动子的基因、NA 坐标被丢弃、
##  跨染色体不命中、找不到的基因、多 Sample 共用同一基因。
## =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("用法: Rscript make_golden_gene_overlap.R <R项目根> <输出目录>", call. = FALSE)
}
rproj <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
outdir <- args[2]
dir.create(file.path(outdir, "gene_overlap_fixtures"), recursive = TRUE, showWarnings = FALSE)

source(file.path(rproj, "R", "syri_gff.R"), encoding = "UTF-8")
if (!requireNamespace("data.table", quietly = TRUE)) stop("需要 data.table")
if (!requireNamespace("jsonlite", quietly = TRUE)) stop("需要 jsonlite")
## R 版 `syri_gene_sv_overlap` 内部直接调用了 `uniqueN()` / `foverlaps()` 等
## data.table 函数（没加命名空间前缀），生产环境由 global.R 统一 attach。
## 这里只 source 了 syri_gff.R，所以要显式 attach —— 不改动 R 项目任何文件。
suppressPackageStartupMessages(library(data.table))

up <- 2000L

genes <- data.table::data.table(
  chr    = c("chr1", "chr1", "chr1", "chr2", "chr1"),
  start  = c(5000L, 20000L, 1L, 10000L, 30000L),
  end    = c(9000L, 25000L, 3000L, 12000L, 32000L),
  gene   = c("G1", "G2", "G3", "G4", "G5"),
  strand = c("+", "-", "+", ".", "+")
)

sv <- data.table::data.table(
  ChrA   = c("chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr2",
             "chr1", NA_character_, "chr3", "chr1"),
  StartA = c(6000, 3500, 4800, 25500, 21000, 7000, 11000,
             29000, NA_real_, 1000, 9500),
  EndA   = c(6500, 3600, 5200, 26000, 21500, 7500, 11500,
             29500, NA_real_, 2000, 9600),
  Sample = c("S1", "S1", "S1", "S2", "S2", "S2", "S1",
             "S1", "S1", "S1", "S1"),
  ID     = paste0("V", 1:11),
  Type   = c("DEL", "INS", "INV", "DEL", "DEL", "DEL", "DEL",
             "DEL", "DEL", "DEL", "DEL"),
  Len    = c(500L, 100L, 400L, 500L, 500L, 500L, 500L,
             500L, 500L, 1000L, 100L)
)

gene_ids <- c("G1", "G2", "G3", "G4", "G5", "G_MISSING")

## 落盘输入（Python 侧读同一份，不做二次构造）
fx <- file.path(outdir, "gene_overlap_fixtures")
data.table::fwrite(genes, file.path(fx, "genes.tsv"), sep = "\t",
                   quote = FALSE, na = "NA", eol = "\n")
data.table::fwrite(sv, file.path(fx, "sv.tsv"), sep = "\t",
                   quote = FALSE, na = "NA", eol = "\n")
writeLines(gene_ids, file.path(fx, "gene_ids.txt"), useBytes = TRUE)

res <- syri_gene_sv_overlap(sv, genes, gene_ids, upstream = up)
if (is.null(res)) stop("R 版返回 NULL", call. = FALSE)

summ <- as.data.frame(res$summary, stringsAsFactors = FALSE)
det  <- if (is.null(res$detail)) data.frame() else
  as.data.frame(res$detail, stringsAsFactors = FALSE)

## 列口径统一成字符/整数，避免 jsonlite 把 factor 写成数组
for (nm in names(summ)) {
  if (is.factor(summ[[nm]])) summ[[nm]] <- as.character(summ[[nm]])
}
for (nm in names(det)) {
  if (is.factor(det[[nm]])) det[[nm]] <- as.character(det[[nm]])
}

payload <- list(
  generator    = "R/syri_gff.R::syri_gene_sv_overlap",
  r_version    = paste(R.version$major, R.version$minor, sep = "."),
  upstream     = up,
  n_found      = as.integer(res$n_found),
  n_missing    = as.integer(res$n_missing),
  missing      = as.character(res$missing),
  summary_cols = names(summ),
  detail_cols  = names(det),
  summary      = summ,
  detail       = det
)
writeLines(
  jsonlite::toJSON(payload, auto_unbox = TRUE, dataframe = "rows",
                   na = "null", digits = NA, pretty = TRUE),
  file.path(outdir, "gene_overlap.json"), useBytes = TRUE)

cat(sprintf("golden written: n_found=%d n_missing=%d summary=%d detail=%d\n",
            res$n_found, res$n_missing, nrow(summ), nrow(det)))
