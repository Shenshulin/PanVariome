#!/usr/bin/env Rscript
## =============================================================================
##  make_golden_gff.R -- 用 **R 版原始实现** 生成 GFF 解析黄金值（JSON）
##
##  黄金值只能由 R 版产出（docs/DECISIONS.md Q7）；Python 侧只比对，
##  不允许为了过测改这里产出的 JSON。
##
##  用法:
##     Rscript tests/golden/make_golden_gff.R <GFF/GTF> <输出 .json>
##
##  产出内容:
##     · 各层行数（n_rows / genes / cds / utr5 / utr3 / chr 数）
##     · 四个区间表的 md5（按 chr,start,end[,strand,gene] 排序后逐行格式化）
##     · 启动子区间表的行数与 md5
##  md5 的口径固定为「制表符分隔、无表头、数值按 %.0f、缺失写 NA」，
##  Python 侧用同样的格式化重算，才能保证两边可比。
## =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("用法: Rscript make_golden_gff.R <GFF/GTF> <输出 .json>", call. = FALSE)
}

gff_file <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
out_json <- args[2]
rproj <- Sys.getenv("PANVAR_R_PROJECT", "D:/syri/syri_suite")

source(file.path(rproj, "R", "syri_io.R"), encoding = "UTF-8")
source(file.path(rproj, "R", "syri_gff.R"), encoding = "UTF-8")

g <- syri_read_gff(gff_file, use_cache = FALSE)
if (!isTRUE(g$ok)) stop("R 版 GFF 解析失败: ", g$msg, call. = FALSE)

## 统一成字符矩阵再算 md5：数值按固定格式，避免 fwrite 在不同平台写 1e+05 之类
fmt_table <- function(df, cols) {
  if (is.null(df) || !nrow(df)) return(NULL)
  d <- as.data.frame(df)[, cols, drop = FALSE]
  d <- d[do.call(order, unname(as.list(d))), , drop = FALSE]
  out <- lapply(names(d), function(nm) {
    v <- d[[nm]]
    if (is.numeric(v)) ifelse(is.na(v), "NA", sprintf("%.0f", v))
    else ifelse(is.na(v), "NA", as.character(v))
  })
  names(out) <- names(d)
  as.data.frame(out, stringsAsFactors = FALSE)
}

md5_of <- function(d) {
  if (is.null(d) || !nrow(d)) return(NA_character_)
  f <- tempfile(fileext = ".tsv")
  on.exit(unlink(f), add = TRUE)
  data.table::fwrite(d, f, sep = "\t", col.names = FALSE, quote = FALSE, na = "NA", eol = "\n")
  unname(tools::md5sum(f))
}

genes_md5 <- md5_of(fmt_table(g$genes, c("chr", "start", "end", "strand", "gene")))
cds_md5   <- md5_of(fmt_table(g$cds,  c("chr", "start", "end")))
utr5_md5  <- md5_of(fmt_table(g$utr5, c("chr", "start", "end")))
utr3_md5  <- md5_of(fmt_table(g$utr3, c("chr", "start", "end")))

prom <- syri_promoter_intervals(g$genes, SYRI_PROMOTER_DEFAULT)
prom_md5 <- md5_of(fmt_table(prom, c("chr", "start", "end", "gene", "strand", "tss")))

payload <- list(
  generator    = "R/syri_gff.R::syri_read_gff",
  generated_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  r_version    = paste(R.version$major, R.version$minor, sep = "."),
  source_file  = basename(gff_file),
  source_size  = as.numeric(file.size(gff_file)),
  source_mtime = as.numeric(file.info(gff_file)$mtime),
  n_rows       = as.integer(g$n_rows),
  n_genes      = as.integer(nrow(g$genes)),
  n_cds        = as.integer(if (is.null(g$cds))  0L else nrow(g$cds)),
  n_utr5       = as.integer(if (is.null(g$utr5)) 0L else nrow(g$utr5)),
  n_utr3       = as.integer(if (is.null(g$utr3)) 0L else nrow(g$utr3)),
  n_chr        = as.integer(length(g$chr_levels)),
  has_generic_utr = isTRUE(g$has_generic_utr),
  n_promoter   = as.integer(if (is.null(prom)) 0L else nrow(prom)),
  counts       = as.data.frame(g$counts),
  md5 = list(genes = genes_md5, cds = cds_md5, utr5 = utr5_md5,
             utr3 = utr3_md5, promoter = prom_md5)
)

jsonlite::write_json(payload, out_json, auto_unbox = TRUE, digits = NA,
                     pretty = TRUE, na = "null", null = "null")

cat(sprintf("已写出 GFF 黄金值: %s\n  基因 %d / CDS %d / 5'UTR %d / 3'UTR %d / 启动子 %d\n",
            out_json, payload$n_genes, payload$n_cds, payload$n_utr5,
            payload$n_utr3, payload$n_promoter))
