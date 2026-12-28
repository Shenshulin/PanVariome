#!/usr/bin/env Rscript
## =============================================================================
##  make_golden_annot.R -- 用 **R 版原始实现** 做一次 SV 区域注释，产出黄金值
##
##  用法:
##     Rscript tests/golden/make_golden_annot.R <SYRI .out> <GFF> <输出 .json>
##
##  产出:
##     · 每个区域等级的条数（含 0，方便 Python 侧逐级比对）
##     · 全表 md5：按原始行序写 "行号 \t Region \t Gene \t TSS距离"，
##       缺失写 NA。行序不排序 —— 注释结果的「第几行是什么」本身就是要验证的东西。
##     · 被丢弃的无坐标条数
##
##  这一步专门用来守住区域优先级（CDS > 5'UTR > 3'UTR > 内含子 > 启动子 > 基因间）
##  与启动子的 TSS 距离：这两处一旦错位，图上只是「看着有点怪」，很难靠肉眼发现。
## =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) {
  stop("用法: Rscript make_golden_annot.R <SYRI .out> <GFF> <输出 .json>", call. = FALSE)
}

out_file <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
gff_file <- normalizePath(args[2], winslash = "/", mustWork = TRUE)
out_json <- args[3]
rproj <- Sys.getenv("PANVAR_R_PROJECT", "D:/syri/syri_suite")

source(file.path(rproj, "R", "syri_io.R"), encoding = "UTF-8")
source(file.path(rproj, "R", "syri_gff.R"), encoding = "UTF-8")

gff <- syri_read_gff(gff_file, use_cache = FALSE)
if (!isTRUE(gff$ok)) stop("R 版 GFF 解析失败: ", gff$msg, call. = FALSE)

sv <- syri_read_positions(out_file, use_cache = FALSE)
ann <- syri_annotate_sv(sv, gff, SYRI_PROMOTER_DEFAULT)
if (is.null(ann)) stop("R 版注释返回空表", call. = FALSE)

n_drop <- attr(ann, "n_dropped_no_coord")
if (is.null(n_drop)) n_drop <- NA_integer_

d <- data.frame(
  i      = seq_len(nrow(ann)),
  Region = as.character(ann$Region),
  Gene   = ifelse(is.na(ann$Gene), "NA", as.character(ann$Gene)),
  Dist   = ifelse(is.na(ann[["TSS距离"]]), "NA", sprintf("%.0f", ann[["TSS距离"]])),
  stringsAsFactors = FALSE
)
d$i <- sprintf("%.0f", d$i)

f <- tempfile(fileext = ".tsv")
data.table::fwrite(d, f, sep = "\t", col.names = FALSE, quote = FALSE, na = "NA", eol = "\n")
md5 <- unname(tools::md5sum(f))
unlink(f)

counts <- as.data.frame(table(factor(as.character(ann$Region), levels = SYRI_REGION_LEVELS)),
                         stringsAsFactors = FALSE)
names(counts) <- c("Region", "N")

payload <- list(
  generator    = "R/syri_gff.R::syri_annotate_sv",
  generated_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  r_version    = paste(R.version$major, R.version$minor, sep = "."),
  source_file  = basename(out_file),
  source_size  = as.numeric(file.size(out_file)),
  source_mtime = as.numeric(file.info(out_file)$mtime),
  gff_file     = basename(gff_file),
  upstream     = SYRI_PROMOTER_DEFAULT,
  n_rows       = as.integer(nrow(ann)),
  n_dropped    = as.integer(n_drop),
  region_counts = counts,
  md5          = md5
)

jsonlite::write_json(payload, out_json, auto_unbox = TRUE, digits = NA,
                     pretty = TRUE, na = "null", null = "null")

cat(sprintf("已写出注释黄金值: %s\n  行数 %s（丢弃无坐标 %s）/ md5 %s\n",
            out_json, format(nrow(ann), big.mark = ","),
            format(n_drop, big.mark = ","), md5))
