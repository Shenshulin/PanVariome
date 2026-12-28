#!/usr/bin/env Rscript
## =============================================================================
##  make_golden_query.R -- 用 **R 版原始实现** 跑查询与存在/缺失矩阵，摘要成 JSON
##
##  用法:
##     Rscript tests/golden/make_golden_query.R <输出.json> <库.db> <基因1,基因2,...> [flank]
##
##  做法:
##     · 调 `gb_gene_query()` / `gb_gene_query_multi()` / `gb_sv_presence_matrix()`
##       等真实函数，不重写一份逻辑；
##     · 每个结果导出「行数 + md5」，md5 口径固定：按全列排序（radix = C 序，避免
##       locale 影响）、制表符分隔、无表头、数值 %.0f / 浮点 %.6f / 缺失 NA；
##     · 宽表（0/1 矩阵）额外记录列顺序，防止「数字对了但列顺序变了」。
##
##  为什么宽表要单独用 dcast 重算：`sv_matrix_wide()` 住在 Shiny 的 reactive 里，
##  这里照抄它的 6 行（合并 -> 补 0 -> dcast -> 排序 -> 改名），保证与线上口径一致。
## =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) {
  stop("用法: Rscript make_golden_query.R <输出.json> <库.db> <基因1,基因2,...> [flank]",
       call. = FALSE)
}

out_json <- args[1]
db_file <- normalizePath(args[2], winslash = "/", mustWork = TRUE)
genes <- trimws(strsplit(args[3], ",")[[1]])
genes <- unique(genes[nzchar(genes)])
flank <- if (length(args) >= 4L) as.integer(args[4]) else 2000L
rproj <- Sys.getenv("PANVAR_R_PROJECT", "D:/syri/syri_suite")

suppressPackageStartupMessages({
  library(data.table)
  library(DBI)
  library(RSQLite)
})
source(file.path(rproj, "R", "syri_io.R"), encoding = "UTF-8")
source(file.path(rproj, "R", "gb_util.R"), encoding = "UTF-8")
source(file.path(rproj, "R", "query.R"), encoding = "UTF-8")

con <- DBI::dbConnect(RSQLite::SQLite(), db_file)
on.exit(try(DBI::dbDisconnect(con), silent = TRUE), add = TRUE)

## ---- 格式化与摘要 -----------------------------------------------------------
## 数值列一律按字符格式化，避免 R 的 print 位数与 Python 不同造成假差异
fmt_df <- function(d, floats = character(0)) {
  if (is.null(d) || !nrow(d)) return(d)
  d <- as.data.frame(d)
  for (nm in names(d)) {
    v <- d[[nm]]
    if (is.factor(v)) v <- as.character(v)
    d[[nm]] <- if (nm %in% floats) {
      ifelse(is.na(v), "NA", sprintf("%.6f", as.numeric(v)))
    } else if (is.numeric(v) || is.integer(v)) {
      ifelse(is.na(v), "NA", sprintf("%.0f", as.numeric(v)))
    } else {
      ifelse(is.na(v), "NA", as.character(v))
    }
  }
  d
}

## 按整行字节序排序（radix = C 序），保证 Python 侧同样排法能逐字节相同
sort_rows <- function(d) {
  if (is.null(d) || !nrow(d)) return(d)
  key <- do.call(paste, c(as.list(d), sep = "\u0001"))
  d[order(key, method = "radix"), , drop = FALSE]
}

md5_df <- function(d, floats = character(0)) {
  d <- sort_rows(fmt_df(d, floats))
  if (is.null(d) || !nrow(d)) return(NA_character_)
  f <- tempfile(fileext = ".tsv")
  on.exit(unlink(f), add = TRUE)
  data.table::fwrite(d, f, sep = "\t", col.names = FALSE, quote = FALSE,
                     na = "NA", eol = "\n")
  unname(tools::md5sum(f))
}

pack <- function(d, floats = character(0), cols = NULL) {
  if (is.null(d) || !nrow(d)) return(list(n = 0L, md5 = NA_character_, cols = character(0)))
  d <- as.data.frame(d)
  if (!is.null(cols)) d <- d[, cols, drop = FALSE]
  list(n = nrow(d), md5 = md5_df(d, floats), cols = names(d))
}

## ---- 参数（与 Python 侧保持同一组） ----------------------------------------
TYPES <- NULL          # 不按类型过滤
LEN_MIN <- NULL
LEN_MAX <- NULL
POS_TOL <- 100L
LEN_TOL <- 100L
POS_TOL0 <- 0L
LEN_TOL0 <- 0L

samples <- sort(unique(as.character(DBI::dbGetQuery(con, "SELECT sample FROM agg_sample")$sample)))

## ---- 单基因 ----------------------------------------------------------------
gene_out <- list()
for (g in genes) {
  r <- gb_gene_query(con, g, flank = flank, types = TYPES, len_min = LEN_MIN, len_max = LEN_MAX)
  gene_out[[g]] <- list(
    ok = isTRUE(r$ok),
    message = if (is.null(r$message)) "" else as.character(r$message),
    info = pack(r$gene, cols = c("gene", "chr", "start", "end", "strand", "length",
                                 "n_cds", "n_utr5", "n_utr3")),
    hits = pack(r$hits, floats = "len",
                cols = c("sample", "chr", "start", "end", "type", "class", "len", "id",
                         "n_samples", "region")),
    summary = pack(r$summary, cols = c("sample", "type", "n")),
    region_summary = pack(r$region_summary, cols = c("region", "n"))
  )
}

## ---- 多基因（矩阵的数据源） -------------------------------------------------
multi <- gb_gene_query_multi(con, genes, flank = flank, types = TYPES,
                             len_min = LEN_MIN, len_max = LEN_MAX)
multi_out <- list(
  ok = isTRUE(multi$ok),
  n_genes = as.integer(multi$n_genes),
  n_found = as.integer(multi$n_found),
  ## 用 as.list() 包一层：auto_unbox 会把长度 1 的字符串压成标量，
  ## 下游就得区分「字符串」和「字符串数组」，很容易漏判
  not_found = as.list(as.character(multi$not_found)),
  message = if (is.null(multi$message)) "" else as.character(multi$message),
  genes = pack(multi$genes, cols = c("gene", "chr", "start", "end", "strand", "length",
                                     "n_cds", "n_utr5", "n_utr3")),
  hits = pack(multi$hits, floats = "len",
              cols = c("Gene", "sample", "chr", "start", "end", "type", "class", "len",
                       "id", "n_samples", "region")),
  summary = pack(multi$summary, cols = c("Gene", "sample", "type", "n")),
  region_summary = pack(multi$region_summary, cols = c("Gene", "region", "n"))
)

## ---- 矩阵（含 sv_matrix_wide 的照抄实现） ----------------------------------
widify <- function(m, gene = NULL) {
  if (is.null(m) || is.null(m$svs) || !nrow(m$svs)) return(NULL)
  grid <- m$svs[, .(sample = m$all_samples), by = .(Gene, sv_ord, label)]
  grid <- merge(grid, m$mat[, .(Gene, sv_ord, sample, present = 1L)],
                by = c("Gene", "sv_ord", "sample"), all.x = TRUE)
  grid[is.na(present), present := 0L]
  grid[, present := as.integer(present == 1L)]
  wide <- data.table::dcast(grid, Gene + sv_ord + label ~ sample,
                            value.var = "present", fill = 0L)
  wide <- wide[order(Gene, sv_ord)]
  wide[, sv_ord := NULL]
  data.table::setnames(wide, "label", "SV")
  if (!is.null(gene)) wide <- wide[as.character(Gene) == gene]
  wide
}

matrix_pack <- function(m) {
  if (is.null(m) || is.null(m$mat) || !nrow(m$mat)) {
    return(list(n_sv = 0L, mat = list(n = 0L, md5 = NA_character_),
                svs = list(n = 0L, md5 = NA_character_), wide = list(n = 0L, md5 = NA_character_),
                by_gene = list()))
  }
  w <- widify(m)
  by_gene <- list()
  for (g in unique(as.character(m$svs$Gene))) {
    by_gene[[g]] <- pack(widify(m, g), cols = names(widify(m, g)))
  }
  list(
    n_sv = as.integer(m$n_sv),
    all_samples = as.character(m$all_samples),
    mat = pack(m$mat, cols = c("Gene", "cl", "sample", "sv_ord", "label")),
    svs = pack(m$svs, cols = c("Gene", "chr", "cl", "start", "end", "type", "sv_ord", "label")),
    wide = pack(w, cols = names(w)),
    by_gene = by_gene
  )
}

m100 <- gb_sv_presence_matrix(multi$hits, pos_tol = POS_TOL, len_tol = LEN_TOL,
                              all_samples = samples)
m0 <- gb_sv_presence_matrix(multi$hits, pos_tol = POS_TOL0, len_tol = LEN_TOL0,
                            all_samples = samples)

## ---- 基因片段与 INS/DEL 轨道（P4 的另一半，P5 画轨道直接吃这份数据） ----
g_first <- gb_gene_info(con, genes[1])
seg <- gb_gene_segments(con, g_first)
ins0 <- gb_gene_insdel(con, g_first, flank = flank, len_min = 0, all_samples = samples)
ins100 <- gb_gene_insdel(con, g_first, flank = flank, len_min = 100, all_samples = samples)

EV_COLS <- c("Gene", "chr", "sample", "type", "start", "end", "len", "region", "n_rec")
WIN_COLS <- c("Gene", "chr", "gene_start", "gene_end", "strand", "win_start", "win_end")

insdel_out <- list(
  gene = genes[1],
  segments = pack(seg, cols = c("start", "end", "kind", "Gene")),
  len_min0 = list(
    events = pack(ins0$events, floats = "len", cols = EV_COLS),
    window = pack(ins0$window, cols = WIN_COLS),
    all_samples = as.list(as.character(ins0$all_samples)),
    n_all = as.integer(ins0$n_all)
  ),
  len_min100 = list(
    events = pack(ins100$events, floats = "len", cols = EV_COLS),
    window = pack(ins100$window, cols = WIN_COLS),
    all_samples = as.list(as.character(ins100$all_samples)),
    n_all = as.integer(ins100$n_all)
  )
)

payload <- list(
  generator = "R/query.R::gb_gene_query_multi + gb_sv_presence_matrix",
  generated_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  r_version = paste(R.version$major, R.version$minor, sep = "."),
  db = list(file = basename(db_file), size = as.numeric(file.size(db_file)),
            mtime = as.numeric(file.info(db_file)$mtime)),
  args = list(genes = genes, flank = as.integer(flank), types = NULL,
              len_min = NULL, len_max = NULL, pos_tol = POS_TOL, len_tol = LEN_TOL),
  samples = samples,
  genes = gene_out,
  multi = multi_out,
  matrix = matrix_pack(m100),
  matrix_tol0 = matrix_pack(m0),
  insdel = insdel_out
)

jsonlite::write_json(payload, out_json, auto_unbox = TRUE, digits = NA,
                     pretty = TRUE, na = "null", null = "null")

cat(sprintf("已写出查询黄金值: %s\n  基因 %d 个（命中 %d）/ 簇 %d（tol 100）/ 簇 %d（tol 0）\n",
            out_json, length(genes), sum(vapply(gene_out, function(x) x$hits$n > 0, TRUE)),
            if (is.null(m100)) 0L else m100$n_sv, if (is.null(m0)) 0L else m0$n_sv))
