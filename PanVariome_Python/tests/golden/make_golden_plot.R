#!/usr/bin/env Rscript
## =============================================================================
##  make_golden_plot.R -- 用 **R 版原始实现** 生成 P5 绘图黄金值
##
##  用法:
##     Rscript tests/golden/make_golden_plot.R <输出.json> <库.db> <基因1,基因2> [flank]
##
##  取数原则（与 P3/P4 一致）：
##     · 只调真实函数，不重写一份逻辑；
##     · 标量/表类结果（`gb_facet_pick`、`.gb_pick_labels`、`.gb_nice_len`、
##       `.gb_fmt_num`、`gb_facet_height`、`syri_chr_levels`、`.gb_sample_order`）
##       直接调用取值；
##     · 图形类结果**从 ggplot 对象里取图层数据**（`p$layers[[i]]$data`、y 轴
##       panel 参数），拿到的是 R 真实绘制用的坐标，而不是这里另算一遍；
##     · 密度曲线走 `syri_length_density_data()`（真实实现），Python 侧按相对
##       容差比（R 用 FFT 分箱近似，见 docs/DECISIONS.md）。
##
##  locale: R 的 sort()/order() 受 locale 影响。这里把 LC_COLLATE 钉到
##     en_US.UTF-8（大小写不敏感），与 Python 侧 sample_key=(lower, name) 一致。
## =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) {
  stop("用法: Rscript make_golden_plot.R <输出.json> <库.db> <基因1,基因2> [flank]",
       call. = FALSE)
}
out_json <- args[1]
db_file <- normalizePath(args[2], winslash = "/", mustWork = TRUE)
genes <- trimws(strsplit(args[3], ",")[[1]])
genes <- unique(genes[nzchar(genes)])
flank <- if (length(args) >= 4L) as.integer(args[4]) else 2000L
rproj <- Sys.getenv("PANVAR_R_PROJECT", "D:/syri/syri_suite")

suppressWarnings(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
suppressWarnings(Sys.setlocale("LC_COLLATE", "en_US.UTF-8"))

suppressPackageStartupMessages({
  library(data.table)
  library(DBI)
  library(RSQLite)
  library(ggplot2)
})

## R 在 C locale 下 source(encoding="UTF-8") 会在中文处解析失败，改成显式 UTF-8 解析
load_r <- function(f) {
  eval(parse(text = readLines(f, encoding = "UTF-8", warn = FALSE), encoding = "UTF-8"),
       envir = globalenv())
}
for (f in c("syri_io.R", "syri_plot.R", "gb_util.R", "query.R", "gb_plot.R")) {
  load_r(file.path(rproj, "R", f))
}

con <- DBI::dbConnect(RSQLite::SQLite(), db_file)
on.exit(try(DBI::dbDisconnect(con), silent = TRUE), add = TRUE)

## ---- 1. 标量工具 ------------------------------------------------------------
FMT_IN <- c(0, 1, 5, 999, 1000, -5, 1234.5, 12345.678, 1234567.891, 12345678.9,
            1e9, 0.5, 0.0001234, 3.14159, 8080, 1000000)
fmt_out <- vapply(FMT_IN, function(x) .gb_fmt_num(x), character(1))

NICE_IN <- c(0, 1, 2, 3, 5, 9, 10, 25, 70, 100, 1370, 4999, 0.7, 0.03, 123456789)
nice_out <- vapply(NICE_IN, function(x) as.numeric(.gb_nice_len(x)), numeric(1))

## 标签防重叠：三组既定输入（含「完全重叠」「首尾相接」「部分相交」）
pick_cases <- list(
  list(cx = c(0, 10, 20), w = c(4, 4, 4), prio = c(1, 2, 3)),
  list(cx = c(100, 101, 102), w = c(30, 30, 30), prio = c(5, 1, 9)),
  list(cx = c(0, 15, 30, 45, 60), w = c(16, 16, 16, 16, 16), prio = c(1, 1, 1, 1, 1)),
  list(cx = c(50, 50, 50), w = c(10, 20, 30), prio = c(3, 3, 3))
)
pick_out <- lapply(pick_cases, function(cs) {
  as.logical(.gb_pick_labels(cs$cx, cs$w, cs$prio))
})

fh_n <- 1:20
fh_out <- vapply(fh_n, function(n) gb_facet_height(n), integer(1))

pick_genes <- c("g1", "g2", "g3", "g4", "g5")
fp_cases <- list(
  list(genes = pick_genes, max_genes = 12L, sizes = NULL, max_total = NULL),
  list(genes = pick_genes, max_genes = 3L,  sizes = NULL, max_total = NULL),
  list(genes = pick_genes, max_genes = 12L, sizes = c(50, 80, 10, 200, 5), max_total = 120),
  list(genes = pick_genes, max_genes = 12L, sizes = c(50, 80, 10, 200, 5), max_total = 1000),
  list(genes = c("a", "a", "b"), max_genes = 12L, sizes = NULL, max_total = NULL)
)
fp_out <- lapply(fp_cases, function(cs) {
  pk <- gb_facet_pick(cs$genes, max_genes = cs$max_genes,
                      sizes = cs$sizes, max_total = cs$max_total)
  list(genes = as.list(as.character(pk$genes)), n_all = as.integer(pk$n_all),
       n_show = as.integer(pk$n_show), dropped = as.integer(pk$dropped),
       budget_hit = isTRUE(pk$budget_hit))
})

chr_in <- c("scaffoldC01", "scaffoldA01", SYRI_UNPLACED, "scaffoldA02", "scaffoldC01")
chr_out <- as.list(syri_chr_levels(chr_in))

## ---- 2. 样本顺序（走真实 agg 表） ------------------------------------------
tot <- DBI::dbGetQuery(con,
  "SELECT sample, SUM(n) AS n FROM agg_sample_type_chr GROUP BY sample")
tot <- data.table::as.data.table(tot)
so_counts <- as.list(stats::setNames(as.numeric(tot$n), tot$sample))
so_out <- as.list(.gb_sample_order(tot, by_col = "n"))

## ---- 3. 密度曲线（真实长度向量） -------------------------------------------
## 从 sv 表取固定行数的真实长度（ORDER BY rowid，可复现），不合成随机数据。
## 低长度段被大量 10 bp 的同一事件占满（sd(log10)=0 会被 R 判为不可估密度），
## 所以取 len > 500 的这一段：既保证变异度，又是真实数据。
dens_spec <- DBI::dbGetQuery(con,
  "SELECT sample, type, COUNT(*) AS n FROM sv
   WHERE type IN ('DEL','INS') AND len > 500
   GROUP BY sample, type HAVING n > 300 ORDER BY sample, type LIMIT 4")
len_by_file <- list()
for (i in seq_len(nrow(dens_spec))) {
  s <- dens_spec$sample[i]; t <- dens_spec$type[i]
  v <- DBI::dbGetQuery(con, sprintf(
    "SELECT len FROM sv WHERE sample = '%s' AND type = '%s' AND len > 500
     ORDER BY rowid LIMIT 2000", s, t))$len
  if (is.null(len_by_file[[s]])) len_by_file[[s]] <- list()
  len_by_file[[s]][[t]] <- as.numeric(v)
}
dens_types <- unique(dens_spec$type)
dens_res <- syri_length_density_data(len_by_file, dens_types, adjust = 1, lo = 1, hi = Inf)

dens_out <- if (is.null(dens_res$data)) {
  list(data = NULL, n_by_type = as.list(dens_res$n_by_type),
       skipped = as.list(as.character(dens_res$skipped)), msg = dens_res$msg)
} else {
  ## 只留每个 (Sample,Type) 的 32 个等距抽样点：完整 512 点 × 4 条曲线让 JSON 太大，
  ## 抽样点足以检验带宽、网格范围与曲线形状
  dd <- data.table::as.data.table(dens_res$data)
  dd[, .idx := seq_len(.N), by = .(Sample, Type)]
  dd <- dd[.idx %% 16L == 1L]
  list(
    data = lapply(seq_len(nrow(dd)), function(i) list(
      Sample = as.character(dd$Sample[i]), Type = as.character(dd$Type[i]),
      Len = as.numeric(dd$Len[i]), Dens = as.numeric(dd$Dens[i]))),
    n_by_type = as.list(dens_res$n_by_type),
    skipped = as.list(as.character(dens_res$skipped)),
    msg = dens_res$msg
  )
}

## ---- 4. INS/DEL 轨道几何（从 ggplot 图层里取） ------------------------------
samples <- sort(unique(as.character(DBI::dbGetQuery(con, "SELECT sample FROM agg_sample")$sample)))
g_first <- gb_gene_info(con, genes[1])
ins <- gb_gene_insdel(con, g_first, flank = flank, len_min = 0, all_samples = samples)
p_ins <- gb_plot_gene_insdel(ins, plot_px = 880)

## DEL 是 geom_rect 图层、INS 是 geom_segment 图层，两个都要（只看最后一个会漏掉一半）
ev_parts <- list(); lab_layer <- NULL
for (ly in p_ins$layers) {
  nm <- names(ly$data)
  if (all(c("x1", "x2", "w_px", "did") %in% nm)) {
    if (inherits(ly$geom, "GeomInteractiveText") || inherits(ly$geom, "GeomText")) {
      lab_layer <- ly
    } else {
      ev_parts[[length(ev_parts) + 1L]] <- data.table::as.data.table(ly$data)
    }
  }
}
ev_all <- data.table::rbindlist(ev_parts, fill = TRUE)
ev_all <- ev_all[order(y, start, type)]
y_lab <- ggplot2::ggplot_build(p_ins)$layout$panel_params[[1]]$y$get_labels()

ev_out <- lapply(seq_len(nrow(ev_all)), function(i) {
  r <- ev_all[i]
  list(Gene = as.character(r$Gene), sample = as.character(r$sample),
       type = as.character(r$type), start = as.numeric(r$start), end = as.numeric(r$end),
       len = as.numeric(r$len), region = as.character(r$region), n_rec = as.integer(r$n_rec),
       y = as.numeric(r$y), x1 = as.numeric(r$x1), x2 = as.numeric(r$x2),
       w_px = as.numeric(r$w_px), centre_px = as.numeric(r$centre_px),
       lab_px = as.numeric(r$lab_px), lab = as.character(r$lab),
       lab_rank = as.integer(r$lab_rank), show_lab = isTRUE(r$show_lab),
       did = as.character(r$did), tip = as.character(r$tip))
})
## 长度标注层：只记录「哪些事件有标注」，用来核对 pick_labels 的取舍
lab_rows <- if (is.null(lab_layer)) list() else lapply(seq_len(nrow(lab_layer$data)), function(i) {
  r <- lab_layer$data[i]
  list(did = as.character(r$did), lab = as.character(r$lab))
})

ins_out <- list(
  gene = as.character(g_first$gene), plot_px = 880,
  n_lane = length(y_lab) - 1L, y_lab = as.list(as.character(y_lab)),
  events = ev_out, labelled = lab_rows
)

## ---- 5. 存在/缺失矩阵的绘图网格（多基因，触发按行数预算） -------------------
## `gb_plot_sv_matrix()` 把算好的完整网格作为 ggplot 的 data 传进去（p$data），
## 所以直接取它：既拿到逐格 0/1，也拿到「按行数预算截断后」的真实基因与行序，
## 不用在这里重算一遍 facet_pick。
multi <- gb_gene_query_multi(con, genes, flank = flank, types = NULL,
                             len_min = NULL, len_max = NULL)
m <- gb_sv_presence_matrix(multi$hits, pos_tol = 100L, len_tol = 100L, all_samples = samples)
p_mat <- gb_plot_sv_matrix(m)
gd <- data.table::as.data.table(p_mat$data)

tile_dt2 <- data.table::data.table(
  Gene = as.character(gd$Gene),
  label = as.character(gd$label),
  sample = as.character(gd$sample),
  present = as.integer(as.character(gd$present) == "Present"))
## 横轴的实际顺序由 ggplot 的 discrete scale 决定（= R 的 sort(unique(sample))，
## 在 en_US locale 下大小写不敏感），所以从 build 后的轴标签取，而不是行出现顺序
x_lab <- as.character(ggplot2::ggplot_build(p_mat)$layout$panel_params[[1]]$x$get_labels())

tile_out <- lapply(seq_len(nrow(tile_dt2)), function(i) list(
  Gene = tile_dt2$Gene[i], label = tile_dt2$label[i],
  sample = tile_dt2$sample[i], present = tile_dt2$present[i]))

mat_out <- list(
  n_sv = as.integer(m$n_sv),
  all_samples = as.list(as.character(m$all_samples)),
  x_lab = as.list(x_lab),
  n_tiles = nrow(tile_dt2),
  genes_drawn = as.list(unique(tile_dt2$Gene)),
  ## 逐格 md5：按 (Gene, label, sample) 升序、制表符分隔、LF 换行，与 Python 侧同法
  tiles_md5 = local({
    td <- tile_dt2[order(Gene, label, sample, method = "radix")]
    f <- tempfile(fileext = ".tsv")
    data.table::fwrite(td, f, sep = "\t", col.names = FALSE, quote = FALSE, eol = "\n")
    h <- unname(tools::md5sum(f)); unlink(f); h
  }),
  ## 格子数不多时把逐格内容也带上，测试失败时能直接看出差在哪一行
  tiles = if (nrow(tile_dt2) <= 600L) tile_out else list()
)

## ---- 6. 写盘 ----------------------------------------------------------------
payload <- list(
  generator = "R/gb_plot.R + R/syri_plot.R + R/gb_util.R",
  generated_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  r_version = paste(R.version$major, R.version$minor, sep = "."),
  locale = list(ctype = Sys.getlocale("LC_CTYPE"), collate = Sys.getlocale("LC_COLLATE")),
  db = list(file = basename(db_file), size = as.numeric(file.size(db_file)),
            mtime = as.numeric(file.info(db_file)$mtime)),
  args = list(genes = genes, flank = as.integer(flank)),
  fmt_num = list(input = as.list(FMT_IN), out = as.list(unname(fmt_out))),
  nice_len = list(input = as.list(NICE_IN), out = as.list(unname(nice_out))),
  pick_labels = lapply(seq_along(pick_cases), function(i) list(
    cx = as.list(pick_cases[[i]]$cx), w = as.list(pick_cases[[i]]$w),
    prio = as.list(pick_cases[[i]]$prio), keep = as.list(pick_out[[i]]))),
  facet_height = list(n = as.list(fh_n), out = as.list(unname(fh_out))),
  facet_pick = fp_out,
  chr_levels = list(input = as.list(chr_in), out = chr_out),
  sample_order = list(counts = so_counts, out = so_out),
  density = dens_out,
  insdel = ins_out,
  matrix = mat_out
)

jsonlite::write_json(payload, out_json, auto_unbox = TRUE, digits = NA,
                     pretty = TRUE, na = "null", null = "null")

cat(sprintf("已写出绘图黄金值: %s\n  fmt %d / nice %d / pick %d / facet %d / 轨道事件 %d / 矩阵 tile %d\n",
            out_json, length(FMT_IN), length(NICE_IN), length(pick_cases),
            length(fp_cases), length(ev_out), length(tile_out)))
