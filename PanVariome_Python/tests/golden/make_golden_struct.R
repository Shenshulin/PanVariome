#!/usr/bin/env Rscript
## =============================================================================
##  make_golden_struct.R -- 用 **R 版原始实现** 生成 P6 基因结构投影黄金值
##
##  用法:
##     Rscript tests/golden/make_golden_struct.R <输出.json> <库.db> <基因1,基因2,...> [flank]
##
##  取数原则（与 P3/P4/P5 一致）：
##     · 只调真实函数（`gb_gene_exons` / `gb_gene_structure` / `gb_pick_divergent`
##       / `gb_structure_n_rows`），不重写一遍逻辑；
##     · 表格结果按「格式化后的整行」排序（radix = C 序）后取 md5，行序不参与比对，
##       因为两侧的 `setorder()` / `sort()` 用的是不同 locale，行序本身也要单独验证，
##       所以这里**额外**把 stats 的 sample 顺序单独记下来；
##     · 浮点统一 `%.6f`，整数 `%.0f`，逻辑值 `TRUE`/`FALSE`，缺失 `NA`。
##
##  locale: 钉 `en_US.UTF-8`。R 的 `sort()` 受 locale 影响（大小写不敏感），而
##     `data.table::setorder()` 是 C 序（区分大小写）—— 两者在真实样本名上给出的
##     顺序**不同**，`gb_gene_structure()` 恰好两处都用到，所以顺序单独记、单独比。
## =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) {
  stop("用法: Rscript make_golden_struct.R <输出.json> <库.db> <基因1,基因2,...> [flank]",
       call. = FALSE)
}
out_json <- args[1]
db_file  <- normalizePath(args[2], winslash = "/", mustWork = TRUE)
genes    <- trimws(strsplit(args[3], ",")[[1]])
genes    <- unique(genes[nzchar(genes)])
flank    <- if (length(args) >= 4L) as.integer(args[4]) else 2000L
rproj    <- Sys.getenv("PANVAR_R_PROJECT", "D:/syri/syri_suite")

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

## ---- 格式化与摘要 -----------------------------------------------------------

fmt_df <- function(d, floats = character(0)) {
  if (is.null(d) || !nrow(d)) return(d)
  d <- as.data.frame(d)
  for (nm in names(d)) {
    v <- d[[nm]]
    if (is.factor(v)) v <- as.character(v)
    d[[nm]] <- if (nm %in% floats) {
      ifelse(is.na(v), "NA", sprintf("%.6f", as.numeric(v)))
    } else if (is.logical(v)) {
      ifelse(is.na(v), "NA", ifelse(v, "TRUE", "FALSE"))
    } else if (is.numeric(v) || is.integer(v)) {
      ifelse(is.na(v), "NA", sprintf("%.0f", as.numeric(v)))
    } else {
      ifelse(is.na(v), "NA", as.character(v))
    }
  }
  d
}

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
  if (is.null(d)) return(list(n = 0L, md5 = NA_character_, cols = character(0)))
  d <- as.data.frame(d)
  if (!nrow(d)) return(list(n = 0L, md5 = NA_character_, cols = character(0)))
  cols <- if (is.null(cols)) names(d) else cols
  list(n = nrow(d), md5 = md5_df(d[, cols, drop = FALSE], floats), cols = cols)
}

## 单行 → 具名列表（标量逐字记，供逐值比对）
scalar_row <- function(d) {
  if (is.null(d) || !nrow(d)) return(NULL)
  as.list(as.data.frame(d)[1L, , drop = FALSE])
}

## ---- 从 ggplot 图层取「真正画出来的数据」 ----------------------------------
## 这是最强的一条比对：不在这里重算任何坐标，直接读 `gb_plot_gene_structure()`
## 返回对象里各图层的 data。图层顺序与是否存在都随数据变化，所以按
## 「geom 类名 + 同类第几个」编号，并把每个图层摘要成 n + md5 + 列名。
##
## 列的选择是**两侧约定死的**（Python 侧 `structure_layer_digests()` 用同一份），
## 否则列顺序差异会变成假失败。
layer_cols <- function(d) {
  nm <- names(d)
  if (inherits(d, "waiver") || is.null(nm)) return(NULL)
  pick <- function(...) {
    want <- c(...)
    hit <- want[want %in% nm]
    if (length(hit)) hit else NULL
  }
  if ("mark_kind" %in% nm) {
    pick("mark_kind", "sample", "exon_id", "x1", "x2", "y", "w")
  } else if ("Gene" %in% nm) {
    pick("exon_id", "start", "end", "len", "kind", "x1", "x2", "y", "w", "rev")
  } else if ("reversed" %in% nm) {
    pick("sample", "exon_id", "x1", "x2", "y", "w", "kind", "reversed", "chrB",
         "q_start", "q_end", "q_len", "dlen", "block")
  } else if ("o" %in% nm) {
    pick("id", "x", "y", "o", "rev")
  } else if ("x1" %in% nm) {
    pick("y", "x1", "x2")
  } else if ("xm" %in% nm) {
    pick("xm", "y", "txt")
  } else if ("chr" %in% nm) {
    pick("x", "y", "chr")
  } else if ("xend" %in% nm) {
    pick("x", "xend", "y", "yend")
  } else {
    ## 比例尺文字走 `annotate("text")`（label 存参数里，data 只有 x/y）；
    ## 倒位标签走 `geom_text(data=d_rail, aes(label=lab))`（data 里有 lab 列）。
    ## 两边都按「实际有哪些列」取，顺带把倒位标签的文字也比上。
    pick("x", "y", "label", "lab")
  }
}

layer_digests <- function(p) {
  if (is.null(p) || !length(p$layers)) return(list())
  out <- list()
  cnt <- list()
  for (L in p$layers) {
    g <- class(L$geom)[1]
    ## 背景白底 annotate("rect") 是常量，不参与比对
    if (identical(g, "GeomRect")) next
    cnt[[g]] <- (if (is.null(cnt[[g]])) 0L else cnt[[g]]) + 1L
    d <- L$data
    if (is.null(d) || inherits(d, "waiver") || !nrow(d)) next
    cols <- layer_cols(d)
    if (is.null(cols)) next
    key <- sprintf("%s#%d", g, cnt[[g]])
    out[[key]] <- c(list(n = nrow(d), cols = cols),
                    list(md5 = md5_df(as.data.frame(d)[, cols, drop = FALSE])))
  }
  out
}

## ---- 主循环 -----------------------------------------------------------------

`%||%` <- function(a, b) if (is.null(a)) b else a

out <- list()
for (gn in genes) {
  gi <- gb_gene_info(con, gn)
  if (is.null(gi) || !nrow(gi)) {
    out[[gn]] <- list(ok = FALSE)
    next
  }
  ex  <- gb_gene_exons(con, gi)
  st  <- gb_gene_structure(con, gi, flank = flank)
  st_stats <- if (is.null(st)) NULL else st$stats

  ## 自动选样与行数（画图用）；stats 为空时两者分别是 character(0) / 1
  pick3 <- gb_pick_divergent(st_stats, 3L)
  pick_all <- gb_pick_divergent(st_stats, 8L)
  n_rows_auto <- gb_structure_n_rows(st, NULL, 16L)

  ## 指定样本时也要能复现（用 stats 里的前 4 个样本名）
  smp4 <- if (is.null(st_stats)) character(0)
          else utils::head(as.character(st_stats$sample), 4L)
  n_rows_sel <- gb_structure_n_rows(st, smp4, 16L)
  pick_sel <- gb_pick_divergent(
    if (is.null(st_stats)) NULL else st_stats[st_stats$sample %in% smp4], 3L)

  ## 真正画出来的东西：从 ggplot 图层取
  p_auto <- gb_plot_gene_structure(st, samples = NULL)
  p_sel  <- if (length(smp4)) gb_plot_gene_structure(st, samples = smp4) else NULL

  out[[gn]] <- list(
    ok = TRUE,
    info = pack(gi, cols = c("gene", "chr", "start", "end", "strand", "length",
                             "n_cds", "n_utr5", "n_utr3")),
    window = pack(st$window, cols = c("Gene", "chr", "gene_start", "gene_end",
                                      "strand", "win_start", "win_end")),
    exons = pack(ex, cols = c("Gene", "exon_id", "start", "end", "len", "kind")),
    pieces = pack(st$pieces, cols = c("sample", "exon_id", "ref_start", "ref_end",
                                      "q_start", "q_end", "block", "chrB",
                                      "reversed", "on_primary")),
    absent = pack(st$absent, cols = c("sample", "exon_id")),
    stats = pack(st$stats,
                 floats = c("anchor", "span_qry", "cov_pct"),
                 cols = c("sample", "primary_chr", "anchor", "span_ref", "span_qry",
                          "cov_pct", "chrB", "blocks", "n_block", "reason", "status")),
    ## 行序单独记：R 这边是 data.table::setorder(stats, sample) = C 序
    stats_order = if (is.null(st$stats)) character(0)
                  else as.character(st$stats$sample),
    ## 选样：pick_divergent 的返回值顺序就是画图的行序，必须逐值相等
    pick3 = as.character(pick3),
    pick_all = as.character(pick_all),
    pick_sel = as.character(pick_sel),
    samples_used = smp4,
    n_rows_auto = as.integer(n_rows_auto),
    n_rows_sel = as.integer(n_rows_sel),
    layers_auto = layer_digests(p_auto),
    layers_sel = layer_digests(p_sel)
  )
}

## ---- 独立验证：纯函数级（不依赖库） -----------------------------------------
## `.gb_union_len` / `.gb_map_q` / `.gb_absent_reason` 是纯逻辑，单独喂固定输入，
## 这样即使库里换数据，这三个的口径也能钉住。

units <- list(
  union_len = lapply(list(
    list(s = c(10, 20, 30), e = c(25, 45, 40), lo = 0,    hi = 100),
    list(s = c(10, 12, 14), e = c(11, 13, 15), lo = 0,    hi = 100),
    list(s = c(10, 10),     e = c(20, 20),     lo = 5,    hi = 15),
    list(s = numeric(0),    e = numeric(0),    lo = 0,    hi = 10),
    list(s = c(0, 5),       e = c(0, 5),       lo = 0,    hi = 10),
    list(s = c(-10, 200),   e = c(10, 300),    lo = 0,    hi = 100)
  ), function(a) list(args = a,
                      value = sprintf("%.6f", .gb_union_len(a$s, a$e, a$lo, a$hi)))),

  map_q = lapply(list(
    list(p = c(10, 20, 30), al = data.table::data.table(
      StartA = c(5, 25), EndA = c(15, 35), StartB = c(105, 225), slope = c(1, 1))),
    list(p = c(10, 20, 30), al = data.table::data.table(
      StartA = c(5), EndA = c(35), StartB = c(105), slope = c(2))),
    list(p = c(10), al = data.table::data.table(
      StartA = c(5), EndA = c(15), StartB = c(500), slope = c(-1))),
    list(p = c(10, 20), al = NULL),
    ## 重叠块：先到先得
    list(p = c(10, 20), al = data.table::data.table(
      StartA = c(5, 5), EndA = c(25, 25), StartB = c(1000, 2000), slope = c(1, 1)))
  ), function(a) list(
    p = a$p, al = if (is.null(a$al)) NULL else as.list(a$al),
    value = sprintf("%.6f", .gb_map_q(a$p, a$al)))),

  absent_reason = lapply(list(
    list(b = data.table::data.table(Type = "NOTAL", StartA = 100, EndA = 200,
                                    ChrB = NA_character_, StartB = NA_real_,
                                    EndB = NA_real_), gs = 150, ge = 160),
    list(b = data.table::data.table(Type = c("SYNAL", "INVDP"), StartA = c(100, 300),
                                    EndA = c(220, 400), ChrB = "c1",
                                    StartB = c(1, 1), EndB = c(121, 101)),
         gs = 150, ge = 350),
    list(b = data.table::data.table(Type = c("NOTAL", "INVDP"), StartA = c(100, 300),
                                    EndA = c(220, 400), ChrB = c(NA, "c1"),
                                    StartB = c(NA, 1), EndB = c(NA, 101)),
         gs = 150, ge = 350),
    list(b = data.table::data.table(Type = "SYNAL", StartA = 100, EndA = 220,
                                    ChrB = "c1", StartB = 1, EndB = 121),
         gs = 150, ge = 160),
    list(b = data.table::data.table(Type = character(0), StartA = numeric(0),
                                    EndA = numeric(0), ChrB = character(0),
                                    StartB = numeric(0), EndB = numeric(0)),
         gs = 150, ge = 160),
    list(b = data.table::data.table(Type = "SYNAL", StartA = 1000, EndA = 2000,
                                    ChrB = "c1", StartB = 1, EndB = 1001),
         gs = 150, ge = 160)
  ), function(a) list(
    ## `.gb_absent_reason` 只读这三列，原样带出来即可复现
    Type = as.character(a$b$Type), StartA = as.numeric(a$b$StartA),
    EndA = as.numeric(a$b$EndA),
    gs = a$gs, ge = a$ge, n_block = nrow(a$b),
    value = .gb_absent_reason(a$b, a$gs, a$ge,
                              c("SYNAL", "INVAL", "TRANSAL", "INVTRAL",
                                "DUPAL", "INVDPAL")))),

  ## 外显子合并：≤5 bp 间隙合并、链式传递、kind 判定。
  ## 这段是 `gb_gene_exons()` 函数体的**逐字拷贝**（那边绑了 con/gene 不好单喂），
  ## 用途只有钉住「间隙 = 5 合并 / = 6 断开」这个边界与 kind 的优先级。
  exon_merge = lapply(list(
    list(start = c(100, 106, 120), end = c(105, 110, 130),
         kind = c("CDS", "CDS", "CDS")),          # gap = 6 -> 断开
    list(start = c(100, 105), end = c(105, 110), kind = c("5' UTR", "CDS")),  # gap = 5 -> 合并
    list(start = c(100, 120), end = c(110, 130), kind = c("5' UTR", "3' UTR")),
    list(start = c(100, 200), end = c(110, 210), kind = c("3' UTR", "3' UTR")),
    list(start = c(100, 105, 110), end = c(200, 205, 210),
         kind = c("CDS", "5' UTR", "3' UTR"))     # 链式：最长片段吞掉后两个
  ), function(a) {
    seg <- data.table::data.table(start = a$start, end = a$end, kind = a$kind)
    data.table::setorder(seg, start, end)
    seg[, cmax := cummax(end)]
    seg[, gap := start - data.table::shift(cmax)]
    seg[1L, gap := NA_integer_]
    seg[, grp := cumsum(!is.na(gap) & gap > 5L) + 1L]
    ex <- seg[, .(start = min(start), end = max(end),
                  cds_bp = sum((end - start + 1L)[kind == "CDS"]),
                  n5 = sum(kind == "5' UTR"), n3 = sum(kind == "3' UTR")), by = grp]
    data.table::setorder(ex, start)
    ex[, kind := data.table::fifelse(cds_bp > 0L, "CDS",
                            data.table::fifelse(n5 >= n3, "5' UTR", "3' UTR"))]
    list(input = a, n = nrow(ex),
         start = ex$start, end = ex$end, kind = as.character(ex$kind))
  })
)

## ---- 写出 -------------------------------------------------------------------

res <- list(
  generator   = "tests/golden/make_golden_struct.R",
  generated_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  r_version   = R.version.string,
  db          = basename(db_file),
  args        = list(genes = genes, flank = as.integer(flank)),
  genes       = out,
  units       = units
)

jsonlite_ok <- requireNamespace("jsonlite", quietly = TRUE)
if (!jsonlite_ok) stop("需要 jsonlite 包", call. = FALSE)
writeLines(jsonlite::toJSON(res, auto_unbox = TRUE, pretty = TRUE, null = "null",
                            na = "null", digits = NA),
           out_json, useBytes = TRUE)
cat(sprintf("已写出 %s：%d 个基因，%d 组单元测试\n", out_json, length(out),
            length(units)))
