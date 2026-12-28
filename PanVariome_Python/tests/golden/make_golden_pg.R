#!/usr/bin/env Rscript
## =============================================================================
##  make_golden_pg.R -- 用 **R 版原始实现** 生成 P6 泛基因组黄金值
##
##  用法:
##     Rscript tests/golden/make_golden_pg.R <输出.json> [夹具目录]
##
##  做法:
##     · 只调真实函数（`R/pg_utils.R` 的全部），不重写一遍逻辑；
##     · 输入表由本脚本写出到夹具目录（`pg_fixtures/`），Python 侧读**同一份文件**，
##       避免两边各写一份测试数据而悄悄跑偏；
##     · 表格结果按「格式化后的整行」排序（radix = C 序）后取 md5；
##       浮点默认 `%.6f`，P 值/效应量这类跨数量级的列用 `%.8g`；
##     · **不覆盖** `pan_accumulation`：R 用 `set.seed()+sample.int()`，Python 用
##       `default_rng()`，置换序列本来就不同；那边只验结构性质（见 DECISIONS）。
##
##  为什么要单独钉 pt()：`multi_state_spearman` 的 P 来自
##     `cor.test(..., exact=FALSE)`，实测非精确分支就是 t 近似；Python 没有 scipy，
##     用自实现的不完全 Beta 函数算 t 分布，所以先把 `pt` 本身逐值钉住，
##     后面 P 值对不上时能立刻分清是「t 分布错」还是「公式错」。
## =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop("用法: Rscript make_golden_pg.R <输出.json> [夹具目录]", call. = FALSE)
}
out_json <- args[1]
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE),
                                                       value = TRUE)[1])))
if (is.na(here) || !nzchar(here)) here <- getwd()
fixture_dir <- if (length(args) >= 2L) args[2] else file.path(here, "pg_fixtures")
dir.create(fixture_dir, showWarnings = FALSE, recursive = TRUE)
rproj <- Sys.getenv("PANVAR_R_PROJECT", "D:/syri/syri_suite")

suppressWarnings(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
suppressWarnings(Sys.setlocale("LC_COLLATE", "en_US.UTF-8"))

suppressPackageStartupMessages(library(data.table))

load_r <- function(f) {
  eval(parse(text = readLines(f, encoding = "UTF-8", warn = FALSE), encoding = "UTF-8"),
       envir = globalenv())
}
load_r(file.path(rproj, "R", "pg_utils.R"))

## ---- 格式化与摘要 -----------------------------------------------------------

fmt_df <- function(d, floats = character(0), formats = list()) {
  if (is.null(d) || !nrow(d)) return(d)
  d <- as.data.frame(d)
  for (nm in names(d)) {
    v <- d[[nm]]
    if (is.factor(v)) v <- as.character(v)
    d[[nm]] <- if (!is.null(formats[[nm]])) {
      ifelse(is.na(v), "NA", sprintf(formats[[nm]], as.numeric(v)))
    } else if (nm %in% floats) {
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

md5_df <- function(d, floats = character(0), formats = list()) {
  d <- sort_rows(fmt_df(d, floats, formats))
  if (is.null(d) || !nrow(d)) return(NA_character_)
  f <- tempfile(fileext = ".tsv")
  on.exit(unlink(f), add = TRUE)
  data.table::fwrite(d, f, sep = "\t", col.names = FALSE, quote = FALSE,
                     na = "NA", eol = "\n")
  unname(tools::md5sum(f))
}

pack <- function(d, floats = character(0), formats = list(), cols = NULL) {
  if (is.null(d)) return(list(n = 0L, md5 = NA_character_, cols = character(0)))
  d <- as.data.frame(d)
  if (!nrow(d)) return(list(n = 0L, md5 = NA_character_, cols = character(0)))
  cols <- if (is.null(cols)) names(d) else cols
  list(n = nrow(d), md5 = md5_df(d[, cols, drop = FALSE], floats, formats), cols = cols)
}

## ---- 1. t 分布 --------------------------------------------------------------

qs <- c(-8, -3.5, -2.1, -1.0, -0.3, 0, 0.3, 1.0, 2.1, 3.5, 8, 12.5)
dfs <- c(1, 2, 3, 5, 10, 17.3, 30, 100)
tdist <- list()
for (df in dfs) {
  tdist[[sprintf("df=%s", format(df))]] <- list(
    q = qs, df = df,
    two_sided = sprintf("%.12g", 2 * stats::pt(-abs(qs), df)),
    cdf = sprintf("%.12g", stats::pt(qs, df))
  )
}

## Welch t 的 pt 也顺手钉一组（df 非整数）
tdist[["welch"]] <- list(
  q = c(0.5, 1.7, 4.2), df = 7.83,
  two_sided = sprintf("%.12g", 2 * stats::pt(-c(0.5, 1.7, 4.2), 7.83)),
  cdf = sprintf("%.12g", stats::pt(c(0.5, 1.7, 4.2), 7.83))
)

## ---- 2. 五类划分 ------------------------------------------------------------

classify <- list()
for (n in c(2L, 3L, 5L, 12L)) {
  occ <- 0:(n + 1)
  for (sc in c(TRUE, FALSE)) {
    for (sm in c(1L, 2L, 3L, 4L, 50L)) {
      key <- sprintf("n%d_sc%s_sm%d", n, ifelse(sc, "T", "F"), sm)
      classify[[key]] <- list(
        occ = occ, n = n, softcore = sc, shell_min = sm,
        cls = as.character(classify_occupancy(occ, n, sc, sm))
      )
    }
  }
}

## ---- 3. 分类表 / 汇总 / 每基因组计数 ----------------------------------------

## 固定矩阵：6 个 OG × 4 个基因组，覆盖 Core/Soft-core/Shell/Cloud/Private
mat_fixed <- matrix(c(
  1, 1, 1, 1,   # o1 Core
  1, 1, 1, 0,   # o2 Soft-core
  1, 1, 0, 0,   # o3 Shell
  1, 0, 0, 0,   # o4 Private
  2, 3, 0, 0,   # o5 Shell（拷贝数 >1）
  0, 0, 1, 1    # o6 Shell（occ=2 -> 但 shell_min=3 时落到 Cloud）
), nrow = 6, byrow = TRUE,
   dimnames = list(paste0("o", 1:6), c("gA", "gB", "gC", "gD")))

pan_fixed <- pan_classification(mat_fixed, softcore = TRUE, shell_min = 3)
pan_nosc  <- pan_classification(mat_fixed, softcore = FALSE, shell_min = 3)
pan_sm2   <- pan_classification(mat_fixed, softcore = TRUE, shell_min = 2)

matrix_block <- list(
  mat = pack(data.frame(Orthogroup = rownames(mat_fixed), mat_fixed,
                        check.names = FALSE, stringsAsFactors = FALSE),
             cols = c("Orthogroup", "gA", "gB", "gC", "gD")),
  pan = pack(pan_fixed, cols = c("Orthogroup", "Occupancy", "Class", "TotalCN")),
  pan_nosc = pack(pan_nosc, cols = c("Orthogroup", "Occupancy", "Class", "TotalCN")),
  pan_sm2 = pack(pan_sm2, cols = c("Orthogroup", "Occupancy", "Class", "TotalCN")),
  summary = pack(class_summary(pan_fixed), cols = c("Class", "n", "percentage"),
                 formats = list(percentage = "%.10g")),
  summary_nosc = pack(class_summary(pan_nosc), cols = c("Class", "n", "percentage"),
                      formats = list(percentage = "%.10g")),
  per_genome = pack(per_genome_class_counts(mat_fixed, pan_fixed),
                    cols = c("Genome", "Class", "OG_number")),
  summary_rows = as.character(class_summary(pan_fixed)$Class),
  summary_n = as.integer(class_summary(pan_fixed)$n)
)

## ---- 4. 读表与派生（写夹具文件，Python 读同一份） ---------------------------

gc_lines <- c(
  "Orthogroup\tgA\tgB\tgC\tgD\tTotal",
  "OG1\t3\t2\t1\t1\t7",
  "OG2\t0\t0\t2\t2\t4",
  "OG3\t0\t0\t0\t0\t0",
  "OG4\tNA\t1\t1\t1\t3"
)
trait_lines <- c(
  "ID\tgA\tgB\tgC\tgD",
  "height\t1.2\t3.4\t2.2\t5.1",
  "width\t5\tNA\t7\t9",
  "depth\t0.5\t0.7\t0.9\t1.1",
  "free\t10\t11\t12\t13"
)
og_lines <- c(
  "Orthogroup,gA,gB,gC,gD,Total",
  "OG1,3,2,1,1,7",
  "OG2,0,0,2,2,4"
)
semi_lines <- c(
  "Orthogroup;gA;gB",
  "OG1;1;2",
  "OG2;3;4"
)
writeLines(gc_lines, file.path(fixture_dir, "GeneCount.tsv"), useBytes = TRUE)
writeLines(trait_lines, file.path(fixture_dir, "trait.txt"), useBytes = TRUE)
writeLines(og_lines, file.path(fixture_dir, "og.txt"), useBytes = TRUE)
writeLines(semi_lines, file.path(fixture_dir, "semi.txt"), useBytes = TRUE)

gc <- load_gene_count(file.path(fixture_dir, "GeneCount.tsv"))
og <- load_og_matrix(file.path(fixture_dir, "og.txt"))
semi <- load_gene_count(file.path(fixture_dir, "semi.txt"))
tr <- load_trait_table(file.path(fixture_dir, "trait.txt"))
der <- derive_og_matrix(gc, tr)
der_nohdr <- derive_og_matrix(gc, NULL)

io_block <- list(
  gc_genomes = gc$genomes,
  gc_mat = pack(data.frame(Orthogroup = rownames(gc$mat), gc$mat,
                           check.names = FALSE, stringsAsFactors = FALSE),
                cols = c("Orthogroup", "gA", "gB", "gC", "gD")),
  og_genomes = og$genomes,
  og_mat = pack(data.frame(Orthogroup = rownames(og$mat), og$mat,
                           check.names = FALSE, stringsAsFactors = FALSE),
                cols = c("Orthogroup", "gA", "gB", "gC", "gD", "Total")),
  semi_genomes = semi$genomes,
  trait_genomes = tr$genomes,
  trait_df = pack(tr$df, cols = c("ID", "gA", "gB", "gC", "gD")),
  derived = pack(if (is.null(der)) NULL else
                   data.frame(Orthogroup = rownames(der$mat), der$mat,
                              check.names = FALSE, stringsAsFactors = FALSE),
                 cols = c("Orthogroup", "gA", "gB")),
  derived_genomes = der$genomes,
  derived_dropped = der$dropped,
  derived_file = der$file,
  derived_nohdr_genomes = der_nohdr$genomes,
  derived_nohdr = pack(data.frame(Orthogroup = rownames(der_nohdr$mat),
                                  der_nohdr$mat, check.names = FALSE,
                                  stringsAsFactors = FALSE),
                       cols = c("Orthogroup", "gA", "gB", "gC", "gD"))
)

## ---- 5. 累积曲线（确定性部分） ----------------------------------------------

## 固定曲线表：3 个基因组 × 4 次置换，可直接复现 summarise_curve
curve_fixed <- data.frame(
  Replicate = rep(1:4, each = 3),
  n_genomes = rep(1:3, times = 4),
  Pan  = c(10, 18, 22,  9, 17, 22,  11, 19, 22,  10, 18, 21),
  Core = c(5, 3, 2,  4, 3, 2,  6, 3, 2,  5, 2, 2)
)
curve_sum <- summarise_curve(curve_fixed)
curve_long <- curve_to_long(curve_sum)
curve_block <- list(
  sum = pack(curve_sum, cols = c("n_genomes", "Pan_mean", "Pan_lo", "Pan_hi",
                                 "Core_mean", "Core_lo", "Core_hi"),
             formats = list(Pan_mean = "%.10g", Pan_lo = "%.10g", Pan_hi = "%.10g",
                            Core_mean = "%.10g", Core_lo = "%.10g",
                            Core_hi = "%.10g")),
  long = pack(curve_long, cols = c("n_genomes", "Type", "Mean", "Lower", "Upper"),
              formats = list(Mean = "%.10g", Lower = "%.10g", Upper = "%.10g")),
  n_genomes = curve_sum$n_genomes
)

## ---- 6. 关联统计 ------------------------------------------------------------

## 8 个 OG × 6 个基因组，拷贝数 0..3 且含 2/3 状态两种情形
mat_assoc <- matrix(c(
  0, 1, 2, 3, 1, 2,   # a1 多状态
  0, 0, 1, 1, 2, 2,   # a2 多状态
  1, 1, 1, 0, 0, 0,   # a3 两状态
  0, 0, 2, 2, 2, 0,   # a4 两状态
  3, 3, 3, 3, 3, 3,   # a5 单状态（应被两种方法都跳过）
  0, 1, 0, 1, 0, 1,   # a6 两状态
  1, 2, 3, 0, 1, 2,   # a7 多状态
  2, 2, 0, 0, 3, 3    # a8 多状态
), nrow = 8, byrow = TRUE,
   dimnames = list(paste0("a", 1:8), paste0("g", 1:6)))

trait_assoc <- data.frame(
  ID = c("T1", "T2", "T3"),
  g1 = c(1.0, 10.0, -1.0),
  g2 = c(2.0, 11.0, -2.0),
  g3 = c(3.0, 12.5, 0.0),
  g4 = c(4.0, 9.0, 1.5),
  g5 = c(5.0, 8.0, 2.5),
  g6 = c(6.0, NA, 3.5),
  check.names = FALSE, stringsAsFactors = FALSE
)

assoc_genomes <- colnames(mat_assoc)
sp_none <- multi_state_spearman(mat_assoc, trait_assoc, assoc_genomes, adjust = "none")
sp_bh   <- multi_state_spearman(mat_assoc, trait_assoc, assoc_genomes, adjust = "BH")
tt_bh   <- two_state_ttest(mat_assoc, trait_assoc, assoc_genomes, adjust = "BH")
tt_none <- two_state_ttest(mat_assoc, trait_assoc, assoc_genomes, adjust = "none")

SP_COLS <- c("Orthogroup", "Trait", "N", "States", "EffectSize", "P", "P_adj",
             "negLog10P")
TT_COLS <- c("Orthogroup", "Trait", "State1", "State2", "N1", "N2", "Mean1", "Mean2",
             "SD1", "SD2", "Difference", "Direction", "P", "P_adj", "negLog10P")
NUM_G <- c("EffectSize", "P", "P_adj", "negLog10P", "Mean1", "Mean2", "SD1", "SD2",
           "Difference")

gfmt <- function(cols) {
  out <- list()
  for (cc in cols) out[[cc]] <- "%.8g"
  out
}

assoc_block <- list(
  mat = pack(data.frame(Orthogroup = rownames(mat_assoc), mat_assoc,
                        check.names = FALSE, stringsAsFactors = FALSE),
             cols = c("Orthogroup", assoc_genomes)),
  trait = pack(trait_assoc, cols = c("ID", assoc_genomes)),
  genomes = assoc_genomes,
  spearman_none = pack(sp_none, formats = gfmt(NUM_G), cols = SP_COLS),
  spearman_bh   = pack(sp_bh,   formats = gfmt(NUM_G), cols = SP_COLS),
  ttest_bh      = pack(tt_bh,   formats = gfmt(NUM_G), cols = TT_COLS),
  ttest_none    = pack(tt_none, formats = gfmt(NUM_G), cols = TT_COLS),
  ## 显著性排头几行逐值带出来（md5 对不上时能直接看出是哪一列）
  spearman_head = if (is.null(sp_bh)) NULL else
    lapply(seq_len(min(4L, nrow(sp_bh))), function(i)
      as.list(sp_bh[i, c("Orthogroup", "Trait", "N", "States")])),
  ttest_head = if (is.null(tt_bh)) NULL else
    lapply(seq_len(min(4L, nrow(tt_bh))), function(i)
      list(Orthogroup = tt_bh$Orthogroup[i], Trait = tt_bh$Trait[i],
           State1 = tt_bh$State1[i], State2 = tt_bh$State2[i],
           N1 = tt_bh$N1[i], N2 = tt_bh$N2[i],
           Mean1 = sprintf("%.10g", tt_bh$Mean1[i]),
           Mean2 = sprintf("%.10g", tt_bh$Mean2[i]),
           P = sprintf("%.10g", tt_bh$P[i]),
           P_adj = sprintf("%.10g", tt_bh$P_adj[i]))),
  ## BH 校正的原始 P 向量（验证 p.adjust 实现）
  p_adjust_in = c(0.01, 0.04, 0.03, 0.2, NA, 0.005),
  p_adjust_bh = sprintf("%.10g", stats::p.adjust(c(0.01, 0.04, 0.03, 0.2, NA, 0.005),
                                                 method = "BH"))
)

## ---- 7. 出图数据与单 OG 明细 ------------------------------------------------

plot_data <- two_state_plot_data(tt_bh, mat_assoc, trait_assoc, assoc_genomes,
                                 max_facet = 48)
plot_block <- list(
  data = pack(if (is.null(plot_data)) NULL else
                data.frame(plot_data$data[, c("Orthogroup", "Trait", "Genome")],
                           State = as.character(plot_data$data$State),
                           Value = plot_data$data$Value,
                           P_adj = plot_data$data$P_adj,
                           Facet = as.character(plot_data$data$Facet),
                           stringsAsFactors = FALSE),
              formats = list(Value = "%.10g", P_adj = "%.10g"),
              cols = c("Orthogroup", "Trait", "Genome", "State", "Value", "P_adj",
                       "Facet")),
  labels = pack(if (is.null(plot_data)) NULL else
                  data.frame(plot_data$labels[, c("Facet", "P_adj", "Label")],
                             y_max = plot_data$labels$y_max,
                             y_min = plot_data$labels$y_min,
                             y_position = plot_data$labels$y_position,
                             stringsAsFactors = FALSE),
                formats = list(P_adj = "%.10g", y_max = "%.10g", y_min = "%.10g",
                               y_position = "%.10g"),
                cols = c("Facet", "P_adj", "Label", "y_max", "y_min", "y_position"))
)

single <- single_og_table("a1", mat_assoc, trait_assoc, assoc_genomes,
                          c("T1", "T2"))
## 注意：名字不存在时 R 版会 `subscript out of bounds` 直接报错，Python 版返回空表
## （接口友好性上的刻意差异，见 docs/DECISIONS.md），所以这里不做 missing 的黄金值。
single_block <- list(
  table = pack(single, cols = c("Genome", "CopyNumber", "T1", "T2"))
)

## ---- 写出 -------------------------------------------------------------------

res <- list(
  generator = "tests/golden/make_golden_pg.R",
  generated_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  r_version = R.version.string,
  fixtures = basename(fixture_dir),
  tdist = tdist,
  classify = classify,
  matrix = matrix_block,
  io = io_block,
  curve = curve_block,
  assoc = assoc_block,
  plot = plot_block,
  single = single_block
)

if (!requireNamespace("jsonlite", quietly = TRUE)) stop("需要 jsonlite 包")
writeLines(jsonlite::toJSON(res, auto_unbox = TRUE, pretty = TRUE, null = "null",
                            na = "null", digits = NA),
           out_json, useBytes = TRUE)
cat(sprintf("已写出 %s（夹具：%s）\n", out_json, fixture_dir))
