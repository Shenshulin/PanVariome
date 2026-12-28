#!/usr/bin/env Rscript
## =============================================================================
##  make_golden_og_pages.R -- 用**在线版** R 实现生成 OG Analysis ③~⑧ 页的黄金值
##
##  用法:
##     Rscript tests/golden/make_golden_og_pages.R [输出目录] [数据目录] [R 工程目录]
##
##  默认:
##     输出目录    tests/golden/og_pages
##     数据目录    D:/syri/syri_online/data/pangenome   （在线版示例数据）
##     R 工程目录  D:/syri/syri_online                   （在线版源码）
##
##  做法:
##    只调 `R/pg_utils.R` 的真实函数，按 `R/pg_module.R` 的 pg_server() 取数口径
##    逐页算一遍，结果落成 CSV/TXT。Python 侧读同一份输入算同样的东西再比。
##
##    注意 Core-Pan 曲线**不在此列**：R 用 set.seed()+sample.int()，Python 用
##    default_rng()，置换序列本来就不同；那条只比结构性质（见 DECISIONS）。
## =============================================================================

args <- commandArgs(trailingOnly = TRUE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=",
                                                      commandArgs(FALSE), value = TRUE)[1])))
out_dir <- if (length(args) >= 1L) args[1] else file.path(here, "og_pages")
## 输入默认用夹具目录里的副本（`og_pages/inputs/`），这样测试不依赖外部仓库；
## 需要重跑在线版示例数据时显式传第二、三个参数。
data_dir <- if (length(args) >= 2L) args[2] else file.path(out_dir, "inputs")
rproj <- if (length(args) >= 3L) args[3] else "D:/syri/syri_online"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

suppressWarnings(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
suppressWarnings(Sys.setlocale("LC_COLLATE", "en_US.UTF-8"))
suppressPackageStartupMessages(library(data.table))

## R 文件里有中文注释，按 UTF-8 解析（否则某些 locale 下 source() 直接报错）
source_utf8 <- function(f) {
  eval(parse(text = readLines(f, encoding = "UTF-8", warn = FALSE),
             encoding = "UTF-8"), envir = globalenv())
}
source_utf8(file.path(rproj, "R", "pg_utils.R"))

## ---- 数据（与在线版 ② Data 页 load_demo_data 同一条链）---------------------
gc <- load_gene_count(file.path(data_dir, "Orthogroups.GeneCount.tsv"))
trait <- load_trait_table(file.path(data_dir, "trait.txt"))
og <- derive_og_matrix(gc, trait)

meta <- list(
  gc_rows = nrow(gc$mat), gc_cols = ncol(gc$mat),
  og_rows = nrow(og$mat), og_cols = ncol(og$mat), og_dropped = og$dropped,
  gc_genomes = colnames(gc$mat),
  og_genomes = colnames(og$mat),
  traits = trait$df$ID
)
writeLines(jsonlite::toJSON(meta, auto_unbox = TRUE, digits = NA, pretty = TRUE),
           file.path(out_dir, "meta.json"))

## ---- ③ Pangenome composition（默认 pan_source = "gc"，全部基因组）----------
pan_gc  <- pan_classification(gc$mat, softcore = TRUE, shell_min = 3)
sum_gc  <- class_summary(pan_gc)
pg_cnt  <- per_genome_class_counts(gc$mat, pan_gc)

fwrite(pan_gc, file.path(out_dir, "comp_gc_pan.csv"))
fwrite(sum_gc, file.path(out_dir, "comp_gc_summary.csv"))
fwrite(pg_cnt, file.path(out_dir, "comp_gc_per_genome.csv"))

## 派生矩阵口径（pan_source = "og"）
pan_og <- pan_classification(og$mat, softcore = TRUE, shell_min = 3)
fwrite(pan_og, file.path(out_dir, "comp_og_pan.csv"))
fwrite(class_summary(pan_og), file.path(out_dir, "comp_og_summary.csv"))

## ---- ⑤ 热图排序与抽样 -----------------------------------------------------
order_of <- function(pan_df, mat, max_og) {
  occ <- pan_df$Occupancy
  ord <- order(pan_df$Class, -occ, pan_df$Orthogroup)
  idx <- ord
  if (length(idx) > max_og) idx <- idx[round(seq(1, length(idx), length.out = max_og))]
  rownames(mat)[idx]
}
writeLines(order_of(pan_gc, gc$mat, 400), file.path(out_dir, "heat_order_all.txt"))
writeLines(order_of(pan_gc, gc$mat, 50),  file.path(out_dir, "heat_order_50.txt"))

## ---- ⑥ 多状态 Spearman（派生矩阵 ∩ 性状基因组）----------------------------
genomes <- intersect(colnames(og$mat), names(trait$df))
multi <- multi_state_spearman(og$mat, trait$df, genomes,
                              min_n = 3, min_states = 3, adjust = "BH")
if (is.null(multi)) {
  writeLines("NULL", file.path(out_dir, "multi.csv"))
} else {
  fwrite(multi, file.path(out_dir, "multi.csv"))
}

## ---- ⑦ 双状态 Welch t -----------------------------------------------------
two <- two_state_ttest(og$mat, trait$df, genomes, min_group = 2, adjust = "BH")
if (is.null(two)) {
  writeLines("NULL", file.path(out_dir, "two.csv"))
} else {
  fwrite(two, file.path(out_dir, "two.csv"))
  sig <- two[two$P_adj < 0.05, , drop = FALSE]
  writeLines(as.character(nrow(sig)), file.path(out_dir, "two_sig_n.txt"))
}

## ---- ⑧ 单 OG 检索 --------------------------------------------------------
single_one <- function(og_id, trait_name) {
  cn  <- as.numeric(og$mat[og_id, genomes])
  val <- as.numeric(trait$df[which(trait$df$ID == trait_name)[1], genomes])
  d <- data.frame(Genome = genomes, CopyNumber = cn, Value = val,
                  stringsAsFactors = FALSE)
  d <- d[!is.na(d$Value) & !is.na(d$CopyNumber), ]
  st <- sort(unique(d$CopyNumber))
  res <- list(method = "-", p = NA_real_)
  if (length(st) == 2 && all(table(d$CopyNumber) >= 2)) {
    tt <- suppressWarnings(t.test(Value ~ CopyNumber, data = d, var.equal = FALSE))
    res <- list(method = "Welch t-test", p = tt$p.value)
  } else if (length(st) >= 2) {
    ct <- suppressWarnings(cor.test(d$CopyNumber, d$Value, method = "spearman",
                                    exact = FALSE))
    res <- list(method = "Spearman", p = ct$p.value)
  }
  list(detail = d, method = res$method, p = res$p)
}

picks <- list(
  list(og = rownames(og$mat)[1],                  trait = trait$df$ID[1]),
  list(og = rownames(og$mat)[10],                 trait = trait$df$ID[2]),
  list(og = rownames(og$mat)[nrow(og$mat)],       trait = tail(trait$df$ID, 1))
)
single_meta <- lapply(picks, function(pk) {
  r <- single_one(pk$og, pk$trait)
  fn <- sprintf("single_%s_%s.csv", pk$og, gsub("[^A-Za-z0-9]+", "_", pk$trait))
  fwrite(r$detail, file.path(out_dir, fn))
  list(og = pk$og, trait = pk$trait, file = fn,
       method = r$method, p = ifelse(is.na(r$p), NA, r$p))
})
writeLines(jsonlite::toJSON(single_meta, auto_unbox = TRUE, na = "null",
                            digits = NA, pretty = TRUE),
           file.path(out_dir, "single_meta.json"))

cat("golden written to", normalizePath(out_dir), "\n")
