## =============================================================================
##  test_gene_heatmap.R  --  基因查询「基因 × 基因组 SV 计数热图」
##
##  守的是三件容易悄悄坏掉的事：
##    · 缺的组合必须补 0（0 是结论："这个基因组在这个基因窗口里没有 SV"，
##      不是缺数据；少了这一格，热图会缺列、读者以为该基因组没测到）；
##    · 行序 = 用户提交顺序（与分面图、明细表一致），列序 = SV 数降序；
##    · 行/列各有上限，超了要截断并在副标题写明省略多少（不能默默丢数据）。
##
##  用法（在 syri_online 目录下）：
##    Rscript tests/test_gene_heatmap.R
## =============================================================================

.script_dir <- (function() {
  a <- commandArgs(trailingOnly = FALSE)
  m <- a[startsWith(a, "--file=")]
  if (length(m)) return(normalizePath(dirname(sub("^--file=", "", m[[1L]]))))
  getwd()
})()
base_dir <- normalizePath(dirname(.script_dir))
setwd(base_dir)

PASS <- 0L; FAIL <- 0L
chk <- function(label, cond, extra = "") {
  ok <- isTRUE(cond)
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  cat(sprintf("  [%s] %s %s\n", if (ok) "PASS" else "FAIL", label,
              if (nzchar(extra)) paste0("(", extra, ")") else ""))
}

suppressPackageStartupMessages({
  library(data.table); library(ggplot2)
})
ok_global <- tryCatch({ source("global.R", encoding = "UTF-8"); TRUE },
                      error = function(e) { cat("    ", conditionMessage(e), "\n"); FALSE })
chk("source(global.R) 无错误", ok_global)
if (!ok_global) { cat("\n==== 通过 0 / 失败 1 ====\n"); quit(status = 1L) }

## ---- 1. 完整网格 + 行序 + 列序 ----------------------------------------------
cat("== 1. 网格补零 / 行序 / 列序 ==\n")
d <- data.table::data.table(
  Gene   = c("G2", "G1", "G1", "G3"),
  sample = c("S1", "S1", "S2", "S2"),
  n      = c(3L, 1L, 2L, 1L))
p <- gb_plot_gene_heatmap(d, genes = c("G1", "G2", "G3"), samples = c("S1", "S2"))
gd <- as.data.frame(p$data)
chk("3 基因 × 2 样本 = 6 格（缺的组合补 0）", nrow(gd) == 6L, sprintf("%d 格", nrow(gd)))
chk("总计数守恒（3+1+2+1 = 7）", sum(gd$n) == 7, sprintf("%.0f", sum(gd$n)))
chk("G3×S1 这一格是 0 而不是缺失",
    gd$n[gd$Gene == "G3" & gd$sample == "S1"] == 0)
chk("行序 = 提交顺序（G1 在最上）",
    identical(levels(gd$Gene), c("G3", "G2", "G1")))
chk("列序 = SV 数降序（S1:4 条 > S2:3 条）",
    identical(levels(gd$sample), c("S1", "S2")))
chk("格子里是数字文本", all(grepl("^[0-9,]+$", gd$lab)))

## ---- 2. 一条 SV 都没有：仍要画出全零网格 ------------------------------------
cat("== 2. 窗口内没有 SV ==\n")
p0 <- gb_plot_gene_heatmap(NULL, genes = c("G1", "G2"), samples = c("S1", "S2"))
chk("NULL 输入仍返回可画的图（全 0 网格）",
    inherits(p0, "ggplot") && nrow(p0$data) == 4L && all(p0$data$n == 0))
chk("没有任何基因时给占位图", inherits(gb_plot_gene_heatmap(NULL, genes = character(0)), "ggplot"))

## ---- 3. 行 / 列上限与截断说明 ------------------------------------------------
cat("== 3. 行 / 列上限 ==\n")
g <- sprintf("G%03d", 1:80); s <- sprintf("S%02d", 1:60)
dbig <- data.table::data.table(Gene = rep(g, times = 60), sample = rep(s, each = 80))
dbig[, n := 2L]
pb <- gb_plot_gene_heatmap(dbig, genes = g, samples = s)
gb <- pb$data
chk(sprintf("行数截到 %d", GB_HEAT_MAX_GENES),
    data.table::uniqueN(gb$Gene) == GB_HEAT_MAX_GENES,
    sprintf("%d 行", data.table::uniqueN(gb$Gene)))
chk(sprintf("列数截到 %d", GB_HEAT_MAX_SAMPLES),
    data.table::uniqueN(gb$sample) == GB_HEAT_MAX_SAMPLES,
    sprintf("%d 列", data.table::uniqueN(gb$sample)))
chk("副标题写明省略了多少基因", grepl("60 of 80 genes", pb$labels$subtitle, fixed = TRUE),
    pb$labels$subtitle)
chk("副标题写明省略了多少基因组", grepl("40 of 60 genomes", pb$labels$subtitle, fixed = TRUE))
chk("截断后行序仍是提交顺序（保留前 60 个）",
    identical(levels(gb$Gene), rev(g[seq_len(GB_HEAT_MAX_GENES)])))

## ---- 3b. 导出用网格不截断（Inf 表示不限）-------------------------------------
gh_inf <- gb_gene_heat_grid(dbig, genes = g, samples = s,
                            max_genes = Inf, max_samples = Inf)
chk("max_genes / max_samples = Inf 时不截断（80 × 60）",
    nrow(gh_inf$grid) == 80L * 60L && !length(gh_inf$notes),
    sprintf("%d 格", nrow(gh_inf$grid)))

## ---- 3c. 宽表（CSV）：列序 = 图的列序，末尾有 Total --------------------------
cat("== 3c. 宽表导出 ==\n")
gw <- gb_gene_heat_grid(dbig, genes = g[1:3], samples = s[1:4])
w <- gb_gene_heat_wide(gw$grid, gw$genes, gw$samples)
chk("第一列是 Gene、末尾是 Total", names(w)[1] == "Gene" && names(w)[ncol(w)] == "Total",
    paste(names(w), collapse = ","))
chk("基因组列序与图一致", identical(names(w)[2:(ncol(w) - 1L)], gw$samples))
chk("Total = 该行之和",
    all(w$Total == rowSums(as.matrix(w[, 2:(ncol(w) - 1L), with = FALSE]))))
chk("满数据时每格都取到值（各 2）",
    all(as.matrix(w[, 2:(ncol(w) - 1L), with = FALSE]) == 2))
## 稀疏数据：缺的组合在宽表里也必须是 0，不能变成 NA / 缺列
gh_sp <- gb_gene_heat_grid(
  data.table::data.table(Gene = "G1", sample = "S1", n = 3L),
  genes = c("G1", "G2"), samples = c("S1", "S2"))
w_sp <- gb_gene_heat_wide(gh_sp$grid, gh_sp$genes, gh_sp$samples)
chk("稀疏数据的缺失组合在宽表里补 0（不是 NA）",
    nrow(w_sp) == 2L && ncol(w_sp) == 4L &&
      w_sp$S2[w_sp$Gene == "G1"] == 0 && w_sp$S2[w_sp$Gene == "G2"] == 0,
    paste(nrow(w_sp), "行 ×", ncol(w_sp), "列"))

## ---- 3d. 类型口径写进副标题 --------------------------------------------------
cat("== 3d. SV 类型口径 ==\n")
pt <- gb_plot_gene_heatmap(d, genes = c("G1", "G2"), samples = c("S1", "S2"), sv_type = "DEL")
chk("指定类型时副标题写明 \"SV type: DEL only.\"",
    grepl("SV type: DEL only.", pt$labels$subtitle, fixed = TRUE), pt$labels$subtitle)
pa <- gb_plot_gene_heatmap(d, genes = c("G1", "G2"), samples = c("S1", "S2"))
chk("不指定类型时旁白不提类型", !grepl("SV type:", pa$labels$subtitle, fixed = TRUE))

## ---- 4. 高度：行数 × 每行像素 ------------------------------------------------
cat("== 4. 容器高度 ==\n")
chk("1 行 → 下限高度", gb_heat_height(1) == 240L, sprintf("%d px", gb_heat_height(1)))
chk("20 行 = 20×24 + 120", gb_heat_height(20) == 20L * GB_HEAT_ROW_PX + 120L,
    sprintf("%d px", gb_heat_height(20)))
chk("不超过画布硬上限", gb_heat_height(500) <= GB_FACET_MAX_PX)

cat(sprintf("\n==== 通过 %d / 失败 %d ====\n", PASS, FAIL))
if (FAIL > 0L) quit(status = 1L)
