## =============================================================================
##  test_gene_focus.R  --  基因查询「逐基因视图」的下拉选项与单基因绘图
##
##  这张合并卡（区域分布 / 各样本计数 / INS-DEL 轨道）一次只画一个基因，
##  下拉里只列「窗口里真有 SV」的基因。守的是：
##    · 有 SV 的基因才能进下拉（一条都没命中的基因选过去只会是三张空图）；
##    · 顺序 = 用户提交顺序，且不重复、不把空串当基因；
##    · 命中里有、注释里没有的基因（防御性）放最后，不能悄悄丢；
##    · 单基因绘图没有分面条，基因名必须出现在副标题里（导出 SVG 才能分辨）。
##
##  用法（在 syri_online 目录下）：
##    Rscript tests/test_gene_focus.R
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

## ---- 1. 下拉选项：只列有 SV 的基因 ------------------------------------------
cat("== 1. 下拉选项 ==\n")
found <- c("G1", "G2", "G3", "G4")           # 提交顺序
hit   <- c("G3", "G1", "G1", "G3")           # 命中里 G2/G4 一条都没有
g <- gb_focus_genes(found, hit)
chk("只保留命中过的基因", identical(g, c("G1", "G3")), paste(g, collapse = ","))
chk("顺序 = 提交顺序（不是字母序 / 不是命中顺序）",
    identical(g, c("G1", "G3")), paste(g, collapse = ","))
chk("去重（G1 命中两次只列一次）", length(g) == length(unique(g)))
chk("一个都没命中 → 空（下拉给提示而不是空列表）",
    identical(gb_focus_genes(found, character(0)), character(0)))
chk("命中为 NULL → 空", identical(gb_focus_genes(found, NULL), character(0)))
chk("注释里没查到任何基因时为给不出有 SV 的基因",
    identical(gb_focus_genes(character(0), c("X1", "X2")), c("X1", "X2")))
chk("命中里出现、注释里没有的基因排最后（防御性，不丢）",
    identical(gb_focus_genes(c("G1", "G2"), c("G1", "ZZZ", "AAA")),
              c("G1", "AAA", "ZZZ")))
chk("空串与 NA 不算基因",
    identical(gb_focus_genes(c("G1", "", NA), c("G1", "", NA)), "G1"))
chk("全空输入不报错", identical(gb_focus_genes(NULL, NULL), character(0)))

## ---- 2. 单基因绘图：基因名要进副标题 ----------------------------------------
cat("== 2. 单基因副标题 ==\n")
reg <- data.table::data.table(
  Gene = rep("BnaA01G0001000ZS", 3),
  region = c("gene_body", "upstream", "downstream"),
  n = c(5L, 2L, 1L))
pr <- gb_plot_gene_region(reg, focus_gene = "BnaA01G0001000ZS")
chk("区域分布副标题带基因名",
    grepl("BnaA01G0001000ZS", pr$labels$subtitle %||% "", fixed = TRUE),
    pr$labels$subtitle)
chk("单基因不再分面", inherits(pr$facet, "FacetNull"), class(pr$facet)[1])
chk("三个区域都画出来", nrow(as.data.frame(pr$data)) == 3L)
p_no <- gb_plot_gene_region(reg)
chk("不传基因名时副标题为空（多基因老用法不受影响）",
    is.null(p_no$labels$subtitle), as.character(p_no$labels$subtitle %||% "NULL"))

cnt <- data.table::data.table(
  Gene = rep("G1", 4), sample = c("S1", "S1", "S2", "S2"),
  type = c("DEL", "INS", "DEL", "DUP"), n = c(2L, 1L, 3L, 1L))
pc <- gb_plot_gene_sample(cnt, focus_gene = "G1")
chk("各样本计数副标题带基因名",
    identical(pc$labels$subtitle, "Gene G1"), pc$labels$subtitle)
chk("单基因不再分面", inherits(pc$facet, "FacetNull"), class(pc$facet)[1])
chk("按类型堆叠后仍是 4 行（不合并不同类型）",
    nrow(as.data.frame(pc$data)) == 4L)
pc_pool <- gb_plot_gene_sample(
  data.table::data.table(sample = "S1", type = "DEL", n = 2L), pooled_genes = 5L)
chk("汇总口径优先：不再写单个基因名",
    grepl("pooled", pc_pool$labels$subtitle, fixed = TRUE), pc_pool$labels$subtitle)

## ---- 3. 单基因图的高度（不再随基因数变化） ----------------------------------
cat("== 3. 高度 ==\n")
chk("单基因计数图 = 下限 320px", gb_facet_height(1L) == 320L,
    sprintf("%d px", gb_facet_height(1L)))
chk("单基因区域图 = 下限 320px", gb_facet_height(1L, per = 190L) == 320L,
    sprintf("%d px", gb_facet_height(1L, per = 190L)))

cat(sprintf("\n==== 通过 %d / 失败 %d ====\n", PASS, FAIL))
if (FAIL > 0L) quit(status = 1L)
