## =============================================================================
##  test_sv_matrix.R  --  存在/缺失矩阵热图的两种画法（按基因分面 / 全部合并）
##
##  守的是这几件容易悄悄坏掉的事：
##    · 池化（merged = TRUE）必须把**所有** SV 都放进一张图，不许按基因截断；
##    · 池化图的行序 = 携带样本数降序（核心 SV 在上、私有 SV 在下）；
##    · 池化图不分面，分面图仍按基因分面；
##    · 多基因池化时行标签带基因名（否则光看坐标分不清是哪个位点）；
##    · 行数超上限要截断并在副标题写明省略多少（不能默默丢数据）；
##    · 单基因时两种画法的行集合一致（只是组织方式不同）。
##
##  用法（在 syri_online 目录下）：
##    Rscript tests/test_sv_matrix.R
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

## ---- 造数据 ----------------------------------------------------------------
## G1：DEL 100–200 被 4 个样本全带（最共享）；INS、DUP 各自私有
## G2：INV 500–600 被 2 个样本带；TRANS 900–950 只 1 个样本有
mk_hits <- function() {
  data.table::data.table(
    Gene   = c(rep("G1", 7), rep("G2", 4)),
    sample = c("S1","S1","S1","S2","S3","S4","S4",  "S1","S2","S3","S4"),
    type   = c("DEL","INS","DEL","DEL","DEL","DEL","DUP",  "INV","INV","INV","TRANS"),
    chr    = c(rep("chr1", 7), rep("chr2", 4)),
    start  = c(100,300,100,100,100,100,700,  500,500,500,900),
    end    = c(200,300,200,200,200,200,800,  600,600,600,950),
    len    = c(100,1,100,100,100,100,100,    100,100,100,50),
    region = "CDS")
}
m <- gb_sv_presence_matrix(mk_hits(), pos_tol = 50L, len_tol = 50L,
                           all_samples = c("S1","S2","S3","S4"))
## G1: DEL(100-200) / INS(300) / DUP(700) 三簇；G2: INV(500-600) / TRANS(900-950) 两簇
chk("矩阵构造成功", !is.null(m) && nrow(m$svs) == 5L, sprintf("%d 条簇", nrow(m$svs)))

## ---- 1. 分面图（旧行为不变）------------------------------------------------
cat("== 1. 按基因分面 ==\n")
p_facet <- gb_plot_sv_matrix(m)
chk("返回 ggplot", inherits(p_facet, "ggplot"))
chk("按基因分了面", inherits(p_facet$facet, "FacetWrap"), class(p_facet$facet)[1])
chk("标题是跨样本版本", grepl("across samples", p_facet$labels$title, fixed = TRUE),
    p_facet$labels$title)
chk("行标签不带基因前缀", !any(grepl("^G[12]  ", as.character(p_facet$data$y_lab))))

## ---- 2. 池化图 ---------------------------------------------------------------
cat("== 2. 全部 SV 合并 ==\n")
p_merge <- gb_plot_sv_matrix(m, merged = TRUE)
chk("返回 ggplot", inherits(p_merge, "ggplot"))
chk("不分面", inherits(p_merge$facet, "FacetNull"), class(p_merge$facet)[1])
chk("标题写明全部合并", grepl("all SVs merged", p_merge$labels$title, fixed = TRUE),
    p_merge$labels$title)
chk("两个基因都进图", setequal(unique(as.character(p_merge$data$Gene)), c("G1","G2")),
    paste(sort(unique(as.character(p_merge$data$Gene))), collapse = ","))
chk("行数 = 全部簇数（没有被基因上限砍掉）",
    nlevels(p_merge$data$row_key) == nrow(m$svs),
    sprintf("%d vs %d", nlevels(p_merge$data$row_key), nrow(m$svs)))

## 行序 = 携带样本数降序：4 样本全带的 DEL 100–200 必须在最上面那一行。
## 注意 ggplot 的离散 y 轴自下而上排，所以「数据里的第一行」= levels 的最后一个。
lev <- levels(p_merge$data$row_key)
first_key <- rev(lev)[1L]
first_lab <- p_merge$data[row_key == first_key]$y_lab[1L]
chk("第一行是共享最广的 SV（DEL 100–200）",
    grepl("DEL 100\u2013200", first_lab, fixed = TRUE), first_lab)
chk("第一行带基因名前缀（多基因）", grepl("^G1  ", first_lab), first_lab)
last_key <- rev(lev)[length(lev)]
last_lab <- p_merge$data[row_key == last_key]$y_lab[1L]
chk("最后一行是私有 SV（只有 1 个样本）", grepl("TRANS", last_lab, fixed = TRUE), last_lab)

## 携带样本数与排序单调不增
ord <- p_merge$data[, .(lab = y_lab[1L]), by = row_key]
ord[, key := match(row_key, rev(lev))]   # rev() = 从上到下
data.table::setorder(ord, key)
carrier_of <- function(labs) {
  vapply(labs, function(x) {
    g <- if (grepl("^G1", x)) "G1" else "G2"
    l <- sub("^G[12]  ", "", x)
    hit <- m$svs[as.character(Gene) == g & label == l]
    if (!nrow(hit)) return(NA_integer_)
    as.integer(m$mat[as.character(Gene) == g & sv_ord == hit$sv_ord[1L],
                     data.table::uniqueN(sample)])
  }, integer(1), USE.NAMES = FALSE)
}
carry <- carrier_of(ord$lab)
chk("从上到下携带样本数单调不增", all(diff(carry) <= 0L), paste(carry, collapse = "-"))
chk("最上面一行确实画在图顶（levels 反向）",
    identical(rev(levels(p_merge$data$row_key))[1L], first_key))

## ---- 3. 单基因：两种画法行集合一致 ------------------------------------------
cat("== 3. 单基因时两种画法一致 ==\n")
m1 <- gb_sv_presence_matrix(mk_hits()[Gene == "G1"], pos_tol = 50L, len_tol = 50L,
                            all_samples = c("S1","S2","S3","S4"))
p_f1 <- gb_plot_sv_matrix(m1)
p_m1 <- gb_plot_sv_matrix(m1, merged = TRUE)
chk("单基因分面图不分面", inherits(p_f1$facet, "FacetNull"))
chk("单基因两种画法行数相同",
    nlevels(p_f1$data$row_key) == nlevels(p_m1$data$row_key),
    sprintf("%d vs %d", nlevels(p_f1$data$row_key), nlevels(p_m1$data$row_key)))
chk("单基因行标签不带基因前缀",
    !any(grepl("^G1  ", as.character(p_m1$data$y_lab))))

## ---- 4. 行数上限 -------------------------------------------------------------
cat("== 4. 行数上限 ==\n")
p_cap <- gb_plot_sv_matrix(m, merged = TRUE, max_rows = 2L)
chk("截断到 2 行", nlevels(p_cap$data$row_key) == 2L, nlevels(p_cap$data$row_key))
sub <- p_cap$labels$subtitle %||% ""
chk("副标题写明省略数", grepl("first 2 of 5 SV rows shown", sub, fixed = TRUE),
    gsub("\n", " | ", sub))
chk("默认上限 = GB_MATRIX_MAX_ROWS",
    isTRUE(eval(formals(gb_plot_sv_matrix)$max_rows) == GB_MATRIX_MAX_ROWS),
    GB_MATRIX_MAX_ROWS)
chk("不截断时副标题不写省略", !grepl("omitted", p_merge$labels$subtitle %||% "", fixed = TRUE),
    gsub("\n", " | ", p_merge$labels$subtitle %||% ""))

## ---- 4b. 单基因下拉（gene = 参数）--------------------------------------------
cat("== 4b. 按基因页签的单基因视图 ==\n")
p_g1 <- gb_plot_sv_matrix(m, gene = "G1")
chk("返回 ggplot", inherits(p_g1, "ggplot"))
chk("只画选中基因，不再分面", inherits(p_g1$facet, "FacetNull"),
    class(p_g1$facet)[1])
chk("图里只有 G1 的行", identical(unique(as.character(p_g1$data$Gene)), "G1"),
    paste(unique(as.character(p_g1$data$Gene)), collapse = ","))
chk("G1 的三条簇都在", nlevels(p_g1$data$row_key) == 3L, nlevels(p_g1$data$row_key))
chk("单基因行标签不带基因前缀",
    !any(grepl("^G[12]  ", as.character(p_g1$data$y_lab))))
sub_g1 <- p_g1$labels$subtitle %||% ""
chk("副标题写明基因名与规模",
    grepl("Gene: G1", sub_g1, fixed = TRUE) && grepl("3 SV rows", sub_g1, fixed = TRUE) &&
      grepl("4 samples", sub_g1, fixed = TRUE), gsub("\n", " | ", sub_g1))

## 换基因：G2 只有两条，且不与 G1 混
p_g2 <- gb_plot_sv_matrix(m, gene = "G2")
chk("切到 G2 后行集合换成 G2", identical(unique(as.character(p_g2$data$Gene)), "G2") &&
      nlevels(p_g2$data$row_key) == 2L,
    sprintf("%s / %d 行", paste(unique(as.character(p_g2$data$Gene)), collapse = ","),
            nlevels(p_g2$data$row_key)))

## 传一个不存在的基因：不能悄悄画成空图，退回分面（调用方选项已失效时的兜底）
p_bad <- gb_plot_sv_matrix(m, gene = "NOPE")
chk("无效基因名退回分面而不是空图",
    inherits(p_bad$facet, "FacetWrap") && nlevels(p_bad$data$row_key) == nrow(m$svs),
    sprintf("%s / %d 行", class(p_bad$facet)[1], nlevels(p_bad$data$row_key)))

## 单基因自己也可能一屏塞不下：按 sv_ord 截行并说明省略
p_g1cap <- gb_plot_sv_matrix(m, gene = "G1", max_rows = 2L)
chk("单基因也按行数上限截断", nlevels(p_g1cap$data$row_key) == 2L,
    nlevels(p_g1cap$data$row_key))
sub_cap <- p_g1cap$labels$subtitle %||% ""
chk("单基因截断写明省略位点数",
    grepl("first 2 of 3 SV rows shown", sub_cap, fixed = TRUE) &&
      grepl("later positions omitted", sub_cap, fixed = TRUE), gsub("\n", " | ", sub_cap))
chk("截断时保留靠前的位点（按 sv_ord）",
    identical(sort(as.integer(m$svs[Gene == "G1"]$sv_ord))[1:2],
              sort(as.integer(sub("^G1\\|", "",
                as.character(levels(p_g1cap$data$row_key))))))) 

## ---- 5. 空数据与边界 ---------------------------------------------------------
cat("== 5. 空数据 ==\n")
chk("NULL 输入返回空图而不报错", inherits(gb_plot_sv_matrix(NULL, merged = TRUE), "ggplot"))
chk("空 mat 返回空图",
    inherits(gb_plot_sv_matrix(list(mat = m$mat[0], svs = m$svs[0]), merged = TRUE), "ggplot"))
## max_rows = 0 / NA 不该把图画空或报错（内部夹到 >= 1）
chk("max_rows = 0 时夹到 1 行而不报错",
    nlevels(gb_plot_sv_matrix(m, merged = TRUE, max_rows = 0L)$data$row_key) == 1L,
    nlevels(gb_plot_sv_matrix(m, merged = TRUE, max_rows = 0L)$data$row_key))

cat(sprintf("\n==== 通过 %d / 失败 %d ====\n", PASS, FAIL))
quit(status = if (FAIL > 0L) 1L else 0L)
