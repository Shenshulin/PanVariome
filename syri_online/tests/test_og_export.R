## =============================================================================
##  test_og_export.R  --  ① 页「OG 结果下载」与「预览尺寸跟随导出尺寸」的回归测试
##
##  守两件事：
##    1) og_convert_result() 除了给分析用的 GeneCount，还要落两张同形状的矩阵：
##         OG_counts_matrix.tsv     OG × 物种 计数
##         OG_gene_ids_matrix.tsv   OG × 物种 基因 ID（逗号分隔，空则为空）
##       两张表的行序/列序必须一致，否则用户拿去跟 Orthogroups.tsv 对不上。
##    2) pg_export_size() / pg_preview_h() 的换算：
##         高度 = 容器宽度 × (导出高 / 导出宽)
##       输入框为空或非法时回落到默认尺寸，极端尺寸被夹在上下限内。
##
##  用法（在 syri_online 目录下）：Rscript tests/test_og_export.R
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

suppressPackageStartupMessages(source("global.R", encoding = "UTF-8"))

## ---- 造一份最小的 OrthoFinder 结果目录 --------------------------------------
rd <- file.path(tempdir(), "of_results")
un_dir <- file.path(rd, "Orthogroups")
dir.create(un_dir, recursive = TRUE, showWarnings = FALSE)

og_tsv <- file.path(un_dir, "Orthogroups.tsv")
writeLines(c(
  paste("Orthogroup", "SpA", "SpB", "SpC", sep = "\t"),
  paste("OG0000000", "a1, a2, a3", "b1", "c1, c2", sep = "\t"),
  paste("OG0000001", "a4", "", "c3", sep = "\t"),
  paste("OG0000002", "", "b2", "", sep = "\t")
), og_tsv, useBytes = TRUE)

## 官方 GeneCount 与上面逐格一致，否则 og_convert_result() 会阻断转换
gc_tsv <- file.path(un_dir, "Orthogroups.GeneCount.tsv")
writeLines(c(
  paste("Orthogroup", "SpA", "SpB", "SpC", "Total", sep = "\t"),
  paste("OG0000000", 3, 1, 2, 6, sep = "\t"),
  paste("OG0000001", 1, 0, 1, 2, sep = "\t"),
  paste("OG0000002", 0, 1, 0, 1, sep = "\t")
), gc_tsv, useBytes = TRUE)

out_dir <- file.path(tempdir(), "of_converted")
unlink(out_dir, recursive = TRUE)
conv <- og_convert_result(rd, out_dir, species_order = c("SpA", "SpB", "SpC"))
chk("og_convert_result() 成功", isTRUE(conv$ok),
    if (!isTRUE(conv$ok)) paste(conv$report$errors, collapse = "; ") else "")

cat("== 1. 两张矩阵落盘 ==\n")
p_cnt <- conv$paths$counts_matrix
p_ids <- conv$paths$gene_ids_matrix
chk("paths 里给了 counts_matrix", !is.null(p_cnt))
chk("paths 里给了 gene_ids_matrix", !is.null(p_ids))
chk("计数矩阵文件存在", !is.null(p_cnt) && file.exists(p_cnt))
chk("基因 ID 矩阵文件存在", !is.null(p_ids) && file.exists(p_ids))

cnt <- tryCatch(data.table::fread(p_cnt, data.table = FALSE, check.names = FALSE),
                error = function(e) NULL)
ids <- tryCatch(data.table::fread(p_ids, data.table = FALSE, check.names = FALSE),
                error = function(e) NULL)

cat("== 2. 计数矩阵的内容与形状 ==\n")
chk("计数矩阵 3 行 4 列（OG + 3 物种）",
    !is.null(cnt) && nrow(cnt) == 3L && ncol(cnt) == 4L,
    if (!is.null(cnt)) sprintf("%d×%d", nrow(cnt), ncol(cnt)) else "读取失败")
chk("列名顺序 = Orthogroup 后跟物种提交顺序",
    !is.null(cnt) && identical(names(cnt), c("Orthogroup", "SpA", "SpB", "SpC")),
    if (!is.null(cnt)) paste(names(cnt), collapse = ",") else "")
chk("不含 Total 列（避免与 GeneCount 混淆）",
    !is.null(cnt) && !"Total" %in% names(cnt))
chk("OG0000000 / SpA = 3", !is.null(cnt) && cnt$SpA[cnt$Orthogroup == "OG0000000"] == 3)
chk("OG0000001 / SpB = 0（该物种在此 OG 无基因）",
    !is.null(cnt) && cnt$SpB[cnt$Orthogroup == "OG0000001"] == 0)

cat("== 3. 基因 ID 矩阵的内容与形状 ==\n")
chk("ID 矩阵 3 行 4 列",
    !is.null(ids) && nrow(ids) == 3L && ncol(ids) == 4L,
    if (!is.null(ids)) sprintf("%d×%d", nrow(ids), ncol(ids)) else "读取失败")
chk("ID 矩阵行序与计数矩阵一致",
    !is.null(ids) && !is.null(cnt) && identical(ids$Orthogroup, cnt$Orthogroup))
chk("ID 矩阵列序与计数矩阵一致",
    !is.null(ids) && !is.null(cnt) && identical(names(ids), names(cnt)))
cell <- function(df, og, sp) if (is.null(df)) NA_character_ else as.character(df[[sp]][df$Orthogroup == og])
chk("OG0000000 / SpA 列出 a1, a2, a3", identical(cell(ids, "OG0000000", "SpA"), "a1, a2, a3"),
    cell(ids, "OG0000000", "SpA"))
chk("OG0000001 / SpB 为空（不是 NA 字符串）",
    identical(cell(ids, "OG0000001", "SpB"), ""), sprintf("'%s'", cell(ids, "OG0000001", "SpB")))
chk("ID 矩阵的基因数与计数矩阵逐格一致", {
  ok <- TRUE
  for (og in cnt$Orthogroup) for (sp in c("SpA", "SpB", "SpC")) {
    v <- cell(ids, og, sp)
    n <- if (is.na(v) || !nzchar(v)) 0L else length(strsplit(v, ",", fixed = TRUE)[[1]])
    if (n != as.integer(cnt[[sp]][cnt$Orthogroup == og])) ok <- FALSE
  }
  ok
})

cat("== 4. 预览尺寸换算 ==\n")
fake_session <- list(clientData = list(output_p_donut_width = 700))
fake_input <- list(p_donut_w = 7, p_donut_h = 5)

sz <- pg_export_size(fake_input, "p_donut")
chk("pg_export_size() 读到输入框的值", identical(unname(sz), c(7, 5)),
    paste(unname(sz), collapse = "×"))
chk("输入为空时回落到默认尺寸", {
  s2 <- pg_export_size(list(), "p_heat")
  identical(unname(s2), c(12, 7))
}, paste(unname(pg_export_size(list(), "p_heat")), collapse = "×"))
chk("非法值（0 / NA）也回落", {
  s3 <- pg_export_size(list(p_heat_w = 0, p_heat_h = NA_real_), "p_heat")
  identical(unname(s3), c(12, 7))
})

h <- pg_preview_h(fake_session, fake_input, "p_donut")
chk("7×5 在 700px 宽下预览高 = 700 × 5/7 = 500", h == 500L, sprintf("%d px", h))
chk("改成 12×7 后预览高跟着变", {
  h2 <- pg_preview_h(fake_session, list(p_donut_w = 12, p_donut_h = 7), "p_donut")
  h2 == round(700 * 7 / 12)
}, sprintf("%d px", pg_preview_h(fake_session, list(p_donut_w = 12, p_donut_h = 7), "p_donut")))
chk("长宽比一致（同一宽度下高/宽 = h/w）", {
  a <- pg_preview_h(fake_session, list(p_donut_w = 7, p_donut_h = 5), "p_donut") / 700
  b <- pg_preview_h(fake_session, list(p_donut_w = 14, p_donut_h = 10), "p_donut") / 700
  abs(a - b) < 0.01
})
chk("极端窄高被夹在上限内（1000px）", {
  h3 <- pg_preview_h(fake_session, list(p_donut_w = 2, p_donut_h = 60), "p_donut")
  h3 == 1000L
}, sprintf("%d px", pg_preview_h(fake_session, list(p_donut_w = 2, p_donut_h = 60), "p_donut")))
chk("14×4 这种宽扁尺寸不被下限挤掉（长宽比仍是 3.5）", {
  h5 <- pg_preview_h(fake_session, list(p_donut_w = 14, p_donut_h = 4), "p_donut")
  abs(700 / h5 - 14 / 4) < 0.01
}, sprintf("%d px", pg_preview_h(fake_session, list(p_donut_w = 14, p_donut_h = 4), "p_donut")))
chk("没有 clientData 宽度时用兜底宽度（760 × 5/7 ≈ 543）", {
  h4 <- pg_preview_h(list(clientData = list()), fake_input, "p_donut")
  h4 == round(760 * 5 / 7)
}, sprintf("%d px", pg_preview_h(list(clientData = list()), fake_input, "p_donut")))

cat("== 5. 每张图都有默认尺寸，且预览与导出同源 ==\n")
chk("PG_EXPORT_SIZE 覆盖 8 张图",
    all(c("p_donut", "p_occ", "p_stack", "p_curve", "p_heat",
          "p_volcano", "p_two", "p_single") %in% names(PG_EXPORT_SIZE)),
    paste(names(PG_EXPORT_SIZE), collapse = ","))

cat("== 6. 尺寸读数与下载按钮 ==\n")
lab <- pg_export_label(c(w = 7, h = 5), 300)
chk("读数格式：7.0 × 5.0 in · 2,100 × 1,500 px @ 300 dpi",
    identical(lab, "7.0 × 5.0 in · 2,100 × 1,500 px @ 300 dpi"), lab)
chk("dpi 改变时像素跟着变", identical(pg_export_label(c(w = 12, h = 7), 600),
                                     "12.0 × 7.0 in · 7,200 × 4,200 px @ 600 dpi"))
chk("export_ui() 里带读数占位（p_donut_info）", {
  html <- as.character(export_ui("p_donut", "Donut"))
  grepl('id="p_donut_info"', html, fixed = TRUE)
})

dl_html <- as.character(og_downloads_ui(1234L, 16L))
chk("下载区块含计数矩阵按钮", grepl('id="og_dl_counts"', dl_html, fixed = TRUE))
chk("下载区块含基因 ID 矩阵按钮", grepl('id="og_dl_ids"', dl_html, fixed = TRUE))
chk("下载区块写明表形状（OGs × species）",
    grepl("1234 OGs × 16 species", dl_html, fixed = TRUE))
chk("① 页 UI 里有下载区占位", {
  html <- as.character(og_ui())
  grepl('id="og_downloads"', html, fixed = TRUE)
})

cat(sprintf("\n==== 通过 %d / 失败 %d ====\n", PASS, FAIL))
if (FAIL > 0L) quit(status = 1L)
