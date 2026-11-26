## =============================================================================
##  test_og_adapter.R  --  OrthoFinder 结果适配层测试
##
##  用法（在 syri_suite 目录下）：
##    Rscript tests/test_og_adapter.R
##
##  fixture 来源：bpmdb 上真实跑出的一份 OrthoFinder 3.1.5 结果
##    （3 物种 894 条转运蛋白序列，179 个 OG，162 条未分配基因）
##  这是"已知正确"的基线，任何改动导致数字变化都会在这里暴露。
##
##  重点：
##    1) 自算计数与官方 GeneCount 必须逐格相等（这是"不静默丢数据"的兜底）；
##    2) 说明为什么不能用 HOG 文件计数（实测差距）；
##    3) 转换结果必须能被现有的 load_* 函数原样读取。
## =============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

base_dir <- normalizePath(".")
setwd(base_dir)
source("R/pg_utils.R",     encoding = "UTF-8")
source("R/og_adapter.R",   encoding = "UTF-8")

PASS <- 0L; FAIL <- 0L
chk <- function(label, cond, extra = "") {
  ok <- isTRUE(cond)
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  cat(sprintf("  [%s] %s %s\n", if (ok) "PASS" else "FAIL", label,
              if (nzchar(extra)) paste0("(", extra, ")") else ""))
}

fix <- file.path(base_dir, "tests", "fixture", "Results_test")
if (!dir.exists(file.path(fix, "Orthogroups"))) {
  stop("缺少 fixture：", fix)
}

out <- file.path(tempdir(), "og_adapter_out")
unlink(out, recursive = TRUE)

## ---------------------------------------------------------------- 定位
cat("\n== 结果目录定位 ==\n")
loc <- og_find_results_dir(fix)
chk("能定位 Results 目录", loc$ok, loc$message)

loc_parent <- og_find_results_dir(dirname(fix))
chk("从父目录也能定位（向下找 Results_*）", loc_parent$ok, loc_parent$message)

loc_bad <- og_find_results_dir(file.path(tempdir(), "no_such_dir_xyz"))
chk("不存在的目录被拒绝", isFALSE(loc_bad$ok))

## ---------------------------------------------------------------- 解析成员
cat("\n== 解析 Orthogroups.tsv ==\n")
og <- og_read_orthogroups(fix)
chk("解析成功", og$ok, og$message)
chk("OG 数 = 179", length(og$og) == 179L, length(og$og))
chk("物种数 = 3", length(og$species) == 3L, length(og$species))
chk("物种名正确", identical(sort(og$species), c("Bsub", "Ecoli", "Paer")),
    paste(og$species, collapse = ","))
chk("OG ID 保持原始编号", all(grepl("^OG[0-9]+$", og$og)),
    paste(utils::head(og$og, 2), collapse = ","))

## 成员确实是列表，且第一个 OG 的 Bsub 有 5 个基因（实测基线）
m1 <- og$members[["Bsub"]][[1]]
chk("首个 OG 的 Bsub 成员数 = 5", length(m1) == 5L, length(m1))
chk("成员是基因 ID 向量", is.character(m1) && all(nzchar(m1)),
    paste(utils::head(m1, 2), collapse = ","))

## ---------------------------------------------------------------- 计数与交叉校验
cat("\n== 计数与交叉校验 ==\n")
calc <- og_count_matrix(og$og, og$species, og$members)
chk("矩阵维度 179×3", identical(dim(calc), c(179L, 3L)), paste(dim(calc), collapse = "x"))
chk("总基因数 = 732", sum(calc) == 732L, sum(calc))

official <- og_read_gene_count(fix)
chk("读到官方 GeneCount", !is.null(official))
chk("官方表含 Total 列", isTRUE(official$has_total))

cc <- og_cross_check(calc, official)
chk("交叉校验可用", isTRUE(cc$available))
chk("交叉校验通过（逐格相等）", isTRUE(cc$ok), cc$message)
chk("不一致单元格数 = 0", cc$n_mismatch == 0L, cc$n_mismatch)
chk("比对单元格数 = 537", cc$n_cells == 537L, cc$n_cells)

## 官方 Total 应等于行和
chk("官方 Total = rowSums", all(official$total == rowSums(official$mat)),
    sum(official$total != rowSums(official$mat)))

## ---------------------------------------------- HOG 与 OG 的差异（关键证据）
cat("\n== HOG 与 OG 的差异（为什么不用 HOG 计数）==\n")
hog <- og_find_hog_file(fix)
chk("找到 HOG 文件", isTRUE(hog$ok), hog$reason)
chk("回退到 N1（根节点 N0 不存在）", identical(hog$level, "N1"), hog$level)
chk("回退原因写清楚了", grepl("未匹配到根节点", hog$reason), hog$reason)

hog_df <- .og_read_tsv(hog$file)
chk("HOG 表含 HOG/OG/Clade 三列",
    all(c("HOG", "OG", "Gene Tree Parent Clade") %in% names(hog_df)),
    paste(utils::head(names(hog_df), 4), collapse = ","))

## 用 HOG 计数会与 OG 计数不同 —— 这正是不能拿它生成 GeneCount 的原因
hog_counts <- vapply(c("Bsub", "Ecoli", "Paer"), function(sp) {
  sum(lengths(lapply(hog_df[[sp]], .og_split_cell)))
}, integer(1))
og_counts <- colSums(calc)
chk("HOG 总成员数 < OG 总成员数", sum(hog_counts) < sum(og_counts),
    sprintf("HOG=%d, OG=%d", sum(hog_counts), sum(og_counts)))

## 具体到第一个 OG：HOG 里 Bsub 为空，OG 里 Bsub 有 5 个
first_og <- og$og[1]
hog_row <- hog_df[hog_df$OG == first_og, , drop = FALSE]
chk("首个 OG 在 HOG 表里存在", nrow(hog_row) >= 1L, nrow(hog_row))
if (nrow(hog_row) >= 1L) {
  n_b_sub_hog <- length(.og_split_cell(hog_row$Bsub[1]))
  chk("HOG 首个 OG 的 Bsub 成员为 0（与 OG 的 5 不同）", n_b_sub_hog == 0L,
      sprintf("HOG=%d, OG=%d", n_b_sub_hog, calc[1, "Bsub"]))
}

## ---------------------------------------------------------------- 未分配
cat("\n== 未分配基因 ==\n")
un <- og_read_unassigned(fix)
chk("未分配基因数 = 162", un$n == 162L, un$n)
chk("按物种给出分布", length(un$by_species) == 3L,
    paste(sprintf("%s=%d", names(un$by_species), un$by_species), collapse = ","))
chk("未分配分布之和 = 总数", sum(un$by_species) == un$n)

## ---------------------------------------------------------------- 完整转换
cat("\n== 完整转换 ==\n")
res <- og_convert_result(fix, out, species_order = c("Bsub", "Ecoli", "Paer"))
chk("转换成功", isTRUE(res$ok), paste(res$report$errors, collapse = ";"))
chk("报告 n_og = 179", res$report$n_og == 179L, res$report$n_og)
chk("报告 n_species = 3", res$report$n_species == 3L)
chk("报告已分配基因 = 732", res$report$n_genes_assigned == 732L)
chk("报告未分配 = 162", res$report$n_genes_unassigned == 162L)
chk("报告标注 HOG 不参与主表",
    isFALSE(res$report$hog$used_for_tables))
chk("报告含交叉校验结论", isTRUE(res$report$cross_check$ok),
    res$report$cross_check$message)

chk("产出 GeneCount", file.exists(file.path(out, "Orthogroups.GeneCount.tsv")))
chk("不再产出 og.txt（矩阵改由 GeneCount 派生）", !file.exists(file.path(out, "og.txt")))
chk("产出 trait 模板", file.exists(file.path(out, "trait_template.txt")))
chk("产出成员表", file.exists(file.path(out, "orthogroup_members.tsv")))
chk("产出未分配基因（不静默丢弃）",
    file.exists(file.path(out, "Orthogroups_UnassignedGenes.tsv")))
chk("产出 JSON 报告", file.exists(file.path(out, "conversion_report.json")))

## ------------------------------------------------- 能被现有 load_* 原样读取
cat("\n== 与现有读取函数兼容 ==\n")
gc_tbl <- load_gene_count(file.path(out, "Orthogroups.GeneCount.tsv"))
chk("load_gene_count 可读", !is.null(gc_tbl$mat))
chk("load_gene_count 维度 179×3",
    identical(dim(gc_tbl$mat), c(179L, 3L)), paste(dim(gc_tbl$mat), collapse = "x"))
chk("load_gene_count 自动剔除 Total", !("Total" %in% gc_tbl$genomes),
    paste(gc_tbl$genomes, collapse = ","))
chk("load_gene_count 数值与自算一致",
    all(gc_tbl$mat[rownames(calc), colnames(calc)] == calc))

## 转换结果只给 GeneCount：没有性状表时派生矩阵保留全部物种、不裁列
og_tbl <- derive_og_matrix(gc_tbl, NULL)
chk("derive_og_matrix 可读", !is.null(og_tbl$mat))
chk("派生矩阵维度 179×3", identical(dim(og_tbl$mat), c(179L, 3L)))
chk("派生矩阵与 GeneCount 数值一致", all(og_tbl$mat == gc_tbl$mat))
chk("派生矩阵无 NA", !anyNA(og_tbl$mat))

tr_tbl <- load_trait_table(file.path(out, "trait_template.txt"))
chk("load_trait_table 可读", !is.null(tr_tbl$df))
chk("trait 模板列 = 3 物种", identical(tr_tbl$genomes, c("Bsub", "Ecoli", "Paer")),
    paste(tr_tbl$genomes, collapse = ","))
chk("trait 模板值为 NA（待填）", all(is.na(unlist(tr_tbl$df[, -1]))))

## ① 页「载入分析页」必须只靠 GeneCount：转换目录里根本没有 og.txt，
## 那行要是还写着 load_og_matrix(og.txt)，点按钮就会 fread 失败、
## 前端停在 recalculating，整页发灰（这是实际踩到的 bug）。
mod_src <- paste(readLines("R/og_module.R", warn = FALSE, encoding = "UTF-8"),
                 collapse = "\n")
chk("载入分析页不再读 og.txt", !grepl("load_og_matrix", mod_src, fixed = TRUE))
chk("载入分析页由 GeneCount 派生矩阵",
    grepl("derive_og_matrix(gc)", mod_src, fixed = TRUE))

## ------------------------------------------------- 与示例数据同构性检查
cat("\n== 与示例数据结构同构 ==\n")
demo_dir <- file.path(base_dir, "data", "pangenome")
if (dir.exists(demo_dir)) {
  demo_gc <- names(.og_read_tsv(file.path(demo_dir, "Orthogroups.GeneCount.tsv")))
  our_gc  <- names(.og_read_tsv(file.path(out, "Orthogroups.GeneCount.tsv")))
  chk("GeneCount 列结构与示例一致（首列 + 物种 + Total）",
      identical(demo_gc[1], our_gc[1]) && identical(demo_gc[length(demo_gc)], "Total") &&
        identical(our_gc[length(our_gc)], "Total"),
      paste(utils::head(our_gc, 3), collapse = ","))

  our_og  <- names(.og_read_tsv(file.path(out, "Orthogroups.GeneCount.tsv")))
  chk("GeneCount 首列同为 Orthogroup", identical(our_og[1], "Orthogroup"), our_og[1])
  chk("示例数据也不再带 og.txt", !file.exists(file.path(demo_dir, "og.txt")))

  demo_tr <- names(.og_read_tsv(file.path(demo_dir, "trait.txt")))
  our_tr  <- names(.og_read_tsv(file.path(out, "trait_template.txt")))
  chk("trait 首列同为 ID", identical(demo_tr[1], our_tr[1]) &&
        identical(our_tr[1], "ID"), our_tr[1])
}

## ------------------------------------------------- round-trip：成员表可还原
cat("\n== round-trip（成员表无损）==\n")
## 用转换产出的 orthogroup_members.tsv 重新拼一个 Orthogroups.tsv，
## 走同一套解析与计数，要求与原矩阵逐格相等
mem <- .og_read_tsv(file.path(out, "orthogroup_members.tsv"))
chk("成员表可读", !is.null(mem))
chk("成员表含 Orthogroup 列", "Orthogroup" %in% names(mem))

rt_dir <- file.path(tempdir(), "og_roundtrip")
unlink(rt_dir, recursive = TRUE)
dir.create(file.path(rt_dir, "Orthogroups"), recursive = TRUE, showWarnings = FALSE)

sp <- c("Bsub", "Ecoli", "Paer")
rt_df <- data.frame(Orthogroup = mem$Orthogroup, stringsAsFactors = FALSE)
for (s in sp) rt_df[[s]] <- mem[[s]]
data.table::fwrite(rt_df, file.path(rt_dir, "Orthogroups", "Orthogroups.tsv"),
                   sep = "\t", quote = FALSE, na = "")
## 把原 GeneCount 作为"官方表"放进去，验证交叉校验能通过
file.copy(file.path(out, "Orthogroups.GeneCount.tsv"),
          file.path(rt_dir, "Orthogroups", "Orthogroups.GeneCount.tsv"),
          overwrite = TRUE)

og2 <- og_read_orthogroups(rt_dir)
calc2 <- og_count_matrix(og2$og, og2$species, og2$members)
chk("round-trip 解析成功", og2$ok, og2$message)
chk("round-trip 维度一致", identical(dim(calc2), dim(calc)))
chk("round-trip 逐格相等", all(calc2[rownames(calc), colnames(calc)] == calc))
cc2 <- og_cross_check(calc2, og_read_gene_count(rt_dir))
chk("round-trip 交叉校验通过", isTRUE(cc2$ok), cc2$message)

## ------------------------------------------------- 错误与边界
cat("\n== 错误与边界 ==\n")
res_bad <- og_convert_result(file.path(tempdir(), "no_such_results_xyz"), out)
chk("错误目录转换失败", isFALSE(res_bad$ok))

## 物种顺序不匹配
res_mis <- og_convert_result(fix, file.path(tempdir(), "og_out_mis"),
                             species_order = c("Bsub", "Ecoli", "Nope"))
chk("物种不匹配被阻断", isFALSE(res_mis$ok))
chk("提示缺失物种", any(grepl("找不到", res_mis$report$errors)),
    substr(paste(res_mis$report$errors, collapse = "|"), 1, 50))

## 多余的物种（应只是警告）
res_extra <- og_convert_result(fix, file.path(tempdir(), "og_out_extra"),
                               species_order = c("Bsub", "Ecoli"))
chk("多余物种仅警告，不阻断", isTRUE(res_extra$ok),
    paste(res_extra$report$errors, collapse = ";"))
chk("警告里点出多余物种", any(grepl("未预期", res_extra$report$warnings)),
    paste(res_extra$report$warnings, collapse = "|"))

## 交叉校验失败必须阻断：篡改官方表的一个单元格
bad_dir <- file.path(tempdir(), "og_bad_gc")
unlink(bad_dir, recursive = TRUE)
dir.create(file.path(bad_dir, "Orthogroups"), recursive = TRUE, showWarnings = FALSE)
file.copy(file.path(fix, "Orthogroups", "Orthogroups.tsv"),
          file.path(bad_dir, "Orthogroups", "Orthogroups.tsv"), overwrite = TRUE)
tam <- .og_read_tsv(file.path(fix, "Orthogroups", "Orthogroups.GeneCount.tsv"))
tam$Bsub[1] <- as.character(as.integer(tam$Bsub[1]) + 99L)
data.table::fwrite(tam, file.path(bad_dir, "Orthogroups", "Orthogroups.GeneCount.tsv"),
                   sep = "\t", quote = FALSE)
res_tam <- og_convert_result(bad_dir, file.path(tempdir(), "og_out_tam"))
chk("交叉校验不一致时阻断转换", isFALSE(res_tam$ok))
chk("阻断时点名差异", any(grepl("交叉校验失败", res_tam$report$errors)),
    substr(paste(res_tam$report$errors, collapse = "|"), 1, 60))

res_tam2 <- og_convert_result(bad_dir, file.path(tempdir(), "og_out_tam2"),
                              block_on_mismatch = FALSE)
chk("关掉阻断时降级为警告", isTRUE(res_tam2$ok),
    paste(res_tam2$report$errors, collapse = ";"))
chk("降级后仍有警告", any(grepl("交叉校验失败", res_tam2$report$warnings)))

## ------------------------------------------- 参考家族检索（D4）：不接 ② / ③–⑧ 页
## family 模式是另一种结果形状：只写 Results_family/ 供下载，不调用
## og_convert_result()、不写 rv$gc / rv$og，也不显示「载入分析页」按钮。
## 这里盯住 R/og_module.R 的接线，防止以后有人顺手把两种结果混进同一套页面。
md <- paste(readLines("R/og_module.R", warn = FALSE, encoding = "UTF-8"),
            collapse = "\n")
chk("family 完成走 .finish_family()，不走 .convert_local()",
    grepl('if (identical(st$mode, "family")) .finish_family() else .convert_local()',
          md, fixed = TRUE))
chk("family 结果由 og_family_read_results() 单独读取",
    grepl("og_family_read_results(st$job_dir)", md, fixed = TRUE))
chk("family 模式注册了 7 个下载按钮",
    sum(vapply(c("og_dl_hits", "og_dl_summary", "og_dl_matrix",
                 "og_dl_forward_only", "og_dl_fasta", "og_dl_methods", "og_dl_report"),
               function(id) grepl(sprintf('.fam_dl("%s"', id), md, fixed = TRUE),
               logical(1))) == 7L)
## D4 的口径在 2026-11-08 变了：① 的鉴定结果按要求可以载入 ② 供 ③–⑧ 分析。
## 断言跟着改成「说明里必须写清去向与语义边界」，而不是继续要求「不许进下游」。
chk("说明写清结果去向：可载入 ②，且行不是 OrthoFinder 的 OG（D4，口径已变更）",
    grepl("载入家族检索结果", md, fixed = TRUE) &&
      grepl("不是 OrthoFinder 的直系同源群", md, fixed = TRUE))

## ---------------------------------------------------------------- 汇总
cat(sprintf("\n==== 结果：%d 通过 / %d 失败 ====\n", PASS, FAIL))
quit(save = "no", status = if (FAIL > 0L) 1L else 0L)
