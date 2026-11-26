## =============================================================================
##  test_ui_build.R  --  在线版 UI 冒烟测试（阶段 3 的验收项）
##
##  守的是「界面与裁剪库口径一致」这件事：
##    · 页面里不该再出现「上传自有数据」模式的任何入口/控件 id；
##    · 类型勾选只列本版本实际收录的五类；
##    · 明细页不再给只能选 SR 的「包含大类」勾选框。
##  这些都是「不报错但会误导用户」的错误，所以用断言钉住。
##
##  用法（在 syri_online 目录下）：
##    Rscript tests/test_ui_build.R
## =============================================================================

.script_dir <- (function() {
  a <- commandArgs(trailingOnly = FALSE)
  m <- a[startsWith(a, "--file=")]
  if (length(m)) return(normalizePath(dirname(sub("^--file=", "", m[[1L]]))))
  getwd()
})()
base_dir <- normalizePath(dirname(.script_dir))
setwd(base_dir)                      # global.R 里有相对路径（db/、data/）

PASS <- 0L; FAIL <- 0L
chk <- function(label, cond, extra = "") {
  ok <- isTRUE(cond)
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  cat(sprintf("  [%s] %s %s\n", if (ok) "PASS" else "FAIL", label,
              if (nzchar(extra)) paste0("(", extra, ")") else ""))
}

cat("== 1. global.R / ui.R 能加载并构建 ui 对象 ==\n")
ok_global <- tryCatch({ source("global.R", encoding = "UTF-8"); TRUE },
                      error = function(e) { cat("    ", conditionMessage(e), "\n"); FALSE })
chk("source(global.R) 无错误", ok_global)
if (!ok_global) { cat("\n==== 通过 0 / 失败 1 ====\n"); quit(status = 1L) }

ok_ui <- tryCatch({ source("ui.R", encoding = "UTF-8"); TRUE },
                  error = function(e) { cat("    ", conditionMessage(e), "\n"); FALSE })
chk("source(ui.R) 无错误", ok_ui)
if (!ok_ui) { cat(sprintf("\n==== 通过 %d / 失败 %d ====\n", PASS, FAIL)); quit(status = 1L) }
chk("ui 对象已生成", exists("ui"))

html <- tryCatch(as.character(htmltools::renderTags(ui)$html), error = function(e) "")
chk("ui 能渲染成 HTML", nzchar(html), sprintf("%d 字节", nchar(html)))

cat("== 2. 模式②（上传自有数据）已彻底移除 ==\n")
chk("页面无「上传自有数据」页签", !grepl("上传自有数据", html, fixed = TRUE))
for (nm in c("out_files", "gff_file", "build_index", "drop_index", "index_status",
             "tbl_files", "vb_files", "annot_run", "gene_set")) {
  chk(sprintf("无控件 id: %s", nm), !grepl(paste0('"', nm, '"'), html, fixed = TRUE))
}
chk("server.R 无模式②残留符号",
    !any(grepl("GB_UPLOAD_INDEX_DIR|gb_build_index|input\\$out_files|input\\$gff_file",
               readLines("server.R", warn = FALSE, encoding = "UTF-8"))))

cat("== 3. 类型口径收窄到五类 ==\n")
KEEP <- c("DUP", "INS", "DEL", "INV", "TRANS")
chk("GB_ALL_TYPES = 五类", setequal(GB_ALL_TYPES, KEEP),
    paste(GB_ALL_TYPES, collapse = "/"))
chk("GB_TYPE_CHOICES 只有五项", length(GB_TYPE_CHOICES) == 5L,
    sprintf("%d 项", length(GB_TYPE_CHOICES)))
chk("GB_TYPE_CHOICES 取值 = 五类", setequal(unname(GB_TYPE_CHOICES), KEEP))
chk("侧栏每个类型都带中文说明",
    all(grepl("[\\u4e00-\\u9fa5]", names(GB_TYPE_CHOICES))))
chk("页面里没有未收录的类型按钮文字",
    !any(vapply(setdiff(SYRI_TYPE_DISPLAY_ORDER, KEEP), function(t)
      grepl(SYRI_TYPE_LABEL[[t]], html, fixed = TRUE), logical(1))))

cat("== 4. 默认视图走预聚合快路径（不当成「过滤中」）==\n")
chk("gb_filter_active(五类, 无长度) = FALSE",
    !gb_filter_active(GB_ALL_TYPES, NULL, NULL))
chk("gb_filter_active(单类型) = TRUE", gb_filter_active("DUP", NULL, NULL))
chk("gb_filter_active(五类, len>=50) = TRUE", gb_filter_active(GB_ALL_TYPES, 50, NULL))

cat("== 5. 明细页只剩 SR，且不再有「包含大类」勾选框 ==\n")
chk("页面无 detail_classes_a", !grepl("detail_classes_a", html, fixed = TRUE))
chk("页面出现「only class in this edition」口径说明",
    grepl("only class in this edition", html, fixed = TRUE))
chk("卡片标题写明 SR", grepl("SR only: TRANS / DUP / INV", html, fixed = TRUE))
src <- paste(readLines("server.R", warn = FALSE, encoding = "UTF-8"), collapse = "\n")
chk("server 里 gb_detail 固定取 SR", grepl('gb_detail\\(con, ss, "SR"\\)', src))

cat("== 6. 口径说明：看板按 edition 分支 ==\n")
gbs <- paste(readLines(file.path("R", "gb_shared.R"), warn = FALSE, encoding = "UTF-8"),
             collapse = "\n")
chk("gb_shared 有 online 分支",
    grepl('identical(as.character(meta$edition), "online")', gbs, fixed = TRUE))
chk("gb_shared 报「剔除」条数", grepl("n_dropped_sv", gbs, fixed = TRUE))

cat("== 7. 口径说明按真实 meta 渲染 ==\n")
con <- gb_open_db(GB_DB_PATH)
meta <- gb_meta(con)
DBI::dbDisconnect(con)
note_txt <- as.character(.gb_meta_note(meta))
chk("报出剔除 31,569,071 条", grepl("removed 31,569,071", note_txt, fixed = TRUE))
chk("点明五类", grepl("DUP / INS / DEL / INV / TRANS", note_txt, fixed = TRUE))
chk("点明长度闸门", grepl("\u2265 10 bp", note_txt, fixed = TRUE))
chk("点明「not lost data」", grepl("not lost data", note_txt, fixed = TRUE))
old_txt <- as.character(.gb_meta_note(list(n_snp = "100")))
chk("无 edition 的旧 meta 走 SNP 分支", grepl("SNP-free", old_txt, fixed = TRUE))
chk("无任何可报数字时返回 NULL", is.null(.gb_meta_note(list())))

cat("== 8. 在线版不提供「基因结构跨基因组对比」（整卡已下线）==\n")
## 2026-10-30：本版索引库按五类口径裁剪，sv_detail 里没有任何比对块
## （SYNAL / NOTAL …）行，参考外显子无从投影 —— 那张图永远画不出来，卡片上
## 只能挂一段「本版画不出来，请用本地版」的说明。既然永远不显示数据，
## 就整卡移除，别占着版面。下面几条钉住「别再被无意加回来」。
chk("sv_detail 里确实没有比对块行", {
  con2 <- gb_open_db(GB_DB_PATH)
  n <- DBI::dbGetQuery(con2, paste0(
    "SELECT COUNT(*) AS n FROM sv_detail WHERE Type IN ",
    "('SYNAL','INVAL','TRANSAL','INVTRAL','DUPAL','INVDPAL','NOTAL','SYN')"))$n[[1]]
  DBI::dbDisconnect(con2)
  identical(as.numeric(n), 0)
})
chk("页面上没有该卡片标题", !grepl("基因结构跨基因组对比", html, fixed = TRUE))
chk("页面上没有「本版画不出来」的说明", !grepl("不含比对块", html, fixed = TRUE))
chk("服务端不再注册 struct_ 系列控件", !grepl('id("struct_', gbs, fixed = TRUE))
chk("服务端不再注册 plot_gene_structure 输出",
    !grepl('id("plot_gene_structure")', gbs, fixed = TRUE))
chk("global.R 不再有 GB_HAS_AL 探针", !exists("GB_HAS_AL"))

cat("== 9. 备案号页脚（工信部合规展示）==\n")
## 备案号要真实可见：页面底部中央，并链接备案管理系统。
## 注意不能用 page_navbar(footer=)——本 fill 布局下内容会溢出并盖住页脚，
## 实测 rect 正常但实际不可见；统一挂在每个页面容器 .syri-page 的末尾（.app_page）。
chk("UI 里出现备案号", grepl("蜀ICP备2025156243号-1", html, fixed = TRUE))
chk("备案号链接到工信部备案系统",
    grepl("https://beian.miit.gov.cn/", html, fixed = TRUE))
chk("所有页面容器都走 .app_page（不再裸用 syri-page）", {
  u <- paste(readLines("ui.R", warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  !grepl('class = "syri-page"', u, fixed = TRUE) && grepl(".app_page(", u, fixed = TRUE)
})

cat("== 10. 泛基因组：在线计算排最前，og.txt 上传已取消 ==\n")
## 2026-10-31：① 改为「在线计算」（原 ⑧），原 ①–⑦ 顺延为 ②–⑧；
## og.txt 与 GeneCount 是同一份矩阵（只多 Total 列），改为由 derive_og_matrix()
## 从 GeneCount 按 trait 表的基因组名派生，不再单独上传。
i_online <- regexpr("① Online compute", html, fixed = TRUE)[[1]]
i_data   <- regexpr("② Data", html, fixed = TRUE)[[1]]
chk("页签里 ① Online compute 排在最前", i_online > 0 && i_data > i_online,
    sprintf("online@%d data@%d", i_online, i_data))
chk("八个子页签齐全（②–⑧）",
    all(vapply(c("② Data", "③ Pangenome composition", "④ Core-Pan curve",
                 "⑤ Copy-number heatmap", "⑥ Multi-state OG association",
                 "⑦ Two-state OG association", "⑧ Single-OG lookup"),
               function(x) grepl(x, html, fixed = TRUE), logical(1))))
chk("不再有 og.txt 上传控件", !grepl('"og_upload"', html, fixed = TRUE))
chk("页面不再出现 og.txt 上传标签", !grepl("og.txt (OG", html, fixed = TRUE))
chk("Data 页仍保留 GeneCount / trait 两个上传口",
    grepl('"gc_upload"', html, fixed = TRUE) && grepl('"tp_upload"', html, fixed = TRUE))
chk("在线计算页的 FASTA 上传口仍在", grepl('"og_files"', html, fixed = TRUE))
chk("OG 矩阵页签标注为派生", grepl("OG matrix (derived)", html, fixed = TRUE))

## 派生逻辑本身：列必须恰好是 trait 表的基因组，且数值取自 GeneCount
chk("derive_og_matrix 已定义", is.function(derive_og_matrix))
chk("派生矩阵 = GeneCount 按 trait 基因组取列", {
  gc <- load_gene_count(file.path(PG_DATA_DIR, "Orthogroups.GeneCount.tsv"))
  tp <- load_trait_table(file.path(PG_DATA_DIR, "trait.txt"))
  og <- derive_og_matrix(gc, tp)
  ## 行会剔掉全 0 的那些，所以按保留的 OG 逐格比对
  identical(sort(colnames(og$mat)), sort(tp$genomes)) &&
    isTRUE(all.equal(og$mat, gc$mat[rownames(og$mat), colnames(og$mat), drop = FALSE]))
})
chk("没有 trait 表时退回全部基因组", {
  gc <- load_gene_count(file.path(PG_DATA_DIR, "Orthogroups.GeneCount.tsv"))
  identical(colnames(derive_og_matrix(gc, NULL)$mat), colnames(gc$mat))
})
chk("示例数据：GeneCount 与 trait 的基因组名已对齐", {
  gc <- load_gene_count(file.path(PG_DATA_DIR, "Orthogroups.GeneCount.tsv"))
  tp <- load_trait_table(file.path(PG_DATA_DIR, "trait.txt"))
  length(setdiff(tp$genomes, colnames(gc$mat))) == 0L
})

## 2026-10-31 换示例数据（GeneCount 16 基因组 / trait 7 基因组）后新增：
## 派生矩阵不能留下 occupancy = 0 的行，否则会被 classify_occupancy() 归进 Shell
chk("派生矩阵已剔掉全 0 行，且剔掉的条数与 dropped 对得上", {
  gc <- load_gene_count(file.path(PG_DATA_DIR, "Orthogroups.GeneCount.tsv"))
  tp <- load_trait_table(file.path(PG_DATA_DIR, "trait.txt"))
  og <- derive_og_matrix(gc, tp)
  zero_in_gc <- sum(rowSums(gc$mat[, og$genomes, drop = FALSE] > 0) == 0L)
  all(rowSums(og$mat > 0) > 0) &&
    identical(as.integer(og$dropped), as.integer(zero_in_gc)) &&
    nrow(og$mat) + og$dropped == nrow(gc$mat)
})
chk("派生矩阵分类里没有 occupancy = 0 的 OG", {
  gc <- load_gene_count(file.path(PG_DATA_DIR, "Orthogroups.GeneCount.tsv"))
  tp <- load_trait_table(file.path(PG_DATA_DIR, "trait.txt"))
  og <- derive_og_matrix(gc, tp)
  pan <- pan_classification(og$mat)
  min(pan$Occupancy) >= 1L && sum(is.na(pan$Class)) == 0L
})
chk("示例数据的关联页有内容（⑥ 多状态 / ⑦ 双状态）", {
  gc <- load_gene_count(file.path(PG_DATA_DIR, "Orthogroups.GeneCount.tsv"))
  tp <- load_trait_table(file.path(PG_DATA_DIR, "trait.txt"))
  og <- derive_og_matrix(gc, tp)
  gen <- intersect(colnames(og$mat), names(tp$df))
  ms <- multi_state_spearman(og$mat, tp$df, gen, min_n = 3, min_states = 3, adjust = "BH")
  ts <- two_state_ttest(og$mat, tp$df, gen, min_group = 2, adjust = "BH")
  !is.null(ms) && nrow(ms) > 0L && !is.null(ts) && nrow(ts) > 0L
})

cat("\n== 11. 界面语言切换（中文 / English）==\n")
## 界面上是英文原文，中文由 www/i18n.js 在浏览器端替换；图（PNG / SVG）不动。
chk("UI 里有语言切换控件", grepl("lang-switch", html, fixed = TRUE) &&
      grepl('data-lang="zh"', html, fixed = TRUE) && grepl('data-lang="en"', html, fixed = TRUE))
chk("切换按钮绑定了 SyriLang.set", grepl("SyriLang.set(", html, fixed = TRUE) &&
      grepl("&#39;zh&#39;", html, fixed = TRUE) && grepl("&#39;en&#39;", html, fixed = TRUE))
chk("页面引入了词典与引擎两个脚本", grepl("i18n.zh.js", html, fixed = TRUE) &&
      grepl("i18n.js", html, fixed = TRUE))
chk("www/i18n.js 与 www/i18n.zh.js 存在", file.exists("www/i18n.js") &&
      file.exists("www/i18n.zh.js"))
chk("引擎不碰 svg（图里的文字必须保持英文）", {
  js <- paste(readLines("www/i18n.js", warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  grepl("SVG: 1", js, fixed = TRUE) && grepl("svg", js, fixed = TRUE)
})
chk("词典条目数量正常（> 400）", {
  n <- length(grep('^  "', readLines("www/i18n.zh.js", warn = FALSE, encoding = "UTF-8")))
  n > 400L
}, sprintf("%d 条", length(grep('^  "', readLines("www/i18n.zh.js", warn = FALSE, encoding = "UTF-8")))))


cat(sprintf("\n==== 通过 %d / 失败 %d ====\n", PASS, FAIL))
if (FAIL > 0L) quit(status = 1L)
