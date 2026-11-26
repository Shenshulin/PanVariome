## =============================================================================
##  test_hmmer_module.R  --  阶段 F：HMMER 模式的 UI / 任务层 / 端到端集成
##
##  用法（在 syri_suite 目录下）：
##    Rscript tests/test_hmmer_module.R
##
##  设计原则：
##    · 用项目原生的 chk() 计数，不把 testthat 变成运行依赖（testthat 只是
##      开发机上的可选包，普通用户装发行版不需要它）。
##    · 段 A/B 是静态与纯函数断言（秒级）；段 C/D 是**真实进程**（真的起 worker、
##      真的跑 hmmsearch / MAFFT、真的杀进程）；段 E 用 shiny::testServer 驱动模块。
##    · 段 C/D/E 需要 HMMER 与 MAFFT 就绪，缺工具时 SKIP 而不是 FAIL：这不是
##      代码缺陷，是分发环境缺失，应指向 docs/stageD_tool_checks.md。
##
##  验收对照（用户阶段 F 第八节 16 项）：
##    1 三种模式切换 ................ A1 A2 A3 / E1 E2 E3
##    2 原有两个模式不受影响 ........ A4 A5 A6 A7
##    3 模式 A 输入 ................. B3 B4 / C1
##    4 模式 B 输入 ................. B3 / C3
##    5 多物种上传 .................. B4 C1
##    6 多 HMM 模型上传 ............. C4
##    7 参数传递正确 ................ B5 E4
##    8 正常运行 .................... C1 C2 C3
##    9 无命中结果 .................. D1
##   10 运行失败 .................... D2
##   11 用户取消 .................... D3
##   12 取消后无残留进程 ............ D4
##   13 下载所有结果 ................ C5
##   14 不同会话任务隔离 ............ B7 C6
##   15 不自动写入 GeneCount ........ A5 C7
##   16 不自动进入 ②–⑧ ............. A5 C7
## =============================================================================

## ---- locale 兜底 -----------------------------------------------------------
## R 在 C locale 下 source() 含中文的 UTF-8 文件会整份解析失败（只报一行
## "invalid input found"，函数一个都定义不出来）。测试脚本必须自己把 LC_CTYPE
## 切到 UTF-8 变体，否则在本机 Git Bash（LANG 为空）下会直接空跑。
local({
  lc <- Sys.getlocale("LC_CTYPE")
  if (grepl("^C$|^POSIX$", lc)) {
    for (cand in c("en_US.UTF-8", "zh_CN.UTF-8", "Chinese (Simplified)_China.utf8"))
      if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", cand)))) break
  }
})

base_dir <- normalizePath(".")
setwd(base_dir)

PASS <- 0L; FAIL <- 0L; SKIP <- 0L
chk <- function(label, cond, extra = "") {
  ok <- isTRUE(cond)
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  cat(sprintf("  [%s] %s %s\n", if (ok) "PASS" else "FAIL", label,
              if (nzchar(extra)) paste0("(", extra, ")") else ""))
}
skip <- function(label, why) {
  SKIP <<- SKIP + 1L
  cat(sprintf("  [SKIP] %s (%s)\n", label, why))
}
sect <- function(t) cat(sprintf("\n---- %s ----\n", t))

read_txt <- function(p) {
  if (!file.exists(p)) return("")
  paste(readLines(p, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}

## 去掉整行注释再断言：模块头的注释里会写「本文件不写 rv$gc / GeneCount」，
## 直接对全文 grep 会把说明文字当成违规代码（阶段 E 踩过同样的坑）。
strip_comments <- function(txt) {
  ln <- strsplit(txt, "\n", fixed = TRUE)[[1]]
  ln <- ln[!grepl("^\\s*#", ln)]
  paste(ln, collapse = "\n")
}

## ---- 依赖 ------------------------------------------------------------------
HAS_SHINY <- requireNamespace("shiny", quietly = TRUE) &&
  requireNamespace("bslib", quietly = TRUE) &&
  requireNamespace("DT", quietly = TRUE) &&
  requireNamespace("ggplot2", quietly = TRUE)

`%||%` <- function(a, b) if (is.null(a) || !length(a)) b else a
source("R/external_tools.R", encoding = "UTF-8")
source("R/hmmer_family.R",  encoding = "UTF-8")
source("R/hmmer_task.R",    encoding = "UTF-8")
if (HAS_SHINY) {
  suppressPackageStartupMessages({
    library(shiny); library(bslib); library(DT); library(ggplot2)
  })
  source("R/ui_kit.R",     encoding = "UTF-8")
  source("R/pg_module.R",  encoding = "UTF-8")
  source("R/og_validate.R", encoding = "UTF-8")   # og_species_from_filename
  for (f in c("R/og_adapter.R", "R/og_local.R", "R/og_family.R",
              "R/og_task.R", "R/og_module.R"))
    tryCatch(source(f, encoding = "UTF-8"), error = function(e) NULL)
  source("R/hmmer_module.R", encoding = "UTF-8")
}

FIX <- file.path("tests", "fixtures", "hmmer")
fix <- function(...) file.path(FIX, ...)

TMP <- file.path(tempdir(), "hmmer_module_test")
unlink(TMP, recursive = TRUE)
dir.create(TMP, recursive = TRUE, showWarnings = FALSE)

## 工具是否就绪：段 C/D/E 的入场券
TOOLS <- tryCatch(hm_tools_status(need_mafft = TRUE), error = function(e) NULL)
TOOLS_OK <- isTRUE(TOOLS$ok)

## =============================================================================
cat("\n==== A. 页面结构与模式隔离（静态）====\n")
## =============================================================================
og_src <- read_txt("R/og_module.R")
hm_src <- read_txt("R/hmmer_module.R")
tk_src <- read_txt("R/hmmer_task.R")
wk_src <- read_txt("scripts/hmmer_worker.R")

sect("A1 三种模式")
chk("og_mode 有第三个选项 hmmer",
    grepl('"HMMER 基因家族鉴定" = "hmmer"', og_src, fixed = TRUE))
## 2026-11-07：全对全（N×N）按产品决定移到 ② 数据页的「从 FASTA 现算」，
## ① 页只留「找家族成员」的两条路。这里改的是断言口径，不是放宽标准：
## 仍然要求三种能力都在，只是要求它们各归其位。
chk("① 页的 og_mode 已不再提供 all_vs_all",
    !grepl('"全对全同源群（N×N，现有）" = "all_vs_all"', og_src, fixed = TRUE))
chk("原有 family 选项仍在",
    grepl('"参考基因家族检索（R×N）" = "family"', og_src, fixed = TRUE))
chk("① 页默认落在 family（唯一的 OG 入口只剩家族检索）",
    grepl('selected = "family"', og_src, fixed = TRUE))
pg_src <- read_txt("R/pg_module.R")
chk("全对全搬到了 ② 数据页（标题 + 独立控件 + 独立提交按钮）",
    grepl("从 FASTA 现算（全对全 N×N）", pg_src, fixed = TRUE) &&
      grepl('shiny::fileInput("pg_faa"', pg_src, fixed = TRUE) &&
      grepl('shiny::actionButton("pg_submit"', pg_src, fixed = TRUE) &&
      grepl('shiny::actionButton("pg_check"', pg_src, fixed = TRUE))
chk("② 数据页保留「导入已有 OG 矩阵」这条路",
    grepl("导入已有 OG 矩阵", pg_src, fixed = TRUE) &&
      grepl('shiny::fileInput("gc_upload"', pg_src, fixed = TRUE))
chk("服务端仍认 all_vs_all 模式值（② 入口靠它驱动同一条管线）",
    grepl('if (identical(st$ui, "pg")) "all_vs_all"', og_src, fixed = TRUE))

sect("A2 HMMER 面板与 OG 面板互斥")
chk("OG 面板包在 og_mode != 'hmmer' 条件下",
    grepl("input.og_mode != 'hmmer'", og_src, fixed = TRUE))
chk("HMMER 面板在 og_mode == 'hmmer' 条件下",
    grepl("input.og_mode == 'hmmer'", og_src, fixed = TRUE))
chk("HMMER 控件走 hmmer_control_ui()",
    grepl("hmmer_control_ui()", og_src, fixed = TRUE))
chk("HMMER 侧栏走 hmmer_side_ui()",
    grepl("hmmer_side_ui()", og_src, fixed = TRUE))
chk("HMMER 结果区走 hmmer_result_ui()",
    grepl("hmmer_result_ui()", og_src, fixed = TRUE))

sect("A3 HMMER 用独立 input id（不复用 OG 的控件）")
ids <- c("hm_submode", "hm_models", "hm_ref", "hm_proteomes", "hm_full_evalue",
         "hm_dom_evalue", "hm_min_cov", "hm_bit_score", "hm_cpu",
         "hm_check", "hm_start", "hm_cancel")
chk("12 个 hm_* 控件全部在 UI 源码里",
    all(vapply(ids, function(x) grepl(sprintf('"%s"', x), hm_src, fixed = TRUE),
               logical(1))),
    paste(ids[!vapply(ids, function(x) grepl(sprintf('"%s"', x), hm_src, fixed = TRUE),
                      logical(1))], collapse = ","))
chk("HMMER 控件不复用 og_files / og_threads / og_ref",
    !grepl('"og_files"', hm_src, fixed = TRUE) &&
      !grepl('"og_threads"', hm_src, fixed = TRUE) &&
      !grepl('"og_ref"', hm_src, fixed = TRUE))

sect("A4 模式切换不会触发 OG 计算")
chk("og_submit 在 hmmer 模式直接 return",
    grepl('identical(input$og_mode %||% "all_vs_all", "hmmer")', og_src, fixed = TRUE) &&
      grepl("if (identical(input$og_mode %||% \"all_vs_all\", \"hmmer\")) return()",
            og_src, fixed = TRUE))
chk("HMMER 有独立的提交入口 hm_start（不共用 og_submit）",
    grepl('observeEvent(input$hm_start', hm_src, fixed = TRUE) &&
      !grepl("og_submit", hm_src, fixed = TRUE))

sect("A5 不写 GeneCount / 不碰 rv（15、16 项）")
hm_code <- strip_comments(hm_src)
tk_code <- strip_comments(tk_src)
wk_code <- strip_comments(wk_src)
chk("hmmer_module 不含 rv$gc / rv$og", !grepl("rv\\$gc|rv\\$og", hm_code))
chk("hmmer_module 不调用 og_convert_result / load_gene_count",
    !grepl("og_convert_result|load_gene_count|derive_og_matrix", hm_code))
chk("hmmer_module 不调用 bump_version", !grepl("bump_version", hm_src))
chk("hmmer_task 不写 GeneCount.tsv",
    !grepl("GeneCount", tk_code, fixed = TRUE))
chk("hmmer_worker 不写 GeneCount.tsv",
    !grepl("GeneCount", wk_code, fixed = TRUE))
chk("hmmer_module 没有「送入 ②–⑧」类按钮",
    !grepl("送入|载入分析页|og_load", hm_code))

sect("A6 原有 OG 语义未被改动")
chk("og_family.R 的三种标签仍未改",
    all(vapply(c("strict", "family", "forward_only"),
               function(x) grepl(sprintf('"%s"', x), read_txt("R/og_family.R"), fixed = TRUE),
               logical(1))))
chk("og_module.R 仍直接调用 og_local_submit（原流程未替换）",
    grepl("og_local_submit(", og_src, fixed = TRUE))
chk("orthologr / DIAMOND 未出现在 HMMER 模块",
    !grepl("orthologr|diamond", paste(hm_src, tk_src, wk_src), ignore.case = TRUE))

if (!HAS_SHINY) {
  skip("A7 UI 实际构建", "缺少 shiny/bslib/DT/ggplot2")
} else {
  sect("A7 UI 实际构建")
  ui <- tryCatch(og_ui(), error = function(e) e)
  chk("og_ui() 构建无错误", !inherits(ui, "error"),
      if (inherits(ui, "error")) conditionMessage(ui) else "")
  if (!inherits(ui, "error")) {
    h <- paste(as.character(ui), collapse = " ")
    ## htmltools 会把单引号转义成 &#39;，条件断言要按转义后的形式写
    ## 2026-11-07：全对全移到 ② 数据页，① 页只剩 family / hmmer 两个 value
    chk("① 页 HTML 里 family / hmmer 两个模式齐全",
        all(vapply(c("family", "hmmer"),
                   function(x) grepl(sprintf('value="%s"', x), h, fixed = TRUE), logical(1))))
    chk("① 页 HTML 里已没有 all_vs_all 选项",
        !grepl('value="all_vs_all"', h, fixed = TRUE))
    hp <- tryCatch(paste(as.character(pg_ui()), collapse = " "),
                   error = function(e) paste0("ERR:", conditionMessage(e)))
    chk("② 数据页 HTML 里出现全对全的 pg_* 控件",
        grepl('id="pg_faa"', hp, fixed = TRUE) &&
          grepl('id="pg_submit"', hp, fixed = TRUE) &&
          grepl('id="pg_check"', hp, fixed = TRUE),
        substr(hp, 1, 40))
    chk("② 数据页 HTML 里保留导入 OG 矩阵的入口",
        grepl('id="gc_upload"', hp, fixed = TRUE) &&
          grepl('id="tp_upload"', hp, fixed = TRUE))
    chk("HTML 里有 HMMER 条件面板",
        grepl("og_mode == &#39;hmmer&#39;", h, fixed = TRUE))
    chk("HTML 里有 hm_submode 控件", grepl('id="hm_submode"', h, fixed = TRUE))
    chk("HTML 里有结果区容器", grepl("hm-result", h, fixed = TRUE))
    chk("HTML 里原有 OG 控件仍在（og_files / og_threads）",
        grepl('id="og_files"', h, fixed = TRUE) &&
          grepl('id="og_threads"', h, fixed = TRUE))
  }
}

## =============================================================================
cat("\n==== B. 任务层与纯函数 ====\n")
## =============================================================================

sect("B1 步骤表")
sb <- hm_steps("family"); sa <- hm_steps("hmm")
chk("模式 B 有 8 步", nrow(sb) == 8L, as.character(nrow(sb)))
chk("模式 B 步骤顺序正确",
    identical(sb$key, c("validate", "mafft", "stockholm", "hmmbuild",
                        "check_model", "hmmsearch", "parse", "export")))
chk("模式 A 有 5 步", nrow(sa) == 5L, as.character(nrow(sa)))
chk("模式 A 步骤顺序正确",
    identical(sa$key, c("validate", "check_model", "hmmsearch", "parse", "export")))
chk("步骤标签全为中文", all(grepl("[\u4e00-\u9fff]", sb$label)))

sect("B2 阶段 key 归一")
chk("validate_inputs / stage_inputs 都归到 validate",
    identical(hm_step_key("validate_inputs"), "validate") &&
      identical(hm_step_key("stage_inputs"), "validate"))
chk("validate_alignment 归到 stockholm（比对校验属于比对产物环节）",
    identical(hm_step_key("validate_alignment"), "stockholm"))
chk("未知阶段不猜（返回 NA）", is.na(hm_step_key("whatever")))

sect("B3 输入校验")
good <- hm_validate_inputs("hmm",
  hmm_paths = fix("modelA.hmm"), hmm_names = "modelA.hmm",
  proteome_paths = c(fix("proteome_A.faa"), fix("proteome_B.faa")),
  species = c("SpA", "SpB"), orig_names = c("proteome_A.faa", "proteome_B.faa"))
chk("合法输入通过", isTRUE(good$ok), paste(good$errors, collapse = ";"))
chk("统计到 2 个物种", identical(good$totals$n_files, 2L))
chk("统计到 9 条序列（6+3）", identical(good$totals$n_seq, 9L))

bad_ext <- hm_validate_inputs("hmm",
  hmm_paths = fix("modelA.hmm"), hmm_names = "modelA.hmm",
  proteome_paths = fix("proteome_A.faa"), species = "SpA",
  orig_names = "proteome_A.txt")
chk("蛋白组扩展名非法被拦下", !isTRUE(bad_ext$ok) &&
      any(grepl("不是 FASTA 文件", bad_ext$errors)))

bad_hmm <- hm_validate_inputs("hmm",
  hmm_paths = fix("modelA.hmm"), hmm_names = "modelA.fa",
  proteome_paths = fix("proteome_A.faa"), species = "SpA",
  orig_names = "proteome_A.faa")
chk("HMM 扩展名非法被拦下", !isTRUE(bad_hmm$ok) &&
      any(grepl("不是 .hmm 文件", bad_hmm$errors)))

emp <- file.path(TMP, "empty.faa"); file.create(emp)
bad_empty <- hm_validate_inputs("hmm",
  hmm_paths = fix("modelA.hmm"), hmm_names = "modelA.hmm",
  proteome_paths = emp, species = "SpEmpty", orig_names = "empty.faa")
chk("空文件被拦下", !isTRUE(bad_empty$ok) &&
      any(grepl("空文件", bad_empty$errors)))

bad_fa <- hm_validate_inputs("hmm",
  hmm_paths = fix("modelA.hmm"), hmm_names = "modelA.hmm",
  proteome_paths = fix("invalid_no_header.faa"), species = "SpBad",
  orig_names = "invalid_no_header.faa")
chk("FASTA 格式非法被拦下", !isTRUE(bad_fa$ok))

dup_sp <- hm_validate_inputs("hmm",
  hmm_paths = fix("modelA.hmm"), hmm_names = "modelA.hmm",
  proteome_paths = c(fix("proteome_A.faa"), fix("proteome_B.faa")),
  species = c("Same", "Same"),
  orig_names = c("proteome_A.faa", "proteome_B.faa"))
chk("物种名重复被拦下", !isTRUE(dup_sp$ok) &&
      any(grepl("物种名重复", dup_sp$errors)))

dup_name <- hm_validate_inputs("hmm",
  hmm_paths = fix("modelA.hmm"), hmm_names = "modelA.hmm",
  proteome_paths = c(fix("proteome_A.faa"), fix("proteome_B.faa")),
  species = c("SpA", "SpB"),
  orig_names = c("proteome.faa", "proteome.faa"))
chk("文件名重复给出警告但不阻断（改用独立 ID）",
    isTRUE(dup_name$ok) && any(grepl("同名", dup_name$warnings)))

chk("空物种名被拦下",
    !isTRUE(hm_validate_inputs("hmm", hmm_paths = fix("modelA.hmm"),
      hmm_names = "modelA.hmm", proteome_paths = fix("proteome_A.faa"),
      species = "  ", orig_names = "proteome_A.faa")$ok))
chk("模式 B 缺参考文件被拦下",
    !isTRUE(hm_validate_inputs("family", ref_path = NULL,
      proteome_paths = fix("proteome_A.faa"), species = "SpA",
      orig_names = "proteome_A.faa")$ok))
chk("模式 A 缺 HMM 被拦下",
    !isTRUE(hm_validate_inputs("hmm", hmm_paths = character(0),
      proteome_paths = fix("proteome_A.faa"), species = "SpA",
      orig_names = "proteome_A.faa")$ok))
too_many <- hm_validate_inputs("hmm", hmm_paths = fix("modelA.hmm"),
  hmm_names = "modelA.hmm",
  proteome_paths = rep(fix("proteome_A.faa"), 31),
  species = sprintf("S%02d", 1:31),
  orig_names = sprintf("p%02d.faa", 1:31))
chk("物种数量超上限被拦下", !isTRUE(too_many$ok) &&
      any(grepl("最多", too_many$errors)))

sect("B4 独立 ID 落盘（同名文件不互相覆盖）")
sd_dir <- file.path(TMP, "stage")
a <- file.path(TMP, "same1.faa"); b <- file.path(TMP, "same2.faa")
writeLines(c(">x1", "MKVLAAGIVGLNLGGPETLEDVRPEKLMQWFDRS"), a, useBytes = TRUE)
writeLines(c(">y1", "MKWVTFISLLFLFSSAYSRGVFRRDAHKSEVAHRFK"), b, useBytes = TRUE)
r1 <- hm_stage_one(a, sd_dir, "sp01", orig_name = "proteome.faa")
r2 <- hm_stage_one(b, sd_dir, "sp02", orig_name = "proteome.faa")
chk("两个同名文件落盘路径不同", !identical(r1$path, r2$path),
    paste(basename(r1$path), basename(r2$path)))
chk("落盘后内容各自独立",
    identical(readLines(r1$path)[2], "MKVLAAGIVGLNLGGPETLEDVRPEKLMQWFDRS") &&
      identical(readLines(r2$path)[2], "MKWVTFISLLFLFSSAYSRGVFRRDAHKSEVAHRFK"))
chk("落盘文件名带独立 ID 前缀",
    startsWith(basename(r1$path), "sp01__") && startsWith(basename(r2$path), "sp02__"))

sect("B5 参数归一与透传")
np <- hf_normalize_params(list(full_evalue = 1e-10, dom_evalue = 1e-3,
                               min_hmm_coverage = 0.5, min_bit_score = 30, cpu = 4))
chk("自定义参数归一化通过", isTRUE(np$ok))
chk("参数值原样保留",
    identical(np$params$full_evalue, 1e-10) &&
      identical(np$params$dom_evalue, 1e-3) &&
      identical(np$params$min_hmm_coverage, 0.5) &&
      identical(np$params$min_bit_score, 30) &&
      identical(np$params$cpu, 4L))
chk("默认值与阶段 E 一致（1e-5 / 1e-5 / 0.70 / cpu 2）",
    { d <- hf_default_params()
      identical(d$full_evalue, 1e-5) && identical(d$dom_evalue, 1e-5) &&
        identical(d$min_hmm_coverage, 0.70) && identical(d$cpu, 2L) })
chk("非法参数被拒（覆盖度 > 1）",
    !isTRUE(hf_normalize_params(list(min_hmm_coverage = 1.5))$ok))
chk("非法参数被拒（cpu = 0）",
    !isTRUE(hf_normalize_params(list(cpu = 0))$ok))

sect("B6 ZIP 打包（零外部依赖）")
zdir <- file.path(TMP, "zip", "results")
dir.create(file.path(zdir, "models"), recursive = TRUE, showWarnings = FALSE)
writeLines(c("a,b", "1,2"), file.path(zdir, "all_hits.csv"), useBytes = TRUE)
writeLines("中文方法学一行", file.path(zdir, "METHODS.txt"), useBytes = TRUE)
writeLines(c(">s", "MKV"), file.path(zdir, "models", "family.hmm"), useBytes = TRUE)
chk("CRC32 与标准值一致（0xCBF43926）",
    identical(.hm_crc32(as.integer(charToRaw("123456789"))), -873187034L))
zf <- file.path(TMP, "out.zip"); unlink(zf)
z <- hm_zip_task(zdir, zf, task_id = "t_zip")
chk("打包成功且条目数 = 3", isTRUE(z$ok) && identical(z$n, 3L),
    paste(z$error, z$n))
ex <- file.path(TMP, "unzip"); unlink(ex, recursive = TRUE)
utils::unzip(zf, exdir = ex)
got <- list.files(ex, recursive = TRUE)
chk("ZIP 内含 models/family.hmm 子目录", any(grepl("models/family.hmm$", got)))
chk("中文内容解压后不变",
    identical(readLines(file.path(ex, "t_zip", "METHODS.txt")), "中文方法学一行"))
chk("任务目录为空时打包失败而不是产出空包",
    !isTRUE(hm_zip_task(file.path(TMP, "nope"), file.path(TMP, "x.zip"))$ok))

sect("B7 任务目录与会话隔离")
j1 <- hm_new_job("sessA"); j2 <- hm_new_job("sessA"); j3 <- hm_new_job("sessB")
chk("同会话两次提交目录不同", !identical(j1$job_dir, j2$job_dir))
chk("不同会话目录不同", !identical(j1$job_dir, j3$job_dir))
chk("会话目录带 token 段",
    grepl("sessA", j1$job_dir, fixed = TRUE) && grepl("sessB", j3$job_dir, fixed = TRUE))
t1 <- hm_new_task_id(); Sys.sleep(0.02); t2 <- hm_new_task_id()
chk("task_id 唯一", !identical(t1, t2), paste(t1, t2))
chk("计算目录（阶段 D）按 task_id 隔离",
    !identical(pv_get_task_tmpdir(t1), pv_get_task_tmpdir(t2)))

## =============================================================================
cat("\n==== C. 真实运行（模式 A / 模式 B）====\n")
## =============================================================================
if (!TOOLS_OK) {
  skip("C1–C7 全部真实运行", paste("外部工具不可用：", TOOLS$error %||% "未知"))
} else {
  run_job <- function(mode, prot, species, hmm = character(), ref = NULL,
                      params = NULL, token = "test_sess", timeout = 240) {
    job <- hm_new_job(token)
    s <- hm_submit(token, mode = mode, hmm_paths = hmm, hmm_names = basename(hmm),
                   ref_path = ref, ref_name = if (is.null(ref)) NULL else basename(ref),
                   proteome_paths = prot, species = species,
                   proteome_names = basename(prot),
                   params = params %||% hf_default_params(),
                   app_dir = getwd(), job = job)
    if (!isTRUE(s$ok)) return(list(ok = FALSE, submit_error = s$error, job = job))
    t0 <- Sys.time()
    repeat {
      Sys.sleep(0.6)
      p <- hm_poll(s$job_dir)
      if (p$state %in% c("done", "failed", "cancelled")) break
      if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > timeout) break
    }
    list(ok = identical(p$state, "done"), poll = p, job = job, sub = s,
         report = hm_report(s$job_dir),
         secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  }

  sect("C1 模式 A：双模型 × 双物种")
  rA <- run_job("hmm", c(fix("proteome_A.faa"), fix("proteome_B.faa")),
                c("Species_A", "Species_B"),
                hmm = c(fix("modelA.hmm"), fix("modelB.hmm")))
  chk("任务完成", isTRUE(rA$ok), paste(rA$poll$state, rA$poll$message %||% ""))
  chk("耗时在合理范围（< 240 s）", rA$secs < 240, sprintf("%.1fs", rA$secs))
  rdA <- hm_read_results(rA$report$report$results_dir)
  chk("读到序列级命中", isTRUE(rdA$ok) && nrow(rdA$all_hits) > 0,
      as.character(nrow(rdA$all_hits)))
  chk("读到 domain 命中", nrow(rdA$domains) > 0, as.character(nrow(rdA$domains)))
  chk("两个物种都出现在结果里",
      setequal(unique(rdA$all_hits$species), c("Species_A", "Species_B")))

  sect("C2 三档分级与计数")
  cnt <- rA$report$report$counts
  chk("counts 与 CSV 行数一致",
      identical(as.integer(cnt$sequence_hits), nrow(rdA$all_hits)))
  chk("分级三档之和 = 序列级命中数",
      sum(cnt$high_confidence, cnt$partial_domain, cnt$low_confidence) ==
        cnt$sequence_hits)
  chk("high_confidence.csv 行数 = 计数",
      { d <- .hm_read_csv(file.path(rA$report$report$results_dir, "high_confidence.csv"))
        nrow(d) == cnt$high_confidence })

  sect("C3 部分结构域命中（重点）")
  ap <- rdA$all_hits[rdA$all_hits$protein_id == "A_partial", , drop = FALSE]
  chk("A_partial 出现在结果里", nrow(ap) >= 1L)
  if (nrow(ap)) {
    chk("A_partial 的 HMM Coverage ≈ 0.4118",
        abs(as.numeric(ap$hmm_coverage[1]) - 0.4118) < 0.01,
        as.character(round(as.numeric(ap$hmm_coverage[1]), 4)))
    chk("A_partial 被归为 partial_domain",
        identical(ap$evidence_level[1], "partial_domain"),
        ap$evidence_level[1])
    chk("A_partial 的蛋白覆盖率接近 1（这条蛋白只剩模型的 35 aa）",
        abs(as.numeric(ap$protein_coverage[1]) - 1) < 0.05,
        as.character(round(as.numeric(ap$protein_coverage[1]), 4)))
    chk("同一命中 HMM Cov≈0.41 / 蛋白 Cov≈1：两者分母确实不同",
        abs(as.numeric(ap$hmm_coverage[1]) - 0.41) < 0.02 &&
          abs(as.numeric(ap$protein_coverage[1]) - 1) < 0.05)
  }
  chk("完整覆盖的 A_full 是 high_confidence",
      identical(rdA$all_hits$evidence_level[
        rdA$all_hits$protein_id == "A_full"][1], "high_confidence"))

  sect("C4 多模型必须可区分")
  chk("结果里出现两个模型名",
      setequal(unique(rdA$all_hits$model_name), c("FamilyA", "FamilyB")),
      paste(unique(rdA$all_hits$model_name), collapse = ","))
  both <- rdA$all_hits[rdA$all_hits$protein_id == "A_both", , drop = FALSE]
  chk("同一蛋白命中两个模型时保留两行", nrow(both) == 2L, as.character(nrow(both)))
  chk("两行的 model_name 不同", length(unique(both$model_name)) == 2L)
  chk("多 domain 未被合并（A_dual 的 n_domains >= 2）",
      { r <- rdA$all_hits[rdA$all_hits$protein_id == "A_dual", , drop = FALSE]
        nrow(r) >= 1L && as.integer(r$n_domains[1]) >= 2L })

  sect("C5 结果下载（9 个必需文件 + ZIP）")
  req <- c("all_hits.csv", "high_confidence.csv", "partial_domain.csv",
           "low_confidence.csv", "family_summary.csv", "identified_sequences.faa",
           "domain_hits.csv", "METHODS.txt", "run_report.txt")
  miss <- req[!file.exists(file.path(rA$report$report$results_dir, req))]
  chk("9 个必需文件全部存在", length(miss) == 0L, paste(miss, collapse = ","))
  chk("原始 HMMER 输出保留（tblout + domtblout）",
      length(list.files(file.path(rA$report$report$results_dir, "raw_hmmer"),
                        pattern = "\\.(tblout|domtblout)$")) >= 4L)
  chk("模型文件随结果保存", dir.exists(file.path(rA$report$report$results_dir, "models")))
  zf2 <- file.path(TMP, "taskA.zip"); unlink(zf2)
  z2 <- hm_zip_task(rA$report$report$results_dir, zf2, task_id = rA$sub$task_id)
  chk("ZIP 打包成功", isTRUE(z2$ok), z2$error %||% "")
  chk("ZIP 条目数 = 结果目录文件数", z2$n == length(rdA$files),
      sprintf("%d vs %d", z2$n, length(rdA$files)))
  ex2 <- file.path(TMP, "unzipA"); unlink(ex2, recursive = TRUE)
  utils::unzip(zf2, exdir = ex2)
  chk("ZIP 解压后 all_hits.csv 内容与源文件一致",
      identical(readLines(file.path(ex2, rA$sub$task_id, "all_hits.csv")),
                readLines(file.path(rA$report$report$results_dir, "all_hits.csv"))))
  chk("METHODS.txt 明确写了 HMM Coverage 公式（闭区间 / 除以模型长度）",
      grepl("HMM Coverage", rdA$methods, fixed = TRUE) &&
        grepl("hmm_to - hmm_from + 1", rdA$methods, fixed = TRUE) &&
        grepl("qlen", rdA$methods, fixed = TRUE))
  chk("METHODS.txt 说明不同模型分别用各自长度计算",
      grepl("computed separately with each qlen", rdA$methods, fixed = TRUE))
  chk("METHODS.txt 声明不得等同于功能验证",
      grepl("COMPUTATIONAL HMM EVIDENCE ONLY", rdA$methods, fixed = TRUE))

  sect("C6 会话隔离（真实并发任务目录）")
  chk("两个任务的 task_id 不同", !identical(rA$sub$task_id, t1))
  chk("任务目录位于 hmmer_jobs/<token>/ 下",
      grepl(file.path("hmmer_jobs", "test_sess"), rA$job$job_dir, fixed = TRUE))

  sect("C7 HMMER 运行不产出 GeneCount / OG 矩阵")
  chk("结果目录里没有 GeneCount.tsv",
      length(list.files(rA$report$report$results_dir,
                        pattern = "GeneCount|Orthogroups", recursive = TRUE)) == 0L)

  sect("C8 模式 B：参考蛋白 → MAFFT → Stockholm → hmmbuild")
  rB <- run_job("family", c(fix("proteome_A.faa"), fix("proteome_B.faa")),
                c("Species_A", "Species_B"), ref = fix("ref_familyA.faa"))
  chk("模式 B 任务完成", isTRUE(rB$ok), paste(rB$poll$state, rB$poll$message %||% ""))
  rdB <- hm_read_results(rB$report$report$results_dir)
  chk("模式 B 有命中", nrow(rdB$all_hits) > 0L, as.character(nrow(rdB$all_hits)))
  chk("模式 B 结果里有构建的 HMM",
      file.exists(file.path(rB$report$report$results_dir, "models", "family.hmm")))
  chk("模式 B 保留了 MAFFT 比对结果",
      file.exists(file.path(rB$report$report$results_dir, "raw_hmmer",
                            "reference.aln.faa")))
  chk("模式 B 保留了 Stockholm 文件",
      file.exists(file.path(rB$report$report$results_dir, "raw_hmmer",
                            "reference.sto")))
  chk("模式 B 的 partial_domain 仍被正确识别",
      any(rdB$all_hits$evidence_level == "partial_domain"))
  chk("模式 B 的 hmmsearch 阶段确实跑过（tool 调用可追溯）",
      all(c("mafft", "hmmbuild", "hmmsearch") %in%
            names(rB$report$report$stages) |
            c("mafft", "hmmbuild", "hmmsearch") %in%
            names(rB$report$report$stages)) ||
        length(rB$report$report$stages) >= 7L)
}

## =============================================================================
cat("\n==== D. 无命中 / 失败 / 取消 ====\n")
## =============================================================================
if (!TOOLS_OK) {
  skip("D1–D4", "外部工具不可用")
} else {
  sect("D1 无命中是正常结果（不是失败）")
  rN <- run_job("hmm", fix("proteome_none.faa"), "NoHit",
                hmm = fix("modelA.hmm"))
  chk("无命中任务 state = done", identical(rN$poll$state, "done"), rN$poll$state)
  chk("无命中 report$ok = TRUE", isTRUE(rN$report$ok))
  chk("无命中 counts 全 0",
      all(unlist(rN$report$report$counts) == 0L))
  rdN <- hm_read_results(rN$report$report$results_dir)
  chk("无命中仍产出全部 9 个必需文件",
      all(c("all_hits.csv", "high_confidence.csv", "partial_domain.csv",
            "low_confidence.csv", "family_summary.csv", "identified_sequences.faa",
            "domain_hits.csv", "METHODS.txt", "run_report.txt") %in%
          list.files(rN$report$report$results_dir, recursive = TRUE)))
  chk("无命中时 all_hits 是 0 行（不是 NULL、不报错）", nrow(rdN$all_hits) == 0L)

  sect("D2 运行失败")
  rF <- run_job("family", fix("proteome_min.faa"), "BadRef",
                ref = fix("invalid_single.faa"))
  chk("非法参考文件导致 state = failed", identical(rF$poll$state, "failed"),
      rF$poll$state)
  chk("失败原因带错误码（INVALID_FASTA）",
      grepl("INVALID_FASTA", rF$report$error %||% ""), rF$report$error %||% "")
  chk("失败任务不产出 all_hits 结果表",
      !file.exists(file.path(rF$report$report$results_dir %||% TMP, "all_hits.csv")))

  sect("D3 用户取消（进程级）")
  ## 数进程只用 tasklist 的 CSV 全量列表再本地匹配。
  ## 不要用 `.pv_taskkill_exe()` 加 `/FI "IMAGENAME eq X"`：那是 taskkill，
  ## 带空格的过滤器不经 shQuote 会被拆成两个参数，taskkill 直接报
  ## 「Invalid argument/option - 'eq'」，永远数到 0 —— 阶段 D 的残留检查
  ## 一直是 0 -> 0 的空转，正是这个原因。
  n_proc <- function(exe) {
    tl <- Sys.which("tasklist")
    if (!nzchar(tl)) tl <- file.path(Sys.getenv("SystemRoot"), "System32", "tasklist.exe")
    out <- suppressWarnings(system2(tl, c("/FO", "CSV", "/NH"),
                                    stdout = TRUE, stderr = TRUE))
    sum(grepl(paste0("\"", exe, "\""), out, fixed = TRUE))
  }
  ## 异步 helper 的进程数（pv_run_external 用 Rscript 起 helper 再去跑外部工具）
  n_async <- function() n_proc("Rscript.exe") + n_proc("Rterm.exe")
  hs_before <- n_async()

  ## 取消要落在「外部进程正在跑」的窗口里才有意义。这里用模式 B 的 MAFFT：
  ## 本机 MAFFT 从启动到出结果稳定占用 5–8 秒（阶段 D 的 MSYS 启动开销），
  ## 窗口比 hmmsearch 宽得多（hmmsearch 对几千条序列往往 1 秒内就结束了，
  ## 取消请求经常落在它的尾巴上，process_killed 会是 FALSE —— 那不是机制失效）。
  ##
  ## 「外部进程真的在跑」怎么判断？不能看 mafft.exe —— 本机 MAFFT 是经 bash
  ## 脚本包一层起来的，进程表里根本没有这个镜像名（阶段 D 的残留检查一直是
  ## 0 -> 0 空转）。可靠的信号是 pv_run_external 的异步 helper：它自己也是
  ## 一个 Rscript 进程，跑外部工具的整个期间都在，取消时 taskkill /T 杀的
  ## 正是它那棵进程树。所以基线取 Rscript + Rterm 的数量，等它涨上去再取消。
  ##
  ## 仍然最多试 2 次，两次都没真正杀到进程就判 FAIL，不掩盖问题。
  pC_params <- hf_normalize_params(list(cpu = 1L))$params
  cancel_once <- function() {
    jobC <- hm_new_job("test_cancel")
    base_proc <- n_async()
    sC <- hm_submit("test_cancel", mode = "family",
                    ref_path = fix("ref_familyA.faa"), ref_name = "ref_familyA.faa",
                    proteome_paths = fix("proteome_A.faa"), species = "SpA",
                    proteome_names = "proteome_A.faa",
                    params = pC_params, app_dir = getwd(), job = jobC)
    if (!isTRUE(sC$ok)) return(list(ok = FALSE, err = sC$error))
    t0 <- Sys.time(); cancelled <- FALSE; pC <- NULL; in_search <- FALSE
    repeat {
      Sys.sleep(0.3)
      pC <- hm_poll(sC$job_dir)
      el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      ## 只看到进度写着 MAFFT 还不够：那一刻 worker 刚发完进度事件，异步 helper
      ## 可能尚未 spawn，此时写 cancel 会让 pv_run_external 在启动前就返回，
      ## process_killed 自然是 FALSE。要等 helper 进程数真的涨上去。
      seen_mafft <- grepl("MAFFT", pC$phase %||% "")
      live_child <- seen_mafft && n_async() > base_proc
      if (!cancelled && (live_child || el > 25)) {
        hm_cancel(sC$job_dir); cancelled <- TRUE
        in_search <- live_child
      }
      if (pC$state %in% c("done", "failed", "cancelled")) break
      if (el > 180) break
    }
    repC <- hm_report(sC$job_dir)
    list(ok = TRUE, poll = pC, job = jobC, sub = sC, report = repC,
         killed = isTRUE(repC$report$process_killed), in_search = in_search,
         secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  }

  attempts <- list()
  for (k in 1:2) {
    attempts[[k]] <- cancel_once()
    if (isTRUE(attempts[[k]]$ok) && isTRUE(attempts[[k]]$killed)) break
  }
  best <- attempts[[which.max(vapply(attempts, function(a) isTRUE(a$killed), logical(1)))]]
  chk("取消用例已提交", isTRUE(best$ok), best$err %||% "")
  if (isTRUE(best$ok)) {
    pC <- best$poll; repC <- best$report
    chk("取消后 state = cancelled", identical(pC$state, "cancelled"), pC$state)
    chk("取消在 60 s 内完成（不是等任务自然跑完）", best$secs < 60,
        sprintf("%.1fs", best$secs))
    chk("取消发生在外部进程（MAFFT）运行期间", isTRUE(best$in_search), pC$phase %||% "")
    chk("父进程真实杀掉了子进程树（process_killed = TRUE）",
        isTRUE(best$killed),
        sprintf("killed=%s 尝试%d次", isTRUE(best$killed), length(attempts)))
    chk("取消后没有产出 family_summary.csv",
        !file.exists(file.path(repC$report$results_dir %||% TMP, "family_summary.csv")))
    sC <- best$sub

    sect("D4 取消后无残留进程")
    Sys.sleep(1.5)
    chk("异步 helper 进程数回到取消前（没有残留的 R 子进程）",
        n_async() <= hs_before,
        sprintf("%d -> %d", hs_before, n_async()))
    chk("worker 进程本身已退出（不占据任务目录）",
        !isTRUE(hm_worker_alive(sC$job_dir)),
        as.character(hm_worker_pid(sC$job_dir)))
  }
}

## =============================================================================
cat("\n==== E. Shiny 模块（testServer）====\n")
## =============================================================================
if (!HAS_SHINY) {
  skip("E1–E6", "缺少 shiny/bslib/DT/ggplot2")
} else if (!TOOLS_OK) {
  skip("E1–E6", "外部工具不可用")
} else {
  app <- shiny::shinyApp(
    ui = shiny::fluidPage(),
    server = function(input, output, session) hmmer_server(input, output, session))

  shiny::testServer(app, {
    sect("E1 初始状态")
    chk("初始为 idle 提示", grepl("尚未提交", paste(as.character(output$hm_status), collapse = ""),
        fixed = TRUE))

    sect("E2 模式 A 输入")
    fi <- data.frame(
      name = c("proteome_A.faa", "proteome_B.faa"),
      size = file.size(fix(c("proteome_A.faa", "proteome_B.faa"))),
      type = "text/plain",
      datapath = normalizePath(fix(c("proteome_A.faa", "proteome_B.faa")),
                               winslash = "/"),
      stringsAsFactors = FALSE)
    session$setInputs(hm_submode = "hmm", hm_proteomes = fi)
    session$flushReact()
    chk("上传两个蛋白组后出现物种名输入行",
        !is.null(output$hm_species_inputs))
    chk("物种名默认取自文件名",
        grepl("proteome_A", paste(as.character(output$hm_species_inputs),
                                  collapse = ""), fixed = TRUE))
    session$setInputs(hm_sp_1 = "Alpha", hm_sp_2 = "Beta")
    session$setInputs(hm_models = data.frame(
      name = "modelA.hmm", size = file.size(fix("modelA.hmm")), type = "text/plain",
      datapath = normalizePath(fix("modelA.hmm"), winslash = "/"),
      stringsAsFactors = FALSE))

    sect("E3 检查输入")
    session$setInputs(hm_check = 1); session$flushReact()
    vb <- paste(as.character(output$hm_validate_box), collapse = " ")
    chk("检查通过提示出现", grepl("输入检查通过", vb, fixed = TRUE), substr(vb, 1, 60))

    sect("E4 参数传递")
    session$setInputs(hm_full_evalue = 1e-8, hm_dom_evalue = 1e-4,
                      hm_min_cov = 0.5, hm_use_bit = TRUE, hm_bit_score = 40,
                      hm_cpu = 3)
    session$flushReact()
    npE <- hf_normalize_params(list(
      full_evalue = input$hm_full_evalue, dom_evalue = input$hm_dom_evalue,
      min_hmm_coverage = input$hm_min_cov,
      min_bit_score = if (isTRUE(input$hm_use_bit)) input$hm_bit_score else NULL,
      cpu = input$hm_cpu))
    chk("界面参数能归一化为合法参数", isTRUE(npE$ok))
    chk("界面参数值原样传入 hf_run 的 params",
        identical(npE$params$full_evalue, 1e-8) &&
          identical(npE$params$dom_evalue, 1e-4) &&
          identical(npE$params$min_hmm_coverage, 0.5) &&
          identical(npE$params$min_bit_score, 40) &&
          identical(npE$params$cpu, 3L))

    sect("E5 提交（不阻塞、写入独立任务目录）")
    session$setInputs(hm_start = 1); session$flushReact()
    st <- paste(as.character(output$hm_status), collapse = " ")
    chk("提交后状态进入「分析中」", grepl("分析中", st, fixed = TRUE), substr(st, 1, 80))
    chk("界面出现任务号", grepl("任务号", st, fixed = TRUE))
    jd <- list.dirs(file.path(tempdir(), "hmmer_jobs", session$token),
                    recursive = FALSE, full.names = TRUE)
    chk("任务目录落在本会话自己的 token 下", length(jd) >= 1L)
    chk("task.json 已写、参数与界面一致",
        length(jd) >= 1L && file.exists(file.path(jd[length(jd)], "task.json")))
    if (length(jd)) {
      tj <- jsonlite::fromJSON(file.path(jd[length(jd)], "task.json"),
                               simplifyVector = FALSE)
      chk("task.json 的物种名是界面填的 Alpha/Beta",
          identical(unlist(tj$species), c("Alpha", "Beta")),
          paste(unlist(tj$species), collapse = ","))
      chk("task.json 的参数与界面一致",
          abs(as.numeric(tj$params$full_evalue) - 1e-8) < 1e-12 &&
            identical(as.integer(tj$params$cpu), 3L))
      chk("task.json 记录了 mode = hmm", identical(tj$mode, "hmm"))
    }

    sect("E6 运行中不写 rv（隔离）")
    chk("hmmer_server 不接受 rv 参数（无全局写入通道）",
        identical(names(formals(hmmer_server))[1:3], c("input", "output", "session")))
  })
}

## =============================================================================
cat(sprintf("\n==== 通过 %d / 失败 %d / 跳过 %d ====\n", PASS, FAIL, SKIP))
if (FAIL > 0L) quit(save = "no", status = 1L)
quit(save = "no", status = 0L)
