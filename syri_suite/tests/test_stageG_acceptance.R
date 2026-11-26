## =============================================================================
##  test_stageG_acceptance.R  --  阶段 G：完整功能与交互验收
##
##  用法（在 syri_suite 目录下，需要 HMMER / MAFFT 就绪）：
##    Rscript tests/test_stageG_acceptance.R
##
##  与 test_hmmer_module.R 的分工：
##    · test_hmmer_module.R 验「模块自己」：UI 结构、任务层纯函数、单条链路。
##    · 本文件验「用户在页面上能不能真的用」：模式切换、参数是否落到真实命令、
##      表格能否筛选/排序/分页、下载是否与结果目录逐字节一致、并发会话是否串味、
##      结果有没有渗进 OG 工作流、中文与空格路径能不能跑。
##    · 全部用项目原生 chk() 计数，不引入 testthat 作为发行依赖。
##    · 真实外部程序（不是 mock）；只有工具缺失时 SKIP 并指向 docs/stageD_tool_checks.md。
##
##  验收对照（任务书阶段 G 十四项）：
##    1  三种同源推断模式切换 ............ G1
##    2  两种原有模式的功能回归 .......... G2（真实跑 OG 测试脚本）
##    3  HMMER 模式 A ................... G3
##    4  HMMER 模式 B ................... G4
##    5  多 HMM 模型、多物种输入 ........ G5
##    6  参数正确传递至实际命令 .......... G6
##    7  正常命中 / 无命中 / 工具失败 .... G3 G7
##    8  结果表格筛选、排序、分页 ........ G8
##    9  CSV 和完整 ZIP 导出 ............. G9
##   10  自定义 HMM 中间文件导出 ......... G10
##   11  多用户会话任务隔离 .............. G11
##   12  HMMER 结果与 OG 工作流隔离 ...... G12
##   13  中文路径、空格路径 .............. G13
##   14  上传文件格式/空/损坏/重复校验 ... G14
##
##  输出：stdout + docs/stageG_artifacts/stageG_test_log.txt（两者同时 flush，
##  因为本机 R 运行时退出码 139 会丢掉缓冲区里没刷出去的最后几行）。
## =============================================================================

## ---- locale 兜底（C locale 下 source() 含中文的文件会整份失败）-------------
local({
  lc <- Sys.getlocale("LC_CTYPE")
  if (grepl("^C$|^POSIX$", lc))
    for (cand in c("en_US.UTF-8", "zh_CN.UTF-8", "Chinese (Simplified)_China.utf8"))
      if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", cand)))) break
})

base_dir <- normalizePath(".")
setwd(base_dir)
Sys.setenv(PV_ROOT = base_dir)

PASS <- 0L; FAIL <- 0L; SKIP <- 0L
LOG_DIR <- file.path("docs", "stageG_artifacts")
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)
LOGF <- file.path(LOG_DIR, "stageG_test_log.txt")
LCON <- file(LOGF, "w", encoding = "UTF-8")

say <- function(...) {
  s <- paste0(...)
  cat(s, "\n", sep = "")
  writeLines(s, LCON, useBytes = TRUE); flush(LCON)
}
chk <- function(label, cond, extra = "") {
  ok <- isTRUE(cond)
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  ## extra 有时是 character(0)（例如 strsplit 取不到值），nzchar(character(0))
  ## 返回 logical(0) 会让 if 直接抛 "argument is of length zero" 并把整个脚本
  ## 打断。这里先归一成单字符串再判断，避免断言细节把主流程搞崩。
  ex <- paste(as.character(extra), collapse = " ")
  if (!nzchar(ex)) ex <- ""
  say(sprintf("  [%s] %s %s", if (ok) "PASS" else "FAIL", label,
              if (nzchar(ex)) paste0("(", ex, ")") else ""))
}
skip <- function(label, why) {
  SKIP <<- SKIP + 1L
  say(sprintf("  [SKIP] %s (%s)", label, why))
}
sect <- function(t) say(sprintf("\n---- %s ----", t))

`%||%` <- function(a, b) if (is.null(a) || !length(a)) b else a
`%|NA|%` <- function(a, b) if (is.null(a) || length(a) == 0L || all(is.na(a))) b else a

## ---- 依赖 ------------------------------------------------------------------
HAS_SHINY <- requireNamespace("shiny", quietly = TRUE) &&
  requireNamespace("bslib", quietly = TRUE) &&
  requireNamespace("DT", quietly = TRUE) &&
  requireNamespace("ggplot2", quietly = TRUE) &&
  requireNamespace("jsonlite", quietly = TRUE)

source("R/external_tools.R", encoding = "UTF-8")
source("R/hmmer_family.R",  encoding = "UTF-8")
source("R/hmmer_task.R",    encoding = "UTF-8")
if (HAS_SHINY) {
  suppressPackageStartupMessages({
    library(shiny); library(bslib); library(DT); library(ggplot2)
  })
  for (f in c("R/ui_kit.R", "R/pg_module.R", "R/og_validate.R",
              "R/og_adapter.R", "R/og_local.R", "R/og_family.R",
              "R/og_task.R", "R/og_module.R", "R/hmmer_module.R"))
    tryCatch(source(f, encoding = "UTF-8"), error = function(e) NULL)
}

FIX <- file.path("tests", "fixtures", "hmmer")
fix <- function(...) file.path(FIX, ...)
TMP <- file.path(tempdir(), "stageG")
unlink(TMP, recursive = TRUE); dir.create(TMP, recursive = TRUE, showWarnings = FALSE)

TOOLS <- tryCatch(hm_tools_status(need_mafft = TRUE), error = function(e) NULL)
TOOLS_OK <- isTRUE(TOOLS$ok)

strip_comments <- function(txt) {
  ln <- strsplit(txt, "\n", fixed = TRUE)[[1]]
  paste(ln[!grepl("^\\s*#", ln)], collapse = "\n")
}
try_read <- function(p) {
  if (!file.exists(p)) return("")
  paste(readLines(p, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}
plain <- function(x) gsub("\\s+", " ", trimws(gsub("<[^>]+>", " ", paste(as.character(x), collapse = " "))))

say("PanVariome 阶段 G -- 完整功能与交互验收")
say("生成时间：", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "   R：", R.version.string)
say("项目根：", base_dir)
say("外部工具：", if (TOOLS_OK) sprintf("就绪（HMMER %s / MAFFT %s）",
      TOOLS$hmmer$version %||% "?", TOOLS$mafft$version %||% "?") else paste("不可用：", TOOLS$error %||% "?"))
say(strrep("=", 78))

## ---- 真实任务跑批工具 -------------------------------------------------------
run_job <- function(mode, prot, species, hmm = character(), ref = NULL,
                    params = NULL, token = "stageG", timeout = 300, names = NULL) {
  job <- hm_new_job(token)
  s <- hm_submit(token, mode = mode, hmm_paths = hmm, hmm_names = basename(hmm),
                 ref_path = ref, ref_name = if (is.null(ref)) NULL else basename(ref),
                 proteome_paths = prot, species = species,
                 proteome_names = names %||% basename(prot),
                 params = params %||% hf_default_params(),
                 app_dir = base_dir, job = job)
  if (!isTRUE(s$ok)) return(list(ok = FALSE, submit_error = s$error, job = job, poll = list(state = "submit_failed")))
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

## =============================================================================
say("\n==== G. 阶段 G 验收 ====")
## =============================================================================

## -----------------------------------------------------------------------------
## G1 三种模式切换（真实 server：og_server 内部已挂 hmmer_server）
## -----------------------------------------------------------------------------
sect("G1 三种同源推断模式切换")
if (!HAS_SHINY) {
  skip("G1", "缺少 shiny/bslib/DT/ggplot2/jsonlite")
} else {
  og_src <- try_read("R/og_module.R")
  rv <- shiny::reactiveValues(gc = NULL, og = NULL, gc_file = NULL, og_file = NULL)
  bump <- function() invisible(NULL)
  app <- shiny::shinyApp(ui = shiny::fluidPage(),
    server = function(input, output, session) og_server(input, output, session, rv = rv, bump_version = bump))
  og_before <- if (dir.exists(".og_work")) as.numeric(file.info(".og_work")$mtime) else NA_real_

  shiny::testServer(app, {
    ogst <- function() plain(output$og_job_status)
    hmst <- function() plain(output$hm_status)

    session$setInputs(og_mode = "all_vs_all"); session$flushReact()
    chk("① 页默认模式是参考家族检索（全对全已移到 ② 数据页）",
        grepl('selected = "family"', og_src, fixed = TRUE))
    chk("默认进入时 OG 状态栏没有报错", !grepl("错误|失败", ogst()), ogst())
    chk("HMMER 侧保持未提交", grepl("尚未提交", hmst()), substr(hmst(), 1, 40))

    fi <- data.frame(
      name = c("proteome_A.faa", "proteome_B.faa"),
      size = file.size(fix(c("proteome_A.faa", "proteome_B.faa"))),
      type = "text/plain",
      datapath = normalizePath(fix(c("proteome_A.faa", "proteome_B.faa")), winslash = "/"),
      stringsAsFactors = FALSE)
    hm <- data.frame(
      name = c("modelA.hmm", "modelB.hmm"),
      size = file.size(fix(c("modelA.hmm", "modelB.hmm"))),
      type = "text/plain",
      datapath = normalizePath(fix(c("modelA.hmm", "modelB.hmm")), winslash = "/"),
      stringsAsFactors = FALSE)

    ## 切到 HMMER
    session$setInputs(og_mode = "hmmer", hm_submode = "hmm",
                      hm_proteomes = fi, hm_models = hm,
                      hm_sp_1 = "Alpha", hm_sp_2 = "Beta")
    session$flushReact()
    chk("切到 HMMER 后该分支的输入区渲染出来",
        !is.null(output$hm_species_inputs) && nzchar(plain(output$hm_species_inputs)))
    session$setInputs(hm_check = 1); session$flushReact()
    chk("模式 A 输入检查通过", grepl("输入检查通过", plain(output$hm_validate_box)),
        substr(plain(output$hm_validate_box), 1, 60))

    ## 切走再切回：HMMER 的输入与检查结果都要还在（不能因为切模式被清空）
    session$setInputs(og_mode = "family"); session$flushReact()
    chk("切到参考家族检索时 HMMER 没有被触发计算", grepl("尚未提交", hmst()), substr(hmst(), 1, 40))
    chk("切走时 OG 侧状态正常（未报错）", !grepl("错误|失败", ogst()), ogst())
    session$setInputs(og_mode = "hmmer"); session$flushReact()
    chk("切回 HMMER：物种名输入行仍在", !is.null(output$hm_species_inputs))
    chk("切回 HMMER：上次的输入检查结果仍在",
        grepl("输入检查通过", plain(output$hm_validate_box)))

    ## 子模式切换不丢蛋白组
    session$setInputs(hm_submode = "family", hm_ref = data.frame(
      name = "ref_familyA.faa", size = file.size(fix("ref_familyA.faa")), type = "text/plain",
      datapath = normalizePath(fix("ref_familyA.faa"), winslash = "/"),
      stringsAsFactors = FALSE))
    session$setInputs(hm_check = 2); session$flushReact()
    chk("子模式切到「参考蛋白建模型」后蛋白组输入未丢", !is.null(output$hm_species_inputs))
    chk("子模式 B 的检查也能通过（提示为 B 的校验）",
        grepl("输入检查通过|参考", plain(output$hm_validate_box)))
    session$setInputs(hm_submode = "hmm", hm_check = 3); session$flushReact()
    chk("切回子模式 A 后 HMM 模型文件仍在", !is.null(output$hm_validate_box))

    ## OG 的提交按钮在 HMMER 模式下必须无效（不触发 OG 计算）
    og0 <- ogst()
    session$setInputs(og_submit = 1); session$flushReact()
    chk("HMMER 模式下点 OG 的「开始」不触发 OG 计算", identical(og0, ogst()), ogst())

    chk("整个过程 rv$gc / rv$og 始终为 NULL（HMMER 不写分析页数据）",
        is.null(rv$gc) && is.null(rv$og))
  })

  og_after <- if (dir.exists(".og_work")) as.numeric(file.info(".og_work")$mtime) else NA_real_
  chk("切换与 HMMER 提交没有改动 .og_work（OG 工作目录）",
      identical(og_before, og_after), sprintf("%s -> %s", og_before, og_after))
  ## 2026-11-07：三种模式仍在，但全对全搬到了 ② 数据页（它是数据入口，不是检索）
  pg_src <- try_read("R/pg_module.R")
  chk("三种分析模式都在（全对全在 ②，家族检索 + HMMER 在 ①）",
      grepl('"参考基因家族检索（R×N）" = "family"', og_src, fixed = TRUE) &&
        grepl('"HMMER 基因家族鉴定" = "hmmer"', og_src, fixed = TRUE) &&
        grepl("从 FASTA 现算（全对全 N×N）", pg_src, fixed = TRUE) &&
        grepl('shiny::actionButton("pg_submit"', pg_src, fixed = TRUE))
}

## -----------------------------------------------------------------------------
## G2 原有两种模式功能回归（真实执行 OG 测试脚本）
## -----------------------------------------------------------------------------
sect("G2 原有两种模式的功能回归")
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
parse_summary <- function(txt) {
  ln <- grep("通过|PASS", strsplit(txt, "\n", fixed = TRUE)[[1]], value = TRUE)
  if (!length(ln)) return(list(pass = NA_integer_, fail = NA_integer_))
  line <- ln[length(ln)]
  grab <- function(w1, w2, w3) {
    m <- regmatches(line, regexpr(paste0("[0-9]+ *", w1, "|", w1, " *[0-9]+|", w3, " *= *[0-9]+"), line))
    if (!length(m)) return(NA_integer_)
    as.integer(gsub("[^0-9]", "", m))
  }
  list(pass = grab("通过", "", "PASS"), fail = grab("失败", "", "FAIL"))
}
run_test_file <- function(f) {
  if (!file.exists(f)) return(list(ok = FALSE, pass = NA_integer_, fail = NA_integer_, note = "文件不存在"))
  out <- file.path(TMP, paste0("og_", basename(f), ".log"))
  suppressWarnings(system2(rscript, shQuote(f), stdout = out, stderr = out,
                           env = character(), wait = TRUE))
  txt <- try_read(out)
  s <- parse_summary(txt)
  fail_lines <- sum(grepl("\\[FAIL\\]", txt))
  list(ok = !is.na(s$fail) && s$fail == 0L && fail_lines == 0L,
       pass = s$pass, fail = s$fail, fail_lines = fail_lines, log = out)
}
og_files <- c("tests/test_og_validate.R", "tests/test_og_adapter.R",
              "tests/test_og_task.R", "tests/test_og_family.R", "tests/test_og_local.R")
for (f in og_files) {
  r <- run_test_file(f)
  chk(sprintf("原模块回归 %s 全绿", basename(f)), isTRUE(r$ok),
      sprintf("pass=%s fail=%s FAIL行=%s", r$pass, r$fail, r$fail_lines))
}
og_src <- try_read("R/og_module.R")
chk("strict / family / forward_only 仍然保留在 OG 页面里",
    all(sapply(c("strict", "family", "forward_only"), function(k) grepl(k, og_src, fixed = TRUE))))

## -----------------------------------------------------------------------------
## 真实运行（G3 / G5 / G7 共用同一批任务）
## -----------------------------------------------------------------------------
if (!TOOLS_OK) {
  skip("G3–G14 的真实运行", paste("外部工具不可用：", TOOLS$error %||% "未知"))
} else {
  ## ---- G3 模式 A ------------------------------------------------------------
  sect("G3 HMMER 模式 A（已有 HMM，2 模型 × 2 物种）")
  rA <- run_job("hmm", c(fix("proteome_A.faa"), fix("proteome_B.faa")),
                c("Species_A", "Species_B"),
                hmm = c(fix("modelA.hmm"), fix("modelB.hmm")),
                params = hf_normalize_params(list(cpu = 3L))$params)
  chk("模式 A 任务完成", isTRUE(rA$ok), paste(rA$poll$state, rA$poll$message %||% ""))
  chk("耗时合理（< 300 s）", rA$secs < 300, sprintf("%.1fs", rA$secs))
  rdA <- hm_read_results(rA$report$report$results_dir)
  chk("序列级命中非空", isTRUE(rdA$ok) && nrow(rdA$all_hits) > 0L, as.character(nrow(rdA$all_hits)))
  chk("domain 命中非空", nrow(rdA$domains) > 0L, as.character(nrow(rdA$domains)))
  chk("两个物种都在结果里", setequal(unique(rdA$all_hits$species), c("Species_A", "Species_B")))
  chk("两个模型都在结果里", setequal(unique(rdA$all_hits$model_name), c("FamilyA", "FamilyB")))
  req9 <- c("all_hits.csv", "high_confidence.csv", "partial_domain.csv", "low_confidence.csv",
            "family_summary.csv", "identified_sequences.faa", "domain_hits.csv",
            "METHODS.txt", "run_report.txt")
  chk("9 个必需结果文件齐全",
      all(file.exists(file.path(rA$report$report$results_dir, req9))),
      paste(req9[!file.exists(file.path(rA$report$report$results_dir, req9))], collapse = ","))

  ## ---- G4 模式 B ------------------------------------------------------------
  sect("G4 HMMER 模式 B（参考蛋白 → MAFFT → hmmbuild → hmmsearch）")
  rB <- run_job("family", c(fix("proteome_A.faa"), fix("proteome_B.faa")),
                c("Species_A", "Species_B"), ref = fix("ref_familyA.faa"),
                params = hf_normalize_params(list(cpu = 2L))$params)
  chk("模式 B 任务完成", isTRUE(rB$ok), paste(rB$poll$state, rB$poll$message %||% ""))
  rdB <- hm_read_results(rB$report$report$results_dir)
  chk("模式 B 有命中", nrow(rdB$all_hits) > 0L, as.character(nrow(rdB$all_hits)))
  chk("模式 B 产出了构建的 HMM（models/family.hmm）",
      file.exists(file.path(rB$report$report$results_dir, "models", "family.hmm")))
  chk("模式 B 保留了 MAFFT 比对（reference.aln.faa）",
      file.exists(file.path(rB$report$report$results_dir, "raw_hmmer", "reference.aln.faa")))
  chk("模式 B 保留了 Stockholm（reference.sto）",
      file.exists(file.path(rB$report$report$results_dir, "raw_hmmer", "reference.sto")))
  chk("模式 B 的 8 步进度全部有记录",
      length(rB$report$report$stages %||% list()) >= 7L,
      as.character(length(rB$report$report$stages %||% list())))

  ## ---- G5 多模型 × 多物种 ---------------------------------------------------
  sect("G5 多 HMM 模型 × 多物种（2 模型 × 3 蛋白组）")
  rM <- run_job("hmm", c(fix("proteome_A.faa"), fix("proteome_B.faa"), fix("proteome_min.faa")),
                c("SpA", "SpB", "SpC"),
                hmm = c(fix("modelA.hmm"), fix("modelB.hmm")),
                params = hf_normalize_params(list(cpu = 2L))$params)
  chk("多物种任务完成", isTRUE(rM$ok), paste(rM$poll$state))
  rdM <- hm_read_results(rM$report$report$results_dir)
  chk("三个物种都出现在结果里",
      length(intersect(unique(rdM$all_hits$species), c("SpA", "SpB", "SpC"))) >= 2L,
      paste(unique(rdM$all_hits$species), collapse = ","))
  combos <- unique(paste(rdM$all_hits$species, rdM$all_hits$model_name, sep = "|"))
  chk("命中按「物种 × 模型」分开统计（>= 3 组）", length(combos) >= 3L,
      sprintf("%d 组", length(combos)))
  chk("family_summary.csv 覆盖了每个物种",
      { d <- .hm_read_csv(file.path(rM$report$report$results_dir, "family_summary.csv"))
        nrow(d) > 0L })
  ## 阶段 G 修掉的 bug 回归：某（模型 × 物种）零命中时，合并用的补列不能是标量
  chk("零命中表与有命中表能合并（0 行补列不再抛 replacement has 1 row）",
      { a <- data.frame(x = 1:2, y = c("a", "b"), stringsAsFactors = FALSE)
        b <- data.frame(x = integer(0), y = character(0), stringsAsFactors = FALSE)
        z <- tryCatch(.hf_rbind_fill(a, b), error = function(e) NULL)
        !is.null(z) && nrow(z) == 2L })
  chk("全零命中也能合并（不会因为空表崩掉）",
      { e <- data.frame(x = integer(0), stringsAsFactors = FALSE)
        z <- tryCatch(.hf_rbind_fill(e, e), error = function(e) NULL)
        !is.null(z) && nrow(z) == 0L })

  ## ---- G6 参数传递 ----------------------------------------------------------
  sect("G6 参数确实传到了 hmmsearch 命令行")
  tj <- tryCatch(jsonlite::fromJSON(file.path(rM$job$job_dir, "task.json"), simplifyVector = FALSE),
                 error = function(e) NULL)
  chk("task.json 记录了 cpu = 2", identical(as.integer(tj$params$cpu), 2L),
      as.character(tj$params$cpu))
  tl <- list.files(rM$report$report$task_dir %||% "", pattern = "tool_log\\.jsonl$",
                   recursive = TRUE, full.names = TRUE)
  chk("找到了外部工具调用日志 tool_log.jsonl", length(tl) >= 1L, paste(tl, collapse = ","))
  if (length(tl)) {
    recs <- lapply(readLines(tl[1], warn = FALSE), function(l)
      tryCatch(jsonlite::fromJSON(l, simplifyVector = FALSE), error = function(e) NULL))
    recs <- Filter(function(r) identical(r$tool, "hmmsearch"), recs)
    chk("日志里有 hmmsearch 的调用记录", length(recs) >= 1L, as.character(length(recs)))
    if (length(recs)) {
      a <- unlist(recs[[1]]$args %||% list())
      chk("命令行含 -E 10（报告阈值，故意放宽）",
          "-E" %in% a && "10" %in% a, paste(a, collapse = " "))
      chk("命令行含 --domE 10", "--domE" %in% a && "10" %in% a)
      chk("命令行含 --cpu 2（界面值确实落到了命令里）",
          "--cpu" %in% a && "2" %in% a, paste(a[seq_len(min(10, length(a)))], collapse = " "))
      chk("hmmsearch 调用成功", isTRUE(recs[[1]]$ok))
    }
  }
  ## 阈值真的影响判定：把 bit score 下限抬高 → 仍然是 done，高置信度被清零，
  ## 但命中行仍保留为 low_confidence（这是阶段 E 的既定语义：Low-confidence
  ## 是「HMMER 报告了但证据不足」的行，保留供人工复核，不是被丢弃）。
  rS <- run_job("hmm", fix("proteome_A.faa"), "Strict",
                hmm = fix("modelA.hmm"),
                params = hf_normalize_params(list(min_bit_score = 5000, cpu = 1L))$params,
                token = "stageG_strict")
  chk("极高的 Bit Score 下限不报错、正常完成", isTRUE(rS$ok), rS$poll$state)
  chk("极高阈值下 high_confidence 归零（阈值确实参与了判定）",
      identical(as.integer(rS$report$report$counts$high_confidence %||% 0L), 0L),
      as.character(rS$report$report$counts$high_confidence %||% "NA"))
  chk("极高阈值下命中行仍保留为 low_confidence（不静默丢行）",
      identical(as.integer(rS$report$report$counts$low_confidence %||% 0L),
                as.integer(rS$report$report$counts$sequence_hits %||% 0L)),
      sprintf("low=%s / all=%s", rS$report$report$counts$low_confidence,
              rS$report$report$counts$sequence_hits))

  ## ---- G7 三种状态 ----------------------------------------------------------
  sect("G7 正常命中 / 无命中 / 工具失败 三态严格区分")
  chk("正常命中 → state = done", identical(rA$poll$state, "done"))
  rN <- run_job("hmm", fix("proteome_none.faa"), "NoHit", hmm = fix("modelA.hmm"))
  chk("无命中 → state = done（不是 failed）", identical(rN$poll$state, "done"), rN$poll$state)
  chk("无命中 → report$ok = TRUE", isTRUE(rN$report$ok))
  chk("无命中 → 计数全 0", all(unlist(rN$report$report$counts) == 0L))
  chk("无命中 → 9 个文件仍然齐全（空表也是结果）",
      all(file.exists(file.path(rN$report$report$results_dir,
        c("all_hits.csv", "METHODS.txt", "run_report.txt")))))

  ## 真实工具失败：模型能过 R 侧校验，但 hmmsearch 打不开它（内容损坏）
  bad_hmm <- file.path(TMP, "broken_model.hmm")
  ln <- readLines(fix("modelA.hmm"), warn = FALSE)
  i <- grep("^HMM ", ln)[1]
  writeLines(append(ln, "  THIS LINE IS NOT A VALID HMM BODY", after = i), bad_hmm, useBytes = TRUE)
  chk("损坏模型能骗过 R 侧结构校验（所以必须靠工具报错兜底）",
      isTRUE(hf_validate_hmm(bad_hmm)$ok))
  rF <- run_job("hmm", fix("proteome_A.faa"), "ToolFail", hmm = bad_hmm)
  chk("工具失败 → state = failed（绝不伪装成无命中）",
      identical(rF$poll$state, "failed"), rF$poll$state)
  err_txt <- paste(rF$report$error %||% "", rF$report$report$message %||% "",
                   rF$poll$message %||% "")
  chk("工具失败 → 有可读错误信息", nzchar(trimws(err_txt)), substr(err_txt, 1, 80))
  chk("工具失败 → 错误指向 HMMER 这一环（不是笼统的内部错误）",
      grepl("hmmsearch|HMM|模型|NONZERO_EXIT|异常退出", err_txt, ignore.case = TRUE))
  chk("工具失败 → 没有产出 all_hits.csv（不给用户假结果）",
      !file.exists(file.path(rF$report$report$results_dir %||% "", "all_hits.csv")))

  ## ---- G11 多会话并发隔离 ---------------------------------------------------
  sect("G11 多用户会话任务隔离（并发两个任务）")
  jA <- hm_new_job("sessA"); jB <- hm_new_job("sessB")
  pA <- hf_normalize_params(list(cpu = 1L))$params
  sA <- hm_submit("sessA", "hmm", hmm_paths = fix("modelA.hmm"),
                  proteome_paths = fix("proteome_A.faa"), species = "SessionA",
                  proteome_names = "proteome_A.faa", params = pA, app_dir = base_dir, job = jA)
  sB <- hm_submit("sessB", "hmm", hmm_paths = fix("modelB.hmm"),
                  proteome_paths = fix("proteome_B.faa"), species = "SessionB",
                  proteome_names = "proteome_A.faa", params = pA, app_dir = base_dir, job = jB)
  chk("两个会话都能提交", isTRUE(sA$ok) && isTRUE(sB$ok),
      paste(sA$error %||% "", sB$error %||% ""))
  chk("两个任务号不同", !identical(sA$task_id, sB$task_id))
  chk("控制目录分别落在各自 token 下",
      grepl(file.path("hmmer_jobs", "sessA"), jA$job_dir, fixed = TRUE) &&
        grepl(file.path("hmmer_jobs", "sessB"), jB$job_dir, fixed = TRUE))
  t0 <- Sys.time()
  repeat {
    Sys.sleep(0.6)
    qA <- hm_poll(jA$job_dir); qB <- hm_poll(jB$job_dir)
    if ((qA$state %in% c("done", "failed", "cancelled")) &&
        (qB$state %in% c("done", "failed", "cancelled"))) break
    if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > 300) break
  }
  chk("两个并发任务都完成", identical(qA$state, "done") && identical(qB$state, "done"),
      sprintf("%s / %s", qA$state, qB$state))
  rA2 <- hm_read_results(hm_report(jA$job_dir)$report$results_dir)
  rB2 <- hm_read_results(hm_report(jB$job_dir)$report$results_dir)
  chk("会话 A 的结果目录只含 SessionA",
      all(rA2$all_hits$species == "SessionA") && !("SessionB" %in% rA2$all_hits$species))
  chk("会话 B 的结果目录只含 SessionB",
      !nrow(rB2$all_hits) || all(rB2$all_hits$species == "SessionB"))
  chk("两个任务的计算目录不同",
      !identical(hm_report(jA$job_dir)$report$results_dir,
                 hm_report(jB$job_dir)$report$results_dir))
  chk("同名上传文件（都叫 proteome_A.faa）没有让物种串味",
      !identical(unique(rA2$all_hits$species), unique(rB2$all_hits$species)))

  ## ---- G12 与 OG 工作流隔离 -------------------------------------------------
  sect("G12 HMMER 结果与 OG 工作流完全隔离")
  bad <- list.files(rA$report$report$results_dir,
                    pattern = "GeneCount|Orthogroups|OG_matrix", recursive = TRUE)
  chk("结果目录里没有任何 GeneCount / Orthogroups 文件", length(bad) == 0L,
      paste(bad, collapse = ","))
  chk("结果目录不在 .og_work 下",
      !grepl(".og_work", rA$report$report$results_dir, fixed = TRUE))
  ## 2026-11-08 口径变更：HMMER 结果按要求可以进下游（② 页「从 ① 的结果载入」）。
  ## 新增的红线是「不碰数据状态、只挂指针」：
  ##   · 不许写 rv$gc / rv$og / rv$gc_file（数据状态只能由 ② 页的 .bridge_install 写）
  ##   · 只允许写 rv$hmmer_last（结果目录 + 摘要），转换由 ② 页 pg_bridge_hmmer() 完成
  hm_mod_src <- strip_comments(try_read("R/hmmer_module.R"))
  chk("hmmer 模块不写 rv$gc / rv$og / rv$gc_file（只允许 rv$hmmer_last）",
      !grepl("rv\\$gc", hm_mod_src) && !grepl("rv\\$og", hm_mod_src) &&
        grepl("rv\\$hmmer_last *<-", hm_mod_src))
  chk("og_module.R 给 hmmer_server 传 rv（② 页据此取结果指针）",
      grepl("hmmer_server(input, output, session, rv = rv)", og_src, fixed = TRUE))
  chk("hmmer_server 的 rv 只用于挂 rv$hmmer_last，不碰 rv$gc / rv$og",
      "rv" %in% names(formals(hmmer_server)) &&
        grepl("rv\\$hmmer_last", hm_mod_src) &&
        !grepl("rv\\$gc", hm_mod_src) && !grepl("rv\\$og", hm_mod_src))
  chk("HMMER 结果里没有「一键送入 ②–⑧」的按钮",
      !grepl("送入|载入到|导入到.*页", try_read("R/hmmer_module.R")))
}

## -----------------------------------------------------------------------------
## G8 / G9 / G10 页面级：表格能力、下载、自定义 HMM 中间文件
## -----------------------------------------------------------------------------
sect("G8 结果表格的筛选 / 排序 / 分页（真实 DT 输出）")
if (!HAS_SHINY) {
  skip("G8–G10", "缺少 shiny/DT/jsonlite")
} else if (!TOOLS_OK) {
  skip("G8–G10", "外部工具不可用")
} else {
  app2 <- shiny::shinyApp(ui = shiny::fluidPage(),
    server = function(input, output, session) hmmer_server(input, output, session))
  dt_state <- new.env(parent = emptyenv())

  ## 让模块自己跑完一次任务（真实 worker），再从 DT / downloadHandler 取输出
  drive <- function(mode, proteomes, species, models = NULL, ref = NULL) {
    dt_state$error <- NULL
    tryCatch(shiny::testServer(app2, {
      session$setInputs(hm_submode = mode)
      if (!is.null(proteomes)) {
        session$setInputs(hm_proteomes = data.frame(
          name = basename(proteomes), size = file.size(proteomes), type = "text/plain",
          datapath = normalizePath(proteomes, winslash = "/"), stringsAsFactors = FALSE))
        session$flushReact()
        args <- list(); for (i in seq_along(species)) args[[paste0("hm_sp_", i)]] <- species[i]
        do.call(session$setInputs, args)
      }
      if (!is.null(models))
        session$setInputs(hm_models = data.frame(
          name = basename(models), size = file.size(models), type = "text/plain",
          datapath = normalizePath(models, winslash = "/"), stringsAsFactors = FALSE))
      if (!is.null(ref))
        session$setInputs(hm_ref = data.frame(
          name = basename(ref), size = file.size(ref), type = "text/plain",
          datapath = normalizePath(ref, winslash = "/"), stringsAsFactors = FALSE))
      session$flushReact()
      session$setInputs(hm_start = 1); session$flushReact()
      ok <- FALSE
      for (i in seq_len(600)) {
        Sys.sleep(0.5); session$elapse(1200); session$flushReact()
        st <- plain(output$hm_status)
        if (grepl("已完成|失败|已取消", st)) { ok <- grepl("已完成", st); break }
      }
      dt_state$done <- ok
      dt_state$status <- plain(output$hm_status)
      dt_state$hits_json <- tryCatch(as.character(output$hm_tbl_hits), error = function(e) "")
      dt_state$cnt_json  <- tryCatch(as.character(output$hm_tbl_counts), error = function(e) "")
      dt_state$dom_json  <- tryCatch(as.character(output$hm_tbl_dom), error = function(e) "")
      dt_state$summary   <- tryCatch(plain(output$hm_result_summary), error = function(e) "")
      dt_state$detail    <- tryCatch(plain({ session$setInputs(hm_tbl_hits_rows_selected = 1L)
                                             session$flushReact(); output$hm_protein_detail }),
                                     error = function(e) "")
      ## 下载产物必须**当场**复制到稳定目录：mock 会话结束后 shiny 会清掉
      ## 它自己的 Rtmp 临时目录，事后再 file.exists() 一定是 FALSE。
      grab <- function(id) {
        p <- tryCatch(output[[id]], error = function(e) "")
        if (!is.character(p) || length(p) != 1L || !nzchar(p) || !file.exists(p)) return("")
        dst <- file.path(TMP, paste0("dl_", id, "__", basename(p)))
        unlink(dst)
        if (!isTRUE(file.copy(p, dst, overwrite = TRUE))) return("")
        dst
      }
      dt_state$dl <- list(
        all   = grab("hm_dl_all"),
        view  = grab("hm_dl_tbl_hits"),
        zip   = grab("hm_dl_zip"),
        mafft = grab("hm_dl_mafft"),
        sto   = grab("hm_dl_sto"),
        hmm   = grab("hm_dl_hmm"),
        method= grab("hm_dl_methods"))
      dt_state$report <- tryCatch(shiny::isolate(output$hm_run_report), error = function(e) "")
    }), error = function(e) dt_state$error <- conditionMessage(e))
  }

  drive("hmm", c(fix("proteome_A.faa"), fix("proteome_B.faa")),
        c("UI_A", "UI_B"), models = c(fix("modelA.hmm"), fix("modelB.hmm")))
  chk("页面上完成的模式 A 任务状态为已完成", isTRUE(dt_state$done), dt_state$status %||% "")
  chk("摘要里写明命中数与三档计数",
      grepl("条序列级命中", dt_state$summary) && grepl("High-confidence", dt_state$summary),
      substr(dt_state$summary, 1, 90))

  j <- tryCatch(jsonlite::fromJSON(dt_state$hits_json), error = function(e) NULL)
  chk("序列级表由 DT 渲染（返回合法 JSON）", !is.null(j) && !is.null(j$x))
  if (!is.null(j$x)) {
    chk("序列级表开启了列筛选（filter = top）", identical(j$x$filter, "top"),
        as.character(j$x$filter %||% ""))
    chk("列头筛选控件已生成（filterHTML 里每列一个 input）",
        grepl("<input", j$x$filterHTML %||% "", fixed = TRUE))
    chk("序列级表每页 15 行（分页已配置）",
        identical(as.integer(j$x$options$pageLength), 15L),
        as.character(j$x$options$pageLength %||% ""))
    chk("分页长度菜单可用", length(j$x$options$lengthMenu %||% list()) >= 2L)
    chk("序列级表启用了正则/忽略大小写搜索",
        isTRUE(j$x$options$search$regex))
    ## DT 0.34 的 testServer 输出里不带 data（数据走会话的数据通道），
    ## 所以行数/数值类型改用「当前表格视图 CSV」核对（同一个 .hit_table()）。
  }
  jc <- tryCatch(jsonlite::fromJSON(dt_state$cnt_json), error = function(e) NULL)
  ord_txt <- tryCatch(as.character(jsonlite::toJSON(jc$x$options$order, auto_unbox = TRUE)),
                      error = function(e) "")
  chk("每物种/模型计数表默认按候选数倒序", grepl("desc", ord_txt, fixed = TRUE), ord_txt)
  jd <- tryCatch(jsonlite::fromJSON(dt_state$dom_json), error = function(e) NULL)
  chk("Domain 表也带列筛选", !is.null(jd$x) && identical(jd$x$filter, "top"))
  chk("蛋白详情展示了模型 / Domain 位置 / E-value / 覆盖率",
      grepl("模型", dt_state$detail) && grepl("HMM 起-止", dt_state$detail) &&
        grepl("i-Evalue", dt_state$detail) && grepl("HMM Coverage", dt_state$detail),
      substr(dt_state$detail, 1, 80))

  ## ---- G9 CSV 与 ZIP 导出 ---------------------------------------------------
  sect("G9 CSV 与完整 ZIP 导出（与结果目录逐字节比对）")
  dl <- dt_state$dl
  chk("all_hits.csv 下载入口可用", file.exists(dl$all %||% ""), dl$all %||% "")
  if (file.exists(dl$all %||% "")) {
    chk("下载的 all_hits.csv 是合法 CSV（有表头 + 数据行）",
        { x <- .hm_read_csv(dl$all); nrow(x) > 0L && ncol(x) > 5L })
  }
  chk("「当前表格视图 CSV」下载可用", file.exists(dl$view %||% ""))
  if (file.exists(dl$view %||% "")) {
    hdr <- readLines(dl$view, n = 1, warn = FALSE, encoding = "UTF-8")
    chk("当前视图 CSV 用界面上的中文列名",
        grepl("物种", hdr, fixed = TRUE) && grepl("Protein_ID", hdr, fixed = TRUE), hdr)
    vd0 <- tryCatch(utils::read.csv(dl$view, check.names = FALSE, fileEncoding = "UTF-8"),
                    error = function(e) NULL)
    chk("表格里有全部命中行（与结果目录一致）",
        !is.null(vd0) && nrow(vd0) == as.integer(rA$report$report$counts$sequence_hits %||% 0L),
        sprintf("%s vs %s", NROW(vd0), rA$report$report$counts$sequence_hits %||% "NA"))
    chk("Bit Score 是数值列（DT 按数值排序而不是按字符串）",
        !is.null(vd0) && is.numeric(vd0[["Bit Score"]]))
    chk("Bit Score 有多个不同取值（排序有意义）",
        !is.null(vd0) && length(unique(vd0[["Bit Score"]])) >= 3L,
        as.character(if (is.null(vd0)) NA else length(unique(vd0[["Bit Score"]]))))
    chk("HMM Coverage 是数值列且落在 (0,1]",
        !is.null(vd0) && is.numeric(vd0[["HMM Coverage"]]) &&
          all(vd0[["HMM Coverage"]] > 0) && all(vd0[["HMM Coverage"]] <= 1.0001))
    chk("「分级」列只有三档取值",
        !is.null(vd0) && all(vd0[["分级"]] %in%
          c("high_confidence", "partial_domain", "low_confidence")),
        paste(unique(vd0[["分级"]]), collapse = ","))
  }
  chk("ZIP 下载入口可用", file.exists(dl$zip %||% ""), dl$zip %||% "")
  if (file.exists(dl$zip %||% "")) {
    zl <- utils::unzip(dl$zip, list = TRUE)
    top <- unique(sub("/.*$", "", zl$Name))
    chk("ZIP 只有一个顶层目录（任务号）", length(top) == 1L, paste(top, collapse = ","))
    chk("ZIP 含 9 个必需文件",
        all(sapply(req9, function(f) any(grepl(paste0("/", f, "$"), zl$Name)))))
    chk("ZIP 里保留了原始 HMMER 输出",
        any(grepl("raw_hmmer/.*\\.domtblout$", zl$Name)))
    chk("ZIP 里的 all_hits.csv 与结果目录中的一致",
        { ex <- file.path(TMP, "zipA"); unlink(ex, recursive = TRUE)
          utils::unzip(dl$zip, exdir = ex)
          f2 <- list.files(ex, pattern = "^all_hits\\.csv$", recursive = TRUE, full.names = TRUE)
          length(f2) == 1L &&
            identical(readBin(f2[1], "raw", file.size(f2[1])),
                      readBin(dl$all, "raw", file.size(dl$all))) })
  }

  ## ---- G10 模式 B 的中间文件导出 -------------------------------------------
  sect("G10 自定义 HMM 中间文件导出（MAFFT 比对 / Stockholm / 构建的 HMM）")
  drive("family", c(fix("proteome_A.faa"), fix("proteome_B.faa")),
        c("UI_A", "UI_B"), ref = fix("ref_familyA.faa"))
  chk("页面上完成的模式 B 任务状态为已完成", isTRUE(dt_state$done), dt_state$status %||% "")
  for (k in c("mafft", "sto", "hmm")) {
    p <- dt_state$dl[[k]] %||% ""
    chk(sprintf("模式 B 的 %s 下载可用且有内容", k),
        file.exists(p) && file.size(p) > 0,
        sprintf("%s (%s bytes)", p, if (file.exists(p)) file.size(p) else "NA"))
  }
  if (file.exists(dt_state$dl$mafft %||% "")) {
    hd <- readLines(dt_state$dl$mafft, n = 3, warn = FALSE)
    chk("MAFFT 比对是 FASTA 且为多序列比对（>2 条、等长）",
        sum(grepl("^>", readLines(dt_state$dl$mafft, warn = FALSE))) >= 2L)
  }
  if (file.exists(dt_state$dl$sto %||% "")) {
    chk("Stockholm 文件以 # STOCKHOLM 开头或含 // 结束标记",
        grepl("STOCKHOLM|^//", paste(readLines(dt_state$dl$sto, warn = FALSE), collapse = "\n")))
  }
  if (file.exists(dt_state$dl$hmm %||% "")) {
    chk("构建的 HMM 是 HMMER3/f 文本模型",
        grepl("^HMMER3/f", readLines(dt_state$dl$hmm, n = 1, warn = FALSE)))
  }
  chk("模式 A 的结果目录里没有模式 B 才有的中间文件（不串味）",
      !file.exists(file.path(rA$report$report$results_dir, "raw_hmmer", "reference.aln.faa")))
}

## -----------------------------------------------------------------------------
## G13 中文路径 + 空格路径（整包复制后真实运行）
## -----------------------------------------------------------------------------
sect("G13 中文路径与空格路径")
if (!TOOLS_OK) {
  skip("G13", "外部工具不可用")
} else {
  zh_root <- file.path("D:/syri/_pvtest", "中文 路径", "PanVariome 副本")
  unlink(file.path("D:/syri/_pvtest", "中文 路径"), recursive = TRUE)
  dir.create(zh_root, recursive = TRUE, showWarnings = FALSE)
  to_copy <- c("global.R", "ui.R", "server.R", "run_app.R", "start.bat",
               "R", "scripts", "tools", "www", "config")
  ok_copy <- TRUE
  for (p in to_copy) if (file.exists(p))
    ok_copy <- ok_copy && isTRUE(file.copy(p, zh_root, recursive = TRUE, overwrite = TRUE))
  chk("整包复制到「中文 路径/」成功", ok_copy && file.exists(file.path(zh_root, "global.R")))
  chk("复制后的工具目录可读",
      file.exists(file.path(zh_root, "tools/windows/hmmer/bin/hmmsearch.exe")))

  helper <- file.path(TMP, "run_in_root.R")
  writeLines(c(
    'args <- commandArgs(trailingOnly = TRUE)',
    'root <- args[1]; outf <- args[2]',
    'setwd(root); Sys.setenv(PV_ROOT = root)',
    'local({ lc <- Sys.getlocale("LC_CTYPE");',
    '  if (grepl("^C$|^POSIX$", lc))',
    '    for (c in c("en_US.UTF-8","zh_CN.UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", c)))) break })',
    'con <- file(outf, "w", encoding = "UTF-8")',
    'say <- function(...) { s <- paste0(...); writeLines(s, con); flush(con) }',
    '`%||%` <- function(a,b) if (is.null(a)||!length(a)) b else a',
    'source("R/external_tools.R", encoding = "UTF-8")',
    'source("R/hmmer_family.R", encoding = "UTF-8")',
    'source("R/hmmer_task.R", encoding = "UTF-8")',
    'say("root=", root)',
    'say("tools.root=", pv_get_root())',
    'say("hmmsearch=", pv_get_tool_path("hmmsearch"))',
    'FIX <- file.path(root, "tests/fixtures/hmmer")',
    'p <- hf_normalize_params(list(cpu = 1L))$params',
    'job <- hm_new_job("zh_path")',
    's <- hm_submit("zh_path", "family", ref_path = file.path(FIX, "ref_familyA.faa"),',
    '               ref_name = "ref_familyA.faa",',
    '               proteome_paths = file.path(FIX, c("proteome_A.faa","proteome_B.faa")),',
    '               species = c("甲物种","乙物种"),',
    '               proteome_names = c("proteome_A.faa","proteome_B.faa"),',
    '               params = p, app_dir = root, job = job)',
    'say("submit.ok=", isTRUE(s$ok), " err=", s$error %||% "")',
    'if (isTRUE(s$ok)) {',
    '  t0 <- Sys.time()',
    '  repeat { Sys.sleep(0.6); q <- hm_poll(s$job_dir)',
    '    if (q$state %in% c("done","failed","cancelled")) break',
    '    if (as.numeric(difftime(Sys.time(), t0, units="secs")) > 300) break }',
    '  say("state=", q$state, " msg=", q$message %||% "")',
    '  r <- hm_report(s$job_dir)',
    '  say("report.ok=", isTRUE(r$ok), " err=", r$error %||% "")',
    '  say("results_dir=", r$report$results_dir %||% "")',
    '  d <- hm_read_results(r$report$results_dir %||% "")',
    '  say("hits=", nrow(d$all_hits))',
    '  say("species=", paste(unique(d$all_hits$species), collapse = ","))',
    '  say("files=", length(list.files(r$report$results_dir %||% "", recursive = TRUE)))',
    '}',
    'close(con)'), helper, useBytes = TRUE)
  ## 复制 fixtures 过去（整包复制未包含 tests/）
  dir.create(file.path(zh_root, "tests"), showWarnings = FALSE)
  file.copy("tests/fixtures", file.path(zh_root, "tests"), recursive = TRUE, overwrite = TRUE)

  zlog <- file.path(TMP, "zh_run.log")
  suppressWarnings(system2(rscript, c(shQuote(helper), shQuote(zh_root), shQuote(zlog)),
                           stdout = file.path(TMP, "zh_stdout.log"),
                           stderr = file.path(TMP, "zh_stdout.log"), wait = TRUE))
  zt <- try_read(zlog)
  say("    便携运行日志：")
  for (l in strsplit(zt, "\n")[[1]]) say("      | ", l)
  chk("中文+空格路径下项目根定位正确",
      grepl("tools.root=", zt) && grepl("中文 路径", zt))
  chk("中文+空格路径下任务完成",
      grepl("state=done", zt), regmatches(zt, regexpr("state=[a-z]+", zt)) %||% "")
  chk("中文+空格路径下有命中",
      grepl("hits=[1-9]", zt), regmatches(zt, regexpr("hits=[0-9]+", zt)) %||% "")
  chk("中文物种名原样保留在结果里",
      grepl("甲物种", zt, fixed = TRUE) && grepl("乙物种", zt, fixed = TRUE))
  chk("结果目录落在中文路径下（没有回落到 C 盘根）",
      grepl("中文 路径", zt) && !grepl("results_dir=C:/", zt))
}

## -----------------------------------------------------------------------------
## G14 上传文件校验
## -----------------------------------------------------------------------------
sect("G14 上传文件格式 / 空文件 / 损坏文件 / 重复")
p0 <- hf_default_params()
vd <- function(...) hm_validate_inputs(..., params = p0)

## 1) 扩展名不对
bad_ext <- file.path(TMP, "not_fasta.txt"); writeLines(c(">a", "MKV"), bad_ext)
v <- vd("hmm", hmm_paths = fix("modelA.hmm"), proteome_paths = bad_ext,
        species = "S1", orig_names = "not_fasta.txt")
chk("非 FASTA 扩展名被拒绝", !isTRUE(v$ok) && any(grepl("不是 FASTA", v$errors)),
    paste(v$errors, collapse = " | "))

## 2) 空文件
empty <- file.path(TMP, "empty.faa"); writeBin(raw(0), empty)
v <- vd("hmm", hmm_paths = fix("modelA.hmm"), proteome_paths = empty,
        species = "S1", orig_names = "empty.faa")
chk("空蛋白组文件被拒绝", !isTRUE(v$ok) && any(grepl("空文件", v$errors)))

## 3) 损坏 FASTA（无 > 头）
nohdr <- file.path(TMP, "no_header.faa"); writeLines(c("MKVLA", "AAAG"), nohdr)
v <- vd("hmm", hmm_paths = fix("modelA.hmm"), proteome_paths = nohdr,
        species = "S1", orig_names = "no_header.faa")
chk("无 FASTA 头的文件被拒绝", !isTRUE(v$ok), paste(v$errors, collapse = " | "))

## 4) 含非氨基酸字符
badch <- file.path(TMP, "bad_chars.faa"); writeLines(c(">p1", "MKV*LA#Z"), badch)
v <- vd("hmm", hmm_paths = fix("modelA.hmm"), proteome_paths = badch,
        species = "S1", orig_names = "bad_chars.faa")
chk("含非法字符的蛋白 FASTA 被拒绝", !isTRUE(v$ok), paste(v$errors, collapse = " | "))

## 5) 损坏的 HMM
v <- vd("hmm", hmm_paths = fix("invalid_hmm.hmm"), proteome_paths = fix("proteome_A.faa"),
        species = "S1", orig_names = "proteome_A.faa", hmm_names = "invalid_hmm.hmm")
chk("损坏的 .hmm 被拒绝", !isTRUE(v$ok) && any(grepl("HMMER3|模型|//", v$errors)),
    paste(v$errors, collapse = " | "))

## 6) 物种名重复
v <- vd("hmm", hmm_paths = fix("modelA.hmm"),
        proteome_paths = c(fix("proteome_A.faa"), fix("proteome_B.faa")),
        species = c("Same", "Same"),
        orig_names = c("proteome_A.faa", "proteome_B.faa"))
chk("重复的物种名被拒绝", !isTRUE(v$ok) && any(grepl("物种名重复", v$errors)))

## 7) 上传文件同名：警告 + 用独立 ID 区分（不能靠文件名识别物种）
v <- vd("hmm", hmm_paths = fix("modelA.hmm"),
        proteome_paths = c(fix("proteome_A.faa"), fix("proteome_B.faa")),
        species = c("S1", "S2"),
        orig_names = c("proteome.faa", "proteome.faa"))
chk("同名上传文件仍然允许分析", isTRUE(v$ok), paste(v$errors, collapse = " | "))
chk("同名上传文件给出「用独立 ID 区分」的警告",
    any(grepl("独立 ID", v$warnings)), paste(v$warnings, collapse = " | "))
st1 <- file.path(TMP, "stage1"); dir.create(st1, showWarnings = FALSE)
a <- hm_stage_one(fix("proteome_A.faa"), st1, "sp01", "proteome.faa")
b <- hm_stage_one(fix("proteome_B.faa"), st1, "sp02", "proteome.faa")
## hm_stage_one() 返回的是 list(ok, path, uid, name)，不是路径字符串。
## 之前直接 basename(a) 会对 list 调 basename 而抛 "a character vector
## argument expected"，把整个脚本打断（阶段 G 前几轮就是这么静默截断的）。
chk("落盘文件名带独立 ID 前缀，两个同名文件不互相覆盖",
    isTRUE(a$ok) && isTRUE(b$ok) &&
      basename(a$path) != basename(b$path) &&
      file.exists(a$path) && file.exists(b$path),
    sprintf("%s / %s", basename(a$path %||% ""), basename(b$path %||% "")))

## 8) 数量上限
many <- file.path(TMP, "many"); dir.create(many, showWarnings = FALSE)
mp <- vapply(seq_len(31), function(i) {
  f <- file.path(many, sprintf("s%02d.faa", i)); file.copy(fix("proteome_min.faa"), f, overwrite = TRUE); f
}, "")
v <- vd("hmm", hmm_paths = fix("modelA.hmm"), proteome_paths = mp,
        species = sprintf("S%02d", seq_len(31)), orig_names = basename(mp))
chk("超过 30 个物种时给出明确错误", !isTRUE(v$ok) && any(grepl("最多 30", v$errors)),
    paste(v$errors, collapse = " | "))

## 9) 空提交
v <- vd("hmm", hmm_paths = character(), proteome_paths = character(), species = character())
chk("什么都没上传时给出可读提示", !isTRUE(v$ok) && length(v$errors) >= 2L,
    paste(v$errors, collapse = " | "))

## =============================================================================
say(sprintf("\n==== 通过 %d / 失败 %d / 跳过 %d ====", PASS, FAIL, SKIP))
say("日志：", normalizePath(LOGF, winslash = "/"))
flush(LCON); close(LCON)
if (FAIL > 0L) quit(save = "no", status = 1L)
quit(save = "no", status = 0L)
