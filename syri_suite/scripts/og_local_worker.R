## =============================================================================
##  og_local_worker.R  --  本机同源推断的后台进程
##
##  为什么要单开一个进程：DIAMOND 跑起来是分钟级到小时级的活，直接在 Shiny 的
##  事件循环里跑会把整个界面卡死（连进度条都刷不出来）。主进程只做三件事：
##  起进程、轮询 status.json、完成后接管结果目录。
##
##  用法（由 R/og_local.R 的 og_local_submit() 调用）：
##    Rscript scripts/og_local_worker.R <job_dir>
##
##  job_dir 里：
##    task.json    输入（app_dir / paths / species / out_dir / threads / eval / method）
##    status.json  进度（本脚本写：state, phase, progress, message, updated_at）
##    report.json  结果（本脚本写：ok, report, error）
##    cancel       出现这个文件就尽快停（主进程点「取消」时创建）
##    worker.log   标准输出/错误（由主进程重定向）
##
##  ---- 两个踩过的坑（别退回去）------------------------------------------------
##  ① 库路径：本脚本是裸 Rscript 起的，不像 run_app.R 有 LOCALAPPDATA 兜底。
##     主进程若从精简环境启动（Git Bash 的 LOCALAPPDATA 为空就是），.libPaths()
##     只剩系统库，jsonlite 都看不见，读任务直接失败。所以这里自己补一次库路径，
##     主进程还会额外用 R_LIBS 把它的库路径传下来。
##  ② 报错要落盘：任何在读任务阶段就挂掉的情况，都必须自己写 status.json=failed，
##     否则主进程看到的一直是「排队」，界面上什么都不显示。
## =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("需要 job_dir 参数")
job_dir <- normalizePath(args[1], mustWork = TRUE)

## ---- 库路径兜底 -------------------------------------------------------------
## 顺序：R_LIBS（主进程传下来的）→ LOCALAPPDATA/用户库 → USERPROFILE 兜底。
local({
  cand <- character(0)
  rl <- Sys.getenv("R_LIBS")
  if (nzchar(rl)) cand <- c(cand, strsplit(rl, .Platform$path.sep, fixed = TRUE)[[1]])

  base <- Sys.getenv("LOCALAPPDATA")
  if (!nzchar(base)) {
    up <- Sys.getenv("USERPROFILE")
    if (nzchar(up)) base <- file.path(up, "AppData", "Local")
  }
  if (nzchar(base)) {
    ver <- paste0(R.version$major, ".", strsplit(R.version$minor, "\\.")[[1]][1])
    cand <- c(cand, file.path(base, "R", "win-library", ver))
  }
  cand <- unique(cand[nzchar(cand) & dir.exists(cand)])
  add <- setdiff(cand, .libPaths())
  if (length(add)) .libPaths(c(add, .libPaths()))
})

## ---- 写 JSON（不依赖 jsonlite）----------------------------------------------
## 读任务失败时 jsonlite 往往正好不可用，这条路径必须能自己把状态写出去。
js_str <- function(x) {
  x <- as.character(x)
  x <- gsub("\\", "\\\\", x, fixed = TRUE)
  x <- gsub("\"", "\\\"", x, fixed = TRUE)
  x <- gsub("\n", "\\n", x, fixed = TRUE)
  x <- gsub("\r", "\\r", x, fixed = TRUE)
  x <- gsub("\t", "\\t", x, fixed = TRUE)
  paste0("\"", x, "\"")
}

write_json_soft <- function(x, path) {
  tmp <- paste0(path, ".tmp")
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    ok <- tryCatch({
      jsonlite::write_json(x, tmp, auto_unbox = TRUE, null = "null")
      TRUE
    }, error = function(e) FALSE)
    if (ok) { file.rename(tmp, path); return(invisible(TRUE)) }
  }
  parts <- vapply(names(x), function(k) {
    v <- x[[k]]
    if (is.null(v)) return(paste0(js_str(k), ":null"))
    if (length(v) == 1 && is.atomic(v) && is.na(v)) return(paste0(js_str(k), ":null"))
    if (is.numeric(v)) return(paste0(js_str(k), ":", format(v, scientific = FALSE)))
    paste0(js_str(k), ":", js_str(paste(as.character(v), collapse = ",")))
  }, character(1))
  writeLines(paste0("{", paste(parts, collapse = ","), "}"), tmp, useBytes = TRUE)
  file.rename(tmp, path)
  invisible(TRUE)
}

write_status <- function(state, phase = "", progress = 0, message = "") {
  ## 用 temp + rename，避免主进程读到半截 JSON
  write_json_soft(
    list(state = state, phase = phase, progress = progress, message = message,
         updated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S")),
    file.path(job_dir, "status.json"))
}

write_report <- function(ok, report = NULL, error = "") {
  write_json_soft(list(ok = isTRUE(ok), report = report, error = error),
                  file.path(job_dir, "report.json"))
}

## ---- 读任务（失败要说清楚，并且落盘）----------------------------------------
read_task <- function(p) {
  if (!file.exists(p)) stop("任务文件不存在：", p)
  if (!requireNamespace("jsonlite", quietly = TRUE))
    stop("后台进程看不到 jsonlite 包。库路径：", paste(.libPaths(), collapse = " ; "))
  out <- tryCatch(jsonlite::fromJSON(p, simplifyVector = FALSE),
                  error = function(e) stop("任务文件无法解析：", conditionMessage(e)))
  if (is.null(out) || is.null(out$app_dir)) stop("任务文件内容不完整：", p)
  out
}

fail_early <- function(msg) {
  msg <- as.character(msg)
  write_status("failed", "失败", 0, msg)
  write_report(FALSE, NULL, msg)
  cat("失败：", msg, "\n")
  quit(save = "no", status = 1L)
}

task <- tryCatch(read_task(file.path(job_dir, "task.json")),
                 error = function(e) e)
if (inherits(task, "error")) fail_early(conditionMessage(task))

## ---- 每个任务一个独立工作目录（关键）----------------------------------------
## orthologr::diamond() 里 set_blast(makedb = TRUE) 发生在
##   setwd(file.path(tempdir(), "_blast_db")) 之前，它以【相对路径】
##   -d diamonddb_<subject>.dmnd 调用 diamond makedb，写的是**当前工作目录**。
## 裸 Rscript worker 继承主 Shiny 进程的 cwd；两个任务并发时（双击「开始计算」
## 或两个浏览器会话）会同时写同一个 .dmnd，Windows 直接报
##   "Error opening file diamonddb_g001.faa_protein.fasta.dmnd. Permission denied"
## （2026-11-06 实机：6 个基因组全部失败）。tempdir()/_blast_db 只管后面的
## blastp 搜索，管不到 makedb。这里切到 job_dir/wd，让 makedb 落在本任务专属
## 目录；task.json 里 app_dir / paths / out_dir / ref_path 全是绝对路径，
## source 与读写都不受 setwd 影响。
wd_dir <- file.path(job_dir, "wd")
dir.create(wd_dir, recursive = TRUE, showWarnings = FALSE)
probe <- file.path(wd_dir, ".writable")
wd_ok <- tryCatch({
  writeLines("ok", probe, useBytes = TRUE)
  unlink(probe)
  TRUE
}, error = function(e) FALSE)
if (!isTRUE(wd_ok)) fail_early(paste0("后台任务工作目录不可写：", wd_dir))
## worker 换了 cwd，getwd()/bin 这条兜底候选会失效；用 app_dir 补一条绝对路径。
Sys.setenv(OG_APP_DIR = task$app_dir %||% "")
setwd(wd_dir)

cancel_file <- file.path(job_dir, "cancel")
is_cancelled <- function() file.exists(cancel_file)

## ---- 跑 ---------------------------------------------------------------------

write_status("running", "准备", 0, "载入引擎")

## source 也可能挂（包缺失、语法错误），同样要落盘
src <- tryCatch({
  source(file.path(task$app_dir, "R", "og_local.R"), encoding = "UTF-8")
  ## og_family.R 全是纯函数，两种模式都加载；family 模式缺它会在分派处才报错，
  ## 不如在这里一次性把「源文件缺失」变成可落盘的 early failure。
  source(file.path(task$app_dir, "R", "og_family.R"), encoding = "UTF-8")
  TRUE
}, error = function(e) e)
if (inherits(src, "error")) fail_early(paste0("载入引擎失败：", conditionMessage(src)))

## 两种模式共用同一组回调（进度 / 日志 / 取消），差别只在算什么、结果写到哪。
say_log <- function(txt) cat(format(Sys.time(), "%H:%M:%S"), txt, "\n")
say_progress <- function(f, total, phase, message) {
  write_status("running", phase, f, message)
}

res <- if (identical(task$mode %||% "all_vs_all", "family")) {
  tryCatch({
    og_family_compute(
      ref_path      = task$ref_path %||% "",
      genome_paths  = unlist(task$paths),
      genomes       = unlist(task$species),
      out_dir       = task$out_dir,
      params        = task$params %||% list(),
      log           = say_log,
      progress      = say_progress,
      cancel        = is_cancelled
    )
  }, error = function(e) list(ok = FALSE, error = conditionMessage(e)))
} else {
  tryCatch({
    og_local_compute(
      paths     = unlist(task$paths),
      species   = unlist(task$species),
      out_dir   = task$out_dir,
      threads   = as.integer(task$threads %||% 2L),
      eval      = task$eval %||% "1E-5",
      method    = task$method %||% "DIAMOND_RBH",
      log       = say_log,
      progress  = say_progress,
      cancel    = is_cancelled
    )
  }, error = function(e) list(ok = FALSE, error = conditionMessage(e)))
}

if (isTRUE(res$cancelled)) {
  write_status("cancelled", "已取消", 0, "用户取消")
  write_report(FALSE, NULL, "已取消")
} else if (isTRUE(res$ok)) {
  write_status("done", "完成", 1, "")
  write_report(TRUE, res$report, "")
  cat("完成：", res$results_dir, "\n")
} else {
  write_status("failed", "失败", 0, res$error %||% "")
  write_report(FALSE, NULL, res$error %||% "未知错误")
  cat("失败：", res$error %||% "", "\n")
}
