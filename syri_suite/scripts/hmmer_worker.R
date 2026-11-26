## =============================================================================
##  scripts/hmmer_worker.R  --  HMMER 基因家族鉴定的后台进程（阶段 F）
##
##  为什么单开进程：hmmsearch 是秒级到分钟级的活，直接在 Shiny 事件循环里跑
##  会把界面连同进度条一起卡死。主进程（R/hmmer_task.R）只做四件事：
##  写 task.json、起本进程、轮询 status.json、完成后读 report.json / results。
##
##  用法（由 hm_submit() 调用）：
##    Rscript scripts/hmmer_worker.R <job_dir>
##
##  job_dir 里：
##    task.json     输入（mode / 模型 / 参考 / 蛋白组 / 参数 / app_dir / task_id）
##    status.json   进度（本脚本写：state, phase, step, progress, message, updated_at）
##    report.json   结果（本脚本写：ok, report, error）
##    cancel        出现这个文件就尽快停（主进程点「取消」时创建）
##    worker.pid    本进程 PID（主进程取消超时后据此整棵进程树杀掉）
##    worker.log    stdout/stderr（由主进程重定向）
##
##  取消语义（阶段 E 已验证）：
##    这里把 cancel 文件包成 cancel_check 闭包交给 hf_run()，hf_run 再传给
##    pv_run_external(cancel_poll_ms=)，由父进程轮询并 taskkill /F /T 真实子进程树。
##    也就是说「取消」不是只停进度条，而是真的把 HMMER / MAFFT 进程杀掉。
##    process_killed 只在确实杀过进程时为 TRUE，会原样写进 report。
##
##  ---- 两个踩过的坑（别退回去）------------------------------------------------
##  ① 库路径：裸 Rscript 没有 run_app.R 的 LOCALAPPDATA 兜底，主进程会通过
##     R_LIBS 把实际在用的库路径传下来，拿不到时这里再兜一层。
##  ② 任何早期失败都必须自己把 status.json 写成 failed，否则界面永远停在「排队」。
## =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("需要 job_dir 参数")
job_dir <- normalizePath(args[1], mustWork = TRUE)

## ---- 日志由本进程自己写 -----------------------------------------------------
## 不能让主进程用 system2(wait = FALSE, stdout = <文件>) 重定向：Windows 上那样
## 父进程会一直持有该文件的句柄，直到整个 Shiny 应用退出。后果有两个：
##   ① 每提交一个任务就泄漏一个句柄（应用跑几天会攒几十个）；
##   ② 会话里想清掉任务控制目录时，worker.log 永远删不掉（Permission denied）。
## 所以改成本进程自己 sink 到 worker.log，退出时关闭；主进程只把子进程的
## stdout/stderr 丢到空设备。
.hm_log_path <- file.path(job_dir, "worker.log")
.hm_log_con <- tryCatch(file(.hm_log_path, open = "at", encoding = "UTF-8"),
                        error = function(e) NULL)
if (!is.null(.hm_log_con)) {
  try(sink(.hm_log_con, type = "output", append = TRUE), silent = TRUE)
  try(sink(.hm_log_con, type = "message", append = TRUE), silent = TRUE)
}

## ---- 库路径兜底 -------------------------------------------------------------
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

`%||%` <- function(a, b) if (is.null(a) || !length(a)) b else a

## ---- 写 JSON（jsonlite 不可用时也能落盘）------------------------------------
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
  tmp <- paste0(path, ".", Sys.getpid(), ".tmp")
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
    if (length(v) == 1L && is.atomic(v) && is.na(v)) return(paste0(js_str(k), ":null"))
    if (is.numeric(v)) return(paste0(js_str(k), ":", format(v, scientific = FALSE)))
    paste0(js_str(k), ":", js_str(paste(as.character(v), collapse = ",")))
  }, character(1))
  writeLines(paste0("{", paste(parts, collapse = ","), "}"), tmp, useBytes = TRUE)
  file.rename(tmp, path)
  invisible(TRUE)
}

write_status <- function(state, phase = "", step = "", progress = 0, message = "") {
  write_json_soft(
    list(state = state, phase = phase, step = step,
         progress = as.numeric(progress), message = message,
         updated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S")),
    file.path(job_dir, "status.json"))
}

write_report <- function(ok, report = NULL, error = "") {
  write_json_soft(list(ok = isTRUE(ok), report = report, error = error),
                  file.path(job_dir, "report.json"))
}

fail_early <- function(msg) {
  msg <- as.character(msg)
  write_status("failed", "失败", "", 0, msg)
  write_report(FALSE, NULL, msg)
  cat("失败：", msg, "\n")
  quit(save = "no", status = 1L)
}

## ---- 读任务 -----------------------------------------------------------------
read_task <- function(p) {
  if (!file.exists(p)) stop("任务文件不存在：", p)
  if (!requireNamespace("jsonlite", quietly = TRUE))
    stop("后台进程看不到 jsonlite 包。库路径：", paste(.libPaths(), collapse = " ; "))
  out <- tryCatch(jsonlite::fromJSON(p, simplifyVector = FALSE),
                  error = function(e) stop("任务文件无法解析：", conditionMessage(e)))
  if (is.null(out) || is.null(out$app_dir)) stop("任务文件内容不完整")
  out
}

task <- tryCatch(read_task(file.path(job_dir, "task.json")), error = function(e) e)
if (inherits(task, "error")) fail_early(conditionMessage(task))

writeLines(as.character(Sys.getpid()), file.path(job_dir, "worker.pid"), useBytes = TRUE)

cancel_file <- file.path(job_dir, "cancel")
is_cancelled <- function() file.exists(cancel_file)

## ---- 载入引擎 ---------------------------------------------------------------
## 必须 setwd 到 app_dir：pv_get_root() 会从 getwd() 向上找 global.R + R/，
## 而 job_dir 在系统临时目录里，上溯永远找不到项目根。
app_dir <- task$app_dir %||% getwd()
setwd(app_dir)
Sys.setenv(PV_ROOT = app_dir)

write_status("running", "准备", "validate", 0, "载入 HMMER 引擎")

src <- tryCatch({
  source(file.path(app_dir, "R", "external_tools.R"), encoding = "UTF-8")
  source(file.path(app_dir, "R", "hmmer_family.R"), encoding = "UTF-8")
  source(file.path(app_dir, "R", "hmmer_task.R"), encoding = "UTF-8")
  TRUE
}, error = function(e) e)
if (inherits(src, "error"))
  fail_early(paste0("载入引擎失败：", conditionMessage(src)))

## ---- 进度回调 ---------------------------------------------------------------
## hf_run() 的 progress(step, pct, message)，pct 为 0–100。
## 这里把原始阶段 key 归一到 hm_steps() 的 key，并给出中文步骤名。
say_progress <- function(step, pct, message) {
  ## hf_run() 在阶段结束时会再发一次 "<name>_done" 事件（表示该阶段完成）；
  ## 归一时先剥掉这个后缀，否则界面会显示成 export_done 这种原始 key。
  raw <- as.character(step)
  key <- tryCatch(hm_step_key(sub("_done$", "", raw)), error = function(e) NA_character_)
  lab <- ""
  if (!is.na(key)) {
    tb <- tryCatch(hm_steps(task$mode %||% "hmm"), error = function(e) NULL)
    if (!is.null(tb)) {
      ix <- match(key, tb$key)
      if (!is.na(ix)) lab <- tb$label[ix]
    }
  }
  if (!nzchar(lab)) lab <- as.character(step)
  ok <- abs(as.numeric(pct)) <= 1.0001
  pr <- if (isTRUE(ok)) as.numeric(pct) else as.numeric(pct) / 100
  write_status("running", lab, if (is.na(key)) as.character(step) else key,
               max(0, min(1, pr)), as.character(message %||% ""))
}

## ---- 跑 ---------------------------------------------------------------------
species <- unlist(task$species %||% list(), use.names = FALSE)
prot    <- unlist(task$proteomes %||% list(), use.names = FALSE)
if (length(species) != length(prot))
  fail_early("任务文件里物种名与蛋白组数量不一致")

proteomes <- stats::setNames(as.list(prot), as.character(species))

## JSON 把字符向量（mafft_extra_args）写成数组，读回来是 list；
## hf_normalize_params() 要求字符向量，这里还原。NULL 保持 NULL（可选参数）。
task_params <- local({
  p <- task$params %||% list()
  if (!is.list(p)) return(list())
  for (k in names(p)) {
    v <- p[[k]]
    if (is.list(v) && length(v) && !is.list(v[[1L]]))
      p[[k]] <- unlist(v, use.names = FALSE)
  }
  p
})

mode <- as.character(task$mode %||% "hmm")
hmm_files <- unlist(task$hmm_paths %||% list(), use.names = FALSE)
ref_path <- as.character(task$ref_path %||% "")

cat(sprintf("[%s] 开始：mode=%s 物种=%d 模型=%d task_id=%s\n",
            format(Sys.time(), "%H:%M:%S"), mode, length(proteomes),
            length(hmm_files), task$task_id %||% ""))

res <- tryCatch({
  hf_run(
    mode = mode,
    hmm_files = if (identical(mode, "hmm")) as.character(hmm_files) else character(0),
    reference_fasta = if (identical(mode, "family") && nzchar(ref_path)) ref_path else NULL,
    proteomes = proteomes,
    params = task_params,
    task_id = task$task_id %||% NULL,
    progress = say_progress,
    cleanup = TRUE,
    cancel_check = is_cancelled,
    root = app_dir
  )
}, error = function(e) {
  list(ok = FALSE, error = "WORKER_ERROR", message = conditionMessage(e),
       cancelled = FALSE, process_killed = FALSE, task_dir = "", results_dir = "")
})

## ---- 落盘 -------------------------------------------------------------------
counts <- res$counts %||% list()
report <- list(
  ok = isTRUE(res$ok),
  mode = mode,
  task_id = as.character(res$task_id %||% task$task_id %||% ""),
  task_dir = as.character(res$task_dir %||% ""),
  results_dir = as.character(res$results_dir %||% ""),
  counts = lapply(counts, function(x) as.integer(x %||% 0L)),
  warnings = as.list(as.character(res$warnings %||% character(0))),
  stages = lapply(res$stages %||% list(), function(s)
    list(ok = isTRUE(s$ok), error = as.character(s$error %||% ""),
         message = as.character(s$message %||% ""))),
  elapsed_sec = as.numeric(res$elapsed_sec %||% NA_real_),
  params = (res$params %||% task_params)[
    c("full_evalue", "dom_evalue", "min_hmm_coverage", "min_protein_coverage",
      "min_bit_score", "cpu", "partial_dom_evalue")],
  cancelled = isTRUE(res$cancelled),
  process_level_cancel = isTRUE(res$process_level_cancel),
  process_killed = isTRUE(res$process_killed),
  species = as.list(as.character(species)),
  species_labels = as.list(as.character(unlist(task$proteome_names %||% list(),
                                               use.names = FALSE))),
  model_labels = as.list(as.character(unlist(task$hmm_names %||% list(),
                                             use.names = FALSE))),
  error = as.character(res$error %||% ""),
  message = as.character(res$message %||% ""),
  finished_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S")
)

cnt <- report$counts
cat(sprintf("[%s] 结束：ok=%s error=%s 序列级=%s 导出=%s\n",
            format(Sys.time(), "%H:%M:%S"), report$ok,
            report$error, cnt$sequence_hits %||% 0L,
            if (nzchar(report$results_dir)) report$results_dir else "(无)"))

if (isTRUE(res$cancelled)) {
  write_status("cancelled", "已取消", "", as.numeric(res$progress %||% 0),
               if (isTRUE(res$process_killed)) "已终止后台进程" else "用户取消")
  write_report(FALSE, report, "已取消")
} else if (isTRUE(res$ok)) {
  ## 无命中是正常结果：state 仍是 done，只是计数为 0（UI 会显示「无命中」）
  write_status("done", "完成", "export", 1, "")
  write_report(TRUE, report, "")
} else {
  write_status("failed", "失败", "", as.numeric(res$progress %||% 0),
               as.character(res$message %||% res$error %||% "未知错误"))
  write_report(FALSE, report, as.character(res$message %||% res$error %||% "未知错误"))
}

## 关掉自己开的日志，再退出（先 sink 回来再 close，否则 close 会报连接忙）
if (!is.null(.hm_log_con)) {
  try(sink(type = "message"), silent = TRUE)
  try(sink(type = "output"), silent = TRUE)
  try(close(.hm_log_con), silent = TRUE)
}
quit(save = "no", status = if (isTRUE(res$ok)) 0L else 1L)
