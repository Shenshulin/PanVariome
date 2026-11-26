## =============================================================================
##  R/hmmer_task.R  --  HMMER 基因家族鉴定的任务层（Shiny 主进程侧，阶段 F）
##
##  职责边界：
##    · 只负责「把一次 HMMER 分析变成一个可轮询的后台任务」：
##        输入校验 → 写 task.json → 起 Rscript worker → 轮询 status.json
##        → 读 report.json / results 目录 → 打包 ZIP → 清理
##    · 业务逻辑一律在 R/hmmer_family.R（阶段 E），工具路径与进程管理一律在
##      R/external_tools.R（阶段 D）。本文件**不**直接调用任何 exe，也**不**
##      建立第二套工具定位机制。
##    · 不引用任何 og_* / pg_* 状态；不写 rv$gc / rv$og / GeneCount。
##      与原有全对全、参考家族检索两条流程完全隔离。
##
##  为什么要有独立的任务目录：
##    阶段 D 的 pv_get_task_tmpdir() 已经把「每个 task_id 一个目录、互不共享
##    中间文件」做掉了，但那是**计算目录**。Shiny 侧还需要一个**进程控制目录**
##    （task.json / status.json / cancel / worker.log / worker.pid），它必须按
##    Shiny 会话隔离，否则两个浏览器会话会互相覆盖状态。故这里再加一层：
##
##      <tempdir>/hmmer_jobs/<session_token>/<job_id>/
##          task.json  status.json  report.json  cancel  worker.log  worker.pid
##          input/                <- 上传文件的稳定副本（fileInput 的 datapath 会失效）
##
##    计算目录仍由 hf_run() 通过 pv_get_task_tmpdir(task_id) 决定，
##    worker 把它写进 report.json，主进程据此读取结果。
## =============================================================================

.HM_CFG <- list(
  job_subdir       = "hmmer_jobs",
  task_file        = "task.json",
  status_file      = "status.json",
  report_file      = "report.json",
  cancel_file      = "cancel",
  log_file         = "worker.log",
  pid_file         = "worker.pid",
  input_subdir     = "input",
  ## 轮询间隔（毫秒）：HMMER 单次搜索通常秒级到分钟级，1.2 s 足够跟手
  poll_ms          = 1200L,
  ## 后台进程起来后多久没写 status.json 就判定启动失败
  startup_grace_s  = 120,
  ## 取消请求发出后多久还没退出就强制杀进程树
  cancel_grace_s   = 20,
  max_proteomes    = 30L,
  max_models       = 30L
)

## ---- 步骤表 -----------------------------------------------------------------
##  用户可见的进度步骤；与 hf_run() 的进度回调 key 一一对应（见 worker）。
##  模式 B 有 8 步、模式 A 有 5 步，两边共用的步骤名保持一致。
hm_steps <- function(mode = c("hmm", "family")) {
  mode <- match.arg(mode)
  if (identical(mode, "family")) {
    data.frame(
      key   = c("validate", "mafft", "stockholm", "hmmbuild",
                "check_model", "hmmsearch", "parse", "export"),
      label = c("输入校验", "MAFFT 比对", "Stockholm 文件生成", "hmmbuild 模型构建",
                "HMM 模型检查", "hmmsearch 检索", "结果解析", "结果导出"),
      stringsAsFactors = FALSE)
  } else {
    data.frame(
      key   = c("validate", "check_model", "hmmsearch", "parse", "export"),
      label = c("输入校验", "HMM 模型检查", "hmmsearch 检索", "结果解析", "结果导出"),
      stringsAsFactors = FALSE)
  }
}

## 把 hf_run() 的原始阶段 key 归一到 hm_steps() 的 key
hm_step_key <- function(raw) {
  switch(as.character(raw)[1L],
    validate_inputs    = "validate",
    stage_inputs       = "validate",
    mafft              = "mafft",
    validate_alignment = "stockholm",
    stockholm          = "stockholm",
    hmmbuild           = "hmmbuild",
    validate_models    = "check_model",
    hmmsearch          = "hmmsearch",
    parse              = "parse",
    export             = "export",
    ## 未知阶段：不猜，返回 NA 让 UI 只显示原始文字
    NA_character_)
}

## ---- 工具就绪检查 -----------------------------------------------------------

#' 阶段 D 的外部工具是否可用（HMMER 必需；MAFFT 仅模式 B 必需）
#'
#' 不重新实现路径查找：直接读 pv_check_external_tools() 的诊断表。
#' 该表是 data.frame（class pv_tools_check），每行一个 tool；
#' all_ok 在 class 属性里（attr(x, "all_ok")），不另设一套判定标准。
#'
#' @return list(ok, hmmer_ok, mafft_ok, hmmer_version, mafft_version, error, missing)
hm_tools_status <- function(need_mafft = TRUE, refresh = FALSE) {
  cached <- get0(".hm_tools_cache", envir = .GlobalEnv, ifnotfound = NULL)
  if (!isTRUE(refresh) && !is.null(cached) &&
      as.numeric(difftime(Sys.time(), cached$at, units = "secs")) < 120)
    df <- cached$df
  else {
    df <- tryCatch(pv_check_external_tools(deep = TRUE),
                   error = function(e) e)
    if (inherits(df, "error"))
      return(list(ok = FALSE, hmmer_ok = FALSE, mafft_ok = FALSE,
                  hmmer_version = "", mafft_version = "",
                  error = paste0("工具检查失败：", conditionMessage(df)),
                  missing = character(0)))
    assign(".hm_tools_cache", list(at = Sys.time(), df = df), envir = .GlobalEnv)
  }
  row <- function(nm) {
    d <- df[df$tool == nm, , drop = FALSE]
    if (!nrow(d)) return(list(ok = FALSE, version = "", path = "", message = ""))
    list(ok = isTRUE(d$available[1]),
         version = as.character(d$detected_version[1] %||% ""),
         path = as.character(d$executable_path[1] %||% ""),
         message = as.character(d$message[1] %||% ""))
  }
  h <- row("hmmer"); m <- row("mafft")
  miss <- attr(df, "missing_files") %||% character(0)
  errs <- character(0)
  if (!isTRUE(h$ok)) errs <- c(errs, paste0("HMMER 不可用（", h$message, "）"))
  if (isTRUE(need_mafft) && !isTRUE(m$ok))
    errs <- c(errs, paste0("MAFFT 不可用（", m$message, "）"))
  list(
    ok = isTRUE(h$ok) && (!isTRUE(need_mafft) || isTRUE(m$ok)),
    hmmer_ok = isTRUE(h$ok), mafft_ok = isTRUE(m$ok),
    hmmer_version = h$version, mafft_version = m$version,
    hmmer_path = h$path, mafft_path = m$path,
    missing = miss,
    error = paste(errs, collapse = "；"),
    all_ok = isTRUE(attr(df, "all_ok")),
    detail = df
  )
}

## ---- 任务目录 ---------------------------------------------------------------

#' 会话级任务根目录（不同 Shiny 会话严格隔离）
hm_session_dir <- function(session_token, create = TRUE) {
  tok <- gsub("[^A-Za-z0-9_.-]", "_", as.character(session_token %||% "session"))
  d <- file.path(tempdir(), .HM_CFG$job_subdir, tok)
  if (isTRUE(create)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

#' 新建一个任务目录；job_id 唯一
#' @return list(job_id, job_dir)
hm_new_job <- function(session_token) {
  root <- hm_session_dir(session_token, create = TRUE)
  job_id <- format(Sys.time(), "hm_%Y%m%d_%H%M%S")
  ## 同一秒内连点两次也要拿到不同目录
  k <- 0L
  while (dir.exists(file.path(root, job_id))) {
    k <- k + 1L
    job_id <- sprintf("%s_%d", format(Sys.time(), "hm_%Y%m%d_%H%M%S"), k)
    if (k > 999L) break
  }
  d <- file.path(root, job_id)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  list(job_id = job_id, job_dir = d)
}

#' 计算用的 task_id（阶段 D 唯一 ID，跨会话不重复）
hm_new_task_id <- function() {
  tid <- tryCatch(.pv_new_task_id(), error = function(e) NULL)
  if (is.null(tid) || !nzchar(tid))
    tid <- sprintf("pv_hm_%s_%d", format(Sys.time(), "%Y%m%d_%H%M%S"), Sys.getpid())
  paste0("hm_", .pv_safe_task_id(tid))
}

## ---- 输入落盘（独立 ID）------------------------------------------------------

#' 把一个上传文件复制进任务目录，文件名用独立 ID 前缀
#'
#' 为什么不用原文件名：用户要求「多个物种上传文件名相同时不能用文件名区分物种」。
#' 这里给每个蛋白组分配 sp01…spNN，落盘名 `<uid>__<原文件名>`，物种名单独放在
#' 映射表里；即使三个物种都叫 proteome.faa，任务目录里也不会互相覆盖。
#'
#' @return list(ok, path, uid, error)
hm_stage_one <- function(src, dest_dir, uid, orig_name = NULL) {
  if (is.null(src) || !nzchar(src) || !file.exists(src))
    return(list(ok = FALSE, error = sprintf("文件不存在：%s", src %||% "")))
  dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
  nm <- basename(orig_name %||% src)
  nm <- gsub("[^A-Za-z0-9._-]", "_", nm)
  if (!nzchar(nm)) nm <- "input.faa"
  dest <- file.path(dest_dir, paste0(uid, "__", nm))
  ok <- tryCatch(file.copy(src, dest, overwrite = TRUE),
                 error = function(e) FALSE, warning = function(w) FALSE)
  if (!isTRUE(ok)) return(list(ok = FALSE, error = sprintf("无法复制 %s", nm)))
  list(ok = TRUE, path = dest, uid = uid, name = nm)
}

## ---- 输入校验 ---------------------------------------------------------------

.hm_ext <- function(path) tolower(tools::file_ext(path))
.hm_ext_ok <- function(path, allowed) .hm_ext(path) %in% allowed
.HM_FAA_EXT <- c("fa", "faa", "fasta", "fas", "pep", "faa.txt", "fa.txt")
.HM_HMM_EXT <- c("hmm")

#' HMMER 模式的输入校验（不启动任何外部进程，纯文件检查）
#'
#' @param mode          "hmm" / "family"
#' @param hmm_paths     模式 A：HMM 文件（已落盘的临时路径）
#' @param ref_path      模式 B：参考蛋白 FASTA
#' @param proteome_paths 蛋白组 FASTA（已落盘）
#' @param species       与 proteome_paths 等长的物种名
#' @param orig_names    与 proteome_paths 等长的原始文件名（用于重复检测与显示）
#' @param params        已归一化的参数（用于报告 min_ref_seqs 等）
#'
#' @return list(ok, errors, warnings, items, totals, species)
hm_validate_inputs <- function(mode, hmm_paths = character(), ref_path = NULL,
                               proteome_paths = character(), species = character(),
                               orig_names = NULL, params = NULL,
                               hmm_names = NULL, ref_name = NULL) {
  mode <- match.arg(mode, c("hmm", "family"))
  errors <- character(0); warnings <- character(0)
  n <- length(proteome_paths)
  if (is.null(orig_names)) orig_names <- basename(proteome_paths)
  ## 扩展名一律按「用户看到的原始文件名」判断：fileInput 的 datapath 是临时名，
  ## 不能拿它当文件名给用户看，也不该拿它的扩展名做校验。
  if (is.null(hmm_names)) hmm_names <- basename(hmm_paths)
  if (is.null(ref_name)) ref_name <- if (is.null(ref_path)) "" else basename(ref_path)

  if (n == 0L) errors <- c(errors, "请至少上传一个物种的蛋白质 FASTA 文件。")
  if (n > .HM_CFG$max_proteomes)
    errors <- c(errors, sprintf("一次最多 %d 个物种蛋白组（当前 %d 个）。",
                                .HM_CFG$max_proteomes, n))
  if (length(species) != n)
    errors <- c(errors, "物种名数量与文件数量不一致。")
  sp <- trimws(as.character(species))
  if (any(!nzchar(sp))) errors <- c(errors,
    "有物种名为空，请为每个蛋白组填写物种名。")
  if (anyDuplicated(sp[nzchar(sp)]))
    errors <- c(errors, sprintf("物种名重复：%s。",
      paste(unique(sp[duplicated(sp)]), collapse = "、")))
  if (anyDuplicated(orig_names))
    warnings <- c(warnings, sprintf(
      "有 %d 个文件同名（%s）。本次已用独立 ID 区分，不依赖文件名识别物种。",
      sum(duplicated(orig_names)), paste(unique(orig_names[duplicated(orig_names)]),
                                         collapse = "、")))
  if (any(nchar(sp) > 60L)) errors <- c(errors, "物种名过长（上限 60 字符）。")

  ## --- 模式 A：HMM 文件 ---
  if (identical(mode, "hmm")) {
    if (!length(hmm_paths)) {
      errors <- c(errors, "模式 A 需要至少一个 .hmm 模型文件。")
    } else if (length(hmm_paths) > .HM_CFG$max_models) {
      errors <- c(errors, sprintf("一次最多 %d 个 HMM 模型（当前 %d 个）。",
                                  .HM_CFG$max_models, length(hmm_paths)))
    } else {
      if (anyDuplicated(hmm_names))
        warnings <- c(warnings, "有同名的 HMM 文件，结果里用模型 NAME 与文件路径区分。")
      for (i in seq_along(hmm_paths)) {
        p <- hmm_paths[i]; bn <- hmm_names[i] %||% basename(p)
        if (!.hm_ext_ok(bn, .HM_HMM_EXT)) {
          errors <- c(errors, sprintf("%s 不是 .hmm 文件。", bn)); next
        }
        if (!file.exists(p) || isTRUE(file.info(p)$size == 0)) {
          errors <- c(errors, sprintf("%s 是空文件。", bn)); next
        }
        v <- tryCatch(hf_validate_hmm(p, label = bn),
                      error = function(e) list(ok = FALSE, errors = conditionMessage(e)))
        if (!isTRUE(v$ok))
          errors <- c(errors, sprintf("%s：%s", bn, paste(v$errors, collapse = "；")))
        else if (length(v$warnings))
          warnings <- c(warnings, sprintf("%s：%s", bn, paste(v$warnings, collapse = "；")))
      }
    }
  }

  ## --- 模式 B：参考蛋白 FASTA ---
  if (identical(mode, "family")) {
    if (is.null(ref_path) || !nzchar(ref_path)) {
      errors <- c(errors, "模式 B 需要上传参考家族蛋白 FASTA。")
    } else if (!.hm_ext_ok(ref_name, .HM_FAA_EXT)) {
      errors <- c(errors, sprintf("%s 不是 FASTA 文件（.fa/.faa/.fasta/.fas/.pep）。", ref_name))
    } else if (!file.exists(ref_path) || isTRUE(file.info(ref_path)$size == 0)) {
      errors <- c(errors, "参考蛋白 FASTA 是空文件。")
    } else {
      min_seqs <- as.integer((params %||% hf_default_params())$min_ref_seqs %||% 2L)
      v <- tryCatch(hf_validate_reference(ref_path, min_seqs = min_seqs,
                                          label = ref_name),
                    error = function(e) list(ok = FALSE, errors = conditionMessage(e)))
      if (!isTRUE(v$ok))
        errors <- c(errors, paste(v$errors, collapse = "；"))
      if (length(v$warnings)) warnings <- c(warnings, v$warnings)
    }
  }

  ## --- 蛋白组 ---
  items <- NULL
  if (n > 0L) {
    rows <- vector("list", n)
    for (i in seq_len(n)) {
      p <- proteome_paths[i]; bn <- orig_names[i] %||% basename(p)
      if (!file.exists(p)) {
        errors <- c(errors, sprintf("%s：文件不存在或已被清理。", bn)); next
      }
      sz <- as.numeric(file.info(p)$size %||% 0)
      if (!is.finite(sz) || sz <= 0) {
        errors <- c(errors, sprintf("%s 是空文件。", bn)); next
      }
      if (!.hm_ext_ok(bn, .HM_FAA_EXT)) {
        errors <- c(errors, sprintf("%s 不是 FASTA 文件（.fa/.faa/.fasta/.fas/.pep）。", bn))
        next
      }
      if (sz > 800 * 1024^2)
        warnings <- c(warnings, sprintf("%s 超过 800 MB，读取会很慢。", bn))
      v <- tryCatch(hf_validate_proteome(p, label = sp[i] %||% bn),
                    error = function(e) list(ok = FALSE, errors = conditionMessage(e)))
      if (!isTRUE(v$ok)) {
        errors <- c(errors, sprintf("%s：%s", bn, paste(v$errors, collapse = "；")))
        next
      }
      if (length(v$warnings))
        warnings <- c(warnings, sprintf("%s：%s", bn, paste(v$warnings, collapse = "；")))
      t <- v$table
      rows[[i]] <- data.frame(
        `物种` = sp[i], `文件` = bn, `序列数` = nrow(t),
        `最短` = if (nrow(t)) min(t$length) else NA_integer_,
        `平均长度` = if (nrow(t)) round(mean(t$length)) else NA_integer_,
        `最长` = if (nrow(t)) max(t$length) else NA_integer_,
        `字节` = sz, stringsAsFactors = FALSE, check.names = FALSE)
    }
    rows <- rows[!vapply(rows, is.null, logical(1))]
    if (length(rows)) items <- do.call(rbind, rows)
  }

  list(ok = length(errors) == 0L,
       errors = unique(errors), warnings = unique(warnings), items = items,
       totals = if (is.null(items)) NULL else
         list(n_files = nrow(items), n_seq = sum(items$`序列数`)),
       species = sp)
}

## ---- 提交 -------------------------------------------------------------------

#' 起一个 HMMER 后台任务
#'
#' @param session_token Shiny 的 session$token（会话隔离用）
#' @param mode          "hmm" / "family"
#' @param hmm_paths     模式 A 的 HMM 文件（临时路径，会被复制进 input/）
#' @param hmm_names     对应的原始文件名
#' @param ref_path      模式 B 的参考 FASTA 临时路径
#' @param ref_name      参考文件原始名
#' @param proteome_paths/species/proteome_names 蛋白组
#' @param params        hf_normalize_params() 归一化后的参数
#' @param app_dir       项目根目录（worker 从这里 source R/）
#' @param job            可选，复用已有任务目录（重跑）
#'
#' @return list(ok, job_id, job_dir, task_id, error)
hm_submit <- function(session_token, mode, hmm_paths = character(),
                      hmm_names = NULL, ref_path = NULL, ref_name = NULL,
                      proteome_paths = character(), species = character(),
                      proteome_names = NULL, params = NULL, app_dir = getwd(),
                      job = NULL) {
  mode <- match.arg(mode, c("hmm", "family"))
  if (is.null(job)) job <- hm_new_job(session_token)
  job_dir <- job$job_dir
  unlink(file.path(job_dir, c(.HM_CFG$status_file, .HM_CFG$report_file,
                              .HM_CFG$cancel_file, .HM_CFG$pid_file)))

  inp <- file.path(job_dir, .HM_CFG$input_subdir)
  dir.create(inp, recursive = TRUE, showWarnings = FALSE)

  ## 蛋白组：独立 ID 落盘
  prot <- character(0); uids <- character(0)
  for (i in seq_along(proteome_paths)) {
    uid <- sprintf("sp%02d", i)
    r <- hm_stage_one(proteome_paths[i], inp, uid,
                      orig_name = if (is.null(proteome_names)) NULL else proteome_names[i])
    if (!isTRUE(r$ok)) return(list(ok = FALSE, error = r$error, job_dir = job_dir))
    prot <- c(prot, r$path); uids <- c(uids, uid)
  }

  ## 模型 / 参考
  hmm_staged <- character(0)
  if (identical(mode, "hmm")) {
    for (i in seq_along(hmm_paths)) {
      r <- hm_stage_one(hmm_paths[i], inp, sprintf("m%02d", i),
                        orig_name = if (is.null(hmm_names)) NULL else hmm_names[i])
      if (!isTRUE(r$ok)) return(list(ok = FALSE, error = r$error, job_dir = job_dir))
      hmm_staged <- c(hmm_staged, r$path)
    }
  }
  ref_staged <- NULL
  if (identical(mode, "family")) {
    r <- hm_stage_one(ref_path, inp, "ref", orig_name = ref_name)
    if (!isTRUE(r$ok)) return(list(ok = FALSE, error = r$error, job_dir = job_dir))
    ref_staged <- r$path
  }

  task_id <- hm_new_task_id()
  task <- list(
    job_id = job$job_id, task_id = task_id, mode = mode,
    app_dir = normalizePath(app_dir, winslash = "/", mustWork = FALSE),
    hmm_paths = as.list(unname(hmm_staged)),
    hmm_names = as.list(unname(if (is.null(hmm_names)) basename(hmm_paths) else hmm_names)),
    ref_path = if (is.null(ref_staged)) "" else ref_staged,
    ref_name = as.character(ref_name %||% if (is.null(ref_path)) "" else basename(ref_path)),
    proteomes = as.list(unname(prot)),
    species = as.list(as.character(species)),
    proteome_names = as.list(unname(if (is.null(proteome_names))
      basename(proteome_paths) else proteome_names)),
    uids = as.list(uids),
    params = params %||% hf_default_params(),
    created_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S")
  )
  jf <- file.path(job_dir, .HM_CFG$task_file)
  okj <- tryCatch({
    jsonlite::write_json(task, jf, auto_unbox = TRUE, pretty = TRUE, null = "null")
    TRUE
  }, error = function(e) FALSE)
  if (!isTRUE(okj)) return(list(ok = FALSE, error = "无法写入任务描述文件", job_dir = job_dir))

  ok_status <- tryCatch({
    jsonlite::write_json(
      list(state = "queued", phase = "排队", step = "", progress = 0,
           message = "准备启动", updated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S")),
      file.path(job_dir, .HM_CFG$status_file), auto_unbox = TRUE)
    TRUE
  }, error = function(e) FALSE)
  if (!isTRUE(ok_status)) return(list(ok = FALSE, error = "无法写入状态文件", job_dir = job_dir))

  rscript <- file.path(R.home("bin"),
                       if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  worker <- file.path(app_dir, "scripts", "hmmer_worker.R")
  if (!file.exists(worker))
    return(list(ok = FALSE, error = paste0("找不到后台脚本 ", worker), job_dir = job_dir))

  logf <- file.path(job_dir, .HM_CFG$log_file)
  ## 日志由 worker 自己 sink 到 worker.log（见 scripts/hmmer_worker.R 开头）。
  ## 主进程只把子进程的 stdout/stderr 丢到空设备：绝不能用
  ## system2(wait = FALSE, stdout = <job_dir 里的文件>) —— Windows 上父进程会
  ## 一直持有该文件句柄，既泄漏句柄，又让任务控制目录永远删不掉。
  null_dev <- if (.Platform$OS.type == "windows") "NUL" else "/dev/null"
  ## 库路径要显式传下去：worker 是裸 Rscript，没有 run_app.R 的 LOCALAPPDATA 兜底
  old_libs <- Sys.getenv("R_LIBS", unset = NA_character_)
  Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
  on.exit({
    if (is.na(old_libs)) Sys.unsetenv("R_LIBS") else Sys.setenv(R_LIBS = old_libs)
  }, add = TRUE)

  ok <- tryCatch({
    system2(rscript, c(shQuote(worker), shQuote(job_dir)),
            wait = FALSE, stdout = null_dev, stderr = null_dev)
    TRUE
  }, error = function(e) FALSE, warning = function(w) FALSE)

  if (!isTRUE(ok))
    return(list(ok = FALSE, error = "无法启动后台计算进程（Rscript 启动失败）",
                job_dir = job_dir))
  list(ok = TRUE, job_id = job$job_id, job_dir = job_dir, task_id = task_id,
       log_file = logf)
}

## ---- 轮询 / 取消 ------------------------------------------------------------

#' 读后台任务状态
#' @return list(ok, state, phase, step, progress, message, age_sec)
hm_poll <- function(job_dir) {
  empty <- list(ok = FALSE, state = "unknown", phase = "", step = "",
                progress = 0, message = "", age_sec = NA_real_)
  if (is.null(job_dir) || !nzchar(job_dir)) return(empty)
  p <- file.path(job_dir, .HM_CFG$status_file)
  if (!file.exists(p)) return(empty)
  d <- tryCatch(jsonlite::fromJSON(p, simplifyVector = TRUE),
                error = function(e) NULL)
  if (is.null(d)) return(empty)
  age <- tryCatch(as.numeric(difftime(
    Sys.time(), as.POSIXct(d$updated_at %||% "", format = "%Y-%m-%dT%H:%M:%S"),
    units = "secs")), error = function(e) NA_real_)
  list(ok = TRUE, state = as.character(d$state %||% "unknown"),
       phase = as.character(d$phase %||% ""),
       step = as.character(d$step %||% ""),
       progress = as.numeric(d$progress %||% 0),
       message = as.character(d$message %||% ""), age_sec = age)
}

#' 请求取消：先写标记让 worker 自己收尾（它会杀 HMMER 子进程），
#' 超时未退出再由 hm_force_kill() 整棵进程树杀掉。
hm_cancel <- function(job_dir) {
  if (is.null(job_dir) || !nzchar(job_dir)) return(list(ok = FALSE))
  ok <- tryCatch(file.create(file.path(job_dir, .HM_CFG$cancel_file)),
                 error = function(e) FALSE)
  list(ok = isTRUE(ok), at = Sys.time())
}

#' worker 的 PID（worker 启动时自己写下来）
hm_worker_pid <- function(job_dir) {
  p <- file.path(job_dir, .HM_CFG$pid_file)
  if (!file.exists(p)) return(NA_integer_)
  v <- suppressWarnings(as.integer(readLines(p, warn = FALSE)[1]))
  if (is.na(v)) NA_integer_ else v
}

#' 强制结束 worker 及其子进程（Windows: taskkill /F /T；其它: kill）
hm_force_kill <- function(job_dir) {
  pid <- hm_worker_pid(job_dir)
  if (is.na(pid)) return(list(ok = FALSE, error = "没有记录到 worker PID"))
  if (.Platform$OS.type == "windows") {
    tk <- tryCatch(.pv_taskkill_exe(), error = function(e) "")
    if (!nzchar(tk)) return(list(ok = FALSE, error = "找不到 taskkill"))
    out <- tryCatch(suppressWarnings(system2(tk, c("/F", "/T", "/PID", as.character(pid)),
                                             stdout = TRUE, stderr = TRUE)),
                    error = function(e) "taskkill failed")
    return(list(ok = TRUE, output = paste(out, collapse = " "), pid = pid))
  }
  ok <- tryCatch({ tools::pskill(pid, tools::SIGKILL); TRUE },
                 error = function(e) FALSE)
  list(ok = ok, pid = pid)
}

#' worker 是否还活着
hm_worker_alive <- function(job_dir) {
  pid <- hm_worker_pid(job_dir)
  if (is.na(pid)) return(FALSE)
  if (.Platform$OS.type == "windows") {
    return(as.character(pid) %in% .hm_proc_pids())
  }
  isTRUE(tryCatch(tools::pskill(pid, 0L) >= 0L, error = function(e) FALSE))
}

#' 当前所有进程的 PID（只取 Windows 的 tasklist CSV 列表）
#'
#' 不要用 taskkill 的 `/FI "IMAGENAME eq X"` / `/FI "PID eq N"`：system2 不会自动
#' 给带空格参数加引号，taskkill 收到的是 `/FI IMAGENAME eq X`，直接报
#' 「Invalid argument/option - 'eq'」，任何按输出匹配的判断都会永远为假。
.hm_proc_pids <- function() {
  tl <- Sys.which("tasklist")
  if (!nzchar(tl)) tl <- file.path(Sys.getenv("SystemRoot"), "System32", "tasklist.exe")
  out <- tryCatch(suppressWarnings(system2(tl, c("/FO", "CSV", "/NH"),
                                           stdout = TRUE, stderr = TRUE)),
                  error = function(e) character(0))
  if (!length(out)) return(character(0))
  ## 行格式："Rscript.exe","12345","Console","1","32,000 K"
  pid <- sub('^"[^"]*","([0-9]+)".*$', "\\1", out)
  pid[grepl("^[0-9]+$", pid)]
}

#' worker.log 末尾（Windows 上读正在写的文件会告警，静默处理）
hm_log_tail <- function(job_dir, n = 60L) {
  if (is.null(job_dir) || !nzchar(job_dir)) return("")
  p <- file.path(job_dir, .HM_CFG$log_file)
  if (!file.exists(p)) return("")
  ln <- tryCatch(suppressWarnings(readLines(p, warn = FALSE, encoding = "UTF-8")),
                 error = function(e) character(0), warning = function(w) character(0))
  if (!length(ln)) return("")
  paste(utils::tail(ln, n), collapse = "\n")
}

#' 读 report.json
hm_report <- function(job_dir) {
  p <- file.path(job_dir, .HM_CFG$report_file)
  if (!file.exists(p)) return(NULL)
  tryCatch(jsonlite::fromJSON(p, simplifyVector = FALSE), error = function(e) NULL)
}

## ---- 结果读取 ---------------------------------------------------------------

.hm_read_csv <- function(path) {
  if (!file.exists(path)) return(data.frame())
  d <- tryCatch(utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
                                fileEncoding = "UTF-8"),
                error = function(e) NULL)
  ## 读不到时给 0 行 0 列的表而不是 NULL：调用方一律用 nrow() 判断，
  ## 失败任务（结果目录里还没有 CSV）不该把界面弄成 R 错误。
  if (is.null(d)) return(data.frame())
  d
}

#' 读一次任务的结果目录
#'
#' @param results_dir hf_run() 的 results 目录
#' @return list(ok, all_hits, domains, summary, methods, run_report, files, error)
hm_read_results <- function(results_dir) {
  if (is.null(results_dir) || !nzchar(results_dir) || !dir.exists(results_dir))
    return(list(ok = FALSE, error = "结果目录不存在",
                all_hits = NULL, domains = NULL, summary = NULL,
                methods = "", run_report = "", files = character(0)))
  rd <- function(f) .hm_read_csv(file.path(results_dir, f))
  all_hits <- rd("all_hits.csv")
  dom <- rd("domain_hits.csv")
  sumr <- rd("family_summary.csv")
  txt <- function(f) {
    p <- file.path(results_dir, f)
    if (!file.exists(p)) return("")
    paste(tryCatch(readLines(p, warn = FALSE, encoding = "UTF-8"),
                   error = function(e) character(0)), collapse = "\n")
  }
  list(ok = TRUE, all_hits = all_hits, domains = dom, summary = sumr,
       methods = txt("METHODS.txt"), run_report = txt("run_report.txt"),
       files = list.files(results_dir, recursive = TRUE, all.files = FALSE,
                          no.. = TRUE), error = "")
}

#' 蛋白序列索引（供「蛋白质详情」显示）
#'
#' 结果目录里的 all_protein_sequences.faa 只含被报告的蛋白；这里按
#' `<物种>|<protein_id>` 建索引，找不到时返回 NA 而不是报错。
hm_sequence_index <- function(results_dir) {
  p <- file.path(results_dir, "all_protein_sequences.faa")
  if (!file.exists(p)) return(list())
  fa <- tryCatch(hf_read_fasta(p), error = function(e) NULL)
  if (is.null(fa) || !nrow(fa)) return(list())
  ## header 形如 "<物种>|<pid> model=... evidence=..."
  ids <- sub(" .*$", "", fa$id)
  out <- as.list(fa$sequence)
  names(out) <- ids
  out
}

## ---- ZIP 打包（零外部依赖）--------------------------------------------------

## CRC32 查表（多项式 0xEDB88320，按无符号 32 位解释）
.hm_crc_table <- local({
  tab <- integer(256)
  for (i in 0:255) {
    cc <- i
    for (k in 1:8) {
      cc <- if (bitwAnd(cc, 1L) != 0L) bitwXor(bitwShiftR(cc, 1L), -306674912L)
            else bitwShiftR(cc, 1L)
    }
    tab[i + 1L] <- cc
  }
  tab
})

.hm_crc32 <- function(bytes) {
  tab <- .hm_crc_table
  cc <- -1L
  for (b in bytes) {
    cc <- bitwXor(bitwShiftR(cc, 8L), tab[bitwAnd(bitwXor(cc, b), 255L) + 1L])
  }
  bitwXor(cc, -1L)
}

.hm_dos_stamp <- function(t = Sys.time()) {
  lt <- as.POSIXlt(t)
  yr <- lt$year + 1900L
  if (yr < 1980L) yr <- 1980L
  tm <- bitwOr(bitwShiftL(as.integer(lt$hour), 11L),
               bitwOr(bitwShiftL(as.integer(lt$min), 5L), as.integer(lt$sec) %/% 2L))
  dt <- bitwOr(bitwShiftL(yr - 1980L, 9L),
               bitwOr(bitwShiftL(as.integer(lt$mon) + 1L, 5L), as.integer(lt$mday)))
  list(time = tm, date = dt)
}

#' 打一个 ZIP（stored，不压缩）
#'
#' 为什么不用 utils::zip()：它需要外部的 zip.exe（Rtools 环境才有），
#' 分发到普通 Windows 用户机器上会直接失败。为什么不用 zip 包：
#' 它是可选依赖，普通用户不一定装。这里用 base R 写 stored ZIP，
#' 解压兼容性由标准格式保证（Windows 资源管理器 / unzip / 7-Zip 均可）。
#'
#' @param files 绝对路径向量
#' @param root  打包时的基准目录（zip 内路径相对它）；NULL 表示用文件名
#' @param zipfile 输出路径
#' @param prefix zip 内的顶层目录名（NULL = 不加）
#' @return list(ok, zipfile, n, bytes, error)
hm_write_zip <- function(files, root, zipfile, prefix = NULL) {
  files <- files[file.exists(files) & !dir.exists(files)]
  if (!length(files))
    return(list(ok = FALSE, error = "没有可打包的文件", n = 0L))
  dir.create(dirname(zipfile), recursive = TRUE, showWarnings = FALSE)
  st <- .hm_dos_stamp()
  con <- file(zipfile, open = "wb")
  on.exit(tryCatch(close(con), error = function(e) NULL), add = TRUE)

  entries <- vector("list", length(files))
  offset <- 0
  ## 相对路径用前缀截断算，不用正则：项目路径里可能出现 . | ( ) { } 等字符，
  ## 拼进正则会直接报 "Invalid contents of {}"（踩过）。
  root_n <- if (is.null(root)) "" else
    normalizePath(root, winslash = "/", mustWork = FALSE)
  okall <- tryCatch({
    for (i in seq_along(files)) {
      f <- files[i]
      fn <- normalizePath(f, winslash = "/", mustWork = FALSE)
      nm <- if (nzchar(root_n) && startsWith(fn, paste0(root_n, "/")))
              substring(fn, nchar(root_n) + 2L)
            else basename(f)
      if (!nzchar(nm)) nm <- basename(f)
      nm <- gsub("\\\\", "/", nm)
      if (!is.null(prefix) && nzchar(prefix)) nm <- paste0(prefix, "/", nm)
      nb <- charToRaw(nm)
      data <- readBin(f, "raw", n = file.info(f)$size)
      crc <- .hm_crc32(as.integer(data))
      sz <- length(data)
      ## local file header
      hdr <- c(charToRaw("PK"), as.raw(c(3, 4)),
               as.raw(c(20, 0)),            # version needed 2.0
               as.raw(c(0x00, 0x08)),       # flag: UTF-8 文件名
               as.raw(c(0, 0)),             # method: stored
               as.raw(c(st$time %% 256, st$time %/% 256)),
               as.raw(c(st$date %% 256, st$date %/% 256)),
               as.raw(c(crc %% 256, (crc %/% 256) %% 256,
                        (crc %/% 65536) %% 256, (crc %/% 16777216) %% 256)),
               as.raw(c(sz %% 256, (sz %/% 256) %% 256,
                        (sz %/% 65536) %% 256, (sz %/% 16777216) %% 256)),
               as.raw(c(sz %% 256, (sz %/% 256) %% 256,
                        (sz %/% 65536) %% 256, (sz %/% 16777216) %% 256)),
               as.raw(c(length(nb) %% 256, length(nb) %/% 256)),
               as.raw(c(0, 0)),
               nb)
      writeBin(hdr, con)
      if (sz > 0) writeBin(data, con)
      entries[[i]] <- list(name = nb, crc = crc, size = sz, offset = offset)
      offset <- offset + length(hdr) + sz
    }
    TRUE
  }, error = function(e) e)
  if (inherits(okall, "error")) {
    tryCatch(close(con), error = function(e) NULL)
    return(list(ok = FALSE, error = paste0("写 ZIP 失败：", conditionMessage(okall)), n = 0L))
  }

  ## central directory
  cd_start <- offset
  for (e in entries) {
    cd <- c(charToRaw("PK"), as.raw(c(1, 2)),
            as.raw(c(20, 0)), as.raw(c(20, 0)),
            as.raw(c(0x00, 0x08)), as.raw(c(0, 0)),
            as.raw(c(st$time %% 256, st$time %/% 256)),
            as.raw(c(st$date %% 256, st$date %/% 256)),
            as.raw(c(e$crc %% 256, (e$crc %/% 256) %% 256,
                     (e$crc %/% 65536) %% 256, (e$crc %/% 16777216) %% 256)),
            as.raw(c(e$size %% 256, (e$size %/% 256) %% 256,
                     (e$size %/% 65536) %% 256, (e$size %/% 16777216) %% 256)),
            as.raw(c(e$size %% 256, (e$size %/% 256) %% 256,
                     (e$size %/% 65536) %% 256, (e$size %/% 16777216) %% 256)),
            as.raw(c(length(e$name) %% 256, length(e$name) %/% 256)),
            as.raw(c(0, 0)), as.raw(c(0, 0)), as.raw(c(0, 0)),
            as.raw(c(0, 0)), as.raw(c(0, 0, 0, 0)),
            as.raw(c(e$offset %% 256, (e$offset %/% 256) %% 256,
                     (e$offset %/% 65536) %% 256, (e$offset %/% 16777216) %% 256)),
            e$name)
    writeBin(cd, con)
    offset <- offset + length(cd)
  }
  cd_size <- offset - cd_start
  n <- length(entries)
  eocd <- c(charToRaw("PK"), as.raw(c(5, 6)),
            as.raw(c(0, 0)), as.raw(c(0, 0)),
            as.raw(c(n %% 256, n %/% 256)), as.raw(c(n %% 256, n %/% 256)),
            as.raw(c(cd_size %% 256, (cd_size %/% 256) %% 256,
                     (cd_size %/% 65536) %% 256, (cd_size %/% 16777216) %% 256)),
            as.raw(c(cd_start %% 256, (cd_start %/% 256) %% 256,
                     (cd_start %/% 65536) %% 256, (cd_start %/% 16777216) %% 256)),
            as.raw(c(0, 0)))
  writeBin(eocd, con)
  close(con)
  list(ok = TRUE, zipfile = zipfile, n = n,
       bytes = file.info(zipfile)$size, error = "")
}

#' 把一次任务的全部结果打成 ZIP
#'
#' 只打包 results 目录里**真实存在**的文件（不重新计算、不补造）。
#' 模式 B 的 MAFFT 比对 / Stockholm / 构建的 HMM 已在 results/ 与 results/models/ 下，
#' 会一并进入压缩包。
hm_zip_task <- function(results_dir, zipfile, task_id = NULL) {
  if (is.null(results_dir) || !dir.exists(results_dir))
    return(list(ok = FALSE, error = "结果目录不存在", n = 0L))
  files <- list.files(results_dir, recursive = TRUE, full.names = TRUE,
                      all.files = FALSE, no.. = TRUE)
  files <- files[!dir.exists(files)]
  if (!length(files))
    return(list(ok = FALSE, error = "结果目录为空", n = 0L))
  hm_write_zip(files, root = results_dir, zipfile = zipfile,
               prefix = if (is.null(task_id)) NULL else task_id)
}

## ---- 清理 -------------------------------------------------------------------

#' 删除一个任务的进程控制目录（计算目录由调用方决定是否一并删）
#'
#' Windows 上 unlink() 遇到尚未释放的句柄会静默失败（返回 0 但目录还在），
#' 所以这里重试几次并把「到底删掉没有」如实返回，不假装成功。
#'
#' 实测（本机 Windows）：任务进入 cancelled 之后，worker 进程还要约 3.7–3.8 s
#' 才真正退出并放开 worker.log 的句柄，所以默认窗口给到 4 s（16 × 250 ms）。
#' 超过窗口仍删不掉就返回 ok = FALSE —— 目录在系统临时目录下，不是数据目录。
#' @return invisible list(ok, job_dir, task_dir)
hm_cleanup_job <- function(job_dir, remove_task_dir = NULL,
                           retries = 16L, wait_ms = 250) {
  rm_dir <- function(d) {
    if (is.null(d) || !length(d) || is.na(d) || !nzchar(d)) return(TRUE)
    if (!dir.exists(d)) return(TRUE)
    for (i in seq_len(max(1L, retries))) {
      unlink(d, recursive = TRUE, force = TRUE)
      if (!dir.exists(d)) return(TRUE)
      Sys.sleep(max(0, wait_ms) / 1000)
    }
    !dir.exists(d)
  }
  ok_task <- rm_dir(remove_task_dir)
  ok_job <- rm_dir(job_dir)
  invisible(list(ok = ok_task && ok_job, job_dir = job_dir,
                 task_dir = remove_task_dir))
}
