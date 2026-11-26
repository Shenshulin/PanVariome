## =============================================================================
##  R/external_tools.R -- PanVariome Windows 原生外部工具统一管理模块（阶段 D）
##
##  职责：为 HMMER 3.4、MAFFT 7.526 以及未来可能加入的外部程序提供
##        「根目录识别 → 相对路径定位 → 健康检查 → 统一调用 → 结构化日志」
##        的一层独立接口。
##
##  设计约束（阶段 B/C 已验证，不得违反）：
##    * 只使用项目内 tools/windows/ 下的 Windows 原生 PE，绝不 Sys.which() 找系统版本
##    * 不依赖用户 PATH、不调用 wsl.exe、不回退 Linux、不联网下载、不改用户全局 PATH
##    * MAFFT 必须用「cwd = 任务目录 + 输入纯文件名」规避官方脚本的空格路径缺陷
##    * HMMER 直接调 .exe，不经过 cmd.exe
##    * R 的 system2(env=) 在 Windows 会把环境串塞进命令行，必须用
##      Sys.setenv() + on.exit() 恢复；system2 无 wd 参数，用 setwd() + on.exit() 恢复
##    * 无效 FASTA 由本模块自行校验，不能依赖 MAFFT 的退出码
##    * 工具失败绝不伪装成「无命中」
##
##  独立性：本模块只用 base R，不依赖 og_* / pg_* 任何模块，也不调用
##          .og_tmp_root()（仅参考其「真实写探针挑可写目录」的思路）。
##          global.R 只需 source 本文件即可，不改动任何 OG 业务逻辑。
## =============================================================================

## 私有判空函数：项目里 pg_utils.R / og_*.R 各自定义了全局 `%||%`，
## 本模块绝不覆盖它们（否则会改变 OG 代码对 character(0) 的既有行为）。
.pv_or <- function(a, b) if (is.null(a) || length(a) == 0L) b else a

## -----------------------------------------------------------------------------
## 0. 集中配置：所有路径、版本、参数、常量只在这里定义
## -----------------------------------------------------------------------------
.PV_TOOLS_CFG <- list(
  tools_rel       = "tools/windows",
  hmmer_rel       = "tools/windows/hmmer",
  hmmer_bin_rel   = "tools/windows/hmmer/bin",
  mafft_rel       = "tools/windows/mafft",

  hmmer_version   = "3.4",
  mafft_version   = "7.526",

  ## HMMER：逻辑名 -> 文件名。业务必需 5 个，另 4 个备用
  hmmer_exes = c(
    hmmbuild  = "hmmbuild.exe",
    hmmsearch = "hmmsearch.exe",
    hmmpress  = "hmmpress.exe",
    hmmstat   = "hmmstat.exe",
    hmmfetch  = "hmmfetch.exe",
    hmmscan   = "hmmscan.exe",
    hmmalign  = "hmmalign.exe",
    hmmconvert = "hmmconvert.exe",
    hmmemit   = "hmmemit.exe"
  ),
  hmmer_required    = c("hmmbuild", "hmmsearch", "hmmpress", "hmmstat", "hmmfetch"),
  version_probe_hmm = "hmmbuild",

  ## MAFFT：官方包内必须存在的文件（相对 mafft 根）
  mafft_bat         = "mafft.bat",
  mafft_bash        = "usr/bin/bash.exe",
  ## 统一入口：随包的 pv_mafft 用 `env -i` 起完全隔离的环境后 exec 官方脚本。
  ## 必须用 MSYS 内部路径（包内 bash 把 /usr 映射到自身 usr/，`/d/...` 不可用）。
  mafft_script      = "/usr/bin/pv_mafft",
  mafft_wrapper     = "usr/bin/pv_mafft",   # 文件系统相对路径（存在性检查用）
  mafft_official    = "usr/bin/mafft",      # 官方脚本，完整保留不修改
  mafft_binaries    = "/usr/lib/mafft",     # MAFFT_BINARIES 环境变量值
  mafft_lib_dir     = "usr/lib/mafft",
  ## 官方包内必需的 MSYS 运行库（阶段 C 实测 11 个）
  mafft_dlls = c(
    "usr/bin/msys-2.0.dll",
    "usr/bin/msys-gcc_s-seh-1.dll",
    "usr/bin/msys-gmp-10.dll",
    "usr/bin/msys-mpfr-4.dll",
    "usr/bin/msys-iconv-2.dll",
    "usr/bin/msys-intl-8.dll",
    "usr/bin/msys-z.dll",
    "usr/bin/msys-readline6.dll",
    "usr/bin/msys-pcre-1.dll",
    "usr/bin/msys-ncursesw6.dll",
    "usr/bin/msys-magic-1.dll"
  ),

  ## 任务工作目录候选（依次用真实写探针挑可用的）
  work_candidates   = c("PV_WORK_ROOT", "__APP__", "__USERPROFILE__", "__TEMP__"),
  work_subdir       = ".pv_work",
  task_prefix       = "pv_",
  log_file          = "tool_log.jsonl",
  cancel_file       = "cancel",

  ## 默认超时（秒）与日志摘要长度
  default_timeout   = 1800L,
  log_preview_chars = 2000L,

  ## 官方 MAFFT 脚本 stderr 里的宣传文字（提到 WSL 但运行时不调用），
  ## 用于日志里标注，避免被误读为 WSL 依赖
  mafft_wsl_notice  = "Also consider using a faster version for Windows 10"
)

.PV_TOOL_ERRORS <- c(
  TOOL_MISSING      = "工具文件缺失",
  DLL_MISSING       = "必要运行库缺失",
  VERSION_MISMATCH  = "工具版本与预期不符",
  VERSION_UNKNOWN   = "无法取得工具版本",
  UNSUPPORTED_OS    = "不支持的操作系统",
  UNSUPPORTED_ARCH  = "不支持的系统架构",
  ROOT_NOT_FOUND    = "无法定位 PanVariome 项目根目录",
  DIR_NOT_WRITABLE  = "工作目录不可写",
  INPUT_MISSING     = "输入文件不存在",
  INVALID_FASTA     = "FASTA 输入无效",
  START_FAILED      = "程序启动失败",
  NONZERO_EXIT      = "程序异常退出",
  TIMEOUT           = "程序运行超时",
  CANCELLED         = "任务已取消",
  EMPTY_OUTPUT      = "输出文件为空或不存在",
  MAFFT_PATH_UNSAFE = "MAFFT 参数含不安全路径",
  MSYS_TMP_BLOCKED  = "MAFFT 的 MSYS 运行时无法在任务目录建立临时目录"
)

## -----------------------------------------------------------------------------
## 1. 根目录识别（不依赖 cwd、不写死绝对路径、支持整体移动）
## -----------------------------------------------------------------------------

## 在 source() 执行期间捕获本模块自身的绝对路径。之后无论 setwd() 到哪里，
## 这个锚点都不变 —— 这正是 pv_run_external() 临时 setwd() 所需要的。
.PV_MODULE_FILE <- local({
  for (i in rev(seq_len(sys.nframe()))) {
    fr <- sys.frame(i)
    of <- tryCatch(fr$ofile, error = function(e) NULL)
    if (!is.null(of) && length(of) == 1L && nzchar(of)) {
      p <- tryCatch(normalizePath(of, winslash = "/", mustWork = FALSE),
                    error = function(e) NULL)
      if (!is.null(p) && nzchar(p)) return(p)
    }
  }
  NULL
})

.pv_is_project_root <- function(d) {
  is.character(d) && length(d) == 1L && nzchar(d) &&
    file.exists(file.path(d, "global.R")) &&
    dir.exists(file.path(d, "R"))
}

.pv_walk_up <- function(start, max_up = 8L) {
  d <- tryCatch(normalizePath(start, winslash = "/", mustWork = FALSE),
                error = function(e) NULL)
  if (is.null(d) || !nzchar(d)) return(NULL)
  for (i in seq_len(max_up)) {
    if (.pv_is_project_root(d)) return(d)
    parent <- dirname(d)
    if (identical(parent, d)) break
    d <- parent
  }
  NULL
}

## 公开：pv_get_root()
##   refresh = TRUE 时忽略缓存重新探测（同一进程内目录被移动时使用）
pv_get_root <- function(refresh = FALSE) {
  if (!isTRUE(refresh) && exists(".PV_ROOT_CACHE", envir = .GlobalEnv) &&
      .pv_is_project_root(get(".PV_ROOT_CACHE", envir = .GlobalEnv))) {
    return(get(".PV_ROOT_CACHE", envir = .GlobalEnv))
  }
  candidates <- character(0)

  ## 1) 显式覆盖（开发/调试用；最终用户免配置，不设置也能工作）
  ov <- Sys.getenv("PV_ROOT", unset = "")
  if (nzchar(ov)) candidates <- c(candidates, ov)

  ## 2) 模块自身路径向上（最可靠，与 cwd 无关）
  if (!is.null(.PV_MODULE_FILE)) {
    candidates <- c(candidates, dirname(dirname(.PV_MODULE_FILE)))
  }
  ## 3) cwd 向上（source 时拿不到 ofile 的兜底）
  candidates <- c(candidates, getwd())

  for (c0 in candidates) {
    r <- .pv_walk_up(c0)
    if (!is.null(r)) {
      assign(".PV_ROOT_CACHE", r, envir = .GlobalEnv)
      return(r)
    }
  }
  stop(sprintf(
    "[%s] 无法定位 PanVariome 项目根目录（需同时含 global.R 与 R/）。已尝试：%s。可设置环境变量 PV_ROOT 显式指定。",
    names(.PV_TOOL_ERRORS)[match("ROOT_NOT_FOUND", names(.PV_TOOL_ERRORS))],
    paste(candidates, collapse = " / ")), call. = FALSE)
}

## -----------------------------------------------------------------------------
## 2. 工具路径识别（全部项目相对路径）
## -----------------------------------------------------------------------------

## 允许开发期用 PV_TOOLS_DIR 覆盖 tools/windows 的位置；默认始终走项目内目录。
.pv_tools_dir <- function(root = pv_get_root()) {
  ov <- Sys.getenv("PV_TOOLS_DIR", unset = "")
  if (nzchar(ov)) return(normalizePath(ov, winslash = "/", mustWork = FALSE))
  file.path(root, .PV_TOOLS_CFG$tools_rel)
}

## 把「相对项目根」的工具路径按 PV_TOOLS_DIR 重定位。
## 为什么需要：pv_tools_layout() 报告的 tools_dir 一直尊重 PV_TOOLS_DIR，但
## pv_get_tool_path() 原来直接 file.path(root, ...)，覆盖变量被悄悄忽略 ——
## 结果「报告的目录」和「实际解析到的文件」不一致，指向空目录时也不会报
## TOOL_MISSING，看起来像偷偷回退到了项目内的旧路径。现在两者走同一条规则。
.pv_tool_join <- function(root, rel, extra = "") {
  ov <- Sys.getenv("PV_TOOLS_DIR", unset = "")
  if (!nzchar(ov)) return(file.path(root, rel, extra))
  td <- normalizePath(ov, winslash = "/", mustWork = FALSE)
  prefix <- paste0(.PV_TOOLS_CFG$tools_rel, "/")
  if (startsWith(rel, prefix)) {
    p <- file.path(td, substring(rel, nchar(prefix) + 1L))
    return(if (nzchar(extra)) file.path(p, extra) else p)
  }
  file.path(root, rel, extra)
}

## 公开：pv_get_tool_path(tool)
##   tool 可为 HMMER 逻辑名（hmmbuild/hmmsearch/hmmpress/hmmstat/hmmfetch/hmmscan/
##   hmmalign/hmmconvert/hmmemit），或 "mafft"（mafft.bat）、"mafft_bash"（bash.exe）、
##   "mafft_lib"（usr/lib/mafft 目录）、"mafft_root"。
##   must_exist = TRUE 时文件缺失直接报错（绝不静默回退到系统版本）。
pv_get_tool_path <- function(tool, must_exist = TRUE, root = pv_get_root()) {
  if (!is.character(tool) || length(tool) != 1L) {
    stop("tool 必须是单个字符串", call. = FALSE)
  }
  td <- .pv_tools_dir(root)
  exes <- .PV_TOOLS_CFG$hmmer_exes
  cfg  <- .PV_TOOLS_CFG

  p <- if (tool %in% names(exes)) {
    .pv_tool_join(root, cfg$hmmer_bin_rel, exes[[tool]])
  } else if (identical(tool, "mafft")) {
    .pv_tool_join(root, file.path(cfg$mafft_rel, cfg$mafft_bat))
  } else if (identical(tool, "mafft_bash")) {
    .pv_tool_join(root, file.path(cfg$mafft_rel, cfg$mafft_bash))
  } else if (identical(tool, "mafft_root")) {
    .pv_tool_join(root, cfg$mafft_rel)
  } else if (identical(tool, "mafft_lib")) {
    .pv_tool_join(root, file.path(cfg$mafft_rel, cfg$mafft_lib_dir))
  } else if (identical(tool, "mafft_wrapper")) {
    .pv_tool_join(root, file.path(cfg$mafft_rel, cfg$mafft_wrapper))
  } else if (identical(tool, "hmmer_root")) {
    .pv_tool_join(root, cfg$hmmer_rel)
  } else {
    stop(sprintf("未知工具名：%s。可用：%s", tool,
                 paste(c(names(exes), "mafft", "mafft_bash", "mafft_root",
                         "mafft_lib", "mafft_wrapper", "hmmer_root"), collapse = ", ")), call. = FALSE)
  }

  p <- normalizePath(p, winslash = "/", mustWork = FALSE)
  if (isTRUE(must_exist) && !file.exists(p)) {
    stop(sprintf("[%s] 工具文件缺失：%s （应为 %s 下的相对路径；当前工具目录 = %s）。PanVariome 不会回退到系统 PATH / WSL / 联网下载，请检查 tools/windows/ 是否完整。",
                 "TOOL_MISSING", p, .PV_TOOLS_CFG$tools_rel, .pv_tools_dir(root)), call. = FALSE)
  }
  p
}

## 公开：列出全部受管工具的布局（版本/依赖清单用）
pv_tools_layout <- function(root = pv_get_root()) {
  cfg <- .PV_TOOLS_CFG
  hm <- vapply(names(cfg$hmmer_exes), function(n)
    tryCatch(pv_get_tool_path(n, must_exist = FALSE, root = root), error = function(e) NA_character_), "")
  mf <- c(mafft = "mafft", mafft_bash = "mafft_bash",
          mafft_root = "mafft_root", mafft_lib = "mafft_lib",
          mafft_wrapper = "mafft_wrapper")
  mf <- vapply(mf, function(n)
    tryCatch(pv_get_tool_path(n, must_exist = FALSE, root = root), error = function(e) NA_character_), "")
  list(root = root, tools_dir = .pv_tools_dir(root),
       hmmer = hm, mafft = mf,
       ## DLL 清单同样要跟随 PV_TOOLS_DIR，否则覆盖到空目录时健康检查会
       ## 拿项目内的 DLL 通过存在性检查，掩盖「工具目录是空的」。
       mafft_dlls = file.path(.pv_tool_join(root, cfg$mafft_rel), cfg$mafft_dlls))
}

## -----------------------------------------------------------------------------
## 3. 任务临时目录（唯一 task_id 隔离，参考 .og_tmp_root 的写探针思路但完全独立）
## -----------------------------------------------------------------------------

## 模块内私有状态：工作根探测结果按「候选清单 + 关键环境变量」缓存，
## 避免每建一个任务目录就启动一次 MSYS 探针进程。
.PV_STATE <- new.env(parent = emptyenv())
.PV_STATE$work_root <- NULL

.pv_dir_writable <- function(d) {
  if (!dir.exists(d)) {
    ok <- tryCatch(dir.create(d, recursive = TRUE, showWarnings = FALSE),
                   error = function(e) FALSE)
    if (!isTRUE(ok) && !dir.exists(d)) return(FALSE)
  }
  probe <- file.path(d, paste0(".pv_probe_", Sys.getpid(), "_", sample.int(1e6, 1)))
  ok <- tryCatch({
    writeLines("ok", probe, useBytes = TRUE)
    file.exists(probe) && isTRUE(file.info(probe)$size > 0) && {
      unlink(probe); TRUE
    }
  }, error = function(e) FALSE, warning = function(w) FALSE)
  isTRUE(ok)
}

## 公开：pv_msys_can_create(dir, root)
##   真实探针 —— 让「MAFFT 自带的 MSYS mkdir.exe」亲自在 dir 下建一个子目录。
##   为什么必须真跑：官方 /usr/bin/mafft 用 `mktemp -dt mafft.XXXXXXXXXX`
##   建临时目录。R 是 Win32 原生进程，能写 ≠ MSYS PE 能写。阶段 D 实测本机
##   安全策略禁止随包 MSYS 进程在整个系统盘（C:）创建任何文件/目录，此时
##   MAFFT 会报 `mktemp ... Permission denied` / `pre: Permission denied`，
##   表面看像工具坏了，实际是工作根选错。
##   返回 TRUE / FALSE；随包 mkdir.exe 不存在时返回 NA（不施加该约束）。
pv_msys_can_create <- function(dir, root = pv_get_root()) {
  exe <- file.path(root, .PV_TOOLS_CFG$mafft_rel, "usr/bin/mkdir.exe")
  if (!file.exists(exe)) return(NA)
  exe <- normalizePath(exe, winslash = "/", mustWork = FALSE)
  if (!dir.exists(dir)) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(dir)) return(FALSE)
  }
  nm <- paste0(".pv_msys_probe_", Sys.getpid(), "_", sample.int(1e6, 1L))
  target <- file.path(dir, nm)
  old_wd <- getwd()
  on.exit({ setwd(old_wd); unlink(target, recursive = TRUE) }, add = TRUE)
  setwd(dir)
  tryCatch(suppressWarnings(
    system2(exe, paste0("-p ", shQuote(nm)), stdout = TRUE, stderr = TRUE,
            wait = TRUE, timeout = 30)),
    error = function(e) NULL, warning = function(w) NULL)
  dir.exists(nm)
}

## 候选工作根。前四个是常规位置；最后一项是「其他本地磁盘」兜底 —— 当系统盘
## 被安全策略禁止 MSYS 建目录、而项目恰好也装在系统盘时，仍有机会找到可用根。
.pv_work_candidates <- function(root = pv_get_root()) {
  cfg <- .PV_TOOLS_CFG
  cands <- character(0)
  ov <- Sys.getenv("PV_WORK_ROOT", unset = "")
  if (nzchar(ov)) cands <- c(cands, file.path(ov, cfg$work_subdir))
  cands <- c(cands,
             file.path(root, cfg$work_subdir),
             file.path(Sys.getenv("USERPROFILE", unset = root), ".PanVariome", "pv_work"),
             file.path(tempdir(), cfg$work_subdir))
  sys_drive <- toupper(substr(normalizePath(root, winslash = "/", mustWork = FALSE), 1L, 1L))
  for (L in setdiff(LETTERS, sys_drive)) {
    drv <- paste0(L, ":/")
    if (dir.exists(drv)) cands <- c(cands, file.path(drv, "PanVariome", "pv_work"))
  }
  unique(cands)
}

## 公开：pv_work_root_report() —— 最近一次工作根挑选的逐步判定，便于排障
pv_work_root_report <- function() .PV_STATE$work_root$report

.pv_work_root <- function(root = pv_get_root()) {
  cfg <- .PV_TOOLS_CFG
  cands <- .pv_work_candidates(root)
  key <- paste(c(cands, Sys.getenv("PV_WORK_ROOT", unset = ""),
                 Sys.getenv("PV_TOOLS_DIR", unset = "")), collapse = "|")
  if (!is.null(.PV_STATE$work_root) &&
      identical(.PV_STATE$work_root$key, key) &&
      dir.exists(.PV_STATE$work_root$dir)) {
    return(.PV_STATE$work_root$dir)
  }
  report <- list()
  for (d in cands) {
    native <- .pv_dir_writable(d)
    msys <- if (isTRUE(native)) pv_msys_can_create(d, root) else NA
    report[[length(report) + 1L]] <- list(dir = d, native_writable = native,
                                          msys_can_create = msys)
    if (isTRUE(native) && !isFALSE(msys)) {
      chosen <- normalizePath(d, winslash = "/", mustWork = FALSE)
      .PV_STATE$work_root <- list(key = key, dir = chosen, report = report)
      return(chosen)
    }
  }
  ## 全不可用时仍返回最优先候选，由调用方报 DIR_NOT_WRITABLE / MSYS_TMP_BLOCKED，
  ## 并把 probe 报告留下来，绝不静默挑一个跑不通的目录。
  .PV_STATE$work_root <- list(key = key, dir = cands[[1L]], report = report)
  cands[[1L]]
}

.pv_new_task_id <- function() {
  paste0(.PV_TOOLS_CFG$task_prefix,
         format(Sys.time(), "%Y%m%d_%H%M%S"), "_",
         paste(format(as.hexmode(sample.int(65535, 2L) - 1L), width = 4), collapse = ""), "_",
         Sys.getpid())
}

.pv_safe_task_id <- function(x) {
  ## task_id 只允许安全字符，目录本身不含空格/中文（父目录可以含）
  gsub("[^A-Za-z0-9_.-]", "_", x)
}

## 公开：pv_get_task_tmpdir(task_id = NULL, create = TRUE, root = pv_get_root())
##   同 task_id 返回同一目录；不同 task_id 严格隔离；不复用 OG 的 og_local/ 目录。
pv_get_task_tmpdir <- function(task_id = NULL, create = TRUE, root = pv_get_root()) {
  if (is.null(task_id) || !nzchar(task_id)) task_id <- .pv_new_task_id()
  task_id <- .pv_safe_task_id(task_id)
  d <- file.path(.pv_work_root(root), task_id)
  if (isTRUE(create)) {
    if (!.pv_dir_writable(d)) {
      stop(sprintf("[DIR_NOT_WRITABLE] 任务目录不可写：%s。可设置 PV_WORK_ROOT 指向可写磁盘。", d),
           call. = FALSE)
    }
  }
  attr(d, "task_id") <- task_id
  d
}

## 公开：pv_cleanup_task_tmpdir(task_id, keep_logs = TRUE)
##   成功任务可整体清理；失败任务默认保留日志与 stdout/stderr 供排查。
pv_cleanup_task_tmpdir <- function(task_id, keep_logs = TRUE, root = pv_get_root()) {
  d <- pv_get_task_tmpdir(task_id, create = FALSE, root = root)
  if (!dir.exists(d)) return(invisible(list(removed = FALSE, reason = "not_exists", dir = d)))
  if (isTRUE(keep_logs)) {
    keep <- c(.PV_TOOLS_CFG$log_file, .PV_TOOLS_CFG$cancel_file)
    files <- list.files(d, all.files = TRUE, no.. = TRUE, recursive = TRUE)
    rm <- setdiff(files, keep)
    rm <- rm[!grepl("\\.(log|err|stdout|stderr|txt|jsonl)$", rm)]
    for (f in rm) {
      p <- file.path(d, f)
      if (dir.exists(p)) unlink(p, recursive = TRUE) else unlink(p)
    }
    return(invisible(list(removed = TRUE, kept_logs = TRUE, dir = d)))
  }
  unlink(d, recursive = TRUE)
  invisible(list(removed = TRUE, kept_logs = FALSE, dir = d))
}

## 公开：写取消标记（上层 worker 在步骤间检查）
pv_request_cancel <- function(task_id, root = pv_get_root()) {
  d <- pv_get_task_tmpdir(task_id, create = TRUE, root = root)
  writeLines(format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
             file.path(d, .PV_TOOLS_CFG$cancel_file), useBytes = TRUE)
  invisible(file.path(d, .PV_TOOLS_CFG$cancel_file))
}

.pv_is_cancelled <- function(wd) {
  is.character(wd) && length(wd) == 1L &&
    file.exists(file.path(wd, .PV_TOOLS_CFG$cancel_file))
}

## -----------------------------------------------------------------------------
## 4. 结构化日志（JSONL，纯 base R，不依赖 jsonlite）
## -----------------------------------------------------------------------------
## 文本净化：Windows 原生 PE（HMMER）会把自身 exe 的完整路径写进 stdout，
## 项目装在中文目录时它输出的是本机 ANSI 代码页字节（GBK/CP936），R 以 UTF-8
## 读进来就是「非法多字节串」——nchar()/gsub() 都会直接抛错，把健康检查带崩。
## 这里统一把非法字节替换成 '?'：只影响日志预览/JSON 摘要，原始 stdout/stderr
## 文件仍按字节原样落盘，可随时查看。
.pv_safe_text <- function(x) {
  s <- paste(as.character(x), collapse = "\n")
  good <- tryCatch(!is.na(nchar(s, type = "chars", allowNA = TRUE)),
                   error = function(e) FALSE)
  if (isTRUE(good)) return(s)
  s2 <- tryCatch(iconv(s, from = "UTF-8", to = "UTF-8", sub = "?"),
                 error = function(e) NA_character_)
  if (is.na(s2)) s2 <- tryCatch(iconv(s, from = "", to = "UTF-8", sub = "?"),
                                error = function(e) NA_character_)
  if (is.na(s2)) s2 <- "[undecodable bytes]"
  s2
}

.pv_jstr <- function(x) {
  s <- .pv_safe_text(x)
  s <- gsub("\\", "\\\\", s, fixed = TRUE)
  s <- gsub("\"", "\\\"", s, fixed = TRUE)
  s <- gsub("\n", "\\n", s, fixed = TRUE)
  s <- gsub("\r", "\\r", s, fixed = TRUE)
  s <- gsub("\t", "\\t", s, fixed = TRUE)
  paste0("\"", s, "\"")
}

.pv_json_line <- function(lst) {
  parts <- vapply(names(lst), function(k) {
    v <- lst[[k]]
    key <- .pv_jstr(k)
    if (is.null(v)) return(paste0(key, ":null"))
    if (length(v) == 1L && is.logical(v))
      return(paste0(key, ":", if (isTRUE(v)) "true" else if (isFALSE(v)) "false" else "null"))
    if (length(v) == 1L && is.numeric(v) && !is.na(v))
      return(paste0(key, ":", format(v, scientific = FALSE, trim = TRUE)))
    if (length(v) != 1L || is.list(v))
      return(paste0(key, ":[", paste(vapply(as.list(v), .pv_jstr, ""), collapse = ","), "]"))
    paste0(key, ":", .pv_jstr(v))
  }, "")
  paste0("{", paste(parts, collapse = ","), "}")
}

.pv_tail_file <- function(p, n = .PV_TOOLS_CFG$log_preview_chars) {
  if (is.null(p) || length(p) != 1L || !file.exists(p)) return("")
  ## 超时被杀的 Windows 子进程可能仍短暂持有 stdout/stderr 句柄，
  ## 读不到时静默返回空串即可（全文仍在文件里，日志记录了路径）。
  s <- tryCatch(suppressWarnings(
    paste(readLines(p, warn = FALSE, encoding = "UTF-8"), collapse = "\n")),
    error = function(e) "")
  s <- .pv_safe_text(s)
  k <- nchar(s, type = "chars", allowNA = TRUE)
  if (is.na(k)) return("[log contains undecodable bytes; see file]")
  if (k > n) paste0("[truncated] ...", substr(s, k - n + 1L, k)) else s
}

## 公开：pv_tool_log(record, task_dir)
##   record 为 list；自动补时间戳；追加写入 <task_dir>/tool_log.jsonl
##
## 注意：这里必须用 writeLines(con, useBytes=) 而不是 cat(..., useBytes=TRUE)。
## cat() 没有 useBytes 参数，多写一个 useBytes=TRUE 会被当成「要打印的第三个对象」，
## 结果每行末尾多出一个 TRUE，下一行开头就变成 "TRUE{...}"，整份 JSONL 不再是
## 合法 JSON 行（阶段 G 用日志核对命令行参数时才发现；阶段 D/E 的日志同样受影响）。
pv_tool_log <- function(record, task_dir) {
  if (!dir.exists(task_dir)) dir.create(task_dir, recursive = TRUE, showWarnings = FALSE)
  rec <- c(list(ts = format(Sys.time(), "%Y-%m-%dT%H:%M:%OS3")), record)
  line <- tryCatch(.pv_json_line(rec), error = function(e) paste("LOG_ENCODE_ERROR", conditionMessage(e)))
  p <- file.path(task_dir, .PV_TOOLS_CFG$log_file)
  con <- tryCatch(file(p, open = "a"), error = function(e) NULL)
  if (!is.null(con)) {
    on.exit(close(con), add = TRUE)
    writeLines(line, con, useBytes = TRUE)
  } else {
    ## 兜底：连接打不开时退回 cat()（不带 useBytes，避免再污染内容）
    cat(line, "\n", sep = "", file = p, append = TRUE)
  }
  invisible(line)
}

## -----------------------------------------------------------------------------
## 5. 输入校验（无效 FASTA 必须自己拦住，MAFFT 官方脚本会静默 exit=0）
## -----------------------------------------------------------------------------

## 公开：pv_validate_fasta(path, min_seqs = 2, allow_gaps = TRUE, label = NULL)
##   硬错误：文件缺失/空、无 > 头、序列数不足、空序列、非法字符、ID 重复
##   警告  ：疑似核酸序列、含 U（RNA）、极短序列
pv_validate_fasta <- function(path, min_seqs = 2L, allow_gaps = TRUE, label = NULL) {
  errs <- character(0); warns <- character(0)
  tag <- if (is.null(label)) basename(path) else label
  if (!file.exists(path)) {
    return(list(ok = FALSE, errors = sprintf("[INPUT_MISSING] %s 不存在：%s", tag, path),
                warnings = character(0), n_seq = 0L, ids = character(0), path = path))
  }
  if (isTRUE(file.info(path)$size <= 0)) {
    return(list(ok = FALSE, errors = sprintf("[INPUT_MISSING] %s 是空文件", tag),
                warnings = character(0), n_seq = 0L, ids = character(0), path = path))
  }
  ln <- tryCatch(readLines(path, warn = FALSE, encoding = "UTF-8"),
                 error = function(e) character(0))
  if (!length(ln)) errs <- c(errs, sprintf("%s 无法读取或非文本 FASTA", tag))
  hdr <- grep("^>", ln, value = FALSE)
  if (!length(hdr)) errs <- c(errs, sprintf("%s 没有以 > 开头的序列头，不是 FASTA", tag))
  ids <- character(0); seqs <- character(0)
  if (length(hdr)) {
    ends <- c(hdr[-1L] - 1L, length(ln))
    for (i in seq_along(hdr)) {
      h <- ln[hdr[i]]
      id <- sub("^>\\s*", "", h)
      id <- strsplit(trimws(id), "[ \t]")[[1L]][1L]
      ids <- c(ids, id)
      body <- if (ends[i] >= hdr[i] + 1L) ln[(hdr[i] + 1L):ends[i]] else character(0)
      seqs <- c(seqs, paste(gsub("\\s", "", paste(body, collapse = "")), collapse = ""))
    }
    if (length(ids) < min_seqs)
      errs <- c(errs, sprintf("%s 只有 %d 条序列，构建/搜索至少需要 %d 条",
                              tag, length(ids), min_seqs))
    if (any(!nzchar(ids)))
      errs <- c(errs, sprintf("%s 存在空的序列 ID", tag))
    dup <- unique(ids[duplicated(ids)])
    if (length(dup)) errs <- c(errs, sprintf("%s 存在重复 ID：%s", tag, paste(head(dup, 5), collapse = ", ")))
    if (any(!nzchar(seqs)))
      errs <- c(errs, sprintf("%s 存在空序列（%d 条）", tag, sum(!nzchar(seqs))))
    legal <- paste0("^[ACDEFGHIKLMNPQRSTVWYBXZJUO*", if (isTRUE(allow_gaps)) "\\-" else "", "]+$")
    bad <- which(nzchar(seqs) & !grepl(legal, toupper(seqs)))
    if (length(bad))
      errs <- c(errs, sprintf("%s 第 %s 条序列含非法字符（不是蛋白 FASTA）",
                              tag, paste(head(bad, 5), collapse = ",")))
    ## 疑似核酸：仅 ACGTN 且长度 > 50
    nuc <- which(nzchar(seqs) & nchar(seqs) > 50 &
                   grepl("^[ACGTN]+$", toupper(seqs)))
    if (length(nuc))
      warns <- c(warns, sprintf("%s 第 %s 条疑似核酸序列（仅 ACGTN），请确认输入是蛋白 FASTA",
                                tag, paste(head(nuc, 3), collapse = ",")))
    if (any(grepl("U", toupper(seqs))))
      warns <- c(warns, sprintf("%s 含 U（RNA / 非标准氨基酸），请人工复核", tag))
    short <- sum(nzchar(seqs) & nchar(seqs) < 10)
    if (short > 0L) warns <- c(warns, sprintf("%s 有 %d 条短于 10 aa 的序列", tag, short))
  }
  list(ok = length(errs) == 0L, errors = errs, warnings = warns,
       n_seq = length(ids), ids = ids, path = path)
}

## -----------------------------------------------------------------------------
## 6. 健康检查（文件 / DLL / 架构 / 真实进程 / 版本，绝不只看文件存在）
## -----------------------------------------------------------------------------

.pv_hmmer_version <- function(exe) {
  o <- tempfile("pv_hmm_o_"); e <- tempfile("pv_hmm_e_")
  on.exit(unlink(c(o, e)), add = TRUE)
  st <- tryCatch(suppressWarnings(system2(exe, "-h", stdout = o, stderr = e, wait = TRUE, timeout = 60)),
                 error = function(err) NA_integer_)
  txt <- paste(c(.pv_tail_file(o, 20000L), .pv_tail_file(e, 20000L)), collapse = "\n")
  m <- regmatches(txt, regexpr("HMMER\\s+[0-9]+\\.[0-9]+(\\.[0-9]+)?", txt))
  list(status = st, version = if (length(m)) sub("^HMMER\\s+", "", m) else NA_character_,
       raw = txt)
}

## 临时设置环境变量并返回恢复函数（仅 HMMER 等需要时用；system2 的 env 参数
## 在 Windows 上会把 "NAME=value" 当作命令行参数插入，不可用于设置环境变量）。
.pv_with_env <- function(vars) {
  nms <- names(vars)
  old <- Sys.getenv(nms, names = TRUE, unset = NA_character_)
  do.call(Sys.setenv, as.list(vars))
  function() {
    for (n in nms) {
      v <- old[[n]]
      if (is.na(v)) Sys.unsetenv(n) else do.call(Sys.setenv, setNames(list(v), n))
    }
  }
}

## MAFFT 的环境变量完全由随包的 pv_mafft 脚本用 `env -i` 在子进程内部设置，
## R 侧不修改任何环境变量，尤其不碰用户的 PATH。
## 原因（阶段 D 实测）：MAFFT 官方脚本退出时 `rm -rf $TMPFILE` 带 while-true
## 重试；若 PATH 混入第三方 rm shim 就会无限重试到超时。R 侧 Sys.setenv(PATH=)
## 与脚本内 export PATH= 都不足以隔离 MSYS bash 对宿主环境 PATH 的吸收，
## 只有 `env -i` 起全新空环境才可靠。
.pv_mafft_version <- function(root = pv_get_root()) {
  cfg <- .PV_TOOLS_CFG
  bash <- tryCatch(pv_get_tool_path("mafft_bash", root = root), error = function(e) NULL)
  wrp  <- tryCatch(pv_get_tool_path("mafft_wrapper", root = root), error = function(e) NULL)
  if (is.null(bash) || is.null(wrp))
    return(list(status = NA_integer_, version = NA_character_,
                raw = "bash.exe or pv_mafft missing"))
  o <- tempfile("pv_mf_o_"); e <- tempfile("pv_mf_e_")
  on.exit(unlink(c(o, e)), add = TRUE)
  st <- tryCatch(suppressWarnings(
    system2(bash, c(cfg$mafft_script, "--version"),
            stdout = o, stderr = e, wait = TRUE, timeout = 180)),
    error = function(err) NA_integer_, warning = function(w) NA_integer_)
  txt <- paste(c(.pv_tail_file(o, 20000L), .pv_tail_file(e, 20000L)), collapse = "\n")
  m <- regmatches(txt, regexpr("v[0-9]+\\.[0-9]+", txt))
  list(status = st, version = if (length(m)) sub("^v", "", m) else NA_character_, raw = txt)
}

## 公开：pv_check_external_tools(deep = TRUE, root = pv_get_root())
##   deep = TRUE  额外启动真实进程取版本（首次约 5-8 秒，MAFFT 要初始化 MSYS）
##   deep = FALSE 只做文件 / DLL / 架构检查（适合 Shiny 启动时的快速检查）
##   返回 data.frame：tool / expected_version / detected_version / available /
##                    status / message / executable_path
##   附带属性：os / arch / root / missing_files / elapsed_sec / all_ok
pv_check_external_tools <- function(deep = TRUE, root = pv_get_root()) {
  t0 <- Sys.time()
  cfg <- .PV_TOOLS_CFG
  os_name <- Sys.info()[["sysname"]]
  ## PROCESSOR_ARCHITECTURE 在部分启动方式（Git Bash / 服务进程）下未设置，
  ## 不能作为唯一判据；以 R 自身的指针宽度 + Sys.info()$machine 为主。
  arch_ok <- .Machine$sizeof.pointer == 8L &&
    (grepl("x86[-_]64|aarch64|amd64", tolower(Sys.info()[["machine"]])) ||
     toupper(Sys.getenv("PROCESSOR_ARCHITECTURE", unset = "")) %in%
       c("AMD64", "ARM64", "IA64"))
  is_win <- identical(tolower(os_name), "windows") || identical(.Platform$OS.type, "windows")

  missing <- character(0)
  hm_paths <- tryCatch(pv_tools_layout(root)$hmmer, error = function(e) setNames(character(0), character(0)))
  for (nm in cfg$hmmer_required) {
    p <- unname(.pv_or(hm_paths[[nm]], ""))
    if (!nzchar(p) || !file.exists(p)) missing <- c(missing, .pv_or(p, nm))
  }
  for (nm in c("mafft", "mafft_bash", "mafft_lib", "mafft_wrapper")) {
    p <- tryCatch(pv_get_tool_path(nm, must_exist = FALSE, root = root), error = function(e) "")
    if (!nzchar(p) || !file.exists(p)) missing <- c(missing, sprintf("%s (%s)", nm, p))
  }
  for (d in pv_tools_layout(root)$mafft_dlls) {
    if (!file.exists(d)) missing <- c(missing, basename(d))
  }
  ## 官方脚本与随包统一入口
  if (!file.exists(.pv_tool_join(root, file.path(cfg$mafft_rel, cfg$mafft_official))))
    missing <- c(missing, cfg$mafft_official)

  hv <- list(status = NA_integer_, version = NA_character_, raw = "")
  mv <- list(status = NA_integer_, version = NA_character_, raw = "")
  if (isTRUE(deep) && !length(missing)) {
    hb <- tryCatch(pv_get_tool_path(cfg$version_probe_hmm, root = root), error = function(e) NULL)
    if (!is.null(hb)) hv <- .pv_hmmer_version(hb)
    mv <- .pv_mafft_version(root)
  }

  row <- function(tool, expected, detected, available, status, message, exe) {
    data.frame(tool = tool, expected_version = expected,
               detected_version = if (is.na(detected)) "" else detected,
               available = available, status = status, message = message,
               executable_path = exe, stringsAsFactors = FALSE)
  }
  hm_exe <- tryCatch(pv_get_tool_path(cfg$version_probe_hmm, must_exist = FALSE, root = root),
                     error = function(e) "")
  mf_bat <- tryCatch(pv_get_tool_path("mafft", must_exist = FALSE, root = root),
                     error = function(e) "")

  hm_ok <- !length(missing) && (isTRUE(deep) && identical(hv$version, cfg$hmmer_version) &&
                                  isTRUE(hv$status == 0))
  mf_ok <- !length(missing) && (isTRUE(deep) && identical(mv$version, cfg$mafft_version) &&
                                  isTRUE(mv$status == 0))
  if (!isTRUE(deep)) { hm_ok <- !length(missing); mf_ok <- !length(missing) }

  msg_h <- if (length(missing)) paste0("缺失 ", length(missing), " 个文件：",
                                       paste(head(basename(missing), 4), collapse = ", "))
           else if (!isTRUE(deep)) "文件与运行库齐全（未做真实进程探测）"
           else if (hm_ok) "PE 可启动，版本符合预期" else
             sprintf("版本探测异常 status=%s version=%s", hv$status, hv$version)
  msg_m <- if (length(missing)) "见 HMMER 行的缺失清单"
           else if (!isTRUE(deep)) "文件与运行库齐全（未做真实进程探测）"
           else if (mf_ok) "MSYS 脚本可启动，版本符合预期" else
             sprintf("版本探测异常 status=%s version=%s", mv$status, mv$version)

  df <- rbind(
    row("hmmer", cfg$hmmer_version, hv$version, hm_ok,
        if (hm_ok) "OK" else "ERROR", msg_h, hm_exe),
    row("mafft", cfg$mafft_version, mv$version, mf_ok,
        if (mf_ok) "OK" else "ERROR", msg_m, mf_bat)
  )
  ## 环境行（OS / 架构）也纳入同一张表，便于一次看全
  df <- rbind(
    row("platform", paste0("Windows/x64"), paste0(os_name, if (arch_ok) "/x64" else "/?"),
        is_win && arch_ok, if (is_win && arch_ok) "OK" else "ERROR",
        if (!is_win) .PV_TOOL_ERRORS[["UNSUPPORTED_OS"]] else
          if (!arch_ok) .PV_TOOL_ERRORS[["UNSUPPORTED_ARCH"]] else "Windows x64 原生环境",
        ""),
    df)

  ## 工作根可用性：deep 模式额外用随包 MSYS mkdir.exe 真跑一次（阶段 D 实测
  ## 有些机器的安全策略禁止 MSYS 进程在系统盘建目录，单看 R 能否写会漏判）。
  wr <- if (isTRUE(deep) && !length(missing)) tryCatch(.pv_work_root(root), error = function(e) NA_character_) else NA_character_
  wr_ok <- if (is.na(wr)) NA else pv_msys_can_create(wr, root)

  attr(df, "os") <- os_name
  attr(df, "arch") <- if (arch_ok) "x64" else "unknown"
  attr(df, "root") <- root
  attr(df, "missing_files") <- missing
  attr(df, "deep") <- isTRUE(deep)
  attr(df, "work_root") <- wr
  attr(df, "work_root_msys_ok") <- wr_ok
  attr(df, "work_root_report") <- tryCatch(pv_work_root_report(), error = function(e) NULL)
  attr(df, "elapsed_sec") <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  attr(df, "all_ok") <- is_win && arch_ok && !length(missing) && hm_ok && mf_ok &&
    (!isTRUE(deep) || !isFALSE(wr_ok))
  class(df) <- c("pv_tools_check", "data.frame")
  df
}

## -----------------------------------------------------------------------------
## 7. 统一运行接口
## -----------------------------------------------------------------------------

.pv_fail <- function(res, code, msg) {
  res$ok <- FALSE
  res$error <- code
  res$message <- paste0("[", code, "] ", .pv_or(.PV_TOOL_ERRORS[[code]], code), "：", msg)
  res
}

## MAFFT 参数固化：把绝对路径参数复制到任务目录并换成纯文件名。
## 阶段 C 结论：官方脚本只认「Windows 绝对路径」或「纯文件名」；含空格的绝对路径必失败，
## MSYS 风格 /d/... 与 ../.. 相对路径也失败。cwd 设为任务目录 + 纯文件名是唯一稳妥解。
.pv_stage_mafft_args <- function(args, wd, out_file = NULL, out_arg = "--out") {
  staged <- character(0)
  args <- as.character(args)
  for (i in seq_along(args)) {
    a <- args[i]
    ## 顺序很重要：先把「存在的绝对路径」自动 stage 成纯文件名（父目录含中文/空格
    ## 也不影响，因为脚本只看 pure filename），再对最终参数做空格检查。
    ## 若先查空格，则任何位于中文/空格目录下的输入都会被误拒。
    if (grepl("[/\\\\]", a) && !identical(a, .PV_TOOLS_CFG$mafft_script)) {
      if (file.exists(a)) {
        nm <- basename(a)
        target <- file.path(wd, nm)
        same <- identical(normalizePath(a, winslash = "/", mustWork = FALSE),
                          normalizePath(target, winslash = "/", mustWork = FALSE))
        if (!same) {
          if (file.exists(target)) {
            nm <- paste0("in", length(staged) + 1L, "_", basename(a))
            target <- file.path(wd, nm)
          }
          ## 输入本来就在任务目录时 same=TRUE，绝不做自拷贝（file.copy 会报错）
          file.copy(a, target, overwrite = TRUE)
          staged <- c(staged, nm)
        }
        args[i] <- nm
      } else if (i > 1L && identical(args[i - 1L], out_arg)) {
        ## --out 的输出文件：允许绝对路径，但改成纯文件名由脚本写到任务目录
        args[i] <- basename(a)
      } else {
        return(list(ok = FALSE, error = "MAFFT_PATH_UNSAFE",
                    message = sprintf("MAFFT 参数含目录分隔符且文件不存在：%s。请把输入放进任务目录并用纯文件名。", a)))
      }
    }
    ## 最终传给脚本的参数一律不得含空格（官方脚本对参数未加引号，含空格必失败）。
    ## 不尝试引号拼接 —— 未经测试的方式禁止进入正式代码。
    if (grepl("[ ]", args[i])) {
      return(list(ok = FALSE, error = "MAFFT_PATH_UNSAFE",
                  message = sprintf("MAFFT 参数含空格，无法安全传递：%s", args[i])))
    }
  }
  ## 输出：优先 --out，不依赖 shell 重定向。
  ## 官方脚本用 `while [ $# -gt 1 ]` 解析选项，把「最后一个参数」当输入文件；
  ## 因此 --out 及其值必须插到参数最前面，绝不能追加到末尾，否则输入文件会被
  ## 当成未知选项（实测报 "Unknown option: ref.faa"）。
  out_name <- NULL
  if (!is.null(out_file)) {
    out_name <- basename(out_file)
    if (!any(args == out_arg)) args <- c(out_arg, out_name, args)
  } else {
    k <- match(out_arg, args)
    if (!is.na(k) && k < length(args)) out_name <- args[k + 1L]
  }
  ## 温和断言：最后一个参数应是输入文件（不是选项、不含路径分隔符/空格）
  if (length(args)) {
    last <- args[length(args)]
    if (grepl("^--", last) || grepl("[/\\\\ ]", last)) {
      return(list(ok = FALSE, error = "MAFFT_PATH_UNSAFE",
                  message = sprintf(
                    "MAFFT 要求输入文件是最后一个参数且为纯文件名，当前最后是：%s", last)))
    }
  }
  list(ok = TRUE, args = args, staged = staged, out_name = out_name)
}

## 公开：pv_run_external()
##   tool      : HMMER 逻辑名或 "mafft"
##   args      : 字符向量参数（逐项传给 system2，不做命令行拼接，避免注入）
##   wd        : 工作目录；MAFFT 强制为任务目录（未给则自动创建）
##   stdout_file / stderr_file : 留空则自动落在任务目录
##   timeout   : 秒，0 表示不限；默认 .PV_TOOLS_CFG$default_timeout
##   task_id   : 任务标识，用于目录隔离与日志
##   out_file  : 期望的输出文件名（MAFFT 自动转 --out；HMMER 用于检查产物）
##   input_files : 需预先复制到任务目录的输入文件（绝对路径向量）
##   expect_output : 是否校验输出文件存在且非空
##   cancel_file : 取消标记路径；或 cancel_check 回调（步骤级取消）
##   validate_fasta : 需要按 FASTA 校验的输入文件（走 pv_validate_fasta）
##
##   返回结构化 list：ok / error / message / status / timed_out / cancelled /
##                    command / args / wd / elapsed_sec / stdout_file / stderr_file /
##                    stdout / stderr / output_files / tool / tool_version / task_id ...
##
##   cancel_poll_ms（阶段 E 新增，默认 NULL = 原来的纯同步路径，行为完全不变）：
##     给正数时启用「进程级取消」：工具在一个带 PID 记录的 R 子进程里执行，
##     父进程按该间隔轮询 cancel 标记 / cancel_check；命中后用 Windows
##     taskkill /F /T /PID 杀掉整棵进程树。默认 NULL 时阶段 D 的 19 项验收
##     与所有既有调用走的行代码一字未变。
pv_run_external <- function(tool, args = character(), wd = NULL,
                            stdout_file = NULL, stderr_file = NULL,
                            timeout = .PV_TOOLS_CFG$default_timeout,
                            task_id = NULL, out_file = NULL,
                            input_files = character(),
                            expect_output = !is.null(out_file),
                            cancel_file = NULL, cancel_check = NULL,
                            validate_fasta = character(),
                            root = pv_get_root(), cancel_poll_ms = NULL) {
  cfg <- .PV_TOOLS_CFG
  t0 <- Sys.time()
  is_mafft <- identical(tool, "mafft")

  ## --- 工作目录（每个任务独立）---
  if (is.null(wd) || !nzchar(wd)) wd <- pv_get_task_tmpdir(task_id, root = root)
  if (!dir.exists(wd)) dir.create(wd, recursive = TRUE, showWarnings = FALSE)
  wd <- normalizePath(wd, winslash = "/", mustWork = FALSE)
  tid <- .pv_or(attr(wd, "task_id"), .pv_or(task_id, basename(wd)))

  ## --- 阶段 E：进程级取消（可选分支；默认 NULL 时完全不进入）-----------------
  ## 绝不绕过本模块：子进程里仍然调用 pv_run_external() 的同步路径。
  if (!is.null(cancel_poll_ms) && length(cancel_poll_ms) == 1L &&
      is.numeric(cancel_poll_ms) && !is.na(cancel_poll_ms) && cancel_poll_ms > 0) {
    return(.pv_run_external_async(
      tool = tool, args = args, wd = wd, stdout_file = stdout_file,
      stderr_file = stderr_file, timeout = timeout, task_id = tid,
      out_file = out_file, input_files = input_files,
      expect_output = expect_output, cancel_file = cancel_file,
      cancel_check = cancel_check, validate_fasta = validate_fasta,
      root = root, cancel_poll_ms = cancel_poll_ms))
  }

  res <- list(
    ok = FALSE, error = NULL, message = "", tool = tool,
    tool_version = NA_character_, task_id = tid,
    executable = "", command = "", args = as.character(args), wd = wd,
    started = format(t0, "%Y-%m-%dT%H:%M:%OS3"), finished = NA_character_,
    elapsed_sec = NA_real_, status = NA_integer_,
    stdout_file = "", stderr_file = "", stdout = "", stderr = "",
    output_files = character(0), staged_files = character(0),
    timed_out = FALSE, cancelled = FALSE,
    log_file = file.path(wd, cfg$log_file)
  )

  ## --- 前置：取消检查 ---
  cf <- if (!is.null(cancel_file)) cancel_file else file.path(wd, cfg$cancel_file)
  cancelled <- .pv_is_cancelled(wd) || file.exists(cf) ||
    (is.function(cancel_check) && isTRUE(tryCatch(cancel_check(), error = function(e) FALSE)))
  if (cancelled) {
    res$cancelled <- TRUE
    res <- .pv_fail(res, "CANCELLED", "任务在启动前已标记取消")
    pv_tool_log(list(event = "run", task_id = tid, tool = tool, ok = FALSE,
                     error = res$error, message = res$message, wd = wd), wd)
    return(res)
  }

  ## --- 前置：目录可写 ---
  if (!.pv_dir_writable(wd)) {
    res <- .pv_fail(res, "DIR_NOT_WRITABLE", wd)
    pv_tool_log(list(event = "run", task_id = tid, tool = tool, ok = FALSE,
                     error = res$error, message = res$message, wd = wd), wd)
    return(res)
  }

  ## --- 前置：输入文件 ---
  if (length(input_files)) {
    for (f in input_files) {
      if (!file.exists(f)) {
        res <- .pv_fail(res, "INPUT_MISSING", f)
        pv_tool_log(list(event = "run", task_id = tid, tool = tool, ok = FALSE,
                         error = res$error, message = res$message), wd)
        return(res)
      }
      nm <- basename(f)
      same <- identical(normalizePath(f, winslash = "/", mustWork = FALSE),
                        normalizePath(file.path(wd, nm), winslash = "/", mustWork = FALSE))
      if (!same) {
        file.copy(f, file.path(wd, nm), overwrite = TRUE)
        res$staged_files <- c(res$staged_files, nm)
      }
    }
  }

  ## --- 前置：FASTA 校验（不依赖 MAFFT 返回码）---
  if (length(validate_fasta)) {
    for (f in validate_fasta) {
      fp <- if (file.exists(f)) f else file.path(wd, basename(f))
      v <- pv_validate_fasta(fp, min_seqs = 1L)
      if (!isTRUE(v$ok)) {
        res <- .pv_fail(res, "INVALID_FASTA", paste(v$errors, collapse = "; "))
        pv_tool_log(list(event = "run", task_id = tid, tool = tool, ok = FALSE,
                         error = res$error, message = res$message,
                         fasta = fp, n_seq = v$n_seq), wd)
        return(res)
      }
    }
  }

  ## --- 解析可执行程序与环境 ---
  command <- ""; final_args <- as.character(args); env_vars <- NULL; out_name <- NULL
  if (is_mafft) {
    ## MAFFT 官方脚本要 `mktemp -dt` 建临时目录；先用随包 MSYS mkdir.exe 真跑一次。
    ## 若被安全策略拒绝，直接给出可诊断的错误，而不是等到一堆
    ## "Permission denied / pre: Permission denied" 之后报成 NONZERO_EXIT。
    if (isFALSE(pv_msys_can_create(wd, root))) {
      rep <- tryCatch(pv_work_root_report(), error = function(e) NULL)
      res <- .pv_fail(res, "MSYS_TMP_BLOCKED",
        sprintf("任务目录 %s 不允许随包 MSYS 进程建立临时目录；请设置环境变量 PV_WORK_ROOT 指向允许 MAFFT 写入的目录（例如另一块本地磁盘）。已试候选：%s",
                wd, paste(vapply(rep, function(z) sprintf("%s[msys=%s]", z$dir,
                          paste(z$msys_can_create, collapse = "")), ""), collapse = " / ")))
      pv_tool_log(list(event = "run", task_id = tid, tool = tool, ok = FALSE,
                       error = res$error, message = res$message, wd = wd,
                       work_root_report = rep), wd)
      return(res)
    }
    command <- tryCatch(pv_get_tool_path("mafft_bash", root = root),
                        error = function(e) { res$message <<- conditionMessage(e); "" })
    if (!nzchar(command)) {
      res <- .pv_fail(res, "TOOL_MISSING", res$message)
      pv_tool_log(list(event = "run", task_id = tid, tool = tool, ok = FALSE,
                       error = res$error, message = res$message), wd)
      return(res)
    }
    st <- .pv_stage_mafft_args(final_args, wd, out_file = out_file)
    if (!isTRUE(st$ok)) {
      res <- .pv_fail(res, st$error, st$message)
      pv_tool_log(list(event = "run", task_id = tid, tool = tool, ok = FALSE,
                       error = res$error, message = res$message), wd)
      return(res)
    }
    final_args <- c(cfg$mafft_script, st$args)
    res$staged_files <- c(res$staged_files, st$staged)
    out_name <- st$out_name
    ## 不改 R 侧任何环境变量（尤其不改用户 PATH）：pv_mafft 用 env -i 在
    ## 子进程内构造隔离环境，这是阶段 D 实测唯一可靠的做法。
    env_vars <- NULL
    res$tool_version <- cfg$mafft_version
  } else {
    command <- tryCatch(pv_get_tool_path(tool, root = root),
                        error = function(e) { res$message <<- conditionMessage(e); "" })
    if (!nzchar(command)) {
      res <- .pv_fail(res, "TOOL_MISSING", res$message)
      pv_tool_log(list(event = "run", task_id = tid, tool = tool, ok = FALSE,
                       error = res$error, message = res$message), wd)
      return(res)
    }
    res$tool_version <- cfg$hmmer_version
    if (!is.null(out_file)) out_name <- basename(out_file)
  }

  ## 输出文件：HMMER 的 --domtblout 等参数若给了绝对路径，保持原样（HMMER 原生支持）
  so <- if (is.null(stdout_file) || !nzchar(stdout_file))
    file.path(wd, paste0(tid, "_", tool, ".stdout")) else stdout_file
  se <- if (is.null(stderr_file) || !nzchar(stderr_file))
    file.path(wd, paste0(tid, "_", tool, ".stderr")) else stderr_file
  if (!grepl("[/\\\\]", so)) so <- file.path(wd, so)
  if (!grepl("[/\\\\]", se)) se <- file.path(wd, se)

  res$executable <- command
  res$args <- final_args
  res$command <- paste(c(shQuote(command), final_args), collapse = " ")  # 仅日志，不用于执行
  res$stdout_file <- so
  res$stderr_file <- se

  ## --- 执行：setwd + Sys.setenv，均在 on.exit 恢复 ---
  old_wd <- getwd()
  restore_env <- if (!is.null(env_vars)) .pv_with_env(env_vars) else function() NULL
  on.exit({ restore_env(); setwd(old_wd) }, add = TRUE)
  setwd(wd)

  warn_msg <- NULL
  status <- tryCatch(
    withCallingHandlers(
      suppressWarnings(system2(command, final_args, stdout = so, stderr = se,
                               wait = TRUE, timeout = as.integer(timeout))),
      warning = function(w) { warn_msg <<- conditionMessage(w); invokeRestart("muffleWarning") }),
    error = function(e) { warn_msg <<- conditionMessage(e); NA_integer_ })

  t1 <- Sys.time()
  res$status <- status
  res$finished <- format(t1, "%Y-%m-%dT%H:%M:%OS3")
  res$elapsed_sec <- as.numeric(difftime(t1, t0, units = "secs"))
  res$stdout <- .pv_tail_file(so)
  res$stderr <- .pv_tail_file(se)

  ## --- 判定 ---
  ## R 4.6 在 Windows 上发起 system2(timeout=) 超时后并不总是抛 warning，
  ## 有时只返回非零退出码；因此同时用「耗时接近 timeout」做判据。
  warn_timeout <- !is.null(warn_msg) &&
    grepl("timeout|timed out|elapsed|time limit", tolower(warn_msg))
  elapsed_timeout <- is.numeric(timeout) && timeout > 0 &&
    is.finite(res$elapsed_sec) && res$elapsed_sec >= max(0.8 * timeout, timeout - 1) &&
    !isTRUE(status == 0L) && !is.na(status)
  is_timeout <- isTRUE(warn_timeout) || isTRUE(elapsed_timeout)
  if (isTRUE(is_timeout)) {
    res$timed_out <- TRUE
    res <- .pv_fail(res, "TIMEOUT",
                    sprintf("超过 %s 秒（实测 %.1f 秒，status=%s；%s）",
                            timeout, res$elapsed_sec, status,
                            .pv_or(warn_msg, "进程被超时中断")))
  } else if (is.na(status)) {
    res <- .pv_fail(res, "START_FAILED", .pv_or(warn_msg, "system2 未能启动进程"))
  } else if (!isTRUE(status == 0L)) {
    res <- .pv_fail(res, "NONZERO_EXIT",
                    sprintf("退出码 %s；stderr 尾部：%s", status,
                            substr(res$stderr, max(1, nchar(res$stderr) - 400L), nchar(res$stderr))))
  } else if (isTRUE(expect_output) && !is.null(out_name)) {
    op <- file.path(wd, out_name)
    if (!file.exists(op) || isTRUE(file.info(op)$size <= 0)) {
      res <- .pv_fail(res, "EMPTY_OUTPUT", sprintf("输出文件为空或不存在：%s", op))
    } else {
      res$output_files <- op
      res$ok <- TRUE
      res$message <- "OK"
    }
  } else {
    res$ok <- TRUE
    res$message <- "OK"
  }

  ## stdout/stderr 全文已落盘；日志记路径 + 尾部摘要，避免日志膨胀
  if (is_mafft && grepl(cfg$mafft_wsl_notice, res$stderr, fixed = TRUE)) {
    res$message <- paste0(res$message,
      "；[注] MAFFT 官方脚本 stderr 含 WSL 宣传文字，运行时并未调用 WSL")
  }
  pv_tool_log(list(
    event = "run", task_id = tid, tool = tool, tool_version = res$tool_version,
    executable = res$executable, args = final_args, command = res$command,
    wd = wd, input_files = as.list(input_files), staged_files = as.list(res$staged_files),
    started = res$started, finished = res$finished, elapsed_sec = res$elapsed_sec,
    status = status, ok = res$ok, error = res$error, message = res$message,
    stdout_file = so, stderr_file = se,
    stdout = res$stdout, stderr = res$stderr,
    output_files = as.list(res$output_files),
    timed_out = res$timed_out, cancelled = res$cancelled
  ), wd)
  res
}

## -----------------------------------------------------------------------------
## 8. 进程级取消（阶段 E）
## -----------------------------------------------------------------------------
## 背景：R 4.6 / Windows 的 system2(wait = TRUE) 是阻塞调用，
## system2(wait = FALSE) 只返回 0L，拿不到子进程 PID（阶段 E 开工前已实测确认）。
## 因此阶段 D 只能做「步骤级取消」。
##
## 这里在**同一管理模块内部**实现真正的进程级取消，不绕过 pv_run_external()：
##   * 工具仍由 pv_run_external() 的同步路径执行，只是搬到一个 R 子进程里；
##   * 子进程启动时把自己的 PID 写到 pid_file；
##   * 父进程按 cancel_poll_ms 轮询 cancel 标记 / cancel_check() / 超时；
##   * 命中后调用 Windows 自带的 taskkill /F /T /PID 杀掉子进程及其整棵
##     进程树（HMMER PE 或 MAFFT 的 MSYS bash + 后代），并如实返回 CANCELLED；
##   * 只有确实执行了 taskkill 才置 process_killed = TRUE，绝不假装取消成功。
##
## 依赖：仅 R 自带 Rscript.exe 与 Windows 自带 taskkill.exe，
## 均按 R.home() / SystemRoot 定位，**不查 PATH、不装任何软件**。
## 默认 cancel_poll_ms = NULL 时此段代码永不执行，阶段 D 行为零变化。

.pv_rscript_exe <- function() {
  p1 <- file.path(R.home(), "bin", "Rscript.exe")
  if (file.exists(p1)) return(p1)
  p2 <- file.path(R.home("bin"), "Rscript.exe")
  if (file.exists(p2)) return(p2)
  stop("[START_FAILED] 找不到 R 自带的 Rscript.exe，无法启用进程级取消", call. = FALSE)
}

.pv_taskkill_exe <- function() {
  for (base in unique(c(Sys.getenv("SystemRoot", unset = ""),
                        Sys.getenv("WINDIR", unset = ""), "C:/Windows"))) {
    if (!nzchar(base)) next
    p <- file.path(base, "System32", "taskkill.exe")
    if (file.exists(p)) return(normalizePath(p, winslash = "/", mustWork = FALSE))
  }
  NULL
}

.pv_async_worker_source <- function() {
  c(
    "## PanVariome pv_run_external() 进程级取消子进程（自动生成，可留作诊断）",
    "a <- commandArgs(trailingOnly = TRUE)",
    "spec <- readRDS(a[1L])",
    "writeLines(as.character(Sys.getpid()), spec$pid_file)",
    "ok <- tryCatch({",
    "  source(spec$module, encoding = 'UTF-8', local = FALSE)",
    "  res <- do.call(pv_run_external, spec$call)",
    "  saveRDS(res, spec$result_file)",
    "  TRUE",
    "}, error = function(e) {",
    "  saveRDS(list(ok = FALSE, error = 'START_FAILED',",
    "               message = paste('async worker error:', conditionMessage(e)),",
    "               tool = spec$call$tool, task_id = spec$call$task_id, wd = spec$call$wd),",
    "          spec$result_file)",
    "  FALSE",
    "})",
    "writeLines(if (isTRUE(ok)) 'done' else 'error', spec$done_file)"
  )
}

.pv_run_external_async <- function(tool, args, wd, stdout_file, stderr_file,
                                   timeout, task_id, out_file, input_files,
                                   expect_output, cancel_file, cancel_check,
                                   validate_fasta, root, cancel_poll_ms) {
  cfg <- .PV_TOOLS_CFG
  t0 <- Sys.time()
  cf <- if (!is.null(cancel_file)) cancel_file else file.path(wd, cfg$cancel_file)

  ## 启动前已取消：直接返回，不产生任何进程
  pre_cancel <- .pv_is_cancelled(wd) || file.exists(cf) ||
    (is.function(cancel_check) && isTRUE(tryCatch(cancel_check(), error = function(e) FALSE)))
  if (isTRUE(pre_cancel)) {
    r <- list(ok = FALSE, error = "CANCELLED", message = "[CANCELLED] 任务在启动前已标记取消",
              tool = tool, task_id = task_id, wd = wd, cancelled = TRUE,
              timed_out = FALSE, status = NA_integer_, process_killed = FALSE,
              elapsed_sec = 0, stdout_file = "", stderr_file = "",
              output_files = character(0), log_file = file.path(wd, cfg$log_file))
    pv_tool_log(list(event = "run_async", task_id = task_id, tool = tool,
                     ok = FALSE, error = "CANCELLED", wd = wd,
                     process_killed = FALSE), wd)
    return(r)
  }

  stamp <- paste0("pv_async_", format(Sys.time(), "%H%M%S"), "_", Sys.getpid())
  spec_file   <- file.path(wd, paste0(stamp, ".spec.rds"))
  pid_file    <- file.path(wd, paste0(stamp, ".pid"))
  done_file   <- file.path(wd, paste0(stamp, ".done"))
  result_file <- file.path(wd, paste0(stamp, ".result.rds"))
  helper      <- file.path(wd, paste0(stamp, ".worker.R"))
  wout        <- file.path(wd, paste0(stamp, ".worker.stdout"))
  werr        <- file.path(wd, paste0(stamp, ".worker.stderr"))
  for (p in c(spec_file, pid_file, done_file, result_file, wout, werr)) unlink(p)

  ## 子进程的调用参数：与父进程完全一致，只把 cancel_poll_ms 置 NULL 防止递归，
  ## 并把 cancel_check 留在父进程轮询（闭包不可序列化）。
  spec <- list(
    module = file.path(root, "R/external_tools.R"),
    call = list(
      tool = tool, args = as.character(args), wd = wd,
      stdout_file = stdout_file, stderr_file = stderr_file,
      timeout = timeout, task_id = task_id, out_file = out_file,
      input_files = input_files, expect_output = expect_output,
      cancel_file = cancel_file, cancel_check = NULL,
      validate_fasta = validate_fasta, root = root, cancel_poll_ms = NULL
    ),
    pid_file = pid_file, done_file = done_file, result_file = result_file
  )
  saveRDS(spec, spec_file)
  writeLines(.pv_async_worker_source(), helper, useBytes = TRUE)

  rscript <- .pv_rscript_exe()
  st <- tryCatch(suppressWarnings(
    system2(rscript, c(shQuote(helper), shQuote(spec_file)),
            stdout = wout, stderr = werr, wait = FALSE)),
    error = function(e) NA_integer_)
  if (is.na(st)) {
    r <- list(ok = FALSE, error = "START_FAILED",
              message = "[START_FAILED] 无法启动进程级取消子进程",
              tool = tool, task_id = task_id, wd = wd, cancelled = FALSE,
              timed_out = FALSE, status = NA_integer_, process_killed = FALSE,
              elapsed_sec = as.numeric(difftime(Sys.time(), t0, units = "secs")),
              stdout_file = wout, stderr_file = werr,
              output_files = character(0), log_file = file.path(wd, cfg$log_file))
    pv_tool_log(list(event = "run_async", task_id = task_id, tool = tool,
                     ok = FALSE, error = r$error, wd = wd), wd)
    return(r)
  }

  poll <- max(0.05, cancel_poll_ms / 1000)
  tmo <- if (is.numeric(timeout) && length(timeout) == 1L && !is.na(timeout) && timeout > 0) timeout else Inf
  tk <- .pv_taskkill_exe()
  reason <- NULL; killed <- FALSE; killed_pid <- NA_character_

  repeat {
    if (file.exists(done_file)) break
    elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    cancelled <- .pv_is_cancelled(wd) || file.exists(cf) ||
      (is.function(cancel_check) &&
         isTRUE(tryCatch(cancel_check(), error = function(e) FALSE)))
    if (isTRUE(cancelled)) { reason <- "CANCELLED"; break }
    if (is.finite(tmo) && elapsed >= tmo) { reason <- "TIMEOUT"; break }
    Sys.sleep(poll)
  }

  if (!is.null(reason)) {
    ## 等 PID 文件出现（最多 2 秒），再杀整棵进程树
    for (i in seq_len(20L)) {
      if (file.exists(pid_file)) break
      Sys.sleep(0.1)
    }
    if (file.exists(pid_file)) {
      killed_pid <- tryCatch(readLines(pid_file, warn = FALSE)[1L], error = function(e) NA_character_)
      if (!is.null(tk) && !is.na(killed_pid) && grepl("^[0-9]+$", killed_pid)) {
        out <- tryCatch(suppressWarnings(
          system2(tk, c("/F", "/T", "/PID", killed_pid),
                  stdout = TRUE, stderr = TRUE, wait = TRUE, timeout = 30)),
          error = function(e) paste("taskkill error:", conditionMessage(e)))
        killed <- !any(grepl("error|ERROR|not found|找不到", paste(out, collapse = " ")))
        if (!killed) killed <- !file.exists(done_file)  # 进程已退出也算达到中止目的
      }
    }
    r <- list(
      ok = FALSE, error = reason,
      message = sprintf("[%s] %s（耗时 %.1f s；PID=%s；taskkill=%s）",
                        reason,
                        if (reason == "CANCELLED") "任务被取消" else "任务超时",
                        elapsed, .pv_or(killed_pid, "未取得"),
                        if (killed) "已执行 /F /T" else "未能执行（见诊断文件）"),
      tool = tool, tool_version = NA_character_, task_id = task_id,
      executable = rscript, command = paste(c(shQuote(rscript), shQuote(helper)), collapse = " "),
      args = as.character(args), wd = wd,
      started = format(t0, "%Y-%m-%dT%H:%M:%OS3"),
      finished = format(Sys.time(), "%Y-%m-%dT%H:%M:%OS3"),
      elapsed_sec = as.numeric(difftime(Sys.time(), t0, units = "secs")),
      status = NA_integer_, stdout_file = wout, stderr_file = werr,
      stdout = .pv_tail_file(wout), stderr = .pv_tail_file(werr),
      output_files = character(0), staged_files = character(0),
      timed_out = identical(reason, "TIMEOUT"), cancelled = identical(reason, "CANCELLED"),
      process_killed = killed, killed_pid = killed_pid,
      log_file = file.path(wd, cfg$log_file))
    pv_tool_log(list(event = "run_async", task_id = task_id, tool = tool,
                     ok = FALSE, error = reason, wd = wd,
                     process_killed = killed, killed_pid = killed_pid,
                     message = r$message), wd)
    return(r)
  }

  ## 正常结束：读回子进程的结构化结果
  res <- tryCatch(readRDS(result_file), error = function(e) NULL)
  if (is.null(res)) {
    res <- list(ok = FALSE, error = "START_FAILED",
                message = "[START_FAILED] 子进程未写回结果，详见 worker.stderr",
                tool = tool, task_id = task_id, wd = wd,
                stdout_file = wout, stderr_file = werr,
                output_files = character(0), log_file = file.path(wd, cfg$log_file))
  }
  res$process_killed <- FALSE
  res$killed_pid <- NA_character_
  pv_tool_log(list(event = "run_async", task_id = task_id, tool = tool,
                   ok = isTRUE(res$ok), error = .pv_or(res$error, ""),
                   wd = wd, process_killed = FALSE,
                   elapsed_sec = .pv_or(res$elapsed_sec, NA_real_)), wd)
  res
}
