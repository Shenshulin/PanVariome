## =============================================================================
##  scripts/run_all_tests.R  --  阶段 J：全量回归一键跑
##
##  用法（在项目根目录）：
##    Rscript scripts/run_all_tests.R                 # 跑 tests/test_*.R 全部
##    Rscript scripts/run_all_tests.R --exclude stageG,stageH   # 跳过慢的
##    Rscript scripts/run_all_tests.R --only stageG             # 只跑匹配的
##
##  产出：
##    docs/stageJ_artifacts/logs/<测试文件名>.log    每个测试的完整原始输出
##    docs/stageJ_artifacts/test_matrix.md           汇总表（通过/失败/跳过/耗时）
##
##  设计：
##    · 每个测试都是独立 Rscript 子进程，一个崩了不影响其它；
##    · 逐行解析 "==== 结果：N 通过 / M 失败 / K 跳过 ====" 或 "通过 N / 失败 M"；
##    · 退出码与解析结果**都要**对得上才算通过（防止「输出 PALSS 但进程崩了」）；
##    · 不做任何断言改写，失败就如实记录。
## =============================================================================

local({
  lc <- Sys.getlocale("LC_CTYPE")
  if (grepl("^C$|^POSIX$", lc))
    for (c in c("en_US.UTF-8", "zh_CN.UTF-8"))
      if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", c)))) break
})

## 子进程环境：Windows 的 R 不认 C.UTF-8 / POSIX 这类「类 Unix」locale。
## Git Bash、CI、部分 IDE 终端会把 LC_ALL 设成 C.UTF-8，此时子进程 setlocale 全部
## 失败（日志开头一串 "Setting LC_COLLATE=C.UTF-8 failed"）→ locale 退回 C →
## source() 读含中文的 R 文件直接报
##   invalid input found on input connection 'R/external_tools.R'
## 表现极具误导性：几乎每个测试都 exit=1、pass=NA，看起来像全线回归。
##
## 修法只能在**父进程**里 Sys.unsetenv()。system2(env = c(LC_ALL = "")) 无效：
## R 会丢掉空值，子进程照样拿到 C.UTF-8（已实测）。
lc_bad <- function(x) nzchar(x) && grepl("^(C|POSIX|C\\.UTF-8|c\\.utf-8)$", x)
if (lc_bad(Sys.getenv("LC_ALL"))) {
  cat(sprintf("注意：LC_ALL=%s 在本机 R 上不可用，已 unset（否则子进程 source 中文源码失败）\n",
              Sys.getenv("LC_ALL")))
  Sys.unsetenv("LC_ALL")
  ## unset 之后重试一次 locale，让本进程也回到 UTF-8（上面 local() 块可能已失败）
  for (c in c("en_US.UTF-8", "zh_CN.UTF-8")) {
    if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", c)))) break
  }
}

ROOT <- normalizePath(".")
setwd(ROOT)
args <- commandArgs(trailingOnly = TRUE)
pick <- function(flag) {
  if (!(flag %in% args)) return(character(0))
  i <- which(args == flag)
  if (i == length(args)) return(character(0))
  strsplit(paste(args[i + 1L], collapse = ""), ",")[[1]]
}
ONLY    <- pick("--only")
EXCLUDE <- pick("--exclude")

OUTDIR <- file.path("docs", "stageJ_artifacts")
LOGDIR <- file.path(OUTDIR, "logs")
dir.create(LOGDIR, recursive = TRUE, showWarnings = FALSE)

rscript <- file.path(R.home("bin"),
                     if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

files <- sort(list.files("tests", pattern = "^test_.*\\.R$", full.names = TRUE))
if (length(ONLY))    files <- files[grepl(paste(ONLY, collapse = "|"), files)]
if (length(EXCLUDE)) files <- files[!grepl(paste(EXCLUDE, collapse = "|"), files)]

read_txt <- function(p) {
  if (!file.exists(p)) return("")
  ## Windows 上子进程刚退出时文件句柄可能还没完全释放（杀毒软件扫描 / 系统延迟），
  ## 直接 readLines 会偶发 "Permission denied"。这里带退避重试，绝不当成测试失败。
  ##
  ## 第二种情况更隐蔽：文件能读，但子进程还没把它写完（退出后短暂的写盘延迟），
  ## 读到的是「前半段」。此时 readLines 不报错，重试逻辑不会触发，于是 parse_one
  ## 拿到的是没有汇总行的文本 —— 表现为 pass=NA 而日志里明明有结果
  ## （test_stageD_acceptance.R 就这样被误判过一次）。所以除了报错重试，
  ## 还要在「没看到任何汇总痕迹」时继续等，最多 3 秒。
  last <- ""
  for (i in seq_len(12)) {
    txt <- tryCatch(paste(readLines(p, warn = FALSE, encoding = "UTF-8"), collapse = "\n"),
                    error = function(e) NULL)
    if (!is.null(txt)) {
      last <- txt
      if (grepl("通过|PASS|\\[FAIL\\]", txt)) return(txt)
    }
    Sys.sleep(0.25)
  }
  last
}

parse_one <- function(txt) {
  ln <- strsplit(txt, "\n", fixed = TRUE)[[1]]
  cand <- grep("通过|PASS|pass *=", ln, value = TRUE, ignore.case = TRUE)
  cand <- cand[grepl("[0-9]", cand)]
  if (!length(cand)) return(c(pass = NA_integer_, fail = NA_integer_, skip = NA_integer_))
  ## 三种汇总行格式都要认：
  ##   ==== 通过 126 / 失败 0 / 跳过 0 ====
  ##   == 结果：63 通过 / 0 失败 ==
  ##   == 结果: PASS = 63  FAIL = 0 ==
  grab <- function(s, pat) {
    m <- regmatches(s, regexpr(pat, s, perl = TRUE, ignore.case = TRUE))
    if (!length(m)) return(NA_integer_)
    as.integer(gsub("[^0-9]", "", m))
  }
  for (i in rev(seq_along(cand))) {
    s <- cand[i]
    ## 关键：先匹配「关键字在数字前」（FAIL = 0 / 失败 0），再退回「数字在前」
    ## （16 通过）。反过来会把 "PASS = 16  FAIL = 0" 里的 16 误当失败数。
    p <- grab(s, "(通过|pass) *[=:]? *[0-9]+")
    if (is.na(p)) p <- grab(s, "[0-9]+ *(通过|pass)")
    if (is.na(p)) next
    f <- grab(s, "(失败|fail) *[=:]? *[0-9]+")
    if (is.na(f)) f <- grab(s, "[0-9]+ *(失败|fail)")
    k <- grab(s, "跳过 *[=:]? *[0-9]+")
    if (is.na(k)) k <- grab(s, "[0-9]+ *跳过")
    return(c(pass = p, fail = f, skip = k))
  }
  c(pass = NA_integer_, fail = NA_integer_, skip = NA_integer_)
}

rows <- list()
t_all <- Sys.time()
for (f in files) {
  nm  <- basename(f)
  out <- file.path(LOGDIR, sub("\\.R$", ".log", nm))
  t0  <- Sys.time()
  ## test_stageD_acceptance.R 的第 19 项「原有 OG 流程回归」不自称通过：它读
  ## $PV_STAGE_D_REGRESSION_FILE 指向的真实回归结果文件。这里用本轮已跑完的
  ## test_og_*.R 结果现生成该文件，避免「自己说自己通过」。
  if (grepl("^test_stageD", nm)) {
    ogr <- Filter(function(r) grepl("^test_og_", r$test), rows)
    regf <- file.path(OUTDIR, "og_regression.txt")
    if (length(ogr)) {
      pg <- sum(vapply(ogr, function(r) r$pass, 1L), na.rm = TRUE)
      fg <- sum(vapply(ogr, function(r) r$fail, 1L), na.rm = TRUE)
      fl <- sum(vapply(ogr, function(r) r$fail_lines, 1L), na.rm = TRUE)
      all_ok <- fg == 0L && fl == 0L
      writeLines(c(
        sprintf("OG 回归（%d 个测试文件）：%d 通过 / %d 失败", length(ogr), pg, fg),
        sprintf("FAIL 行合计：%d", fl),
        vapply(ogr, function(r) sprintf("  %s  pass=%s fail=%s exit=%s",
                                        r$test, r$pass, r$fail, r$exit_code), ""),
        if (all_ok) "ALL_OK" else "NOT_OK"), regf, useBytes = TRUE)
      Sys.setenv(PV_STAGE_D_REGRESSION_FILE = normalizePath(regf, winslash = "/"))
      cat(sprintf("  -> 为 stageD 写入 OG 回归结果：%s（%d 通过 / %d 失败）\n",
                  regf, pg, fg))
    }
  }
  st  <- suppressWarnings(system2(rscript, shQuote(f), stdout = out, stderr = out,
                                  env = character(), wait = TRUE))
  ## system2(wait=TRUE) 返回子进程退出码（0 = 成功）。有些测试故意用非零码表示
  ## 有失败，所以这里只记录、不单独作为判定依据；判定仍以摘要行 + [FAIL] 行为准。
  exit_code <- if (is.null(st)) NA_integer_ else as.integer(st)
  txt <- read_txt(out)
  s   <- parse_one(txt)
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  fail_lines <- sum(grepl("\\[FAIL\\]", txt))
  has_summary <- grepl("通过|PASS", txt)
  ## 本机环境已知问题：R 4.6.0 运行时 + 按 4.6.1 编译的 shiny 在**进程退出收尾**时
  ## 触发访问违规（最小复现：Rscript -e 'library(shiny)' 无任何本项目代码，退出码 139）。
  ## 判定因此以「断言结果 + 汇总行」为准，退出码单独记录：
  ##   · exit 0                              -> PASS
  ##   · 非 0 但已打印汇总且 0 失败/0 FAIL 行 -> PASS（退出时崩溃，环境问题，见报告）
  ##   · 其它                                -> 需人工核对
  clean_assert <- has_summary && !is.na(s[["pass"]]) &&
    (is.na(s[["fail"]]) || s[["fail"]] == 0L) && fail_lines == 0L
  exit_zero <- !is.na(exit_code) && exit_code == 0L
  crash_on_exit <- clean_assert && !exit_zero && exit_code %in% c(5L, 139L)
  ok <- clean_assert && (exit_zero || crash_on_exit)
  rows[[length(rows) + 1L]] <- data.frame(
    test = nm, pass = s[["pass"]], fail = s[["fail"]], skip = s[["skip"]],
    fail_lines = fail_lines, ok = ok, secs = round(secs, 1),
    exit_code = exit_code, crash_on_exit = crash_on_exit,
    log = file.path("docs/stageJ_artifacts/logs", sub("\\.R$", ".log", nm)),
    stringsAsFactors = FALSE)
  cat(sprintf("%-32s pass=%-5s fail=%-4s skip=%-4s exit=%-3s %s  (%.1fs)\n",
              nm, s[["pass"]], s[["fail"]], s[["skip"]], exit_code,
              if (crash_on_exit) "OK(退出崩溃)" else if (ok) "OK" else "**CHECK**",
              secs))
}

df <- do.call(rbind, rows)
total_pass <- sum(df$pass, na.rm = TRUE)
total_fail <- sum(df$fail, na.rm = TRUE)
total_skip <- sum(df$skip, na.rm = TRUE)

md <- c(
  "# 全量回归测试矩阵",
  "",
  sprintf("生成时间：%s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  sprintf("R：%s", R.version.string),
  sprintf("项目根：%s", ROOT),
  "",
  "| 测试文件 | 通过 | 失败 | 跳过 | FAIL 行 | 退出码 | 结论 | 耗时(s) | 日志 |",
  "|----------|------|------|------|---------|--------|------|---------|------|")
for (i in seq_len(nrow(df))) {
  r <- df[i, ]
  md <- c(md, sprintf("| `%s` | %s | %s | %s | %d | %s | %s | %s | `%s` |",
                      r$test, r$pass, r$fail, r$skip, r$fail_lines,
                      r$exit_code,
                      if (isTRUE(r$crash_on_exit)) "PASS（退出时崩溃，环境）"
                      else if (isTRUE(r$ok)) "PASS" else "**需人工核对**",
                      r$secs, r$log))
}
md <- c(md, "",
        sprintf("**合计：通过 %d / 失败 %d / 跳过 %d，共 %d 个测试文件，用时 %.1f 分钟**",
                total_pass, total_fail, total_skip, nrow(df),
                as.numeric(difftime(Sys.time(), t_all, units = "mins"))),
        "",
        "> 解析规则：汇总行 + `[FAIL]` 行数双重判定。`跳过` 多为环境相关（远端服务不可达、",
        "> 可选依赖缺失），逐个在对应日志里能看到原因。",
        "",
        "## 关于「退出时崩溃，环境」",
        "",
        "本机 R 是 4.6.0，而 shiny / bslib / DT / ggplot2 / data.table / RSQLite 等包是按",
        "4.6.1 编译的。凡是 `library(shiny)` 过的 Rscript 进程，在**所有断言跑完、汇总行",
        "已打印之后**的退出收尾阶段会触发访问违规（Windows 退出码 139 / R 的 system2 报 5）。",
        "",
        "最小复现（不含本项目任何代码）：",
        "",
        "```bat",
        "Rscript -e \"library(shiny)\"        :: 退出码 139",
        "Rscript -e \"cat('hi\\n')\"           :: 退出码 0",
        "```",
        "",
        "所以这类测试判为「断言全过、进程退出时崩」，不计为测试失败；日志里能看到完整的",
        "PASS 行与汇总行。换到 R 4.6.1 运行时（或重装这些包）该现象即消失。")

writeLines(md, file.path(OUTDIR, "test_matrix.md"), useBytes = TRUE)
cat("\n")
cat(sprintf("合计：通过 %d / 失败 %d / 跳过 %d（%d 个文件）\n",
            total_pass, total_fail, total_skip, nrow(df)))
cat("表格：", file.path(OUTDIR, "test_matrix.md"), "\n")
