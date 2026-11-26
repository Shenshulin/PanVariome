## =============================================================================
##  test_stageD_acceptance.R -- 阶段 D 19 项验收（全部真实执行，不做静态背书）
##
##  用法：Rscript tests/test_stageD_acceptance.R
##  可在任意 PanVariome 副本根目录运行（包括中文+空格路径的副本）。
##
##  本脚本自己把 PATH 清空后再调用全部工具；不依赖 WSL / Conda / 系统 PATH。
## =============================================================================

## -- 自定位：从脚本所在位置找项目根，不写死开发机绝对路径 --
args <- commandArgs(trailingOnly = FALSE)
fa <- sub("^--file=", "", args[grep("^--file=", args)])
script_dir <- if (length(fa)) normalizePath(dirname(fa[1]), winslash = "/") else normalizePath(".")
root <- normalizePath(file.path(script_dir, ".."), winslash = "/")
if (!file.exists(file.path(root, "global.R"))) root <- normalizePath(".")
setwd(root)
source(file.path(root, "R/external_tools.R"), encoding = "UTF-8")

ROWS <- list()
rec <- function(no, item, ok, evidence = "") {
  ROWS[[length(ROWS) + 1L]] <<- list(no = no, item = item,
                                     ok = isTRUE(ok), evidence = as.character(evidence)[1L])
  cat(sprintf("[%s] %2d. %-22s %s\n", if (isTRUE(ok)) "PASS" else "FAIL", no, item, evidence))
}

cat("PROJECT_ROOT =", root, "\n")
cat("CONTAINS_CJK_SPACE =",
    grepl("[^ -~]", root) || grepl(" ", root, fixed = TRUE), "\n\n")

## -- 工作根故意含中文 + 空格：验收「中文路径」「空格路径」 --
work_parent <- file.path(dirname(root), "PV 工作 中文 目录")
dir.create(work_parent, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(PV_WORK_ROOT = work_parent)
cat("WORK_PARENT =", work_parent, "\n")

## ------------------------------------------------------------------ 1~3 定位
r1 <- pv_get_root()
old_wd <- getwd(); setwd(tempdir()); r1b <- pv_get_root(refresh = TRUE); setwd(old_wd)
rec(1, "自动识别项目根目录",
    identical(normalizePath(r1, winslash = "/"), normalizePath(root, winslash = "/")) &&
      identical(r1, r1b) && file.exists(file.path(r1, "global.R")),
    paste0("root=", r1))

h5 <- c("hmmbuild", "hmmsearch", "hmmpress", "hmmstat", "hmmfetch")
hp <- vapply(h5, function(n) tryCatch(pv_get_tool_path(n), error = function(e) ""), "")
h9 <- vapply(names(.PV_TOOLS_CFG$hmmer_exes), function(n)
  tryCatch(pv_get_tool_path(n), error = function(e) ""), "")
rec(2, "自动定位 HMMER",
    all(file.exists(hp)) && all(file.exists(h9)) &&
      all(grepl("tools/windows/hmmer/bin", h9, fixed = TRUE)),
    paste0(length(h9), " exes, 5 required OK"))

mp <- vapply(c("mafft", "mafft_bash", "mafft_lib", "mafft_wrapper", "mafft_root"),
             function(n) tryCatch(pv_get_tool_path(n), error = function(e) ""), "")
rec(3, "自动定位 MAFFT", all(file.exists(mp)) &&
      file.exists(file.path(root, "tools/windows/mafft/usr/bin/mafft")),
    paste0(sum(file.exists(mp)), "/5 entries"))

## ------------------------------------------------------------------ 4~5 版本
ck <- pv_check_external_tools(deep = TRUE)
hv <- as.character(ck$detected_version[ck$tool == "hmmer"])
mv <- as.character(ck$detected_version[ck$tool == "mafft"])
rec(4, "HMMER 版本检查", identical(hv, "3.4"), paste0("detected=", hv))
rec(5, "MAFFT 版本检查", identical(mv, "7.526"), paste0("detected=", mv))
cat("WORK_ROOT =", attr(ck, "work_root"), " MSYS_OK =", attr(ck, "work_root_msys_ok"), "\n\n")

## ------------------------------------------------------------------ 真实链路
wd <- pv_get_task_tmpdir("accept_chain")
for (f in list.files(wd, all.files = TRUE, no.. = TRUE)) unlink(file.path(wd, f), recursive = TRUE)
ref <- file.path(wd, "ref.faa"); pep <- file.path(wd, "pep.faa")
writeLines(c(">r1", "MKVLAAGIVGLNLGGPETLEDVRPKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY",
             ">r2", "MKVLAAGIVGLNLGGPETLEDVRPKLMNPQRSTVWYACDEFGHIKLMNPQRSTVW",
             ">r3", "MKVLAAGIVGLNLGGPQTLEDVRPKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY",
             ">r4", "MKVLAAGIVGLNLGGPETLEDVRPKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYAC"), ref)
writeLines(c(">s1", "MKVLAAGIVGLNLGGPETLEDVRPKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY",
             ">s2", "MKVLAAGIVGLNLGGPETLEDVRPKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYAC",
             ">s3", "MKVLAAGIVGLNLGGPETLEDVRPKLMNPQRSTVWY"), pep)

## 清空 PATH：全部工具调用都在空 PATH 下完成（第 12 项）
old_path <- Sys.getenv("PATH")
Sys.setenv(PATH = "")
path_was_empty <- identical(Sys.getenv("PATH"), "")
cat("PATH_DURING_TOOLS = '", Sys.getenv("PATH"), "' empty=", path_was_empty, "\n", sep = "")

t_mafft <- pv_run_external("mafft", c("--auto", "--quiet", ref), wd = wd,
                           task_id = "accept_chain", out_file = "aln.faa",
                           validate_fasta = ref, timeout = 180)
t_build <- pv_run_external("hmmbuild", c("--amino", "-n", "AcceptFam", "family.hmm", "aln.faa"),
                           wd = wd, task_id = "accept_chain", out_file = "family.hmm", timeout = 120)
t_press <- pv_run_external("hmmpress", c("-f", "family.hmm"), wd = wd,
                           task_id = "accept_chain", timeout = 120)
t_search <- pv_run_external("hmmsearch",
                            c("--domtblout", "hits.domtblout", "--notextw", "--cpu", "2",
                              "family.hmm", "pep.faa"),
                            wd = wd, task_id = "accept_chain",
                            out_file = "hits.domtblout", timeout = 120)
t_stat <- pv_run_external("hmmstat", "family.hmm", wd = wd,
                          task_id = "accept_chain", timeout = 60)
t_fetch <- pv_run_external("hmmfetch", c("-o", "fetched.hmm", "family.hmm", "AcceptFam"),
                           wd = wd, task_id = "accept_chain", timeout = 60)
Sys.setenv(PATH = old_path)

rec(9, "R 调用 MAFFT", isTRUE(t_mafft$ok) && isTRUE(path_was_empty),
    sprintf("status=%s %.1fs PATH_empty=%s", t_mafft$status,
            t_mafft$elapsed_sec, path_was_empty))
aln <- file.path(wd, "aln.faa")
rec(6, "R 调用 hmmbuild", isTRUE(t_build$ok) && file.exists(aln) &&
      length(grep("^>", readLines(aln, warn = FALSE))) == 4L,
    sprintf("status=%s out=%s", t_build$status, file.exists(file.path(wd, "family.hmm"))))
rec(8, "R 调用 hmmpress", isTRUE(t_press$ok) &&
      all(file.exists(file.path(wd, paste0("family.hmm", c(".h3f", ".h3i", ".h3m", ".h3p"))))),
    paste0("status=", t_press$status))
dom <- file.path(wd, "hits.domtblout")
## HMMER 会把自身 exe 完整路径（中文目录下按 GBK 输出）写进 domtblout 头，
## 直接 grep 会触发 "input string is invalid" 警告；先逐行净化再计数。
dom_lines <- if (file.exists(dom)) vapply(readLines(dom, warn = FALSE), .pv_safe_text, "") else character(0)
nhit <- length(grep("^[^#]", dom_lines, value = TRUE))
rec(7, "R 调用 hmmsearch", isTRUE(t_search$ok) && nhit >= 2L,
    sprintf("status=%s hits=%d", t_search$status, nhit))
rec(10, "中文路径", grepl("[^ -~]", wd) && isTRUE(t_mafft$ok) &&
      isTRUE(t_search$ok) && isTRUE(pv_msys_can_create(wd)), paste0("cwd=", wd))
rec(11, "空格路径", grepl(" ", wd, fixed = TRUE) && isTRUE(t_mafft$ok) &&
      !any(grepl("[ ]", t_mafft$args[-1])), "MAFFT 参数已纯文件名化")

alls <- list(t_mafft, t_build, t_press, t_search, t_stat, t_fetch)
rec(12, "不依赖 PATH", isTRUE(path_was_empty) &&
      all(vapply(alls, function(x) isTRUE(x$ok), logical(1))) &&
      identical(Sys.getenv("PATH"), old_path),
    sprintf("%d/%d 工具在 PATH='' 下成功，且 PATH 已恢复",
            sum(vapply(alls, function(x) isTRUE(x$ok), logical(1))), length(alls)))

src <- paste(readLines(file.path(root, "R/external_tools.R"), warn = FALSE, encoding = "UTF-8"),
             collapse = "\n")
code <- paste(grep("^\\s*##", readLines(file.path(root, "R/external_tools.R"),
                   warn = FALSE, encoding = "UTF-8"), value = TRUE, invert = TRUE), collapse = "\n")
rec(13, "不依赖 WSL",
    !grepl("wsl\\.exe|\"wsl\"|'wsl'", code, ignore.case = TRUE) &&
      isTRUE(t_mafft$ok) && isTRUE(path_was_empty),
    "代码中无 wsl.exe；PATH 清空后仍成功")
rec(14, "不依赖 Conda", !grepl("conda", code, ignore.case = TRUE) &&
      all(vapply(alls, function(x) isTRUE(x$ok), logical(1))), "代码中无 conda 引用")

## ------------------------------------------------------------------ 15~18
ia <- pv_get_task_tmpdir("accept_iso_A"); ib <- pv_get_task_tmpdir("accept_iso_B")
writeLines("A", file.path(ia, "marker.txt")); writeLines("B", file.path(ib, "marker.txt"))
rec(15, "任务目录隔离", !identical(ia, ib) &&
      identical(readLines(file.path(ia, "marker.txt"), warn = FALSE), "A") &&
      identical(readLines(file.path(ib, "marker.txt"), warn = FALSE), "B") &&
      !grepl("og_local", ia, fixed = TRUE), paste0(basename(ia), " != ", basename(ib)))

lg <- file.path(wd, "tool_log.jsonl")
txt <- paste(readLines(lg, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
keys <- c('"ts"', '"task_id"', '"tool"', '"tool_version"', '"executable"', '"command"',
          '"args"', '"wd"', '"input_files"', '"elapsed_sec"', '"status"',
          '"stdout_file"', '"stderr_file"', '"stdout"', '"stderr"', '"error"')
rec(16, "日志完整记录", file.exists(lg) &&
      length(readLines(lg, warn = FALSE)) >= length(alls) &&
      all(vapply(keys, function(k) grepl(k, txt, fixed = TRUE), logical(1))),
    sprintf("%d 行 / %d 个必需字段", length(readLines(lg, warn = FALSE)), length(keys)))

e1 <- pv_run_external("hmmsearch", c("no_such.hmm", "pep.faa"), wd = wd,
                      task_id = "accept_e1", timeout = 60)
e2 <- pv_run_external("hmmbuild", c("family.hmm", "aln.faa"), wd = wd,
                      task_id = "accept_e2", out_file = "never_written.hmm", timeout = 60)
rec(17, "错误退出码识别", !isTRUE(e1$ok) &&
      e1$error %in% c("NONZERO_EXIT", "START_FAILED") && identical(e2$error, "EMPTY_OUTPUT"),
    sprintf("missing_input=%s empty_output=%s", e1$error, e2$error))
pv_request_cancel("accept_e4")
e4 <- pv_run_external("hmmstat", "family.hmm", task_id = "accept_e4", timeout = 60)
e5 <- pv_run_external("mafft", c("--auto", "--quiet", "ref.faa"), wd = wd,
                      task_id = "accept_e5", timeout = 1L)
rec(18, "任务超时处理", identical(e5$error, "TIMEOUT") && isTRUE(e5$timed_out) &&
      identical(e4$error, "CANCELLED"),
    sprintf("timeout=%s cancel=%s", e5$error, e4$error))

## ------------------------------------------------------------------ 19 回归
## 由外层驱动脚本在全量回归通过后写入结果文件；本脚本只读真实结果，不自己宣称通过。
reg_file <- Sys.getenv("PV_STAGE_D_REGRESSION_FILE", unset = "")
reg_ok <- FALSE; reg_ev <- "未设置 PV_STAGE_D_REGRESSION_FILE"
if (nzchar(reg_file) && file.exists(reg_file)) {
  reg_txt <- paste(readLines(reg_file, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  m <- regmatches(reg_txt, regexpr("[0-9]+ 通过 / 0 失败", reg_txt))
  reg_ok <- length(m) > 0L && grepl("ALL_OK", reg_txt, fixed = TRUE)
  reg_ev <- reg_txt
}
rec(19, "原有 OG 流程回归", reg_ok, reg_ev)

npass <- sum(vapply(ROWS, function(z) z$ok, logical(1)))
cat("\n================ 阶段 D 验收 ================\n")
for (z in ROWS) cat(sprintf(" %2d. %-22s %s\n", z$no, z$item, if (z$ok) "通过" else "失败"))
cat(sprintf("==== STAGE_D_ACCEPTANCE = %d/%d 通过 / ALL_PASS = %s ====\n",
            npass, length(ROWS), npass == length(ROWS)))
Sys.unsetenv("PV_WORK_ROOT")
quit(save = "no", status = if (npass == length(ROWS)) 0L else 1L)
