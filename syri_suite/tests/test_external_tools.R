## =============================================================================
##  test_external_tools.R -- Windows 原生外部工具管理层（阶段 D）测试
##
##  用法（在 syri_suite 目录下）：Rscript tests/test_external_tools.R
##
##  A 段：纯函数 / 静态契约（任何 Windows 机器都能跑）
##  B 段：真实进程（tools/windows/ 齐全时真跑；缺工具则 SKIP，不算失败）
##  C 段：错误路径与日志（不得把工具失败伪装成无命中）
## =============================================================================

base_dir <- normalizePath(".")
setwd(base_dir)
source("R/external_tools.R", encoding = "UTF-8")

PASS <- 0L; FAIL <- 0L; SKIP <- 0L
chk <- function(label, cond, extra = "") {
  ok <- isTRUE(cond)
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  cat(sprintf("  [%s] %s %s\n", if (ok) "PASS" else "FAIL", label,
              if (nzchar(extra)) paste0("(", extra, ")") else ""))
}
skip <- function(label, why) { SKIP <<- SKIP + 1L; cat(sprintf("  [SKIP] %s (%s)\n", label, why)) }
src <- paste(readLines("R/external_tools.R", warn = FALSE, encoding = "UTF-8"), collapse = "\n")
## 静态契约只检查「可执行代码」，不看注释 —— 注释里本来就会提到
## "绝不 Sys.which()"、"不调用 wsl.exe" 这类设计说明。
code_src <- paste(grep("^\\s*##", readLines("R/external_tools.R", warn = FALSE, encoding = "UTF-8"),
                       value = TRUE, invert = TRUE), collapse = "\n")

## 测试专用工作根，绝不写进项目 .pv_work/
test_work <- file.path(tempdir(), "pv_ext_tools_test")
unlink(test_work, recursive = TRUE)
dir.create(test_work, recursive = TRUE)
Sys.setenv(PV_WORK_ROOT = test_work)

## ---------------------------------------------------------------- A. 契约
cat("\n--- A. 根目录 / 路径 / 静态契约 ---\n")
root <- pv_get_root()
chk("pv_get_root 定位到项目根", file.exists(file.path(root, "global.R")) && dir.exists(file.path(root, "R")))
chk("源码不含硬编码的开发机绝对路径",
    !grepl("D:/syri|D:\\\\syri|C:/rtools45|C:\\\\rtools45", src))
## 换个 cwd 仍应识别同一个根
old_wd <- getwd()
setwd(tempdir())
root2 <- pv_get_root(refresh = TRUE)
chk("切换 cwd 后仍能定位同一项目根", identical(root, root2))
setwd(old_wd)

exes <- names(.PV_TOOLS_CFG$hmmer_exes)
for (nm in exes) {
  p <- tryCatch(pv_get_tool_path(nm, must_exist = FALSE), error = function(e) "")
  chk(paste0("定位 HMMER ", nm), file.exists(p) && grepl("tools/windows/hmmer/bin", p, fixed = TRUE))
}
for (nm in c("mafft", "mafft_bash", "mafft_lib", "mafft_wrapper", "mafft_root", "hmmer_root")) {
  p <- tryCatch(pv_get_tool_path(nm, must_exist = FALSE), error = function(e) "")
  chk(paste0("定位 ", nm), file.exists(p))
}
chk("未知工具名会报错", inherits(tryCatch(pv_get_tool_path("no_such_tool"), error = function(e) e), "error"))
chk("模块不使用 Sys.which 找系统版本", !grepl("Sys\\.which", code_src))
chk("模块不调用 wsl.exe", !grepl("wsl\\.exe", code_src))
chk("模块不联网下载", !grepl("download\\.file|curl::|httr::", src))
chk("模块不调用 .og_tmp_root（独立）", !grepl("\\.og_tmp_root\\(", code_src))
chk("模块不覆盖项目全局 %||%", !grepl("`%\\|\\|%`\\s*<-", src))
chk("MAFFT 入口使用 pv_mafft", grepl('mafft_script\\s*=\\s*"/usr/bin/pv_mafft"', src))
chk("MAFFT 参数脚本必须固化 env -i 隔离",
    file.exists(file.path(root, "tools/windows/mafft/usr/bin/pv_mafft")) &&
      grepl("env -i", paste(readLines(file.path(root, "tools/windows/mafft/usr/bin/pv_mafft"),
                                      warn = FALSE), collapse = "\n"), fixed = TRUE))
chk("MAFFT 官方包未被裁剪（>=100 文件）",
    length(list.files(file.path(root, "tools/windows/mafft"), recursive = TRUE)) >= 100L)
chk("存在全量哈希清单", file.exists(file.path(root, "tools/windows/SHA256SUMS.txt")))
chk("存在独立补丁文件", file.exists(file.path(root, "build/hmmer/patches/01_llp64_uintptr.patch")))
chk("存在可复现构建脚本", file.exists(file.path(root, "build/hmmer/build_windows.sh")))
chk("存在源码哈希记录", file.exists(file.path(root, "build/hmmer/SOURCE_HASHES.txt")))
chk("存在 SSI 二进制模式补丁",
    file.exists(file.path(root, "build/hmmer/patches/03_ssi_binary_mode.patch")) &&
      grepl('fopen\\(ssifile, "wb"\\)',
            paste(readLines(file.path(root, "build/hmmer/patches/03_ssi_binary_mode.patch"),
                            warn = FALSE), collapse = "\n")))

## ---------------------------------------------------------------- A2. 纯函数
cat("\n--- A2. 任务目录 / FASTA 校验 / 日志 ---\n")
a <- pv_get_task_tmpdir("unit_A"); b <- pv_get_task_tmpdir("unit_B")
chk("任务目录隔离", !identical(a, b) && dir.exists(a) && dir.exists(b))
chk("任务目录不与 OG 的 og_local 冲突", !grepl("og_local", a, fixed = TRUE))
chk("task_id 安全字符化", !grepl("[^A-Za-z0-9_.-]", basename(pv_get_task_tmpdir("中 文/任务"))))
pv_request_cancel("unit_cancel")
chk("取消标记可写入", file.exists(file.path(pv_get_task_tmpdir("unit_cancel", create = FALSE), "cancel")))

fok  <- file.path(test_work, "ok.faa")
writeLines(c(">a", "MKVLAAGIVGLNLGGPETLEDVRPK", ">b", "MKVLAAGIVGLNLGGPQTLEDVRPK"), fok)
v_ok <- pv_validate_fasta(fok, min_seqs = 2L)
chk("有效蛋白 FASTA 通过", isTRUE(v_ok$ok) && v_ok$n_seq == 2L)
fbad <- file.path(test_work, "bad.faa"); writeLines(c("not a fasta", "just text"), fbad)
chk("无 > 头被拒绝", identical(pv_validate_fasta(fbad)$ok, FALSE))
fone <- file.path(test_work, "one.faa"); writeLines(c(">a", "MKVLAAG"), fone)
chk("仅 1 条序列被拒绝", identical(pv_validate_fasta(fone, min_seqs = 2L)$ok, FALSE))
fdup <- file.path(test_work, "dup.faa"); writeLines(c(">a", "MKVLAAG", ">a", "MKVLAAG"), fdup)
chk("重复 ID 被拒绝", identical(pv_validate_fasta(fdup)$ok, FALSE))
fillegal <- file.path(test_work, "illegal.faa"); writeLines(c(">a", "MKVLAAG12345", ">b", "MKVLAAG"), fillegal)
chk("非法字符被拒绝", identical(pv_validate_fasta(fillegal)$ok, FALSE))
chk("缺失文件明确报 INPUT_MISSING", grepl("INPUT_MISSING", pv_validate_fasta(file.path(test_work, "nope.faa"))$errors[1]))
fnuc <- file.path(test_work, "nuc.faa")
writeLines(c(">a", paste(rep("ACGT", 20), collapse = ""), ">b", paste(rep("ACGT", 20), collapse = "")), fnuc)
chk("疑似核酸给出警告", length(pv_validate_fasta(fnuc)$warnings) > 0L)

lg_dir <- pv_get_task_tmpdir("unit_log")
pv_tool_log(list(event = "unit", task_id = "unit_log", tool = "test", status = 0L,
                 ok = TRUE, args = list("--x", "y")), lg_dir)
lg_path <- file.path(lg_dir, "tool_log.jsonl")
chk("日志写入 JSONL", file.exists(lg_path))
lgt <- paste(readLines(lg_path, warn = FALSE), collapse = "\n")
chk("日志含 ts / task_id / tool / status",
    all(vapply(c('"ts"', '"task_id"', '"tool"', '"status"'),
               function(k) grepl(k, lgt, fixed = TRUE), logical(1))))

## ---------------------------------------------------------------- A3. 工作根真实探针
## MAFFT 官方脚本要 `mktemp -dt` 建临时目录。R 能写 ≠ 随包 MSYS 进程能写：
## 阶段 D 实测本机安全策略拒绝 MSYS 进程在系统盘建任何目录。工作根必须
## 用「随包 mkdir.exe 真跑一次」来挑，且被拒绝时自动换根、留下报告。
cat("\n--- A3. 工作根 MSYS 真实写探针与自动换根 ---\n")
wr <- .pv_work_root(root)
chk("最终工作根通过随包 MSYS 真实探针", isTRUE(pv_msys_can_create(wr, root)))
bad <- file.path(tempdir(), "pv_ext_tools_bad_root")
dir.create(bad, recursive = TRUE, showWarnings = FALSE)
if (isFALSE(pv_msys_can_create(bad, root))) {
  Sys.setenv(PV_WORK_ROOT = bad)
  chosen <- .pv_work_root(root)
  chk("MSYS 不可写的工作根被自动跳过",
      !identical(normalizePath(chosen, winslash = "/", mustWork = FALSE),
                 normalizePath(file.path(bad, ".pv_work"), winslash = "/", mustWork = FALSE)))
  chk("自动换到的新根通过 MSYS 探针", isTRUE(pv_msys_can_create(chosen, root)))
  rep <- pv_work_root_report()
  chk("工作根判定报告含被拒原因",
      is.list(rep) && any(vapply(rep, function(z) isFALSE(z$msys_can_create), logical(1))))
  Sys.setenv(PV_WORK_ROOT = test_work)
  invisible(pv_get_task_tmpdir("unit_A"))  # 刷新回正式测试根
} else {
  skip("自动换根（本机所有候选根均允许 MSYS 建目录）", "无法构造被拒场景")
}
chk("MSYS_TMP_BLOCKED 已登记为明确错误码",
    grepl("MSYS_TMP_BLOCKED", paste(names(.PV_TOOL_ERRORS), collapse = ","), fixed = TRUE))

## ---------------------------------------------------------------- B. 真实进程
cat("\n--- B. 健康检查与真实进程 ---\n")
q <- pv_check_external_tools(deep = FALSE)
chk("快速健康检查通过", isTRUE(attr(q, "all_ok")))
chk("健康检查返回结构化字段",
    all(c("tool", "expected_version", "detected_version", "available", "status",
          "message", "executable_path") %in% names(q)))

have_tools <- isTRUE(attr(q, "all_ok"))
if (!have_tools) {
  skip("后续真实进程测试", "tools/windows/ 不完整")
} else {
  d <- pv_check_external_tools(deep = TRUE)
  chk("深度健康检查启动真实进程", isTRUE(attr(d, "all_ok")))
  chk("HMMER 版本探测为 3.4", identical(as.character(d$detected_version[d$tool == "hmmer"]), "3.4"))
  chk("MAFFT 版本探测为 7.526", identical(as.character(d$detected_version[d$tool == "mafft"]), "7.526"))

  wd <- pv_get_task_tmpdir("unit_chain")
  ref <- file.path(wd, "ref.faa"); pep <- file.path(wd, "pep.faa")
  writeLines(c(">r1", "MKVLAAGIVGLNLGGPETLEDVRPKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY",
               ">r2", "MKVLAAGIVGLNLGGPETLEDVRPKLMNPQRSTVWYACDEFGHIKLMNPQRSTVW",
               ">r3", "MKVLAAGIVGLNLGGPQTLEDVRPKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY",
               ">r4", "MKVLAAGIVGLNLGGPETLEDVRPKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYAC"), ref)
  writeLines(c(">s1", "MKVLAAGIVGLNLGGPETLEDVRPKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY",
               ">s2", "MKVLAAGIVGLNLGGPETLEDVRPKLMNPQRSTVWY"), pep)

  r1 <- pv_run_external("mafft", c("--auto", "--quiet", ref), wd = wd,
                        task_id = "unit_chain", out_file = "aln.faa", timeout = 180)
  chk("R 调 MAFFT 成功", isTRUE(r1$ok), paste0("error=", .pv_or(r1$error, "-")))
  aln <- file.path(wd, "aln.faa")
  chk("MAFFT 输出 4 条序列", file.exists(aln) && length(grep("^>", readLines(aln, warn = FALSE))) == 4L)
  chk("MAFFT 参数已固化为纯文件名", !any(grepl("[/\\\\]", r1$args[-1])))

  r2 <- pv_run_external("hmmbuild", c("--amino", "-n", "UnitFam", "unit.hmm", "aln.faa"),
                        wd = wd, task_id = "unit_chain", out_file = "unit.hmm", timeout = 120)
  chk("R 调 hmmbuild 成功", isTRUE(r2$ok))
  r3 <- pv_run_external("hmmpress", c("-f", "unit.hmm"), wd = wd,
                        task_id = "unit_chain", timeout = 120)
  chk("R 调 hmmpress 成功", isTRUE(r3$ok))
  r4 <- pv_run_external("hmmsearch", c("--domtblout", "hits.domtblout", "--notextw",
                                       "--cpu", "2", "unit.hmm", "pep.faa"),
                        wd = wd, task_id = "unit_chain", out_file = "hits.domtblout", timeout = 120)
  chk("R 调 hmmsearch 成功", isTRUE(r4$ok))
  r5 <- pv_run_external("hmmstat", "unit.hmm", wd = wd, task_id = "unit_chain", timeout = 60)
  chk("R 调 hmmstat 成功", isTRUE(r5$ok))
  chk("每次调用都记录了 elapsed_sec 与 command",
      all(vapply(list(r1, r2, r3, r4, r5), function(x)
        is.finite(x$elapsed_sec) && nzchar(x$command), logical(1))))
  chk("每次调用都有 stdout/stderr 文件",
      all(vapply(list(r1, r2, r3, r4, r5), function(x)
        file.exists(x$stdout_file) && file.exists(x$stderr_file), logical(1))))

  ## --- B2. SSI 二进制模式回归（阶段 D 实测抓到的真实缺陷）---
  ## HMMER 官方 easel/esl_ssi.c 用 fopen(..., "w") 写二进制 .h3i；
  ## Windows 文本模式会把索引里的 0x0A 写成 0D0A，随后 hmmstat/hmmsearch/hmmfetch
  ## 全部报 "format of its .h3i file unrecognized"。这组名称/序列组合会稳定触发。
  for (f in c("family.hmm", paste0("family.hmm", c(".h3f", ".h3i", ".h3m", ".h3p"))))
    if (file.exists(file.path(wd, f))) unlink(file.path(wd, f))
  s1 <- pv_run_external("hmmbuild", c("--amino", "-n", "AcceptFam", "family.hmm", "aln.faa"),
                        wd = wd, task_id = "unit_chain", out_file = "family.hmm", timeout = 120)
  s2 <- pv_run_external("hmmpress", c("-f", "family.hmm"), wd = wd,
                        task_id = "unit_chain", timeout = 120)
  s3 <- pv_run_external("hmmstat", "family.hmm", wd = wd, task_id = "unit_chain", timeout = 60)
  s4 <- pv_run_external("hmmfetch", c("-o", "fetched.hmm", "family.hmm", "AcceptFam"),
                        wd = wd, task_id = "unit_chain", timeout = 60)
  h3i <- file.path(wd, "family.hmm.h3i")
  raw <- if (file.exists(h3i)) readBin(h3i, "raw", n = file.info(h3i)$size) else raw(0)
  crlf <- length(raw) >= 2L &&
    any(raw[-length(raw)] == as.raw(0x0d) & raw[-1L] == as.raw(0x0a))
  chk("hmmpress 产出的 .h3i 无 CRLF 文本模式污染", file.exists(h3i) && !isTRUE(crlf),
      paste0("size=", length(raw), " crlf=", crlf))
  chk("hmmstat/hmmfetch 可读取 hmmpress 索引（SSI 回归）",
      isTRUE(s1$ok) && isTRUE(s2$ok) && isTRUE(s3$ok) && isTRUE(s4$ok),
      sprintf("build=%s press=%s stat=%s fetch=%s",
              .pv_or(s1$error, "OK"), .pv_or(s2$error, "OK"),
              .pv_or(s3$error, "OK"), .pv_or(s4$error, "OK")))
}

## ---------------------------------------------------------------- C. 错误路径
cat("\n--- C. 错误路径（不得伪装成功） ---\n")
if (!have_tools) {
  skip("错误路径测试", "tools/windows/ 不完整")
} else {
  wd <- pv_get_task_tmpdir("unit_chain")
  old_path <- Sys.getenv("PATH"); old_cwd <- getwd()

  e1 <- pv_run_external("hmmsearch", c("no_such.hmm", "pep.faa"), wd = wd,
                        task_id = "unit_e1", timeout = 60)
  chk("缺输入 -> 明确失败且非伪装无命中",
      !isTRUE(e1$ok) && e1$error %in% c("NONZERO_EXIT", "START_FAILED"))
  e2 <- pv_run_external("mafft", c("--auto", fbad), wd = wd,
                        task_id = "unit_e2", validate_fasta = fbad, timeout = 60)
  chk("无效 FASTA -> INVALID_FASTA", identical(e2$error, "INVALID_FASTA"))
  e3 <- pv_run_external("hmmbuild", c("unit.hmm", "aln.faa"), wd = wd,
                        task_id = "unit_e3", out_file = "never_written.hmm", timeout = 60)
  chk("输出缺失 -> EMPTY_OUTPUT", identical(e3$error, "EMPTY_OUTPUT"))
  pv_request_cancel("unit_e4")
  e4 <- pv_run_external("hmmstat", "unit.hmm", task_id = "unit_e4", timeout = 60)
  chk("取消标记 -> CANCELLED", identical(e4$error, "CANCELLED"))
  e5 <- pv_run_external("mafft", c("--auto", "--quiet", "ref.faa"), wd = wd,
                        task_id = "unit_e5", timeout = 1L)
  chk("超时 -> TIMEOUT", identical(e5$error, "TIMEOUT") && isTRUE(e5$timed_out))
  chk("PATH 未被污染", identical(old_path, Sys.getenv("PATH")))
  chk("cwd 已恢复", identical(normalizePath(getwd(), winslash = "/"),
                              normalizePath(old_cwd, winslash = "/")))
  lg <- file.path(wd, "tool_log.jsonl")
  chk("任务日志累积完整", file.exists(lg) && length(readLines(lg, warn = FALSE)) >= 5L)
}

Sys.unsetenv("PV_WORK_ROOT")
cat(sprintf("\n==== 结果：%d 通过 / %d 失败 / %d 跳过 ====\n", PASS, FAIL, SKIP))
quit(save = "no", status = if (FAIL > 0L) 1L else 0L)
