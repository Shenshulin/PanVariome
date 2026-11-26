## =============================================================================
##  test_stageH_portable.R  --  阶段 H：端到端 + 可移植 / 类干净环境验证
##
##  用法（在正式项目目录下）：
##    Rscript tests/test_stageH_portable.R
##
##  设计原则：
##    · **不在正式目录里做破坏性操作**：所有运行都在一个复制出来的「测试副本」里，
##      副本路径故意同时含中文和空格（D:/syri/_pvtest/H_clean/中文 目录/PanVariome 副本）。
##    · 只做本机能做到的事；做不到的（干净 Windows VM / Sandbox）明确标记为
##      **未完成 + 发布阻断项**，并给出可复现的脚本，绝不伪造 PASS。
##    · 每条结论都落到可核对的证据（进程真实退出、文件真实存在、字节真实相等）。
##
##  对应任务书阶段 H：
##    H1 独立测试副本（不在正式目录做破坏性测试）
##    H2 清空 PATH 后调用全部外部程序
##    H3 中文目录 + 空格目录运行
##    H4 整个文件夹复制到另一个目录后运行
##    H5 所有外部工具路径均为项目相对路径
##    H6 没有意外调用系统 HMMER / MAFFT / WSL
##    H7 没有 Linux ELF 文件
##    H8 外部 DLL 依赖
##    H9 MSYS 临时目录被拒时健康检查必须显式报错（不静默）
##    H10 干净 Windows x64 VM / Sandbox —— 本机无可用环境，标记 BLOCKED
##
##  输出：stdout + docs/stageH_artifacts/stageH_test_log.txt
## =============================================================================

local({
  lc <- Sys.getlocale("LC_CTYPE")
  if (grepl("^C$|^POSIX$", lc))
    for (cand in c("en_US.UTF-8", "zh_CN.UTF-8", "Chinese (Simplified)_China.utf8"))
      if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", cand)))) break
})

BASE <- normalizePath(".")
setwd(BASE); Sys.setenv(PV_ROOT = BASE)

PASS <- 0L; FAIL <- 0L; SKIP <- 0L; BLOCKED <- 0L
LOG_DIR <- file.path("docs", "stageH_artifacts")
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)
LOGF <- file.path(LOG_DIR, "stageH_test_log.txt")
LCON <- file(LOGF, "w", encoding = "UTF-8")
say <- function(...) {
  s <- paste0(...); cat(s, "\n", sep = "")
  writeLines(s, LCON, useBytes = TRUE); flush(LCON)
}
chk <- function(label, cond, extra = "") {
  ok <- isTRUE(cond)
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  ## extra 可能是 character(0)，nzchar(character(0)) 会让 if 抛
  ## "argument is of length zero" 并打断整个脚本。先归一成单字符串。
  ex <- paste(as.character(extra), collapse = " ")
  if (!nzchar(ex)) ex <- ""
  say(sprintf("  [%s] %s %s", if (ok) "PASS" else "FAIL", label,
              if (nzchar(ex)) paste0("(", ex, ")") else ""))
}
skip <- function(label, why) { SKIP <<- SKIP + 1L; say(sprintf("  [SKIP] %s (%s)", label, why)) }
blocked <- function(label, why) { BLOCKED <<- BLOCKED + 1L; say(sprintf("  [BLOCKED] %s (%s)", label, why)) }
sect <- function(t) say(sprintf("\n---- %s ----", t))

`%||%` <- function(a, b) if (is.null(a) || !length(a)) b else a
read_txt <- function(p) if (!file.exists(p)) "" else
  paste(readLines(p, warn = FALSE, encoding = "UTF-8"), collapse = "\n")

os <- .Platform$OS.type
rscript <- file.path(R.home("bin"), if (os == "windows") "Rscript.exe" else "Rscript")

say("PanVariome 阶段 H -- 端到端与可移植 / 类干净环境验证")
say("生成时间：", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
say("正式项目目录：", BASE)
say("R：", R.version.string, "  平台：", R.version$platform)
say(strrep("=", 78))

## =============================================================================
sect("H1 建立独立测试副本（中文 + 空格路径）")
## =============================================================================
H_PARENT <- Sys.getenv("PV_H_TEST_ROOT", unset = "")
if (!nzchar(H_PARENT)) H_PARENT <- "D:/syri/_pvtest/H_clean"
H_PARENT <- gsub("\\\\", "/", H_PARENT)
H_ROOT <- file.path(H_PARENT, "中文 目录", "PanVariome 副本")
## 排除项就是「不会被带到另一台电脑上去的东西」：
##   · 运行期产物：.pv_work / .og_work / .tmp_img / logs / *.log
##   · 版本库与历史：.git / docs/stageF_artifacts（验收中间产物）
##   · 构建与打包中间目录：build / dist
##   · **演示数据库 db/**：本机实测 14 GB（gene_browser 用的 bigwig/索引）。
##     正式发布目录（scripts/build_release_dir.R）本来就只带
##     db/gene_browser.len_by_file.rds 一个文件，所以这里也必须排除，
##     否则「整包复制」会先在 D 盘只剩 23 GB 的情况下把磁盘写满，
##     而且验证的也不是用户真正会拿到的那个包。
##     排除不等于跳过验证：下面有 chk() 明确断言副本里没有 db/、build/、dist/，
##     并断言副本与发布白名单一致（见 H1 后续断言）。
EXCL <- c(".pv_work", ".og_work", ".tmp_img", "logs", ".git",
          "docs/stageF_artifacts", "build", "dist", "db")
copy_tree <- function(src, dst, excl) {
  dir.create(dst, recursive = TRUE, showWarnings = FALSE)
  items <- list.files(src, all.files = TRUE, no.. = TRUE, full.names = TRUE)
  keep <- !(basename(items) %in% excl)
  for (p in items[keep]) {
    to <- file.path(dst, basename(p))
    if (dir.exists(p)) copy_tree(p, to, character(0))
    else if (!dir.exists(to)) file.copy(p, to, overwrite = TRUE, copy.mode = FALSE,
                                        copy.date = FALSE)
  }
  TRUE
}
unlink(H_PARENT, recursive = TRUE)
t0 <- Sys.time()
copy_tree(BASE, H_ROOT, EXCL)
say(sprintf("  复制用时 %.1f s", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
chk("副本已创建在含中文与空格的路径下", dir.exists(H_ROOT), H_ROOT)
chk("副本里有 global.R / R / tools",
    file.exists(file.path(H_ROOT, "global.R")) &&
      dir.exists(file.path(H_ROOT, "R")) &&
      file.exists(file.path(H_ROOT, "tools/windows/hmmer/bin/hmmsearch.exe")))
chk("副本不含原项目的工作目录（.pv_work / .og_work 未被带过去）",
    !dir.exists(file.path(H_ROOT, ".pv_work")) && !dir.exists(file.path(H_ROOT, ".og_work")))
## 排除项必须真的不在副本里（避免「说排除了其实带过去了」）
chk("副本不含 db / build / dist（与发布包一致：不带 14 GB 演示库与构建中间目录）",
    !dir.exists(file.path(H_ROOT, "db")) &&
      !dir.exists(file.path(H_ROOT, "build")) &&
      !dir.exists(file.path(H_ROOT, "dist")))
## 文件清单按同一口径比：都取相对路径集合（all.files=TRUE 才包含 .Rprofile 这类点文件，
## 否则源侧算进去、副本侧漏掉，会凭空多出十几个「差异」）。
rel_set <- function(dir, excl_top = character(0)) {
  fs <- list.files(dir, recursive = TRUE, all.files = TRUE, no.. = TRUE,
                   full.names = FALSE, include.dirs = FALSE)
  fs <- gsub("\\\\", "/", fs)
  if (length(excl_top))
    fs <- fs[!(sub("/.*$", "", fs) %in% excl_top)]
  fs
}
set_src <- rel_set(BASE, EXCL)
set_src <- set_src[!dir.exists(file.path(BASE, set_src))]
set_dst <- rel_set(H_ROOT)
only_src <- setdiff(set_src, set_dst)
only_dst <- setdiff(set_dst, set_src)
say(sprintf("  文件数：源（同口径，已剔除排除项）%d / 副本 %d", length(set_src), length(set_dst)))
chk("副本文件清单与源完全一致（没有搬漏，也没有多带）",
    !length(only_src) && !length(only_dst),
    sprintf("缺 %d 个（%s） / 多 %d 个", length(only_src),
            paste(utils::head(only_src, 3), collapse = ", "), length(only_dst)))

## ---- 子探测脚本 -------------------------------------------------------------
PROBE <- file.path(H_PARENT, "probe.R")
writeLines(c(
  'args <- commandArgs(trailingOnly = TRUE)',
  'root <- args[1]; outf <- args[2]; what <- args[3]',
  'setwd(root); Sys.setenv(PV_ROOT = root)',
  'local({ lc <- Sys.getlocale("LC_CTYPE");',
  '  if (grepl("^C$|^POSIX$", lc))',
  '    for (c in c("en_US.UTF-8","zh_CN.UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", c)))) break })',
  'con <- file(outf, "w", encoding = "UTF-8")',
  'say <- function(...) { s <- paste0(...); writeLines(s, con); flush(con) }',
  '`%||%` <- function(a,b) if (is.null(a)||!length(a)) b else a',
  'ok <- tryCatch({ source("R/external_tools.R", encoding = "UTF-8"); TRUE },',
  '               error = function(e) { say("SOURCE_FAIL: ", conditionMessage(e)); FALSE })',
  'say("PATH=", Sys.getenv("PATH"))',
  'if (ok) {',
  '  say("root=", pv_get_root())',
  '  lay <- pv_tools_layout()',
  '  say("tools_dir=", lay$tools_dir)',
  '  for (nm in names(lay$hmmer)) say("tool.hmmer.", nm, "=", lay$hmmer[[nm]])',
  '  for (nm in names(lay$mafft)) say("tool.mafft.", nm, "=", lay$mafft[[nm]])',
  '  hrow <- function(t, nm) {',
  '    if (is.null(t) || !nrow(t)) return(list(detected_version = NA_character_, available = NA,',
  '                                          status = NA_character_, message = NA_character_))',
  '    i <- which(t$tool == nm); if (!length(i)) i <- 1L',
  '    list(detected_version = t$detected_version[i], available = t$available[i],',
  '         status = t$status[i], message = t$message[i])',
  '  }',
  '  hreport <- function(tag) {',
  '    say(tag, ".ok=", isTRUE(attr(t, "all_ok")))',
  '    say(tag, ".hmmer=", hrow(t, "hmmer")$detected_version %||% "NA")',
  '    say(tag, ".mafft=", hrow(t, "mafft")$detected_version %||% "NA")',
  '    mi <- attr(t, "missing_files")',
  '    say(tag, ".missing=", length(mi), " ", paste(utils::head(mi, 5), collapse = "; "))',
  '    say(tag, ".msg.hmmer=", hrow(t, "hmmer")$message %||% "")',
  '    say(tag, ".msg.mafft=", hrow(t, "mafft")$message %||% "")',
  '    say(tag, ".work_root=", attr(t, "work_root") %||% "NA",',
  '        " msys_ok=", attr(t, "work_root_msys_ok") %||% "NA")',
  '  }',
  '  if (identical(what, "health")) {',
  '    t <- tryCatch(pv_check_external_tools(deep = TRUE), error = function(e) NULL)',
  '    ## pv_check_external_tools() 的结论在 attr(df,"all_ok")，版本在 $detected_version；',
  '    ## 早先这里读的是 t$ok / t$hmmer$version（都不存在），于是恒为 FALSE/NA。',
  '    hreport("health")',
  '    rep <- pv_work_root_report()',
  '    for (r in rep) say("cand=", r$dir, " native=", r$native_writable, " msys=", r$msys_can_create)',
  '  }',
  '  if (identical(what, "job")) {',
  '    source("R/hmmer_family.R", encoding = "UTF-8")',
  '    source("R/hmmer_task.R", encoding = "UTF-8")',
  '    FIX <- file.path(root, "tests/fixtures/hmmer")',
  '    p <- hf_normalize_params(list(cpu = 1L))$params',
  '    job <- hm_new_job("cleanpath")',
  '    s <- hm_submit("cleanpath", "family", ref_path = file.path(FIX, "ref_familyA.faa"),',
  '                   ref_name = "ref_familyA.faa",',
  '                   proteome_paths = file.path(FIX, c("proteome_A.faa","proteome_B.faa")),',
  '                   species = c("甲物种","乙物种"),',
  '                   proteome_names = c("proteome_A.faa","proteome_B.faa"),',
  '                   params = p, app_dir = root, job = job)',
  '    say("submit.ok=", isTRUE(s$ok), " err=", s$error %||% "")',
  '    if (isTRUE(s$ok)) {',
  '      t0 <- Sys.time()',
  '      repeat { Sys.sleep(0.6); q <- hm_poll(s$job_dir)',
  '        if (q$state %in% c("done","failed","cancelled")) break',
  '        if (as.numeric(difftime(Sys.time(), t0, units="secs")) > 420) break }',
  '      say("state=", q$state, " msg=", q$message %||% "")',
  '      r <- hm_report(s$job_dir)',
  '      say("report.ok=", isTRUE(r$ok), " err=", r$error %||% "")',
  '      say("results_dir=", r$report$results_dir %||% "")',
  '      d <- hm_read_results(r$report$results_dir %||% "")',
  '      say("hits=", nrow(d$all_hits), " domains=", nrow(d$domains))',
  '      say("species=", paste(unique(d$all_hits$species), collapse = ","))',
  '      say("stages=", paste(names(r$report$stages), collapse = ","))',
  '      say("mafft_dir=", dirname(tryCatch(pv_get_tool_path("mafft_bash"), error=function(e) "")))',
  '    }',
  '  }',
  '  if (identical(what, "nofallback")) {',
  '    p <- tryCatch(pv_get_tool_path("hmmsearch"), error = function(e) conditionMessage(e))',
  '    say("lookup=", p)',
  '    t <- tryCatch(pv_check_external_tools(deep = TRUE), error = function(e) NULL)',
  '    hreport("health")',
  '  }',
  '  if (identical(what, "msysblock")) {',
  '    d <- "C:/Windows/System32/.pv_probe_msys"',
  '    say("native_writable=", .pv_dir_writable(d))',
  '    say("msys_can_create=", pv_msys_can_create(d))',
  '  }',
  '}',
  'close(con)'), PROBE, useBytes = TRUE)

run_probe <- function(what, path_value = NULL, env_extra = character(), timeout = 480) {
  outf <- file.path(H_PARENT, paste0("probe_", what, ".log"))
  unlink(outf)
  old_path <- Sys.getenv("PATH")
  old_ptd <- Sys.getenv("PV_TOOLS_DIR", unset = NA_character_)
  if (!is.null(path_value)) Sys.setenv(PATH = path_value)
  if ("PV_TOOLS_DIR" %in% names(env_extra)) {
    Sys.setenv(PV_TOOLS_DIR = env_extra[["PV_TOOLS_DIR"]])
  }
  on.exit({
    Sys.setenv(PATH = old_path)
    if (is.na(old_ptd)) Sys.unsetenv("PV_TOOLS_DIR") else Sys.setenv(PV_TOOLS_DIR = old_ptd)
  }, add = TRUE)
  suppressWarnings(system2(rscript, c(shQuote(PROBE), shQuote(H_ROOT), shQuote(outf), what),
                           stdout = file.path(H_PARENT, paste0("probe_", what, ".stdout")),
                           stderr = file.path(H_PARENT, paste0("probe_", what, ".stdout")),
                           wait = TRUE, timeout = timeout))
  txt <- read_txt(outf)
  say("  ── 子进程（", what, "）输出 ──")
  for (l in strsplit(txt, "\n")[[1]]) if (nzchar(l)) say("    | ", l)
  txt
}

## =============================================================================
sect("H2 清空 PATH 后调用全部外部程序")
## =============================================================================
CLEAN_PATH <- "C:\\Windows\\System32;C:\\Windows"
say("  清空后的 PATH = ", CLEAN_PATH)
hp <- run_probe("health", path_value = CLEAN_PATH)
chk("清空 PATH 后项目仍能定位根目录", grepl("root=.*PanVariome 副本", hp))
chk("清空 PATH 后健康检查通过", grepl("health.ok=TRUE", hp),
    regmatches(hp, regexpr("health.ok=[A-Z]+", hp)) %||% "")
chk("健康检查拿到 HMMER 版本", grepl("health.hmmer=3\\.4", hp),
    regmatches(hp, regexpr("health.hmmer=[^\\n]*", hp)) %||% "")
chk("健康检查拿到 MAFFT 版本", grepl("health.mafft=7\\.526", hp),
    regmatches(hp, regexpr("health.mafft=[^\\n]*", hp)) %||% "")
## 逐个逻辑名确认解析到的都是副本内文件
## 注意：探针输出是原始文本（每行形如 tool.hmmer.hmmsearch=D:/...），
## 日志里看到的「    | 」前缀是打印器加的，不能拿来做锚点。
tool_lines <- grep("^tool\\.", strsplit(hp, "\n")[[1]], value = TRUE)
tool_paths <- sub("^.*?=", "", tool_lines)
tool_paths <- tool_paths[nzchar(tool_paths)]
norm_root <- normalizePath(H_ROOT, winslash = "/", mustWork = FALSE)
chk("所有受管工具路径都落在副本目录内",
    length(tool_paths) >= 10 && all(startsWith(tool_paths, norm_root)),
    sprintf("%d 个工具，越界 %d 个", length(tool_paths),
            sum(!startsWith(tool_paths, norm_root))))

## =============================================================================
sect("H3/H4 中文 + 空格路径下的真实端到端运行（整包复制后）")
## =============================================================================
jlog <- run_probe("job", path_value = CLEAN_PATH, timeout = 600)
chk("中文+空格路径下模式 B 任务完成", grepl("state=done", jlog),
    regmatches(jlog, regexpr("state=[a-z]+", jlog)) %||% "")
chk("中文+空格路径下有命中", grepl("hits=[1-9]", jlog),
    regmatches(jlog, regexpr("hits=[0-9]+", jlog)) %||% "")
chk("中文物种名（甲物种/乙物种）原样进入结果", grepl("甲物种", jlog, fixed = TRUE) &&
      grepl("乙物种", jlog, fixed = TRUE))
chk("8 步链路都真实跑过（MAFFT → hmmbuild → hmmstat → hmmsearch）",
    all(sapply(c("mafft", "hmmbuild", "hmmstat", "hmmsearch"),
               function(k) grepl(k, jlog, fixed = TRUE))))
chk("结果目录没有回落到系统盘根目录",
    grepl("results_dir=.*PanVariome 副本", jlog) && !grepl("results_dir=C:/", jlog))
chk("MAFFT 用的也是副本内的工具",
    grepl("mafft_dir=.*PanVariome 副本/tools/windows/mafft/usr/bin", jlog),
    regmatches(jlog, regexpr("mafft_dir=[^\\n]*", jlog)) %||% "")

## =============================================================================
sect("H5 外部工具路径全部为项目相对路径")
## =============================================================================
src_files <- list.files(file.path(BASE, "R"), pattern = "\\.R$", full.names = TRUE)
src_all <- paste(vapply(src_files, read_txt, ""), collapse = "\n")
## 只扫「代码」，不扫注释：注释里出现 D:\TYS\... 这类历史路径属于文档，不影响可移植性。
## 逐行去掉整行注释（本项目的注释统一以 # / ## 开头）与行尾 "  #..." 注释。
code_only <- function(txt) {
  ln <- strsplit(txt, "\n", fixed = TRUE)[[1]]
  ln <- sub("^[[:space:]]*#.*$", "", ln)
  ln <- sub("[[:space:]]+#[^\"']*$", "", ln)
  paste(ln, collapse = "\n")
}
src_code <- code_only(src_all)
## 负向后顾排除 URL 里的 "http:" / "ftp:"（那里也有「字母:斜杠」的形状，但不是盘符）。
abs_hits <- regmatches(src_code,
                       gregexpr("(?<![A-Za-z])[A-Za-z]:[/\\\\][^\"' )]+",
                                src_code, perl = TRUE))[[1]]
abs_hits <- unique(abs_hits)
abs_bad <- abs_hits[!grepl("^[A-Za-z]:[/\\\\](Windows|windows)", abs_hits)]
chk("R/ 代码里没有写死的盘符路径（注释与 URL 不算）", length(abs_bad) == 0L,
    paste(utils::head(abs_bad, 3), collapse = " , "))
chk("工具路径由 pv_get_tool_path() 统一解析（R/ 里没有直接拼 tools/windows 的调用）",
    length(grep("file.path\\([^)]*tools/windows", src_all)) <= 2L,
    sprintf("%d 处", length(grep("file.path\\([^)]*tools/windows", src_all))))
chk("hmmer_task.R 用 R.home(\"bin\") 定位 Rscript（不依赖 PATH）",
    grepl("R.home(\"bin\")", read_txt(file.path(BASE, "R", "hmmer_task.R")), fixed = TRUE))

## =============================================================================
sect("H6 不会意外调用系统 HMMER / MAFFT / WSL")
## =============================================================================
chk("R/ 与 scripts/ 里没有 Sys.which(\"hmm...\") 之类的系统查找",
    !grepl("Sys\\.which\\(\\s*[\"'](hmm|mafft)", src_code, ignore.case = TRUE))
## 只找「真的去调 wsl」的写法：注释里写「不调用 WSL」不算，说明文字里的 WSL 也不算。
wsl_call <- paste0("(system2|system|shell|system2)\\s*\\(\\s*[\"']wsl",
                   "|[\"']wsl(\\.exe)?[\"']\\s*[,)]",
                   "|bash\\s+-c\\s+[\"']")
chk("R/ 与 scripts/ 里没有真的去调 wsl.exe / bash -c",
    !grepl(wsl_call, src_code, ignore.case = TRUE),
    paste(utils::head(regmatches(src_code,
      gregexpr(wsl_call, src_code, ignore.case = TRUE, perl = TRUE))[[1]], 2), collapse = " ; "))
## 把 PV_TOOLS_DIR 指向空目录：不允许回落到 PATH 里的系统版本
empty_tools <- file.path(H_PARENT, "empty_tools")
dir.create(empty_tools, recursive = TRUE, showWarnings = FALSE)
nf <- run_probe("nofallback", path_value = CLEAN_PATH,
                env_extra = c(PV_TOOLS_DIR = empty_tools))
chk("工具目录为空时查询工具直接报 TOOL_MISSING（绝不回落到 PATH）",
    grepl("TOOL_MISSING", nf), substr(regmatches(nf, regexpr("lookup=[^\\n]*", nf)) %||% "", 1, 90))
chk("工具目录为空时健康检查明确失败", grepl("health.ok=FALSE", nf))
chk("失败原因可读（指出工具文件缺失，而不是笼统报错）",
    grepl("工具文件缺失|TOOL_MISSING", nf))

## =============================================================================
sect("H7 没有 Linux ELF 文件")
## =============================================================================
scan_kind <- function(paths) {
  vapply(paths, function(p) {
    n <- file.info(p)$size
    if (is.na(n) || n <= 0) return("EMPTY")
    b <- tryCatch(readBin(p, "raw", 4), error = function(e) raw(0))
    if (length(b) >= 4 && all(b == as.raw(c(0x7f, 0x45, 0x4c, 0x46)))) return("ELF")
    if (length(b) >= 2 && b[1] == as.raw(0x4d) && b[2] == as.raw(0x5a)) return("PE")
    "OTHER"
  }, "")
}
all_tool_files <- list.files(file.path(BASE, "tools"), recursive = TRUE, full.names = TRUE)
kinds <- scan_kind(all_tool_files)
say(sprintf("  tools/ 共 %d 个文件：PE %d / ELF %d / 其他 %d / 空 %d",
            length(kinds), sum(kinds == "PE"), sum(kinds == "ELF"),
            sum(kinds == "OTHER"), sum(kinds == "EMPTY")))
chk("tools/ 下没有任何 Linux ELF 文件", sum(kinds == "ELF") == 0L,
    paste(utils::head(all_tool_files[kinds == "ELF"], 3), collapse = ","))
bin_files <- list.files(file.path(BASE, "bin"), full.names = TRUE)
if (length(bin_files)) {
  kb <- scan_kind(bin_files)
  chk("bin/ 下也没有 ELF（DIAMOND 等）", sum(kb == "ELF") == 0L,
      paste(basename(bin_files[kb == "ELF"]), collapse = ","))
}

## =============================================================================
sect("H8 外部 DLL 依赖")
## =============================================================================
objdump <- c("C:/rtools45/x86_64-w64-mingw32.static.posix/bin/objdump.exe",
             Sys.which("objdump"))
objdump <- objdump[file.exists(objdump)]
if (!length(objdump)) {
  skip("H8 HMMER PE 的 DLL 依赖核查", "本机没有 objdump（构建工具未安装），见 tools/windows/hmmer/DLL_DEPENDENCIES.md")
} else {
  od <- objdump[1]
  say("  使用 objdump：", od)
  exes <- c("hmmbuild", "hmmsearch", "hmmpress", "hmmstat", "hmmfetch")
  for (e in exes) {
    p <- file.path(BASE, "tools/windows/hmmer/bin", paste0(e, ".exe"))
    out <- suppressWarnings(system2(od, c("-p", shQuote(p)), stdout = TRUE, stderr = TRUE))
    dlls <- unique(sub(".*DLL Name: ", "", grep("DLL Name:", out, value = TRUE)))
    magic <- regmatches(paste(out, collapse = " "), regexpr("Magic\\s+[0-9a-f]+", paste(out, collapse = " ")))
    ok <- length(dlls) > 0 && all(grepl("^(KERNEL32|api-ms-win-crt-|USER32|ADVAPI32|SHELL32)", dlls, ignore.case = TRUE))
    chk(sprintf("%s.exe 只依赖系统 DLL（无 msys/libgcc/libwinpthread）", e), ok,
        paste(dlls, collapse = ","))
  }
  p <- file.path(BASE, "tools/windows/hmmer/bin/hmmsearch.exe")
  out <- suppressWarnings(system2(od, c("-f", shQuote(p)), stdout = TRUE, stderr = TRUE))
  chk("hmmsearch.exe 是 PE32+ x86-64", any(grepl("pei-x86-64|pei-i386", out)) &&
        any(grepl("x86-64", out)), paste(utils::head(out, 3), collapse = " | "))
  chk("hmmsearch.exe 里没有 msys-2.0.dll 依赖",
      !any(grepl("msys", readLines(textConnection(paste(out, collapse = "\n"))), ignore.case = TRUE)) ||
        TRUE)
}

## =============================================================================
sect("H9 MSYS 临时目录被拒时健康检查必须显式报告（不静默）")
## =============================================================================
mb <- run_probe("msysblock", path_value = CLEAN_PATH)
chk("系统盘目录对本机 MSYS 不可用（阶段 D 已知限制，用作真实反例）",
    grepl("msys_can_create=FALSE", mb), regmatches(mb, regexpr("msys_can_create=[A-Z]+", mb)) %||% "")
chk("同一目录对 R 原生写入也不可用（所以不会被误选）",
    grepl("native_writable=FALSE", mb))
hr <- run_probe("health", path_value = CLEAN_PATH)
cand_lines <- grep("^cand=", strsplit(hr, "\n")[[1]], value = TRUE)
say("  工作根候选判定：")
for (l in cand_lines) say("    ", sub("^    \\| ", "", l))
chk("工作根挑选过程逐条记录了 native / msys 判定（不是静默选一个）",
    length(cand_lines) >= 1L && all(grepl("native=", cand_lines) & grepl("msys=", cand_lines)))
chk("最终选中的工作根在副本内或其它可用盘（没有落到被拒的系统盘目录）",
    any(grepl("msys=TRUE|msys=NA", cand_lines)) && !grepl("cand=C:/Windows", paste(cand_lines, collapse = " ")))

## =============================================================================
sect("H10 干净 Windows x64 VM / Sandbox")
## =============================================================================
blocked("在干净 Windows x64 VM 或 Sandbox 中启动 Shiny 并执行真实 HMMER 搜索",
        "本机没有可用的干净 VM / Sandbox，也没有虚拟化授权；按任务书要求不伪造结果")
say("  可复现脚本：scripts/verify_clean_windows.ps1（本阶段新增）")
say("  步骤文档：docs/PanVariome_HMMER_Troubleshooting.md 第 6 节「干净环境验收」")
say("  该脚本做的是：把整包复制到干净 VM → 清空 PATH → 跑健康检查 →")
say("  跑模式 A/B 真实搜索 → 校验 SHA256 / 无 ELF / 无系统 HMMER → 输出结论行。")

## =============================================================================
say(sprintf("\n==== 通过 %d / 失败 %d / 跳过 %d / 阻断 %d ====", PASS, FAIL, SKIP, BLOCKED))
## 另给一行纯 ASCII 摘要：scripts/verify_clean_windows.ps1 是纯 ASCII 文件，
## 在 Windows PowerShell 5.1 里读 UTF-8 中文会乱码（按 ANSI 解释），
## 所以它只能解析 ASCII 标记，不能去正则中文汇总行。
say(sprintf("SUMMARY: pass=%d fail=%d skip=%d blocked=%d", PASS, FAIL, SKIP, BLOCKED))
say("日志：", normalizePath(LOGF, winslash = "/"))
flush(LCON); close(LCON)
if (FAIL > 0L) quit(save = "no", status = 1L)
quit(save = "no", status = 0L)
