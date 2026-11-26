## =============================================================================
##  scripts/build_release_dir.R  --  生成一个可直接复制分发的发布目录（阶段 J）
##
##  用法（在项目根目录）：
##    Rscript scripts/build_release_dir.R                 # 生成 dist/PanVariome_release_<日期>/
##    Rscript scripts/build_release_dir.R --check         # 只体检，不复制
##    Rscript scripts/build_release_dir.R --out D:/x/y   # 指定输出目录
##
##  为什么不复用 scripts/pack_release.py 的 zip 流程：
##    · 那个脚本面向「带 268 MB 示例库」的旧发行包，压一次要几分钟；
##    · 本阶段要的是**发布目录**（可整包复制、可被 verify_clean_windows.ps1 直接跑），
##      并且要把 tools/ 与验收文档一起带进去。
##    两者互补：pack_release.py 出 zip，本脚本出目录 + 清单 + SHA256。
##
##  设计原则：
##    · 白名单而不是排除法（排除法写漏一次就是 14 GB）；
##    · 大文件红线：单文件 > 350 MB 直接拒绝；
##    · 敏感文件：config/orthofinder.json（含真实 token）绝不进包，只带 .example；
##    · 输出可核对：SHA256SUMS.txt 覆盖发布目录里**每一个**文件。
## =============================================================================

local({
  lc <- Sys.getlocale("LC_CTYPE")
  if (grepl("^C$|^POSIX$", lc))
    for (c in c("en_US.UTF-8", "zh_CN.UTF-8"))
      if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", c)))) break
})

ROOT <- normalizePath(".")
setwd(ROOT)
args <- commandArgs(trailingOnly = TRUE)
CHECK_ONLY <- "--check" %in% args
OUT <- file.path("dist", paste0("PanVariome_release_", format(Sys.Date(), "%Y%m%d")))
if ("--out" %in% args) OUT <- args[which(args == "--out") + 1L]

## ---- 白名单 -----------------------------------------------------------------
FILES <- c(
  "README.md", "global.R", "ui.R", "server.R", "run_app.R", "start.bat",
  "bin/DEPENDENCIES.md", "bin/diamond.exe",
  "config/orthofinder.example.json",
  "db/gene_browser.len_by_file.rds",
  ## 面向用户的六份交付文档 + 外部工具说明
  "docs/PanVariome_HMMER_Final_Report.md",
  "docs/PanVariome_HMMER_User_Guide.md",
  "docs/PanVariome_HMMER_Troubleshooting.md",
  "docs/PanVariome_Third_Party_Licenses.md",
  "docs/PanVariome_Release_Checklist.md",
  "docs/PanVariome_Test_Summary.md",
  "docs/PanVariome_External_Tools_SHA256.md",
  "docs/PanVariome_Pangenome_User_Guide.md",
  "docs/external_tools.md",
  "docs/hmmer_windows_feasibility.md"
)
DIRS <- c("R", "www", "scripts", "data", "tests", "tools")

## ---- 黑名单（目录内部再过滤）------------------------------------------------
SKIP_BASENAME <- c(".pv_work", ".og_work", ".tmp_img", "logs", ".git",
                   ".workbuddy", "__pycache__", ".Rproj.user")
SKIP_REL <- c("config/orthofinder.json")
SKIP_EXT <- c("\\.db$", "\\.db\\.bak$", "\\.log$", "\\.tmp$")
MAX_MB <- 350

## ---- 收集 -------------------------------------------------------------------
collect <- function() {
  out <- character(0)
  for (f in FILES) if (file.exists(f)) out <- c(out, f)
  for (d in DIRS) {
    if (!dir.exists(d)) next
    fs <- list.files(d, recursive = TRUE, full.names = TRUE, all.files = FALSE)
    info <- file.info(fs)
    fs <- fs[!is.na(info$size) & !info$isdir]
    out <- c(out, fs)
  }
  out <- unique(gsub("\\\\", "/", out))
  ## 过滤
  base <- basename(out)
  out <- out[!base %in% SKIP_BASENAME]
  out <- out[!out %in% SKIP_REL]
  for (re in SKIP_EXT) out <- out[!grepl(re, out, ignore.case = TRUE)]
  out <- out[!grepl("(^|/)(build|dist|\\.pv_work|\\.og_work)/", out)]
  out[order(out)]
}

items <- collect()
sz <- file.info(items)$size
total_mb <- sum(sz) / 1024^2

cat("PanVariome 发布目录构建\n")
cat(strrep("=", 74), "\n")
cat(sprintf("源目录：%s\n", ROOT))
cat(sprintf("目标  ：%s%s\n", normalizePath(OUT, winslash = "/", mustWork = FALSE),
            if (CHECK_ONLY) "（仅体检）" else ""))
cat(sprintf("文件数：%d    合计：%.1f MB\n", length(items), total_mb))

## ---- 体检 -------------------------------------------------------------------
errs <- character(0)
must <- c("global.R", "R/external_tools.R", "R/hmmer_family.R", "R/hmmer_task.R",
          "R/hmmer_module.R", "scripts/hmmer_worker.R",
          "tools/windows/hmmer/bin/hmmsearch.exe",
          "tools/windows/mafft/usr/bin/pv_mafft",
          "tools/windows/SHA256SUMS.txt",
          "tools/windows/mafft/LICENSES/MSYS-COMPONENTS.md",
          "tools/windows/mafft/LICENSES/MAFFT-LICENSE.txt",
          "tools/windows/mafft/LICENSES/GPL-3.0.txt",
          "tools/windows/hmmer/LICENSE/LICENSE",
          "bin/diamond.exe", "bin/DEPENDENCIES.md",
          ## 六份面向用户的交付文档：少一份就不算发布包
          "docs/PanVariome_HMMER_Final_Report.md",
          "docs/PanVariome_HMMER_User_Guide.md",
          "docs/PanVariome_HMMER_Troubleshooting.md",
          "docs/PanVariome_Third_Party_Licenses.md",
          "docs/PanVariome_Release_Checklist.md",
          "docs/PanVariome_Test_Summary.md",
          "docs/PanVariome_Pangenome_User_Guide.md",
          "scripts/verify_clean_windows.ps1",
          "scripts/run_all_tests.R")
miss <- must[!file.exists(must)]
if (length(miss)) errs <- c(errs, paste0("缺少必需文件：", paste(miss, collapse = ", ")))

big <- items[sz > MAX_MB * 1024^2]
if (length(big)) errs <- c(errs, paste0("存在超过 ", MAX_MB, " MB 的文件：",
                                        paste(big, collapse = ", ")))

leak <- items[grepl("^config/.*\\.json$", items) & !grepl("example", items)]
if (length(leak)) errs <- c(errs, paste0("疑似凭据文件进包：", paste(leak, collapse = ", ")))

if (grepl("^C:/", normalizePath(ROOT, winslash = "/"))) {
  cat("提示：项目在系统盘（C:），本机 MSYS 无法在 C: 建临时目录；\n")
  cat("      运行时会自动回落到其它盘的工作根（见 pv_work_root_report()）。\n")
}

if (length(errs)) {
  cat("\n!! 体检未通过：\n")
  for (e in errs) cat("   - ", e, "\n")
  quit(save = "no", status = 1L)
}
cat("体检通过：必需文件齐全、无超大文件、无凭据泄漏\n")

if (CHECK_ONLY) {
  cat("\n（--check 模式，未复制）\n")
  quit(save = "no", status = 0L)
}

## ---- 复制 -------------------------------------------------------------------
unlink(OUT, recursive = TRUE)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
t0 <- Sys.time()
for (f in items) {
  dst <- file.path(OUT, f)
  dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
  if (!isTRUE(file.copy(f, dst, overwrite = TRUE, copy.mode = FALSE, copy.date = FALSE)))
    cat("  !! 复制失败：", f, "\n")
}
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
cat(sprintf("复制完成：%.1f s\n", secs))

## ---- 发布说明 ---------------------------------------------------------------
## 顺序很重要：这份说明必须在 SHA256 清单之前写出来，否则它自己就落在清单之外，
## 「SHA256SUMS.txt 覆盖包内每一个文件」这句话就是假的。
ver <- tryCatch({
  g <- readLines("global.R", warn = FALSE)
  v <- g[grepl("PV_VERSION|APP_VERSION", g)]
  if (length(v)) trimws(sub(".*<-\\s*", "", v[1])) else "unknown"
}, error = function(e) "unknown")
writeLines(c(
  "# PanVariome 发布目录说明",
  "",
  sprintf("构建时间：%s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  sprintf("构建机器：%s / %s", Sys.info()[["nodename"]], R.version.string),
  sprintf("文件数  ：%d", length(items) + 2L),   # items + 本说明 + SHA256SUMS.txt
  sprintf("体积    ：%.1f MB", sum(sz) / 1024^2),
  "",
  "## 怎么用",
  "",
  "1. 安装 R 4.6.x for Windows x64（唯一的外部前提）。",
  "2. 双击 `start.bat`（或 `Rscript run_app.R`）。",
  "3. 第一次启动会自动检查 `tools/windows/` 下的 HMMER 与 MAFFT。",
  "4. ① 同源推断页 → 选「HMMER 基因家族鉴定」即可使用。",
  "",
  "## 不要做的事",
  "",
  "- 不要把 `tools/windows/mafft/` 里的文件改名或删除（HMMER 模式 B 需要 MAFFT）。",
  "- 不要只复制 `bin/*.exe` 而不带同目录的 DLL。",
  "- 不要用 `PV_TOOLS_DIR` 指向系统安装的 HMMER —— 版本不匹配会得到不同结果。",
  "",
  "## 完整性校验",
  "",
  "```",
  "certutil -hashfile tools/windows/hmmer/bin/hmmsearch.exe SHA256",
  "# 与 SHA256SUMS.txt 中的对应行比对",
  "```",
  "",
  "## 许可证",
  "",
  "本目录 `docs/PanVariome_Third_Party_Licenses.md` 是第三方许可证清单。",
  "**技术验收与许可证审查是两个独立关口**，前者通过不代表后者通过。"
), file.path(OUT, "RELEASE_NOTES.md"), useBytes = TRUE)
cat("RELEASE_NOTES.md：已生成\n")

## ---- SHA256 清单 -------------------------------------------------------------
allf <- list.files(OUT, recursive = TRUE, full.names = TRUE)
allf <- allf[!file.info(allf)$isdir]
## 只排除本脚本马上要写的**顶层**清单（它无法包含自己的哈希）。
## 早先这里写成 basename(allf) != "SHA256SUMS.txt"，把随包的
## tools/windows/SHA256SUMS.txt 一起漏掉了 —— 那份工具清单本身也必须进清单。
allf <- allf[normalizePath(allf, winslash = "/", mustWork = FALSE) !=
             normalizePath(file.path(OUT, "SHA256SUMS.txt"),
                           winslash = "/", mustWork = FALSE)]
.hash_warn <- character(0)
sha <- withCallingHandlers(vapply(allf, function(p) {
  ## 纯 R 的 SHA256：tools::md5sum 只有 MD5，这里用 openssl 或系统 certutil 兜底
  ## 必须以二进制读取：readBin 按原始字节读，Windows 上不会做 CRLF 归一化
  ## （用 file() + 文本模式会把 .gz / .rds 算出不一样的哈希）。
  ## 同时不要传 connection 给 openssl::sha256()：它不负责关闭，250 个文件会攒出
  ## 250 条 "closing unused connection" 警告。readBin(路径) 自己开自己关。
  v <- tryCatch({
    n <- file.info(p)$size
    as.character(openssl::sha256(readBin(p, "raw", n = n)))
  }, error = function(e) NA_character_)
  if (is.na(v)) v <- tryCatch({
    o <- suppressWarnings(system2("certutil", c("-hashfile", shQuote(p), "SHA256"),
                                  stdout = TRUE, stderr = TRUE))
    h <- gsub("\\s", "", o[grep("^[0-9a-fA-F]{64}$", gsub("\\s", "", o))][1])
    if (is.na(h) || !nzchar(h)) NA_character_ else tolower(h)
  }, error = function(e) NA_character_)
  v
}, ""), warning = function(w) {
  ## 不为了一点无害的连接告警刷屏，但也不能吞掉：收集去重后单独报告
  msg <- conditionMessage(w)
  if (!msg %in% .hash_warn) .hash_warn <<- c(.hash_warn, msg)
  invokeRestart("muffleWarning")
})
if (length(.hash_warn))
  cat(sprintf("哈希阶段有 %d 类告警：%s\n", length(.hash_warn),
              paste(utils::head(.hash_warn, 3), collapse = " | ")))
ok <- !is.na(sha)
lines <- sprintf("%s  %s", sha[ok], gsub("\\\\", "/", sub(paste0("^", gsub("\\\\", "/",
         normalizePath(OUT, winslash = "/")), "/"), "", gsub("\\\\", "/",
         normalizePath(allf[ok], winslash = "/")))))
## 必须用二进制连接：Windows 上 writeLines() 走文本模式会把 \n 变成 \r\n，
## GNU `sha256sum -c` 会把行尾的 \r 当成文件名的一部分，于是每条都
## "FAILED open or read"。这个坑踩过一次。
.con <- file(file.path(OUT, "SHA256SUMS.txt"), open = "wb")
writeLines(lines, .con, useBytes = TRUE)
close(.con)
cat(sprintf("SHA256SUMS.txt：%d 条%s\n", length(lines),
            if (any(!ok)) sprintf("（%d 个文件无法哈希）", sum(!ok)) else ""))

cat("\n发布目录：", normalizePath(OUT, winslash = "/"), "\n")
quit(save = "no", status = 0L)
