## =============================================================================
##  install_orthologr.R  --  本机同源推断引擎的一键安装
##
##  装两样东西：
##    1) R 包 orthologr 0.4.3（GitHub: drostlab/orthologr，CRAN 上没有）
##    2) DIAMOND2 可执行文件（放进 bin/，随应用一起分发）
##
##  用法： Rscript scripts/install_orthologr.R
##
##  ---- 这台机器上踩到的三个坑，脚本里都绕开了 ----
##
##  ① R 4.6.0 + rlang：只要加载 rlang，进程退出时必定 segfault（exit 139）。
##     装哪个版本都一样（1.2.0/1.3.0 二进制、1.3.0 源码重建都试过），
##     而 shiny → lifecycle → rlang，所以连 shiny 也跟着崩（运行期间正常，
##     只在退出时崩）。orthologr 只在 R/retrieve_core_orthologs.R 里用
##     importFrom(rlang, .data)，我们不用那个函数，所以装包前把这一行去掉，
##     orthologr 就不再牵扯 rlang，后台计算进程能干净退出。
##
##  ② github.com 在这台机器上连不上（curl 直接 502 / exit 7），但
##     codeload.github.com 与 api.github.com 可达。所以源码包走 codeload，
##     DIAMOND 走 GitHub API 的 octet-stream 端点（它会 302 到
##     objects.githubusercontent.com，那个域名可达）。
##
##  ③ Bioconductor 的二进制包要连装依赖，R 的 download.file 常常卡住；
##     这里直接用 curl 下 zip 再本地装，缺哪个补哪个（restfulr / Rsamtools /
##     cigarillo 是 rtracklayer 的硬依赖）。
## =============================================================================

options(repos = c(CRAN = "https://cloud.r-project.org"))
options(timeout = 1800)
options(warn = 1)

lib <- .libPaths()[1]
app_dir <- normalizePath(".", winslash = "/")
ispkg <- function(p) p %in% rownames(installed.packages(lib.loc = lib))
say <- function(...) cat("\n==> ", ..., "\n")
ok <- function(p) cat(sprintf("  [OK ] %-14s %s\n", p,
                              tryCatch(as.character(packageVersion(p)), error = function(e) "")))
miss <- function(p) cat(sprintf("  [ ..] %-14s 缺失\n", p))

## ---------------------------------------------------------------- 1. CRAN 依赖
need_cran <- c("seqinr", "fs", "doParallel", "foreach", "benchmarkme", "curl")
for (p in need_cran) if (ispkg(p)) ok(p) else miss(p)
m <- need_cran[!vapply(need_cran, ispkg, logical(1))]
if (length(m)) {
  say("安装 CRAN 包：", paste(m, collapse = ", "))
  install.packages(m, dependencies = TRUE)
}

## ------------------------------------------------- 2. Bioconductor 依赖（本地装）
## orthologr 的 NAMESPACE 只 import Biostrings / Rcpp / Rdpack / data.table /
## foreach（rlang 见开头说明），但装包过程会顺带检查 rtracklayer / pwalign，
## 而 rtracklayer 又要求 restfulr + Rsamtools + cigarillo 齐活，缺一不可。
bioc_zip <- function(pkg, ver) {
  sprintf("https://bioconductor.org/packages/3.23/bioc/bin/windows/contrib/4.6/%s_%s.zip",
          pkg, ver)
}
bioc <- list(
  Biostrings  = "2.80.0", pwalign = "1.8.0", rtracklayer = "1.72.0",
  Rsamtools   = "2.28.0", cigarillo = "1.2.1"
)
zdir <- file.path(tempdir(), "ogzips")
dir.create(zdir, showWarnings = FALSE)
for (p in names(bioc)) {
  if (ispkg(p)) { ok(p); next }
  miss(p)
  z <- file.path(zdir, sprintf("%s_%s.zip", p, bioc[[p]]))
  url <- bioc_zip(p, bioc[[p]])
  dl <- system2("curl", c("-sL", "-o", shQuote(z), shQuote(url)), stdout = FALSE, stderr = FALSE)
  if (!file.exists(z) || file.size(z) < 10000) {
    cat("  [!!] 下载失败：", url, "\n"); next
  }
  install.packages(z, repos = NULL, type = "win.binary")
  if (ispkg(p)) ok(p) else {
    ## 版本对不上时退回到 BiocManager
    tryCatch(BiocManager::install(p, update = FALSE, ask = FALSE), error = function(e) NULL)
    if (ispkg(p)) ok(p) else cat("  [!!] ", p, " 仍未装上\n")
  }
}
## restfulr 在 CRAN（不在 Bioconductor）
if (!ispkg("restfulr")) {
  z <- file.path(zdir, "restfulr.zip")
  system2("curl", c("-sL", "-o", shQuote(z),
                    "https://cloud.r-project.org/bin/windows/contrib/4.6/restfulr_0.0.17.zip"))
  if (file.exists(z) && file.size(z) > 10000) install.packages(z, repos = NULL, type = "win.binary")
  if (ispkg("restfulr")) ok("restfulr") else cat("  [!!] restfulr 未装上\n")
}

## ------------------------------------------------------------- 3. orthologr 本体
if (ispkg("orthologr")) {
  ok("orthologr")
} else {
  say("下载 orthologr 源码（codeload，绕开被墙的 github.com）")
  td <- file.path(tempdir(), "orthologr_src")
  dir.create(td, showWarnings = FALSE)
  tgz <- file.path(td, "orthologr.tar.gz")
  system2("curl", c("-sL", "--retry", "3", "-o", shQuote(tgz),
                    "https://codeload.github.com/drostlab/orthologr/tar.gz/refs/heads/master"))
  if (!file.exists(tgz) || file.size(tgz) < 50000)
    stop("orthologr 源码下载失败，请手动下载后放到 ", tgz)
  utils::untar(tgz, exdir = td)
  src <- file.path(td, "orthologr-master")
  if (!dir.exists(src)) {
    d <- list.dirs(td, recursive = FALSE)
    src <- grep("orthologr", d, value = TRUE)[1]
  }
  cat("源码目录:", src, "\n")

  ## 去掉 rlang 依赖（原因见文件开头 ①）
  nsf <- file.path(src, "NAMESPACE")
  ns <- readLines(nsf, warn = FALSE)
  drop <- grepl("^import\\(rlang\\)|^importFrom\\(rlang", ns)
  if (any(drop)) {
    writeLines(ns[!drop], nsf)
    cat("已去掉 NAMESPACE 的 rlang 导入：", paste(ns[drop], collapse = " / "), "\n")
  }

  say("编译安装 orthologr（要 Rtools，约 2 分钟）")
  rcmd <- file.path(R.home("bin"), "R.exe")
  inst <- system2(rcmd, c("CMD", "INSTALL", "--no-multiarch", shQuote(normalizePath(src, winslash = "/"))),
                  stdout = TRUE, stderr = TRUE)
  cat(tail(inst, 6), sep = "\n")
  if (!ispkg("orthologr")) stop("orthologr 安装失败，上面是最后几行输出")
  ok("orthologr")
}

## -------------------------------------------------------------------- 4. DIAMOND
bin_dir <- file.path(app_dir, "bin")
dir.create(bin_dir, showWarnings = FALSE)
exe <- file.path(bin_dir, if (.Platform$OS.type == "windows") "diamond.exe" else "diamond")
if (file.exists(exe)) {
  ver <- tryCatch(system2(exe, "version", stdout = TRUE, stderr = TRUE), error = function(e) "")
  cat("\n==> DIAMOND 已在 bin/：", paste(head(ver, 1), collapse = ""), "\n")
} else {
  say("下载 DIAMOND2（GitHub API octet-stream 端点）")
  api <- "https://api.github.com/repos/bbuchfink/diamond/releases/latest"
  meta <- system2("curl", c("-s", shQuote(api)), stdout = TRUE)
  tag <- sub('.*"tag_name"\\s*:\\s*"([^"]+)".*', "\\1", paste(meta, collapse = ""))
  aid <- sub('.*"name"\\s*:\\s*"diamond-windows.zip"[^}]*?"id"\\s*:\\s*([0-9]+).*',
             "\\1", paste(meta, collapse = ""))
  if (!nzchar(aid)) aid <- sub('.*"id"\\s*:\\s*([0-9]+),\\s*"[^"]*",\\s*"name"\\s*:\\s*"diamond-windows\\.zip".*',
                               "\\1", paste(meta, collapse = ""))
  cat("版本:", tag, "| asset id:", aid, "\n")
  z <- file.path(tempdir(), "diamond-windows.zip")
  if (nzchar(aid) && grepl("^[0-9]+$", aid)) {
    system2("curl", c("-sL", "-H", "Accept: application/octet-stream", "-o", shQuote(z),
                      sprintf("https://api.github.com/repos/bbuchfink/diamond/releases/assets/%s", aid)))
  }
  if (!file.exists(z) || file.size(z) < 100000) {
    ## 兜底：直接拼 release 下载链接（有些网络下 github.com 是通的）
    system2("curl", c("-sL", "-o", shQuote(z),
                      sprintf("https://github.com/bbuchfink/diamond/releases/download/%s/diamond-windows.zip", tag)))
  }
  if (!file.exists(z) || file.size(z) < 100000) {
    cat("  [!!] DIAMOND 下载失败。可以手动下载 diamond-windows.zip 后把 diamond.exe 放到 ",
        bin_dir, "\n")
  } else {
    xd <- file.path(tempdir(), "diamond_x")
    utils::unzip(z, exdir = xd)
    f <- list.files(xd, recursive = TRUE, pattern = "^diamond(\\.exe)?$", full.names = TRUE)
    if (length(f)) {
      file.copy(f[1], exe, overwrite = TRUE)
      cat("已放到:", exe, "\n")
    } else cat("  [!!] zip 里没找到 diamond 可执行文件\n")
  }
}

## ----------------------------------------------------------------------- 5. 验收
cat("\n=================== 验收 ===================\n")
r <- system2(file.path(R.home("bin"), "Rscript.exe"),
             c("-e", shQuote(sprintf(
               'r <- tryCatch({library(orthologr); paste("orthologr", as.character(packageVersion("orthologr")))}, error = function(e) paste("ERR:", conditionMessage(e))); cat(r, "\\n")'))),
             stdout = TRUE, stderr = TRUE)
cat(paste(r, collapse = "\n"), "\n")
if (file.exists(exe)) {
  v <- system2(exe, "version", stdout = TRUE, stderr = TRUE)
  cat("diamond:", paste(head(v, 1), collapse = ""), "\n")
}
cat("\n提示：加载 orthologr 后不要在同进程再加载 shiny/rlang（退出时会 segfault，\n",
    "      这是本机 R 4.6.0 与 rlang 的问题，见本文件开头说明）。\n")
