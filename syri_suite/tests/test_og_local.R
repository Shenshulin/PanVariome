## =============================================================================
##  test_og_local.R  --  本机同源推断引擎（orthologr + DIAMOND2）测试
##
##  用法（在 syri_suite 目录下）：
##    Rscript tests/test_og_local.R
##
##  分两段：
##    A. 纯函数：读 FASTA 基因 ID、基因对 → 连通分量 → 写出 OrthoFinder 同构目录。
##       不碰 DIAMOND，任何机器都能跑，是必须全绿的部分。
##    B. 引擎可用性 + 端到端（需要 orthologr 与 DIAMOND2）：
##       装了就真跑一遍 3 个小物种；没装就跳过并打印提示（不算失败）。
##
##  为什么 B 段允许跳过：分发包里带 DIAMOND，但开发机上可能没装 orthologr，
##  不能让"没装依赖"和"代码坏了"混为一谈。
## =============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

base_dir <- normalizePath(".")
setwd(base_dir)
source("R/og_local.R", encoding = "UTF-8")

PASS <- 0L; FAIL <- 0L; SKIP <- 0L
chk <- function(label, cond, extra = "") {
  ok <- isTRUE(cond)
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  cat(sprintf("  [%s] %s %s\n", if (ok) "PASS" else "FAIL", label,
              if (nzchar(extra)) paste0("(", extra, ")") else ""))
}
skip <- function(label, why) {
  SKIP <<- SKIP + 1L
  cat(sprintf("  [SKIP] %s (%s)\n", label, why))
}

tmp <- file.path(tempdir(), "og_local_test")
unlink(tmp, recursive = TRUE)
dir.create(tmp, recursive = TRUE)

## ---------------------------------------------------------------- A1 读 FASTA
cat("\n== A1 读 FASTA 基因 ID ==\n")
fa <- file.path(tmp, "t.fa")
writeLines(c(">g1 some description here", "MKVLAAGIVGLNLGGPETLEDVRP",
             ">g2", "MKVLAAGIVGL", "NLGGPETLEDV",
             ">  g3  ", "ACDEFGHIKLM",
             "not a header line",
             ">g4", "ACDE"), con = fa)
ids <- og_fasta_ids(fa)
chk("读出 4 个基因", length(ids) == 4L, paste(ids, collapse = ","))
chk("只取 header 第一个字段", identical(ids, c("g1", "g2", "g3", "g4")))
chk("不存在的文件返回空", length(og_fasta_ids(file.path(tmp, "nope.fa"))) == 0L)

## ------------------------------------------------- A2 物种对展开
cat("\n== A2 物种对展开 ==\n")
p2 <- .og_pair_index(2L); p3 <- .og_pair_index(3L); p1 <- .og_pair_index(1L)
chk("2 个物种 → 1 对", nrow(p2) == 1L && p2$i == 1L && p2$j == 2L)
chk("3 个物种 → 3 对", nrow(p3) == 3L && all(p3$i < p3$j))
chk("1 个物种 → 0 对", nrow(p1) == 0L)

## ------------------------------------------------- A3 连通分量
cat("\n== A3 基因对 → 同源群 ==\n")
##  节点 key 一律是 "物种|基因"（og_local_compute 就是这么造的）：
##  a-b-e 一条链，c-d 一条链，f 孤立
nodes <- c("S1|a" = "S1", "S2|b" = "S2", "S1|c" = "S1",
           "S2|d" = "S2", "S1|e" = "S1", "S3|f" = "S3")
pairs <- data.frame(q_sp = c("S1", "S2", "S1"),
                    q_id = c("a", "b", "c"),
                    s_sp = c("S2", "S1", "S2"),
                    s_id = c("b", "e", "d"), stringsAsFactors = FALSE)
cl <- og_pairs_cluster(nodes, pairs)
sizes <- sort(vapply(cl$clusters, length, integer(1)))
chk("分成 2 个同源群", length(cl$clusters) == 2L, paste(length(cl$clusters)))
chk("组大小为 2 和 3", identical(sizes, c(2L, 3L)), paste(sizes, collapse = ","))
chk("孤立基因进未分配", identical(cl$unassigned, "S3|f"),
    paste(cl$unassigned, collapse = ","))
chk("链 a-b-e 在同一个组里",
    any(vapply(cl$clusters, function(v) all(c("S1|a", "S2|b", "S1|e") %in% v), logical(1))))
## 一个基因对都没有：全部未分配，且不能报错
cl0 <- og_pairs_cluster(nodes, pairs[0, ])
chk("空基因对时全部未分配", length(cl0$clusters) == 0L && length(cl0$unassigned) == 6L)
## 节点为空也不能报错
cle <- og_pairs_cluster(character(0), pairs)
chk("空输入不报错", length(cle$clusters) == 0L && length(cle$unassigned) == 0L)

## ------------------------------------------------- A4 写出 OrthoFinder 同构目录
cat("\n== A4 写出 OrthoFinder 同构目录 ==\n")
od <- file.path(tmp, "Results_local")
## 第二组里 S2 有两个成员（并联同源），用来验证逗号连接与计数
clusters <- list(c("S1|a", "S2|b"), c("S1|c", "S2|d", "S2|d2", "S3|z"))
w <- og_write_orthofinder(clusters, c("S1|f", "S2|g"), c("S1", "S2", "S3"), od)
chk("写出成功", isTRUE(w$ok))
ogf <- file.path(od, "Orthogroups", "Orthogroups.tsv")
chk("Orthogroups.tsv 存在", file.exists(ogf))
dt <- fread(ogf, sep = "\t", header = TRUE, colClasses = "character")
chk("列顺序 = Orthogroup + 物种", identical(names(dt), c("Orthogroup", "S1", "S2", "S3")))
chk("2 行同源群", nrow(dt) == 2L)
chk("OG 编号从 OG0000000 起", identical(dt$Orthogroup, c("OG0000000", "OG0000001")))
chk("组内成员用逗号连接", any(grepl(", ", dt$S2, fixed = TRUE)), paste(dt$S2, collapse = " | "))
gc_ <- fread(file.path(od, "Orthogroups", "Orthogroups.GeneCount.tsv"),
             sep = "\t", header = TRUE, colClasses = "character")
chk("GeneCount 有 Total 列", "Total" %in% names(gc_))
chk("计数与成员数一致", all(gc_$Total == c("2", "4")), paste(gc_$Total, collapse = ","))
chk("同物种多成员计数为 2", gc_$S2[2] == "2", gc_$S2[2])
chk("缺员物种计数为 0", gc_$S3[1] == "0")
un <- fread(file.path(od, "Orthogroups", "Orthogroups_UnassignedGenes.tsv"),
            sep = "\t", header = TRUE, colClasses = "character")
chk("未分配基因 2 行", nrow(un) == 2L)
chk("标定本地引擎的 LOCAL_ENGINE.txt", file.exists(file.path(od, "LOCAL_ENGINE.txt")))

## 空同源群（比对一个都没中）不能把写出函数打崩——这是实测踩到的 bug
od0 <- file.path(tmp, "Results_empty")
w0 <- tryCatch(og_write_orthofinder(list(), "S1|f", c("S1", "S2"), od0),
               error = function(e) e)
chk("零同源群也能写出", !inherits(w0, "error") && isTRUE(w0$ok))
if (!inherits(w0, "error")) {
  dt0 <- fread(file.path(od0, "Orthogroups", "Orthogroups.tsv"),
               sep = "\t", header = TRUE, colClasses = "character")
  chk("零同源群时只有表头", nrow(dt0) == 0L && ncol(dt0) == 3L)
  gc0 <- fread(file.path(od0, "Orthogroups", "Orthogroups.GeneCount.tsv"),
               sep = "\t", header = TRUE, colClasses = "character")
  chk("零同源群时 GeneCount 也只有表头", nrow(gc0) == 0L)
}

## ------------------------------------------------- A5 引擎状态结构
cat("\n== A5 引擎状态 ==\n")
st <- og_local_status(refresh = TRUE)
chk("返回必备字段",
    all(c("ok", "orthologr_ok", "diamond_ok", "method_default", "error") %in% names(st)))
chk("默认方法是 DIAMOND_RBH", identical(st$method_default, "DIAMOND_RBH"))
chk("不可用时给出中文原因", isTRUE(st$ok) || nzchar(st$error),
    if (nzchar(st$error)) st$error else "引擎就绪")
chk("不带 DIAMOND 时不会谎报可用", isTRUE(st$ok) == (st$orthologr_ok && st$diamond_ok))

## ------------------------------------- A6 后台进程：库路径与失败落盘
## worker 是裸 Rscript 起的：库路径或任务文件一有问题，它必须自己把 failed
## 写进 status.json，否则主进程只看到「排队」，界面上一点原因都不显示。
cat("\n== A6 后台进程（库路径 / 失败落盘）==\n")
rscript <- file.path(R.home("bin"),
                     if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
worker <- file.path(base_dir, "scripts", "og_local_worker.R")
chk("worker 脚本存在", file.exists(worker))

env_libs <- og_libs_env()
chk("R_LIBS 非空且含库目录",
    nzchar(env_libs) && grepl("library", env_libs), env_libs)

run_worker <- function(job, set_env = NULL) {
  dir.create(job, recursive = TRUE, showWarnings = FALSE)
  old <- if (is.null(set_env)) character(0) else Sys.getenv(names(set_env))
  if (!is.null(set_env)) do.call(Sys.setenv, as.list(set_env))
  on.exit({
    for (i in seq_along(old)) {
      if (nzchar(old[[i]]))
        do.call(Sys.setenv, stats::setNames(list(old[[i]]), names(old)[i]))
      else Sys.unsetenv(names(old)[i])
    }
  }, add = TRUE)
  system2(rscript, c(shQuote(worker), shQuote(job)), wait = TRUE,
          stdout = file.path(job, "worker.log"),
          stderr = file.path(job, "worker.log"))
  p <- file.path(job, "status.json")
  if (!file.exists(p)) return(list(state = NA_character_, message = ""))
  d <- tryCatch(jsonlite::fromJSON(p, simplifyVector = TRUE),
                error = function(e) list())
  list(state = d$state %||% NA_character_, message = d$message %||% "")
}

## ① 没有 task.json
j1 <- file.path(tmp, "job_notask")
r1 <- run_worker(j1)
chk("缺 task.json → 状态写成 failed", identical(r1$state, "failed"), r1$state)
chk("缺 task.json → 原因说清楚", grepl("任务文件不存在", r1$message), r1$message)
chk("缺 task.json → 也写了 report.json", file.exists(file.path(j1, "report.json")))

## ② task.json 是坏 JSON
j2 <- file.path(tmp, "job_badjson")
dir.create(j2, recursive = TRUE, showWarnings = FALSE)
writeLines('{"app_dir": ', file.path(j2, "task.json"))
r2 <- run_worker(j2)
chk("坏 JSON → 状态写成 failed", identical(r2$state, "failed"), r2$state)
chk("坏 JSON → 提示无法解析", grepl("无法解析", r2$message), r2$message)

## ③ 库路径全断时要点名说 jsonlite 缺失（系统库里正好有就跳过）
j3 <- file.path(tmp, "job_nolib")
dir.create(j3, recursive = TRUE, showWarnings = FALSE)
writeLines(paste0('{"app_dir":"', gsub("\\\\", "/", base_dir), '"}'),
           file.path(j3, "task.json"))
r3 <- run_worker(j3, c(R_LIBS = "", LOCALAPPDATA = file.path(tmp, "no_local"),
                       USERPROFILE = file.path(tmp, "no_user")))
if (identical(r3$state, "failed") && grepl("jsonlite", r3$message)) {
  chk("库路径缺失时点名 jsonlite", TRUE)
} else {
  skip("库路径缺失时点名 jsonlite", "本机系统库里就有 jsonlite，构造不出来")
}

## ------------------------------------- A7 比对全失败不能算成功
## 全部物种对都报错时若仍返回 ok=TRUE，用户会拿到一张 0 个同源群的空表，
## 还以为是「真的没有同源」。这里用不存在的 fasta 触发失败。
cat("\n== A7 全部比对失败要报错 ==\n")
if (!isTRUE(st$ok)) {
  skip("全部比对失败要报错", paste("引擎不可用：", st$error))
} else {
  rbad <- og_local_rbh(c(file.path(tmp, "nope1.fa"), file.path(tmp, "nope2.fa")),
                       c("X", "Y"), threads = 1L, eval = "1E-3")
  chk("全部对失败 → ok 为假", !isTRUE(rbad$ok))
  chk("错误信息写明全部失败", grepl("全部 1 对", rbad$error %||% ""),
      rbad$error %||% "")
  chk("失败按「X × Y」记名（不按物种名覆盖）",
      identical(names(rbad$errors), "X × Y"),
      paste(names(rbad$errors), collapse = ","))
}

## ------------------------------------- A8 并发 cwd 隔离（2026-11-06 修复）
## orthologr::diamond() 里 set_blast(makedb = TRUE) 发生在
##   setwd(file.path(tempdir(), "_blast_db")) 之前，makedb 用【相对路径】
##   -d diamonddb_<subject>.dmnd 把库写到 worker 的当前工作目录。裸 Rscript
##   worker 继承主 Shiny 进程的 cwd；两个并发 family 任务都拿 g001.faa 当第一个
##   subject，就会同时写同一个 .dmnd，Windows 报 Permission denied（实机 6 个
##   基因组全失败）。修复 = worker 切到 job_dir/wd 专属目录 + OG_APP_DIR 保留
##   app 绝对路径 + Shiny 侧阻止同会话重复提交。这里锁死接线，防回归。
cat("\n== A8 并发 cwd 隔离（worker 专属工作目录）==\n")
read_src <- function(p) paste(
  suppressWarnings(readLines(p, warn = FALSE, encoding = "UTF-8")), collapse = "\n")
worker_src <- read_src(worker)
local_src  <- read_src("R/og_local.R")
module_src <- read_src("R/og_module.R")
chk("worker 创建任务专属 wd 目录",
    grepl('wd_dir <- file.path(job_dir, "wd")', worker_src, fixed = TRUE))
chk("worker 写探针确认 wd 可写",
    grepl('probe <- file.path(wd_dir, ".writable")', worker_src, fixed = TRUE))
chk("worker 切入专属工作目录",
    grepl("setwd(wd_dir)", worker_src, fixed = TRUE))
chk("worker 把 app 绝对路径写进 OG_APP_DIR",
    grepl('Sys.setenv(OG_APP_DIR = task$app_dir %||% "")', worker_src, fixed = TRUE))
chk("og_local.R 用 OG_APP_DIR 找自带 diamond.exe",
    grepl('Sys.getenv("OG_APP_DIR", unset = "")', local_src, fixed = TRUE))
chk("og_module.R 阻止同会话重复提交",
    grepl('if (identical(st$state, "running")) return()', module_src, fixed = TRUE))

## ------------------------------------- A9 DIAMOND 临时目录（2026-11-06 真实根因）
## 部分 Windows 机器禁止 DIAMOND 在 %TEMP% 下创建 .dmnd 二进制数据库：
## R 写 .fasta 正常，DIAMOND 写 .dmnd 报 Permission denied（C 盘 Temp 任何目录
## 都失败，D 盘正常，换输出名/换线程数都不影响）。job_dir 在系统 Temp 下，
## 所以 TMPDIR 绝不能指向 job_dir/tmp，必须经 .og_tmp_root() 的迷你库探针挑目录。
cat("\n== A9 DIAMOND 临时目录（避开系统 Temp）==\n")
chk("定义 .og_tmp_root()",
    grepl(".og_tmp_root <- function", local_src, fixed = TRUE))
chk("探针真的调用 diamond makedb",
    grepl('"makedb"', local_src, fixed = TRUE))
chk("探针以 .dmnd 是否落盘为准",
    grepl('paste0(pre, ".dmnd")', local_src, fixed = TRUE))
chk("候选含 app_dir/.og_work",
    grepl('file.path(app_dir, ".og_work")', local_src, fixed = TRUE))
chk("支持 OG_WORK_ROOT 覆盖",
    grepl('Sys.getenv("OG_WORK_ROOT", unset = "")', local_src, fixed = TRUE))
chk("submit 用 .og_tmp_root 而非 job_dir/tmp",
    grepl("tmp_root <- .og_tmp_root(app_dir, job_dir)", local_src, fixed = TRUE) &&
    !grepl('tmp_root <- file.path(job_dir, "tmp")', local_src, fixed = TRUE))
tr <- tryCatch(.og_tmp_root(base_dir, file.path(tmp, "job_probe")),
               error = function(e) e)
chk("动态探针能返回可用目录",
    !inherits(tr, "error") && is.character(tr) && length(tr) == 1L &&
      dir.exists(tr),
    if (inherits(tr, "error")) conditionMessage(tr) else tr)
## 把最高优先级候选硬指到一个「不是目录」的路径，探针必须跳过并回退。
## 用确定不可用的路径而非系统 Temp，保证断言与机器安全策略无关；本机
## C 盘 Temp 不可建 .dmnd 的实机对照见 _pvtest/probe_makedb.R 与 check_tmp_root.R。
bad <- file.path(tmp, "not_a_dir")
writeLines("x", bad, useBytes = TRUE)
old_ov <- Sys.getenv("OG_WORK_ROOT", unset = NA_character_)
Sys.setenv(OG_WORK_ROOT = bad)
tr2 <- tryCatch(.og_tmp_root(base_dir, file.path(tmp, "job_probe2")),
                error = function(e) e)
if (is.na(old_ov)) Sys.unsetenv("OG_WORK_ROOT") else Sys.setenv(OG_WORK_ROOT = old_ov)
chk("探针跳过不可用候选并回退",
    !inherits(tr2, "error") && !grepl("not_a_dir", tr2, fixed = TRUE) &&
      dir.exists(tr2),
    if (inherits(tr2, "error")) conditionMessage(tr2) else tr2)

## ------------------------------------------------- B 端到端（需要引擎）
cat("\n== B 端到端（需要 orthologr + DIAMOND2）==\n")
if (!isTRUE(st$ok)) {
  skip("端到端计算", paste("引擎不可用：", st$error))
} else {
  ## 造三份小蛋白：B 由 A 前 10 条突变 12% 而来，C 由 A 前 6 条突变 25% 而来
  set.seed(7)
  aa <- strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1]]
  rnd <- function(n) paste(sample(aa, n, replace = TRUE), collapse = "")
  mut <- function(s, rate) {
    v <- strsplit(s, "")[[1]]; k <- max(1, round(length(v) * rate))
    v[sample(seq_along(v), k)] <- sample(aa, k, replace = TRUE); paste(v, collapse = "")
  }
  A <- vapply(1:12, function(i) rnd(80), character(1))
  B <- c(vapply(A[1:8], mut, character(1), rate = 0.10),
         vapply(1:4, function(i) rnd(80), character(1)))
  C <- c(vapply(A[1:5], mut, character(1), rate = 0.20),
         vapply(1:3, function(i) rnd(80), character(1)))
  wf <- function(x, f) {
    con <- file(f, "w"); on.exit(close(con))
    for (i in seq_along(x)) {
      writeLines(paste0(">", names(x)[i]), con)
      for (k in seq(1, nchar(x[i]), by = 60)) writeLines(substr(x[i], k, k + 59), con)
    }
  }
  names(A) <- sprintf("A%02d", seq_along(A))
  names(B) <- sprintf("B%02d", seq_along(B))
  names(C) <- sprintf("C%02d", seq_along(C))
  fA <- file.path(tmp, "A.fa"); fB <- file.path(tmp, "B.fa"); fC <- file.path(tmp, "C.fa")
  wf(A, fA); wf(B, fB); wf(C, fC)

  out2 <- file.path(tmp, "Results_e2e")
  lg <- character(0)
  r <- og_local_compute(c(fA, fB, fC), c("SpA", "SpB", "SpC"), out2,
                        threads = 2L, eval = "1E-3",
                        log = function(x) lg <<- c(lg, x),
                        progress = function(f, tot, phase, message) NULL)
  chk("端到端跑成功", isTRUE(r$ok), if (nzchar(r$error %||% "")) r$error else "")
  if (isTRUE(r$ok)) {
    rp <- r$report
    cat("    同源群:", rp$n_og, "| 已分配:", rp$n_assigned,
        "| 未分配:", rp$n_unassigned, "| 基因总数:", rp$n_gene_total, "\n")
    chk("基因总数 = 12+12+8", rp$n_gene_total == 32L)
    chk("至少找回 5 个同源群（前 5 条三物种都该有）", rp$n_og >= 5L, paste0("实际 ", rp$n_og))
    chk("已分配 + 未分配 = 总基因数",
        rp$n_assigned + rp$n_unassigned == rp$n_gene_total)
    chk("同源群里三物种成员都在",
        any(vapply(strsplit(readLines(file.path(out2, "Orthogroups", "Orthogroups.tsv")),
                            "\t"), function(v) all(nzchar(v[2:4])), logical(1))))
    chk("报告写明引擎是 orthologr", identical(rp$engine, "orthologr"))
    chk("报告写明 DIAMOND 版本", nzchar(rp$diamond_version %||% ""), rp$diamond_version)
    chk("日志里有物种对进度", any(grepl("SpA × SpB", lg, fixed = TRUE)))
  }
}

## ---------------------------------------------------------------- 汇总
cat(sprintf("\n==== 结果：%d 通过 / %d 失败 / %d 跳过 ====\n", PASS, FAIL, SKIP))
quit(save = "no", status = if (FAIL > 0L) 1L else 0L)
