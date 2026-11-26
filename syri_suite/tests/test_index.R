## =============================================================================
##  test_index.R  --  索引构建的正确性测试
##
##  用法（在 gene_browser 目录下）：
##    Rscript tests/test_index.R [db路径]
##  默认 db/tests/test.db（由演示数据构建）。
##  对真实库跑：Rscript tests/test_index.R db/gene_browser.db
## =============================================================================

suppressPackageStartupMessages({library(data.table); library(DBI); library(RSQLite)})

.script_dir <- (function() {
  a <- commandArgs(trailingOnly = FALSE)
  m <- a[startsWith(a, "--file=")]
  if (length(m)) return(normalizePath(dirname(sub("^--file=", "", m[[1L]]))))
  getwd()
})()
base_dir <- normalizePath(dirname(.script_dir))
source(file.path(base_dir, "R", "syri_io.R"), encoding = "UTF-8")
source(file.path(base_dir, "R", "gb_util.R"), encoding = "UTF-8")

args   <- commandArgs(trailingOnly = TRUE)
db_path <- if (length(args) >= 1L) args[1L] else file.path(base_dir, "db", "test.db")

PASS <- 0L; FAIL <- 0L
chk <- function(label, cond, extra = "") {
  ok <- isTRUE(cond)
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  cat(sprintf("  [%s] %s %s\n", if (ok) "PASS" else "FAIL", label,
              if (nzchar(extra)) paste0("(", extra, ")") else ""))
}

cat("== 1. 样本名 ==\n")
chk("zs_HTR001syri.out -> HTR001", gb_sample_name("zs_HTR001syri.out") == "HTR001")
chk("zs11_zs4syri.out -> zs4",     gb_sample_name("zs11_zs4syri.out") == "zs4")
chk("ZS_ZS9syri.out -> ZS9",       gb_sample_name("ZS_ZS9syri.out") == "ZS9")
chk("zs_EXpress617syri.out -> EXpress617",
    gb_sample_name("zs_EXpress617syri.out") == "EXpress617")
chk("zs_NYsyri.out -> NY",         gb_sample_name("zs_NYsyri.out") == "NY")
chk("sampleA_syri.out -> sampleA", gb_sample_name("sampleA_syri.out") == "sampleA")

cat("\n== 2. 库结构 ==\n")
con <- dbConnect(RSQLite::SQLite(), db_path)
on.exit(dbDisconnect(con), add = TRUE)
tabs <- dbListTables(con)
chk("存在 sv/gene/agg/meta/共享 表",
    all(c("sv", "gene", "cds", "utr5", "utr3", "agg_sample",
          "agg_sample_type_chr", "agg_sample_type_len", "agg_sample_len",
          "sv_shared", "sharing_hist", "meta") %in% tabs),
    paste(tabs, collapse = ","))

meta <- dbReadTable(con, "meta")
getm <- function(k) meta$value[meta$key == k]
n_total  <- as.numeric(getm("n_total_sv"))
n_sample <- as.integer(getm("n_samples"))
chk("meta 记录了样本数与总数", n_sample >= 1L && n_total > 0,
    paste(n_sample, n_total))
chk("sv 行数 == meta 的 n_total_sv",
    dbGetQuery(con, "SELECT COUNT(*) n FROM sv")$n == n_total)
chk("gene 行数 == meta 的 n_genes",
    dbGetQuery(con, "SELECT COUNT(*) n FROM gene")$n == as.numeric(getm("n_genes")))
chk("sv 表含全部必需列",
    all(c("sample","chr","start","end","type","class","len","id") %in%
          dbListFields(con, "sv")),
    paste(dbListFields(con, "sv"), collapse = ","))
chk("agg_sample 每样本一行",
    dbGetQuery(con, "SELECT COUNT(*) n FROM agg_sample")$n == n_sample)
chk("agg_sample_len 每样本一行",
    dbGetQuery(con, "SELECT COUNT(*) n FROM agg_sample_len")$n == n_sample)

## 三个聚合的口径交叉核对：
## agg_sample.n_total（含无坐标的 B 侧未比对记录）== type_chr 求和（只含有坐标的）+ 无坐标记录数
n_total <- sum(dbReadTable(con, "agg_sample")$n_total)
n_chr   <- sum(dbReadTable(con, "agg_sample_type_chr")$n)
n_unpl  <- dbGetQuery(con, "SELECT COUNT(*) n FROM sv WHERE chr IS NULL")$n
chk("agg_sample.n_total == type_chr 求和 + 无坐标记录",
    n_total == n_chr + n_unpl, paste(n_total, "=", n_chr, "+", n_unpl))

cat("\n== 3. 区间查询与 foverlaps 一致 ==\n")
if (n_sample <= 2L) {
  ## 演示库：用合成 GFF 的 gene1（scaffoldA01, 10000-15000, +）
  g <- dbGetQuery(con, "SELECT * FROM gene WHERE gene = 'gene1'")
  if (nrow(g) == 1L) {
    N <- 2000L
    w_start <- g$start - N; w_end <- g$end + N
    ## 直接读 sampleA 并 foverlaps 作为「真值」
    src <- list.files(file.path(base_dir, "..", "app", "tests", "demo"),
                      pattern = "^sampleA.*\\.out$", full.names = TRUE)
    if (length(src)) {
      dt <- gb_read_sv(src[1L], "sampleA")
      dt <- dt[!is.na(chr) & !is.na(start) & !is.na(end)]
      x <- dt[, .(chr, start, end, id)]
      y <- data.table::data.table(chr = g$chr, start = w_start, end = w_end)
      data.table::setkey(x, chr, start, end); data.table::setkey(y, chr, start, end)
      h <- data.table::foverlaps(x, y, type = "any", nomatch = NULL)
      expect <- sort(unique(h$id))
      got <- sort(dbGetQuery(con, paste0(
        "SELECT id FROM sv WHERE chr = '", g$chr, "' AND start <= ", w_end,
        " AND end >= ", w_start, " AND sample = 'sampleA'"))$id)
      chk("SQLite 区间查询结果与 foverlaps 完全一致",
          identical(got, expect), paste(length(got), "vs", length(expect)))
      chk("窗口内确实有命中（不是两个空集碰巧相等）", length(got) > 0L, length(got))
    } else {
      cat("  跳过：找不到演示 .out\n")
    }
  }
}

cat("\n== 4. 真实库附加检查（若存在）==\n")
real_db <- file.path(base_dir, "db", "gene_browser.db")
if (file.exists(real_db) && normalizePath(real_db) != normalizePath(db_path)) {
  rcon <- dbConnect(RSQLite::SQLite(), real_db)
  rm <- dbReadTable(rcon, "meta")
  dbDisconnect(rcon)
  cat(sprintf("  真实库样本数 %s、SV 总数 %s\n",
              rm$value[rm$key == "n_samples"],
              format(as.numeric(rm$value[rm$key == "n_total_sv"]), big.mark = ",")))
}

cat(sprintf("\n== 结果: PASS = %d  FAIL = %d ==\n", PASS, FAIL))
if (FAIL > 0) quit(status = 1)
