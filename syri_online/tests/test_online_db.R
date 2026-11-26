## =============================================================================
##  test_online_db.R  --  在线版裁剪库的完整验收测试
##
##  守的是「裁剪口径 + 聚合一致性」这两件事：这两类错误不会让页面报错，
##  只会让页面上的数字悄悄变错，所以必须用断言钉住。
##
##  用法（在 syri_online 目录下）：
##    Rscript tests/test_online_db.R [db路径]
## =============================================================================

suppressPackageStartupMessages({library(data.table); library(DBI); library(RSQLite)})

.script_dir <- (function() {
  a <- commandArgs(trailingOnly = FALSE)
  m <- a[startsWith(a, "--file=")]
  if (length(m)) return(normalizePath(dirname(sub("^--file=", "", m[[1L]]))))
  getwd()
})()
base_dir <- normalizePath(dirname(.script_dir))
source(file.path(base_dir, "R", "syri_io.R"),  encoding = "UTF-8")
source(file.path(base_dir, "R", "syri_gff.R"), encoding = "UTF-8")
source(file.path(base_dir, "R", "syri_plot.R"), encoding = "UTF-8")
source(file.path(base_dir, "R", "gb_util.R"),  encoding = "UTF-8")
source(file.path(base_dir, "R", "query.R"),    encoding = "UTF-8")
source(file.path(base_dir, "R", "gb_plot.R"),  encoding = "UTF-8")

args <- commandArgs(trailingOnly = TRUE)
db_path <- if (length(args) >= 1L) args[1L] else file.path(base_dir, "db", "gene_browser.db")
rds_path <- paste0(sub("\\.db$", "", db_path), ".len_by_file.rds")

## ---- 期望值（与 docs/edition_split_plan.md 第 5.1 / 8 节一致）----------------
KEEP_TYPES <- c("DUP", "INS", "DEL", "INV", "TRANS")
MIN_LEN    <- 10
EXP <- list(
  sv        = 902841L,
  sv_detail = 74430L,
  sv_shared = 135391L,
  gene      = 100919L,
  cds       = 526075L,
  utr5      = 29204L,
  utr3      = 26304L,
  TRANS     = 48998L,   # 该值不应因长度过滤而减少
  DUP       = 18699L,
  INV       = 6733L,
  DEL       = 470175L,
  INS       = 358236L,
  max_mb    = 150
)
KEEP_SQL <- paste0("('", paste(KEEP_TYPES, collapse = "','"), "')")

PASS <- 0L; FAIL <- 0L
chk <- function(label, cond, extra = "") {
  ok <- isTRUE(cond)
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  cat(sprintf("  [%s] %s %s\n", if (ok) "PASS" else "FAIL", label,
              if (nzchar(extra)) paste0("(", extra, ")") else ""))
}
q <- function(sql) DBI::dbGetQuery(con, sql)[[1]]

cat(sprintf("== 库文件：%s（%.1f MB）==\n", basename(db_path), file.size(db_path) / 1024^2))
chk("库文件存在且体积合理",
    file.exists(db_path) && file.size(db_path) / 1024^2 <= EXP$max_mb,
    sprintf("%.1f MB <= %d MB", file.size(db_path) / 1024^2, EXP$max_mb))

con <- gb_open_db(db_path)
on.exit(try(dbDisconnect(con), add = TRUE), add = TRUE)

# ---------------------------------------------------------------- 1. 行数
cat("== 1. 表行数 ==\n")
for (tbl in c("sv", "sv_detail", "sv_shared", "gene", "cds", "utr5", "utr3")) {
  n <- q(sprintf('SELECT COUNT(*) FROM "%s"', tbl))
  chk(sprintf("%-10s = %s", tbl, format(EXP[[tbl]], big.mark = ",")),
      n == EXP[[tbl]], sprintf("实际 %s", format(n, big.mark = ",")))
}

# ---------------------------------------------------------------- 2. 双闸门
cat("== 2. 裁剪闸门（都必须为 0）==\n")
chk("sv 无非五类", q(sprintf("SELECT COUNT(*) FROM sv WHERE type NOT IN %s", KEEP_SQL)) == 0L)
chk("sv 无 len < 10", q("SELECT COUNT(*) FROM sv WHERE len < 10") == 0L)
chk("sv 无 len IS NULL", q("SELECT COUNT(*) FROM sv WHERE len IS NULL") == 0L)
chk("sv_shared 无非五类",
    q(sprintf("SELECT COUNT(*) FROM sv_shared WHERE type NOT IN %s", KEEP_SQL)) == 0L)
chk("sv_shared 无 len < 10", q("SELECT COUNT(*) FROM sv_shared WHERE len < 10") == 0L)
chk("sv_detail 无非五类",
    q(sprintf("SELECT COUNT(*) FROM sv_detail WHERE Type NOT IN %s", KEEP_SQL)) == 0L)

# ---------------------------------------------------------------- 3. 重排未误伤
## 这一组是「长度条件不能误伤结构重排」的回归断言：
## TRANS / DUP / INV 三类天然全部 >= 10 bp，加长度过滤后行数必须分毫不动。
cat("== 3. 结构重排三类完整保留（长度条件不得误伤）==\n")
for (tp in c("TRANS", "DUP", "INV", "DEL", "INS")) {
  n <- q(sprintf("SELECT COUNT(*) FROM sv WHERE type = '%s'", tp))
  chk(sprintf("%-6s = %s", tp, format(EXP[[tp]], big.mark = ",")),
      n == EXP[[tp]], sprintf("实际 %s", format(n, big.mark = ",")))
}

# ---------------------------------------------------------------- 4. 聚合一致性
cat("== 4. 聚合表与明细一致 ==\n")
n_sv <- q("SELECT COUNT(*) FROM sv")
chk("SUM(agg_sample.n_total) = COUNT(sv)",
    q("SELECT SUM(n_total) FROM agg_sample") == n_sv)
chk("SUM(agg_sample_type_chr.n) = 有坐标的 sv 行数",
    q("SELECT SUM(n) FROM agg_sample_type_chr") ==
      q("SELECT COUNT(*) FROM sv WHERE chr IS NOT NULL"))
chk("SUM(agg_sample_len.n) = len>0 且非 SNP 的行数",
    q("SELECT SUM(n) FROM agg_sample_len") ==
      q("SELECT COUNT(*) FROM sv WHERE len IS NOT NULL AND len > 0 AND type <> 'SNP'"))
chk("agg_sample 覆盖全部样本",
    q("SELECT COUNT(*) FROM agg_sample") == q("SELECT COUNT(DISTINCT sample) FROM sv"))

## 类型分位表内部自洽：min <= q1 <= median <= q3 <= max
bad <- q("SELECT COUNT(*) FROM agg_sample_type_len
           WHERE NOT (min <= q1 AND q1 <= median AND median <= q3 AND q3 <= max)")
chk("agg_sample_type_len 分位数单调", bad == 0L, sprintf("异常 %d 行", bad))

## 共享度直方图必须覆盖 n_samples = 1..15 且合计 = meta.n_distinct_sv
meta <- gb_meta(con)
hist_tbl <- DBI::dbGetQuery(con, "SELECT n_samples, n_distinct FROM sharing_hist")
chk("sharing_hist 合计 = meta.n_distinct_sv",
    sum(hist_tbl$n_distinct) == as.numeric(meta$n_distinct_sv),
    sprintf("%s vs %s", format(sum(hist_tbl$n_distinct), big.mark = ","), meta$n_distinct_sv))
chk("sharing_hist 最小档位是 1（私有）", min(hist_tbl$n_samples) == 1L)

## sv_shared 的 n_samples 必须等于 sv 里实际样本数（抽查 200 组）
## 这一条能抓住「sv 裁了但 sv_shared 没重算」的错误
set.seed(1)
spot <- DBI::dbGetQuery(con,
  'SELECT chr, start, "end" AS e, type, len, n_samples FROM sv_shared
   ORDER BY RANDOM() LIMIT 200')
bad_n <- 0L
for (i in seq_len(nrow(spot))) {
  ## 注意：data.frame 的单下标 spot[i] 取的是「列」，这里必须用 spot[i, ]
  r <- spot[i, , drop = FALSE]
  real <- q(sprintf(
    'SELECT COUNT(DISTINCT sample) FROM sv WHERE chr = \'%s\' AND start = %s
       AND "end" = %s AND type = \'%s\' AND len = %s',
    r$chr, format(r$start, scientific = FALSE), format(r$e, scientific = FALSE),
    r$type, format(r$len, scientific = FALSE)))
  if (real != r$n_samples) bad_n <- bad_n + 1L
}
chk("sv_shared.n_samples 抽查 200 组全部正确", bad_n == 0L,
    sprintf("异常 %d 组", bad_n))

# ---------------------------------------------------------------- 5. meta
cat("== 5. meta ==\n")
chk("meta.n_total_sv = sv 行数", as.numeric(meta$n_total_sv) == n_sv)
chk("meta.n_shared_sv = sv_shared 行数",
    as.numeric(meta$n_shared_sv) == q("SELECT COUNT(*) FROM sv_shared"))
chk("meta.edition = online", identical(as.character(meta$edition), "online"))
chk("meta.keep_types = 五类",
    identical(as.character(meta$keep_types), paste(KEEP_TYPES, collapse = ",")))
chk("meta.min_len = 10", as.numeric(meta$min_len) == MIN_LEN)
chk("meta.n_dropped_sv = 源库 - 产物",
    as.numeric(meta$n_dropped_sv) ==
      as.numeric(meta$src_n_total_sv) - as.numeric(meta$n_total_sv),
    sprintf("%s", format(as.numeric(meta$n_dropped_sv), big.mark = ",")))
chk("meta.drop_snp 仍为 1（沿用 SNP 排除口径）",
    identical(as.character(meta$drop_snp), "1"))
chk("meta.n_snp 保留（页面要显示「已排除 SNP」）",
    !is.null(meta$n_snp) && as.numeric(meta$n_snp) > 0,
    sprintf("%s", format(as.numeric(meta$n_snp), big.mark = ",")))

# ---------------------------------------------------------------- 6. 长度缓存
cat("== 6. 长度向量缓存（密度曲线用）==\n")
chk("rds 存在", file.exists(rds_path), basename(rds_path))
lb <- gb_load_lengths(rds_path)
chk("rds 可读且为具名 list", is.list(lb) && length(lb) > 0)
n_vec <- sum(vapply(lb, function(p) sum(vapply(p, length, 0L)), 0L))
chk("rds 向量总数 = sv 中 len>0 的行数",
    n_vec == q("SELECT COUNT(*) FROM sv WHERE len IS NOT NULL AND len > 0"),
    sprintf("%s", format(n_vec, big.mark = ",")))
chk("rds 类型集合 = 五类",
    identical(sort(unique(unlist(lapply(lb, names)))), sort(KEEP_TYPES)),
    paste(sort(unique(unlist(lapply(lb, names)))), collapse = ","))

# ---------------------------------------------------------------- 7. 索引
cat("== 7. 索引 ==\n")
idx <- DBI::dbGetQuery(con,
  "SELECT name FROM sqlite_master WHERE type = 'index' AND sql IS NOT NULL")$name
for (nm in c("idx_sv_chr", "idx_sv_sample", "idx_sv_len",
             "idx_shared_chr", "idx_shared_n",
             "idx_gene_chr", "idx_gene_id", "idx_detail_sm")) {
  chk(sprintf("索引 %-14s 存在", nm), nm %in% idx)
}

# ---------------------------------------------------------------- 8. 应用层冒烟
cat("== 8. 应用层冒烟（用 App 自己的函数读库）==\n")
d <- gb_dashboard(con)
chk("gb_dashboard 返回 15 个样本", nrow(d$sample) == 15L)
chk("gb_dashboard 总数为裁剪后口径", sum(d$sample$n_total) == n_sv)
chk("gb_dashboard 只出现五类",
    setequal(unique(d$type_chr$type), KEEP_TYPES),
    paste(sort(unique(d$type_chr$type)), collapse = ","))
chk("gb_dashboard SR = sv_detail 行数", sum(d$sample$n_SR) == EXP$sv_detail,
    sprintf("%s", format(sum(d$sample$n_SR), big.mark = ",")))

dd <- gb_detail(con, d$sample$sample[1], classes = "SR")
chk("gb_detail(SR) 有数据", nrow(dd) > 0, sprintf("%d 行", nrow(dd)))

g <- q("SELECT gene FROM gene WHERE gene LIKE 'Bna%' LIMIT 1")
gi <- gb_gene_info(con, g)
chk("gb_gene_info 能定位基因", !is.null(gi) && identical(gi$gene, g), g)

sh <- gb_sharing_hist(con)
chk("gb_sharing_hist 有 15 档", nrow(sh) == 15L)

# ---------------------------------------------------------------- 汇总
cat(sprintf("\n==== 通过 %d / 失败 %d ====\n", PASS, FAIL))
if (FAIL > 0L) quit(status = 1L)
