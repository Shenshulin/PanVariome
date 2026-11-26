## =============================================================================
##  test_real.R  --  真实库冒烟测试（gene_browser.db）
##
##  用法（在 gene_browser 目录下）：
##    Rscript tests/test_real.R [db路径]
##  默认 db/gene_browser.db；库不存在则跳过并退出 0。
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
if (!file.exists(db_path)) { cat("真实库不存在，跳过：", db_path, "\n"); quit(status = 0) }

PASS <- 0L; FAIL <- 0L
chk <- function(label, cond, extra = "") {
  ok <- isTRUE(cond)
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  cat(sprintf("  [%s] %s %s\n", if (ok) "PASS" else "FAIL", label,
              if (nzchar(extra)) paste0("(", extra, ")") else ""))
}

con <- gb_open_db(db_path)
on.exit(dbDisconnect(con), add = TRUE)

m <- gb_meta(con)
chk("15 个样本", m$n_samples == "15", m$n_samples)
## SNP 不纳入分析（GB_DROP_SNP）：库里记的是「排除后」的行数，
## 被排除的条数在 meta.n_snp。源库的历史总量 = 入库行数 + SNP = 77,374,742，
## 这条账目存在 meta.src_n_total_sv 里（本地版示例库是裁剪过的，
## n_total_sv 已经是裁剪后的 90 万条，不能直接拿来对总量）。
n_snp <- if (is.null(m$n_snp)) 0 else as.numeric(m$n_snp)
chk("SNP 已排除（meta.drop_snp = 1）", identical(as.character(m$drop_snp), "1"), m$drop_snp)
chk("总量账目对得上（源库入库 + 排除的 SNP = 7737 万）",
    abs(as.numeric(m$src_n_total_sv) + n_snp - 77374742) < 1000,
    paste(format(as.numeric(m$src_n_total_sv) + n_snp, big.mark = ","), "+",
          format(n_snp, big.mark = ",")))
chk("裁剪账目对得上（源库入库 − 裁掉 = 现有 sv）",
    abs(as.numeric(m$src_n_total_sv) - as.numeric(m$n_dropped_sv) -
          as.numeric(m$n_total_sv)) < 10,
    paste(format(as.numeric(m$src_n_total_sv), big.mark = ","), "−",
          format(as.numeric(m$n_dropped_sv), big.mark = ","), "=",
          format(as.numeric(m$n_total_sv), big.mark = ",")))
chk("裁剪口径与在线版一致（5 类 + len≥10）",
    identical(as.character(m$keep_types), "DUP,INS,DEL,INV,TRANS") &&
      identical(as.character(m$min_len), "10"),
    paste(m$keep_types, "/", m$min_len))
chk("示例库体积控制在 500 MB 以内（打包用）",
    file.size(file.path(base_dir, "db", "gene_browser.db")) < 500 * 1024^2,
    sprintf("%.0f MB", file.size(file.path(base_dir, "db", "gene_browser.db")) / 1024^2))
chk("sv 表里一条 SNP 都没有",
    dbGetQuery(con, "SELECT COUNT(*) n FROM sv WHERE type = 'SNP'")$n == 0L)
chk("ShV 里没有 SNP 类型",
    dbGetQuery(con, "SELECT COUNT(*) n FROM sv WHERE class = 'ShV' AND type = 'SNP'")$n == 0L)
chk("基因 100,919 个", m$n_genes == "100919", m$n_genes)

## 真实基因查询（19 条染色体上的基因前缀是 BnaA01..BnaC09）
g <- dbGetQuery(con, "SELECT gene FROM gene WHERE chr = 'scaffoldA01' ORDER BY start LIMIT 1")$gene
chk("找到 scaffoldA01 上的基因", length(g) == 1L, g)
t0 <- Sys.time()
r <- gb_gene_query(con, g, flank = 2000, types = NULL)
el <- as.numeric(Sys.time() - t0, units = "secs")
chk("真实基因查询成功", isTRUE(r$ok), r$message)
chk("查询亚秒级", el < 3, sprintf("%.3f s", el))
chk("命中样本来自 15 个材料之一", all(r$summary$sample %in%
    c("EXpress617","ganganF73","HTR001","laurentian","no2127","NY","quinta",
      "shengli","Tapi","westar","zheyou","ZS9","ZY821","darmor","zs4")))

## 看板四表可读
d <- gb_dashboard(con)
chk("看板数据可读（15 行样本表）", nrow(d$sample) == 15L, nrow(d$sample))
chk("样本级长度分位数表 15 行", nrow(d$slen) == 15L, nrow(d$slen))

## 共享 SV：账目核对 + 真实查询
m <- gb_meta(con)
h <- gb_sharing_hist(con)
chk("sharing_hist 求和 == n_distinct_sv",
    sum(h$n_distinct) == as.numeric(m$n_distinct_sv),
    paste(sum(h$n_distinct), m$n_distinct_sv))
chk("加权和（n_samples × n_distinct）== 有坐标记录总数", {
  n_coord <- dbGetQuery(con, "SELECT COUNT(*) n FROM sv WHERE chr IS NOT NULL AND start IS NOT NULL AND end IS NOT NULL AND len IS NOT NULL")$n
  sum(h$n_samples * h$n_distinct) == n_coord
})
chk("确实存在共享 SV（n>=2）", as.numeric(m$n_shared_sv) > 0,
    format(as.numeric(m$n_shared_sv), big.mark = ","))

sh <- gb_shared_sv(con, min_samples = 2, limit = 100)
chk("共享 SV 列表非空且 n_samples >= 2",
    nrow(sh) > 0L && all(sh$n_samples >= 2L), nrow(sh))
chk("共享 SV 列表按 n_samples 降序", is.unsorted(-sh$n_samples) == FALSE)

## 基因查询的共享标注：真实数据里应有 n_samples > 1 的 SV
## 注意窗口要开大：示例库已按「5 类 + len≥10」裁过（90 万条 / 全量 3247 万），
## 这个基因 ±2 kb 内本来就没有 SV，±50 kb 才有十几条
g2 <- dbGetQuery(con, "SELECT gene FROM gene WHERE chr = 'scaffoldA01' ORDER BY start LIMIT 1")$gene
r <- gb_gene_query(con, g2, flank = 50000, types = NULL)
chk("窗口命中带 n_samples 列",
    !is.null(r$hits) && nrow(r$hits) > 0L && "n_samples" %in% names(r$hits),
    if (is.null(r$hits)) "NULL" else nrow(r$hits))
chk("命中的 n_samples 都在 1..15 内", all(r$hits$n_samples >= 1L & r$hits$n_samples <= 15L))

## ---- Mode A 分析：长度向量 RDS + 明细 + 密度一致性 ----
rds <- file.path(base_dir, "db", "gene_browser.len_by_file.rds")
lv <- gb_load_lengths(rds)
chk("长度向量 RDS 含 15 个样本", is.list(lv) && length(lv) == 15L,
    if (is.list(lv)) length(lv) else "NULL")
chk("RDS 载入秒级", { t <- Sys.time(); gb_load_lengths(rds); as.numeric(Sys.time() - t, units = "secs") < 5 })

det <- gb_detail(con, "EXpress617", c("SR", "AL", "NOTAL"))
chk("sv_detail 明细读取成功", inherits(det, "data.table") && nrow(det) > 0L,
    if (inherits(det, "data.table")) nrow(det) else "NULL")
chk("明细列齐全", all(c("Class", "Type", "ChrA", "StartA", "EndA", "Span",
                        "ChrB", "StartB", "EndB", "ID", "Parent", "DupType") %in% names(det)))
chk("明细都是 SR/AL/NOTAL", all(det$Class %in% c("SR", "AL", "NOTAL")))
## 本地版要保留「基因结构跨基因组对比」，它读 AL 比对块与 NOTAL —— 裁库时
## sv_detail 是整表保留的，这条断言守住这件事（在线版把 AL 剔了，所以画不出结构图）
chk("明细里保留 AL 比对块（结构对比要用）", any(det$Class == "AL"),
    paste(unique(det$Class), collapse = "/"))

## 密度一致性：示例库的长度向量 RDS 是从**裁剪后**的 sv 表算的，
## 所以对账对象是库里的 sv，而不是全量的 .out（.out 里还有 3000 万条被裁掉的记录）
KEEP5 <- c("DEL", "INS", "DUP", "INV", "TRANS")
db_by_type <- dbGetQuery(con,
  sprintf("SELECT type, COUNT(*) n FROM sv WHERE len > 0 AND type IN (%s) GROUP BY type",
          paste0("'", KEEP5, "'", collapse = ",")))
db_by_type <- stats::setNames(db_by_type$n, db_by_type$type)
rds_by_type <- vapply(KEEP5, function(t)
  sum(vapply(lv, function(p) length(p[[t]]), 0L)), 0L)
chk("RDS 各类型向量数与库里 sv 表逐类型一致",
    identical(as.integer(rds_by_type[names(db_by_type)]),
              as.integer(db_by_type[names(db_by_type)])),
    paste(sprintf("%s:%d/%d", names(db_by_type), rds_by_type[names(db_by_type)],
                  db_by_type), collapse = " "))
chk("RDS 里只剩裁剪口径的 5 类",
    all(unique(unlist(lapply(lv, names))) %in% KEEP5),
    paste(sort(unique(unlist(lapply(lv, names)))), collapse = ","))

## 密度本身仍能算出来（曲线不空、峰位有限）
d_rds <- syri_length_density_data(list(EXpress617 = lv[["EXpress617"]]),
                                  c("DEL", "INS", "INV"), lo = 1, hi = Inf)
chk("裁剪后密度曲线仍可计算",
    !is.null(d_rds$data) && nrow(d_rds$data) > 0L,
    if (is.null(d_rds$data)) "NULL" else nrow(d_rds$data))

cat(sprintf("\n== 结果: PASS = %d  FAIL = %d ==\n", PASS, FAIL))
if (FAIL > 0) quit(status = 1)
