## =============================================================================
##  build_demo_len_rds.R  --  生成本地版「示例数据」的长度向量缓存
##
##  与 R/upload_index.R 里
##      len_by_file[[s]] <- split(as.integer(ld$len), ld$type)
##  完全同构：具名 list -> 样本 -> 类型 -> 整数长度向量。
##  密度曲线靠它秒开；裁剪过库之后不重建，就会读到全量库的旧向量，
##  图上曲线与统计对不上（体积也回到 15 MB）。
##
##  用法：Rscript scripts/build_demo_len_rds.R [db 路径]
##  默认读 db/gene_browser.db，写 db/gene_browser.len_by_file.rds
##       （与 global.R 的 GB_LEN_RDS 推导规则一致：sub("\\.db$", "", db) + ".len_by_file.rds"）
## =============================================================================

args <- commandArgs(trailingOnly = TRUE)
db_path <- if (length(args) >= 1L) args[1] else "db/gene_browser.db"
if (!file.exists(db_path)) stop("库不存在：", db_path)

rds_path <- paste0(sub("\\.db$", "", db_path), ".len_by_file.rds")

suppressPackageStartupMessages({
  library(DBI); library(RSQLite)
})

t0 <- Sys.time()
con <- dbConnect(SQLite(), db_path)
on.exit(try(dbDisconnect(con), silent = TRUE), add = TRUE)

## 样本顺序沿用 agg_sample 的写入顺序，与建库脚本保持一致
samples <- dbGetQuery(con, "SELECT sample FROM agg_sample ORDER BY rowid")$sample

## 只取 density 需要的两列；len > 0 与建库脚本的 ld 过滤条件一致
q <- dbGetQuery(con, "SELECT sample, type, len FROM sv
                       WHERE len IS NOT NULL AND len > 0 AND type <> 'SNP'")
cat(sprintf("读取 %s 行 / %d 个样本\n", format(nrow(q), big.mark = ","), length(samples)))

len_by_file <- vector("list", length(samples))
names(len_by_file) <- samples
for (s in samples) {
  sub <- q[q$sample == s, , drop = FALSE]
  if (!nrow(sub)) next
  ## as.integer() 是截断而非四舍五入，与原建库实现逐字一致
  len_by_file[[s]] <- split(as.integer(sub$len), sub$type)
}

## 压缩存储：这 90 万个整数不压缩约 3.5 MB，xz 后小很多
saveRDS(len_by_file, rds_path, compress = "xz")

## ---- 自检 -------------------------------------------------------------------
n_vec   <- sum(vapply(len_by_file, function(p) sum(vapply(p, length, 0L)), 0L))
sum_vec <- sum(vapply(len_by_file, function(p) sum(vapply(p, function(v) sum(as.numeric(v)), 0)), 0))
db_n    <- dbGetQuery(con, "SELECT COUNT(*) n FROM sv WHERE len IS NOT NULL AND len > 0 AND type <> 'SNP'")$n
db_sum  <- dbGetQuery(con, "SELECT SUM(len) s FROM sv WHERE len IS NOT NULL AND len > 0 AND type <> 'SNP'")$s

cat(sprintf("产物：%s（%.2f MB）\n", rds_path, file.size(rds_path) / 1024^2))
cat(sprintf("向量总数 : %s  /  库中应 %s  -> %s\n",
            format(n_vec, big.mark = ","), format(db_n, big.mark = ","),
            if (identical(as.numeric(n_vec), as.numeric(db_n))) "一致" else "不一致！"))
cat(sprintf("长度总和 : %s  /  库中应 %s  -> %s\n",
            format(sum_vec, big.mark = ","), format(db_sum, big.mark = ","),
            if (abs(sum_vec - db_sum) < 1) "一致" else "不一致！（as.integer 截断会造成小数部分丢失，属预期）"))
cat(sprintf("耗时 %.1f 秒\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
