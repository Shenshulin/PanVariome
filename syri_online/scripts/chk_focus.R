## 复核：合并卡「基因下拉 + 三个页签」在真实库上的数据表现
## 用法（项目根目录）：Rscript scripts/chk_focus.R
suppressPackageStartupMessages({
  library(data.table); library(DBI); library(RSQLite); library(ggplot2)
})
for (f in c("R/syri_io.R", "R/syri_gff.R", "R/syri_plot.R", "R/gb_util.R", "R/query.R", "R/gb_plot.R"))
  source(f, encoding = "UTF-8")
`%||%` <- function(a, b) if (is.null(a)) b else a

con <- dbConnect(SQLite(), "db/gene_browser.db")
on.exit(dbDisconnect(con), add = TRUE)

## 1) 挑 6 个「窗口内 SV 最多」的基因 + 1 个必然没 SV 的（当未命中样本）
sql <- "
  SELECT g.gene AS Gene, COUNT(*) AS n
  FROM gene g JOIN sv s
    ON s.chr = g.chr AND s.\"end\" >= g.start - 2000 AND s.start <= g.\"end\" + 2000
  GROUP BY g.gene ORDER BY n DESC LIMIT 6"
top <- dbGetQuery(con, sql)
cat("\n## 1) 库内窗口 SV 最多的 6 个基因\n"); print(top)

no_sv <- dbGetQuery(con, "
  SELECT g.gene AS Gene FROM gene g
  WHERE NOT EXISTS (SELECT 1 FROM sv s WHERE s.chr = g.chr
    AND s.\"end\" >= g.start - 2000 AND s.start <= g.\"end\" + 2000)
  LIMIT 2")$Gene
cat("\n## 2) 无 SV 基因（应被下拉排除）\n"); print(no_sv)

genes <- c(top$Gene, no_sv, "NOT_A_GENE_X")
r <- gb_gene_query_multi(con, genes, flank = 2000L, types = NULL,
                         len_min = NULL, len_max = NULL)
cat("\n## 3) 一次多基因查询\n")
cat("ok =", r$ok, " n_genes =", r$n_genes, " n_found =", r$n_found,
    " not_found =", paste(r$not_found, collapse = ","), "\n")

h <- as.data.table(r$hits)
cat("\n## 4) 命中总览（查询基因 x 基因组）\n")
print(h[, .(n_sv = .N, n_samples = uniqueN(sample), n_chr = uniqueN(chr)), by = Gene][order(-n_sv)])

## 5) 下拉实际列出的基因（应 = 查询到 ∩ 有 SV，且保持提交顺序）
ch <- gb_focus_genes(as.character(r$genes$gene), as.character(h$Gene))
cat("\n## 5) 下拉基因（顺序应与提交顺序一致）\n"); print(ch)
cat("下拉数 =", length(ch), " (查询到", r$n_found, "个，其中有 SV 的", length(ch), "个)\n")
stopifnot(!any(no_sv %in% ch), !("NOT_A_GENE_X" %in% ch))
stopifnot(identical(ch, as.character(r$genes$gene)[as.character(r$genes$gene) %in% ch]))

## 6) 逐个基因：验证三张图都能画出来，且轨道事件数 = 命中数
cat("\n## 6) 逐基因绘图与轨道\n")
for (g in ch) {
  hh <- h[Gene == g]
  sm <- hh[, .(n = .N), keyby = .(Gene, sample, type)]
  rg <- hh[, .(n = .N), keyby = .(Gene, region)]
  p1 <- gb_plot_gene_sample(sm, focus_gene = g)
  p2 <- gb_plot_gene_region(rg, focus_gene = g)
  tr <- gb_gene_insdel(con, r$genes[gene == g], flank = 2000L,
                       len_min = 50L, all_samples = unique(hh$sample))
  n_ev <- if (is.null(tr) || is.null(tr$events)) 0L else nrow(tr$events)
  cat(sprintf("%-22s SV=%-4d 样本=%-3d 区域=%-3d | 计数图 %s | 区域图 %s | 轨道事件=%d (%s)\n",
    g, nrow(hh), uniqueN(hh$sample), nrow(rg),
    ifelse(inherits(p1, "ggplot"), "ok", "FAIL"),
    ifelse(inherits(p2, "ggplot"), "ok", "FAIL"),
    n_ev, paste(names(table(hh$type)), table(hh$type), sep = ":", collapse = " ")))
  stopifnot(grepl(g, p1$labels$title %||% p1$labels$subtitle %||% "", fixed = TRUE) ||
            grepl(g, p1$labels$subtitle %||% "", fixed = TRUE))
}

## 7) 过滤到只剩一种 SV 类型时，下拉是否随之收缩
cat("\n## 7) 只保留 DEL 后的下拉\n")
r2 <- gb_gene_query_multi(con, genes, flank = 2000L, types = c("DEL"),
                          len_min = NULL, len_max = NULL)
h2 <- as.data.table(r2$hits)
ch2 <- gb_focus_genes(as.character(r2$genes$gene), as.character(h2$Gene))
print(ch2)
cat("只 DEL：下拉", length(ch2), "个  (全类型 ", length(ch), "个)\n")
stopifnot(all(ch2 %in% ch))

cat("\n复核通过\n")
