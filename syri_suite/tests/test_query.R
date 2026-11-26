## =============================================================================
##  test_query.R  --  查询层的单元测试（对演示库 test.db）
##
##  用法（在 gene_browser 目录下）：
##    Rscript tests/test_query.R [db路径]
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
db_path <- if (length(args) >= 1L) args[1L] else file.path(base_dir, "db", "test.db")

PASS <- 0L; FAIL <- 0L
chk <- function(label, cond, extra = "") {
  ok <- isTRUE(cond)
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  cat(sprintf("  [%s] %s %s\n", if (ok) "PASS" else "FAIL", label,
              if (nzchar(extra)) paste0("(", extra, ")") else ""))
}

con <- gb_open_db(db_path)
on.exit(dbDisconnect(con), add = TRUE)

cat("== 1. 基因定位与信息 ==\n")
g1 <- gb_gene_lookup(con, "gene1")
chk("gb_gene_lookup 找到 gene1", !is.null(g1) && nrow(g1) == 1L)
chk("gene1 坐标正确（10000-15000 +）",
    g1$start == 10000L && g1$end == 15000L && g1$strand == "+",
    paste(g1$chr, g1$start, g1$end, g1$strand))
chk("gb_gene_lookup 找不到时返回 NULL", is.null(gb_gene_lookup(con, "nope")))

gi <- gb_gene_info(con, "gene1")
chk("gb_gene_info 附带长度与 CDS/UTR 段数",
    all(c("length", "n_cds", "n_utr5", "n_utr3") %in% names(gi)) &&
    gi$length == 5001L, paste(gi$length, gi$n_cds, gi$n_utr5, gi$n_utr3))
chk("gene1 有 CDS 段", gi$n_cds > 0L, gi$n_cds)

cat("\n== 2. 基因搜索 ==\n")
s <- gb_gene_search(con, "gene", 20L)
chk("gb_gene_search 返回全部 5 个基因", length(s) == 5L, length(s))
chk("搜索结果是 gene 开头", all(startsWith(s, "gene")))

cat("\n== 3. 基因查询 ==\n")
## 默认「结构变异」（= 除 SNP 外），与界面默认一致
r <- gb_gene_query(con, "gene1", flank = 2000L, types = GB_STRUCTURAL_TYPES)
chk("查询成功", isTRUE(r$ok))
chk("命中非空", !is.null(r$hits) && nrow(r$hits) > 0L, if (is.null(r$hits)) 0L else nrow(r$hits))
chk("summary 非空且含 sample/type/n",
    !is.null(r$summary) && all(c("sample", "type", "n") %in% names(r$summary)))
chk("region_summary 非空且含 region/n",
    !is.null(r$region_summary) && all(c("region", "n") %in% names(r$region_summary)))
chk("region_summary 总和 == 命中条数",
    sum(r$region_summary$n) == nrow(r$hits))
chk("hits 的 region 都是合法取值",
    all(as.character(r$hits$region) %in% GB_REGION_LEVELS))
chk("所有命中都在窗口 [8000, 17000] 内",
    all(r$hits$start <= 17000L & r$hits$end >= 8000L),
    paste(range(r$hits$start), collapse = "-"))
chk("样本名都来自库", all(r$hits$sample %in% c("sampleA", "sampleB")))
chk("hits 带 n_samples 列（共享标注）", all(c("n_samples") %in% names(r$hits)))
chk("演示库两样本零重叠，故每条 SV 的 n_samples 都是 1",
    all(r$hits$n_samples == 1L))

## 纳入 SNP 后命中只增不减
r_all <- gb_gene_query(con, "gene1", flank = 2000L, types = NULL)
chk("纳入全部类型（含 SNP）后命中 >= 结构变异",
    nrow(r_all$hits) >= nrow(r$hits), paste(nrow(r_all$hits), ">=", nrow(r$hits)))

## 类型过滤：只查 DEL
r_del <- gb_gene_query(con, "gene1", flank = 2000L, types = "DEL")
chk("只查 DEL 时命中全是 DEL",
    nrow(r_del$hits) > 0L && all(r_del$hits$type == "DEL"), nrow(r_del$hits))

## 长度过滤：只增不减（相对全类型）
r_len <- gb_gene_query(con, "gene1", flank = 2000L, types = NULL, len_min = 1000)
chk("加长度下限后命中只减不增",
    nrow(r_len$hits) <= nrow(r_all$hits), paste(nrow(r_len$hits), "<=", nrow(r_all$hits)))
chk("长度过滤后的命中都 >= 1000", all(r_len$hits$len >= 1000))

## flank 增大命中只增不减
r_flank <- gb_gene_query(con, "gene1", flank = 5000L, types = GB_STRUCTURAL_TYPES)
chk("增大侧翼窗口命中只增不减", nrow(r_flank$hits) >= nrow(r$hits),
    paste(nrow(r_flank$hits), ">=", nrow(r$hits)))

## 找不到的基因
r_bad <- gb_gene_query(con, "nope")
chk("不存在的基因返回 ok=FALSE 且带提示", !isTRUE(r_bad$ok) && nzchar(r_bad$message))

cat("\n== 3b. 多基因查询 ==\n")
gm <- gb_gene_query_multi(con, c("gene1", "gene2"), flank = 2000L, types = NULL)
chk("多基因查询 ok", isTRUE(gm$ok))
chk("多基因命中 2 个基因", gm$n_found == 2L && nrow(gm$genes) == 2L, gm$n_found)
chk("多基因 hits 带 Gene 列", !is.null(gm$hits) && "Gene" %in% names(gm$hits))
chk("多基因 hits 覆盖两个基因",
    !is.null(gm$hits) && setequal(unique(gm$hits$Gene), c("gene1", "gene2")))
chk("多基因 summary 按 (Gene, sample, type) 汇总",
    !is.null(gm$summary) && all(c("Gene", "sample", "type") %in% names(gm$summary)))
gm2 <- gb_gene_query_multi(con, c("gene1", "nope"), flank = 2000L)
chk("多基因部分未找到被记录", isTRUE(gm2$ok) && "nope" %in% gm2$not_found && gm2$n_found == 1L)
gm3 <- gb_gene_query_multi(con, c("nope1", "nope2"))
chk("多基因全未找到时 ok=FALSE", !isTRUE(gm3$ok) && length(gm3$not_found) == 2L)
## 单基因与多基因结果一致（hits 内容、n_samples 一致）
gs <- gb_gene_query(con, "gene1", flank = 2000L, types = NULL)
chk("单基因 hits 与多基因中 gene1 的 hits 一致",
    !is.null(gs$hits) && !is.null(gm$hits) &&
    isTRUE(all.equal(gs$hits, gm$hits[Gene == "gene1"][, Gene := NULL])))

cat("\n== 3c. SV 存在/缺失矩阵（容差合并） ==\n")
hits <- data.table::data.table(
  Gene = "g1", chr = "c1", type = "DEL",
  sample = c("s1", "s2", "s3", "s1"),
  start  = c(100, 102, 500, 100),
  end    = c(200, 202, 600, 200),
  len    = c(101, 101, 101, 101))
m <- gb_sv_presence_matrix(hits, pos_tol = 10, len_tol = 10)
chk("矩阵合并出 2 个簇", !is.null(m) && m$n_sv == 2L, if (is.null(m)) "NULL" else m$n_sv)
chk("簇按起点升序", !is.null(m) && all(diff(m$svs$start) > 0))
chk("簇1 出现在 s1,s2；簇2 出现在 s3",
    !is.null(m) &&
    isTRUE(setequal(m$mat[m$mat$sv_ord == 1L]$sample, c("s1", "s2"))) &&
    isTRUE(setequal(m$mat[m$mat$sv_ord == 2L]$sample, "s3")))
m0 <- gb_sv_presence_matrix(hits, pos_tol = 0, len_tol = 0)
chk("容差为 0 时拆成 3 个簇", !is.null(m0) && m0$n_sv == 3L, if (is.null(m0)) "NULL" else m0$n_sv)
m_full <- gb_sv_presence_matrix(hits, pos_tol = 10, len_tol = 10, all_samples = c("s1", "s2", "s3", "s4"))
chk("all_samples 原样保存（补全缺失样本）", identical(m_full$all_samples, c("s1", "s2", "s3", "s4")))
hits2 <- data.table::data.table(
  Gene = "g1", chr = "c1", type = "DEL",
  sample = c("s1", "s2"), start = c(100, 100), end = c(200, 250), len = c(101, 151))
m_len  <- gb_sv_presence_matrix(hits2, pos_tol = 100, len_tol = 60)
m_len2 <- gb_sv_presence_matrix(hits2, pos_tol = 100, len_tol = 10)
chk("长度差在容差内合并", m_len$n_sv == 1L, m_len$n_sv)
chk("长度差超容差不合并", m_len2$n_sv == 2L, m_len2$n_sv)

cat("\n== 4. 看板数据与过滤 ==\n")
d <- gb_dashboard(con)
chk("看板数据四张表齐全",
    all(c("meta", "sample", "type_chr", "type_len", "slen") %in% names(d)))
chk("agg_sample 两个样本", nrow(d$sample) == 2L, nrow(d$sample))
chk("agg_sample_type_len 含长度分位数（聚合表按类型）",
    all(c("min", "q1", "median", "q3", "max") %in% names(d$type_len)))
chk("type_chr 的染色体非空、无 NA、含 scaffoldA01",
    !anyNA(d$type_chr$chr) && "scaffoldA01" %in% d$type_chr$chr,
    paste(sort(unique(d$type_chr$chr)), collapse = ","))
chk("看板数据含样本级长度分位数表 slen",
    "slen" %in% names(d) && all(c("p25", "p50", "p75") %in% names(d$slen)))
chk("无过滤时 filtered == FALSE", isFALSE(d$filtered))
chk("全选类型等于不过滤（filtered == FALSE）",
    isFALSE(gb_dashboard(con, GB_ALL_TYPES)$filtered))
chk("gb_filter_active 对全选类型返回 FALSE", isFALSE(gb_filter_active(GB_ALL_TYPES, NULL, NULL)))
chk("gb_filter_active 对子集类型返回 TRUE",
    isTRUE(gb_filter_active(c("DEL", "INS"), NULL, NULL)))

## 类型过滤
d_del <- gb_dashboard(con, types = "DEL")
chk("类型过滤后 filtered == TRUE", isTRUE(d_del$filtered))
chk("类型过滤后只剩 DEL",
    nrow(d_del$type_chr) > 0L && all(d_del$type_chr$type == "DEL"))
chk("过滤后总数 <= 未过滤", sum(d_del$sample$n_total) < sum(d$sample$n_total))

## 长度过滤
d_len <- gb_dashboard(con, types = NULL, len_min = 5000)
chk("长度过滤生效", isTRUE(d_len$filtered) && sum(d_len$sample$n_total) < sum(d$sample$n_total))

cat("\n== 5. 共享 SV ==\n")
h <- gb_sharing_hist(con)
chk("sharing_hist 含 n_samples/n_distinct",
    all(c("n_samples", "n_distinct") %in% names(h)))
chk("sharing_hist 求和 == 不同 SV 总数",
    sum(h$n_distinct) == as.numeric(gb_meta(con)$n_distinct_sv),
    paste(sum(h$n_distinct), gb_meta(con)$n_distinct_sv))
chk("演示库没有共享 SV（n>=2 直方图为空）",
    all(h$n_samples < 2L) || nrow(h[n_samples >= 2L]) == 0L)
sh <- gb_shared_sv(con, min_samples = 2)
chk("演示库共享 SV 列表为空", is.data.frame(sh) && nrow(sh) == 0L)

cat("\n== 6. 绘图函数可渲染 ==\n")
for (nm in c("sample_class", "sample_type", "chr_heatmap", "len_box")) {
  fn <- switch(nm,
    sample_class = gb_plot_sample_class(d$sample),
    sample_type  = gb_plot_sample_type(d$type_chr),
    chr_heatmap  = gb_plot_chr_heatmap(d$type_chr),
    len_box      = gb_plot_len_box(data.table::data.table(
                     sample = c("s1","s2"), n = c(10,20),
                     p0=c(1,1),p10=c(2,2),p25=c(3,3),p50=c(4,5),
                     p75=c(6,7),p90=c(8,9),p100=c(10,11))))
  chk(sprintf("gb_plot_%s 可渲染", nm), inherits(fn, "ggplot"))
}
chk("gb_plot_gene_sample 可渲染", inherits(gb_plot_gene_sample(r$summary), "ggplot"))
chk("gb_plot_gene_region 可渲染", inherits(gb_plot_gene_region(r$region_summary), "ggplot"))
chk("gb_plot_sharing 可渲染", inherits(gb_plot_sharing(h), "ggplot"))
chk("空数据返回空图", inherits(gb_plot_gene_sample(NULL), "ggplot") &&
                     inherits(gb_plot_gene_region(NULL), "ggplot") &&
                     inherits(gb_plot_sharing(NULL), "ggplot"))

## =============================================================================
##  分面图的可读性底线
##  bug：旧实现是「总高度封顶 1600px → 分面均分」，50 个基因时每分面只剩 32px，
##  柱子高度不到 1px、y 轴刻度叠成 "0 0 0"。现在改成「每分面保底像素 → 乘上限」，
##  超上限就截断基因并在副标题写明。
## =============================================================================
chk("gb_facet_height 按分面数线性增长",
    gb_facet_height(3) == 3L * GB_FACET_MIN_PX + 90L)
chk("gb_facet_height 到顶后不再增长", gb_facet_height(999) == GB_FACET_MAX_PX)
chk("gb_facet_height 对 0 / NA 回到最小高度",
    gb_facet_height(0) == 320L && gb_facet_height(NA) == 320L)
chk("画满上限时每分面仍有 >= 150px（旧实现只剩 32px）",
    gb_facet_height(GB_FACET_MAX_GENES) / GB_FACET_MAX_GENES >= 150)

pk <- gb_facet_pick(sprintf("g%02d", 1:30))
chk("超上限时只保留前 N 个", pk$n_show == GB_FACET_MAX_GENES && pk$n_all == 30L)
chk("保留的是靠前的基因且顺序不变",
    identical(pk$genes, sprintf("g%02d", seq_len(GB_FACET_MAX_GENES))))
chk("dropped = 总数 - 保留数", pk$dropped == 30L - GB_FACET_MAX_GENES)
pk2 <- gb_facet_pick(c("a", "b", "a", "c", ""))
chk("按首次出现顺序去重、丢掉空串", identical(pk2$genes, c("a", "b", "c")) && pk2$n_all == 3L)
pk3 <- gb_facet_pick(sprintf("g%02d", 1:20), sizes = rep(30, 20), max_total = 100)
chk("按规模预算截断（3×30=90 放得下，第 4 个就超）",
    pk3$n_show == 3L && isTRUE(pk3$budget_hit))
pk4 <- gb_facet_pick(sprintf("g%02d", 1:20), sizes = rep(1000, 20), max_total = 100)
chk("预算连第一个都装不下时至少留 1 个（否则图是空的）", pk4$n_show == 1L)

mk_sum <- function(n_gene) data.table::rbindlist(lapply(seq_len(n_gene), function(i)
  data.table::data.table(Gene = sprintf("G%02d", i), sample = c("s1", "s2"),
                         type = "DEL", n = c(1L, 2L))))
p20 <- gb_plot_gene_sample(mk_sum(20))
chk("20 个基因只分面前 12 个",
    length(unique(ggplot2::ggplot_build(p20)$layout$layout$PANEL)) == GB_FACET_MAX_GENES)
chk("省略数量写进副标题（图里看得见，不闷着）",
    grepl("8 omitted", p20$labels$subtitle, fixed = TRUE))
p3 <- gb_plot_gene_sample(mk_sum(3))
chk("基因不多时不加省略说明",
    length(unique(ggplot2::ggplot_build(p3)$layout$layout$PANEL)) == 3L &&
      is.null(p3$labels$subtitle))

mk_reg <- function(n_gene) data.table::rbindlist(lapply(seq_len(n_gene), function(i)
  data.table::data.table(Gene = sprintf("G%02d", i), region = "CDS", n = 3L)))
pr <- gb_plot_gene_region(mk_reg(20))
chk("区域分布图同样截断到 12 个分面",
    length(unique(ggplot2::ggplot_build(pr)$layout$layout$PANEL)) == GB_FACET_MAX_GENES)
chk("区域分布图也有省略说明", grepl("omitted", pr$labels$subtitle, fixed = TRUE))

mk_hits <- function(n_gene, per_gene) data.table::rbindlist(lapply(seq_len(n_gene), function(i)
  data.table::data.table(Gene = sprintf("G%02d", i),
                         sample = rep(c("s1", "s2"), each = per_gene),
                         chr = "c1",
                         start = rep(seq_len(per_gene) * 1000L, 2),
                         end   = rep(seq_len(per_gene) * 1000L + 100L, 2),
                         type  = "DEL", len = 100L)))
m20 <- gb_sv_presence_matrix(mk_hits(20, 10L), 100L, 100L)
pm <- gb_plot_sv_matrix(m20)
chk("矩阵图行数超预算时按基因截断并说明",
    grepl("omitted", pm$labels$subtitle, fixed = TRUE))
chk("矩阵图截断后的行数不超过预算",
    nrow(m20$svs) > GB_MATRIX_MAX_ROWS ||
      data.table::uniqueN(m20$svs$Gene) <= GB_FACET_MAX_GENES)

cat(sprintf("\n== 结果: PASS = %d  FAIL = %d ==\n", PASS, FAIL))
if (FAIL > 0) quit(status = 1)
