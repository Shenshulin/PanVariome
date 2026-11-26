## =============================================================================
##  gb_plot.R  --  gene_browser 的绘图（复用 syri_plot.R 的 Arial 主题与调色板）
##
##  依赖：syri_io.R / syri_plot.R / query.R（GB_REGION_* 定义在 query.R）
## =============================================================================

## 样本顺序：按各自 SV 总数降序，让图从多到少排列
.gb_sample_order <- function(d, by_col = "n") {
  d[, .(t = sum(get(by_col))), by = sample][order(-t)]$sample
}

## ---- 看板 图E：SV 跨样本共享分布 ---------------------------------------------
## hist: sharing_hist 表（n_samples / n_distinct），横轴=出现样本数，纵轴=不同 SV 数
gb_plot_sharing <- function(hist) {
  if (is.null(hist) || !nrow(hist)) return(.syri_empty("No data"))
  d <- data.table::as.data.table(hist)
  d[, n_samples := as.integer(n_samples)]
  d[, n_distinct := as.numeric(n_distinct)]
  ggplot2::ggplot(d, ggplot2::aes(n_samples, n_distinct)) +
    ggplot2::geom_col(width = 0.7, fill = "#2471A3") +
    ggplot2::scale_y_log10(labels = scales::comma) +
    ggplot2::scale_x_continuous(breaks = sort(unique(d$n_samples))) +
    ggplot2::labs(x = "Samples sharing an SV", y = "Distinct SVs (log10)",
                  title = "SV sharing across samples",
                  subtitle = "Shared = identical position + length + type across samples") +
    .syri_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5))
}

## 看板：每个样本的 SV 总数（按大类堆叠） --------------------------------------
gb_plot_sample_class <- function(sample_df) {
  if (is.null(sample_df) || !nrow(sample_df)) return(.syri_empty("No data"))
  d <- data.table::melt(data.table::as.data.table(sample_df), id.vars = "sample",
        measure.vars = c("n_SR", "n_AL", "n_ShV", "n_NOTAL"),
        variable.name = "class", value.name = "n")
  d[, class := factor(sub("^n_", "", class), levels = c("SR", "AL", "ShV", "NOTAL"))]
  d <- d[n > 0]
  d[, sample := factor(sample, levels = sample_df[order(-n_total)]$sample)]
  ggplot2::ggplot(d, ggplot2::aes(sample, n, fill = class)) +
    ggplot2::geom_col(width = 0.7) +
    ## drop 保持默认（TRUE）：图例只列真的出现过的类。
    ## 在线版没有 AL / NOTAL 明细，写死 drop = FALSE 会多出两个永远为 0 的图例项，
    ## 看着像「数据丢了」。
    ggplot2::scale_fill_manual(values = SYRI_CLASS_COLORS) +
    ggplot2::scale_y_continuous(labels = scales::comma,
                                expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::labs(x = "Sample", y = "SV records", fill = "Class",
                  title = "Total SV records per sample") +
    .syri_theme()
}

## ---- 看板 图B：每样本类型构成（堆叠） ----------------------------------------
gb_plot_sample_type <- function(type_chr) {
  if (is.null(type_chr) || !nrow(type_chr)) return(.syri_empty("No data"))
  d <- type_chr[, .(n = sum(n)), by = .(sample, type)]
  ord <- .gb_sample_order(d)
  d[, sample := factor(sample, levels = ord)]
  d[, type := factor(type,
        levels = SYRI_TYPE_DISPLAY_ORDER[SYRI_TYPE_DISPLAY_ORDER %in% unique(d$type)])]
  ggplot2::ggplot(d, ggplot2::aes(sample, n, fill = type)) +
    ggplot2::geom_col(width = 0.7) +
    .syri_type_scale(unique(as.character(d$type))) +
    ggplot2::scale_y_continuous(labels = scales::comma,
                                expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::labs(x = "Sample", y = "SV records", fill = "SV type",
                  title = "SV type composition per sample") +
    .syri_theme()
}

## ---- 看板 图C：染色体 × 样本 热图 --------------------------------------------
gb_plot_chr_heatmap <- function(type_chr) {
  if (is.null(type_chr) || !nrow(type_chr)) return(.syri_empty("No data"))
  d <- type_chr[, .(n = sum(n)), by = .(sample, chr)]
  d[, chr := factor(chr, levels = syri_chr_levels(chr))]
  ggplot2::ggplot(d, ggplot2::aes(sample, chr, fill = log10(n + 1))) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.3) +
    ggplot2::scale_fill_gradient(low = "#EAF2F8", high = "#1A5276",
                                 name = "log10(N+1)") +
    ggplot2::labs(x = "Sample", y = "Chromosome",
                  title = "SV density: sample × chromosome") +
    .syri_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

## ---- 看板 图D：每样本长度分布（由分位数重建箱线图） ---------------------------
gb_plot_len_box <- function(agg_slen) {
  if (is.null(agg_slen) || !nrow(agg_slen)) return(.syri_empty("No data"))
  d <- data.table::as.data.table(agg_slen)
  d[, sample := factor(sample, levels = d[order(-n)]$sample)]
  ggplot2::ggplot(d, ggplot2::aes(sample)) +
    ggplot2::geom_boxplot(stat = "identity", width = 0.6,
      ggplot2::aes(ymin = p10, lower = p25, middle = p50, upper = p75, ymax = p90)) +
    ggplot2::geom_point(ggplot2::aes(y = p0),  shape = 4, size = 1.5, colour = "grey40") +
    ggplot2::geom_point(ggplot2::aes(y = p100), shape = 4, size = 1.5, colour = "grey40") +
    ggplot2::scale_y_log10(labels = scales::comma) +
    ggplot2::labs(x = "Sample", y = "SV length (bp, log10)",
                  title = "SV length distribution per sample (non-SNP)",
                  subtitle = "Box: Q1\u2013Q3, whiskers: P10\u2013P90, \u00d7: min / max") +
    .syri_theme()
}

## ---- 基因查询 图①：窗口内每样本 SV 数（按类型堆叠） ---------------------------
## summary 带 Gene 列；多基因时按基因分面
##
## pooled_genes : 「多基因汇总」口径。给了就说明这张图是**所有查询基因窗口合并**后的
##   计数（summary 应当已经去掉 Gene 列、只留 sample × type），标题与副标题换掉，
##   免得读者拿它当单基因的数字看 —— 柱高是跨基因求和，基因一多就比单基因高一截。
##   只有一个基因时不必传（汇总与单基因等价）。
##   focus_gene : 逐基因视图一次只画一个基因，图上没有分面条（strip）就没有基因名，
##                导出 SVG 后无从分辨是哪个基因 —— 传进来写进副标题。
gb_plot_gene_sample <- function(summary, pooled_genes = NULL, focus_gene = NULL) {
  if (is.null(summary) || !nrow(summary)) return(.syri_empty("No SV in this window"))
  d <- data.table::as.data.table(summary)
  has_gene <- "Gene" %in% names(d) && data.table::uniqueN(d$Gene) > 1L
  n_pool <- suppressWarnings(as.integer(pooled_genes))
  pooled <- length(n_pool) == 1L && is.finite(n_pool) && n_pool > 1L

  ## 分面上限：基因太多时不再往下压，改为只画前 GB_FACET_MAX_GENES 个，
  ## 并在副标题写明省略数量（基因数见下方明细表，不会真的丢数据）。
  omitted <- 0L; n_show <- 0L
  if (has_gene) {
    pk <- gb_facet_pick(unique(as.character(d$Gene)))
    if (pk$dropped > 0L) {
      d <- d[as.character(Gene) %in% pk$genes]
      omitted <- pk$dropped
    }
    n_show <- pk$n_show
    d[, Gene := factor(as.character(Gene), levels = pk$genes)]
  }

  ord <- .gb_sample_order(d)
  d[, sample := factor(sample, levels = ord)]
  d[, type := factor(type,
        levels = SYRI_TYPE_DISPLAY_ORDER[SYRI_TYPE_DISPLAY_ORDER %in% unique(d$type)])]

  sub_txt <- if (pooled)
    sprintf(paste0("%d gene windows pooled \u2014 one bar = that sample's SVs across ",
                   "every queried gene"), n_pool)
  else if (length(focus_gene) && nzchar(as.character(focus_gene)[[1L]]))
    sprintf("Gene %s", as.character(focus_gene)[[1L]])
  else NULL
  if (omitted > 0L) {
    note <- sprintf(paste0("showing the first %d of %d genes (%d omitted \u2014 ",
                           "narrow the query to see them)"), n_show, n_show + omitted, omitted)
    sub_txt <- if (is.null(sub_txt)) note else paste0(sub_txt, "\n", note)
  }

  p <- ggplot2::ggplot(d, ggplot2::aes(sample, n, fill = type)) +
    ggplot2::geom_col(width = 0.7) +
    .syri_type_scale(unique(as.character(d$type))) +
    ggplot2::scale_y_continuous(labels = scales::comma,
                                expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::labs(x = "Sample", y = "SV count", fill = "SV type",
      title = if (pooled) "SVs overlapping all query gene windows, per sample"
              else "SVs overlapping the gene window, per sample",
      subtitle = sub_txt) +
    .syri_theme()
  if (has_gene) {
    p <- p + ggplot2::facet_wrap(~ Gene, scales = "free_y", ncol = 1)
  }
  p
}

## 基因 × 基因组计数网格。热图与「下载 CSV」共用这一份：
## 补零、行序、列序只在这里写一次，导出的表才不会和屏幕上看到的图对不上。
##   max_genes / max_samples : 行/列预算；传 Inf 表示不截断（CSV 导出用）
## 返回 list(grid, genes, samples, notes, msg)；msg 非 NULL 表示出不了图。
gb_gene_heat_grid <- function(summary, genes = NULL, samples = NULL,
                              max_genes = GB_HEAT_MAX_GENES,
                              max_samples = GB_HEAT_MAX_SAMPLES) {
  empty <- function(msg) list(grid = NULL, genes = character(0), samples = character(0),
                              notes = character(0), msg = msg)
  d <- NULL
  if (!is.null(summary) && nrow(summary)) {
    d <- data.table::as.data.table(summary)
    if (!all(c("Gene", "sample", "n") %in% names(d))) {
      d <- NULL
    } else {
      d[, Gene := as.character(Gene)]
      d[, sample := as.character(sample)]
      d <- d[, .(n = sum(as.numeric(n))), keyby = .(Gene, sample)]
      d <- d[nzchar(Gene) & nzchar(sample)]
      if (!nrow(d)) d <- NULL
    }
  }

  g <- as.character(genes)
  if (!length(g) && !is.null(d)) g <- unique(d$Gene)
  g <- unique(g[!is.na(g) & nzchar(g)])
  if (!length(g)) return(empty("No gene to show"))

  smp <- as.character(samples)
  if (!length(smp) && !is.null(d)) smp <- unique(d$sample)
  smp <- unique(smp[!is.na(smp) & nzchar(smp)])
  if (!length(smp)) return(empty("No sample to show"))

  ## ---- 行/列预算：超了就截，并在副标题写清楚截了什么 ----------------------
  note <- character(0)
  n_max_g <- if (is.null(max_genes) || !is.finite(max_genes)) length(g)
             else max(1L, as.integer(max_genes))
  if (length(g) > n_max_g) {
    note <- c(note, sprintf("first %d of %d genes shown (%d omitted \u2014 narrow the query)",
                            n_max_g, length(g), length(g) - n_max_g))
    g <- g[seq_len(n_max_g)]
  }
  tot_smp <- stats::setNames(rep(0, length(smp)), smp)
  if (!is.null(d)) {
    tt <- d[Gene %in% g, .(t = sum(n)), keyby = sample]
    hit <- tt$t[match(smp, tt$sample)]
    hit[is.na(hit)] <- 0
    tot_smp <- stats::setNames(hit, smp)
  }
  ## 有 SV 的基因组按数量从多到少排前面；一条都没有的按名字排在后面
  has <- smp[tot_smp > 0]; none <- smp[tot_smp == 0]
  smp <- c(has[order(-tot_smp[has])], sort(none))
  n_max_s <- if (is.null(max_samples) || !is.finite(max_samples)) length(smp)
             else max(1L, as.integer(max_samples))
  if (length(smp) > n_max_s) {
    note <- c(note, sprintf("first %d of %d genomes shown (%d omitted, ordered by SV count)",
                            n_max_s, length(smp), length(smp) - n_max_s))
    smp <- smp[seq_len(n_max_s)]
  }

  ## ---- 完整网格（缺的组合补 0）-------------------------------------------
  grid <- data.table::CJ(Gene = g, sample = smp, unique = TRUE, sorted = FALSE)
  if (is.null(d)) {
    grid[, n := 0]
  } else {
    grid <- merge(grid, d[Gene %in% g & sample %in% smp], by = c("Gene", "sample"), all.x = TRUE)
    grid[is.na(n), n := 0]
  }
  list(grid = grid[], genes = g, samples = smp, notes = note, msg = NULL)
}

## 同一份网格摊成「一行一个基因、一列一个基因组」的宽表（CSV 导出用）：
## 比长表好读，粘到 Excel 里就是屏幕上那张图。末尾补一列 Total。
gb_gene_heat_wide <- function(grid, genes, samples) {
  d <- data.table::as.data.table(grid)
  d[, Gene := factor(as.character(Gene), levels = genes)]
  d[, sample := factor(as.character(sample), levels = samples)]
  w <- data.table::dcast(d, Gene ~ sample, value.var = "n", fill = 0, drop = FALSE)
  w[, Gene := as.character(Gene)]
  n_cols <- setdiff(names(w), "Gene")
  w[, Total := rowSums(.SD), .SDcols = n_cols]
  w[]
}

## ---- 基因查询 图①-b：基因 × 基因组 SV 计数热图 --------------------------------
## 与图① 回答同一个问题（"这些窗口里有多少 SV"），只是换了切法：
##   横着读一行 = 这个基因在哪些基因组里有 SV、各有多少条
##   竖着读一列 = 这个基因组碰上了查询里的哪几个基因
## 分面图一屏只能放十几个基因，热图一屏能放几十行，基因多的时候先看这张。
##
##   summary : 带 Gene / sample / n 的计数表。gene_summary 那种 gene × sample ×
##             type 的粒度也照收 —— 函数内部再按 gene × sample 求和
##   genes   : 参与的行（默认取 summary 里出现过的基因）。按传入顺序排 —— 用
##             用户提交顺序，和分面图、"按基因"页签保持一致
##   samples : 列全集（默认取 summary 里出现过的样本）。列顺序按总 SV 数降序，
##             一条都没有的基因组排到右边，不重排字母序
##   sv_type : 只看某一类 SV 时传类型名，用于标题/副标题点明口径（数据由调用方
##             先过滤好；这里只负责写清楚"这是哪一类的数"）
## 0 不是"缺失"：它表示"这个基因的窗口里，该基因组在当前过滤条件下没有 SV"，
## 所以格子照样画出来、也照样标数字，不能当空白跳过。
gb_plot_gene_heatmap <- function(summary, genes = NULL, samples = NULL, sv_type = NULL) {
  gh <- gb_gene_heat_grid(summary, genes = genes, samples = samples)
  if (is.null(gh$grid)) return(.syri_empty(gh$msg))
  grid <- gh$grid; g <- gh$genes; smp <- gh$samples; note <- gh$notes

  grid[, lab := formatC(as.numeric(n), format = "d", big.mark = ",")]
  ## 深色格子上白字、浅色格子上墨字，按填充色深浅（相对最大值）分界
  mx <- max(grid$n, 0)
  thr <- 0.55 * mx
  grid[, lab_col := ifelse(n > 0 & n >= thr, "#FFFFFF", "#16202E")]
  ## 行从上往下按提交顺序：factor 的 levels 自下而上，所以要反过来
  grid[, Gene := factor(Gene, levels = rev(g))]
  grid[, sample := factor(sample, levels = smp)]

  type_txt <- if (is.null(sv_type) || !length(sv_type) || !nzchar(as.character(sv_type))) NULL
              else as.character(sv_type)[[1]]
  sub_txt <- paste0(
    if (is.null(type_txt)) "" else sprintf("SV type: %s only. ", type_txt),
    "cell = number of SVs of that gene in its window in that genome",
    "; 0 = none under the current filters")
  if (length(note)) sub_txt <- paste0(sub_txt, "\n", paste(note, collapse = "; "))

  p <- ggplot2::ggplot(grid, ggplot2::aes(sample, Gene, fill = n)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.5) +
    ## 格子越密字越小：40 列 × 60 行的极端格子上，3pt 的 "10" 会互相顶到，
    ## 压到 2.3pt 才排得开（数字仍然看得清，因为格子本身在变窄）
    ggplot2::geom_text(data = grid[n > 0], ggplot2::aes(label = lab, colour = lab_col),
                       size = if (max(length(g), length(smp)) > 24) 2.3 else 3,
                       show.legend = FALSE) +
    ggplot2::geom_text(data = grid[n == 0], ggplot2::aes(label = lab),
                       colour = "#9AA9B8",
                       size = if (max(length(g), length(smp)) > 24) 2 else 2.5,
                       show.legend = FALSE) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_fill_gradient(low = "#F4F8FB", high = "#1A5276", name = "SV count",
                                 limits = c(0, max(mx, 1)),
                                 ## 计数是整数，图例别出现 2.5 / 7.5 这种刻度
                                 breaks = function(lim) {
                                   b <- unique(round(pretty(c(0, max(lim)), n = 4)))
                                   b[b >= 0 & b <= max(lim)]
                                 }) +
    ggplot2::labs(x = "Genome", y = "Gene",
                  title = "SV counts per gene \u00d7 genome (in window)",
                  subtitle = sub_txt) +
    .syri_theme() +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = if (length(smp) > 8) 45 else 0,
                                          hjust = if (length(smp) > 8) 1 else 0.5),
      axis.text.y = ggplot2::element_text(size = if (length(g) > 20) 7 else 8.5))
  p
}

## ---- 基因查询 图③：SV 存在/缺失矩阵热图 --------------------------------------
## m = gb_sv_presence_matrix 的返回（list(mat, svs)）
##
## 两种画法（同一个数据源，只是行的组织方式不同）：
##   merged = TRUE ：所有 SV 池化成**一张**图，不分面、不按基因截断 —— 行 = 全
##                   部基因的全部 SV 簇，按「携带样本数」降序排列，共享最多的排
##                   在上、只有个别样本才有的排在下面，一眼看出核心 / 私有结构。
##                   多基因时行标签带上基因名，否则光看坐标分不清是哪个位点。
##   merged = FALSE：按基因看。gene 非空时只画这一个基因（页面上由下拉框选定，
##                   一次一个基因，不再分面）；gene 为空时退回旧的分面行为，
##                   行数超预算就截基因。
gb_plot_sv_matrix <- function(m, merged = FALSE, gene = NULL,
                             max_rows = GB_MATRIX_MAX_ROWS) {
  if (is.null(m) || is.null(m$mat) || !nrow(m$mat)) return(.syri_empty("No SV to show"))
  mat <- data.table::as.data.table(m$mat)
  svs <- data.table::as.data.table(m$svs)
  samples <- if (!is.null(m$all_samples)) m$all_samples else sort(unique(mat$sample))
  max_rows <- max(1L, as.integer(max_rows))

  ## 单基因口径：先把其它基因筛掉，下面 n_gene == 1 的路径自然只画一个面板
  gene_sel <- NULL
  if (!merged && !is.null(gene) && length(gene)) {
    gene <- as.character(gene)[1L]
    if (!is.na(gene) && nzchar(gene) && gene %in% as.character(svs$Gene)) {
      svs <- svs[as.character(Gene) == gene]
      mat <- mat[as.character(Gene) == gene]
      gene_sel <- gene
    }
  }
  n_gene <- data.table::uniqueN(svs$Gene)

  omitted <- 0L; dropped <- 0L; n_all_sv <- nrow(svs); pk <- NULL
  if (merged) {
    ## 每条簇被几个样本携带 —— 排序依据，也是「这条 SV 有多核心」的直接读数
    carr <- mat[, .(n_carrier = data.table::uniqueN(sample)), by = .(Gene, sv_ord)]
    svs <- merge(svs, carr, by = c("Gene", "sv_ord"), all.x = TRUE, sort = FALSE)
    svs[is.na(n_carrier), n_carrier := 0L]
    data.table::setorderv(svs, c("n_carrier", "Gene", "sv_ord"), c(-1L, 1L, 1L))
    if (nrow(svs) > max_rows) {
      dropped <- nrow(svs) - max_rows
      svs <- svs[seq_len(max_rows)]
    }
    ## 只保留还在图里的行，避免 merge 出一堆画不到的格子
    mat <- mat[svs[, .(Gene, sv_ord)], on = c("Gene", "sv_ord"), nomatch = 0L]
    svs[, y_lab := if (n_gene > 1L) sprintf("%s  %s", Gene, label) else label]
  } else {
    ## 这张图一行 = 一条 SV 簇，行数随「基因数 × 每基因簇数」一起涨。
    ## 只限基因数不够：一个基因窗口里 300 条 SV 照样会糊成一片。所以这里按
    ## 总行数做预算 —— 依次累加每个基因的簇数，装不下就停在前面几个基因。
    if (n_gene > 1L) {
      gord <- unique(as.character(svs$Gene))
      sz <- as.integer(table(factor(as.character(svs$Gene), levels = gord)))
      pk <- gb_facet_pick(gord, sizes = sz, max_total = max_rows)
      if (pk$dropped > 0L) {
        svs <- svs[as.character(Gene) %in% pk$genes]
        mat <- mat[as.character(Gene) %in% pk$genes]
        omitted <- pk$dropped
      }
    }
    ## 单基因时一屏也可能塞不下（一个 4 kb 窗口里 250 条 SV 不稀奇）。
    ## 按 sv_ord 保留靠前的位点，行数封顶，并在副标题写明省略了多少。
    if (n_gene == 1L && nrow(svs) > max_rows) {
      data.table::setorderv(svs, "sv_ord")
      dropped <- nrow(svs) - max_rows
      svs <- svs[seq_len(max_rows)]
      mat <- mat[svs[, .(Gene, sv_ord)], on = c("Gene", "sv_ord"), nomatch = 0L]
    }
    svs[, y_lab := label]
  }

  ## 完整网格（含缺失 → 0）。行键用「基因|序号」而不是 label：
  ## 不同基因里出现同类型同坐标（scaffold 上并非不可能）时 label 会撞车。
  svs[, row_key := sprintf("%s|%d", Gene, sv_ord)]
  grid <- svs[, .(sample = samples), by = .(Gene, sv_ord, row_key, y_lab)]
  grid <- merge(grid, mat[, .(Gene, sv_ord, sample, present = 1L)],
                by = c("Gene", "sv_ord", "sample"), all.x = TRUE)
  grid[is.na(present), present := 0L]
  grid[, present := factor(present, levels = c(1L, 0L), labels = c("Present", "Absent"))]
  ## ggplot 的离散 y 轴是自下而上排的：levels[1] 落在**底部**。这里统一把 levels
  ## 反过来，让「数据里排第一的行」出现在图的最上面 —— 池化图承诺的「共享最多的
  ## SV 排在最上」才成立，分面图也跟着变成按坐标从上往下读（更像基因组浏览器）。
  grid[, row_key := factor(row_key, levels = rev(svs$row_key))]
  lab_map <- stats::setNames(svs$y_lab, svs$row_key)

  title <- if (merged) "SV presence / absence \u2014 all SVs merged"
           else "SV presence / absence across samples"
  sub_txt <- NULL
  if (merged) {
    sub_txt <- sprintf("%d SVs pooled from %d gene windows, ordered by number of samples carrying them",
                       n_all_sv, n_gene)
    if (dropped > 0L)
      sub_txt <- paste0(sub_txt, "\n",
        sprintf("first %d of %d SV rows shown (%d rare SVs omitted \u2014 narrow the query to see them)",
                nrow(svs), n_all_sv, dropped))
  } else if (omitted > 0L) {
    sub_txt <- sprintf(paste0("showing the first %d of %d genes (%d omitted, ",
                              "%d SV rows max \u2014 narrow the query to see them)"),
                       pk$n_show, pk$n_all, omitted, max_rows)
  } else if (!is.null(gene_sel)) {
    sub_txt <- sprintf("Gene: %s \u00b7 %d SV rows \u00b7 %d samples",
                       gene_sel, n_all_sv, length(samples))
    if (dropped > 0L)
      sub_txt <- paste0(sub_txt, "\n",
        sprintf("first %d of %d SV rows shown (%d later positions omitted)",
                nrow(svs), n_all_sv, dropped))
  }

  p <- ggplot2::ggplot(grid, ggplot2::aes(sample, row_key, fill = present)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.3) +
    ggplot2::scale_fill_manual(values = c("Present" = "#1A5276", "Absent" = "#EEF1F5"),
                               drop = FALSE) +
    ggplot2::scale_y_discrete(labels = lab_map, expand = c(0, 0)) +
    ggplot2::labs(x = "Sample", y = "SV (type, position)", fill = NULL,
                  title = title, subtitle = sub_txt) +
    .syri_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                   axis.text.y = ggplot2::element_text(
                     size = if (n_gene > 1L && merged) 6.5 else 7))
  if (!merged && n_gene > 1L) {
    p <- p + ggplot2::facet_wrap(~ Gene, scales = "free_y", ncol = 1)
  }
  p
}

## ---- 基因查询 图④：INS / DEL 真实比例轨道（IGV 风格 + 长度标注，ggiraph 交互） --
## data : gb_gene_insdel() 的返回（events / window / segments / all_samples）
##
## 设计取向 —— IGV 式「真实比例」，不再做任何宽度放大：
##   · x 轴 = 基因组坐标，事件画多宽就等于它有多少 bp。2059 bp 的 DEL 画 2059 bp 宽，
##     1 bp 的 indel 就是 1 bp 宽，长度差异由图上的宽度直接读出来，不被"最小可见宽度"抹平。
##   · 唯一例外是 IGV 自己也有的规则：任何特征至少占 1 个像素。5800 bp 的窗口里
##     1 bp 的宽度趋近 0，不给这 1 px 就完全渲染不出来、也悬停不到。
##     这是渲染下限（≈6 bp/px），不是视觉夸张。
##   · 长度直接标在图上：DEL 记 "-N bp"、INS 记 "+N bp"（IGV 惯例：缺失负号、插入正号，
##     顺带解决红绿难辨的问题）；不悬停也能读数，悬停再给完整坐标与区域。
##   · 每行只有一条标注带：按长度降序贪心摆放，与已放下的标注在像素上重叠就放弃
##     （放弃的只是标注，事件本身仍可悬停），避免文字互相压字。
##   · 底部给 IGV 式比例尺，caption 写明「1 px ≈ N bp」，读数有据可查。
##
## 坐标语义（来自 syri_io.R 的 SYRI 原始定义）：
##   INS 是点插入，start == end，len = 插入长度 → 画成竖刻度（IGV 的 insertion tick）
##   DEL 有 start..end 真实跨度，len = 缺失长度 → 画成真实宽度的横条

.gb_fmt_num <- function(x) format(x, big.mark = ",", trim = TRUE, scientific = FALSE)

## 1/2/5 × 10^k 中不超过 target 的最大值（比例尺长度取好看的整数）
.gb_nice_len <- function(target) {
  if (!is.finite(target) || target <= 0) return(1)
  e <- 10^floor(log10(target))
  for (m in c(5, 2, 1)) if (m * e <= target) return(m * e)
  e
}

## 单行文字防重叠：prio 大的先占位，与已占像素区间相交的放弃
.gb_pick_labels <- function(cx, w, prio) {
  o <- order(-prio)
  lo <- cx - w / 2
  hi <- cx + w / 2
  k_lo <- numeric(0); k_hi <- numeric(0)
  keep <- logical(length(cx))
  for (i in o) {
    if (length(k_lo) && any(lo[i] <= k_hi & hi[i] >= k_lo)) next
    k_lo <- c(k_lo, lo[i]); k_hi <- c(k_hi, hi[i])
    keep[i] <- TRUE
  }
  keep
}

## plot_px : 面板可用宽度（px 估算），只用于换算「标注是否放得下」和「1 px ≈ N bp」
gb_plot_gene_insdel <- function(data, order_by = "n", only_event = FALSE,
                                empty_msg = "No INS / DEL event in this window",
                                len_min = 0, plot_px = 880, ref_name = "ZS11") {
  if (is.null(data) || is.null(data$window) || !nrow(data$window)) {
    return(.syri_empty("No gene selected"))
  }
  ## 参考基因组的显示名：模式 A 是 ZS11，上传模式下是用户自己那份 GFF
  ref_name <- if (is.null(ref_name) || !nzchar(as.character(ref_name))) "ZS11"
              else as.character(ref_name)
  if (!identical(order_by, "name")) order_by <- "n"
  len_min <- suppressWarnings(as.numeric(len_min))
  if (!is.finite(len_min) || len_min < 0) len_min <- 0
  plot_px <- suppressWarnings(as.numeric(plot_px))
  if (!is.finite(plot_px) || plot_px < 200) plot_px <- 880

  win <- data.table::as.data.table(data$window)
  ev  <- if (is.null(data$events))   NULL else data.table::as.data.table(data$events)
  seg <- if (is.null(data$segments)) NULL else data.table::as.data.table(data$segments)

  ## ---- 泳道排序：事件数降序（稳定）或按样本名 --------------------------------
  cnt <- if (!is.null(ev) && nrow(ev)) ev[, .(n = .N), by = sample]
         else data.table::data.table(sample = character(0), n = integer(0))
  avail <- unique(c(as.character(data$all_samples), as.character(cnt$sample)))
  if (isTRUE(only_event)) avail <- intersect(avail, as.character(cnt$sample))
  if (!length(avail)) return(.syri_empty(empty_msg))
  n_cnt <- stats::setNames(as.integer(cnt$n), as.character(cnt$sample))
  ord <- if (order_by == "name") sort(avail) else {
    v <- ifelse(is.na(n_cnt[avail]), 0L, n_cnt[avail])
    avail[order(-v, avail)]
  }
  lane   <- stats::setNames(seq_along(ord), ord)
  n_lane <- length(ord)

  ## ---- 事件 -> 图形坐标（真实比例，只把越界部分裁到窗口内） ------------------
  d_ev <- NULL
  if (!is.null(ev) && nrow(ev)) {
    ev <- data.table::copy(ev)
    ev[, y := lane[as.character(sample)]]
    ev <- ev[!is.na(y)]
    if (nrow(ev)) {
      ev <- merge(ev, win[, .(Gene, win_start = as.numeric(win_start),
                              win_end = as.numeric(win_end))], by = "Gene")
      ev[, bp_per_px := pmax((win_end - win_start) / plot_px, 1e-9)]
      ev[, x1 := pmax(as.numeric(start), win_start)]
      ev[, x2 := pmin(pmax(as.numeric(end), as.numeric(start)), win_end)]
      ## IGV 同款下限：至少 1 px，否则 1 bp 特征宽度为 0，既看不见也悬停不到
      ev[, x2 := pmax(x2, x1 + bp_per_px)]
      ev[, w_px := (x2 - x1) / bp_per_px]
      ev[, centre_px := ((x1 + x2) / 2 - win_start) / bp_per_px]
      ev[, lab := ifelse(type == "DEL",
                         paste0("-", .gb_fmt_num(as.numeric(len)), " bp"),
                         paste0("+", .gb_fmt_num(as.numeric(len)), " bp"))]
      ## 7.2 px / 字符：7.4 pt 字号下的近似字宽，仅用于估标注会不会压字；再留 14 px 呼吸位
      ev[, lab_px := nchar(lab) * 7.2 + 14]
      ## 标注候选：每行最长的 4 条 + 任何已经宽到 60 px 以上的条
      ## （阈值放到 0 时一行能有几十条 1 bp 的小 indel，全标出来只会糊成一片）
      ev[, lab_rank := data.table::frank(-as.numeric(len), ties.method = "first"),
         by = .(Gene, sample)]
      ev[, show_lab := FALSE]
      ev[lab_rank <= 4L | w_px >= 60,
         show_lab := .gb_pick_labels(centre_px, lab_px, as.numeric(len)),
         by = .(Gene, sample)]
      ev[, tip := ifelse(type == "DEL",
        sprintf("%s \u00b7 DEL \u00b7 %s bp \u00b7 %s\u2013%s \u00b7 %s",
                sample, .gb_fmt_num(len), .gb_fmt_num(start), .gb_fmt_num(end), region),
        sprintf("%s \u00b7 INS \u00b7 %s bp \u00b7 at %s \u00b7 %s",
                sample, .gb_fmt_num(len), .gb_fmt_num(start), region))]
      ## 同一位置合并了多条重复记录时，提示里补上原始条数
      if ("n_rec" %in% names(ev)) ev[n_rec > 1L, tip := paste0(tip, "  \u00d7", n_rec)]
      ev[, did := paste(Gene, sample, type, start, end, len, region, sep = "|")]
      d_ev <- ev
    }
  }

  ## ---- 参考轨道（y = 0）：基因体基线 + CDS / UTR ------------------------------
  d_seg <- NULL
  if (!is.null(seg) && nrow(seg)) {
    d_seg <- data.table::copy(seg)
    d_seg[, y := 0]
    d_seg[, h := ifelse(kind == "CDS", 0.28, 0.18)]
    d_seg[, kind := factor(kind, levels = c("CDS", "5' UTR", "3' UTR"))]
  }

  ## 整个窗口一条 INS/DEL 都没有：不必画 16 条空泳道，直接给空状态
  if (is.null(d_ev) || !nrow(d_ev)) {
    return(.syri_empty(empty_msg))
  }

  multi_gene <- data.table::uniqueN(win$Gene) > 1L
  win_w1     <- as.numeric(win$win_end[[1]]) - as.numeric(win$win_start[[1]])
  y_lo       <- -0.85
  y_hi       <- n_lane + 0.95

  p <- ggplot2::ggplot()
  ## 窗口底色（同时把 x 轴范围钉死在窗口内，比例尺才有意义）
  p <- p + ggplot2::geom_rect(
    data = win,
    ggplot2::aes(xmin = as.numeric(win_start), xmax = as.numeric(win_end),
                 ymin = y_lo, ymax = y_hi),
    fill = "#FCFDFE", colour = NA)
  ## 基因体所覆盖的区间：淡色衬托，一眼看出事件落在基因内还是侧翼
  p <- p + ggplot2::geom_rect(
    data = win,
    ggplot2::aes(xmin = as.numeric(gene_start), xmax = as.numeric(gene_end),
                 ymin = y_lo, ymax = y_hi),
    fill = "#EDF4FA", colour = NA)
  p <- p + ggplot2::annotate("rect", xmin = -Inf, xmax = Inf,
                             ymin = -0.42, ymax = 0.42, fill = "#E3EEF6", alpha = 0.9)
  p <- p + ggplot2::geom_hline(yintercept = seq(0.5, n_lane + 0.5, by = 1),
                               colour = "grey90", linewidth = 0.3)
  ## 基因体基线 + CDS / UTR 方块（同样真实比例）
  p <- p + ggplot2::geom_segment(
    data = win,
    ggplot2::aes(x = as.numeric(gene_start), xend = as.numeric(gene_end),
                 y = 0, yend = 0),
    colour = "#5D6D7E", linewidth = 0.5)
  if (!is.null(d_seg)) {
    p <- p + ggplot2::geom_rect(
      data = d_seg,
      ggplot2::aes(xmin = as.numeric(start),
                   xmax = pmax(as.numeric(end), as.numeric(start) + 1),
                   ymin = -h, ymax = h, fill = kind),
      colour = NA)
    p <- p + ggplot2::scale_fill_manual(
      values = c("CDS" = "#1A5276", "5' UTR" = "#5499C7", "3' UTR" = "#85C1E9"),
      drop = FALSE, name = NULL)
  }

  ## DEL：真实宽度的红条（悬停看长度/坐标/区域）
  d_del <- d_ev[type == "DEL"]
  if (nrow(d_del)) {
    p <- p + ggiraph::geom_rect_interactive(
      data = d_del,
      ggplot2::aes(xmin = x1, xmax = x2,
                   ymin = y - 0.20, ymax = y + 0.20,
                   tooltip = tip, data_id = did),
      fill = "#C0392B", colour = "#922B21", linewidth = 0.15, alpha = 0.9)
  }
  ## INS：竖刻度（IGV 的 insertion tick），零宽度事件本来就是一条线
  d_ins <- d_ev[type == "INS"]
  if (nrow(d_ins)) {
    p <- p + ggiraph::geom_segment_interactive(
      data = d_ins,
      ggplot2::aes(x = x1, xend = x1, y = y - 0.20, yend = y + 0.20,
                   tooltip = tip, data_id = did),
      colour = "#1F618D", linewidth = 0.8, lineend = "round")
  }

  ## 长度标注：一行只放一条标注带，重叠的已在 show_lab 里丢掉
  d_lab <- d_ev[show_lab == TRUE]
  if (nrow(d_lab)) {
    p <- p + ggplot2::geom_text(
      data = d_lab,
      ggplot2::aes(x = (x1 + x2) / 2, y = y - 0.40, label = lab),
      colour = ifelse(d_lab$type == "DEL", "#922B21", "#1A5276"),
      size = 2.55, vjust = 0.5, fontface = "plain")
  }

  ## IGV 式比例尺：放在最下方一行，长度取 1/2/5×10^k 的整数
  bar_len <- .gb_nice_len(win_w1 * 0.10)
  bar_x0  <- as.numeric(win$win_start[[1]]) + win_w1 * 0.015
  bar_y   <- n_lane + 0.62
  p <- p + ggplot2::annotate("segment", x = bar_x0, xend = bar_x0 + bar_len,
                             y = bar_y, yend = bar_y,
                             colour = "grey25", linewidth = 0.7)
  p <- p + ggplot2::annotate("text", x = bar_x0 + bar_len * 1.12, y = bar_y,
                             label = paste0(.gb_fmt_num(bar_len), " bp"),
                             hjust = 0, vjust = 0.5, size = 2.6, colour = "grey30",
                             family = SYRI_FONT)

  ## 泳道标签带上窗口内的事件总数，空泳道一眼可见（显示 0）。
  lab_n <- ifelse(is.na(n_cnt[ord]), 0L, n_cnt[ord])
  y_lab <- if (multi_gene) c(sprintf("%s (ref)", ref_name), ord)
           else c(sprintf("%s (ref)", ref_name), sprintf("%s (%d)", ord, lab_n))

  len_txt <- if (len_min > 0) sprintf("INS / DEL \u2265 %s bp", .gb_fmt_num(len_min))
             else "all INS / DEL (incl. 1\u20132 bp small indels)"
  sub_txt <- if (multi_gene) {
    sprintf("True genomic scale  \u00b7  %s", len_txt)
  } else {
    sprintf("%s  \u00b7  %s:%s\u2013%s  \u00b7  %s bp window  \u00b7  %s",
            as.character(win$Gene[[1]]), as.character(win$chr[[1]]),
            .gb_fmt_num(as.numeric(win$win_start[[1]])),
            .gb_fmt_num(as.numeric(win$win_end[[1]])),
            .gb_fmt_num(round(win_w1)), len_txt)
  }
  cap_txt <- sprintf(paste0(
    "Width = true bp span \u00b7 1 px \u2248 %s bp \u00b7 ",
    "Labels: DEL \u2212length, INS +length (longest events per track) \u00b7 ",
    "hover any feature for coordinates and region"),
    formatC(win_w1 / plot_px, format = "f", digits = 1))

  p <- p +
    ggplot2::scale_y_reverse(breaks = 0:n_lane, labels = y_lab,
                             expand = ggplot2::expansion(add = 0)) +
    ggplot2::scale_x_continuous(labels = scales::comma,
                                expand = ggplot2::expansion(mult = c(0.004, 0.004))) +
    ggplot2::labs(x = "Position on chromosome (bp)", y = NULL,
                  title = "INS / DEL across genomes \u2014 true genomic scale",
                  subtitle = sub_txt, caption = cap_txt) +
    .syri_theme() +
    ggplot2::theme(
      axis.text.x   = ggplot2::element_text(angle = 0, hjust = 0.5, size = 9),
      axis.text.y   = ggplot2::element_text(size = 9),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_line(colour = "grey92", linewidth = 0.25),
      panel.grid.minor   = ggplot2::element_blank(),
      plot.caption  = ggplot2::element_text(colour = "grey45", size = 8, hjust = 0),
      plot.subtitle = ggplot2::element_text(colour = "grey30", size = 10),
      legend.position = "none",
      plot.margin = ggplot2::margin(6, 10, 6, 6))

  if (multi_gene) {
    p <- p + ggplot2::facet_wrap(~ Gene, ncol = 1, scales = "free_x")
  }
  p
}

## 供 server 侧算容器高度：实际参与绘图的泳道数
## 每行 30 px：真实比例下条很细，行高要留够，才看得出"哪一行有、哪一行没有"
GB_INSDEL_LANE_PX <- 30L
gb_insdel_n_lanes <- function(data, only_event = FALSE) {
  if (is.null(data) || is.null(data$all_samples)) return(0L)
  s <- as.character(data$all_samples)
  if (isTRUE(only_event)) {
    ev <- data$events
    ev_s <- if (is.null(ev)) character(0) else unique(as.character(ev$sample))
    s <- intersect(s, ev_s)
  }
  length(s)
}

## ---- 基因查询 图②：窗口内 SV 的区域分布 --------------------------------------
## region_summary 带 Gene 列；多基因时按基因分面
gb_plot_gene_region <- function(region_summary, focus_gene = NULL) {
  if (is.null(region_summary) || !nrow(region_summary)) return(.syri_empty("No SV in this window"))
  d <- data.table::as.data.table(region_summary)
  has_gene <- "Gene" %in% names(d) && data.table::uniqueN(d$Gene) > 1L

  omitted <- 0L; n_show <- 0L
  if (has_gene) {
    pk <- gb_facet_pick(unique(as.character(d$Gene)))
    if (pk$dropped > 0L) {
      d <- d[as.character(Gene) %in% pk$genes]
      omitted <- pk$dropped
    }
    n_show <- pk$n_show
    d[, Gene := factor(as.character(Gene), levels = pk$genes)]
  }

  d[, region := factor(region, levels = GB_REGION_LEVELS)]
  ## 单基因视图没有分面条，基因名要靠副标题带出来（否则导出的 SVG 不知道画的是谁）
  parts <- character(0)
  if (length(focus_gene) && nzchar(as.character(focus_gene)[[1L]]))
    parts <- c(parts, sprintf("Gene %s", as.character(focus_gene)[[1L]]))
  if (omitted > 0L)
    parts <- c(parts, sprintf("showing the first %d of %d genes (%d omitted \u2014 narrow the query to see them)",
                              n_show, n_show + omitted, omitted))
  sub_txt <- if (length(parts)) paste(parts, collapse = "\n") else NULL

  p <- ggplot2::ggplot(d, ggplot2::aes(region, n, fill = region)) +
    ggplot2::geom_col(width = 0.6) +
    ggplot2::scale_fill_manual(values = GB_REGION_COLORS, drop = FALSE, guide = "none") +
    ggplot2::scale_y_continuous(labels = scales::comma,
                                expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::labs(x = "Region", y = "SV count",
                  title = "SVs by region within the gene window",
                  subtitle = sub_txt) +
    .syri_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5))
  if (has_gene) {
    p <- p + ggplot2::facet_wrap(~ Gene, scales = "free_y", ncol = 1)
  }
  p
}

## =============================================================================
##  基因查询 图⑤：基因结构跨基因组对比（方案 A —— 外显子投影 + 同源梯形）
##
##  版式要点（与用户给的参考图对齐）：
##    · 每行一个基因组，细线是基因体（内含子），方块是外显子；CDS 实色、UTR 浅色
##    · 相邻两行之间用浅灰梯形连接同一个外显子；梯形倾斜/收窄 = 这段长度变了
##    · 横轴是「相对该行基因起点的偏移（bp）」，所以每行都从 0 起算，
##      行末端长度的差别就是基因跨度的差别（不会被行与行之间的绝对坐标差掩盖）
##    · 长度差 ≥ diff_min 的外显子，在梯形带上标 "+1,806 bp" / "−288 bp"
##
##  三种「同源但画不出来」的状态都要显式表达，不能悄悄留白：
##    absent      该外显子在对方材料里没有比对块 —— 虚线空心框钉在对应位置
##    translocated 落在别的染色体上（易位）—— 琥珀色虚线框 + chr 标签
##    inverted    块方向反转（INV 类）—— 琥珀色描边 + 交叉的连线
## =============================================================================

GB_STRUCT_ROW_PX <- 84L      # 每行占的像素高度（含梯形带）

## 自动挑「差异最大」的材料：跨度比例变化 + 未共线比例，各占一半权重
gb_pick_divergent <- function(stats, n = 3L) {
  if (is.null(stats) || !nrow(stats)) return(character(0))
  d <- data.table::copy(stats)
  d <- d[status %in% c("ok", "partial") & is.finite(anchor)]
  ## 覆盖率太低的行只是"大部分没比上"，拿它做结构对比没有信息量，降级处理
  if (nrow(d[cov_pct >= 60])) d <- d[cov_pct >= 60]
  if (!nrow(d)) {
    ## 全部缺失时退化为「有记录的前 n 个」，让图还能显示 absent 行
    d <- data.table::copy(stats)
    d <- d[order(-cov_pct)]
    return(utils::head(as.character(d$sample), n))
  }
  ratio <- ifelse(is.finite(d$span_qry) & d$span_qry > 0,
                  d$span_qry / d$span_ref, 1)
  d[, score := abs(log(pmax(ratio, 1e-6))) + 0.5 * (100 - cov_pct) / 100]
  d <- d[order(-score, sample)]
  utils::head(as.character(d$sample), n)
}

gb_plot_gene_structure <- function(data, samples = NULL, diff_min = 50,
                                   empty_msg = "No gene structure to draw",
                                   plot_px = 880, max_rows = 16L,
                                   ref_name = "ZS11") {
  if (is.null(data) || is.null(data$window) || !nrow(data$window)) {
    return(.syri_empty("No gene selected"))
  }
  if (is.null(data$exons) || !nrow(data$exons)) {
    return(.syri_empty("No CDS / UTR annotation for this gene"))
  }
  ## 参考行显示名：模式 A 固定是 ZS11，上传模式用自己那份 GFF 的名字
  ref_name <- if (is.null(ref_name) || !nzchar(as.character(ref_name))) "ZS11"
              else as.character(ref_name)
  win   <- data.table::as.data.table(data$window)[1L]
  exons <- data.table::as.data.table(data$exons)
  stats <- if (is.null(data$stats)) NULL else data.table::as.data.table(data$stats)
  gs    <- as.numeric(win$gene_start)
  glen  <- as.numeric(win$gene_end - win$gene_start + 1L)

  diff_min <- suppressWarnings(as.numeric(diff_min))
  if (!is.finite(diff_min) || diff_min < 0) diff_min <- 50
  plot_px  <- suppressWarnings(as.numeric(plot_px))
  if (!is.finite(plot_px) || plot_px < 200) plot_px <- 880
  min_bp   <- glen / plot_px * 2      # 2 px 的渲染下限（小外显子也要看得见）

  ## ---- 选行：参考 + 用户指定（或自动挑差异最大的几个） ----------------------
  avail <- if (is.null(stats)) character(0) else as.character(stats$sample)
  sel <- if (is.null(samples) || !length(samples)) gb_pick_divergent(stats, 3L)
         else intersect(as.character(samples), avail)
  ## 万一某个材料与参考同名，那一行只能是参考行，不能既当参考又当对比
  sel <- setdiff(sel, ref_name)
  sel <- utils::head(sel, max(0L, as.integer(max_rows) - 1L))

  rows <- c(ref_name, sel)
  n_row <- length(rows)
  row_y <- stats::setNames(seq_along(rows) - 1, rows)
  y_of <- function(s) unname(row_y[as.character(s)])

  stats_row <- if (is.null(stats)) NULL else stats[sample %in% sel]
  if (!is.null(stats_row)) data.table::setkey(stats_row, sample)

  ## ---- 参考行：参考基因组的外显子 --------------------------------------------
  ref <- data.table::copy(exons)
  ref[, `:=`(x1 = as.numeric(start) - gs, x2 = as.numeric(end) - gs, y = 0)]
  ref[, w := pmax(x2 - x1, min_bp)]
  ref[, tip := sprintf("%s (ref) \u00b7 exon %d \u00b7 %s\u2013%s \u00b7 %s bp \u00b7 %s",
                       ref_name, exon_id, .gb_fmt_num(start), .gb_fmt_num(end),
                       .gb_fmt_num(len), kind)]
  ref[, did := paste0("ref|", exon_id)]
  ref[, rev := FALSE]

  ## ---- 样本行：投影片段 ------------------------------------------------------
  pc <- if (is.null(data$pieces)) NULL else data.table::as.data.table(data$pieces)
  ab <- if (is.null(data$absent)) NULL else data.table::as.data.table(data$absent)
  row_l <- list(); link_l <- list(); lab_l <- list(); mark_l <- list()

  for (s in sel) {
    st <- if (is.null(stats)) NULL else stats[sample == s]
    y  <- y_of(s)
    anc <- if (!is.null(st) && nrow(st)) st$anchor[1L] else NA_real_
    p  <- if (is.null(pc)) NULL else pc[sample == s]
    ok_p <- if (!is.null(p) && nrow(p)) p[on_primary == TRUE] else NULL
    if (is.null(anc) || !is.finite(anc)) {
      anc <- if (!is.null(ok_p) && nrow(ok_p)) min(ok_p$q_start) else NA_real_
    }

    ## 主染色体上的片段 -> 行内坐标
    if (!is.null(ok_p) && nrow(ok_p)) {
      q <- data.table::copy(ok_p)
      q[, `:=`(x1 = as.numeric(q_start) - anc, x2 = as.numeric(q_end) - anc, y = y)]
      q[, w := pmax(abs(x2 - x1), min_bp)]
      ## 每个外显子的 query 侧总长（多段时相加），用于算长度差
      qlen <- q[, .(q_len = sum(abs(q_end - q_start) + 1L),
                    x1e = min(x1), x2e = max(x2),
                    rev = any(reversed)), by = exon_id]
      q <- merge(q, qlen[, .(exon_id, exon_q_len = q_len)], by = "exon_id")
      q <- merge(q, ref[, .(exon_id, ref_len = as.numeric(len), kind,
                            ref_x1 = x1, ref_x2 = x2)], by = "exon_id", all.x = TRUE)
      q[, dlen := exon_q_len - ref_len]
      q[, q_len := exon_q_len]
      q[, d_txt := data.table::fifelse(is.na(dlen), "new",
                 data.table::fifelse(dlen >= 0,
                   paste0("+", .gb_fmt_num(dlen), " bp"),
                   paste0("\u2212", .gb_fmt_num(-dlen), " bp")))]
      q[, tip := sprintf("%s \u00b7 exon %d \u00b7 %s:%s\u2013%s \u00b7 %s bp \u00b7 %s%s",
                         s, exon_id, chrB, .gb_fmt_num(q_start), .gb_fmt_num(q_end),
                         .gb_fmt_num(q_len),
                         paste0(d_txt, " vs ", ref_name),
                         data.table::fifelse(reversed, " \u00b7 inverted block",
                                             " \u00b7 collinear"))]
      q[, did := paste0(s, "|", exon_id, "|", q_start)]
      row_l[[length(row_l) + 1L]] <- q[, .(sample = s, exon_id, x1, x2, w, y,
                                           kind, tip, did, reversed, chrB,
                                           q_start, q_end, q_len, dlen, block)]
      ## 梯形：连到上一行（链式），用每个外显子合并后的区间
      link_l[[length(link_l) + 1L]] <- qlen[, .(sample = s, exon_id, x1 = x1e,
                                                x2 = x2e, y = y, rev)]
      lab_l[[length(lab_l) + 1L]] <- q[!is.na(dlen),
        .(sample = s, dlen = dlen[1L],
          xm = (min(x1) + max(x2)) / 2, y = y[1L]), by = exon_id]
    }

    ## 外显子在该材料里完全没有对应片段
    a <- if (is.null(ab)) NULL else ab[sample == s]
    if (!is.null(a) && nrow(a)) {
      m <- merge(data.table::copy(a), ref[, .(exon_id, x1, x2, ref_len = as.numeric(len))],
                 by = "exon_id")
      if (nrow(m)) {
        m[, `:=`(y = y, w = pmax(x2 - x1, min_bp),
                 tip = sprintf("%s \u00b7 exon %d \u00b7 no aligned counterpart (%s)",
                               s, exon_id,
                               if (!is.null(st) && nrow(st)) st$reason[1L] else "absent"),
                 did = paste0(s, "|absent|", exon_id))]
        mark_l[[length(mark_l) + 1L]] <- m[, .(sample = s, exon_id, x1, x2, w, y, tip, did,
                                               mark_kind = "absent",
                                               chrB = NA_character_)]
      }
    }
    ## 易位片段（落在别的染色体上）：钉在对应位置，标 chr
    tp <- if (!is.null(p) && nrow(p)) p[on_primary == FALSE] else NULL
    if (!is.null(tp) && nrow(tp)) {
      tt <- merge(data.table::copy(tp),
                  ref[, .(exon_id, x1 = x1, x2 = x2, ref_len = as.numeric(len))],
                  by = "exon_id", all.x = TRUE)
      tt[is.na(x1), `:=`(x1 = 0, x2 = min_bp)]
      tt[, `:=`(y = y, w = pmax(x2 - x1, min_bp),
                tip = sprintf("%s \u00b7 exon %d \u00b7 translocated to %s:%s\u2013%s (%s)",
                              s, exon_id, chrB, .gb_fmt_num(q_start),
                              .gb_fmt_num(q_end), block),
                did = paste0(s, "|trans|", exon_id))]
      mark_l[[length(mark_l) + 1L]] <- tt[, .(sample = s, exon_id, x1, x2, w, y, tip, did,
                                              mark_kind = "trans", chrB = chrB)]
    }
  }

  d_row  <- if (length(row_l))  data.table::rbindlist(row_l,  fill = TRUE) else NULL
  d_mark <- if (length(mark_l)) data.table::rbindlist(mark_l, fill = TRUE) else NULL
  d_lab  <- if (length(lab_l))  data.table::rbindlist(lab_l,  fill = TRUE) else NULL
  chain  <- c(list(ref[, .(sample = ref_name, exon_id, x1, x2, y = 0, rev = FALSE)]),
              link_l)
  d_lnk  <- data.table::rbindlist(chain, fill = TRUE)

  ## ---- 梯形多边形：上一行外显子 -> 本行同源外显子 ----------------------------
  poly_l <- list(); rail_l <- list()
  ## 只在**相邻两行**之间连梯形。
  ## 早先是「按已有的 y 分带连相邻带」，结果某一行整个材料缺失时，带子会一跃跨过
  ## 好几行连成一条长斜带 —— 看起来像它和中间那些行也同源，属于误读。
  ## 中间行没有这个外显子就断带，由虚线框表达「没有对应序列」。
  yv <- seq_len(n_row) - 1L
  for (i in yv[-1L]) {
    hi <- d_lnk[y == i]
    lo <- d_lnk[y == i - 1L]
    if (!nrow(hi) || !nrow(lo)) next
    mm <- merge(hi, lo[, .(exon_id, px1 = x1, px2 = x2, py = y)],
                by = "exon_id")
    if (!nrow(mm)) next
    mm[, id := paste0(hi$sample[1L], "|", exon_id)]
    y0 <- mm$py[1L]; y1 <- mm$y[1L]
    is_rev <- any(mm$rev)
    poly_l[[length(poly_l) + 1L]] <- data.table::rbindlist(list(
      data.table::data.table(id = mm$id, x = mm$px1, y = y0, o = 1L),
      data.table::data.table(id = mm$id, x = mm$px2, y = y0, o = 2L),
      data.table::data.table(id = mm$id, x = mm$x2,  y = y1, o = 3L),
      data.table::data.table(id = mm$id, x = mm$x1,  y = y1, o = 4L)))[
      , rev := is_rev]
    ## 倒位不做逐外显子交叉连线（10 个外显子会开成扇形），整条带换琥珀色 + 标一次
    if (is_rev) {
      rail_l[[length(rail_l) + 1L]] <- data.table::data.table(
        x = stats::median(c(mm$px1, mm$px2, mm$x1, mm$x2)),
        y = y0 + 0.5, lab = "inverted block")
    }
  }
  d_poly <- if (length(poly_l)) data.table::rbindlist(poly_l) else NULL
  d_rail <- if (length(rail_l)) data.table::rbindlist(rail_l) else NULL

  ## ---- 组装图 ----------------------------------------------------------------
  x_all <- c(ref$x1, ref$x2)
  if (!is.null(d_row))  x_all <- c(x_all, d_row$x1, d_row$x2)
  if (!is.null(d_mark)) x_all <- c(x_all, d_mark$x1, d_mark$x2)
  if (!is.null(d_poly)) x_all <- c(x_all, d_poly$x)
  xr <- range(x_all, na.rm = TRUE)
  pad <- max(60, diff(xr) * 0.03)
  xlim <- c(xr[1] - pad, xr[2] + pad * 1.1)
  h_ex <- 0.115

  p <- ggplot2::ggplot()
  p <- p + ggplot2::annotate("rect", xmin = -Inf, xmax = Inf,
                             ymin = -0.62, ymax = n_row - 0.38,
                             fill = "#FCFDFE", colour = NA)

  if (!is.null(d_poly)) {
    ## 行数一多，相邻两带的灰会连成一片；减淡 + 白色发丝描边把带子分开
    many <- n_row > 8L
    band_a <- if (many) 0.13 else 0.20
    p <- p + ggplot2::geom_polygon(
      data = d_poly[rev == FALSE], ggplot2::aes(x, y, group = id),
      fill = "#8FA3B0", alpha = band_a,
      colour = if (many) "#FFFFFF" else NA, linewidth = if (many) 0.22 else 0)
    if (nrow(d_poly[rev == TRUE])) {
      p <- p + ggplot2::geom_polygon(
        data = d_poly[rev == TRUE], ggplot2::aes(x, y, group = id),
        fill = "#D68910", alpha = 0.18,
        colour = if (n_row > 8L) "#FFFFFF" else NA,
        linewidth = if (n_row > 8L) 0.22 else 0)
    }
  }
  if (!is.null(d_rail) && nrow(d_rail)) {
    p <- p + ggplot2::geom_text(
      data = d_rail, ggplot2::aes(x = x, y = y, label = lab),
      size = 2.1, colour = "#9C640C", fontface = "italic", family = SYRI_FONT)
  }

  ## 每行基因体基线（内含子）
  base <- rbind(
    ref[, .(y = 0, x1 = min(x1), x2 = max(x2))],
    if (!is.null(d_row)) d_row[, .(y = y[1L], x1 = min(x1), x2 = max(x2)),
                               by = sample][, .(y, x1, x2)] else NULL)
  p <- p + ggplot2::geom_segment(
    data = base, ggplot2::aes(x = x1, xend = x2, y = y, yend = y),
    colour = "#5D6D7E", linewidth = 0.55)

  ## 外显子方块（真实比例 + 2 px 渲染下限）
  ex_pal <- c("CDS" = "#1A5276", "5' UTR" = "#5499C7", "3' UTR" = "#85C1E9")
  p <- p + ggiraph::geom_rect_interactive(
    data = ref,
    ggplot2::aes(xmin = x1, xmax = x1 + w, ymin = -h_ex, ymax = h_ex,
                 tooltip = tip, data_id = did, fill = kind),
    colour = "#123B54", linewidth = 0.25)
  if (!is.null(d_row)) {
    p <- p + ggiraph::geom_rect_interactive(
      data = d_row,
      ggplot2::aes(xmin = x1, xmax = x1 + w, ymin = y - h_ex, ymax = y + h_ex,
                   tooltip = tip, data_id = did, fill = kind),
      colour = ifelse(d_row$reversed, "#B9770E", "#123B54"),
      linewidth = ifelse(d_row$reversed, 0.75, 0.25))
  }
  ## 缺失 / 易位：虚线空心框（不填色，避免和真实外显子混淆）
  ##   灰虚线 = 对方材料里没有比对块；琥珀虚线 = 落在别的染色体上（易位）
  if (!is.null(d_mark) && nrow(d_mark)) {
    if (!"mark_kind" %in% names(d_mark)) d_mark[, mark_kind := "absent"]
    for (mk in unique(d_mark$mark_kind)) {
      dm <- d_mark[mark_kind == mk]
      p <- p + ggiraph::geom_rect_interactive(
        data = dm,
        ggplot2::aes(xmin = x1, xmax = x1 + w, ymin = y - h_ex, ymax = y + h_ex,
                     tooltip = tip, data_id = did),
        fill = NA, colour = if (mk == "trans") "#B9770E" else "#7F8C8D",
        linewidth = 0.5, linetype = "22")
    }
  }
  p <- p + ggplot2::scale_fill_manual(values = ex_pal, drop = FALSE, name = NULL)

  ## 易位只在标记右侧标一次染色体名（缺失有虚线框 + 悬停说明，不必再挤文字）
  if (!is.null(d_mark) && nrow(d_mark) && "chrB" %in% names(d_mark) &&
      nrow(d_mark[mark_kind == "trans"])) {
    tag <- d_mark[mark_kind == "trans" & nzchar(ifelse(is.na(chrB), "", chrB)),
                  .(x = max(x2), y = y[1L], chr = paste(unique(stats::na.omit(chrB)),
                                                        collapse = ",")),
                  by = sample]
    if (nrow(tag)) {
      tag[, `:=`(x = x - diff(xr) * 0.002, y = y - 0.22)]
      p <- p + ggplot2::geom_label(
        data = tag, ggplot2::aes(x = x, y = y, label = paste0("\u2192 ", chr)),
        size = 2.0, linewidth = 0, label.padding = ggplot2::unit(0.06, "lines"),
        fill = "#FFFFFF", alpha = 0.85, colour = "#9C640C", hjust = 0, vjust = 1)
    }
  }

  ## 长度差标注：放在该行与上一行之间的梯形带上
  if (!is.null(d_lab) && nrow(d_lab)) {
    ## 阈值 0 时仍不标 0 bp 的差（"−0 bp" 没有信息量）
    lab <- d_lab[!is.na(dlen) & abs(dlen) >= max(diff_min, 1)]
    if (nrow(lab)) {
      lab[, txt := ifelse(dlen > 0, paste0("+", .gb_fmt_num(dlen), " bp"),
                          paste0("\u2212", .gb_fmt_num(abs(dlen)), " bp"))]
      lab[, lab_px := nchar(txt) * 5.6 + 8]
      lab[, keep := .gb_pick_labels(xm, lab_px, abs(dlen)), by = sample]
      lab <- lab[keep == TRUE]
      if (nrow(lab)) {
        p <- p + ggplot2::geom_label(
          data = lab,
          ggplot2::aes(x = xm, y = y - 0.50, label = txt),
          size = 2.25, linewidth = 0, label.padding = ggplot2::unit(0.07, "lines"),
          fill = "#FFFFFF", alpha = 0.9, colour = "#7E5109", fontface = "plain")
      }
    }
  }

  ## 比例尺（横轴单位就是 bp）
  bar <- .gb_nice_len(diff(xr) * 0.12)
  bx  <- xr[2] - bar
  by  <- n_row - 0.26
  p <- p + ggplot2::annotate("segment", x = bx, xend = bx + bar, y = by, yend = by,
                             colour = "grey25", linewidth = 0.7)
  p <- p + ggplot2::annotate("text", x = bx + bar / 2, y = by - 0.17,
                             label = paste0(.gb_fmt_num(bar), " bp"), size = 2.5,
                             colour = "grey30", family = SYRI_FONT)

  ## ---- 行标签：材料名 + 该行基因跨度（或缺失原因） --------------------------
  ylab <- vapply(rows, function(s) {
    if (s == ref_name) {
      return(sprintf("%s (ref)\n%s bp", ref_name, .gb_fmt_num(glen)))
    }
    st <- if (is.null(stats)) NULL else stats[sample == s]
    if (is.null(st) || !nrow(st)) return(sprintf("%s\nno data", s))
    if (st$status[1L] == "absent") {
      return(sprintf("%s\nabsent \u00b7 %s", s, st$reason[1L]))
    }
    sp <- if (is.finite(st$span_qry)) .gb_fmt_num(st$span_qry) else "?"
    tail_txt <- if (st$status[1L] == "partial")
      sprintf(" \u00b7 %d%% aligned", as.integer(round(st$cov_pct))) else ""
    sprintf("%s\n%s bp%s", s, sp, tail_txt)
  }, character(1))

  sub_txt <- sprintf("%s  \u00b7  %s:%s\u2013%s  \u00b7  %s bp  \u00b7  offsets from gene start",
                     as.character(win$Gene), as.character(win$chr),
                     .gb_fmt_num(gs), .gb_fmt_num(as.numeric(win$gene_end)),
                     .gb_fmt_num(glen))
  cap_txt <- paste0(
    "Exons of ", ref_name, " projected through each assembly\u2019s alignment blocks ",
    "(linear within a block) \u00b7 bands link homologous exons to the row above.\n",
    "Grey dashed = no aligned counterpart \u00b7 amber dashed = translocated \u00b7 amber band = inverted block ",
    "\u00b7 exon length \u0394 \u2265 ", .gb_fmt_num(diff_min), " bp labelled.")

  p <- p +
    ggplot2::scale_x_continuous(labels = scales::comma,
                                limits = xlim,
                                expand = ggplot2::expansion(mult = 0)) +
    ggplot2::scale_y_reverse(breaks = seq_along(rows) - 1, labels = ylab,
                             expand = ggplot2::expansion(add = 0)) +
    ggplot2::labs(x = "Distance from gene start (bp)", y = NULL,
                  title = "Gene structure across genomes",
                  subtitle = sub_txt, caption = cap_txt) +
    .syri_theme() +
    ggplot2::theme(
      axis.text.x      = ggplot2::element_text(angle = 0, hjust = 0.5, size = 8.5),
      axis.text.y      = ggplot2::element_text(size = 7.6, lineheight = 0.95),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      legend.position  = "bottom",
      legend.key.size  = ggplot2::unit(0.7, "lines"),
      legend.text      = ggplot2::element_text(size = 8),
      plot.caption     = ggplot2::element_text(colour = "grey45", size = 7.2, hjust = 0),
      plot.subtitle    = ggplot2::element_text(colour = "grey30", size = 9.2),
      plot.margin      = ggplot2::margin(6, 12, 6, 6))
  p
}

gb_structure_n_rows <- function(data, samples = NULL, max_rows = 16L) {
  if (is.null(data) || is.null(data$stats)) return(1L)
  sel <- if (is.null(samples) || !length(samples)) gb_pick_divergent(data$stats, 3L)
         else intersect(as.character(samples), as.character(data$stats$sample))
  length(utils::head(sel, max(0L, as.integer(max_rows) - 1L))) + 1L
}
