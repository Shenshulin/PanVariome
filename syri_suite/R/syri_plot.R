## =============================================================================
##  syri_plot.R  --  可视化函数
##  所有函数只接收已经聚合好的长表或按类型分组的长度向量，
##  不直接接触原始 300 万行数据。
##
##  当前界面（③ 可视化）使用：
##    syri_plot_type_stack()      各文件的变异类型堆叠柱状图
##    syri_plot_length_density()  勾选类型的长度核密度曲线
##
##  以下三个函数已实现并测试通过，但当前未挂到界面上，需要时可直接加 card：
##    syri_plot_class_composition()  大类构成堆叠图
##    syri_plot_chr()                各染色体变异分布
##    syri_plot_heatmap()            样本 x 类型 计数热图
## =============================================================================

## 图内所有文字都用英文，字体统一 Arial（已确认本机 C:\Windows\Fonts\arial.ttf，
## 字形 0 缺失）。界面本身（侧栏、表格、按钮）仍是中文，不受这里影响。
SYRI_FONT <- "Arial"

## 数据值 -> 图上的英文标签。
## 数据层（syri_gff.R 里的区域判定、表格、筛选器）仍然用中文取值，
## 只在画图时映射，这样界面文案与既有测试都不受影响。
SYRI_REGION_LABELS_EN <- c(
  "CDS"   = "CDS",
  "5'UTR" = "5' UTR",
  "3'UTR" = "3' UTR",
  "\u5185\u542b\u5b50" = "Intron",
  "\u542f\u52a8\u5b50" = "Promoter",
  "\u57fa\u56e0\u95f4" = "Intergenic")

SYRI_CLASS_LABELS_EN <- c(
  "SR" = "SR", "AL" = "AL", "ShV" = "ShV", "NOTAL" = "NOTAL", "\u5176\u4ed6" = "Other")

## 把数据值翻译成图上用的英文；字典里没有的原样返回
.syri_en <- function(x, dict) {
  x <- as.character(x)
  hit <- unname(dict[x])
  ifelse(is.na(hit), x, hit)
}

SYRI_CLASS_COLORS <- c(SR = "#C0392B", AL = "#E67E22", ShV = "#2471A3",
                       NOTAL = "#7F8C8D", 其他 = "#BDC3C7")

## 类型配色：按大类分色系，组内用不同明度区分
.syri_type_palette <- local({
  cls_cols <- list(
    SR    = c("#7B241C", "#A93226", "#C0392B", "#E74C3C", "#EC7063", "#F1948A", "#F5B7B1"),
    AL    = c("#7E5109", "#B9770E", "#D68910", "#F39C12", "#F5B041", "#F8C471"),
    ShV   = c("#154360", "#1A5276", "#1F618D", "#2471A3", "#2E86C1", "#5499C7"),
    NOTAL = c("#5D6D7E"))
  p <- character(0)
  p[SYRI_SR]  <- rep(cls_cols$SR,  length.out = length(SYRI_SR))
  p[SYRI_AL]  <- rep(cls_cols$AL,  length.out = length(SYRI_AL))
  p[SYRI_SHV] <- rep(cls_cols$ShV, length.out = length(SYRI_SHV))
  p["NOTAL"]  <- cls_cols$NOTAL
  p["其他"]   <- "#BDC3C7"
  p
})

.syri_theme <- function(base_size = 13) {
  ggplot2::theme_minimal(base_size = base_size, base_family = SYRI_FONT) +
    ggplot2::theme(
      ## 图表标题左对齐、压到墨色，和页面卡片头的排版一致；
      ## 网格线降为极浅蓝灰，避免和柱色抢注意力
      plot.title       = ggplot2::element_text(face = "bold", size = base_size + 1,
                                               colour = "#16202E", hjust = 0),
      plot.title.position = "plot",
      plot.subtitle    = ggplot2::element_text(colour = "#64748B", size = base_size - 2),
      axis.title       = ggplot2::element_text(colour = "#475569", size = base_size - 2),
      axis.text        = ggplot2::element_text(colour = "#475569"),
      axis.text.x      = ggplot2::element_text(angle = 45, hjust = 1),
      panel.grid.major = ggplot2::element_line(colour = "#E7EDF4", linewidth = 0.3),
      panel.grid.minor = ggplot2::element_blank(),
      strip.background = ggplot2::element_rect(fill = "#F1F5FA", colour = NA),
      strip.text       = ggplot2::element_text(face = "bold", size = base_size - 2,
                                               colour = "#334155"),
      legend.title     = ggplot2::element_text(size = base_size - 2, colour = "#334155"),
      legend.text      = ggplot2::element_text(size = base_size - 2, colour = "#475569"),
      legend.key.size  = grid::unit(0.9, "lines"),
      legend.position  = "right")
}

## 染色体的自然顺序：scaffoldA01..A10, scaffoldC01..C09，未比对区放最后
syri_chr_levels <- function(x) {
  u <- unique(as.character(x))
  u <- u[!is.na(u)]
  normal <- sort(setdiff(u, SYRI_UNPLACED))
  c(normal, intersect(SYRI_UNPLACED, u))
}

.syri_empty <- function(msg = "No data") {
  ## 没有数据范围时 ggplot 的 panel 会退化成一个点，(0,0) 就落到左上角，
  ## 提示文字看着像「贴边溢出」。给一个对称的 1×1 坐标系，文字才真正居中。
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0, y = 0, label = msg,
                      family = SYRI_FONT, size = 5, colour = "#94A3B8") +
    ggplot2::coord_cartesian(xlim = c(-1, 1), ylim = c(-1, 1), clip = "off") +
    ggplot2::theme_void(base_family = SYRI_FONT)
}


## ---- SVG 导出 ----------------------------------------------------------------
## 优先用 svglite：文字以 <text> 输出，可以在 Illustrator 里继续编辑。
## 本机没装 svglite，则退回 cairo 的 grDevices::svg()，文字会被转成字形轮廓。
## 轮廓的好处是任何机器上都能正确显示、不依赖对方装了什么字体；
## 代价是文字不可编辑。
##
## 关键：cairo 必须拿到主题里的字体族，否则中文会被画成方块（豆腐）。
## 本文件的 .syri_theme() 统一设了 base_family = SYRI_FONT，所以走这条路是安全的。
.syri_save_svg <- function(plot, file, width = 10, height = 6) {
  if (requireNamespace("svglite", quietly = TRUE)) {
    ggplot2::ggsave(filename = file, plot = plot, device = svglite::svglite,
                    width = width, height = height, units = "in", limitsize = FALSE)
  } else {
    grDevices::svg(filename = file, width = width, height = height)
    ok <- tryCatch({ print(plot); TRUE }, error = function(e) FALSE)
    grDevices::dev.off()
    if (!isTRUE(ok)) stop("\u56fe\u5f62\u65e0\u6cd5\u5199\u6210 SVG")
  }
  invisible(file)
}

## 没有数据时导出一张写着原因的空图，而不是让下载直接失败
.syri_save_svg_placeholder <- function(file, msg, width = 10, height = 6) {
  .syri_save_svg(.syri_empty(msg), file, width, height)
}

## 只保留调色板里有的类型，并把顺序固定下来
.syri_type_scale <- function(types) {
  known <- intersect(names(.syri_type_palette), types)
  ggplot2::scale_fill_manual(values = .syri_type_palette[known], drop = FALSE)
}
.syri_type_colour_scale <- function(types) {
  known <- intersect(names(.syri_type_palette), types)
  ggplot2::scale_colour_manual(values = .syri_type_palette[known], drop = FALSE)
}


## =============================================================================
##  1. 各文件的变异类型堆叠柱状图
## =============================================================================
## long  : syri_bind_types() 的长表，含 Sample / File / Class / Type / N
## types : 用户勾选的变异类型
## mode  : "stack"     绝对数堆叠（线性 y 轴）
##         "percent"   百分比堆叠
##         "dodge_log" 绝对数分组 + log10 y 轴
##         注意：堆叠与对数 y 轴互斥 —— 对数坐标下每段的高度不再与数值成正比，
##         堆叠会失真，所以对数模式自动改为分组。
## extra_sub : 追加到副标题的说明（例如当前长度过滤条件）
syri_plot_type_stack <- function(long, types, mode = c("stack", "percent", "dodge_log"),
                                 show_labels = TRUE, extra_sub = NULL) {
  mode <- match.arg(mode)
  if (is.null(long) || !nrow(long)) return(.syri_empty())
  if (is.null(types) || !length(types)) return(.syri_empty("Select at least one SV type"))

  d <- data.table::copy(long)[Type %in% types]
  if (!nrow(d)) return(.syri_empty("No records for the selected SV types"))
  d <- d[, .(N = sum(N)), by = .(Sample, Class, Type)]
  d <- d[N > 0]
  if (!nrow(d)) return(.syri_empty("No records for the selected SV types"))

  d[, Total := sum(N), by = Sample]
  d[, Share := N / Total]

  ## 类型顺序按总计数降序，颜色和堆叠顺序在各图之间保持一致
  ord <- d[, .(T = sum(N)), by = Type][order(-T)]$Type
  d[, Type := factor(Type, levels = ord)]

  if (mode == "percent") {
    d[, Y := 100 * N / Total]
    ylab <- "Percentage (%)"
    subtitle <- "Percent stacked; one bar per file"
  } else if (mode == "dodge_log") {
    d[, Y := N]
    ylab <- "Count (log10)"
    subtitle <- "Grouped bars on a log10 axis; stacking is not meaningful on a log scale"
  } else {
    d[, Y := N]
    ylab <- "Count"
    subtitle <- "Stacked counts; one bar per file"
  }
  if (!is.null(extra_sub) && nzchar(extra_sub)) {
    subtitle <- paste0(subtitle, "; ", extra_sub)
  }

  ## 标签：只标注占比 >= 2% 的段，否则字会糊成一团
  if (show_labels) {
    d[, Lab := ifelse(Share >= 0.02,
                      if (mode == "percent") sprintf("%.1f%%", Y)
                      else format(N, big.mark = ","),
                      "")]
  } else {
    d[, Lab := ""]
  }

  p <- ggplot2::ggplot(d, ggplot2::aes(x = Sample, y = Y, fill = Type)) +
    ggplot2::geom_col(position = if (mode == "dodge_log") "dodge" else "stack",
                      width = if (mode == "dodge_log") 0.72 else 0.66)

  if (show_labels) {
    p <- p + ggplot2::geom_text(
      ggplot2::aes(label = Lab),
      position = if (mode == "dodge_log") ggplot2::position_dodge(width = 0.72)
                 else ggplot2::position_stack(vjust = 0.5),
      family = SYRI_FONT, size = 3.2, colour = "white", show.legend = FALSE)
  }

  p <- p +
    .syri_type_scale(ord) +
    ggplot2::labs(x = NULL, y = ylab, fill = "SV type",
                  title = "SV type composition per file", subtitle = subtitle)

  if (mode == "dodge_log") {
    p <- p + ggplot2::scale_y_log10(labels = scales::comma)
  } else {
    p <- p + ggplot2::scale_y_continuous(labels = scales::comma,
                                         expand = ggplot2::expansion(mult = c(0, 0.05)))
  }
  p + .syri_theme()
}


## =============================================================================
##  2. 勾选类型的长度核密度曲线
## =============================================================================
## len_by_file : 具名 list，名字是文件标签，每个元素是 syri_read_lengths() 的
##               结果（Type -> 长度向量）
## types       : 用户勾选的类型
## adjust      : 核密度带宽倍数，1 为 stats::density() 的默认带宽
## facet       : 是否按文件分面
## fill_area   : 是否填充曲线下方
## lo, hi      : 长度过滤区间（bp），只统计该区间内的变异
## extra_sub   : 追加到副标题的说明（例如当前过滤条件）
##
## 长度跨越 1 bp ~ 上百 Mb（8 个数量级），所以密度在 log10(长度) 域上估计，
## x 轴仍以 bp 显示（对数刻度）。y 轴的量纲是「每 log10(bp)」，曲线下面积为 1。
syri_plot_length_density <- function(len_by_file, types, adjust = 1,
                                     facet = FALSE, fill_area = FALSE,
                                     lo = 1, hi = Inf, extra_sub = NULL) {
  if (is.null(len_by_file) || !length(len_by_file)) return(.syri_empty())
  if (is.null(types) || !length(types)) return(.syri_empty("Select at least one SV type"))
  res <- syri_length_density_data(len_by_file, types, adjust = adjust, lo = lo, hi = hi)
  syri_plot_density_from_data(res, facet = facet, fill_area = fill_area, extra_sub = extra_sub)
}

## 从已经算好的密度数据画图。服务端把同一份 res 既喂给图、也喂给
## 「④ 可视化数据表」，避免重复计算，也保证图表数字一致。
syri_plot_density_from_data <- function(res, facet = FALSE, fill_area = FALSE,
                                        extra_sub = NULL) {
  if (is.null(res) || is.null(res$data)) {
    return(.syri_empty(if (is.null(res)) "No data" else res$msg))
  }
  d          <- data.table::copy(res$data)
  n_by_type  <- res$n_by_type
  skipped    <- res$skipped

  keep_types <- unique(as.character(d$Type))
  legend_lab <- if (isTRUE(facet)) {
    keep_types
  } else {
    sprintf("%s (n=%s)", keep_types, format(n_by_type[keep_types], big.mark = ","))
  }

  d[, Type := factor(Type, levels = keep_types)]

  sub <- "Kernel density on log10(length); area under each curve normalised to 1"
  if (!is.null(extra_sub) && nzchar(extra_sub)) sub <- paste0(sub, "; ", extra_sub)
  if (length(skipped)) {
    sub <- paste0(sub, "; ", length(skipped), " type/sample combination(s) skipped")
  }

  p <- ggplot2::ggplot(d, ggplot2::aes(Len, Dens, colour = Type, fill = Type))
  if (fill_area) {
    p <- p + ggplot2::geom_area(alpha = 0.12, position = "identity", show.legend = FALSE)
  }
  p <- p +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::scale_x_log10(labels = scales::comma) +
    ggplot2::scale_y_continuous(labels = scales::comma) +
    ggplot2::annotation_logticks(sides = "b", outside = FALSE, colour = "grey55") +
    ggplot2::scale_colour_manual(values = .syri_type_palette[keep_types],
                                 breaks = keep_types, labels = legend_lab, drop = FALSE) +
    ggplot2::scale_fill_manual(values = .syri_type_palette[keep_types], drop = FALSE) +
    ggplot2::labs(x = "Variant length on the reference (bp, log10 scale)",
                  y = "Density (integrates to 1 over log10 length)",
                  colour = "SV type", fill = "SV type",
                  title = "Length density of selected SV types", subtitle = sub)
  if (facet) p <- p + ggplot2::facet_wrap(~Sample, scales = "free_y")
  p + .syri_theme()
}


## =============================================================================
##  长度密度曲线的「数据」与「图」分开：
##  syri_length_density_data() 只算数据，"可视化数据表"页导出的是同一份结果，
##  保证表里的数字和图上画出来的完全一致，不会出现两套口径。
## =============================================================================
## 返回 list(data, n_by_type, skipped, msg)
##   data      : Sample / Type / Len(bp) / Dens 四列；没有可用数据时为 NULL
##   n_by_type : 各类型过滤后剩余的条数（用于图例）
##   skipped   : 因样本量不足或长度恒定被跳过的 样本/类型 组合
##   msg       : data 为 NULL 时的原因说明
syri_length_density_data <- function(len_by_file, types, adjust = 1, lo = 1, hi = Inf) {
  empty <- function(msg) list(data = NULL, n_by_type = numeric(0),
                              skipped = character(0), msg = msg)
  if (is.null(len_by_file) || !length(len_by_file)) return(empty("No data scanned yet"))
  if (is.null(types) || !length(types)) return(empty("Select at least one SV type"))

  rows    <- list()
  skipped <- character(0)
  for (s in names(len_by_file)) {
    per <- len_by_file[[s]]
    if (is.null(per)) next
    for (t in types) {
      v <- per[[t]]
      if (is.null(v) || !length(v)) { skipped <- c(skipped, paste0(s, "/", t)); next }
      v <- v[v >= lo & v <= hi]                       # 长度过滤
      if (length(v) < 2L) { skipped <- c(skipped, paste0(s, "/", t)); next }
      lv <- log10(as.numeric(v))
      lv <- lv[is.finite(lv)]
      if (length(lv) < 2L || stats::sd(lv) == 0) {
        skipped <- c(skipped, paste0(s, "/", t)); next
      }
      dd <- stats::density(lv, n = 512, adjust = adjust)
      rows[[length(rows) + 1L]] <- data.table::data.table(
        Sample = s, Type = t, Len = 10^dd$x, Dens = dd$y)
    }
  }
  if (!length(rows)) {
    return(empty("Not enough variants in the selected length range to estimate a density"))
  }

  n_by_type <- vapply(types, function(t) {
    sum(vapply(len_by_file, function(p) {
      v <- p[[t]]
      if (is.null(v) || !length(v)) 0L else sum(v >= lo & v <= hi)
    }, numeric(1)))
  }, numeric(1))

  list(data = data.table::rbindlist(rows), n_by_type = n_by_type,
       skipped = skipped, msg = "")
}


## =============================================================================
##  6. 基因区域分布：x 轴是勾选的 SV 类型，每根柱按基因区域堆叠
## =============================================================================
## region_long : syri_region_summary() 的结果（Sample / Region / Type / N）
## drop_intergenic : 只看基因内与启动子。默认五类里 99.9% 落在基因间，
##                   不排除的话 CDS/UTR/启动子这些真正关心的区域根本看不见
## facet_by_sample : 多文件时是否按文件分面。不分面则把各文件合并计数
syri_plot_region_by_type <- function(region_long, mode = c("stack", "percent"),
                                     drop_intergenic = FALSE,
                                     facet_by_sample = FALSE, show_labels = TRUE) {
  mode <- match.arg(mode)
  if (is.null(region_long) || !nrow(region_long)) return(.syri_empty("No annotation result yet"))
  d <- data.table::copy(region_long)
  d[, Region := as.character(Region)]
  if (drop_intergenic) d <- d[Region != "\u57fa\u56e0\u95f4"]
  if (!nrow(d)) return(.syri_empty("No data left after excluding intergenic regions"))

  multi <- length(unique(d$Sample)) > 1L
  if (isTRUE(facet_by_sample) && multi) {
    d <- d[, .(N = sum(N)), by = .(Sample, Region, Type)]
    d[, Total := sum(N), by = .(Sample, Type)]
  } else {
    d <- d[, .(N = sum(N)), by = .(Region, Type)]
    d[, Total := sum(N), by = Type]
  }
  if (!nrow(d)) return(.syri_empty("No data left after excluding intergenic regions"))

  ## 类型按总计数降序，与另一张类型图保持一致
  ord <- d[, .(T = sum(N)), by = Type][order(-T)]$Type
  d[, Type := factor(Type, levels = ord)]
  d[, Region := factor(Region, levels = intersect(SYRI_REGION_LEVELS, unique(Region)))]
  d[, Share := N / Total]

  if (mode == "percent") {
    d[, Y := 100 * N / Total]
    ylab <- "Percentage (%)"
  } else {
    d[, Y := N]
    ylab <- "Count"
  }

  ## 标签：只标注占比 >= 2% 的段，否则字会糊成一团
  if (isTRUE(show_labels)) {
    d[, Lab := ifelse(Share >= 0.02,
                      if (mode == "percent") sprintf("%.1f%%", Y)
                      else format(N, big.mark = ","),
                      "")]
  } else {
    d[, Lab := ""]
  }

  sub <- paste0(if (mode == "percent") "Percent stacked" else "Stacked counts",
                if (drop_intergenic) "; intergenic excluded" else "",
                if (!multi) "" else if (isTRUE(facet_by_sample)) "; faceted by file"
                                  else "; all files pooled")

  p <- ggplot2::ggplot(d, ggplot2::aes(Type, Y, fill = Region)) +
    ggplot2::geom_col(width = 0.66)

  if (isTRUE(show_labels)) {
    p <- p + ggplot2::geom_text(ggplot2::aes(label = Lab),
             position = ggplot2::position_stack(vjust = 0.5),
             family = SYRI_FONT, size = 3, colour = "white", show.legend = FALSE)
  }

  p <- p +
    ggplot2::scale_fill_manual(values = SYRI_REGION_COLORS,
                               labels = function(x) .syri_en(x, SYRI_REGION_LABELS_EN),
                               drop = FALSE) +
    ggplot2::labs(x = "SV type", y = ylab, fill = "Genomic region",
                  title = "Distribution of SVs across genomic regions",
                  subtitle = sub)
  if (mode == "percent") {
    p <- p + ggplot2::scale_y_continuous(labels = scales::comma)
  } else {
    p <- p + ggplot2::scale_y_continuous(labels = scales::comma,
                                         expand = ggplot2::expansion(mult = c(0, 0.05)))
  }
  if (isTRUE(facet_by_sample) && multi) p <- p + ggplot2::facet_wrap(~Sample, scales = "free_y")
  p + .syri_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5))
}


## =============================================================================
##  7. 指定基因集：每个基因命中多少条 SV
## =============================================================================
## detail    : syri_gene_sv_overlap() 的 $detail（Gene / Kind / Type / ID / ...）
## max_genes : 基因很多时只画命中数最多的前 N 个，避免坐标轴挤成一团
syri_plot_gene_overlap <- function(detail, max_genes = 30L) {
  if (is.null(detail) || !nrow(detail)) {
    return(.syri_empty("No SVs overlap the selected genes"))
  }
  d <- data.table::copy(detail)
  d[, Gene := as.character(Gene)]
  d[, Type := as.character(Type)]
  n_gene <- length(unique(d$Gene))
  truncated <- is.finite(max_genes) && n_gene > max_genes
  if (truncated) {
    top <- d[, .(n = .N), by = Gene][order(-n)][seq_len(max_genes)]$Gene
    d <- d[Gene %in% top]
  }
  d <- d[, .(N = .N), by = .(Gene, Type)]
  ord <- d[, .(T = sum(N)), by = Gene][order(-T)]$Gene
  d[, Gene := factor(Gene, levels = ord)]

  sub <- if (truncated) {
    sprintf("Top %d of %d genes by overlapping SV count", max_genes, n_gene)
  } else {
    sprintf("%d gene(s); stacked by SV type", n_gene)
  }

  ggplot2::ggplot(d, ggplot2::aes(Gene, N, fill = Type)) +
    ggplot2::geom_col(width = 0.7) +
    .syri_type_scale(unique(as.character(d$Type))) +
    ggplot2::scale_y_continuous(labels = scales::comma,
                                expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::labs(x = "Gene", y = "Overlapping SVs", fill = "SV type",
                  title = "SVs overlapping the selected genes", subtitle = sub) +
    .syri_theme()
}


## =============================================================================
##  以下三个视图当前未挂到界面上，需要时在 ui.R 里加回对应 card 即可
## =============================================================================

## ---- 大类构成（堆叠条形图，可切换百分比） ---------------------------------
syri_plot_class_composition <- function(class_long, percent = FALSE) {
  if (is.null(class_long) || !nrow(class_long)) return(.syri_empty())
  d <- data.table::copy(class_long)
  d <- d[, .(N = sum(N)), by = .(Sample, Class)]
  d[, Class := factor(Class, levels = intersect(SYRI_CLASS_LEVELS, unique(Class)))]
  if (percent) {
    d[, Pct := 100 * N / sum(N), by = Sample]
    p <- ggplot2::ggplot(d, ggplot2::aes(Sample, Pct, fill = Class)) +
      ggplot2::geom_col(width = 0.7) + ggplot2::labs(y = "Percentage (%)")
  } else {
    p <- ggplot2::ggplot(d, ggplot2::aes(Sample, N, fill = Class)) +
      ggplot2::geom_col(width = 0.7) +
      ggplot2::scale_y_continuous(labels = scales::comma) +
      ggplot2::labs(y = "Count")
  }
  p +
    ggplot2::scale_fill_manual(values = SYRI_CLASS_COLORS,
                               labels = function(x) .syri_en(x, SYRI_CLASS_LABELS_EN),
                               drop = FALSE) +
    ggplot2::labs(x = NULL, fill = "Class", title = "Class composition per sample",
                  subtitle = if (percent) "Percent stacked" else "Stacked counts") +
    .syri_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5))
}

## ---- 染色体分布（按大类或类型堆叠） ---------------------------------------
syri_plot_chr <- function(chr_long, samples = NULL, level = c("Class", "Type"),
                          classes = NULL, normalize = FALSE) {
  level <- match.arg(level)
  if (is.null(chr_long) || !nrow(chr_long)) return(.syri_empty())
  d <- data.table::copy(chr_long)
  if (!is.null(samples) && length(samples)) d <- d[Sample %in% samples]
  if (!is.null(classes) && length(classes)) d <- d[Class %in% classes]
  if (!nrow(d)) return(.syri_empty("No data under the current filters"))

  d <- d[, .(N = sum(N)), by = c("Sample", "ChrA", level)]
  d[, ChrA := factor(ChrA, levels = syri_chr_levels(ChrA))]
  if (normalize) {
    d[, Pct := 100 * N / sum(N), by = .(Sample, ChrA)]
    yv <- "Pct"; ylab <- "Percentage (%)"
  } else {
    yv <- "N"; ylab <- "Count"
  }
  p <- ggplot2::ggplot(d, ggplot2::aes(x = ChrA, y = .data[[yv]], fill = .data[[level]])) +
    ggplot2::geom_col(width = 0.78) + ggplot2::coord_flip() +
    ggplot2::labs(x = NULL, y = ylab, title = "Variant distribution across chromosomes",
                  subtitle = paste0("Stacked by ", level,
                                    if (normalize) "; normalised per chromosome" else ""))
  if (!normalize) p <- p + ggplot2::scale_y_continuous(labels = scales::comma)
  if (level == "Class") {
    p <- p + ggplot2::scale_fill_manual(values = SYRI_CLASS_COLORS,
             labels = function(x) .syri_en(x, SYRI_CLASS_LABELS_EN), drop = FALSE)
  } else {
    p <- p + ggplot2::scale_fill_manual(values = .syri_type_palette, drop = FALSE)
  }
  if (length(unique(d$Sample)) > 1L) p <- p + ggplot2::facet_wrap(~Sample, scales = "free_x")
  p + .syri_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5))
}

## ---- 样本 x 类型 热图 ------------------------------------------------------
syri_plot_heatmap <- function(long, drop_shv = FALSE) {
  if (is.null(long) || !nrow(long)) return(.syri_empty())
  d <- data.table::copy(long)
  if (drop_shv) d <- d[Class != "ShV"]
  d <- d[, .(N = sum(N)), by = .(Sample, Class, Type)]
  if (!nrow(d)) return(.syri_empty("No data under the current filters"))
  tot <- d[, .(Total = sum(N)), by = Type][order(-Total)]
  d[, Type := factor(Type, levels = tot$Type)]
  d[, Label := ifelse(N > 0, format(N, big.mark = ","), "")]
  ggplot2::ggplot(d, ggplot2::aes(Sample, Type, fill = log10(N + 1))) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = Label), family = SYRI_FONT, size = 3.1) +
    ggplot2::scale_fill_gradient(low = "#EAF2F8", high = "#1A5276", name = "log10(N+1)") +
    ggplot2::labs(x = NULL, y = NULL, title = "SV type counts by sample",
                  subtitle = "Cell values are raw counts") +
    .syri_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}
