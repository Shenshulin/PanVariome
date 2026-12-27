# ============================================================
#  PanGenome Explorer -- 绘图函数
#  所有函数返回 ggplot / patchwork 对象，统一交给 ggsave 导出
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
})

# 空图占位（无数据时显示提示）——对称坐标系保证文字居中，而不是贴左上角
empty_plot <- function(msg = "No data") {
  ggplot() +
    annotate("text", x = 0, y = 0, label = msg, size = 4.5, colour = "#94A3B8") +
    coord_cartesian(xlim = c(-1, 1), ylim = c(-1, 1), clip = "off") +
    theme_void()
}

# 图例位置归一化
#   UI 上的「显示图例」是 checkboxInput，传进来是 TRUE / FALSE；
#   而 ggplot 的 legend.position 只接受 "right" / "none" / "top" / 数值向量。
#   直接把逻辑值塞进去，ggplot 在构建 gtables 时才报
#   “The `legend.position` theme element must be a <character> object”，
#   报错点离调用处很远，很容易查错方向。这里统一在入口转换。
.pg_legend_pos <- function(x, on = "right", off = "none") {
  if (is.logical(x)) return(if (isTRUE(x)) on else off)
  if (is.null(x) || !length(x) || !is.character(x)) return(on)
  x[1]
}

# ---- 统一主题 -------------------------------------------------

theme_pub <- function(base_size = 12) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid       = element_blank(),
      axis.text        = element_text(colour = "black"),
      axis.title       = element_text(colour = "black"),
      strip.background = element_rect(fill = "grey95", colour = NA),
      strip.text       = element_text(face = "bold"),
      plot.title       = element_text(face = "bold", hjust = 0.5),
      plot.subtitle    = element_text(hjust = 0.5, colour = "grey30"),
      legend.position  = "top"
    )
}

# ---- 1. 五类组成环形图 ----------------------------------------

plot_class_donut <- function(sum_tab, show_label = TRUE, title = "Pangenome gene composition") {
  df <- sum_tab[sum_tab$n > 0, , drop = FALSE]
  if (!nrow(df)) return(empty_plot("No classes to display"))

  total <- sum(df$n)
  df <- df[order(df$Class), ]
  df$ymax <- cumsum(df$n)
  df$ymin <- df$ymax - df$n
  df$mid  <- (df$ymin + df$ymax) / 2
  df$a0   <- 2 * pi * df$ymin / total
  df$a1   <- 2 * pi * df$ymax / total

  r0 <- 0.60
  r1 <- 1

  # 用多边形手工绘制环形扇区，便于标签在外侧自由排布
  polys <- lapply(seq_len(nrow(df)), function(i) {
    a <- seq(df$a0[i], df$a1[i], length.out = 90)
    data.frame(
      x     = c(r1 * sin(a), r0 * sin(rev(a))),
      y     = c(r1 * cos(a), r0 * cos(rev(a))),
      Class = df$Class[i],
      stringsAsFactors = FALSE
    )
  })
  poly <- do.call(rbind, polys)
  poly$Class <- factor(poly$Class, levels = CLASS_LEVELS)

  lab <- data.frame(
    x     = 1.0 * sin(2 * pi * df$mid / total),
    y     = 1.0 * cos(2 * pi * df$mid / total),
    nx    = 0.34 * sin(2 * pi * df$mid / total),
    ny    = 0.34 * cos(2 * pi * df$mid / total),
    Class = df$Class,
    Label = paste0(df$Class, "  ", df$n,
                   " (", sprintf("%.1f", df$percentage), "%)"),
    stringsAsFactors = FALSE
  )

  p <- ggplot(poly, aes(x = x, y = y, fill = Class)) +
    geom_polygon(colour = "white", linewidth = 0.7) +
    coord_fixed(xlim = c(-1.62, 1.62), ylim = c(-1.5, 1.5), expand = FALSE) +
    scale_fill_manual(values = CLASS_COLORS, drop = FALSE, name = NULL) +
    labs(title = title) +
    theme_void(base_size = 12) +
    theme(
      plot.title      = element_text(face = "bold", hjust = 0.5, margin = margin(b = 6)),
      legend.position = if (isTRUE(show_label)) "none" else "right",
      legend.text     = element_text(size = 10)
    )

  if (isTRUE(show_label)) {
    p <- p + ggrepel::geom_text_repel(
      data = lab, aes(x = x, y = y, label = Label),
      size = 3.1, colour = "grey15",
      nudge_x = lab$nx, nudge_y = lab$ny,
      min.segment.length = 0, box.padding = 0.25, point.padding = 0.05,
      segment.size = 0.3, segment.colour = "grey65",
      max.overlaps = Inf, seed = 42, show.legend = FALSE
    )
  }

  p
}

# ---- 2. 各基因组五类 OG 堆叠柱状图 ----------------------------

plot_class_stacked <- function(count_df, title = "Orthogroups per genome by category") {
  count_df$Genome <- factor(count_df$Genome, levels = rev(unique(count_df$Genome)))

  ggplot(count_df, aes(x = OG_number, y = Genome, fill = Class)) +
    geom_col(width = 0.72) +
    scale_fill_manual(values = CLASS_COLORS, drop = FALSE) +
    labs(x = "Number of orthogroups", y = NULL, fill = NULL, title = title) +
    theme_pub(12) +
    theme(
      axis.text.y  = element_text(size = 10),
      legend.text  = element_text(size = 10)
    )
}

# ---- 3. Occupancy 分布 ----------------------------------------

plot_occupancy <- function(pan_df, n_genomes, title = "Distribution of orthogroup occupancy") {
  d <- as.data.frame(table(factor(pan_df$Occupancy, levels = 1:n_genomes)))
  names(d) <- c("Occupancy", "n")
  d$Occupancy <- as.integer(as.character(d$Occupancy))

  # 沿用用户在界面上设定的分类规则
  map <- unique(pan_df[, c("Occupancy", "Class")])
  map <- map[!duplicated(map$Occupancy), ]
  d$Class <- map$Class[match(d$Occupancy, map$Occupancy)]
  d$Class[is.na(d$Class)] <- "Shell"

  ggplot(d, aes(x = factor(Occupancy), y = n, fill = Class)) +
    geom_col(width = 0.8, colour = "grey30", linewidth = 0.15) +
    geom_text(aes(label = ifelse(n > 0, n, "")), vjust = -0.3, size = 3) +
    scale_fill_manual(values = CLASS_COLORS, drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(x = "Number of genomes containing the orthogroup",
         y = "Number of orthogroups",
         fill = NULL, title = title) +
    theme_pub(12)
}

# ---- 4. Core / Pan 累积曲线 -----------------------------------

plot_accumulation <- function(curve_long, n_genomes, ribbon = TRUE,
                              title = "Core and pan genome accumulation") {
  curve_long$Type <- factor(curve_long$Type, levels = c("Core genome", "Pan genome"))

  p <- ggplot(curve_long, aes(x = n_genomes, y = Mean, colour = Type, fill = Type,
                              group = Type))

  if (isTRUE(ribbon)) {
    p <- p +
      geom_ribbon(aes(ymin = Lower, ymax = Upper), alpha = 0.18, colour = NA)
  } else {
    p <- p +
      geom_errorbar(aes(ymin = Lower, ymax = Upper), width = 0.15, linewidth = 0.6)
  }

  p +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2.8) +
    scale_x_continuous(breaks = seq_len(n_genomes)) +
    scale_colour_manual(values = c("Core genome" = "#E64B35", "Pan genome" = "#4DBBD5")) +
    scale_fill_manual(values   = c("Core genome" = "#E64B35", "Pan genome" = "#4DBBD5")) +
    labs(x = "Number of genomes", y = "Number of orthogroups",
         colour = NULL, fill = NULL, title = title) +
    theme_classic(base_size = 14) +
    theme(
      legend.position = "top",
      legend.text     = element_text(size = 13),
      axis.title      = element_text(size = 14),
      axis.text       = element_text(size = 12)
    )
}

# ---- 5. 拷贝数热图（Genome x OG + 顶部类别条 + 右侧堆叠柱）----

plot_heatmap <- function(mat, pan_df, max_og = 400, show_bar = TRUE,
                         title = NULL, legend_position = "right") {
  legend_position <- .pg_legend_pos(legend_position)
  occ <- pan_df$Occupancy
  ord <- order(pan_df$Class, -occ, pan_df$Orthogroup)

  idx <- ord
  if (length(idx) > max_og) {
    # 等间距抽样，保持各类别比例
    idx <- idx[round(seq(1, length(idx), length.out = max_og))]
  }

  og_keep <- rownames(mat)[idx]
  m  <- mat[og_keep, , drop = FALSE]
  pf <- pan_df[match(og_keep, pan_df$Orthogroup), ]

  # 长格式：行 = 基因组，列 = OG
  cn_long <- data.frame(
    Genome     = rep(colnames(m), each = nrow(m)),
    Orthogroup = rep(og_keep, times = ncol(m)),
    CN         = as.numeric(m),
    stringsAsFactors = FALSE
  )
  cn_long$Genome     <- factor(cn_long$Genome, levels = rev(colnames(m)))
  cn_long$Orthogroup <- factor(cn_long$Orthogroup, levels = og_keep)

  max_cn <- max(m, na.rm = TRUE); if (!is.finite(max_cn)) max_cn <- 1

  p_main <- ggplot(cn_long, aes(x = Orthogroup, y = Genome, fill = CN)) +
    geom_tile() +
    scale_fill_gradientn(
      colours = c("white", "#9ECAE1", "#08519C"),
      values  = if (max_cn > 1) c(0, 1 / max_cn, 1) else c(0, 0.5, 1),
      limits  = c(0, max_cn),
      name    = "Copy number",
      na.value = "grey90"
    ) +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    labs(x = NULL, y = "Genome", title = title) +
    theme_pub(11) +
    theme(
      axis.text.x      = element_blank(),
      axis.ticks.x     = element_blank(),
      panel.border     = element_rect(colour = "grey40", linewidth = 0.4),
      legend.position  = legend_position,
      legend.key.width = grid::unit(0.5, "cm"),
      legend.key.height = grid::unit(1.0, "cm"),
      plot.title       = element_text(hjust = 0)
    )

  # 顶部类别条
  cat_long <- data.frame(
    Orthogroup = og_keep,
    Class      = pf$Class,
    y          = "OG category",
    stringsAsFactors = FALSE
  )
  cat_long$Orthogroup <- factor(cat_long$Orthogroup, levels = og_keep)

  p_cat <- ggplot(cat_long, aes(x = Orthogroup, y = y, fill = Class)) +
    geom_tile() +
    scale_fill_manual(values = CLASS_COLORS, drop = FALSE, name = "OG category") +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    labs(x = NULL, y = NULL) +
    theme_void(base_size = 10) +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      plot.margin = margin(2, 0, 0, 0)
    )

  if (!isTRUE(show_bar)) {
    p <- p_cat / p_main +
      plot_layout(heights = c(1, 16), guides = "collect") &
      theme(legend.position = legend_position)
    return(p)
  }

  # 右侧：每个基因组的五类 OG 数量
  cnt <- per_genome_class_counts(m, data.frame(
    Orthogroup = og_keep, Class = pf$Class, stringsAsFactors = FALSE
  ))
  cnt$Genome <- factor(cnt$Genome, levels = rev(colnames(m)))

  p_bar <- ggplot(cnt, aes(x = OG_number, y = Genome, fill = Class)) +
    geom_col(width = 0.75) +
    scale_fill_manual(values = CLASS_COLORS, drop = FALSE, guide = "none") +
    scale_y_discrete(expand = c(0, 0)) +
    labs(x = "Number of orthogroups", y = NULL) +
    theme_pub(10) +
    theme(
      axis.text.y   = element_blank(),
      axis.ticks.y  = element_blank(),
      axis.line.y   = element_blank(),
      axis.title.x  = element_text(size = 10),
      axis.text.x   = element_text(size = 8),
      panel.border  = element_rect(colour = "grey40", linewidth = 0.4),
      plot.margin   = margin(5, 6, 5, 2)
    )

  # 单一行列布局，保证热图与右侧柱状图逐行对齐
  design <- "
    AACC
    BBDD
  "

  p_cat + p_main + plot_spacer() + p_bar +
    plot_layout(design = design, heights = c(1, 16), widths = c(4.6, 2),
                guides = "collect") &
    theme(legend.position = legend_position)
}

# ---- 6. 火山图（多状态 Spearman）------------------------------

plot_volcano <- function(res, p_col = "P_adj", p_cut = 0.05,
                         labels = 0, ncol = 3, free_y = FALSE,
                         title = NULL) {
  res$Value <- res[[p_col]]
  res$Sig   <- ifelse(res$Value < p_cut, res$Direction, "Not significant")
  res$Sig   <- factor(res$Sig, levels = c("Positive", "Negative", "Not significant"))
  res$negLog10P <- -log10(pmax(res$Value, .Machine$double.xmin))

  p <- ggplot(res, aes(x = EffectSize, y = negLog10P)) +
    geom_hline(yintercept = -log10(p_cut), linetype = "dashed",
               colour = "grey45", linewidth = 0.4) +
    geom_vline(xintercept = 0, linetype = "dashed",
               colour = "grey45", linewidth = 0.4) +
    geom_point(aes(colour = Sig), size = 1.7, alpha = 0.75) +
    scale_colour_manual(
      values = c("Positive" = COL_POS, "Negative" = COL_NEG,
                 "Not significant" = COL_NS),
      drop = FALSE, name = "Association"
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.04, 0.08))) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.16))) +
    labs(x = expression("Effect size (Spearman " * rho * ")"),
         y = expression(-log[10](italic(P))),
         title = title) +
    theme_pub(12) +
    theme(legend.position = "top")

  if (labels > 0) {
    lab <- res[res$Sig != "Not significant", ]
    if (nrow(lab)) {
      lab <- do.call(rbind, lapply(split(lab, lab$Trait), function(d) {
        d[order(d$Value), ][seq_len(min(labels, nrow(d))), ]
      }))
      p <- p + ggrepel::geom_text_repel(
        data = lab, aes(label = Orthogroup, colour = Sig),
        size = 2.6, max.overlaps = 20, box.padding = 0.35,
        point.padding = 0.15, min.segment.length = 0.2,
        segment.size = 0.25, show.legend = FALSE
      )
    }
  }

  if (length(unique(res$Trait)) > 1) {
    p <- p + facet_wrap(~ Trait, ncol = ncol, scales = if (isTRUE(free_y)) "free_y" else "fixed")
  }

  p
}

# ---- 7. 双状态 OG 箱线图 --------------------------------------

plot_two_state_box <- function(pd, ncol = 8, title = "Significant two-state orthogroups") {
  ggplot(pd$data, aes(x = State, y = Value)) +
    geom_boxplot(aes(fill = State), width = 0.55, outlier.shape = NA,
                 alpha = 0.85, linewidth = 0.35) +
    geom_jitter(aes(colour = State), width = 0.08, size = 1.8, alpha = 0.9) +
    geom_text(data = pd$labels,
              aes(x = 1.5, y = y_position, label = Label),
              inherit.aes = FALSE, size = 2.8, fontface = "bold") +
    facet_wrap(~ Facet, ncol = ncol, scales = "free_y", drop = TRUE) +
    scale_y_continuous(expand = expansion(mult = c(0.06, 0.20))) +
    labs(x = "OG state (copy number)", y = "Trait value", title = title) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid       = element_blank(),
      strip.text       = element_text(face = "bold", size = 8),
      strip.background = element_rect(fill = "grey95", colour = NA),
      axis.text        = element_text(colour = "black"),
      plot.title       = element_text(face = "bold", hjust = 0.5),
      legend.position  = "none",
      panel.spacing    = grid::unit(0.7, "lines")
    )
}

# ---- 8. 单个 OG 详情 ------------------------------------------

plot_single_og <- function(df, og, trait_name, p_value = NA, title = NULL) {
  # df 需要包含三列：Genome、CopyNumber、Value
  df <- df[!is.na(df$Value) & !is.na(df$CopyNumber), ]
  if (!nrow(df)) return(empty_plot("No valid values"))

  # 固定抖动位置，让散点与基因名一一对应
  df$State <- factor(df$CopyNumber)
  lv <- levels(df$State)
  set.seed(1)
  df$xj <- as.numeric(df$State) + stats::runif(nrow(df), -0.1, 0.1)

  ggplot(df, aes(x = as.numeric(State), y = Value, group = State)) +
    geom_boxplot(aes(fill = State), width = 0.5, outlier.shape = NA,
                 alpha = 0.55, linewidth = 0.35) +
    geom_point(aes(x = xj), size = 2.1, colour = "grey25", alpha = 0.85) +
    ggrepel::geom_text_repel(
      aes(x = xj, label = Genome), size = 2.5, colour = "grey35",
      min.segment.length = 0.2, segment.size = 0.2, segment.colour = "grey70",
      box.padding = 0.25, point.padding = 0.12, max.overlaps = Inf, seed = 2
    ) +
    scale_x_continuous(breaks = seq_along(lv), labels = lv) +
    scale_fill_manual(values = grDevices::colorRampPalette(c("#9ECAE1", "#08519C"))(length(lv))) +
    labs(
      x = "Copy number state", y = trait_name,
      title = title %||% paste0(og, "  vs  ", trait_name),
      subtitle = if (!is.na(p_value)) paste0("P = ", formatC(p_value, format = "g", digits = 3)) else NULL
    ) +
    theme_pub(12) +
    theme(legend.position = "none")
}
