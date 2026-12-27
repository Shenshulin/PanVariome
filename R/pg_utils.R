# ============================================================
#  PanGenome Explorer -- 数据处理、分类与统计函数
#  由 an.R / fig123.R 重构而来，逻辑与原脚本保持一致
# ============================================================

# ---- 全局常量 -------------------------------------------------

CLASS_LEVELS <- c("Core", "Soft-core", "Shell", "Cloud", "Private")

CLASS_COLORS <- c(
  "Core"      = "#E64B35",
  "Soft-core" = "#F39B7F",
  "Shell"     = "#4DBBD5",
  "Cloud"     = "#00A087",
  "Private"   = "#3C5488"
)

COL_POS <- "#E64B35"   # 正相关 / Positive
COL_NEG <- "#4DBBD5"   # 负相关 / Negative
COL_NS  <- "grey78"    # 不显著 / Not significant

# ---- 基础工具 -------------------------------------------------

`%||%` <- function(a, b) if (is.null(a)) b else a

# 读入分隔符表格（自动识别 \t / , / ;）
read_delim_safe <- function(path) {
  df <- data.table::fread(
    path,
    data.table   = FALSE,
    check.names  = FALSE,
    na.strings   = c("NA", "NaN", "na", "N/A", ""),
    encoding     = "UTF-8",
    showProgress = FALSE
  )
  names(df) <- trimws(names(df))
  # 去掉完全空的列名
  df[, nzchar(names(df)), drop = FALSE]
}

# 字符 -> 数值（无法转换的记为 NA，并给出数量提示）
to_numeric <- function(x) suppressWarnings(as.numeric(as.character(x)))

# data.frame -> numeric matrix
df_to_matrix <- function(df, id_col = "Orthogroup", na_to_zero = FALSE) {
  ids   <- as.character(df[[id_col]])
  gcols <- setdiff(names(df), id_col)

  m <- do.call(cbind, lapply(df[gcols], to_numeric))
  m <- matrix(as.numeric(m), nrow = length(ids), dimnames = list(ids, gcols))

  if (na_to_zero) m[is.na(m)] <- 0
  m
}

# ---- 数据读取 -------------------------------------------------

# Orthogroups.GeneCount.tsv（保留 Total 之前先剔除）
load_gene_count <- function(path) {
  df <- read_delim_safe(path)
  if (!"Orthogroup" %in% names(df)) names(df)[1] <- "Orthogroup"
  if ("Total" %in% names(df)) df[["Total"]] <- NULL

  list(
    mat     = df_to_matrix(df, "Orthogroup", na_to_zero = TRUE),
    genomes = setdiff(names(df), "Orthogroup"),
    raw     = df,
    file    = basename(path)
  )
}

# og.txt（OG x genome 拷贝数矩阵）
# 2026-10-31 起界面上不再上传 og.txt：它与 GeneCount 是同一份矩阵（只多 Total 列），
# 直接由 derive_og_matrix() 从 GeneCount 派生。本函数保留，仅用于读历史文件。
load_og_matrix <- function(path) {
  df <- read_delim_safe(path)
  if (!"Orthogroup" %in% names(df)) names(df)[1] <- "Orthogroup"

  list(
    mat     = df_to_matrix(df, "Orthogroup"),
    genomes = setdiff(names(df), "Orthogroup"),
    raw     = df,
    file    = basename(path)
  )
}

# 由 GeneCount 派生 OG 矩阵：列 = GeneCount 与 trait 表的交集（trait 缺失时用全部基因组）；
# 行 = 在这批基因组里至少有一个拷贝的 OG（全 0 行剔除，条数记在 dropped）
#   gc    : load_gene_count() 的返回值
#   trait : load_trait_table() 的返回值，可为 NULL
# 返回结构与 load_og_matrix() 完全一致，下游（rv$og、②–⑧ 页）一行不用改。
derive_og_matrix <- function(gc, trait = NULL) {
  if (is.null(gc) || is.null(gc$mat) || !length(gc$mat)) return(NULL)

  g <- colnames(gc$mat)
  if (!is.null(trait)) {
    keep <- intersect(g, trait$genomes)
    ## 一个都对不上时不裁列：让用户看见完整矩阵，并在 Data 页给出名称不匹配的提示
    if (length(keep)) g <- keep
  }

  m <- gc$mat[, g, drop = FALSE]

  ## 在这批基因组里一个拷贝都没有的 OG（GeneCount 里只出现在性状表之外的基因组上）：
  ## occupancy = 0，classify_occupancy() 无类可归、会被硬塞进 Shell，必须剔掉。
  ## 剔掉的行数记在 dropped 里，由 Data 页如实报出来。
  n_copies <- rowSums(m > 0, na.rm = TRUE)
  empty    <- !is.na(n_copies) & n_copies == 0L
  if (any(empty)) m <- m[!empty, , drop = FALSE]
  if (!nrow(m)) return(NULL)

  raw <- data.frame(Orthogroup = rownames(m), m,
                    check.names = FALSE, stringsAsFactors = FALSE)

  list(mat = m, genomes = g, raw = raw, dropped = sum(empty),
       file = "Derived from the GeneCount table")
}

# trait.txt（行 = 性状，列 = 基因组）
load_trait_table <- function(path) {
  df <- read_delim_safe(path)
  if (!"ID" %in% names(df)) names(df)[1] <- "ID"

  gcols <- setdiff(names(df), "ID")
  for (g in gcols) df[[g]] <- to_numeric(df[[g]])

  list(
    df      = df,
    genomes = gcols,
    file    = basename(path)
  )
}

# ---- 泛基因组分类 ---------------------------------------------

# occupancy（出现在几个基因组）-> Core / Soft-core / Shell / Cloud / Private
# core      : occupancy == n
# soft-core : occupancy == n - 1        （可选）
# shell     : shell_min <= occupancy <= n - 2（关闭 soft-core 时为 n - 1）
# cloud     : occupancy == 2
# private   : occupancy == 1
classify_occupancy <- function(occ, n_genomes, softcore = TRUE, shell_min = 3) {
  n     <- n_genomes
  cls   <- rep(NA_character_, length(occ))
  upper <- if (isTRUE(softcore)) n - 2 else n - 1

  cls[occ >= n] <- "Core"

  if (isTRUE(softcore) && n >= 2) {
    cls[is.na(cls) & occ == n - 1] <- "Soft-core"
  }

  if (upper >= shell_min) {
    cls[is.na(cls) & occ >= shell_min & occ <= upper] <- "Shell"
  }

  cls[is.na(cls) & occ == 2] <- "Cloud"
  cls[is.na(cls) & occ == 1] <- "Private"
  # 极端参数下（例如 shell_min 取太大）剩余项统一并入 Shell
  cls[is.na(cls)] <- "Shell"

  factor(cls, levels = CLASS_LEVELS)
}

# 主分类表
pan_classification <- function(mat, softcore = TRUE, shell_min = 3) {
  occ <- rowSums(mat > 0)
  data.frame(
    Orthogroup = rownames(mat),
    Occupancy  = as.integer(occ),
    Class      = classify_occupancy(occ, ncol(mat), softcore, shell_min),
    TotalCN    = as.integer(rowSums(mat, na.rm = TRUE)),
    stringsAsFactors = FALSE
  )
}

# 五类统计汇总（含百分比）
class_summary <- function(pan_df) {
  tab <- as.data.frame(table(pan_df$Class), stringsAsFactors = FALSE)
  names(tab) <- c("Class", "n")
  tab$Class <- factor(tab$Class, levels = CLASS_LEVELS)
  tab <- tab[order(tab$Class), ]
  tab$percentage <- tab$n / sum(tab$n) * 100
  tab
}

# 每个基因组中各类 OG 的数量（堆叠柱状图用）
per_genome_class_counts <- function(mat, pan_df) {
  # pan_df$Class 与 mat 的行顺序一致
  cls <- pan_df$Class
  out <- lapply(colnames(mat), function(g) {
    present <- !is.na(mat[, g]) & mat[, g] > 0
    data.frame(
      Genome   = g,
      Class    = CLASS_LEVELS,
      OG_number = as.integer(sapply(CLASS_LEVELS, function(k) sum(present & cls == k))),
      stringsAsFactors = FALSE
    )
  })
  res <- do.call(rbind, out)
  res$Class <- factor(res$Class, levels = CLASS_LEVELS)
  res
}

# ---- Core / Pan 累积曲线 --------------------------------------

# 随机置换基因组加入顺序，重复 n_perm 次
pan_accumulation <- function(mat, n_perm = 100, seed = 123, progress = NULL) {
  set.seed(seed)
  pa <- mat > 0
  pa[is.na(pa)] <- FALSE
  n  <- ncol(pa)

  res <- vector("list", n_perm)

  for (r in seq_len(n_perm)) {
    ord <- sample.int(n)
    run <- integer(nrow(pa))
    pan <- integer(n)
    core <- integer(n)

    for (i in seq_len(n)) {
      run <- run + pa[, ord[i]]
      pan[i]  <- sum(run > 0)
      core[i] <- sum(run == i)
    }

    res[[r]] <- data.frame(
      Replicate = r,
      n_genomes = seq_len(n),
      Pan       = pan,
      Core      = core
    )

    if (!is.null(progress)) progress(r / n_perm)
  }

  do.call(rbind, res)
}

# 汇总为 mean + 95% 分位区间
summarise_curve <- function(curve_df) {
  ns <- sort(unique(curve_df$n_genomes))
  q  <- function(x, p) as.numeric(stats::quantile(x, p, names = FALSE))

  res <- lapply(ns, function(i) {
    d <- curve_df[curve_df$n_genomes == i, ]
    data.frame(
      n_genomes = i,
      Pan_mean  = mean(d$Pan),  Pan_lo  = q(d$Pan, 0.025),  Pan_hi  = q(d$Pan, 0.975),
      Core_mean = mean(d$Core), Core_lo = q(d$Core, 0.025), Core_hi = q(d$Core, 0.975)
    )
  })

  do.call(rbind, res)
}

# 长格式（供 ggplot 使用）
curve_to_long <- function(curve_sum) {
  rbind(
    data.frame(n_genomes = curve_sum$n_genomes, Type = "Pan genome",
               Mean = curve_sum$Pan_mean, Lower = curve_sum$Pan_lo, Upper = curve_sum$Pan_hi),
    data.frame(n_genomes = curve_sum$n_genomes, Type = "Core genome",
               Mean = curve_sum$Core_mean, Lower = curve_sum$Core_lo, Upper = curve_sum$Core_hi)
  )
}

# ---- 多状态 OG x 表型：Spearman --------------------------------

# mat   : OG x genome 拷贝数矩阵
# trait : data.frame(ID, genome...)
# min_states：认定为 "multi-state" 所需的最少状态数（原脚本为 >= 3）
multi_state_spearman <- function(mat, trait, genomes,
                                 min_n = 3, min_states = 3,
                                 adjust = "none") {
  genomes <- intersect(genomes, intersect(colnames(mat), names(trait)))
  if (length(genomes) < 3) return(NULL)

  m  <- mat[, genomes, drop = FALSE]
  tv <- trait[, c("ID", genomes), drop = FALSE]

  n_state <- apply(m, 1, function(x) length(unique(x[!is.na(x)])))
  keep    <- which(n_state >= min_states)
  if (!length(keep)) return(NULL)

  m <- m[keep, , drop = FALSE]

  og_ids <- rownames(m)
  out    <- vector("list", length(og_ids) * nrow(tv))
  k      <- 0L

  for (i in seq_along(og_ids)) {
    x_all <- as.numeric(m[i, ])

    for (j in seq_len(nrow(tv))) {
      y_all <- as.numeric(tv[j, genomes])

      keep_i <- !is.na(x_all) & !is.na(y_all)
      x <- x_all[keep_i]
      y <- y_all[keep_i]

      if (length(x) < min_n) next
      if (length(unique(x)) < 2) next

      ct <- suppressWarnings(
        tryCatch(stats::cor.test(x, y, method = "spearman", exact = FALSE),
                 error = function(e) NULL)
      )
      if (is.null(ct)) next

      k <- k + 1L
      out[[k]] <- data.frame(
        Orthogroup = og_ids[i],
        Trait      = tv$ID[j],
        N          = length(x),
        States     = length(unique(x)),
        EffectSize = as.numeric(ct$estimate),
        P          = ct$p.value,
        stringsAsFactors = FALSE
      )
    }
  }

  if (k == 0L) return(NULL)

  res <- do.call(rbind, out[seq_len(k)])

  if (identical(adjust, "BH")) {
    res$P_adj <- stats::p.adjust(res$P, method = "BH")
  } else {
    res$P_adj <- res$P
  }

  res$negLog10P <- -log10(pmax(res$P_adj, .Machine$double.xmin))
  res
}

# ---- 双状态 OG x 表型：Welch t 检验 ---------------------------

two_state_ttest <- function(mat, trait, genomes, min_group = 2, adjust = "BH") {
  genomes <- intersect(genomes, intersect(colnames(mat), names(trait)))
  if (length(genomes) < 3) return(NULL)

  m  <- mat[, genomes, drop = FALSE]
  tv <- trait[, c("ID", genomes), drop = FALSE]

  n_state <- apply(m, 1, function(x) length(unique(x[!is.na(x)])))
  keep    <- which(n_state == 2)
  if (!length(keep)) return(NULL)

  m       <- m[keep, , drop = FALSE]
  og_ids  <- rownames(m)

  out <- list()
  k   <- 0L

  for (i in seq_along(og_ids)) {
    x_all  <- as.numeric(m[i, ])
    states <- sort(unique(x_all[!is.na(x_all)]))
    if (length(states) != 2) next

    s1 <- states[1]; s2 <- states[2]

    for (j in seq_len(nrow(tv))) {
      y_all <- as.numeric(tv[j, genomes])

      keep_i <- !is.na(x_all) & !is.na(y_all)
      x <- x_all[keep_i]
      y <- y_all[keep_i]

      g1 <- y[x == s1]
      g2 <- y[x == s2]

      if (length(g1) < min_group || length(g2) < min_group) next

      tt <- suppressWarnings(tryCatch(stats::t.test(g1, g2, var.equal = FALSE),
                                      error = function(e) NULL))
      if (is.null(tt)) next

      m1 <- mean(g1); m2 <- mean(g2)

      k <- k + 1L
      out[[k]] <- data.frame(
        Orthogroup  = og_ids[i],
        Trait       = tv$ID[j],
        State1      = s1,
        State2      = s2,
        N1          = length(g1),
        N2          = length(g2),
        Mean1       = m1,
        Mean2       = m2,
        SD1         = stats::sd(g1),
        SD2         = stats::sd(g2),
        Difference  = m2 - m1,
        Direction   = if (m2 > m1) "Positive" else "Negative",
        P           = tt$p.value,
        stringsAsFactors = FALSE
      )
    }
  }

  if (!k) return(NULL)

  res <- do.call(rbind, out[seq_len(k)])

  # 按 Trait 分别做 FDR 校正（与原脚本一致）
  res$P_adj <- if (identical(adjust, "BH")) {
    stats::ave(res$P, res$Trait, FUN = function(p) stats::p.adjust(p, method = "BH"))
  } else {
    res$P
  }

  res$negLog10P <- -log10(pmax(res$P_adj, .Machine$double.xmin))
  res
}

# ---- 显著双状态 OG 的箱线图长数据 -----------------------------

two_state_plot_data <- function(res_sig, mat, trait, genomes, max_facet = 48) {
  genomes <- intersect(genomes, intersect(colnames(mat), names(trait)))
  if (is.null(res_sig) || !nrow(res_sig)) return(NULL)

  res_sig <- res_sig[order(res_sig$Trait, res_sig$P_adj), ]
  if (nrow(res_sig) > max_facet) res_sig <- res_sig[seq_len(max_facet), ]

  rows <- lapply(seq_len(nrow(res_sig)), function(i) {
    og <- res_sig$Orthogroup[i]; tr <- res_sig$Trait[i]

    j <- which(trait$ID == tr)
    if (!length(j)) return(NULL)

    cn <- as.numeric(mat[og, genomes])
    tv <- as.numeric(trait[j[1], genomes])

    data.frame(
      Orthogroup = og,
      Trait      = tr,
      Genome     = genomes,
      State      = factor(cn),
      Value      = tv,
      P_adj      = res_sig$P_adj[i],
      stringsAsFactors = FALSE
    )
  })

  pd <- do.call(rbind, rows)
  pd <- pd[!is.na(pd$Value) & !is.na(pd$State), ]
  if (!nrow(pd)) return(NULL)

  pd$Facet <- paste(pd$Trait, pd$Orthogroup, sep = " | ")
  lv <- unique(paste(res_sig$Trait, res_sig$Orthogroup, sep = " | "))
  pd$Facet <- factor(pd$Facet, levels = lv)

  # P 值标注位置
  lab <- aggregate(Value ~ Facet, data = pd, FUN = function(v) {
    c(max = max(v), min = min(v))
  })
  lab$y_max <- lab$Value[, "max"]
  lab$y_min <- lab$Value[, "min"]
  lab$Value <- NULL

  pv <- unique(pd[, c("Facet", "P_adj")])
  lab <- merge(lab, pv, by = "Facet")

  span <- lab$y_max - lab$y_min
  lab$y_position <- lab$y_max + ifelse(span > 0, span * 0.15, pmax(abs(lab$y_max) * 0.15, 0.1))
  lab$Label <- ifelse(lab$P_adj < 0.001, "P < 0.001",
                      paste0("P = ", formatC(lab$P_adj, format = "g", digits = 2)))

  list(data = pd, labels = lab)
}

# ---- 单个 OG 明细 ---------------------------------------------

single_og_table <- function(og, mat, trait, genomes, traits_sel) {
  genomes <- intersect(genomes, intersect(colnames(mat), names(trait)))
  cn <- as.numeric(mat[og, genomes])

  df <- data.frame(Genome = genomes, CopyNumber = cn, stringsAsFactors = FALSE)
  for (tr in traits_sel) {
    df[[tr]] <- as.numeric(trait[trait$ID == tr, genomes])
  }
  df
}
