# ============================================================
#  ① 同源鉴定 → ② 泛基因组数据 的桥
# ------------------------------------------------------------
#  ① 的两条鉴定路线（参考家族检索 R×N、HMMER profile）产出的是
#  「这个家族在哪些基因组里有成员」。形状上可以整理成 ② 需要的
#  Orthogroup × 基因组 拷贝数矩阵，于是 ③–⑧ 能直接分析它。
#
#  **语义边界（必须守住）**
#    这份矩阵的行是「参考家族成员」或「profile 模型」，**不是** OrthoFinder 的
#    直系同源群（OG）。因此：
#      · 返回结构都带 source / note，② 页要把来源显示出来；
#      · 不写 Total 列、不落成 Orthogroups.GeneCount.tsv，避免被当成外部结果；
#      · 在这份数据上，③ 的 Core/Pan 表示「该家族内部成员层面的分布」，
#        不能拿去声称全基因组的 Core/Pan 比例。
#
#  返回结构与 load_gene_count() 对齐：list(ok, mat, genomes, raw, file,
#  source, note, ...)，可直接赋给 rv$gc，再走 derive_og_matrix()。
# ============================================================

## 来源标签：界面、提示、导出说明统一用这一套文案
.PG_BRIDGE_SRC <- c(
  family = "① 参考基因家族检索（R×N）",
  hmmer  = "① HMMER 基因家族鉴定"
)

.PG_BRIDGE_EVIDENCE <- c("high_confidence", "partial_domain")

## 矩阵 → 统一的返回结构（两条路共用，保证下游只认一种形状）
.pg_bridge_pack <- function(m, source, note, detail = list()) {
  m <- as.matrix(m)
  if (!nrow(m) || !ncol(m)) {
    return(list(ok = FALSE, error = "整理后是空矩阵：这个家族在任何基因组里都没有成员"))
  }
  if (anyDuplicated(rownames(m))) {
    return(list(ok = FALSE, error = "矩阵行名有重复，无法作为 Orthogroup 列"))
  }
  if (anyDuplicated(colnames(m))) {
    return(list(ok = FALSE, error = "矩阵列名有重复的基因组，无法作为列"))
  }
  m[is.na(m)] <- 0
  storage.mode(m) <- "integer"

  raw <- data.frame(Orthogroup = rownames(m), m,
                    check.names = FALSE, stringsAsFactors = FALSE)

  c(list(
    ok      = TRUE,
    mat     = m,
    genomes = colnames(m),
    raw     = raw,
    file    = unname(.PG_BRIDGE_SRC[[source]] %||% source),
    source  = source,
    note    = note,
    n_rows  = nrow(m),
    n_cols  = ncol(m)
  ), detail)
}

#' 参考家族检索结果 → ② 的矩阵
#'
#' ① 的 matrix.tsv 是 **基因组 × 参考成员**，值 = 该成员在该基因组里
#' **计入命中集**（strict + family，不含 forward_only）的基因数。
#' 转置后即 Orthogroup × 基因组。
#'
#' 2026-11-08 口径：① 的正向取 E 值内全命中，且允许同一基因归入多个参考成员，
#' 因此各列可能重叠（同一个基因在多个参考成员列里各计一次），各列之和 ≥ 实际基因数。
#' 参考成员序列彼此高度相似时各列会趋于相同，此时 ③ 的 Core/Pan 只反映家族整体分布。
#'
#' @param family_res og_family_read_results() 的返回值
#' @return 统一结构；失败时 ok = FALSE 且带 error
pg_bridge_family <- function(family_res) {
  if (is.null(family_res) || is.null(family_res$matrix) || !NROW(family_res$matrix)) {
    return(list(ok = FALSE, error = "没有可用的家族检索结果（matrix.tsv 为空或不存在）"))
  }
  d <- family_res$matrix
  if (ncol(d) < 2L) {
    return(list(ok = FALSE, error = "家族检索矩阵里只有基因组列，没有参考成员"))
  }

  id_col <- names(d)[1L]
  g      <- as.character(d[[id_col]])
  ref    <- setdiff(names(d), id_col)
  if (!length(ref)) {
    return(list(ok = FALSE, error = "家族检索矩阵里没有参考成员列"))
  }

  m <- t(as.matrix(d[, ref, drop = FALSE]))
  m <- matrix(suppressWarnings(as.numeric(m)),
              nrow = length(ref), ncol = length(g),
              dimnames = list(as.character(ref), g))

  note <- sprintf(paste0(
    "来自 %s：%d 个参考成员 × %d 个基因组。",
    "值是「该参考成员在该基因组里计入命中集的基因数」（strict + family，不含 forward_only）。",
    "① 允许同一基因归入多个参考成员，各列可能重叠，列之和可大于实际基因数；",
    "参考成员序列相近时各列会趋于相同。"),
    .PG_BRIDGE_SRC[["family"]], length(ref), length(g))

  .pg_bridge_pack(m, "family", note,
                  list(ref_ids = as.character(ref)))
}

#' HMMER 结果目录 → ② 的矩阵
#'
#' 读 all_hits.csv，按 (model_name, species) 计数得到 **模型 × 物种** 矩阵。
#' 默认只计入 high_confidence 与 partial_domain：low_confidence 的定义就是
#' 「没达到设定的 E 值 / coverage / bit score 要求，仅列作人工复核」，
#' 把它算进拷贝数会让家族规模无端变大。
#'
#' @param results_dir HMMER 任务的 results 目录（含 all_hits.csv）
#' @param evidence    纳入计数的证据等级
pg_bridge_hmmer <- function(results_dir,
                            evidence = .PG_BRIDGE_EVIDENCE) {
  if (is.null(results_dir) || !nzchar(results_dir) || !dir.exists(results_dir)) {
    return(list(ok = FALSE, error = "没有可用的 HMMER 结果目录"))
  }
  res <- tryCatch(hm_read_results(results_dir), error = function(e) e)
  if (inherits(res, "error")) {
    return(list(ok = FALSE, error = paste0("读取 HMMER 结果失败：", conditionMessage(res))))
  }
  if (!isTRUE(res$ok)) {
    return(list(ok = FALSE, error = res$error %||% "HMMER 结果读取失败"))
  }

  h <- res$all_hits
  if (is.null(h) || !NROW(h)) {
    return(list(ok = FALSE, error = "本次 HMMER 运行没有任何命中"))
  }
  need <- c("species", "model_name", "evidence_level")
  miss <- setdiff(need, names(h))
  if (length(miss)) {
    return(list(ok = FALSE, error = paste0("结果缺少列：", paste(miss, collapse = ", "))))
  }

  keep <- h[as.character(h$evidence_level) %in% evidence, , drop = FALSE]
  if (!NROW(keep)) {
    return(list(ok = FALSE, error = sprintf(
      "没有任何 %s 级的命中；可在 ① 页放宽阈值后重跑，或改用低置信度结果",
      paste(evidence, collapse = " / "))))
  }

  sp <- unique(as.character(h$species))
  md <- unique(as.character(h$model_name))
  m  <- matrix(0L, nrow = length(md), ncol = length(sp),
               dimnames = list(md, sp))
  for (i in seq_len(NROW(keep))) {
    a <- match(as.character(keep$model_name[i]), md)
    b <- match(as.character(keep$species[i]), sp)
    if (!is.na(a) && !is.na(b)) m[a, b] <- m[a, b] + 1L
  }

  n_low  <- sum(as.character(h$evidence_level) == "low_confidence")
  n_high <- sum(as.character(h$evidence_level) == "high_confidence")
  n_part <- sum(as.character(h$evidence_level) == "partial_domain")

  note <- sprintf(paste0(
    "来自 %s：%d 个模型 × %d 个物种。值是「该模型在该物种里达阈值的候选数」；",
    "计入 high_confidence %d 条 + partial_domain %d 条，low_confidence %d 条未计入。"),
    .PG_BRIDGE_SRC[["hmmer"]], length(md), length(sp), n_high, n_part, n_low)

  .pg_bridge_pack(m, "hmmer", note,
                  list(n_high = n_high, n_partial = n_part, n_low = n_low,
                       evidence = evidence))
}

#' 两个来源各自是否可载入（给 ② 页的按钮状态用）
#'
#' @param family_last rv$family_last
#' @param hmmer_last  rv$hmmer_last
pg_bridge_status <- function(family_last = NULL, hmmer_last = NULL) {
  f <- if (is.null(family_last)) {
    list(available = FALSE, label = "暂无结果", detail = "先去 ① 页跑一次参考家族检索")
  } else {
    d <- family_last$matrix
    n_ref <- if (is.null(d) || !NCOL(d)) 0L else max(0L, ncol(d) - 1L)
    n_gen <- if (is.null(d) || !NROW(d)) 0L else nrow(d)
    list(available = n_ref > 0L && n_gen > 0L,
         label = sprintf("%d 个参考成员 × %d 个基因组", n_ref, n_gen),
         detail = family_last$at %||% "")
  }

  g <- if (is.null(hmmer_last)) {
    list(available = FALSE, label = "暂无结果", detail = "先去 ① 页跑一次 HMMER 基因家族鉴定")
  } else {
    list(available = isTRUE(hmmer_last$n_models > 0L),
         label = sprintf("%d 个模型 × %d 个物种", hmmer_last$n_models %||% 0L,
                         hmmer_last$n_species %||% 0L),
         detail = hmmer_last$at %||% "")
  }

  list(family = f, hmmer = g)
}
