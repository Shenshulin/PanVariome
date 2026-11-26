## =============================================================================
##  og_family.R  --  参考基因家族锚定的 RBH 同源基因鉴定（本地版）
##
##  与 og_local_rbh() 的区别（别混用）：
##    og_local_rbh()      N 个物种两两比对 → 连通分量 → OG 矩阵，没有参考
##    本文件              1 个参考蛋白集 R × N 个基因组，正向全命中 + 反向最佳命中
##
##  链路（每个基因组独立）：
##    ① 正向：R → G_i              DIAMOND blastp **原始全命中**，只按 E 值收，
##                                 不做「每个 query 只留最佳」→ 一个参考成员可对应多个基因
##    ② 反向 BH：候选 g 子集 → R   只对 ① 命中的基因做 query，按候选基因取唯一最佳参考
##    ③ 判定：r' == r → strict；r' ∈ R → family；反向无命中 → forward_only
##       一行 = 一个 (基因, 参考成员) 关系；**同一基因允许归入多个参考成员**
##
##  为什么正向不再用 DIAMOND_BH（2026-11-08 口径变更）：
##    orthologr::diamond_best() 是 group_by(query_id) 后每组只留 1 行。正向的 query
##    是参考蛋白，于是「每个参考成员最多 1 个被鉴定基因」—— 基因家族的扩增、旁系同源、
##    多拷贝会被系统性砍掉，而且被砍掉的基因连反向验证的机会都没有（候选集来自正向）。
##    实测 ref_familyA × proteome_A：阈值内 15 条显著命中，BH 只留 5 条，A_dual 整个漏掉。
##    正向放宽后由「反向取最佳」承担特异性：用每个候选基因自己的最佳参考蛋白来判定归属，
##    既保留多拷贝，又不引入弱同源的定性错误。
##
##  为什么保留 family 口径：orthologr::diamond_rec() 用 semi_join(query_id, subject_id)
##  精确配对，等价于只认 strict。参考家族内部有多个旁系同源成员时，g 在整个 R 里
##  的最佳命中常常落到另一个成员 r2，于是 r1–g 被丢掉 —— 参考成员越多漏检越严重。
##  因此默认用 family 口径，同时保留 strict 列供写方法学时取用。
##
##  依赖：R/og_local.R（og_local_status / .og_diamond_find / og_fasta_ids）
##  本文件不含任何 Shiny 代码，可被后台 worker 直接 source。
## =============================================================================

## ---- FASTA 读写 --------------------------------------------------------------

#' 读 FASTA 为「ID → 序列」命名字符向量（ID 取 header 第一个空白前的 token）
#' 保持文件顺序；序列内换行会被拼接成一条。
.og_fa_read <- function(path) {
  if (!file.exists(path)) return(stats::setNames(character(0), character(0)))
  ln <- tryCatch(readLines(path, warn = FALSE, encoding = "UTF-8"),
                 error = function(e) character(0))
  if (!length(ln)) return(stats::setNames(character(0), character(0)))
  ln <- sub("\r$", "", ln)
  h <- which(startsWith(ln, ">"))
  if (!length(h)) return(stats::setNames(character(0), character(0)))
  ids <- sub("^>\\s*", "", ln[h])
  ids <- sub("\\s.*$", "", ids)
  ends <- c(h[-1L] - 1L, length(ln))
  seqs <- vapply(seq_along(h), function(k) {
    i1 <- h[k] + 1L; i2 <- ends[k]
    if (i2 < i1) "" else paste(ln[i1:i2], collapse = "")
  }, character(1))
  stats::setNames(seqs, ids)
}

#' 从 FASTA 里抽出指定 ID 的序列，另写一份 FASTA
#' @return list(ok, n_written, n_missing)
og_fasta_subset <- function(path, ids, out_path) {
  ids <- as.character(ids)
  fa <- .og_fa_read(path)
  hit <- intersect(ids, names(fa))
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  if (!length(hit)) {
    writeLines(character(0), out_path, useBytes = TRUE)
    return(list(ok = TRUE, n_written = 0L, n_missing = length(ids)))
  }
  con <- file(out_path, open = "wt")
  on.exit(close(con), add = TRUE)
  for (g in hit) {
    s <- fa[[g]]
    chunks <- if (nchar(s)) vapply(seq.int(1L, nchar(s), by = 60L),
                                   function(i) substr(s, i, i + 59L), character(1)) else ""
    cat(">", g, "\n", paste(chunks, collapse = "\n"), "\n", sep = "", file = con)
  }
  list(ok = TRUE, n_written = length(hit),
       n_missing = length(setdiff(ids, names(fa))))
}

#' 判定一份 FASTA 是不是蛋白（首版只收蛋白，核酸要明确拦下）
#' 依据：A/C/G/T/N/U 占比 > 90% 且几乎不出现其它氨基酸字母 → 判为核酸。
og_fasta_is_protein <- function(path, n_head = 20L) {
  fa <- .og_fa_read(path)
  if (!length(fa)) return(list(ok = TRUE, nucleic = FALSE, checked = 0L))
  s <- paste(toupper(substr(utils::head(unname(fa), n_head), 1L, 2000L)), collapse = "")
  ch <- strsplit(s, "", fixed = TRUE)[[1L]]
  if (!length(ch)) return(list(ok = TRUE, nucleic = FALSE, checked = 0L))
  na <- sum(ch %in% c("A", "C", "G", "T", "N", "U"))
  frac <- na / length(ch)
  ## 蛋白序列里 A/C/G/T/N 也可能占多数，但通常会有 E/D/K/R/F/Y/W/H/M/Q/P/S/L/V/I 等
  aa_extra <- c("E", "D", "K", "R", "F", "Y", "W", "H", "M", "Q", "P",
                "S", "L", "V", "I", "B", "Z", "X")
  extra <- sum(ch %in% aa_extra) / length(ch)
  list(ok = TRUE, nucleic = frac > 0.90 && extra < 0.06,
       checked = length(ch), frac = frac)
}

#' 校验参考基因家族蛋白 FASTA（① 页提交前调用）
#'
#' 首版只收蛋白：DIAMOND_BH 是 blastp，喂核酸会静默给出空结果，所以必须拦下。
#' 这里是纯函数，不碰 Shiny，单测可以直接喂临时文件。
#' @return list(ok, errors, warnings, n_seq, ids, nucleic, path)
og_family_validate_ref <- function(path, label = "参考蛋白文件") {
  if (is.null(path) || !nzchar(as.character(path)) || !file.exists(path)) {
    return(list(ok = FALSE,
                errors = "请先选择参考基因家族的蛋白 FASTA 文件（单选）",
                warnings = character(0), n_seq = 0L,
                ids = character(0), nucleic = FALSE, path = ""))
  }
  path <- as.character(path)
  fa <- .og_fa_read(path)
  ids <- names(fa)
  n <- length(fa)
  if (!n) {
    return(list(ok = FALSE,
                errors = paste0(label, "里没有读到任何以 '>' 开头的序列；请确认是 FASTA 格式"),
                warnings = character(0), n_seq = 0L,
                ids = character(0), nucleic = FALSE, path = path))
  }

  errs <- character(0); warns <- character(0)
  if (anyDuplicated(ids)) {
    dups <- unique(ids[duplicated(ids)])
    errs <- c(errs, paste0(label, "里有重复的序列 ID：",
                           paste(utils::head(dups, 5L), collapse = ", "),
                           if (length(dups) > 5L) " …" else ""))
  }
  blank <- sum(!nzchar(unname(fa)))
  if (blank > 0L)
    warns <- c(warns, sprintf("%s 里有 %d 条空序列，比对时会被忽略。", label, blank))

  prot <- og_fasta_is_protein(path)
  if (isTRUE(prot$nucleic)) {
    errs <- c(errs, paste0(
      label, "看起来是核酸序列（A/C/G/T/N/U 占比 ",
      sprintf("%.0f%%", 100 * (prot$frac %||% 0)),
      "）。本功能只接受预测蛋白 FASTA；请先做基因预测并翻译成蛋白。"))
  }
  if (!length(errs))
    warns <- c(warns, sprintf("%s：%d 条参考蛋白序列，ID 唯一。", label, n))

  list(ok = !length(errs), errors = errs, warnings = warns,
       n_seq = as.integer(n), ids = as.character(ids),
       nucleic = isTRUE(prot$nucleic), path = path)
}

## ---- 正向全命中 / 反向最佳命中 -----------------------------------------------

.og_family_bh_cols <- c("query_id", "subject_id", "perc_identity", "alig_length",
                        "qcov", "qcovhsp", "evalue", "bit_score")

.og_family_empty_bh <- function() {
  as.data.frame(matrix(nrow = 0L, ncol = 0L), stringsAsFactors = FALSE)
}

#' 跑一次单向最佳命中（orthologr DIAMOND_BH）
#'
#' 用 DIAMOND_BH 而不是 DIAMOND_RBH：要拿到完整的证据列，并自己做两级判定。
#' orthologr::diamond() 的 diamond_algorithm 只允许 blastp，所以两端都必须是蛋白 FASTA。
og_family_bh <- function(query_file, subject_file, d, p, log = NULL) {
  path_arg <- if (!is.null(d)) d$dir else NULL
  tb <- orthologr::orthologs(
    query_file      = query_file,
    subject_files   = subject_file,
    seq_type        = "protein",
    ortho_detection = "DIAMOND_BH",
    eval            = p$eval,
    path            = path_arg,
    comp_cores      = as.integer(p$threads),
    max.target.seqs = as.integer(p$max_targets),
    sensitivity_mode = p$sensitivity,
    quiet           = TRUE,
    clean_folders   = TRUE
  )
  if (is.null(tb) || !NROW(tb)) return(.og_family_empty_bh())
  tb <- as.data.frame(tb, stringsAsFactors = FALSE)
  miss <- setdiff(.og_family_bh_cols, names(tb))
  if (length(miss)) stop("DIAMOND 输出缺少列：", paste(miss, collapse = ", "))
  tb[, .og_family_bh_cols, drop = FALSE]
}

#' 跑正向全命中（DIAMOND 原始输出，不做「每 query 只留最佳」的裁剪）
#'
#' 与 og_family_bh() 的区别是关键性的：
#'   og_family_bh()  -> orthologs(DIAMOND_BH) -> diamond_best() 按 query_id 分组取 1 行
#'   og_family_hits()-> diamond()             -> 保留 E 值内的**所有**命中
#' 正向的 query 是参考蛋白；用前者会把「一个参考成员对应多个基因」压成 1 个。
#' DIAMOND 的 eval 参数就是 E 值上限，返回值天然都已满足 E ≤ p$eval。
#'
#' 列名与 BH 表完全一致（21 列里取 .og_family_bh_cols 这 8 列），下游判定不用改。
og_family_hits <- function(query_file, subject_file, d, p, log = NULL) {
  path_arg <- if (!is.null(d)) d$dir else NULL
  tb <- orthologr::diamond(
    query_file       = query_file,
    subject_file     = subject_file,
    seq_type         = "protein",
    diamond_algorithm = "blastp",
    eval             = p$eval,
    path             = path_arg,
    comp_cores       = as.integer(p$threads),
    max.target.seqs  = as.integer(p$max_targets),
    sensitivity_mode = p$sensitivity,
    quiet            = TRUE,
    clean_folders    = TRUE
  )
  if (is.null(tb) || !NROW(tb)) return(.og_family_empty_bh())
  tb <- as.data.frame(tb, stringsAsFactors = FALSE)
  miss <- setdiff(.og_family_bh_cols, names(tb))
  if (length(miss)) stop("DIAMOND 输出缺少列：", paste(miss, collapse = ", "))
  tb[, .og_family_bh_cols, drop = FALSE]
}

## ---- 判定（纯函数，单测直接喂表，不碰 DIAMOND）------------------------------

.og_family_empty_hits <- function() {
  data.frame(
    gene_id = character(0), ref_id = character(0), best_ref_id = character(0),
    rbh_class = character(0), in_set = logical(0),
    pident = numeric(0), evalue = numeric(0), bitscore = numeric(0),
    qcov = numeric(0), qcovhsp = numeric(0), alig_length = integer(0),
    n_ref_hits = integer(0), stringsAsFactors = FALSE)
}

#' 由「正向全命中表 + 反向最佳命中表」判定同源基因
#'
#' @param fwd 正向 BH 表（query_id = 参考蛋白，subject_id = 基因组基因）
#' @param rev 反向 BH 表（query_id = 基因组基因，subject_id = 参考蛋白）
#' @param ref_ids 参考蛋白 ID 全集
#' @param min_identity 附加过滤：最小 identity(%)。默认 0 = 不启用。
#' @param min_qcov 附加过滤：最小 query HSP coverage(%)。默认 0 = 不启用。
#' @param rbh_mode "family"（strict + family 计入命中集，默认）或 "strict"
#' @param many_to_many 是否允许同一基因归入多个参考成员。默认 TRUE（2026-11-08 口径）。
#'        FALSE 时退回旧行为：每个基因只保留证据最优的一条 (基因, 参考成员) 关系。
#'
#' 正向由调用方传入**全命中表**（不是 BH 表），特异性由反向唯一最佳命中保证。
#' 返回 data.frame，一行 = 一个 (基因, 参考成员) 关系；
#' attr(n_filtered) 记录被附加阈值挡掉的正向命中数。
og_family_classify <- function(fwd, rev, ref_ids,
                               min_identity = 0, min_qcov = 0,
                               rbh_mode = "family", many_to_many = TRUE) {
  empty <- .og_family_empty_hits()
  if (is.null(fwd) || !NROW(fwd)) {
    attr(empty, "n_filtered") <- 0L
    return(empty)
  }
  f <- as.data.frame(fwd, stringsAsFactors = FALSE)

  ## 附加阈值：默认 0/0 即不启用（正向只按 DIAMOND 的 E 值收）。
  ## 用户显式填了才过滤，被挡掉的行不进任何结果表。
  id <- suppressWarnings(as.numeric(f$perc_identity))
  cv <- suppressWarnings(as.numeric(f$qcovhsp))
  keep <- !is.na(id) & !is.na(cv) & id >= min_identity & cv >= min_qcov
  n_filtered <- sum(!keep)
  f <- f[keep, , drop = FALSE]
  if (!NROW(f)) {
    attr(empty, "n_filtered") <- as.integer(n_filtered)
    return(empty)
  }

  ## 反向查表：gene_id → 最佳参考蛋白 r'
  r <- if (!is.null(rev) && NROW(rev)) as.data.frame(rev, stringsAsFactors = FALSE) else NULL
  rev_map <- if (!is.null(r)) {
    m <- stats::setNames(as.character(r$subject_id), as.character(r$query_id))
    m[!duplicated(names(m))]
  } else character(0)
  best <- unname(rev_map[as.character(f$subject_id)])
  best[is.na(best)] <- ""

  strict <- best == as.character(f$query_id)
  inref  <- best %in% as.character(ref_ids)
  cls    <- ifelse(strict, "strict", ifelse(inref, "family", "forward_only"))
  in_set <- if (identical(rbh_mode, "strict")) strict else (strict | inref)

  cnt <- table(as.character(f$subject_id))
  n_ref <- unname(as.integer(cnt[as.character(f$subject_id)]))
  n_ref[is.na(n_ref)] <- 1L

  out <- data.frame(
    gene_id      = as.character(f$subject_id),
    ref_id       = as.character(f$query_id),
    best_ref_id  = best,
    rbh_class    = cls,
    in_set       = as.logical(in_set),
    pident       = round(as.numeric(f$perc_identity), 2),
    evalue       = as.numeric(f$evalue),
    bitscore     = round(as.numeric(f$bit_score), 1),
    qcov         = round(as.numeric(f$qcov), 1),
    qcovhsp      = round(as.numeric(f$qcovhsp), 1),
    alig_length  = as.integer(f$alig_length),
    n_ref_hits   = n_ref,
    stringsAsFactors = FALSE)

  ## 排序 + 去重：
  ##   · 始终对 (gene_id, ref_id) 去重 —— 同一基因相对同一参考成员只算一次，
  ##     防止 DIAMOND 对同一对报多个 HSP 时把 matrix.tsv 计数虚增；
  ##   · many_to_many = TRUE（默认）：保留全部 (基因, 参考成员) 关系，
  ##     一个基因可以同时落在多个参考成员列里（用户 2026-11-08 选定口径）；
  ##   · many_to_many = FALSE：退回旧行为，按「计入命中集 → 等级 → bit score」
  ##     只保留每个基因最优的一条关系。
  rank <- match(out$rbh_class, c("strict", "family", "forward_only"))
  ord <- order(-as.integer(out$in_set), rank, -out$bitscore)
  out <- out[ord, , drop = FALSE]
  out <- out[!duplicated(out[, c("gene_id", "ref_id"), drop = FALSE]), , drop = FALSE]
  if (!isTRUE(many_to_many)) {
    out <- out[!duplicated(out$gene_id), , drop = FALSE]
    out <- out[order(out$gene_id), , drop = FALSE]
  } else {
    out <- out[order(out$gene_id, out$ref_id), , drop = FALSE]
  }
  rownames(out) <- NULL
  attr(out, "n_filtered") <- as.integer(n_filtered)
  out
}

## ---- 写出产物 ----------------------------------------------------------------

.og_fa_safe <- function(x) {
  s <- gsub("[^A-Za-z0-9._-]", "_", as.character(x))
  if (!nzchar(s)) "genome" else s
}

.og_family_wr <- function(x, path) {
  utils::write.table(x, path, sep = "\t", quote = FALSE,
                     row.names = FALSE, na = "", fileEncoding = "UTF-8")
}

#' 把命中表汇总成「每个基因组一行」
#'
#' 多对多口径下 hits.tsv 一行是 (基因, 参考成员) 关系，因此：
#'   n_hit  = 计入命中集的**唯一基因数**（界面一直按「命中基因数」解读，语义不变）
#'   n_pair = 计入命中集的**关系数**（≥ n_hit）
#' n_strict / n_family / n_forward_only 是关系数，不是基因数。
og_family_summary <- function(hits, genomes, per) {
  n <- length(genomes)
  out <- data.frame(
    genome = as.character(genomes),
    n_gene_total = integer(n), n_forward_bh = integer(n), n_reverse_bh = integer(n),
    n_filtered = integer(n), n_hit = integer(n), n_pair = integer(n),
    n_strict = integer(n),
    n_family = integer(n), n_forward_only = integer(n),
    best_bitscore = numeric(n), family_present = logical(n),
    seconds = numeric(n), ok = logical(n), error = character(n),
    stringsAsFactors = FALSE)
  for (i in seq_len(n)) {
    h <- if (!is.null(hits) && NROW(hits)) hits[hits$genome == genomes[i], , drop = FALSE] else NULL
    hs <- if (!is.null(h) && NROW(h)) h[h$in_set, , drop = FALSE] else NULL
    out$n_gene_total[i]   <- as.integer(per[[i]]$n_gene_total %||% 0L)
    out$n_forward_bh[i]   <- as.integer(per[[i]]$n_forward_bh %||% 0L)
    out$n_reverse_bh[i]   <- as.integer(per[[i]]$n_reverse_bh %||% 0L)
    out$n_filtered[i]     <- as.integer(per[[i]]$n_filtered %||% 0L)
    out$n_hit[i]          <- if (!is.null(hs) && NROW(hs))
      length(unique(as.character(hs$gene_id))) else 0L
    out$n_pair[i]         <- if (!is.null(hs)) NROW(hs) else 0L
    out$n_strict[i]       <- if (!is.null(h)) sum(h$rbh_class == "strict" & h$in_set) else 0L
    out$n_family[i]       <- if (!is.null(h)) sum(h$rbh_class == "family" & h$in_set) else 0L
    out$n_forward_only[i] <- if (!is.null(h)) sum(h$rbh_class == "forward_only") else 0L
    out$best_bitscore[i]  <- if (!is.null(hs) && NROW(hs)) max(hs$bitscore) else 0
    out$family_present[i] <- out$n_hit[i] > 0L
    out$seconds[i]        <- as.numeric(per[[i]]$seconds %||% 0)
    out$ok[i]             <- isTRUE(per[[i]]$ok)
    out$error[i]          <- as.character(per[[i]]$error %||% "")
  }
  out
}

#' 基因组 × 参考蛋白 的命中数矩阵（只统计 in_set 的命中）
og_family_matrix <- function(hits, genomes, ref_ids) {
  m <- matrix(0L, nrow = length(genomes), ncol = length(ref_ids),
              dimnames = list(as.character(genomes), as.character(ref_ids)))
  if (!is.null(hits) && NROW(hits)) {
    h <- hits[hits$in_set, , drop = FALSE]
    for (k in seq_len(NROW(h))) {
      gi <- match(h$genome[k], genomes)
      ri <- match(h$ref_id[k], ref_ids)
      if (!is.na(gi) && !is.na(ri)) m[gi, ri] <- m[gi, ri] + 1L
    }
  }
  out <- data.frame(genome = as.character(genomes), stringsAsFactors = FALSE,
                    check.names = FALSE)
  ## 参考蛋白 ID 万一叫 "genome" 会覆盖第一列，做一次去重
  cn <- make.unique(c("genome", as.character(ref_ids)))[-1L]
  for (j in seq_along(ref_ids)) out[[cn[j]]] <- m[, j]
  out
}

.og_family_methods <- function(p, st, ref_n) {
  c(
    "同源基因鉴定方法（可直接用于论文 Methods）",
    "",
    sprintf("参考基因家族：%d 条已知蛋白序列（multi-FASTA）。", ref_n),
    "每个输入基因组提供一份预测蛋白 FASTA（.faa / .pep），以 header 第一个字段为基因 ID。",
    sprintf("工具：orthologr %s 调用 DIAMOND2 %s（blastp）。",
            st$orthologr %||% "?", st$diamond_version %||% "?"),
    "",
    "流程：对每个基因组 G 独立执行「正向全命中 + 反向唯一最佳命中」两步。",
    sprintf("  正向：参考蛋白集 R 为 query，G 的全蛋白集为 subject（E ≤ %s，max-target-seqs = %d，sensitivity = %s）。",
            p$eval, as.integer(p$max_targets), p$sensitivity),
    "         保留 DIAMOND 报告的全部显著命中，不按 query 只取最佳；",
    "         因此一个参考成员可以对应 G 里任意多个基因（旁系同源、基因家族扩增、多拷贝）。",
    "  反向：仅以正向命中的候选基因为 query、R 为 subject，用 DIAMOND_BH 按候选基因取唯一最佳参考蛋白 r'。",
    "        「最佳」沿用 orthologr::filter_best_hits：e-value 最小；并列时比对长度最大；仍并列取第一条。",
    "  特异性由反向唯一最佳命中保证：正向宽松只扩大候选集，不会放宽最终的归属判定。",
    "  附加过滤：identity / query HSP coverage 下限默认 0（不启用），由用户按需设置。",
    sprintf("  本次设置：identity ≥ %s，query HSP coverage ≥ %s（0%% = 不启用）。",
            sprintf("%.0f%%", p$min_identity), sprintf("%.0f%%", p$min_qcov)),
    "",
    "判定（一行 = 一个「基因 × 参考成员」关系）：",
    "  strict      ：反向最佳命中恰好是同一个参考蛋白（标准 reciprocal best hit, RBH）。",
    "  family      ：反向最佳命中落在参考家族内任一成员（允许家族内旁系同源互换）。",
    "  forward_only：反向没有显著命中，仅列作人工复核，不计入同源基因集。",
    sprintf("  本次计入命中集的口径：%s",
            if (identical(p$rbh_mode, "strict")) "strict（仅标准 RBH）" else
              "family（strict + family，默认）"),
    "  注意：参考家族含多个旁系同源成员时，标准 RBH 会因「最佳命中落在另一成员」而漏检，",
    "        故默认采用家族级口径，并保留 strict 列供需要保守判定者使用。",
    "",
    "关系口径：允许同一基因归入多个参考成员（多对多）。仅对重复的 (基因, 参考成员) 对去重。",
    "  同一基因相对其反向最佳参考是 strict，相对家族内其它成员是 family，二者可同时出现在 hits.tsv。",
    "  因此 hits.tsv 行数 ≥ 唯一基因数；summary.tsv 的 n_hit 是唯一基因数、n_pair 是关系数；",
    "  matrix.tsv 各列可能重叠，各列之和 ≥ 该基因组实际鉴定出的基因数。",
    "输出：hits.tsv（逐关系证据）、summary.tsv（每基因组汇总）、matrix.tsv（参考成员 × 基因组计数）、",
    "      forward_only.tsv（单向命中）、hits/<genome>.faa 与 hits_all.faa（命中序列，按基因去重）、run_report.json。",
    "",
    "局限：输入必须是预测蛋白集；未做基因预测、未做多序列比对或系统树；",
    "      qcov / qcovhsp 是正向比对（参考蛋白为 query）的覆盖度。",
    "      正向放宽会纳入更多弱同源命中；需要保守集合时请改用「仅标准 RBH（strict）」判定口径，",
    "      或对 hits.tsv 按 identity / bit score 二次筛选后再进入下游分析。"
  )
}

#' 一次性写出 Results_family/ 下的全部产物
og_family_write <- function(hits, summary, mat, forward_only, per,
                            p, params_extra, ref_ids, st, report, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(out_dir, "hits"), recursive = TRUE, showWarnings = FALSE)

  .og_family_wr(hits,         file.path(out_dir, "hits.tsv"))
  .og_family_wr(summary,      file.path(out_dir, "summary.tsv"))
  .og_family_wr(mat,          file.path(out_dir, "matrix.tsv"))
  .og_family_wr(forward_only, file.path(out_dir, "forward_only.tsv"))

  ## 合并 FASTA：header 加基因组前缀，便于追溯来源
  all_lines <- character(0)
  for (i in seq_along(per)) {
    f <- per[[i]]$fasta
    if (is.null(f) || !file.exists(f)) next
    ln <- tryCatch(readLines(f, warn = FALSE, encoding = "UTF-8"),
                   error = function(e) character(0))
    if (!length(ln)) next
    gn <- as.character(per[[i]]$genome %||% "")
    hdr <- startsWith(ln, ">")
    ln[hdr] <- paste0(">", gn, "|", sub("^>", "", ln[hdr]))
    all_lines <- c(all_lines, ln)
  }
  writeLines(all_lines, file.path(out_dir, "hits_all.faa"), useBytes = TRUE)

  if (requireNamespace("jsonlite", quietly = TRUE)) {
    jsonlite::write_json(report, file.path(out_dir, "run_report.json"),
                         auto_unbox = TRUE, pretty = TRUE)
  }
  writeLines(.og_family_methods(p, st, length(ref_ids)),
             file.path(out_dir, "METHODS.txt"), useBytes = TRUE)
  invisible(out_dir)
}

## ---- 一站式计算 --------------------------------------------------------------

.og_family_params <- function(params) {
  ## 2026-11-08 口径：正向只按 E ≤ 1E-5 收全命中，identity / qcov 降级为
  ## 可选附加过滤（默认 0 = 不启用）；允许一个基因归入多个参考成员。
  p <- list(eval = "1E-5", threads = 2L, min_identity = 0, min_qcov = 0,
            max_targets = 10000, sensitivity = "fast", rbh_mode = "family",
            many_to_many = TRUE)
  if (length(params)) for (nm in intersect(names(params), names(p))) p[[nm]] <- params[[nm]]
  p$threads <- as.integer(p$threads)
  p$max_targets <- as.integer(p$max_targets)
  p$min_identity <- as.numeric(p$min_identity)
  p$min_qcov <- as.numeric(p$min_qcov)
  p$many_to_many <- isTRUE(as.logical(p$many_to_many))
  if (!p$rbh_mode %in% c("family", "strict")) p$rbh_mode <- "family"
  p
}

#' 参考家族检索的一站式计算（worker 调用）
#'
#' @param ref_path 参考蛋白 multi-FASTA
#' @param genome_paths 各基因组蛋白 FASTA（长度 N，可为 1）
#' @param genomes 基因组名（与 genome_paths 等长）
#' @param out_dir 结果目录
#' @return list(ok, results_dir, report, error, cancelled)
og_family_compute <- function(ref_path, genome_paths, genomes, out_dir,
                              params = list(), log = NULL, progress = NULL,
                              cancel = NULL) {
  st <- og_local_status()
  if (!isTRUE(st$ok)) return(list(ok = FALSE, error = st$error))
  d <- .og_diamond_find()
  p <- .og_family_params(params)
  say <- function(...) if (is.function(log)) log(paste0(...))

  genome_paths <- as.character(genome_paths)
  genomes <- as.character(genomes)
  N <- length(genome_paths)
  if (N < 1L) return(list(ok = FALSE, error = "至少需要 1 个基因组 FASTA"))
  if (length(genomes) != N) genomes <- sprintf("G%03d", seq_len(N))

  ## 把所有输入复制成 ASCII 安全文件名：orthologr 会把文件名拼进 DIAMOND 命令行，
  ## 中文/空格路径在 Windows 上容易出问题。
  work <- file.path(out_dir, "_work")
  inp <- file.path(work, "input")
  dir.create(inp, recursive = TRUE, showWarnings = FALSE)
  ref_work <- file.path(inp, "ref.faa")
  if (!file.copy(ref_path, ref_work, overwrite = TRUE))
    return(list(ok = FALSE, error = "参考文件无法复制到工作目录"))
  g_work <- file.path(inp, sprintf("g%03d.faa", seq_len(N)))
  ok <- vapply(seq_len(N), function(i)
    file.copy(genome_paths[i], g_work[i], overwrite = TRUE), logical(1))
  if (any(!ok))
    return(list(ok = FALSE, error = paste0("这些基因组文件无法复制：",
                                           paste(basename(genome_paths[!ok]), collapse = ", "))))

  ref_fa <- .og_fa_read(ref_work)
  ref_ids <- names(ref_fa)
  if (!length(ref_ids))
    return(list(ok = FALSE, error = "参考蛋白文件里没有读到任何序列"))
  if (anyDuplicated(ref_ids))
    return(list(ok = FALSE, error = "参考蛋白文件里有重复的序列 ID"))

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(out_dir, "hits"), recursive = TRUE, showWarnings = FALSE)

  acc <- vector("list", N)
  per <- vector("list", N)
  errs <- character(0)
  total_hits <- NULL

  for (i in seq_len(N)) {
    if (is.function(cancel) && isTRUE(cancel()))
      return(list(ok = FALSE, cancelled = TRUE, error = "已取消"))
    gn <- genomes[i]
    if (is.function(progress))
      progress((i - 1L) / N, N, gn, sprintf("第 %d/%d 个基因组", i, N))
    say(sprintf("[%d/%d] %s", i, N, gn))
    t0 <- Sys.time()
    n_gene <- length(og_fasta_ids(g_work[i]))

    ## ① 正向全命中：R → G（不按 query 取最佳，一个参考成员可对应多个基因）
    fwd <- tryCatch(og_family_hits(ref_work, g_work[i], d, p, log),
                    error = function(e) e)
    if (inherits(fwd, "error")) {
      msg <- conditionMessage(fwd)
      errs <- c(errs, stats::setNames(msg, gn))
      say(paste0("  失败（正向）：", msg))
      per[[i]] <- list(genome = gn, ok = FALSE, error = msg,
                       n_gene_total = n_gene, n_forward_bh = 0L,
                       n_reverse_bh = 0L, n_filtered = 0L, seconds = 0,
                       fasta = NULL)
      next
    }

    ## ② 候选子集（全命中里的所有基因）→ ③ 反向 BH：按候选基因取唯一最佳参考蛋白
    cand_ids <- if (NROW(fwd)) unique(as.character(fwd$subject_id)) else character(0)
    cand_fa <- file.path(work, sprintf("cand_%03d.faa", i))
    rev <- .og_family_empty_bh()
    if (length(cand_ids)) {
      sub <- og_fasta_subset(g_work[i], cand_ids, cand_fa)
      if (isTRUE(sub$ok) && sub$n_written > 0L) {
        rv <- tryCatch(og_family_bh(cand_fa, ref_work, d, p, log),
                       error = function(e) e)
        if (inherits(rv, "error")) {
          ## 反向失败不整体判失败：仍产出正向结果，但全部标为 forward_only
          say(paste0("  反向比对失败（该基因组结果仅含正向命中）：", conditionMessage(rv)))
        } else rev <- rv
      }
      unlink(cand_fa)
    }

    ## ④ 判定（默认多对多；附加阈值过滤数从属性里取）
    cls <- og_family_classify(fwd, rev, ref_ids,
                              p$min_identity, p$min_qcov, p$rbh_mode,
                              p$many_to_many)
    n_filtered <- attr(cls, "n_filtered")
    h <- cls
    if (NROW(h)) {
      h <- cbind(data.frame(genome = rep(gn, NROW(h)), stringsAsFactors = FALSE),
                 h, stringsAsFactors = FALSE)
    } else {
      h <- cbind(data.frame(genome = character(0), stringsAsFactors = FALSE), h)
    }
    acc[[i]] <- h

    ## ⑤ 抽出命中序列
    hit_ids <- if (NROW(h)) h$gene_id[h$in_set] else character(0)
    fa_out <- file.path(out_dir, "hits",
                        sprintf("%03d_%s.faa", i, .og_fa_safe(gn)))
    og_fasta_subset(g_work[i], hit_ids, fa_out)

    per[[i]] <- list(
      genome = gn, ok = TRUE, error = "",
      n_gene_total = n_gene,
      ## 列名沿用旧版 n_forward_bh，但新口径下记的是「正向全命中数」（见 METHODS.txt）
      n_forward_bh = NROW(fwd),
      n_reverse_bh = NROW(rev),
      n_filtered = as.integer(n_filtered),
      seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")),
      fasta = fa_out)
    say(sprintf("  正向 %d 条全命中 / 反向 %d 条最佳命中 → %d 个基因、%d 条关系（strict %d / family %d / 单向 %d）",
                NROW(fwd), NROW(rev),
                length(unique(as.character(h$gene_id[h$in_set]))), sum(h$in_set),
                sum(h$rbh_class == "strict" & h$in_set),
                sum(h$rbh_class == "family" & h$in_set),
                sum(h$rbh_class == "forward_only")))
  }

  ## 全部失败必须报错，不能「成功」产出一份空表
  n_ok <- sum(!vapply(acc, is.null, logical(1)))
  if (n_ok == 0L && length(errs) >= N) {
    return(list(ok = FALSE, cancelled = FALSE,
                error = paste0("全部 ", N, " 个基因组比对都失败了：", errs[[1L]])))
  }

  hits <- do.call(rbind, acc[!vapply(acc, is.null, logical(1))])
  if (is.null(hits)) hits <- cbind(
    data.frame(genome = character(0), stringsAsFactors = FALSE),
    .og_family_empty_hits())
  rownames(hits) <- NULL
  summary <- og_family_summary(hits, genomes, per)
  mat <- og_family_matrix(hits, genomes, ref_ids)
  forward_only <- if (NROW(hits)) hits[hits$rbh_class == "forward_only", , drop = FALSE] else hits[0, ]

  report <- list(
    engine = "orthologr",
    engine_version = st$orthologr,
    diamond_version = st$diamond_version,
    mode = "family",
    method = "DIAMOND all-hits forward (E-value only) + reverse best-hit, anchored RBH",
    params = p,
    n_genomes = N,
    genomes = as.list(genomes),
    n_ref = length(ref_ids),
    ref_ids = as.list(ref_ids),
    per_genome = per,
    ## n_hit_total 一直是「命中基因数」，多对多下必须按基因去重；
    ## n_pair_total 另记 (基因, 参考成员) 关系数。
    n_hit_total = length(unique(as.character(hits$gene_id[hits$in_set]))),
    n_pair_total = sum(hits$in_set),
    n_strict_total = sum(hits$rbh_class == "strict" & hits$in_set),
    n_family_total = sum(hits$rbh_class == "family" & hits$in_set),
    n_forward_only_total = sum(hits$rbh_class == "forward_only"),
    results_dir = out_dir,
    errors = as.list(errs),
    warnings = if (length(errs)) as.list(sprintf(
      "%d/%d 个基因组比对失败，结果只包含成功的部分", length(errs), N)) else list()
  )

  og_family_write(hits, summary, mat, forward_only, per, p, params,
                  ref_ids, st, report, out_dir)
  if (is.function(progress)) progress(1, N, "完成", "")
  list(ok = TRUE, results_dir = out_dir, report = report)
}

## ---- 给 UI 读结果 -----------------------------------------------------------

#' 读取 Results_family/ 的产物（Shiny 主进程用）
og_family_read_results <- function(job_dir) {
  d <- file.path(job_dir, "Results_family")
  if (!dir.exists(d)) return(NULL)
  rd <- function(f) {
    p <- file.path(d, f)
    if (!file.exists(p)) return(NULL)
    tryCatch(data.table::fread(p, sep = "\t", data.table = FALSE,
                               check.names = FALSE, encoding = "UTF-8",
                               showProgress = FALSE),
             error = function(e) NULL)
  }
  list(dir = d,
       hits = rd("hits.tsv"),
       summary = rd("summary.tsv"),
       matrix = rd("matrix.tsv"),
       forward_only = rd("forward_only.tsv"),
       fasta_all = file.path(d, "hits_all.faa"),
       methods = if (file.exists(file.path(d, "METHODS.txt")))
         paste(readLines(file.path(d, "METHODS.txt"), warn = FALSE,
                         encoding = "UTF-8"), collapse = "\n") else "")
}
