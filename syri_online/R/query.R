## =============================================================================
##  query.R  --  gene_browser 的查询层（读 SQLite 索引）
##
##  依赖：DBI / RSQLite / data.table，以及 syri_io.R（SYRI_CLASS_LEVELS 等）。
## =============================================================================

## 区域类别（用于基因查询的图②，按优先级从高到低）
GB_REGION_LEVELS <- c("CDS", "5' UTR", "3' UTR", "Intron", "Flank")
GB_REGION_COLORS <- c(
  "CDS"    = "#1F618D",
  "5' UTR" = "#5499C7",
  "3' UTR" = "#85C1E9",
  "Intron" = "#A9CCE3",
  "Flank"  = "#BDC3C7")

## 打开库（readonly 查询用）
gb_open_db <- function(db_path) {
  DBI::dbConnect(RSQLite::SQLite(), db_path)
}

## ---- 长度向量（Mode A 密度曲线秒开用） --------------------------------------
## 索引时把每个样本的「类型 -> 整数长度向量」存成了 RDS，这里按路径惰性加载并缓存
.gb_len_cache <- new.env(parent = emptyenv())
gb_load_lengths <- function(rds_path) {
  if (is.null(rds_path) || !file.exists(rds_path)) return(NULL)
  if (exists(rds_path, envir = .gb_len_cache, inherits = FALSE)) {
    return(get(rds_path, envir = .gb_len_cache))
  }
  x <- readRDS(rds_path)
  assign(rds_path, x, envir = .gb_len_cache)
  x
}

## ---- 结构变异/比对块/未比对区 明细（Mode A 秒开用） ---------------------------
gb_detail <- function(con, sample, classes = c("SR", "AL", "NOTAL")) {
  q <- DBI::dbGetQuery(con,
    "SELECT ChrA, StartA, EndA, ChrB, StartB, EndB, ID, Parent, Type, DupType
     FROM sv_detail WHERE sample = ?",
    params = list(as.character(sample)))
  dt <- data.table::as.data.table(q)
  if (nrow(dt)) {
    dt[, Class := syri_class(Type)]
    dt <- dt[Class %in% classes]
    dt[, Span := as.numeric(EndA) - as.numeric(StartA) + 1]
    data.table::setcolorder(dt, c("Class", "Type", "ChrA", "StartA", "EndA",
                                  "Span", "ChrB", "StartB", "EndB",
                                  "ID", "Parent", "DupType"))
  }
  dt
}

## 元信息 -> 具名 list
gb_meta <- function(con) {
  m <- DBI::dbReadTable(con, "meta")
  stats::setNames(as.list(m$value), m$key)
}

## ---- 过滤条件拼接 -------------------------------------------------------------
## 返回 list(where = SQL 片段, params = 参数列表)；始终要求 chr 非空
.gb_filter_where <- function(types = NULL, len_min = NULL, len_max = NULL) {
  conds <- "chr IS NOT NULL"
  params <- list()
  if (length(types)) {
    conds <- paste0(conds, " AND type IN (", paste(rep("?", length(types)), collapse = ","), ")")
    params <- c(params, as.list(as.character(types)))
  }
  if (!is.null(len_min) && is.finite(len_min)) {
    conds <- paste0(conds, " AND len >= ?"); params <- c(params, list(as.numeric(len_min)))
  }
  if (!is.null(len_max) && is.finite(len_max)) {
    conds <- paste0(conds, " AND len <= ?"); params <- c(params, list(as.numeric(len_max)))
  }
  list(where = conds, params = params)
}

## 是否真的在过滤。
## 「勾选了全部类型」等于「没过滤类型」——否则默认全选会误触发几十万行的全表扫描。
## 这里的「全部」取 GB_ALL_TYPES（在线版 = 本版本实际收录的五类；本地版 = 全 20 类），
## 而不是 SYRI_TYPE_DISPLAY_ORDER，否则在线版默认五类会被当成「过滤中」而绕开预聚合表。
## 长度方面：len_min <= 1 且无上限也不算过滤。
gb_filter_active <- function(types, len_min, len_max) {
  has_len <- (!is.null(len_min) && is.finite(len_min) && len_min > 1) ||
             (!is.null(len_max) && is.finite(len_max))
  has_type <- !is.null(types) && length(types) > 0L &&
              !setequal(as.character(types), GB_ALL_TYPES)
  has_len || has_type
}

## 看板数据（支持类型 + 长度过滤）
##   无过滤时直接读预计算聚合表（快）；有过滤时从 sv 表现查（用 len 索引）
gb_dashboard <- function(con, types = NULL, len_min = NULL, len_max = NULL) {
  meta <- gb_meta(con)
  ## 新库把 SNP 排除在分析范围外（meta$drop_snp = "1"）。过滤分支是从 sv 表现算的，
  ## 必须带上同一个排除条件，否则「勾了过滤器」会凭空多出几千万条 SNP。
  drop_snp <- !is.null(meta$drop_snp) && identical(as.character(meta$drop_snp), "1")
  if (!gb_filter_active(types, len_min, len_max)) {
    return(list(
      meta     = meta,
      sample   = data.table::as.data.table(DBI::dbReadTable(con, "agg_sample")),
      type_chr = data.table::as.data.table(DBI::dbReadTable(con, "agg_sample_type_chr")),
      type_len = data.table::as.data.table(DBI::dbReadTable(con, "agg_sample_type_len")),
      slen     = data.table::as.data.table(DBI::dbReadTable(con, "agg_sample_len")),
      filtered = FALSE))
  }
  w <- .gb_filter_where(types, len_min, len_max)
  if (drop_snp) w$where <- paste0(w$where, " AND type <> 'SNP'")
  dt <- data.table::as.data.table(DBI::dbGetQuery(con, paste0(
    "SELECT sample, class, type, chr, len FROM sv WHERE ", w$where),
    params = w$params))
  if (!nrow(dt)) {
    return(list(meta = meta, sample = NULL, type_chr = NULL,
                type_len = NULL, slen = NULL, filtered = TRUE))
  }
  sample   <- dt[, .(n_total = .N,
                     n_SR = sum(class == "SR"), n_AL = sum(class == "AL"),
                     n_ShV = sum(class == "ShV"), n_NOTAL = sum(class == "NOTAL")),
                 by = sample]
  type_chr <- dt[, .(n = .N), by = .(sample, class, type, chr)]
  ld <- dt[type != "SNP" & !is.na(len) & len > 0]
  slen <- if (nrow(ld)) {
    ld[, .(n = .N, p0 = min(len), p10 = as.numeric(stats::quantile(len, 0.10)),
           p25 = as.numeric(stats::quantile(len, 0.25)),
           p50 = as.numeric(stats::median(len)),
           p75 = as.numeric(stats::quantile(len, 0.75)),
           p90 = as.numeric(stats::quantile(len, 0.90)),
           p100 = max(len)), by = sample]
  } else NULL
  list(meta = gb_meta(con), sample = sample, type_chr = type_chr,
       type_len = NULL, slen = slen, filtered = TRUE)
}

## ---- 共享 SV ------------------------------------------------------------------
## 共享分布直方图：每个 n_samples 有多少条不同 SV
gb_sharing_hist <- function(con) {
  data.table::as.data.table(DBI::dbReadTable(con, "sharing_hist"))
}

## 共享 SV 列表（n_samples >= min_samples，可加类型/长度过滤），最多返回 limit 条
gb_shared_sv <- function(con, min_samples = 2L, types = NULL,
                         len_min = NULL, len_max = NULL, limit = 1000L) {
  conds <- paste0("n_samples >= ", as.integer(min_samples))
  params <- list()
  if (length(types)) {
    conds <- paste0(conds, " AND type IN (", paste(rep("?", length(types)), collapse = ","), ")")
    params <- c(params, as.list(as.character(types)))
  }
  if (!is.null(len_min) && is.finite(len_min)) {
    conds <- paste0(conds, " AND len >= ?"); params <- c(params, list(as.numeric(len_min)))
  }
  if (!is.null(len_max) && is.finite(len_max)) {
    conds <- paste0(conds, " AND len <= ?"); params <- c(params, list(as.numeric(len_max)))
  }
  sql <- paste0(
    "SELECT chr, start, end, type, len, n_samples FROM sv_shared WHERE ", conds,
    " ORDER BY n_samples DESC, chr, start LIMIT ", as.integer(limit))
  ## 没有过滤参数时不能传空 params（RSQLite 会报「Query does not require parameters」）
  res <- if (length(params)) DBI::dbGetQuery(con, sql, params = params)
         else DBI::dbGetQuery(con, sql)
  data.table::as.data.table(res)
}

## ---- 基因定位与信息 ------------------------------------------------------------
## 按基因 ID 精确定位一个基因；找不到返回 NULL
gb_gene_lookup <- function(con, gene_id) {
  q <- DBI::dbGetQuery(con,
    "SELECT gene, chr, start, end, strand FROM gene WHERE gene = ?",
    params = list(as.character(gene_id)))
  if (!nrow(q)) return(NULL)
  data.table::as.data.table(q)
}

## 基因信息 + 特征段数（信息卡用）
gb_gene_info <- function(con, gene_id) {
  gene <- gb_gene_lookup(con, gene_id)
  if (is.null(gene)) return(NULL)
  count_in <- function(tbl) {
    DBI::dbGetQuery(con, sprintf(
      "SELECT COUNT(*) n FROM %s WHERE chr = ? AND start >= ? AND end <= ?", tbl),
      params = list(gene$chr, gene$start, gene$end))$n
  }
  gene[, length := end - start + 1L]
  gene[, n_cds  := count_in("cds")]
  gene[, n_utr5 := count_in("utr5")]
  gene[, n_utr3 := count_in("utr3")]
  gene[]
}

## 按片段模糊搜基因 ID（用于自动补全），返回最靠前的 n 个。
## 基因 ID 是纯字母数字（形如 Bnascaffold0020G0000100ZS），LIKE 无需转义。
gb_gene_search <- function(con, prefix, n = 20L) {
  q <- DBI::dbGetQuery(con,
    "SELECT gene FROM gene WHERE gene LIKE ? ORDER BY gene LIMIT ?",
    params = list(paste0(prefix, "%"), as.integer(n)))
  q$gene
}

## ----------------------------------------------------------------------------
##  基因查询主函数
##   gene_id  : 目标基因 ID
##   flank    : 侧翼窗口（bp），查询区间 = [start - flank, end + flank]
##   types    : 纳入的 SV 类型（NULL = 全部）
##   len_min / len_max : 长度过滤（NULL = 不限）
##
##  返回 list(ok, gene, hits, summary, region_summary, message)
##   hits 额外带一列 n_samples：这条 SV 在多少个样本里出现（共享标注）
## ----------------------------------------------------------------------------
gb_gene_query <- function(con, gene_id, flank = 2000L, types = NULL,
                          len_min = NULL, len_max = NULL) {
  gene <- gb_gene_info(con, gene_id)
  if (is.null(gene)) {
    return(list(ok = FALSE, gene = NULL, hits = NULL, summary = NULL,
                region_summary = NULL, message = paste0("Gene not found: ", gene_id)))
  }
  flank <- as.integer(flank)
  if (is.na(flank) || flank < 0L) flank <- 0L

  win_start <- gene$start - flank
  win_end   <- gene$end   + flank

  sql <- paste0(
    "SELECT sample, chr, start, end, type, class, len, id FROM sv ",
    "WHERE chr = ? AND start <= ? AND end >= ?")
  params <- list(gene$chr, win_end, win_start)
  if (length(types)) {
    sql <- paste0(sql, " AND type IN (", paste(rep("?", length(types)), collapse = ","), ")")
    params <- c(params, as.list(as.character(types)))
  }
  if (!is.null(len_min) && is.finite(len_min)) {
    sql <- paste0(sql, " AND len >= ?"); params <- c(params, list(as.numeric(len_min)))
  }
  if (!is.null(len_max) && is.finite(len_max)) {
    sql <- paste0(sql, " AND len <= ?"); params <- c(params, list(as.numeric(len_max)))
  }
  hits <- data.table::as.data.table(DBI::dbGetQuery(con, sql, params = params))
  if (!nrow(hits)) {
    return(list(ok = TRUE, gene = gene, hits = NULL, summary = NULL,
                region_summary = NULL, message = "No SVs hit in this window"))
  }

  ## 共享标注：位置+长度+类型一致 -> 在多少个样本里出现
  hits[, n_samples := uniqueN(sample), by = .(chr, start, end, type, len)]

  ## 区域判定：CDS > 5'UTR > 3'UTR > 内含子 > 侧翼
  cds  <- data.table::as.data.table(DBI::dbGetQuery(con,
    "SELECT chr, start, end FROM cds  WHERE chr = ? AND start >= ? AND end <= ?",
    params = list(gene$chr, gene$start, gene$end)))
  utr5 <- data.table::as.data.table(DBI::dbGetQuery(con,
    "SELECT chr, start, end FROM utr5 WHERE chr = ? AND start >= ? AND end <= ?",
    params = list(gene$chr, gene$start, gene$end)))
  utr3 <- data.table::as.data.table(DBI::dbGetQuery(con,
    "SELECT chr, start, end FROM utr3 WHERE chr = ? AND start >= ? AND end <= ?",
    params = list(gene$chr, gene$start, gene$end)))

  region <- rep("Flank", nrow(hits))
  in_body <- which(hits$chr == gene$chr & hits$start <= gene$end & hits$end >= gene$start)
  region[in_body] <- "Intron"
  assign_region <- function(feat, label) {
    idx <- .gb_overlap_idx(hits, feat)
    if (length(idx)) region[idx] <<- label
  }
  assign_region(utr3, "3' UTR")
  assign_region(utr5, "5' UTR")
  assign_region(cds,  "CDS")

  hits[, region := factor(region, levels = GB_REGION_LEVELS)]

  summary <- hits[, .(n = .N), keyby = .(sample, type)][order(sample, -n)]
  region_summary <- hits[, .(n = .N), keyby = region][order(-n)]

  list(ok = TRUE, gene = gene, hits = hits[], summary = summary[],
       region_summary = region_summary[], message = "")
}

## ----------------------------------------------------------------------------
##  多基因查询：一次查多个基因，合并结果。
##   gene_ids : 基因 ID 向量（已去重、去空）
##   返回 list(ok, genes, hits, summary, region_summary, not_found,
##              n_genes, n_found, message)
##   hits / summary / region_summary 都额外带一列 Gene 区分来源基因
## ----------------------------------------------------------------------------
gb_gene_query_multi <- function(con, gene_ids, flank = 2000L, types = NULL,
                                len_min = NULL, len_max = NULL) {
  ids <- unique(trimws(as.character(gene_ids)))
  ids <- ids[nzchar(ids)]
  if (!length(ids)) {
    return(list(ok = FALSE, genes = NULL, hits = NULL, summary = NULL,
                region_summary = NULL, not_found = character(0),
                n_genes = 0L, n_found = 0L, message = "Please enter at least one gene ID."))
  }
  hits_l <- list(); genes_l <- list(); not_found <- character(0)
  for (gid in ids) {
    r <- gb_gene_query(con, gid, flank, types, len_min, len_max)
    if (!isTRUE(r$ok) || is.null(r$gene)) { not_found <- c(not_found, gid); next }
    genes_l[[length(genes_l) + 1L]] <- r$gene
    if (!is.null(r$hits) && nrow(r$hits)) {
      h <- data.table::copy(r$hits); h[, Gene := gid]
      hits_l[[length(hits_l) + 1L]] <- h
    }
  }
  genes <- if (length(genes_l)) data.table::rbindlist(genes_l, fill = TRUE) else NULL
  if (!length(hits_l)) {
    msg <- if (!length(genes_l)) "None of these genes were found."
           else "No SVs hit in the windows of the genes that were found."
    return(list(ok = length(genes_l) > 0L, genes = genes, hits = NULL,
                summary = NULL, region_summary = NULL, not_found = not_found,
                n_genes = length(ids), n_found = length(genes_l), message = msg))
  }
  hits <- data.table::rbindlist(hits_l, fill = TRUE)
  data.table::setcolorder(hits, c("Gene", setdiff(names(hits), "Gene")))
  summary <- hits[, .(n = .N), keyby = .(Gene, sample, type)][order(Gene, sample, -n)]
  region_summary <- hits[, .(n = .N), keyby = .(Gene, region)][order(Gene, -n)]
  list(ok = TRUE, genes = genes, hits = hits[], summary = summary[],
       region_summary = region_summary[], not_found = not_found,
       n_genes = length(ids), n_found = length(genes_l), message = "")
}

## ----------------------------------------------------------------------------
##  SV 存在/缺失矩阵：把基因窗口内各样本的 SV 按容差合并成「同一条 SV」，
##  得到 簇 × 样本 的 0/1 矩阵（长表）。
##
##   合并判据（单链聚类 / 并查集）：
##     同一基因、同一染色体、同一类型，且
##     |起点差| ≤ pos_tol、|终点差| ≤ pos_tol、|长度差| ≤ len_tol
##     三者同时满足 → 视为同一条 SV。
##
##  返回 list(mat, svs)：
##     mat : Gene / cl / sample / sv_ord / label（只含「存在」的条目）
##     svs : Gene / chr / cl / start / end / type / sv_ord / label（每个簇一行）
## ----------------------------------------------------------------------------
gb_sv_presence_matrix <- function(hits, pos_tol = 100L, len_tol = 100L, all_samples = NULL) {
  if (is.null(hits) || !nrow(hits)) return(NULL)
  pos_tol <- max(0L, as.integer(pos_tol)); len_tol <- max(0L, as.integer(len_tol))

  d <- data.table::copy(hits)
  data.table::setorderv(d, c("Gene", "chr", "type", "start"))
  n <- nrow(d)
  parent <- seq_len(n); rank <- integer(n)
  find <- function(x) {
    while (parent[x] != x) { parent[x] <- parent[parent[x]]; x <- parent[x] }
    x
  }
  union <- function(a, b) {
    ra <- find(a); rb <- find(b)
    if (ra == rb) return(invisible(NULL))
    if (rank[ra] < rank[rb]) { parent[ra] <<- rb }
    else if (rank[ra] > rank[rb]) { parent[rb] <<- ra }
    else { parent[rb] <<- ra; rank[ra] <<- rank[ra] + 1L }
    invisible(NULL)
  }
  for (i in seq_len(n)) {
    j <- i + 1L
    while (j <= n &&
           d$Gene[j] == d$Gene[i] && d$chr[j] == d$chr[i] && d$type[j] == d$type[i] &&
           d$start[j] - d$start[i] <= pos_tol) {
      if (abs(d$end[j] - d$end[i]) <= pos_tol &&
          abs(d$len[j] - d$len[i]) <= len_tol) union(i, j)
      j <- j + 1L
    }
  }
  d[, cl := vapply(seq_len(n), find, integer(1))]

  ## 每个簇的代表坐标（中位数）+ 类型
  reps <- d[, .(start = as.integer(stats::median(start)),
                end   = as.integer(stats::median(end)),
                type  = type[1L]), by = .(Gene, chr, cl)]
  data.table::setorder(reps, Gene, chr, start, end, type)
  reps[, sv_ord := seq_len(.N), by = Gene]
  reps[, label := sprintf("%s %s\u2013%s", type,
                          format(start, big.mark = ",", trim = TRUE),
                          format(end,   big.mark = ",", trim = TRUE))]

  mat <- unique(d[, .(Gene, cl, sample)])
  mat <- merge(mat, reps[, .(Gene, cl, sv_ord, label)], by = c("Gene", "cl"))
  if (is.null(all_samples)) all_samples <- sort(unique(mat$sample))
  list(mat = mat, svs = reps, n_sv = nrow(reps), all_samples = all_samples)
}

## ----------------------------------------------------------------------------
##  INS / DEL 跨基因组示意图（Mode A 基因查询页）
##
##  与 gb_gene_query 的三点区别：
##    1. 固定只看 INS + DEL，只吃本卡片自己的「最小长度」，不受左侧类型/长度勾选影响
##       （否则左侧把长度设成 >=100bp 时，这张图会被清空）
##    2. 额外返回基因特征段（CDS / 5'UTR / 3'UTR），用于画基因模型
##    3. 样本维度补全：窗口内没有任何事件的样本也保留一行（图里是空泳道）
## ----------------------------------------------------------------------------

## 取一个基因的特征段，返回 data.table(start, end, kind, Gene)
gb_gene_segments <- function(con, gene) {
  if (is.null(gene) || !nrow(gene)) return(NULL)
  g <- gene[1L]
  one <- function(tbl, kind) {
    d <- data.table::as.data.table(DBI::dbGetQuery(con, sprintf(
      "SELECT start, end FROM %s WHERE chr = ? AND start >= ? AND end <= ? ORDER BY start", tbl),
      params = list(g$chr, g$start, g$end)))
    if (!nrow(d)) return(NULL)
    d[, kind := kind]
    d
  }
  out <- data.table::rbindlist(list(
    one("cds",  "CDS"),
    one("utr5", "5' UTR"),
    one("utr3", "3' UTR")), use.names = TRUE, fill = TRUE)
  if (is.null(out) || !nrow(out)) return(NULL)
  out[, Gene := as.character(g$gene)]
  out[]
}

## 窗口内 INS/DEL 事件 + 基因模型数据
##   genes       : gb_gene_info()/gb_gene_lookup() 返回的 data.table（可多行）
##   flank       : 侧翼窗口（bp）
##   len_min     : 最小长度（bp），0 = 不限
##   all_samples : 样本全集（用于补齐空泳道），NULL 则从事件里推断
## 返回 list(events, window, segments, all_samples)
gb_gene_insdel <- function(con, genes, flank = 2000L, len_min = 0, all_samples = NULL) {
  if (is.null(genes) || !nrow(genes)) return(NULL)
  flank <- as.integer(flank)
  if (is.na(flank) || flank < 0L) flank <- 0L
  len_min <- as.numeric(len_min)
  if (!is.finite(len_min) || len_min < 0) len_min <- 0

  win <- data.table::as.data.table(genes)[, .(
    Gene       = as.character(gene),
    chr        = as.character(chr),
    gene_start = as.integer(start),
    gene_end   = as.integer(end),
    strand     = strand)]
  win[, `:=`(win_start = gene_start - flank, win_end = gene_end + flank)]

  ev_l <- list(); seg_l <- list(); n_all_l <- list()
  for (i in seq_len(nrow(win))) {
    w <- win[i]
    d <- data.table::as.data.table(DBI::dbGetQuery(con, paste0(
      "SELECT sample, type, start, end, len FROM sv ",
      "WHERE chr = ? AND start <= ? AND end >= ? ",
      "AND type IN ('INS','DEL') AND len >= ?"),
      params = list(w$chr, w$win_end, w$win_start, len_min)))

    seg <- gb_gene_segments(con, genes[i])
    if (is.null(seg)) {
      seg <- data.table::data.table(start = integer(0), end = integer(0),
                                    kind = character(0), Gene = character(0))
    }
    seg_l[[length(seg_l) + 1L]] <- seg
    if (!nrow(d)) {
      ## 阈值把窗口清空了：再数一次「不限长度」的条数，好让空状态能解释
      ## "这里有小 indel，只是没到阈值"，而不是让人以为查询坏了
      if (len_min > 0) {
        n_all_l[[length(n_all_l) + 1L]] <- tryCatch(
          as.numeric(DBI::dbGetQuery(con, paste0(
            "SELECT COUNT(*) AS n FROM sv ",
            "WHERE chr = ? AND start <= ? AND end >= ? AND type IN ('INS','DEL')"),
            params = list(w$chr, w$win_end, w$win_start))$n),
          error = function(e) NA_real_)
      }
      next
    }

    d[, `:=`(Gene = w$Gene, chr = w$chr)]
    d[, region := "Flank"]
    d[start <= w$gene_end & end >= w$gene_start, region := "Intron"]
    if (nrow(seg)) {
      ## 优先级从低到高：3'UTR -> 5'UTR -> CDS（后写的覆盖前面的）
      apply_region <- function(label) {
        f <- seg[kind == label, .(chr = w$chr, start = start, end = end)]
        if (!nrow(f)) return(invisible(NULL))
        idx <- .gb_overlap_idx(d[, .(chr, start, end)], f)
        if (length(idx)) d[idx, region := label]
        invisible(NULL)
      }
      apply_region("3' UTR"); apply_region("5' UTR"); apply_region("CDS")
    }
    ## 同一基因/样本/位置/长度/类型/区域的重复记录合并成一条，n_rec 记原始条数
    ## （SYRI 输出里偶有完全重复的行，图上会叠成同一个点，重复绘制没有意义）
    d <- d[, .(n_rec = .N),
           by = .(Gene, chr, sample, type, start, end, len, region)]
    ev_l[[length(ev_l) + 1L]] <- d
  }

  ev  <- if (length(ev_l))  data.table::rbindlist(ev_l,  use.names = TRUE, fill = TRUE) else NULL
  seg <- if (length(seg_l)) data.table::rbindlist(seg_l, use.names = TRUE, fill = TRUE) else NULL
  ## 窗口内 INS/DEL 的「不限长度」总数；只在当前阈值把结果清空时才算，用于空状态提示
  n_all <- if (length(n_all_l)) sum(unlist(n_all_l), na.rm = TRUE) else 0

  smp <- all_samples
  if (is.null(smp) || !length(smp)) {
    smp <- if (is.null(ev)) character(0) else sort(unique(as.character(ev$sample)))
  }
  list(events = ev, window = win[], segments = seg,
       all_samples = as.character(smp), n_all = n_all)
}

## ============================================================================
##  基因结构跨基因组对比（方案 A：ZS11 外显子经 AL 块仿射投影到各材料坐标）
##
##  为什么需要投影：syri_out/ 里只有 Bna_ZS11.gff3 一份注释，另外 15 个材料
##  没有基因模型。但 sv_detail 的每个比对块（SYNAL / INVAL / TRANSAL /
##  INVTRAL / DUPAL / INVDPAL）都同时带着 ref 侧 (ChrA,StartA,EndA) 与
##  query 侧 (ChrB,StartB,EndB) 两套坐标，且 100% 完整。
##  于是可以把 ZS11 的外显子边界按块内线性关系映射到每个材料的坐标系：
##
##      q(p) = StartB + (p - StartA) * (EndB - StartB) / (EndA - StartA)
##
##  方向自带：INV 类的块 StartB > EndB，斜率因此为负，映射结果是「反向」的，
##  梯形会自然交叉——这正是倒位该有的画法，不需要额外判方向。
##
##  已知代价（方案 A 的固有近似，图注里必须写明）：
##    · 一个块内部如果还套着小 indel，外显子边界会有几十 bp 的偏差；
##    · NOTAL 区间没有 query 侧坐标，只能表达为「该段在对方基因组里不共线」。
## ============================================================================

## 取基因的外显子（CDS / UTR 片段按 ≤5 bp 间隔合并成外显子）
## 返回 data.table(Gene, exon_id, start, end, len, kind)
gb_gene_exons <- function(con, gene) {
  seg <- gb_gene_segments(con, gene)
  if (is.null(seg) || !nrow(seg)) return(NULL)
  seg <- data.table::as.data.table(seg)
  data.table::setorder(seg, start, end)

  ## 重叠或首尾相接（UTR 紧贴 CDS）的片段属于同一个外显子
  seg[, cmax := cummax(end)]
  seg[, gap := start - data.table::shift(cmax)]
  seg[1L, gap := NA_integer_]
  seg[, grp := cumsum(!is.na(gap) & gap > 5L) + 1L]

  ex <- seg[, .(start = min(start), end = max(end),
                cds_bp = sum((end - start + 1L)[kind == "CDS"]),
                n5 = sum(kind == "5' UTR"), n3 = sum(kind == "3' UTR")), by = grp]
  data.table::setorder(ex, start)
  ex[, kind := data.table::fifelse(cds_bp > 0L, "CDS",
                          data.table::fifelse(n5 >= n3, "5' UTR", "3' UTR"))]
  ex[, exon_id := seq_len(.N)]
  ex[, len := as.integer(end - start + 1L)]
  ex[, Gene := as.character(gene$gene[1L])]
  ex[, .(Gene, exon_id, start = as.integer(start), end = as.integer(end),
         len, kind)]
}

## 区间并集与 [lo, hi] 的交集长度（统计「有多少 bp 是共线的」）
.gb_union_len <- function(s, e, lo, hi) {
  if (!length(s)) return(0)
  s <- pmax(as.numeric(s), lo); e <- pmin(as.numeric(e), hi)
  ok <- is.finite(s) & is.finite(e) & e > s
  if (!any(ok)) return(0)
  s <- s[ok]; e <- e[ok]
  o <- order(s); s <- s[o]; e <- e[o]
  cur_s <- s[1L]; cur_e <- e[1L]; tot <- 0
  for (i in seq_along(s)[-1L]) {
    if (s[i] <= cur_e) {
      if (e[i] > cur_e) cur_e <- e[i]
    } else {
      tot <- tot + (cur_e - cur_s); cur_s <- s[i]; cur_e <- e[i]
    }
  }
  tot + (cur_e - cur_s)
}

## 把 ref 坐标 p 映射到 query 坐标；落在比对块外返回 NA
.gb_map_q <- function(p, al) {
  q <- rep(NA_real_, length(p))
  if (!length(p) || is.null(al) || !nrow(al)) return(q)
  for (i in seq_len(nrow(al))) {
    b <- al[i]
    idx <- which(is.na(q) & p >= b$StartA & p <= b$EndA)
    if (length(idx)) q[idx] <- b$StartB + (p[idx] - b$StartA) * b$slope
  }
  q
}

## 材料在基因体上「对不上」时，说清楚是哪一种对不上：
##   NOTAL        —— 该段在对方基因组里没有比对上的位置
##   INVDP / INV… —— 该段落在结构重排区里，没有可用的比对块
##   no record    —— SYRI 在该区间根本没有记录（通常是两头都缺数据）
.gb_absent_reason <- function(b, gs, ge, al_types, BLK_TYPES = NULL) {
  if (is.null(b) || !nrow(b)) return("no record")
  b <- b[EndA > gs & StartA < ge]
  if (!nrow(b)) return("no record")
  nt <- .gb_union_len(b$StartA[b$Type == "NOTAL"], b$EndA[b$Type == "NOTAL"], gs, ge)
  sr <- sort(unique(as.character(b$Type[!b$Type %in% c("NOTAL", al_types)])))
  if (nt > 0 && length(sr)) return(paste0("NOTAL + ", paste(sr, collapse = "/")))
  if (nt > 0) return("NOTAL")
  if (length(sr)) return(paste(sr, collapse = "/"))
  "no aligned block"
}

## 主函数：单个基因的结构对比数据
##   gene   : gb_gene_info()/gb_gene_lookup() 返回的单行 data.table
##   flank  : 侧翼（bp），只影响画布左右留白与块检索范围
##   samples: 需要出数据的样本；NULL = 库里出现过的全部（供 auto 选样）
## 返回 list(window, exons, pieces, absent, stats, gene)
gb_gene_structure <- function(con, gene, flank = 2000L, samples = NULL) {
  if (is.null(gene) || !nrow(gene)) return(NULL)
  g <- data.table::as.data.table(gene)[1L]
  flank <- as.integer(flank); if (is.na(flank) || flank < 0L) flank <- 0L

  win <- data.table::data.table(
    Gene = as.character(g$gene), chr = as.character(g$chr),
    gene_start = as.integer(g$start), gene_end = as.integer(g$end),
    strand = as.character(g$strand))
  win[, `:=`(win_start = max(0L, gene_start - flank), win_end = gene_end + flank)]
  glen <- as.numeric(win$gene_end - win$gene_start + 1L)

  exons <- gb_gene_exons(con, g)
  if (is.null(exons)) {
    return(list(window = win, exons = NULL, pieces = NULL, absent = NULL,
                stats = NULL, gene = as.character(g$gene)))
  }

  ## 一次取回窗口内全部比对块 / NOTAL / 结构重排块
  ## （不按样本拆查询，省掉 15 次往返；INS/DEL/SNP 这些小变异一律不要）
  blk <- data.table::as.data.table(DBI::dbGetQuery(con, paste0(
    "SELECT sample, Type, ChrB, StartA, EndA, StartB, EndB FROM sv_detail ",
    "WHERE ChrA = ? AND StartA <= ? AND EndA >= ? ",
    "AND Type IN ('SYNAL','INVAL','TRANSAL','INVTRAL','DUPAL','INVDPAL',",
    "'NOTAL','SYN','INV','TRANS','INVTR','DUP','INVDP','HDR')"),
    params = list(win$chr, win$win_end, win$win_start)))
  blk <- unique(blk)
  if (!nrow(blk)) {
    return(list(window = win, exons = exons, pieces = NULL, absent = NULL,
                stats = NULL, gene = as.character(g$gene)))
  }

  blk[, has_b := !is.na(ChrB) & nzchar(ifelse(is.na(ChrB), "", ChrB)) &
                !is.na(StartB) & !is.na(EndB)]
  ## 只有 AL（alignment block）类带 query 侧坐标；NOTAL 与 SR 类都没有对应关系
  AL_TYPES <- c("SYNAL", "INVAL", "TRANSAL", "INVTRAL", "DUPAL", "INVDPAL")
  al <- blk[has_b == TRUE & Type %in% AL_TYPES]
  if (nrow(al)) al[, slope := (EndB - StartB) / pmax(EndA - StartA, 1)]

  smp <- if (is.null(samples) || !length(samples)) sort(unique(as.character(blk$sample)))
         else as.character(samples)
  smp <- intersect(smp, unique(as.character(blk$sample)))

  pc_l <- list(); ab_l <- list(); st_l <- list()
  for (s in smp) {
    a <- al[sample == s]
    b <- blk[sample == s]

    ## ---- 主坐标染色体：基因体上覆盖最多的那条 ----
    ## 易位块（TRANSAL 等）落到的 ChrB 与主染色体不同，坐标不可比，
    ## 不能拿去当 x 轴位置，否则整张图的横轴会被撑到几百万 bp。
    if (nrow(a)) {
      a[, ov := pmax(0, pmin(EndA, win$gene_end) - pmax(StartA, win$gene_start))]
      a[, has_start := StartA <= win$gene_start & EndA >= win$gene_start]
      o <- order(-a$ov, -as.integer(a$has_start))
      prim <- as.character(a$ChrB[o[1L]])
      a_prim <- a[ChrB == prim]
    } else {
      prim <- NA_character_; a_prim <- a[0]
    }

    ## ---- 该材料在基因体上有多少 bp 是共线的（并集，避免多块重复计算） ----
    cov <- if (nrow(a)) .gb_union_len(a$StartA, a$EndA, win$gene_start, win$gene_end)
           else 0
    cov_pct <- 100 * cov / glen

    ## ---- 锚点：ref 基因起点在 query 里的位置（对不齐时退化为最小 q） ----
    anc <- if (nrow(a_prim)) .gb_map_q(c(win$gene_start, win$gene_end), a_prim)
           else c(NA_real_, NA_real_)
    ## ---- 外显子 × 块 -> 投影片段（可能被切成多段） ----
    n_before <- length(pc_l)
    for (k in seq_len(nrow(exons))) {
      e <- exons[k]
      hit <- a[StartA <= e$end & EndA >= e$start]
      if (!nrow(hit)) next
      for (j in seq_len(nrow(hit))) {
        h <- hit[j]
        ps <- max(e$start, h$StartA); pe <- min(e$end, h$EndA)
        if (pe < ps) next
        qa <- h$StartB + (ps - h$StartA) * h$slope
        qb <- h$StartB + (pe - h$StartA) * h$slope
        pc_l[[length(pc_l) + 1L]] <- data.table::data.table(
          sample = s, exon_id = e$exon_id, ref_start = as.integer(ps),
          ref_end = as.integer(pe),
          q_start = as.integer(round(min(qa, qb))),
          q_end = as.integer(round(max(qa, qb))),
          block = as.character(h$Type), chrB = as.character(h$ChrB),
          reversed = isTRUE(qa > qb),
          on_primary = identical(as.character(h$ChrB), prim))
      }
    }
    has_pc <- length(pc_l) > n_before
    new_pc <- if (has_pc) data.table::rbindlist(pc_l[(n_before + 1L):length(pc_l)])
              else NULL

    ## ---- 一个片段都没有的外显子：在对方基因组里不共线 ----
    got <- if (!is.null(new_pc)) unique(new_pc$exon_id) else integer(0)
    miss <- setdiff(exons$exon_id, got)
    if (length(miss)) {
      ab_l[[length(ab_l) + 1L]] <- data.table::data.table(sample = s, exon_id = miss)
    }

    ## ---- 锚点兜底 + query 侧跨度（只用主染色体上的片段） ----
    pc_p <- if (!is.null(new_pc)) new_pc[on_primary == TRUE] else NULL
    if (any(is.na(anc)) && !is.null(pc_p) && nrow(pc_p)) {
      anc[1L] <- min(pc_p$q_start); anc[2L] <- max(pc_p$q_end)
    }
    span_q <- if (!is.null(pc_p) && nrow(pc_p))
      as.numeric(max(pc_p$q_end) - min(pc_p$q_start)) else NA_real_

    st_l[[length(st_l) + 1L]] <- data.table::data.table(
      sample = s,
      primary_chr = prim,
      anchor = as.numeric(anc[1L]),
      span_ref = glen,
      span_qry = span_q,
      cov_pct = cov_pct,
      chrB = paste(sort(unique(stats::na.omit(as.character(b$ChrB)))), collapse = ","),
      blocks = paste(sort(unique(as.character(b$Type))), collapse = "/"),
      n_block = nrow(b),
      reason = .gb_absent_reason(b, win$gene_start, win$gene_end, AL_TYPES),
      status = if (!nrow(a) || cov_pct <= 0) "absent"
               else if (cov_pct < 98) "partial" else "ok")
  }

  pieces <- if (length(pc_l)) data.table::rbindlist(pc_l) else NULL
  absent <- if (length(ab_l)) data.table::rbindlist(ab_l) else NULL
  stats  <- if (length(st_l))  data.table::rbindlist(st_l)  else NULL
  if (!is.null(stats)) data.table::setorder(stats, sample)

  list(window = win, exons = exons, pieces = pieces, absent = absent,
       stats = stats, gene = as.character(g$gene))
}

## 返回 hits 里与 feat 区间有重叠的行号
.gb_overlap_idx <- function(hits, feat) {
  if (is.null(feat) || !nrow(feat) || !nrow(hits)) return(integer(0))
  x <- hits[, .(chr, start, end)][, .i := .I]
  y <- feat[, .(chr, start, end)]
  data.table::setkey(x, chr, start, end)
  data.table::setkey(y, chr, start, end)
  h <- data.table::foverlaps(x, y, type = "any", nomatch = NULL)
  unique(h$.i)
}
