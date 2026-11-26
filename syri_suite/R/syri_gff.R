## =============================================================================
##  syri_gff.R  --  参考基因组 GFF/GTF 解析 + SV 区域注释
##
##  区域判定优先级（从高到低）：
##      CDS  >  5'UTR  >  3'UTR  >  内含子  >  启动子  >  基因间
##  即一个 SV 若同时落在某基因的 CDS 和另一个基因的启动子里，判为 CDS。
##
##  链方向的处理（关键）：
##    * 启动子在 TSS 上游：+ 链取 [start-upstream, start-1]，
##      - 链取 [end+1, end+upstream]；链未知（"." / "?"）的基因不产出启动子。
##    * 若注释里只有泛化的 UTR 而没区分 5'/3'，则按链判断：
##      + 链靠近 start 的那段是 5'UTR，- 链靠近 end 的那段是 5'UTR。
## =============================================================================

SYRI_REGION_LEVELS <- c("CDS", "5'UTR", "3'UTR", "内含子", "启动子", "基因间")

SYRI_REGION_COLORS <- c(
  "CDS"   = "#1F618D",
  "5'UTR" = "#5499C7",
  "3'UTR" = "#85C1E9",
  "\u5185\u542b\u5b50" = "#A9CCE3",
  "\u542f\u52a8\u5b50" = "#C0392B",
  "\u57fa\u56e0\u95f4" = "#BDC3C7")

SYRI_PROMOTER_DEFAULT <- 2000L


## ---- 类型名归一化：five_prime_UTR / 5'UTR / five prime UTR 都归到 fiveprimeutr ----
.syri_norm_feat <- function(x) {
  y <- tolower(as.character(x))
  y <- gsub("[^a-z0-9]", "", y)
  y
}

## ---- 从 attributes 里取第一个命中的键（同时兼容 GFF3 的 key=value 与 GTF 的 key "value"）----
.syri_gff_attr <- function(attr, keys) {
  for (k in keys) {
    pat <- paste0("(?:^|;)\\s*", k, "[= ]\\s*\"?([^;\"]*)\"?")
    g <- regmatches(attr, regexec(pat, attr))
    got <- vapply(g, function(z) if (length(z) >= 2L) trimws(z[2]) else NA_character_,
                  character(1))
    if (any(!is.na(got))) return(got)
  }
  rep(NA_character_, length(attr))
}


## ---- 读取 GFF / GTF ----------------------------------------------------------
## 返回 list(ok, msg, path, chr_levels, genes, cds, utr5, utr3, counts)
##   genes : chr / start / end / strand / gene    （1-based，闭区间，与 GFF 原文一致）
##   cds   : chr / start / end
##   utr5  : chr / start / end
##   utr3  : chr / start / end
syri_read_gff <- function(path, use_cache = TRUE) {
  key <- syri_cache_key(path, "gff")
  if (isTRUE(use_cache)) {
    hit <- syri_cache_get(key)
    if (!is.null(hit)) return(hit)
  }

  res <- tryCatch({
    ## 空行处理是这个解析器最脆的地方，两个参数都必须给：
    ##   * fread 默认 blank.lines.skip = FALSE，遇到空行会「静默停止读取」——
    ##     不报错也不警告，注释会被悄悄截断（实测 23 行只读到 5 行）；
    ##   * 但 blank.lines.skip 只认真正的空行，只有空格/制表符的行它不管，
    ##     这类行同样会截断读取，得靠 fill = TRUE 兜住。
    ## 两者都开之后，空行/空白行的残留会变成含 NA 的行，由下面的过滤丢掉。
    ## comment.char = "#" 则必须先跳过 ## 那行：它只有 1 个字段，
    ## 否则 fread 会据此把整表判定成 1 列，select 直接报错。
    dt <- suppressWarnings(data.table::fread(
      path, sep = "\t", header = FALSE, quote = "", comment.char = "#",
      blank.lines.skip = TRUE, fill = TRUE,
      select = c(1L, 3L, 4L, 5L, 7L, 9L),
      col.names = c("chr", "type", "start", "end", "strand", "attr"),
      showProgress = FALSE, data.table = TRUE))
    .syri_coerce_numeric(dt, c("start", "end"))
    ## 丢掉空行/空白行残留与表头残留：真正的特征行必须六列齐全且 chr 非空白
    dt <- dt[!is.na(chr) & !is.na(type) & !is.na(start) & !is.na(end) &
               nzchar(trimws(as.character(chr))) & nzchar(trimws(as.character(type))) &
               start <= end]
    if (!nrow(dt)) stop("\u6587\u4ef6\u91cc\u6ca1\u6709\u53ef\u7528\u7684\u7279\u5f81\u884c")
    if (ncol(dt) < 6L) stop("\u4e0d\u50cf GFF/GTF\uff1a\u4e0d\u8db3 9 \u5217")

    dt[, feat := .syri_norm_feat(type)]
    counts <- dt[, .(N = .N), keyby = .(type = as.character(type))][order(-N)]

    ## --- 基因 ---
    gsel <- dt[feat == "gene"]
    if (!nrow(gsel)) gsel <- dt[feat %in% c("mrna", "transcript")]
    genes <- NULL
    if (nrow(gsel)) {
      gid <- .syri_gff_attr(as.character(gsel$attr),
                            c("ID", "gene_id", "Name", "Parent"))
      genes <- data.table::data.table(
        chr = as.character(gsel$chr), start = gsel$start, end = gsel$end,
        strand = as.character(gsel$strand), gene = gid)
      genes[is.na(gene) | !nzchar(gene), gene := paste0("gene_", .I)]
      genes[, strand := data.table::fifelse(strand %in% c("+", "-"), strand, NA_character_)]
    }

    ## --- CDS / UTR ---
    mk <- function(sel) {
      if (!nrow(sel)) return(NULL)
      data.table::data.table(chr = as.character(sel$chr), start = sel$start, end = sel$end)
    }
    cds  <- mk(dt[feat == "cds"])
    utr5 <- mk(dt[feat %in% c("fiveprimeutr", "5utr", "utr5")])
    utr3 <- mk(dt[feat %in% c("threeprimeutr", "3utr", "utr3")])

    ## 只有泛化 UTR 时，按链拆成 5'/3'：
    ##   + 链靠近基因 start 的那段是 5'UTR，- 链靠近基因 end 的那段是 5'UTR。
    ## 注意 foverlaps(x = gu, y = genes) 里 x 的同名列会被加 i. 前缀，
    ## 所以 i.start / i.end 是 UTR 的，start / end 是基因的。
    gen_utr <- dt[feat == "utr"]
    if (nrow(gen_utr) && (is.null(utr5) && is.null(utr3))) {
      gu <- mk(gen_utr)
      if (!is.null(genes)) {
        gk <- data.table::copy(genes)
        data.table::setkey(gu, chr, start, end)
        data.table::setkey(gk, chr, start, end)
        hit <- data.table::foverlaps(gu, gk, type = "within", nomatch = NA)
        d_start <- hit$i.start - hit$start        # UTR 距基因起点的距离
        d_end   <- hit$end - hit$i.end            # UTR 距基因终点的距离
        is5 <- (!is.na(hit$strand)) &
               ((hit$strand == "+" & d_start <= d_end) |
                (hit$strand == "-" & d_end <= d_start))
        utr5 <- hit[is5,  .(chr, start = i.start, end = i.end)]
        utr3 <- hit[!is5, .(chr, start = i.start, end = i.end)]
        ## 没落在任何基因里的 UTR 无法判断方向，归入 3'，避免瞎猜
      } else {
        utr3 <- gu
      }
    }

    list(ok = TRUE, msg = "", path = path,
         chr_levels = sort(unique(as.character(dt$chr))),
         genes = genes, cds = cds, utr5 = utr5, utr3 = utr3,
         counts = counts, n_rows = nrow(dt),
         has_generic_utr = nrow(gen_utr) > 0L)
  }, error = function(e) {
    msg <- conditionMessage(e)
    ## fread 在「文件里根本没有数据行」时会抛内部错误，换成能看懂的说法
    if (grepl("Internal error in freadMain|fully whitespace|Input is either empty|too large for this table",
              msg, ignore.case = TRUE)) {
      msg <- paste0("\u6587\u4ef6\u91cc\u6ca1\u6709\u53ef\u7528\u7684\u7279\u5f81\u884c\uff1a",
                    "\u53ef\u80fd\u53ea\u6709\u6ce8\u91ca\u884c\uff08# \u5f00\u5934\uff09\u3001\u7a7a\u884c\uff0c",
                    "\u6216\u8005\u4e0d\u662f\u5236\u8868\u7b26\u5206\u9694\u7684 9 \u5217 GFF/GTF\u3002")
    }
    list(ok = FALSE, msg = msg, path = path,
         chr_levels = character(0), genes = NULL, cds = NULL,
         utr5 = NULL, utr3 = NULL, counts = NULL, n_rows = 0L,
         has_generic_utr = FALSE)
  })

  if (isTRUE(res$ok)) syri_cache_set(key, res)
  res
}


## ---- 启动子区间（考虑链方向）-------------------------------------------------
## + 链：TSS = start，启动子 = [start-upstream, start-1]
## - 链：TSS = end，  启动子 = [end+1, end+upstream]
syri_promoter_intervals <- function(genes, upstream = SYRI_PROMOTER_DEFAULT) {
  if (is.null(genes) || !nrow(genes)) return(NULL)
  upstream <- as.integer(upstream)
  if (is.na(upstream) || upstream < 1L) upstream <- SYRI_PROMOTER_DEFAULT
  g <- genes[!is.na(strand) & strand %in% c("+", "-")]
  if (!nrow(g)) return(NULL)

  plus <- g[strand == "+"]
  minus <- g[strand == "-"]
  out <- list()
  if (nrow(plus)) {
    out[[1]] <- data.table::data.table(
      chr = plus$chr, start = pmax(1L, plus$start - upstream), end = plus$start - 1L,
      gene = plus$gene, strand = "+", tss = plus$start)
  }
  if (nrow(minus)) {
    out[[2]] <- data.table::data.table(
      chr = minus$chr, start = minus$end + 1L, end = minus$end + upstream,
      gene = minus$gene, strand = "-", tss = minus$end)
  }
  res <- data.table::rbindlist(out)
  res <- res[start <= end]
  if (!nrow(res)) return(NULL)
  res
}


## ---- 区间重叠：返回 .i -> 首个命中特征 --------------------------------
.syri_overlap_first <- function(sv_idx, feat, value_col = NULL) {
  if (is.null(feat) || !nrow(feat)) return(NULL)
  x <- data.table::data.table(ChrA = sv_idx$ChrA, StartA = sv_idx$StartA,
                              EndA = sv_idx$EndA, .i = sv_idx$.i)
  y <- data.table::copy(feat)
  data.table::setnames(y, c("chr", "start", "end"),
                       c("ChrA", "StartA", "EndA"))
  data.table::setkey(x, ChrA, StartA, EndA)
  data.table::setkey(y, ChrA, StartA, EndA)
  h <- data.table::foverlaps(x, y, type = "any", nomatch = NULL)
  if (!nrow(h)) return(NULL)
  if (is.null(value_col)) return(unique(h[, .(.i)]))
  h[, .(value = get(value_col)[1L]), keyby = .i]
}


## ---- SV 区域注释 -------------------------------------------------------------
## sv  : data.table，至少含 ChrA / StartA / EndA / Type / ID（可选 Sample）
## 返回：sv 加上 Region / Gene / TSS距离 三列；无坐标的记录会被丢弃
syri_annotate_sv <- function(sv, gff, upstream = SYRI_PROMOTER_DEFAULT) {
  if (is.null(sv) || !nrow(sv)) return(NULL)
  if (is.null(gff) || !isTRUE(gff$ok)) return(NULL)

  d <- data.table::copy(sv)
  n0 <- nrow(d)
  d <- d[!is.na(ChrA) & !is.na(StartA) & !is.na(EndA)]
  n_drop <- n0 - nrow(d)
  if (!nrow(d)) return(NULL)
  d[, .i := .I]

  genes <- gff$genes
  cds   <- gff$cds
  utr5  <- gff$utr5
  utr3  <- gff$utr3
  prom  <- syri_promoter_intervals(genes, upstream)

  idx <- d[, .(ChrA, StartA, EndA, .i)]

  h_cds  <- .syri_overlap_first(idx, cds)
  h_u5   <- .syri_overlap_first(idx, utr5)
  h_u3   <- .syri_overlap_first(idx, utr3)
  h_gene <- .syri_overlap_first(idx, genes, value_col = "gene")
  ## 启动子还要带出 TSS 距离
  h_prom <- NULL
  if (!is.null(prom) && nrow(prom)) {
    pp <- data.table::copy(prom)
    data.table::setnames(pp, c("chr", "start", "end"), c("ChrA", "StartA", "EndA"))
    x <- idx
    data.table::setkey(x, ChrA, StartA, EndA)
    data.table::setkey(pp, ChrA, StartA, EndA)
    hh <- data.table::foverlaps(x, pp, type = "any", nomatch = NULL)
    if (nrow(hh)) {
      ## 同样注意：hh 里 StartA / EndA（无前缀）是启动子区间的，
      ## i.StartA / i.EndA 才是 SV 自己的坐标
      hh[, Dist := data.table::fifelse(strand == "+", tss - i.EndA, i.StartA - tss)]
      h_prom <- hh[order(.i, Dist), .(gene = gene[1L], Dist = Dist[1L]), keyby = .i]
    }
  }

  ## 优先级由低到高依次覆盖：基因间 < 启动子 < 内含子 < 3'UTR < 5'UTR < CDS
  d[, Region := "\u57fa\u56e0\u95f4"]
  if (!is.null(h_prom)) d[h_prom, on = ".i", Region := "\u542f\u52a8\u5b50"]
  if (!is.null(h_gene)) d[h_gene, on = ".i", Region := "\u5185\u542b\u5b50"]
  if (!is.null(h_u3))   d[h_u3,   on = ".i", Region := "3'UTR"]
  if (!is.null(h_u5))   d[h_u5,   on = ".i", Region := "5'UTR"]
  if (!is.null(h_cds))  d[h_cds,  on = ".i", Region := "CDS"]

  ## 基因名取最贴近的那一层
  d[, Gene := NA_character_]
  if (!is.null(h_prom)) d[h_prom, on = ".i", Gene := i.gene]
  if (!is.null(h_gene)) d[h_gene, on = ".i", Gene := i.value]
  d[, TSS距离 := NA_integer_]
  if (!is.null(h_prom)) d[h_prom, on = ".i", TSS距离 := i.Dist]

  d[, .i := NULL]
  d[, Region := factor(Region, levels = SYRI_REGION_LEVELS)]
  out <- d[]
  data.table::setattr(out, "n_dropped_no_coord", n_drop)
  out
}


## ---- 注释汇总：区域 × 类型 计数 ----------------------------------------------
## annot 可以带 Sample 列；没有的话就用 sample 参数（或"全部"）作为标签
syri_region_summary <- function(annot, sample = NULL) {
  if (is.null(annot) || !nrow(annot)) return(NULL)
  d <- annot
  if (!"Sample" %in% names(d)) {
    d <- data.table::copy(d)
    d[, Sample := if (is.null(sample)) "\u5168\u90e8" else sample]
  }
  d[, .(N = .N), keyby = .(Sample, Region, Type)][order(Sample, Region, -N)]
}


## =============================================================================
##  指定基因集 × SV 的重叠
## =============================================================================
## 为什么不直接筛 syri_annotate_sv() 的结果：
## 那个函数给每条 SV 只保留「优先级最高的一个基因」，一条 SV 若同时压到
## A 基因的 CDS 和 B 基因的启动子，只会记在 A 名下。按基因集查询必须
## 重新拿目标基因的区间去做重叠，否则会漏掉 B。
## =============================================================================

## 解析用户粘贴的基因 ID：换行、逗号、分号、制表符、空格都当分隔符
syri_parse_gene_ids <- function(txt) {
  if (is.null(txt) || !length(txt)) return(character(0))
  x <- paste(as.character(txt), collapse = "\n")
  parts <- unlist(strsplit(x, "[[:space:],;]+", perl = FALSE))
  parts <- trimws(parts)
  unique(parts[nzchar(parts)])
}

## 基因集与 SV 的重叠
##   sv       : 至少含 ChrA / StartA / EndA / ID / Type（可含 Sample / Len）
##   genes    : syri_read_gff() 的 $genes
##   gene_ids : 目标基因 ID 向量
## 返回 list(summary, detail, n_found, n_missing, missing)
##   summary : 每个基因一行，含坐标、链、重叠 SV 数（总计 / 基因体 / 启动子）
##   detail  : 每个 (基因, SV) 一行，Kind 为 "Gene body" / "Promoter" / 两者组合
syri_gene_sv_overlap <- function(sv, genes, gene_ids, upstream = SYRI_PROMOTER_DEFAULT) {
  if (is.null(genes) || !nrow(genes)) return(NULL)
  ids <- unique(as.character(gene_ids))
  ids <- ids[!is.na(ids) & nzchar(ids)]
  if (!length(ids)) return(NULL)

  g <- data.table::copy(genes)[gene %in% ids]
  found   <- unique(as.character(g$gene))
  missing <- setdiff(ids, found)

  ## 基础表：目标基因的坐标。计数列先留空，最后统一补 0
  base <- data.table::data.table(
    Gene = as.character(g$gene), Chr = as.character(g$chr),
    Start = as.integer(g$start), End = as.integer(g$end),
    Strand = as.character(g$strand))

  finish <- function(agg, detail) {
    if (is.null(agg) || !nrow(agg)) {
      ## 0 行的表也要有这几列，否则后面的排序会找不到列名
      base[, `:=`(n_SV = 0L, n_gene_body = 0L, n_promoter = 0L)]
    } else {
      base <- merge(base, agg, by = "Gene", all.x = TRUE)
      for (cc in c("n_SV", "n_gene_body", "n_promoter")) {
        data.table::set(base, which(is.na(base[[cc]])), cc, 0L)
      }
    }
    list(summary = base[order(-n_SV, Gene)], detail = detail,
         n_found = length(found), n_missing = length(missing), missing = missing)
  }

  if (!nrow(g) || is.null(sv) || !nrow(sv)) return(finish(NULL, NULL))

  d <- data.table::copy(sv)
  d <- d[!is.na(ChrA) & !is.na(StartA) & !is.na(EndA)]
  if (!nrow(d)) return(finish(NULL, NULL))
  d[, .sv := .I]

  ## 把一块区间表与 SV 做重叠，返回 (.sv, gene, Kind)
  hit_kind <- function(feat, kind) {
    if (is.null(feat) || !nrow(feat)) return(NULL)
    x <- d[, .(ChrA, StartA, EndA, .sv)]
    y <- data.table::copy(feat)
    data.table::setnames(y, c("chr", "start", "end"), c("ChrA", "StartA", "EndA"))
    data.table::setkey(x, ChrA, StartA, EndA)
    data.table::setkey(y, ChrA, StartA, EndA)
    h <- data.table::foverlaps(x, y, type = "any", nomatch = NULL)
    if (!nrow(h)) return(NULL)
    u <- unique(h[, .(.sv, gene)])
    u[, Kind := kind]
    u[]
  }

  body <- g[, .(chr, start, end, gene)]
  prom <- syri_promoter_intervals(g, upstream)
  if (!is.null(prom)) prom <- prom[, .(chr, start, end, gene)]

  hit <- data.table::rbindlist(list(hit_kind(body, "Gene body"),
                                    hit_kind(prom, "Promoter")),
                               use.names = TRUE, fill = TRUE)
  ## rbindlist 在两侧都没有命中时返回 0 列空表，必须先判断再取列
  if (!nrow(hit) || !"gene" %in% names(hit)) return(finish(NULL, NULL))
  hit <- hit[!is.na(gene)]
  if (!nrow(hit)) return(finish(NULL, NULL))

  ## 同一个 (基因, SV) 可能同时落在基因体与启动子里，合并成一条并注明
  one <- hit[, .(Kind = paste(sort(unique(Kind)), collapse = " + ")), by = .(.sv, gene)]
  one[, in_body := grepl("Gene body", Kind, fixed = TRUE)]
  one[, in_prom := grepl("Promoter",  Kind, fixed = TRUE)]

  keep <- intersect(c(".sv", "Sample", "ID", "Type", "ChrA", "StartA", "EndA", "Len"),
                    names(d))
  one <- merge(one, d[, keep, with = FALSE], by = ".sv", all.x = TRUE, sort = FALSE)
  data.table::setnames(one, "gene", "Gene")
  one <- one[order(Gene, ChrA, StartA)]
  one[, c(".sv", "in_body", "in_prom") := NULL]

  agg <- hit[, .(n_SV = uniqueN(.sv)), by = .(Gene = gene)]
  agg <- merge(agg,
               hit[, .(n_gene_body = uniqueN(.sv[Kind == "Gene body"])), by = .(Gene = gene)],
               by = "Gene", all.x = TRUE)
  agg <- merge(agg,
               hit[, .(n_promoter = uniqueN(.sv[Kind == "Promoter"])), by = .(Gene = gene)],
               by = "Gene", all.x = TRUE)

  finish(agg, one[])
}
