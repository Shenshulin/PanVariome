## =============================================================================
##  og_validate.R  --  OrthoFinder 在线计算的输入校验层
##
##  职责：在把 FASTA 送去远端计算之前，把「注定会失败」和「会静默出错」的输入拦下来。
##  纯本地、无副作用、不依赖网络，可单独测试（tests/test_og_validate.R）。
##
##  为什么需要这一层（都是实测出来的，不是防御性编程的臆想）：
##
##   1) header 粘连 —— 多个 FASTA 用 cat 拼接时，若上游文件末尾缺换行符，下一条的
##      ">" 会粘到上一条序列尾部，变成 `...MKAVLQRT>sp|Q9I4C3|...`。
##      后果：grep -c "^>" 少算条数；宽松解析器能容忍；而 diamond makedb 会停在
##      "Loading sequences..." 静默卡死 —— CPU 0%、futex_wait、.dmnd 恒为 0 字节、
##      不报错也不退出。同一环境对正常 FASTA 建库只要 0.04 秒。
##      ⇒ 必须硬拒绝，不能警告了事。
##
##   2) 非标准字符 —— 数字/空格/竖线混进序列区，通常仍是上面那个粘连问题的表征。
##      ⇒ 出现结构性字符就拒绝；只是 X/B/Z/U/O 这类模糊残基则警告并计数。
##
##   3) 规模上限 —— 服务器 2 vCPU / 3.7 GB，单家族实测 894 条约 32 秒。
##      把机器能力边界变成产品边界，超限直接拒绝而不是让用户等 20 分钟后失败。
##
##  返回结构统一为 list(ok, errors, warnings, info)，errors/warnings 是
##  字符串向量，便于直接上屏。
## =============================================================================

## 本模块可被单独 source（测试用），%||% 在 pg_utils.R 里定义，这里做兜底
if (!exists("%||%", mode = "function")) {
  `%||%` <- function(a, b) if (is.null(a)) b else a
}

## ---- 阈值（集中定义，测试与文档都以这里为准）--------------------------------

.OG_LIMITS <- list(
  max_seqs_per_file = 5000L,          # 单文件序列数（每物种「几百条」× 余量）
  max_total_seqs    = 30000L,         # 单任务总序列数
  max_bytes_file    = 64 * 1024^2,    # 单文件字节
  min_species       = 2L,
  max_species       = 50L,
  min_seqs_per_file = 1L,
  max_name_len      = 40L
)

## 允许的氨基酸字符（含常见模糊残基与终止符）
.OG_ALLOWED_AA <- strsplit("ACDEFGHIKLMNPQRSTVWYBXZUO*-", "")[[1]]

## 允许但需要提示的模糊残基：不阻断计算，但会降低比对特异性
.OG_AMBIGUOUS_AA <- c("X", "B", "Z", "U", "O", "J")

## 结构上不可能出现在序列区的字符：出现即说明 header 没有独占一行
.OG_STRUCTURAL_CHARS <- strsplit(">|<>\"'\\ 0123456789,;:\t", "")[[1]]

## 保留名：与 GeneCount / 性状表的列名冲突
.OG_RESERVED_NAMES <- c("total", "orthogroup", "id")

## 可接受的扩展名
.OG_FASTA_EXT <- c(".fa", ".faa", ".fasta", ".fas", ".pep", ".fna")

## ---- 小工具 ------------------------------------------------------------------

.og_msg <- function(...) paste0(...)

## 把错误向量压成一句话（上屏用）
.og_join <- function(x, n = 3L) {
  if (!length(x)) return("")
  head <- utils::head(x, n)
  s <- paste(head, collapse = "; ")
  if (length(x) > n) s <- paste0(s, " and ", length(x), " more")
  s
}

## 序列名字符串快速校验（不依赖 stringi）
.og_valid_name <- function(x) {
  !is.na(x) & nzchar(x) & grepl("^[A-Za-z0-9._-]+$", x)
}

## ---- 单个 FASTA 的深度扫描 ---------------------------------------------------

#' 扫描一个 FASTA 文件
#'
#' @param path      文件路径
#' @param species   该文件对应的物种名（NULL 则从文件名推断）
#' @param limits    阈值列表，默认 .OG_LIMITS
#' @param compute_hash 是否计算 sha256（TRUE 时需 digest 包；大文件可关掉）
#'
#' @return list(ok, errors, warnings, info)
#'   info 含：file, species, bytes, sha256, n_seq, n_dup, len_min/mean/max,
#'           bad_chars(命名向量), n_bad, glued_at(行号), headers_at(行号)
og_validate_fasta <- function(path, species = NULL, limits = .OG_LIMITS,
                              compute_hash = TRUE) {

  errors   <- character(0)
  warnings <- character(0)

  info <- list(
    file = basename(path), path = path, species = species,
    bytes = NA_real_, sha256 = NA_character_,
    n_seq = 0L, n_dup = 0L, n_empty_seq = 0L,
    len_min = NA_integer_, len_mean = NA_real_, len_max = NA_integer_,
    bad_chars = NULL, n_bad = 0L, amb_chars = NULL,
    glued = FALSE, glued_at = integer(0),
    ok = FALSE
  )

  ## -- 1. 存在性与基本属性 ---------------------------------------------------
  if (!file.exists(path)) {
    return(list(ok = FALSE, errors = .og_msg("File not found: ", basename(path)),
                warnings = warnings, info = info))
  }
  bytes <- file.size(path)
  info$bytes <- as.numeric(bytes)

  ext <- tolower(tools::file_ext(path))
  if (nzchar(ext) && !paste0(".", ext) %in% .OG_FASTA_EXT) {
    errors <- c(errors, .og_msg(
      "Extension .", ext, " is not recognised (accepted: ",
      paste(.OG_FASTA_EXT, collapse = " / "), ")"))
  }
  if (bytes == 0) {
    errors <- c(errors, .og_msg("Empty file: ", basename(path)))
    return(list(ok = FALSE, errors = errors, warnings = warnings, info = info))
  }
  if (bytes > limits$max_bytes_file) {
    errors <- c(errors, .og_msg(
      "File too large: ", round(bytes / 1024^2, 1), " MB, limit ",
      round(limits$max_bytes_file / 1024^2, 0), " MB"))
  }

  ## -- 2. 读入 ---------------------------------------------------------------
  ## 用 readLines 而非 fread：FASTA 没有固定的列结构，且我们要逐行判断
  ## 「> 是否在行首」，这是检测粘连的唯一可靠方式。
  lines <- tryCatch(
    readLines(path, warn = FALSE, encoding = "UTF-8"),
    error = function(e) NULL
  )
  if (is.null(lines)) {
    ## 编码问题兜底：按字节读再转
    lines <- tryCatch({
      raw <- readBin(path, "raw", n = min(bytes, limits$max_bytes_file))
      strsplit(rawToChar(raw), "\r?\n")[[1]]
    }, error = function(e) NULL)
  }
  if (is.null(lines) || !length(lines)) {
    errors <- c(errors, .og_msg("Cannot read the file: ", basename(path)))
    return(list(ok = FALSE, errors = errors, warnings = warnings, info = info))
  }
  lines <- sub("\r$", "", lines)          # Windows 换行

  ## -- 3. 粘连检测（最关键的一条）-------------------------------------------
  ## 判定：全文 ">" 的出现次数 > 行首为 ">" 的行数
  ## ⇒ 有 ">" 出现在了非行首位置（粘在序列尾部）
  hdr_row  <- grepl("^>", lines)
  n_hdr    <- sum(hdr_row)
  gt_count <- lengths(regmatches(lines, gregexpr(">", lines, fixed = TRUE)))
  n_gt     <- sum(gt_count)

  if (n_gt > n_hdr) {
    info$glued <- TRUE
    ## 记录出问题的行号（该行含有 > 但不在行首）
    glued_lines <- which(gt_count > 0L & !hdr_row)
    info$glued_at <- utils::head(glued_lines, 20L)
    errors <- c(errors, .og_msg(
      "Invalid FASTA: line ", paste(utils::head(glued_lines, 5L), collapse = "/"),
      " has a \">\" that is not on its own line (found ", n_gt - n_hdr,
      " occurrences). This usually means a missing trailing newline when files were concatenated with cat,",
      "which glued the header to the previous sequence. diamond's database build then hangs silently, so this must be fixed first."))
  }

  if (n_hdr == 0L) {
    errors <- c(errors, .og_msg("Not FASTA: no line starts with \">\""))
    return(list(ok = FALSE, errors = errors, warnings = warnings, info = info))
  }
  if (!hdr_row[1]) {
    errors <- c(errors, .og_msg(
      "Not valid FASTA: line 1 is not a sequence name starting with \">\" (found \"",
      substr(lines[1], 1, 40), "\")"))
  }

  ## -- 4. 解析 ID 与序列 -----------------------------------------------------
  ids <- sub("^>\\s*", "", lines[hdr_row])
  ids <- sub("\\s.*$", "", ids)            # 取第一个空白前的 token
  ids[!nzchar(ids)] <- NA_character_

  if (anyNA(ids)) {
    bad <- which(hdr_row & !nzchar(ids))
    errors <- c(errors, .og_msg(
      "There are ", length(bad), " sequences with an empty name (lines ",
      paste(utils::head(bad, 5L), collapse = "/"), ")"))
  }

  ## 文件内重复 ID
  dup <- duplicated(ids)
  info$n_dup <- sum(dup)
  if (info$n_dup > 0) {
    dup_ids <- unique(ids[dup])
    errors <- c(errors, .og_msg(
      "Duplicate sequence IDs in file: ", length(dup_ids), " (e.g. ",
      paste(utils::head(dup_ids, 3L), collapse = ", "), ").",
      " OrthoFinder treats them as different genes, inflating copy numbers."))
  }

  info$n_seq <- length(ids)

  ## -- 5. 字符集与长度 -------------------------------------------------------
  seq_lines <- lines[!hdr_row]
  if (length(seq_lines)) {
    chars <- unlist(strsplit(toupper(seq_lines), "", fixed = TRUE), use.names = FALSE)
    if (length(chars)) {
      tab <- table(chars)

      ## 6a. 允许但需提示的模糊残基（X/B/Z/U/O/J）
      amb <- intersect(names(tab), .OG_AMBIGUOUS_AA)
      if (length(amb)) {
        info$amb_chars <- as.integer(tab[amb])
        names(info$amb_chars) <- amb
        n_amb <- sum(info$amb_chars)
        pct <- n_amb / sum(tab) * 100
        msg <- .og_msg(
          "Sequences contain ambiguous residues: ",
          paste(sprintf("%s×%d", amb, info$amb_chars), collapse = " "),
          " (total ", n_amb, ", ", sprintf("%.2f", pct), "%),",
          " which reduces alignment specificity.")
        if (pct > 5) {
          warnings <- c(warnings, paste0(msg, " That share is high; check where the sequences came from."))
        } else {
          warnings <- c(warnings, msg)
        }
      }

      ## 6b. 真正非法的字符
      bad <- setdiff(names(tab), .OG_ALLOWED_AA)
      if (length(bad)) {
        info$bad_chars <- as.integer(tab[bad])
        names(info$bad_chars) <- bad
        info$n_bad <- sum(info$bad_chars)

        structural <- intersect(bad, .OG_STRUCTURAL_CHARS)
        if (length(structural)) {
          ## 结构性字符（数字、竖线、空格等）——几乎一定是 header 粘连的伴随现象
          errors <- c(errors, .og_msg(
            "Illegal characters in sequence lines: ",
            paste(sprintf("%s×%d", names(info$bad_chars[structural]),
                          info$bad_chars[structural]), collapse = " "),
            ". Headers or comments seem to have leaked into sequence lines."))
        }
        other <- setdiff(bad, .OG_STRUCTURAL_CHARS)
        if (length(other)) {
          warnings <- c(warnings, .og_msg(
            "Non-standard characters in sequence lines: ",
            paste(sprintf("%s×%d", names(info$bad_chars[other]),
                          info$bad_chars[other]), collapse = " "),
            "; they are stripped before the run."))
        }
      }
    }
  }

  ## 长度统计：按 header 分段
  ## 注意必须按 ids 的长度补齐 0 —— 只有 header 没有残基的序列不会出现在
  ## tapply 的结果里，不补就会被漏计（实测过：`>e1` 紧跟 `>e2` 的情况漏掉 e1）
  seg <- cumsum(hdr_row)
  seg_seq <- seg[!hdr_row]
  len_by_seq <- integer(length(ids))
  if (length(seg_seq)) {
    agg <- tapply(nchar(seq_lines), seg_seq, sum)
    len_by_seq[as.integer(names(agg))] <- as.integer(agg)
  }
  if (length(len_by_seq)) {
    info$len_min  <- min(len_by_seq)
    info$len_max  <- max(len_by_seq)
    info$len_mean <- mean(len_by_seq)
    info$n_empty_seq <- sum(len_by_seq == 0L)
    if (info$n_empty_seq > 0) {
      warnings <- c(warnings, .og_msg(
        "There are ", info$n_empty_seq, " sequences have no residues (header only) and will be ignored."))
    }
    tiny <- sum(len_by_seq > 0 & len_by_seq < 30L)
    if (tiny > 0) {
      warnings <- c(warnings, .og_msg(
        "There are ", tiny, " sequences are shorter than 30 aa, which rarely yields meaningful alignments."))
    }
  }

  ## -- 6. 规模 ---------------------------------------------------------------
  if (info$n_seq < limits$min_seqs_per_file) {
    errors <- c(errors, .og_msg("No valid sequences in the file"))
  } else if (info$n_seq > limits$max_seqs_per_file) {
    errors <- c(errors, .og_msg(
      "Too many sequences: ", info$n_seq, ", the per-file limit is ",
      limits$max_seqs_per_file, ". Please upload only the target gene family."))
  }

  ## -- 7. 哈希 ---------------------------------------------------------------
  if (isTRUE(compute_hash) && requireNamespace("digest", quietly = TRUE)) {
    info$sha256 <- tryCatch(
      digest::digest(file = path, algo = "sha256"),
      error = function(e) NA_character_)
  }

  info$ok <- length(errors) == 0L
  list(ok = info$ok, errors = errors, warnings = warnings, info = info)
}

## ---- 物种名 ------------------------------------------------------------------

#' 校验并规范化物种名
#' @return list(ok, name, errors)
og_check_species_name <- function(x, max_len = .OG_LIMITS$max_name_len) {
  raw <- trimws(as.character(x %||% ""))
  if (!nzchar(raw)) {
    return(list(ok = FALSE, name = raw, errors = "Species name is empty"))
  }
  if (nchar(raw) > max_len) {
    return(list(ok = FALSE, name = raw,
                errors = .og_msg("Species name too long (", nchar(raw), " characters, limit ", max_len, ")")))
  }
  if (!grepl("^[A-Za-z0-9._-]+$", raw)) {
    return(list(ok = FALSE, name = raw,
                errors = "Species names may only contain letters, digits, dots, underscores and hyphens (no spaces or non-ASCII characters)"))
  }
  if (tolower(raw) %in% .OG_RESERVED_NAMES) {
    return(list(ok = FALSE, name = raw,
                errors = .og_msg("\"", raw, "\" is a reserved column name and cannot be used as a species name")))
  }
  list(ok = TRUE, name = raw, errors = character(0))
}

#' 从文件名推断物种名（去扩展名）
og_species_from_filename <- function(path) {
  b <- basename(path)
  b <- sub("\\.(gz|bz2|xz)$", "", b, ignore.case = TRUE)
  sub("\\.[A-Za-z0-9]+$", "", b)
}

## ---- 整批校验 ----------------------------------------------------------------

#' 校验一次任务的完整输入
#'
#' @param files      字符向量，各物种 FASTA 路径
#' @param species    字符向量，与 files 等长；空串表示从文件名推断
#' @param threads    线程数；NULL 表示不检查
#' @param limits     阈值
#' @param max_threads 服务器核数（线程上限）
#'
#' @return list(ok, errors, warnings, items(每个文件一条), totals, species, threads)
og_validate_inputs <- function(files, species = NULL, threads = 2L,
                               limits = .OG_LIMITS, max_threads = NULL) {

  errors   <- character(0)
  warnings <- character(0)

  files <- as.character(files)
  if (!length(files)) {
    return(list(ok = FALSE, errors = "No FASTA files selected",
                warnings = warnings, items = list(), totals = NULL,
                species = character(0), threads = threads))
  }

  n <- length(files)
  if (is.null(species)) species <- rep("", n)
  species <- as.character(species)
  length(species) <- n
  species[is.na(species)] <- ""

  ## 物种数上下限
  if (n < limits$min_species) {
    errors <- c(errors, .og_msg(
      "At least ", limits$min_species, " species FASTA files are required (currently ", n, ").",
      " A single species cannot support a pangenome comparison."))
  }
  if (n > limits$max_species) {
    errors <- c(errors, .og_msg("Too many species: ", n, ", limit ", limits$max_species))
  }

  ## 逐文件扫描（不在这里中断，全部扫完再一次性报，用户体验更好）
  items <- vector("list", n)
  for (i in seq_len(n)) {
    sp <- species[i]
    if (!nzchar(sp)) {
      sp <- og_species_from_filename(files[i])
      sp_note <- " (inferred from file names)"
    } else {
      sp_note <- ""
    }

    chk <- og_check_species_name(sp)
    res <- og_validate_fasta(files[i], species = chk$name, limits = limits)

    if (!chk$ok) {
      res$errors <- c(res$errors,
                      .og_msg("Invalid species name: ", paste(chk$errors, collapse = "; "), sp_note))
      res$ok <- FALSE
    }
    res$info$species_final <- chk$name
    res$info$species_inferred <- !nzchar(species[i])
    items[[i]] <- res

    errors   <- c(errors, res$errors)
    warnings <- c(warnings, res$warnings)
  }

  ## 物种重名（不区分大小写）
  final_names <- vapply(items, function(x) x$info$species_final %||% "", character(1))
  low <- tolower(final_names)
  if (anyDuplicated(low)) {
    dups <- unique(final_names[duplicated(low)])
    pairs <- vapply(dups, function(d) {
      hit <- which(low == tolower(d))
      paste0("\"", d, "\" (", paste(basename(files[hit]), collapse = " and "), ")")
    }, character(1))
    errors <- c(errors, .og_msg(
      "Duplicate species names: ", paste(pairs, collapse = "; "), ". Each species may have only one FASTA file."))
  }

  ## 总量
  n_total <- sum(vapply(items, function(x) x$info$n_seq, integer(1)))
  bytes_total <- sum(vapply(items, function(x) as.numeric(x$info$bytes %||% 0), numeric(1)))
  if (n_total > limits$max_total_seqs) {
    errors <- c(errors, .og_msg(
      "Too many sequences in total: ", n_total, ", the per-job limit is ", limits$max_total_seqs, "."))
  }

  ## 线程
  if (!is.null(threads)) {
    if (is.na(threads) || threads < 1) {
      errors <- c(errors, "Threads must be ≥ 1")
    } else if (!is.null(max_threads) && threads > max_threads) {
      errors <- c(errors, .og_msg(
        "Threads exceed the server's core count (", max_threads, ")"))
    }
  }

  totals <- list(
    n_files = n,
    n_seq   = n_total,
    bytes   = bytes_total,
    len_min = min(vapply(items, function(x) x$info$len_min %||% NA_integer_, integer(1)), na.rm = TRUE),
    len_max = max(vapply(items, function(x) x$info$len_max %||% NA_integer_, integer(1)), na.rm = TRUE)
  )
  if (!is.finite(totals$len_min)) totals$len_min <- NA_integer_
  if (!is.finite(totals$len_max)) totals$len_max <- NA_integer_

  ## 规模提示（不阻断）
  if (n_total > 0 && !length(errors)) {
    est <- .og_estimate_seconds(n_total, n)
    if (!is.null(est)) {
      warnings <- c(warnings, .og_msg(
        "Estimated runtime about ", est, " (linear extrapolation from 894 sequences in 32 s, indicative only)"))
    }
  }

  list(
    ok       = length(errors) == 0L,
    errors   = errors,
    warnings = warnings,
    items    = items,
    totals   = totals,
    species  = final_names,
    threads  = threads
  )
}

## 按实测点（894 条、3 物种 → 32 s）做粗略外推
.og_estimate_seconds <- function(n_seq, n_species) {
  if (!is.finite(n_seq) || n_seq <= 0) return(NULL)
  ## 基准：894 条 / 3 物种 / 2 线程 = 32 秒；按序列数近似线性，物种数开平方修正
  base <- 32 * (n_seq / 894)^1.05 * max(1, sqrt(n_species / 3))
  secs <- max(5, base)
  if (secs < 90) return(sprintf("%d s", round(secs)))
  sprintf("%.1f min", secs / 60)
}

## ---- 报告 --------------------------------------------------------------------

#' 生成可上屏的纯文本报告
og_validate_report <- function(res) {
  out <- character(0)
  if (length(res$errors)) {
    out <- c(out, "[Blocking issues]", paste0("  · ", res$errors))
  }
  if (length(res$warnings)) {
    out <- c(out, if (length(out)) "" else NULL,
             "[Warnings]", paste0("  · ", res$warnings))
  }
  if (!length(res$errors)) {
    out <- c(out, "",
             if (length(res$warnings)) {
               sprintf("Input check passed (%d warnings; they do not affect the run).", length(res$warnings))
             } else {
               "Input check passed."
             })
  }
  paste(out, collapse = "\n")
}

#' 输入清单（写入 params.json，满足「记录输入文件清单」的要求）
og_input_manifest <- function(res) {
  items <- res$items
  if (!length(items)) return(data.frame())
  do.call(rbind, lapply(items, function(x) data.frame(
    species    = x$info$species_final %||% "",
    file       = x$info$file,
    bytes      = as.numeric(x$info$bytes %||% NA),
    n_seq      = as.integer(x$info$n_seq %||% NA),
    len_min    = as.integer(x$info$len_min %||% NA),
    len_mean   = round(as.numeric(x$info$len_mean %||% NA), 1),
    len_max    = as.integer(x$info$len_max %||% NA),
    sha256     = x$info$sha256 %||% NA_character_,
    stringsAsFactors = FALSE
  )))
}
