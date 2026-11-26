## =============================================================================
##  og_adapter.R  --  OrthoFinder 输出 → 现有泛基因组模块的数据表
##
##  设计原则：
##    · 只做格式转换，不复制任何统计或绘图代码（pg_utils.R / pg_plots.R 一行不改）；
##    · 转换后的表必须能被现有的 load_gene_count / derive_og_matrix /
##      load_trait_table 原样读取；
##    · 不能无损转换的部分一律显式记录，绝不静默丢弃。
##
##  ---- 一个必须说清楚的坑：为什么用 Orthogroups.tsv 而不是 HOG 文件 ----
##
##  第一阶段的设计按官方文档写了「优先读 Phylogenetic_Hierarchical_Orthogroups/
##  <根节点>.tsv」。第二阶段的实测推翻了它，理由有两层：
##
##   1) 文件不一定叫 N0.tsv。3 物种实测只生成 N1.tsv，而物种树根节点是 N0
##      （`(Bsub,(Paer,Ecoli)N1)N0;`）。硬编码 N0 会直接失败。
##
##   2) 更要紧的是 HOG 是**层级拆分**后的结果，成员与 OG 不同。同一份运行的实测：
##        Orthogroups.tsv   OG0000000  → Bsub 5 个基因, Ecoli 3 个, Paer 11 个
##        N1.tsv            N1.HOG0000000 → Bsub 空, Ecoli 2 个, Paer 1 个
##      用 HOG 计数会让 GeneCount 系统性偏小，而现有各页的统计口径是 OG 层级。
##
##  所以：GeneCount 一律由 Orthogroups.tsv 生成；HOG 文件只作为旁路信息
##  记录进报告（存在与否、文件名、层级），不参与主表。
##
##  ---- 输出表的定位 ----
##
##    表 A  Orthogroups.GeneCount.tsv  ← 可直接由 Orthogroups.tsv 计数生成
##    表 B  trait.txt                  ← **无法生成**，只能给空模板
##    表 C  OG_counts_matrix.tsv       ← OG × 物种 计数矩阵（无 Total 列）
##    表 D  OG_gene_ids_matrix.tsv     ← OG × 物种 基因 ID 矩阵（单元格内逗号分隔）
##    旁路  orthogroup_members.tsv     ← 每个 OG 里各物种具体是哪些基因（多一列 TotalGenes）
##
##  2026-10-31 起不再产出 og.txt：它与表 A 是同一份矩阵（只多 Total 列），
##  界面上的 OG 矩阵改由 GeneCount 按 trait 表的基因组名派生（derive_og_matrix）。
##
##  表 B 是人工表型数据，OrthoFinder 里没有任何来源。给空模板并在报告里写明，
##  不能拿示例数据的表型硬套到新物种上（那是伪造数据）。
## =============================================================================

if (!exists("%||%", mode = "function")) {
  `%||%` <- function(a, b) if (is.null(a)) b else a
}

## ---- 基础 IO -----------------------------------------------------------------

## 按制表符读，保留空单元格为空串（基因 ID 里不含制表符，单元格内用逗号分隔）
.og_read_tsv <- function(path) {
  if (!file.exists(path)) return(NULL)
  df <- tryCatch(
    data.table::fread(path, sep = "\t", header = TRUE, quote = "",
                      data.table = FALSE, colClasses = "character",
                      na.strings = NULL, fill = TRUE, showProgress = FALSE,
                      encoding = "UTF-8"),
    error = function(e) NULL
  )
  if (is.null(df) || !ncol(df)) return(NULL)
  df[] <- lapply(df, function(x) { x[is.na(x)] <- ""; x })
  df
}

## 单元格 → 基因 ID 向量（OrthoFinder 用 ", " 分隔；末尾偶有多余逗号）
.og_split_cell <- function(cell) {
  if (is.null(cell) || is.na(cell)) return(character(0))
  s <- trimws(as.character(cell))
  if (!nzchar(s)) return(character(0))
  ids <- trimws(strsplit(s, ",", fixed = TRUE)[[1]])
  ids[nzchar(ids)]
}

## ---- 定位结果目录 ------------------------------------------------------------

#' 找到 OrthoFinder 的 Results_* 目录
#'
#' 接受三种输入：Results_* 本身、-o 指定的输出目录（其下可能有多个 Results_*）、
#' 或任一祖先目录。
#'
#' @return list(ok, dir, all, message)
og_find_results_dir <- function(path) {
  if (!dir.exists(path)) {
    return(list(ok = FALSE, dir = NA_character_, all = character(0),
                message = paste0("Directory not found: ", path)))
  }
  probe <- function(d) {
    f <- file.path(d, "Orthogroups", "Orthogroups.tsv")
    file.exists(f) && file.size(f) > 0
  }
  if (probe(path)) {
    return(list(ok = TRUE, dir = normalizePath(path, winslash = "/"),
                all = path, message = ""))
  }
  ## 往下找一层 Results_*（OrthoFinder 的 -o 目录）
  subs <- list.dirs(path, recursive = FALSE, full.names = TRUE)
  subs <- subs[grepl("^Results_", basename(subs))]
  hits <- subs[vapply(subs, probe, logical(1))]
  if (!length(hits)) {
    return(list(ok = FALSE, dir = NA_character_, all = character(0),
                message = paste0(
                  "Cannot find Orthogroups/Orthogroups.tsv under \"", basename(path),
                  "\"; ",
                  "please make sure this is an OrthoFinder result directory.")))
  }
  ## 多个结果取最新的
  ord <- order(file.info(hits)$mtime, decreasing = TRUE)
  hits <- hits[ord]
  list(ok = TRUE, dir = normalizePath(hits[1], winslash = "/"),
       all = normalizePath(hits, winslash = "/"), message = "")
}

## ---- 读 Orthogroups.tsv（成员列表，OG 层级）---------------------------------

#' @return list(ok, og, species, members, message)
#'   og      字符向量，OG ID（保持 OrthoFinder 原始编号）
#'   species 字符向量，物种名（Orthogroups.tsv 的列名，去掉第一列）
#'   members list，按物种名索引，每项是 length(og) 的 list（每个 OG 的基因 ID 向量）
og_read_orthogroups <- function(results_dir) {
  path <- file.path(results_dir, "Orthogroups", "Orthogroups.tsv")
  df <- .og_read_tsv(path)
  if (is.null(df)) {
    return(list(ok = FALSE, og = character(0), species = character(0),
                members = list(), message = "Cannot read Orthogroups.tsv"))
  }
  names(df)[1] <- "Orthogroup"
  og <- as.character(df$Orthogroup)
  og <- trimws(og)
  keep <- nzchar(og)
  if (!all(keep)) {
    df <- df[keep, , drop = FALSE]
    og <- og[keep]
  }
  if (anyDuplicated(og)) {
    return(list(ok = FALSE, og = og, species = character(0), members = list(),
                message = paste0("Duplicate OG IDs in Orthogroups.tsv: ",
                                 paste(utils::head(unique(og[duplicated(og)]), 5), collapse = ", "))))
  }

  species <- setdiff(names(df), "Orthogroup")
  species <- species[nzchar(species)]
  members <- lapply(species, function(sp) lapply(df[[sp]], .og_split_cell))
  names(members) <- species

  list(ok = TRUE, og = og, species = species, members = members,
       message = "", path = path)
}

## ---- 读官方 GeneCount（用于交叉校验）---------------------------------------

og_read_gene_count <- function(results_dir) {
  path <- file.path(results_dir, "Orthogroups", "Orthogroups.GeneCount.tsv")
  df <- .og_read_tsv(path)
  if (is.null(df)) return(NULL)
  names(df)[1] <- "Orthogroup"
  has_total <- "Total" %in% names(df)
  sp <- setdiff(names(df), c("Orthogroup", "Total"))
  m <- suppressWarnings(sapply(df[sp], as.numeric))
  m <- matrix(m, nrow = nrow(df), dimnames = list(trimws(df$Orthogroup), sp))
  list(mat = m, species = sp, has_total = has_total,
       total = if (has_total) suppressWarnings(as.numeric(df$Total)) else NULL)
}

## ---- 读未分配基因 ------------------------------------------------------------

og_read_unassigned <- function(results_dir) {
  path <- file.path(results_dir, "Orthogroups", "Orthogroups_UnassignedGenes.tsv")
  df <- .og_read_tsv(path)
  if (is.null(df)) return(list(n = 0L, by_species = integer(0), og = character(0)))
  names(df)[1] <- "Orthogroup"
  sp <- setdiff(names(df), "Orthogroup")
  by <- vapply(sp, function(s) sum(lengths(lapply(df[[s]], .og_split_cell))), integer(1))
  names(by) <- sp
  list(n = sum(by), by_species = by, og = as.character(df$Orthogroup))
}

## ---- HOG 文件（旁路信息，不参与主表）---------------------------------------

#' 按物种树根节点找 HOG 文件，并逐级回退
#'
#' 回退顺序（实测得出，见文件头说明）：
#'   1) SpeciesTree_rooted_node_labels.txt 的根标签 <root>.tsv
#'   2) 覆盖全部物种的那个 tsv（按表头物种集合匹配）
#'   3) 任意 tsv（取字典序第一个，并在报告里标注"未能确认层级"）
og_find_hog_file <- function(results_dir) {
  d <- file.path(results_dir, "Phylogenetic_Hierarchical_Orthogroups")
  if (!dir.exists(d)) {
    return(list(ok = FALSE, file = NA_character_, level = NA_character_,
                reason = "No Phylogenetic_Hierarchical_Orthogroups directory"))
  }
  files <- list.files(d, pattern = "\\.tsv$", full.names = TRUE)
  if (!length(files)) {
    return(list(ok = FALSE, file = NA_character_, level = NA_character_,
                reason = "Directory is empty"))
  }
  ## 1) 物种树根标签
  tree_file <- file.path(results_dir, "Species_Tree",
                         "SpeciesTree_rooted_node_labels.txt")
  root <- NA_character_
  if (file.exists(tree_file)) {
    tl <- paste(readLines(tree_file, warn = FALSE), collapse = "")
    ## 形如 (Bsub:0.5,(Paer:1,Ecoli:1)N1:0.5)N0;  → 根标签是最后一个 ) 之后的部分
    m <- regmatches(tl, regexpr("\\)([A-Za-z0-9_.]+)\\s*;?\\s*$", tl))
    if (length(m)) root <- sub("^\\)", "", sub("\\s*;?\\s*$", "", m))
  }
  if (!is.na(root) && nzchar(root)) {
    hit <- files[tolower(tools::file_path_sans_ext(basename(files))) == tolower(root)]
    if (length(hit)) {
      return(list(ok = TRUE, file = hit[1], level = root,
                  reason = paste0("Selected by species-tree root ", root, "")))
    }
  }
  ## 2) 覆盖全部物种的那个
  heads <- lapply(files, function(f) {
    h <- tryCatch(names(.og_read_tsv(f)), error = function(e) character(0))
    setdiff(h, c("HOG", "OG", "Gene Tree Parent Clade"))
  })
  nsp <- vapply(heads, length, integer(1))
  if (length(nsp) && any(nsp == max(nsp))) {
    pick <- files[which.max(nsp)]
    return(list(ok = TRUE, file = pick,
                level = tools::file_path_sans_ext(basename(pick)),
                reason = "Root label not matched; used the level file covering the most species"))
  }
  ## 3) 兜底
  list(ok = TRUE, file = files[1],
       level = tools::file_path_sans_ext(basename(files[1])),
       reason = "Level could not be determined; took the first in lexicographic order (indicative only)")
}

## ---- 计数 -------------------------------------------------------------------

#' 由成员列表算 OG × 物种 计数矩阵
og_count_matrix <- function(og, species, members) {
  m <- vapply(species, function(sp) {
    lengths(members[[sp]])
  }, integer(length(og)))
  m <- matrix(as.integer(m), nrow = length(og),
              dimnames = list(og, species))
  m
}

## ---- 交叉校验 ---------------------------------------------------------------

#' 自算计数 与 官方 GeneCount 逐格比对
#'
#' 这是「不得静默丢数据」的兜底：只要有一个单元格对不上，就说明我们的解析
#' 与 OrthoFinder 自己的计数不一致，此时**阻断转换**并报出差异。
og_cross_check <- function(calc, official) {
  if (is.null(official)) {
    return(list(ok = TRUE, available = FALSE, n_mismatch = 0L,
                details = data.frame(), message = "Official GeneCount unavailable; cross-check skipped"))
  }
  common_sp <- intersect(colnames(calc), colnames(official$mat))
  common_og <- intersect(rownames(calc), rownames(official$mat))
  if (!length(common_sp) || !length(common_og)) {
    return(list(ok = FALSE, available = TRUE, n_mismatch = NA_integer_,
                details = data.frame(),
                message = "Computed results and the official GeneCount share no OG or species"))
  }
  a <- calc[common_og, common_sp, drop = FALSE]
  b <- official$mat[common_og, common_sp, drop = FALSE]
  b[is.na(b)] <- 0L
  diff <- which(a != b, arr.ind = TRUE)
  n_mis <- nrow(diff)
  details <- if (n_mis > 0) {
    data.frame(
      Orthogroup = rownames(a)[diff[, 1]],
      Species    = colnames(a)[diff[, 2]],
      calculated = as.integer(a[diff]),
      official   = as.integer(b[diff]),
      stringsAsFactors = FALSE
    )
  } else data.frame()

  list(
    ok = n_mis == 0L, available = TRUE, n_mismatch = n_mis, details = details,
    n_cells = length(a),
    missing_og = setdiff(rownames(official$mat), rownames(calc)),
    extra_og   = setdiff(rownames(calc), rownames(official$mat)),
    message = if (n_mis == 0L)
      sprintf("Cross-check passed: %d cells match the official GeneCount exactly", length(a))
    else
      sprintf("Cross-check failed: %d / %d cells differ from the official GeneCount", n_mis, length(a))
  )
}

## ---- 主转换 -----------------------------------------------------------------

#' 把 OrthoFinder 结果转成泛基因组模块要用的数据表
#'
#' @param results_dir  Results_* 目录（或 -o 目录）
#' @param out_dir      输出目录（不存在则创建）
#' @param species_order 期望的物种顺序（通常来自任务提交时的顺序）；NULL 则用
#'                      Orthogroups.tsv 的列序
#' @param params      要写进 report 的附加信息（版本、参数、输入清单）
#' @param block_on_mismatch 交叉校验不一致时是否阻断（默认 TRUE）
#'
#' @return list(ok, report, paths)
og_convert_result <- function(results_dir, out_dir, species_order = NULL,
                              params = NULL, block_on_mismatch = TRUE) {

  warnings <- character(0)
  errors   <- character(0)

  ## -- 1. 定位 ---------------------------------------------------------------
  loc <- og_find_results_dir(results_dir)
  if (!loc$ok) {
    return(list(ok = FALSE, report = list(ok = FALSE, errors = loc$message),
                paths = list()))
  }
  rd <- loc$dir

  ## -- 2. 读成员 -------------------------------------------------------------
  og <- og_read_orthogroups(rd)
  if (!og$ok) {
    return(list(ok = FALSE,
                report = list(ok = FALSE, errors = og$message), paths = list()))
  }

  species <- og$species
  if (!is.null(species_order)) {
    miss <- setdiff(species_order, species)
    extra <- setdiff(species, species_order)
    if (length(miss)) {
      errors <- c(errors, paste0(
        "Expected species missing from the results: ", paste(miss, collapse = ", "),
        " (species in the results: ", paste(species, collapse = ", "), ")"))
    }
    if (length(extra)) {
      warnings <- c(warnings, paste0(
        "Unexpected species columns in the results: ", paste(extra, collapse = ", "),
        " (perhaps extra files were uploaded)"))
    }
    species <- c(intersect(species_order, species), extra)
    ## 重排 members
    og$members <- og$members[species]
  }

  ## -- 3. 计数 ---------------------------------------------------------------
  calc <- og_count_matrix(og$og, species, og$members)

  ## 跨 OG 重复基因（理论上不该出现；出现说明结果被污染）
  all_genes <- unlist(lapply(species, function(sp) unlist(og$members[[sp]])),
                      use.names = FALSE)
  n_dup_gene <- sum(duplicated(all_genes))
  if (n_dup_gene > 0) {
    dup_ex <- unique(all_genes[duplicated(all_genes)])
    warnings <- c(warnings, sprintf(
      "%d gene IDs appear in more than one OG (e.g. %s); OrthoFinder does not normally do this, so check that no duplicate sequences were included.",
      n_dup_gene, paste(utils::head(dup_ex, 3), collapse = ", ")))
  }

  ## -- 4. 交叉校验 -----------------------------------------------------------
  official <- og_read_gene_count(rd)
  cc <- og_cross_check(calc, official)
  if (cc$available && !cc$ok && isTRUE(block_on_mismatch)) {
    errors <- c(errors, cc$message,
                if (nrow(cc$details)) paste0(
                  "First differences: ",
                  paste(sprintf("%s/%s computed %d vs official %d",
                                cc$details$Orthogroup, cc$details$Species,
                                cc$details$calculated, cc$details$official)[
                                  seq_len(min(3, nrow(cc$details)))],
                        collapse = "; ")) else NULL)
  } else if (cc$available && !cc$ok) {
    warnings <- c(warnings, cc$message)
  }

  ## -- 5. 未分配 -------------------------------------------------------------
  un <- og_read_unassigned(rd)
  if (un$n > 0) {
    warnings <- c(warnings, sprintf(
      "%d genes were not assigned to any OG (%s); they are preserved as-is in Orthogroups_UnassignedGenes.tsv and are not part of the converted tables.",
      un$n, paste(sprintf("%s=%d", names(un$by_species), un$by_species), collapse = ", ")))
  }

  ## -- 6. HOG 旁路 -----------------------------------------------------------
  hog <- og_find_hog_file(rd)

  ## -- 7. 写表 ---------------------------------------------------------------
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  ## 表 A：Orthogroups.GeneCount.tsv（含 Total，与 OrthoFinder 原生同格式）
  gc_df <- data.frame(Orthogroup = og$og, calc, check.names = FALSE,
                      stringsAsFactors = FALSE)
  gc_df$Total <- as.integer(rowSums(calc))
  p_gc <- file.path(out_dir, "Orthogroups.GeneCount.tsv")

  ## 2026-10-31：不再写 og.txt。它只是表 A 去掉 Total 列，界面上改由
  ## derive_og_matrix() 从 GeneCount 派生，导出一份同名文件只会让人两边对着改。

  ## 表 B：trait 空模板
  tr_df <- data.frame(ID = "Trait1", check.names = FALSE, stringsAsFactors = FALSE)
  for (sp in species) tr_df[[sp]] <- NA_real_
  p_tr <- file.path(out_dir, "trait_template.txt")

  ## 成员表（无损旁路，便于追溯每个 OG 里具体是哪些基因）
  mem_rows <- list()
  for (i in seq_along(og$og)) {
    row <- list(Orthogroup = og$og[i], TotalGenes = sum(calc[i, ]))
    for (sp in species) row[[sp]] <- paste(og$members[[sp]][[i]], collapse = ", ")
    mem_rows[[i]] <- row
  }
  mem_df <- do.call(rbind, lapply(mem_rows, function(r) as.data.frame(r, stringsAsFactors = FALSE)))
  p_mem <- file.path(out_dir, "orthogroup_members.tsv")

  ## 表 C / 表 D（2026-11-04 新增）：同一套 OG × 物种 形状的两张矩阵，供直接下载
  ##   C  计数矩阵：单元格 = 该物种在该 OG 里的基因数（不含 Total，避免与 GeneCount 混淆）
  ##   D  基因 ID 矩阵：单元格 = 该物种在该 OG 里的基因 ID，逗号分隔，没有则为空
  ## 之所以单独出文件，是因为 orthogroup_members.tsv 多一列 TotalGenes，
  ## 拿去做表型关联时那一列会被当成一个"物种"，容易出错。
  cnt_df <- data.frame(Orthogroup = og$og, calc, check.names = FALSE,
                       stringsAsFactors = FALSE)
  p_cnt <- file.path(out_dir, "OG_counts_matrix.tsv")

  id_df <- data.frame(Orthogroup = og$og, check.names = FALSE, stringsAsFactors = FALSE)
  for (sp in species) {
    id_df[[sp]] <- vapply(og$members[[sp]],
                          function(x) paste(x, collapse = ", "), character(1))
  }
  p_ids <- file.path(out_dir, "OG_gene_ids_matrix.tsv")

  if (!length(errors)) {
    data.table::fwrite(gc_df, p_gc, sep = "\t", quote = FALSE, na = "")
    data.table::fwrite(tr_df, p_tr, sep = "\t", quote = FALSE, na = "NA")
    data.table::fwrite(mem_df, p_mem, sep = "\t", quote = FALSE, na = "")
    data.table::fwrite(cnt_df, p_cnt, sep = "\t", quote = FALSE, na = "")
    data.table::fwrite(id_df, p_ids, sep = "\t", quote = FALSE, na = "")

    ## 未分配基因原样复制过来，避免"看不到就等于没有"
    src_un <- file.path(rd, "Orthogroups", "Orthogroups_UnassignedGenes.tsv")
    if (file.exists(src_un)) {
      file.copy(src_un, file.path(out_dir, "Orthogroups_UnassignedGenes.tsv"),
                overwrite = TRUE)
    }
  }

  ## -- 8. 报告 ---------------------------------------------------------------
  report <- list(
    ok = length(errors) == 0L,
    errors = errors,
    warnings = warnings,
    results_dir = rd,
    n_og = length(og$og),
    n_species = length(species),
    species = species,
    n_genes_assigned = sum(calc),
    n_genes_unassigned = un$n,
    per_species_genes = as.list(colSums(calc)),
    hog = list(file = if (hog$ok) basename(hog$file) else NA_character_,
               level = hog$level %||% NA_character_,
               reason = hog$reason,
               used_for_tables = FALSE,
               note = "HOG files are hierarchical splits whose members differ from OGs; recorded only, not part of the converted tables"),
    cross_check = list(
      available = cc$available,
      ok = cc$ok,
      n_cells = cc$n_cells %||% NA_integer_,
      n_mismatch = cc$n_mismatch,
      missing_og = utils::head(cc$missing_og %||% character(0), 20),
      message = cc$message
    ),
    params = params,
    generated_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  )

  if (requireNamespace("jsonlite", quietly = TRUE)) {
    jsonlite::write_json(report, file.path(out_dir, "conversion_report.json"),
                         auto_unbox = TRUE, pretty = TRUE, null = "null")
  }

  list(ok = report$ok, report = report,
       paths = list(gene_count = p_gc,
                    trait_template = p_tr, members = p_mem,
                    counts_matrix = p_cnt, gene_ids_matrix = p_ids,
                    report = file.path(out_dir, "conversion_report.json")))
}
