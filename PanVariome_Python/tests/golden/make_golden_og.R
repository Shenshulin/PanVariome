#!/usr/bin/env Rscript
## =============================================================================
##  make_golden_og.R -- P6「泛基因组输入层」黄金值（FASTA 校验 / RBH 聚类 /
##                      OrthoFinder 结果写出）
##
##  用法:
##     Rscript tests/golden/make_golden_og.R <输出.json> [夹具目录]
##
##  做法:
##     · 只调 R 版真实函数，不重写一遍逻辑；
##     · FASTA 夹具**由本脚本写出**，Python 侧读同一份文件（含刻意做坏的样本：
##       header 粘连、重复 ID、纯核酸、非法字符、空序列……）；
##     · `og_write_orthofinder()` 的产物同时落成夹具文件（expected_orthofinder/），
##       Python 侧写到自己目录后**逐字节比**，比 md5 摘要更能定位差异；
##     · 唯一的口径差异：错误文案里「字符×次数」的排列顺序（R 按 locale，
##       Python 按码位），见 docs/DECISIONS.md。
## =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop("用法: Rscript make_golden_og.R <输出.json> [夹具目录]", call. = FALSE)
}
out_json <- args[1]
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE),
                                                       value = TRUE)[1])))
if (is.na(here) || !nzchar(here)) here <- getwd()
fixture_dir <- if (length(args) >= 2L) args[2] else file.path(here, "og_fixtures")
dir.create(fixture_dir, showWarnings = FALSE, recursive = TRUE)
rproj <- Sys.getenv("PANVAR_R_PROJECT", "D:/syri/syri_suite")

suppressWarnings(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
suppressWarnings(Sys.setlocale("LC_COLLATE", "en_US.UTF-8"))

suppressPackageStartupMessages(library(data.table))

load_r <- function(f) {
  eval(parse(text = readLines(f, encoding = "UTF-8", warn = FALSE), encoding = "UTF-8"),
       envir = globalenv())
}
## 顺序有讲究：og_family.R / og_adapter.R 依赖前面的 `%||%`
load_r(file.path(rproj, "R", "pg_utils.R"))
load_r(file.path(rproj, "R", "og_local.R"))
load_r(file.path(rproj, "R", "og_family.R"))
load_r(file.path(rproj, "R", "og_validate.R"))
load_r(file.path(rproj, "R", "og_adapter.R"))

## ---- 格式化与摘要（与 make_golden_pg.R 同一口径）----------------------------

fmt_df <- function(d, floats = character(0), formats = list()) {
  if (is.null(d) || !nrow(d)) return(d)
  d <- as.data.frame(d)
  for (nm in names(d)) {
    v <- d[[nm]]
    if (is.factor(v)) v <- as.character(v)
    d[[nm]] <- if (!is.null(formats[[nm]])) {
      ifelse(is.na(v), "NA", sprintf(formats[[nm]], as.numeric(v)))
    } else if (nm %in% floats) {
      ifelse(is.na(v), "NA", sprintf("%.6f", as.numeric(v)))
    } else if (is.logical(v)) {
      ifelse(is.na(v), "NA", ifelse(v, "TRUE", "FALSE"))
    } else if (is.numeric(v) || is.integer(v)) {
      ifelse(is.na(v), "NA", sprintf("%.0f", as.numeric(v)))
    } else {
      ifelse(is.na(v), "NA", as.character(v))
    }
  }
  d
}

sort_rows <- function(d) {
  if (is.null(d) || !nrow(d)) return(d)
  key <- do.call(paste, c(as.list(d), sep = "\u0001"))
  d[order(key, method = "radix"), , drop = FALSE]
}

md5_df <- function(d, floats = character(0), formats = list()) {
  d <- sort_rows(fmt_df(d, floats, formats))
  if (is.null(d) || !nrow(d)) return(NA_character_)
  f <- tempfile(fileext = ".tsv")
  on.exit(unlink(f), add = TRUE)
  data.table::fwrite(d, f, sep = "\t", col.names = FALSE, quote = FALSE,
                     na = "NA", eol = "\n")
  unname(tools::md5sum(f))
}

## 上限值统一成字符串（Inf 也要能进 JSON）
fmt_lim <- function(l) {
  lapply(l, function(v) if (is.infinite(v)) "Inf" else sprintf("%.0f", v))
}

## ---- 写夹具 -----------------------------------------------------------------

## 统一用二进制连接 + 显式 "\n"：Windows 上文本连接的换行转换会让字节对不上
wf_at <- function(p, txt) {
  con <- file(p, open = "wb")
  cat(txt, file = con, sep = "")
  close(con)
  invisible(p)
}
wf <- function(name, txt) wf_at(file.path(fixture_dir, name), txt)

p_ok <- wf("ok.faa", paste0(
  ">r1 protein one\nMKAVLQRTEDKRFYWHMQPSLVIBZX\n",
  ">r2 protein two\nGGHHIICCDDEEFFKKLLMMNN\n",
  ">r3 protein three\nACDEFGHIKLMNPQRSTVWY\n"))
p_ok2 <- wf("ok2.faa", paste0(
  ">q1 second species\nMKAVLQRTEDKRFYWHMQPSLVIB\n",
  ">q2 second species\nGGHHIICCDDEEFFKKLLMMNN\n"))
## header 粘在上一条序列尾部（上游文件末尾缺换行）
p_glued <- wf("glued.faa", paste0(
  ">s1\nMKAVLQRT", ">s2\nGGHHIICCDDEEFF\n"))
p_dup <- wf("dup.faa", paste0(
  ">a|1\nMKAVLQRTEDKR\n", ">a|2\nGGHHIICCDDEE\n", ">a|1\nACDEFGHIKLMN\n"))
p_nuc <- wf("nucleic.faa", paste0(
  ">n1\nACGTACGTACGTACGTNNNN\n", ">n2\nTTTTGGGGCCCCAAAAACGT\n"))
p_empty <- file.path(fixture_dir, "empty.faa")
invisible(file.create(p_empty))
p_badchar <- wf("badchar.faa", paste0(
  ">b1\nMKAVLQRTEDKR123\n", ">b2\nGGHHIICCDDEE|XX\n"))
p_amb <- wf("amb.faa", paste0(
  ">m1\nXXXXXXXXXXBZBZ\n", ">m2\nMKAVLQRTEDKR\n"))
p_tiny <- wf("tiny.faa", paste0(
  ">t1\nMKAVLQRTEDKR\n", ">t2\n", ">t3\nGGHHII\n"))
p_noheader <- wf("noheader.txt", "MKAVLQRTEDKR\nGGHHIICCDDEE\n")
p_firstbad <- wf("firstline.faa", paste0(
  "MKAVLQRTEDKR\n", ">f1\nGGHHIICCDDEE\n"))

## ---- 1. FASTA 读取 ----------------------------------------------------------

fa_read <- function(p) {
  fa <- .og_fa_read(p)
  list(path = basename(p),
       ids = unname(names(fa)),
       seqs = unname(as.character(fa)),
       n = length(fa),
       ids_only = og_fasta_ids(p))
}

fasta_read <- list(ok = fa_read(p_ok), glued = fa_read(p_glued),
                   dup = fa_read(p_dup), missing = fa_read(file.path(fixture_dir, "nope.faa")))

## 子集写出：请求里留一个不存在的 ID
sub_out <- file.path(fixture_dir, "subset_expected.faa")
sub_res <- og_fasta_subset(p_ok, c("r3", "r1", "zzz"), sub_out)
subset_block <- list(
  res = list(ok = sub_res$ok, n_written = sub_res$n_written,
             n_missing = sub_res$n_missing),
  ## 期望产物直接留在夹具里，Python 侧逐字节比
  file = basename(sub_out)
)

## ---- 2. 蛋白 / 核酸判定 -----------------------------------------------------

prot <- lapply(c(ok = p_ok, ok2 = p_ok2, nucleic = p_nuc, badchar = p_badchar,
                 amb = p_amb, glued = p_glued, tiny = p_tiny),
               function(p) {
                 r <- og_fasta_is_protein(p)
                 list(ok = r$ok, nucleic = r$nucleic, checked = r$checked,
                      frac = if (is.null(r$frac)) NA_real_ else sprintf("%.10g", r$frac))
               })

## ---- 3. 参考蛋白校验 -------------------------------------------------------

refv <- function(p, label = "参考蛋白文件") {
  r <- og_family_validate_ref(p, label)
  list(ok = r$ok, errors = unname(r$errors), warnings = unname(r$warnings),
       n_seq = r$n_seq, ids = unname(r$ids), nucleic = r$nucleic,
       path_is_empty = !nzchar(r$path))
}
ref_block <- list(
  ok = refv(p_ok),
  nucleic = refv(p_nuc),
  dup = refv(p_dup),
  missing = refv(file.path(fixture_dir, "nope.faa")),
  noheader = refv(p_noheader)
)

## ---- 4. 单文件深度扫描 -----------------------------------------------------

scan_one <- function(p) {
  r <- og_validate_fasta(p, species = NULL, compute_hash = FALSE)
  i <- r$info
  list(
    file = i$file,
    ok = r$ok,
    n_seq = as.integer(i$n_seq),
    n_dup = as.integer(i$n_dup),
    n_empty_seq = as.integer(i$n_empty_seq),
    len_min = if (is.null(i$len_min) || is.na(i$len_min)) NA_integer_ else as.integer(i$len_min),
    len_max = if (is.null(i$len_max) || is.na(i$len_max)) NA_integer_ else as.integer(i$len_max),
    len_mean = if (is.null(i$len_mean) || is.na(i$len_mean)) NA_character_
               else sprintf("%.10g", as.numeric(i$len_mean)),
    bytes = sprintf("%.0f", as.numeric(i$bytes)),
    glued = isTRUE(i$glued),
    glued_at = as.integer(i$glued_at),
    n_bad = as.integer(i$n_bad),
    bad_chars = as.list(as.integer(i$bad_chars)) ,
    amb_chars = as.list(as.integer(i$amb_chars)),
    errors = unname(r$errors),
    warnings = unname(r$warnings)
  )
}
scan_files <- c(ok = p_ok, ok2 = p_ok2, glued = p_glued, dup = p_dup,
                nucleic = p_nuc, empty = p_empty, badchar = p_badchar,
                amb = p_amb, tiny = p_tiny, noheader = p_noheader,
                firstline = p_firstbad)
scan_block <- lapply(scan_files, function(p) {
  r <- scan_one(p)
  ## 命名向量的名字单独带出来（jsonlite 会把它们写进对象名）
  i <- og_validate_fasta(p, compute_hash = FALSE)$info
  r$bad_names <- names(i$bad_chars)
  r$amb_names <- names(i$amb_chars)
  r$bad_chars <- unname(as.integer(i$bad_chars))
  r$amb_chars <- unname(as.integer(i$amb_chars))
  r
})

## ---- 5. 物种名 / 文件名推断 -------------------------------------------------

name_in <- c("", "  ", "BnaC03", "a b", "有中文", "Total", "orthogroup", "sci.name_1-x",
             paste(rep("a", 41), collapse = ""), "ok_name-1.2")
name_block <- lapply(name_in, function(x) {
  r <- og_check_species_name(x); list(input = x, ok = r$ok, name = r$name,
                                      errors = unname(r$errors))
})
fn_in <- c("A.faa", "B.pep.gz", "C.tar.xz", "noext", "D.tar.gz.tar.gz",
           "E.v1.2.fasta", "dir/F.fas")
fn_block <- lapply(fn_in, function(x) list(input = x,
                                           out = og_species_from_filename(x)))
names(fn_block) <- NULL

## ---- 6. 批量校验 -----------------------------------------------------------

batch_ok <- og_validate_inputs(c(p_ok, p_ok2), species = c("SpA", "SpB"),
                               threads = 2L, estimate = TRUE)
batch_dup <- og_validate_inputs(c(p_ok, p_ok2), species = c("SpA", "spa"),
                                threads = 2L, estimate = FALSE)
batch_infer <- og_validate_inputs(c(p_ok, p_ok2), species = NULL,
                                  threads = 1L, estimate = FALSE)
batch_one <- og_validate_inputs(c(p_ok), species = c("SpA"), threads = 2L)
batch_none <- og_validate_inputs(character(0), species = NULL)
batch_thr <- og_validate_inputs(c(p_ok, p_ok2), species = c("SpA", "SpB"),
                                threads = 99L, max_threads = 8L, estimate = FALSE)

batch_pack <- function(r) {
  mf <- og_input_manifest(r)
  ## sha256 依赖 digest 包；没装时 R 侧是 NA，所以**不纳入**摘要比对
  ## （Python 侧一律真算，单独断言格式即可）
  MAN_COLS <- c("species", "file", "bytes", "n_seq", "len_min", "len_mean", "len_max")
  list(ok = r$ok, errors = unname(r$errors), warnings = unname(r$warnings),
       species = unname(r$species),
       totals = if (is.null(r$totals)) NULL else
         list(n_files = r$totals$n_files, n_seq = r$totals$n_seq,
              bytes = sprintf("%.0f", r$totals$bytes),
              len_min = r$totals$len_min, len_max = r$totals$len_max),
       report = og_validate_report(r),
       manifest = if (nrow(mf)) md5_df(mf[, MAN_COLS, drop = FALSE],
                                       formats = list(bytes = "%.0f",
                                                      len_mean = "%.1f")) else NA_character_,
       manifest_cols = MAN_COLS)
}
batch_block <- list(ok = batch_pack(batch_ok), dup = batch_pack(batch_dup),
                    infer = batch_pack(batch_infer), one = batch_pack(batch_one),
                    none = batch_pack(batch_none), thr = batch_pack(batch_thr))

## 耗时外推
est_in <- list(c(894, 3), c(100, 3), c(5000, 5), c(30, 2), c(30000, 20), c(0, 3))
est <- lapply(est_in, function(v) {
  s <- .og_estimate_seconds(v[1], v[2])
  list(n = v[1], sp = v[2], text = if (is.null(s)) NA_character_ else s)
})

## ---- 7. RBH 聚类 -----------------------------------------------------------

pair_idx <- .og_pair_index(5L)
pair_block <- list(n5 = lapply(seq_len(nrow(pair_idx)),
                               function(i) list(i = pair_idx$i[i], j = pair_idx$j[i])),
                   n0 = nrow(.og_pair_index(0L)), n1 = nrow(.og_pair_index(1L)))

## 固定的节点表：物种首次出现顺序是 SpB 在前（考验「组内按物种首见顺序」）
nodes <- c("SpB|b1", "SpB|b2", "SpA|a1", "SpA|a2", "SpA|a3", "SpC|c1", "SpC|c2")
names(nodes) <- nodes
nodes <- stats::setNames(c("SpB", "SpB", "SpA", "SpA", "SpA", "SpC", "SpC"), nodes)

mk_pairs <- function(...) {
  rows <- list(...)
  if (!length(rows)) {
    return(data.frame(q_sp = character(0), q_id = character(0),
                      s_sp = character(0), s_id = character(0),
                      stringsAsFactors = FALSE))
  }
  do.call(rbind, lapply(rows, function(v) data.frame(
    q_sp = v[1], q_id = v[2], s_sp = v[3], s_id = v[4], stringsAsFactors = FALSE)))
}

case1 <- mk_pairs(c("SpA", "a1", "SpB", "b1"),
                  c("SpA", "a2", "SpB", "b2"),
                  c("SpB", "b1", "SpC", "c1"))
case2 <- mk_pairs(c("SpA", "a1", "SpA", "a2"),
                  c("SpA", "a2", "SpA", "a3"),
                  c("SpA", "a3", "SpC", "c1"),
                  c("SpC", "c1", "SpC", "c2"))
case3 <- mk_pairs(c("Xx", "z1", "Yy", "z2"))
case4 <- mk_pairs()

rbh_pack <- function(res) {
  list(clusters = lapply(res$clusters, function(v) unname(v)),
       sizes = vapply(res$clusters, length, integer(1)),
       unassigned = unname(res$unassigned))
}
rbh_block <- list(
  nodes = unname(nodes),
  node_names = names(nodes),
  case1 = rbh_pack(og_pairs_cluster(nodes, case1)),
  case2 = rbh_pack(og_pairs_cluster(nodes, case2)),
  case3 = rbh_pack(og_pairs_cluster(nodes, case3)),
  case4 = rbh_pack(og_pairs_cluster(nodes, case4)),
  empty_nodes = rbh_pack(og_pairs_cluster(stats::setNames(character(0), character(0)),
                                          case1)),
  single = rbh_pack(og_pairs_cluster(stats::setNames("SpA", "SpA|a1"), case4))
)

## ---- 8. 写 OrthoFinder 同构目录 --------------------------------------------

cl <- og_pairs_cluster(nodes, case1)
exp_dir <- file.path(fixture_dir, "expected_orthofinder")
unlink(exp_dir, recursive = TRUE, force = TRUE)
wr <- og_write_orthofinder(cl$clusters, cl$unassigned, c("SpA", "SpB", "SpC"), exp_dir)

## 空聚类（0 个 OG）也要能写出来：vapply 退化 + 空矩阵分支
exp_dir0 <- file.path(fixture_dir, "expected_orthofinder_empty")
unlink(exp_dir0, recursive = TRUE, force = TRUE)
wr0 <- og_write_orthofinder(list(), character(0), c("SpA", "SpB"), exp_dir0)

## 只有 1 个 OG：vapply 返回向量、cnt[, s] 报错的回归点
exp_dir1 <- file.path(fixture_dir, "expected_orthofinder_one")
unlink(exp_dir1, recursive = TRUE, force = TRUE)
cl1 <- og_pairs_cluster(nodes, case2)
wr1 <- og_write_orthofinder(cl1$clusters[1], character(0),
                            c("SpA", "SpB", "SpC"), exp_dir1)

write_block <- list(
  main = list(ok = wr$ok, gene_count = basename(wr$gene_count),
              orthogroups = basename(wr$orthogroups)),
  dirs = c("expected_orthofinder", "expected_orthofinder_empty",
           "expected_orthofinder_one"),
  species = c("SpA", "SpB", "SpC"),
  species_empty = c("SpA", "SpB"),
  species_one = c("SpA", "SpB", "SpC")
)

## ---- 9. 结果目录定位 / 解析 ------------------------------------------------

## -o 目录下有多份 Results_*：取 mtime 最新的一份（内容相同，只验「找到了」）
res_parent <- file.path(fixture_dir, "results_parent")
unlink(res_parent, recursive = TRUE, force = TRUE)
for (rn in c("Results_1", "Results_2")) {
  dir.create(file.path(res_parent, rn, "Orthogroups"), recursive = TRUE, showWarnings = FALSE)
  file.copy(file.path(exp_dir, "Orthogroups", "Orthogroups.tsv"),
            file.path(res_parent, rn, "Orthogroups", "Orthogroups.tsv"), overwrite = TRUE)
  Sys.sleep(0.05)
}

loc_pack <- function(path) {
  r <- og_find_results_dir(path)
  list(ok = r$ok,
       dir = if (is.na(r$dir)) NA_character_ else basename(r$dir),
       all = sort(basename(r$all)),
       message = r$message)
}
loc_block <- list(
  self = loc_pack(exp_dir),
  sub = loc_pack(file.path(exp_dir, "Orthogroups")),
  missing = loc_pack(file.path(fixture_dir, "nope_dir")),
  parent = loc_pack(res_parent)
)

rd <- og_find_results_dir(exp_dir)$dir
og_r <- og_read_orthogroups(rd)
og_long <- do.call(rbind, lapply(og_r$species, function(sp) data.frame(
  Orthogroup = og_r$og,
  Species = sp,
  Members = vapply(og_r$members[[sp]], function(v) paste(v, collapse = "|"), character(1)),
  stringsAsFactors = FALSE)))
gc_r <- og_read_gene_count(rd)
gc_long <- do.call(rbind, lapply(gc_r$species, function(sp) data.frame(
  Orthogroup = rownames(gc_r$mat),
  Species = sp,
  N = as.integer(gc_r$mat[, sp]),
  stringsAsFactors = FALSE)))
un_r <- og_read_unassigned(rd)

read_block <- list(
  orthogroups = list(ok = og_r$ok, og = unname(og_r$og),
                     species = unname(og_r$species),
                     members = md5_df(og_long)),
  gene_count = list(has_total = gc_r$has_total,
                    species = unname(gc_r$species),
                    mat = md5_df(gc_long),
                    total = as.integer(gc_r$total)),
  unassigned = list(n = un_r$n, by_species = as.list(un_r$by_species),
                    og = unname(un_r$og))
)

## HOG：三种情形（有根标签 / 无物种树 / 根标签对不上）
hog_a <- file.path(fixture_dir, "hog_rooted")
unlink(hog_a, recursive = TRUE, force = TRUE)
dir.create(file.path(hog_a, "Species_Tree"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(hog_a, "Phylogenetic_Hierarchical_Orthogroups"),
           recursive = TRUE, showWarnings = FALSE)
wf_at(file.path(hog_a, "Species_Tree", "SpeciesTree_rooted_node_labels.txt"),
   "(SpA:0.5,(SpB:1,SpC:1)N1:0.5)N0;\n")
hog_txt <- paste0("HOG\tGene Tree Parent Clade\tSpA\tSpB\tSpC\n",
                  "N0.HOG0000000\tN0\t a1\t b1\t c1\n")
wf_at(file.path(hog_a, "Phylogenetic_Hierarchical_Orthogroups", "N0.tsv"), hog_txt)
wf_at(file.path(hog_a, "Phylogenetic_Hierarchical_Orthogroups", "N1.tsv"),
   sub("N0", "N1", hog_txt))

hog_b <- file.path(fixture_dir, "hog_noroot")
unlink(hog_b, recursive = TRUE, force = TRUE)
dir.create(file.path(hog_b, "Phylogenetic_Hierarchical_Orthogroups"),
           recursive = TRUE, showWarnings = FALSE)
## 只有 2 个物种的层级文件（覆盖物种少）与 3 个物种的（覆盖多）→ 应选后者
wf_at(file.path(hog_b, "Phylogenetic_Hierarchical_Orthogroups", "N1.tsv"),
   "HOG\tGene Tree Parent Clade\tSpA\tSpB\nN1.HOG0000000\tN1\t a1\t b1\n")
wf_at(file.path(hog_b, "Phylogenetic_Hierarchical_Orthogroups", "N2.tsv"), hog_txt)

hog_c <- file.path(fixture_dir, "hog_nohog")
unlink(hog_c, recursive = TRUE, force = TRUE)
dir.create(hog_c, recursive = TRUE, showWarnings = FALSE)

hog_pack <- function(d) {
  r <- og_find_hog_file(d)
  list(ok = r$ok,
       file = if (is.null(r$file) || is.na(r$file)) NA_character_ else basename(r$file),
       level = if (is.null(r$level)) NA_character_ else r$level,
       reason = r$reason)
}
hog_block <- list(rooted = hog_pack(hog_a), noroot = hog_pack(hog_b),
                  nohog = hog_pack(hog_c))

## 计数与交叉校验
calc <- og_count_matrix(og_r$og, og_r$species, og_r$members)
cc_long <- data.frame(Orthogroup = rownames(calc),
                      stringsAsFactors = FALSE)
for (sp in colnames(calc)) cc_long[[sp]] <- as.integer(calc[, sp])

official <- og_read_gene_count(rd)
official_bad <- official
official_bad$mat[1, 1] <- official_bad$mat[1, 1] + 1L
official_far <- list(mat = matrix(1L, 1L, 1L, dimnames = list("ZZZ", "QQQ")),
                     species = "QQQ", has_total = FALSE, total = NULL)

cc_pack <- function(r) {
  list(ok = r$ok, available = r$available, n_mismatch = r$n_mismatch,
       n_cells = if (is.null(r$n_cells)) NA_integer_ else r$n_cells,
       message = r$message,
       missing_og = unname(r$missing_og %||% character(0)),
       extra_og = unname(r$extra_og %||% character(0)),
       details = if (nrow(r$details)) md5_df(r$details) else NA_character_)
}
cc_block <- list(
  count = md5_df(cc_long),
  count_cols = names(cc_long),
  ok = cc_pack(og_cross_check(calc, official)),
  bad = cc_pack(og_cross_check(calc, official_bad)),
  far = cc_pack(og_cross_check(calc, official_far)),
  none = cc_pack(og_cross_check(calc, NULL))
)

## ---- 10. 主转换 ------------------------------------------------------------

conv_dir <- file.path(fixture_dir, "expected_convert")
unlink(conv_dir, recursive = TRUE, force = TRUE)
cv <- og_convert_result(rd, conv_dir, species_order = c("SpA", "SpB", "SpC"),
                        params = list(engine = "golden"), block_on_mismatch = TRUE)

## 官方计数被改过 → 阻断；这里直接改一份结果目录的 GeneCount 再转
bad_dir <- file.path(fixture_dir, "results_mismatch")
unlink(bad_dir, recursive = TRUE, force = TRUE)
dir.create(file.path(bad_dir, "Orthogroups"), recursive = TRUE, showWarnings = FALSE)
file.copy(file.path(rd, "Orthogroups", "Orthogroups.tsv"),
          file.path(bad_dir, "Orthogroups", "Orthogroups.tsv"), overwrite = TRUE)
gc_txt <- readLines(file.path(rd, "Orthogroups", "Orthogroups.GeneCount.tsv"),
                    warn = FALSE, encoding = "UTF-8")
gc_cells <- strsplit(gc_txt[2], "\t", fixed = TRUE)[[1]]
gc_cells[2] <- as.character(as.integer(gc_cells[2]) + 2L)
gc_txt[2] <- paste(gc_cells, collapse = "\t")
wf_at(file.path(bad_dir, "Orthogroups", "Orthogroups.GeneCount.tsv"),
   paste0(paste(gc_txt, collapse = "\n"), "\n"))
cv_block <- og_convert_result(bad_dir, file.path(fixture_dir, "expected_convert_mismatch"),
                              species_order = c("SpA", "SpB", "SpC"),
                              params = NULL, block_on_mismatch = TRUE)
cv_warn <- og_convert_result(bad_dir, file.path(fixture_dir, "expected_convert_warn"),
                             species_order = c("SpA", "SpB", "SpC"),
                             params = NULL, block_on_mismatch = FALSE)

conv_pack <- function(r) {
  rp <- r$report
  list(ok = r$ok, errors = unname(rp$errors), warnings = unname(rp$warnings),
       n_og = rp$n_og, n_species = rp$n_species, species = unname(rp$species),
       n_genes_assigned = rp$n_genes_assigned,
       n_genes_unassigned = rp$n_genes_unassigned,
       per_species_genes = as.list(rp$per_species_genes),
       hog = list(file = rp$hog$file, level = rp$hog$level, reason = rp$hog$reason,
                  used_for_tables = rp$hog$used_for_tables),
       cross_check = list(available = rp$cross_check$available, ok = rp$cross_check$ok,
                          n_cells = rp$cross_check$n_cells,
                          n_mismatch = rp$cross_check$n_mismatch,
                          missing_og = unname(rp$cross_check$missing_og),
                          message = rp$cross_check$message))
}
convert_block <- list(
  main = conv_pack(cv),
  bad = conv_pack(cv_block),
  warn = conv_pack(cv_warn),
  dirs = c("expected_convert", "expected_convert_warn"),
  files = c("Orthogroups.GeneCount.tsv", "trait_template.txt",
            "orthogroup_members.tsv", "Orthogroups_UnassignedGenes.tsv")
)

## ---- 11. 参考家族：判定 / 汇总 / 矩阵 / 写出 ------------------------------

## 正向全命中表（query = 参考蛋白，subject = 基因组基因）
fwd_fx <- data.frame(
  query_id = c("r1", "r1", "r2", "r3", "r2"),
  subject_id = c("g1", "g2", "g2", "g3", "g4"),
  perc_identity = c(90.4, 50.2, 70.6, 95.0, 30.1),
  alig_length = c(120L, 90L, 110L, 200L, 60L),
  qcov = c(95.5, 60.4, 80.2, 99.0, 40.5),
  qcovhsp = c(80.3, 40.1, 60.7, 90.9, 20.2),
  evalue = c(1e-30, 1e-5, 1e-12, 1e-50, 1e-3),
  bit_score = c(210.44, 55.16, 150.25, 320.99, 25.04),
  stringsAsFactors = FALSE)
## 反向最佳命中表（query = 基因，subject = 参考蛋白）；g4 没有反向命中
rev_fx <- data.frame(
  query_id = c("g1", "g2", "g3"),
  subject_id = c("r1", "r2", "r1"),
  perc_identity = c(90.0, 70.0, 94.0),
  alig_length = c(120L, 110L, 200L),
  qcov = c(95.0, 80.0, 99.0),
  qcovhsp = c(80.0, 60.0, 90.0),
  evalue = c(1e-30, 1e-12, 1e-48),
  bit_score = c(210.0, 150.0, 318.0),
  stringsAsFactors = FALSE)
ref_ids_fx <- c("r1", "r2", "r3")

## 数值列要带精度：默认 %.0f 会把 210.44 写成 "210"，比对就变粗了
FAM_FMT <- list(pident = "%.2f", evalue = "%.6g", bitscore = "%.2f",
                qcov = "%.1f", qcovhsp = "%.1f", best_bitscore = "%.2f",
                seconds = "%.6g")
cls_case <- function(min_id, min_qc, mode, mtm) {
  r <- og_family_classify(fwd_fx, rev_fx, ref_ids_fx, min_id, min_qc, mode, mtm)
  list(n_filtered = as.integer(attr(r, "n_filtered")),
       table = if (nrow(r)) md5_df(r, formats = FAM_FMT) else NA_character_,
       cols = names(r))
}
cls_block <- list(
  family = cls_case(0, 0, "family", TRUE),
  strict = cls_case(0, 0, "strict", TRUE),
  one2one = cls_case(0, 0, "family", FALSE),
  filtered = cls_case(60, 50, "family", TRUE),
  filtered_all = cls_case(99, 99, "family", TRUE)
)

## 两个基因组的命中表 → 汇总 + 矩阵
mk_hits <- function(genome, fwd, rev) {
  r <- og_family_classify(fwd, rev, ref_ids_fx)
  cbind(data.frame(genome = genome, stringsAsFactors = FALSE), r,
        stringsAsFactors = FALSE)
}
hits_fx <- rbind(mk_hits("GA", fwd_fx, rev_fx),
                 mk_hits("GB", fwd_fx[1:3, ], rev_fx[1:2, ]))
per_fx <- list(
  list(genome = "GA", ok = TRUE, error = "", n_gene_total = 5L,
       n_forward_bh = 5L, n_reverse_bh = 3L, n_filtered = 0L, seconds = 1.25,
       fasta = NULL),
  list(genome = "GB", ok = FALSE, error = "反向超时", n_gene_total = 4L,
       n_forward_bh = 3L, n_reverse_bh = 2L, n_filtered = 0L, seconds = 0,
       fasta = NULL))
summ_fx <- og_family_summary(hits_fx, c("GA", "GB"), per_fx)
mat_fx <- og_family_matrix(hits_fx, c("GA", "GB"), ref_ids_fx)

fam_block <- list(
  classify = cls_block,
  hits = md5_df(hits_fx, formats = FAM_FMT),
  hits_cols = names(hits_fx),
  summary = md5_df(summ_fx, formats = FAM_FMT),
  summary_cols = names(summ_fx),
  matrix = md5_df(mat_fx),
  matrix_cols = names(mat_fx),
  ## 参考蛋白 ID 叫 "genome" 时的列名去重（make.unique）
  matrix_collide = {
    m <- og_family_matrix(hits_fx, c("GA", "GB"), c("genome", "r2"))
    list(cols = names(m), md5 = md5_df(m))
  }
)

## METHODS.txt：参数与工具版本决定全文
pm <- .og_family_params(list(threads = 4L, min_identity = 30, eval = "1E-3"))
st_fx <- list(orthologr = "0.99.0", diamond_version = "2.1.9")
fam_block$methods <- paste(.og_family_methods(pm, st_fx, length(ref_ids_fx)),
                           collapse = "\n")
fam_block$methods_params <- list(eval = pm$eval, threads = pm$threads,
                                 min_identity = pm$min_identity,
                                 min_qcov = pm$min_qcov,
                                 max_targets = pm$max_targets,
                                 sensitivity = pm$sensitivity,
                                 rbh_mode = pm$rbh_mode,
                                 many_to_many = pm$many_to_many)

## 写出：把命中序列写进 hits/<genome>.faa 后再汇总成 hits_all.faa
fa_ga <- wf("family_GA.faa", ">g1\nMKAVLQRT\n>g2\nGGHHIICCDD\n>g3\nACDEFGHIK\n")
fa_gb <- wf("family_GB.faa", ">g1\nMKAVLQRT\n>g2\nGGHHIICCDD\n")
per_fx2 <- per_fx
per_fx2[[1]]$fasta <- fa_ga
per_fx2[[2]]$fasta <- fa_gb
per_fx2[[2]]$ok <- TRUE
per_fx2[[2]]$error <- ""
summ_fx2 <- og_family_summary(hits_fx, c("GA", "GB"), per_fx2)

fam_dir <- file.path(fixture_dir, "expected_family")
unlink(fam_dir, recursive = TRUE, force = TRUE)
rep_fx <- list(engine = "orthologr", n_genomes = 2L, genomes = list("GA", "GB"))
og_family_write(hits_fx, summ_fx2, mat_fx,
                hits_fx[hits_fx$rbh_class == "forward_only", , drop = FALSE],
                per_fx2, pm, list(demo = TRUE), ref_ids_fx, st_fx, rep_fx, fam_dir)
fam_block$write_dir <- "expected_family"
fam_block$write_files <- c("hits.tsv", "summary.tsv", "matrix.tsv",
                           "forward_only.tsv", "hits_all.faa", "METHODS.txt")

## ---- 写出 -------------------------------------------------------------------

res <- list(
  generator = "tests/golden/make_golden_og.R",
  generated_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  r_version = R.version.string,
  fixtures = basename(fixture_dir),
  limits = list(og = fmt_lim(.OG_LIMITS), family = fmt_lim(.OG_FAMILY_LIMITS),
                allowed_aa = .OG_ALLOWED_AA, ambiguous = .OG_AMBIGUOUS_AA,
                structural = .OG_STRUCTURAL_CHARS, reserved = .OG_RESERVED_NAMES,
                ext = .OG_FASTA_EXT),
  fasta_read = fasta_read,
  subset = subset_block,
  protein = prot,
  ref = ref_block,
  scan = scan_block,
  names = name_block,
  filenames = fn_block,
  batch = batch_block,
  estimate = est,
  pairs = pair_block,
  rbh = rbh_block,
  write = write_block,
  loc = loc_block,
  read = read_block,
  hog = hog_block,
  cross = cc_block,
  convert = convert_block,
  family = fam_block
)

jsonlite::write_json(res, out_json, auto_unbox = TRUE, pretty = TRUE,
                     digits = NA, null = "null", na = "null")
cat("written:", out_json, "\n")
