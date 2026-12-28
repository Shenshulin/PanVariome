## Module B Phase 6 黄金值：HMMER domtblout/tblout -> 序列级结果
##
## 目的：把 R/hmmer_family.R 的解析与分级结果固化成 JSON，供 Python 侧逐字段
##       比对。只覆盖**纯函数**（解析 / 聚合 / 分级），不跑 hmmsearch —— 原始
##       domtblout 由真实 HMMER 3.4 生成，两边读同一份文件。
##
## 用法：
##   Rscript make_golden_hmmer.R <domtblout> <tblout> <model_name> <model_len> <out.json>
##
## 环境说明：R 在中文 Windows 下默认按本地代码页读文件，UTF-8 的 domtblout 会被
## `.pv_safe_text()` 洗成空串（表现为 n_rows = 0）。这里只覆盖**读取编码**，
## 判定逻辑完全用 R 原实现，不修改 R 项目源码。

rproj <- Sys.getenv("PANVAR_R_PROJECT", "D:/syri/syri_suite")

## R 在 C locale 下 source(encoding="UTF-8") 会在中文注释处解析失败，
## 与 make_golden_struct.R 同做法：显式按 UTF-8 解析后 eval。
load_r <- function(f) {
  eval(parse(text = readLines(f, encoding = "UTF-8", warn = FALSE), encoding = "UTF-8"),
       envir = globalenv())
}
load_r(file.path(rproj, "R", "hmmer_family.R"))

.hf_lines <- function(path) {
  if (!file.exists(path)) return(character(0))
  tryCatch(readLines(path, warn = FALSE, encoding = "UTF-8"),
           error = function(e) character(0))
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) {
  stop("用法: Rscript make_golden_hmmer.R <domtblout> <tblout> <model_name> <model_len> <out.json>")
}
dom_path <- args[[1]]
tbl_path <- args[[2]]
model_name <- args[[3]]
model_len <- as.integer(args[[4]])
out_path <- args[[5]]

tp <- hf_parse_tblout(tbl_path)
dp <- hf_parse_domtblout(dom_path)
if (length(dp$errors)) cat("domtblout 警告：", paste(dp$errors, collapse = "; "), "\n")

params <- hf_normalize_params(hf_default_params())$params

z <- hf_build_hits(
  tp$table, dp$table,
  species = "sp",
  model_file = "model.hmm",
  model_name = model_name,
  model_lengths = setNames(model_len, model_name),
  params = params,
  raw_output = "",
  source_fasta = ""
)

seq <- z$sequence_hits
## 用 hf_build_hits 返回的 domain_hits：列名已规范成 hmm_start/ali_start，
## 且已带 span / coverage（函数内部第一步就调了 hf_add_domain_coverage）。
dom <- z$domain_hits

pick <- function(df, cols) {
  keep <- intersect(cols, names(df))
  lapply(keep, function(nm) {
    v <- df[[nm]]
    if (is.numeric(v)) v else as.character(v)
  }) -> vals
  names(vals) <- keep
  vals
}

seq_cols <- c("protein_id", "model_name", "model_length", "protein_length",
              "full_evalue", "full_score", "full_bias", "best_dom_evalue",
              "best_dom_score", "n_domains", "hmm_coverage", "protein_coverage",
              "hmm_coverage_max_domain", "protein_coverage_max_domain",
              "max_domain_bit_score", "min_dom_i_evalue",
              "significant", "evidence_level")
dom_cols <- c("target_name", "query_name", "domain_index", "domain_of",
              "hmm_start", "hmm_end", "ali_start", "ali_end",
              "full_evalue", "dom_c_evalue", "dom_i_evalue", "dom_score",
              "hmm_span", "protein_span", "hmm_coverage", "protein_coverage")

seq_l <- pick(seq, seq_cols)
dom_l <- pick(dom, dom_cols)

out <- list(
  source = list(domtblout = dom_path, tblout = tbl_path,
                model_name = model_name, model_length = model_len,
                r_version = R.version.string,
                n_seq = nrow(seq), n_dom = nrow(dom)),
  params = list(full_evalue = params$full_evalue,
                dom_evalue = params$dom_evalue,
                partial_dom_evalue = params$partial_dom_evalue,
                min_hmm_coverage = params$min_hmm_coverage,
                min_protein_coverage = params$min_protein_coverage),
  seq = seq_l,
  dom = dom_l
)

jsonlite::write_json(out, out_path, auto_unbox = TRUE, digits = NA, pretty = TRUE)
cat("wrote", out_path, "| seq", nrow(seq), "| dom", nrow(dom), "\n")
