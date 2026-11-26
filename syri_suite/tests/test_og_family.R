## =============================================================================
##  test_og_family.R  --  参考基因家族锚定的 RBH 鉴定（本地版）
##
##  用法（在 syri_suite 目录下）：
##    Rscript tests/test_og_family.R
##
##  全部是纯函数 / 静态断言，不跑 DIAMOND、不依赖 orthologr 是否装好。
##  （G 段会调 og_local_submit 看 task.json；引擎不可用时自动 SKIP。）
##  真正的双向比对端到端由 scripts/og_local_worker.R + 实机验证覆盖。
## =============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

base_dir <- normalizePath(".")
setwd(base_dir)
source("R/og_local.R",  encoding = "UTF-8")   # 提供 %||% 与引擎函数
source("R/og_family.R", encoding = "UTF-8")

PASS <- 0L; FAIL <- 0L; SKIP <- 0L
chk <- function(label, cond, extra = "") {
  ok <- isTRUE(cond)
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  cat(sprintf("  [%s] %s %s\n", if (ok) "PASS" else "FAIL", label,
              if (nzchar(extra)) paste0("(", extra, ")") else ""))
}
skip <- function(label, why) {
  SKIP <<- SKIP + 1L
  cat(sprintf("  [SKIP] %s (%s)\n", label, why))
}

tmp <- file.path(tempdir(), "og_family_test")
unlink(tmp, recursive = TRUE)
dir.create(tmp, recursive = TRUE, showWarnings = FALSE)

write_fa <- function(path, lines) writeLines(lines, path, useBytes = TRUE)

## =============================================================================
cat("\n== A. 参考文件校验 og_family_validate_ref ==\n")
## =============================================================================
prot_fa <- file.path(tmp, "ref_protein.faa")
write_fa(prot_fa, c(
  ">R1 family member one", "MKVLAAGIVGLNLGGPETLEDVRPEKLMQWFDRS",
  ">R2 family member two", "MKWVTFISLLFLFSSAYSRGVFRRDAHKSEVAHRFK",
  ">R3 family member three", "MADAAPRRLVLLVLAAWLLGAPARDPYFKQGVL"))

r <- og_family_validate_ref(prot_fa)
chk("正常蛋白 ref 通过", isTRUE(r$ok))
chk("正常蛋白 ref 读出 3 条", identical(r$n_seq, 3L), paste(r$n_seq))
chk("正常蛋白 ref ID 唯一", identical(r$ids, c("R1", "R2", "R3")))
chk("正常蛋白 ref 不判为核酸", isFALSE(r$nucleic))
chk("正常蛋白 ref 给出条数提示", any(grepl("3 条", r$warnings, fixed = TRUE)))

nuc_fa <- file.path(tmp, "ref_nucleic.fna")
write_fa(nuc_fa, c(">N1", "ACGTACGTACGTACGTACGTACGTACGTACGTACGT",
                   ">N2", "TTTTGGGGCCCCAAAATTTTGGGGCCCCAAAA"))
r <- og_family_validate_ref(nuc_fa)
chk("核酸 ref 被拦下", !isTRUE(r$ok))
chk("核酸 ref 报错含「核酸」", any(grepl("核酸", r$errors, fixed = TRUE)))
chk("核酸 ref 标记为核酸", isTRUE(r$nucleic))

dup_fa <- file.path(tmp, "ref_dup.faa")
write_fa(dup_fa, c(">R1", "MKVLAAGIVGLNLGGPETLEDVRPEKLMQWFDRS",
                   ">R1", "MKWVTFISLLFLFSSAYSRGVFRRDAHKSEVAHRFK"))
r <- og_family_validate_ref(dup_fa)
chk("重复 ID 被拦下", !isTRUE(r$ok))
chk("重复 ID 报错含「重复」", any(grepl("重复", r$errors, fixed = TRUE)))

r <- og_family_validate_ref(file.path(tmp, "nope.faa"))
chk("文件不存在被拦下", !isTRUE(r$ok))

notfa <- file.path(tmp, "not_fasta.txt")
write_fa(notfa, c("this is not fasta", "just some text"))
r <- og_family_validate_ref(notfa)
chk("非 FASTA 被拦下", !isTRUE(r$ok))
chk("非 FASTA 报错含 FASTA", any(grepl("FASTA", r$errors, fixed = TRUE)))

blank_fa <- file.path(tmp, "ref_blank.faa")
write_fa(blank_fa, c(">B1", "", ">B2", "MKVLAAGIVGLNLGGPETLEDVRPEKLMQWFDRS"))
r <- og_family_validate_ref(blank_fa)
chk("有空序列时仍通过（只给警告）", isTRUE(r$ok))
chk("空序列给出警告", any(grepl("空序列", r$warnings, fixed = TRUE)))

## =============================================================================
cat("\n== B. 蛋白/核酸判定 og_fasta_is_protein ==\n")
## =============================================================================
chk("典型蛋白不判为核酸", !isTRUE(og_fasta_is_protein(prot_fa)$nucleic))
chk("纯 ACGT 判为核酸", isTRUE(og_fasta_is_protein(nuc_fa)$nucleic))
chk("空文件不误判", !isTRUE(og_fasta_is_protein(file.path(tmp, "empty.faa"))$nucleic))

## =============================================================================
cat("\n== C. 抽序列 og_fasta_subset ==\n")
## =============================================================================
sub_fa <- file.path(tmp, "sub.faa")
write_fa(sub_fa, c(">a some description here", "MKVLAAGIVGL", ">b", "MKWV", ">c", "AAAA"))
sub_out <- file.path(tmp, "sub_out.faa")
s <- og_fasta_subset(sub_fa, c("a", "c", "zz"), sub_out)
chk("抽序列返回 ok", isTRUE(s$ok))
chk("写出 2 条", identical(s$n_written, 2L), paste(s$n_written))
chk("缺失 1 个 ID", identical(s$n_missing, 1L), paste(s$n_missing))
ln <- readLines(sub_out, warn = FALSE)
chk("抽出的 header 只有 ID", identical(ln[1], ">a") && identical(ln[3], ">c"))
chk("抽出的序列正确", identical(ln[2], "MKVLAAGIVGL") && identical(ln[4], "AAAA"))
s0 <- og_fasta_subset(sub_fa, character(0), file.path(tmp, "sub_empty.faa"))
chk("空 ID 集合不报错", isTRUE(s0$ok) && identical(s0$n_written, 0L))

## =============================================================================
cat("\n== D. 判定 og_family_classify ==\n")
## =============================================================================
.bh <- function(q, s, pid = 90, qc = 90, qh = 90, ev = 1e-40, bits = 400, al = 200L) {
  data.frame(query_id = q, subject_id = s, perc_identity = pid,
             qcov = qc, qcovhsp = qh, evalue = ev, bit_score = bits,
             alig_length = al, stringsAsFactors = FALSE)
}
fwd <- do.call(rbind, list(
  .bh("R1", "G1", 95, 90, 90, 1e-50, 500, 220L),
  .bh("R2", "G2", 80, 85, 85, 1e-30, 300, 180L),
  .bh("R1", "G3", 60, 70, 70, 1e-20, 200, 150L),
  .bh("R3", "G4", 99, 95, 95, 1e-60, 600, 250L),
  .bh("R4", "G5", 20, 80, 80, 1e-5, 100, 100L)   # identity 不够，应被阈值挡掉
))
rev <- do.call(rbind, list(
  .bh("G1", "R1"),   # strict
  .bh("G2", "R1"),   # family（反向最佳落在家族内另一成员）
  .bh("G4", "R3")    # strict；G3 反向无命中 → forward_only
))
ref_ids <- c("R1", "R2", "R3")

h <- og_family_classify(fwd, rev, ref_ids, 30, 50, "family")
chk("family 模式输出 4 行", identical(NROW(h), 4L), paste(NROW(h)))
chk("12 列结构完整", identical(NCOL(h), 12L), paste(NCOL(h)))
chk("阈值挡掉 1 条正向命中", identical(attr(h, "n_filtered"), 1L))
cls <- setNames(h$rbh_class, h$gene_id)
chk("G1 = strict", identical(cls[["G1"]], "strict"))
chk("G2 = family", identical(cls[["G2"]], "family"))
chk("G3 = forward_only", identical(cls[["G3"]], "forward_only"))
chk("G4 = strict", identical(cls[["G4"]], "strict"))
ins <- setNames(h$in_set, h$gene_id)
chk("family 口径计入 G1/G2/G4", isTRUE(ins[["G1"]]) && isTRUE(ins[["G2"]]) && isTRUE(ins[["G4"]]))
chk("forward_only 不计入命中集", isFALSE(ins[["G3"]]))
chk("G2 的 best_ref_id = R1", identical(h$best_ref_id[h$gene_id == "G2"], "R1"))

hs <- og_family_classify(fwd, rev, ref_ids, 30, 50, "strict")
inss <- setNames(hs$in_set, hs$gene_id)
chk("strict 口径只计入 G1/G4", isTRUE(inss[["G1"]]) && isTRUE(inss[["G4"]]) &&
      isFALSE(inss[["G2"]]) && isFALSE(inss[["G3"]]))

## 2026-11-08 口径变更：默认多对多，同一基因可归入多个参考成员。
## many_to_many = FALSE 保留旧的一对一去重逻辑；两种口径都要有断言。
fwd_dup <- rbind(fwd, .bh("R2", "G1", 99, 95, 95, 1e-70, 900, 300L))
hd <- og_family_classify(fwd_dup, rev, ref_ids, 30, 50, "family")
chk("多对多：G1 保留 2 条 (基因, 参考成员) 关系",
    identical(sum(hd$gene_id == "G1"), 2L), paste(sum(hd$gene_id == "G1")))
chk("多对多：两条关系分别指向 R1 / R2",
    identical(sort(hd$ref_id[hd$gene_id == "G1"]), c("R1", "R2")))
chk("多对多：相对反向最佳参考是 strict、另一成员是 family",
    identical(setNames(hd$rbh_class, hd$ref_id)[["R1"]], "strict") &&
      identical(setNames(hd$rbh_class, hd$ref_id)[["R2"]], "family"))
## 重复的 (gene, ref) 对仍必须去掉，否则 matrix.tsv 计数会虚增
fwd_dup2 <- rbind(fwd_dup, .bh("R1", "G1", 95, 90, 90, 1e-50, 500, 220L))
hd2 <- og_family_classify(fwd_dup2, rev, ref_ids, 30, 50, "family")
chk("多对多：重复的 (gene, ref) 对只算一次",
    identical(sum(hd2$gene_id == "G1" & hd2$ref_id == "R1"), 1L))
## 旧的去重口径：计入命中集 → strict > family > forward_only → bitscore，
## 所以 strict(500) 会压过 family(900)，等级优先于分数（设计如此）。
hd1 <- og_family_classify(fwd_dup, rev, ref_ids, 30, 50, "family", FALSE)
chk("many_to_many=FALSE 时 G1 只留 1 行",
    identical(sum(hd1$gene_id == "G1"), 1L))
chk("many_to_many=FALSE 保留等级更高的 strict 命中",
    identical(hd1$rbh_class[hd1$gene_id == "G1"], "strict") &&
      identical(hd1$bitscore[hd1$gene_id == "G1"], 500))

## 默认附加阈值 0/0：正向只按 E 值收，低 identity 的命中不该被砍
h_lo <- og_family_classify(fwd, rev, ref_ids, 0, 0, "family")
chk("默认 0/0 不过滤低 identity 命中",
    "G5" %in% h_lo$gene_id && identical(attr(h_lo, "n_filtered"), 0L))
chk("默认 0/0 时低 identity 命中仍标 forward_only（不计入命中集）",
    identical(h_lo$rbh_class[h_lo$gene_id == "G5"], "forward_only") &&
      isFALSE(h_lo$in_set[h_lo$gene_id == "G5"]))

he <- og_family_classify(.bh("X", "Y")[0, , drop = FALSE], NULL, ref_ids)
chk("空正向表返回 0 行 12 列", identical(NROW(he), 0L) && identical(NCOL(he), 12L))
chk("空正向表 n_filtered=0", identical(attr(he, "n_filtered"), 0L))
ht <- og_family_classify(fwd, rev, ref_ids, 99, 99, "family")
chk("全被阈值挡掉时返回 0 行", identical(NROW(ht), 0L))
chk("全被阈值挡掉时 n_filtered=5", identical(attr(ht, "n_filtered"), 5L))

## =============================================================================
cat("\n== E. 汇总 / 矩阵 ==\n")
## =============================================================================
hits <- cbind(data.frame(genome = rep("S1", NROW(h)), stringsAsFactors = FALSE), h)
rownames(hits) <- NULL
per <- list(list(genome = "S1", ok = TRUE, error = "",
                 n_gene_total = 20L, n_forward_bh = 5L, n_reverse_bh = 3L,
                 n_filtered = 1L, seconds = 1.25, fasta = NULL))
sm <- og_family_summary(hits, "S1", per)
chk("summary 1 行", identical(NROW(sm), 1L))
chk("summary n_hit=3", identical(sm$n_hit[1], 3L), paste(sm$n_hit[1]))
chk("summary n_strict=2", identical(sm$n_strict[1], 2L), paste(sm$n_strict[1]))
chk("summary n_family=1", identical(sm$n_family[1], 1L), paste(sm$n_family[1]))
chk("summary n_forward_only=1", identical(sm$n_forward_only[1], 1L))
chk("summary n_filtered=1", identical(sm$n_filtered[1], 1L))
chk("summary family_present=TRUE", isTRUE(sm$family_present[1]))
chk("summary ok=TRUE", isTRUE(sm$ok[1]))

mt <- og_family_matrix(hits, "S1", ref_ids)
chk("matrix 1 行 4 列", identical(dim(mt), c(1L, 4L)))
chk("matrix 首列 genome", identical(names(mt)[1], "genome"))
chk("matrix R1/R2/R3 各 1、1、1",
    identical(unname(unlist(mt[1, 2:4])), c(1L, 1L, 1L)),
    paste(unlist(mt[1, 2:4]), collapse = "/"))
## 参考 ID 恰好叫 genome 时不能覆盖第一列
mt2 <- og_family_matrix(hits, "S1", c("genome", "R2"))
chk("参考 ID 撞名 genome 时列名去重", identical(names(mt2)[1], "genome") &&
      !anyDuplicated(names(mt2)))

## 多对多：G1 同时归入 R1（strict）与 R2（family）
hits_m2m <- cbind(data.frame(genome = rep("S1", NROW(hd)), stringsAsFactors = FALSE), hd)
rownames(hits_m2m) <- NULL
per_m2m <- list(list(genome = "S1", ok = TRUE, error = "",
                     n_gene_total = 20L, n_forward_bh = 6L, n_reverse_bh = 3L,
                     n_filtered = 1L, seconds = 1.25, fasta = NULL))
sm2m <- og_family_summary(hits_m2m, "S1", per_m2m)
chk("多对多 summary n_hit 是唯一基因数 3", identical(sm2m$n_hit[1], 3L),
    paste(sm2m$n_hit[1]))
chk("多对多 summary n_pair 是关系数 4", identical(sm2m$n_pair[1], 4L),
    paste(sm2m$n_pair[1]))
mt2m <- og_family_matrix(hits_m2m, "S1", ref_ids)
chk("多对多 matrix 同一基因可落在多列：R1=1 / R2=2 / R3=1",
    identical(as.integer(unlist(mt2m[1, 2:4])), c(1L, 2L, 1L)),
    paste(unlist(mt2m[1, 2:4]), collapse = "/"))
chk("多对多 matrix 各列之和 = 关系数 4",
    identical(sum(as.integer(unlist(mt2m[1, 2:4]))), 4L))

## =============================================================================
cat("\n== F. 写盘 + 读回 round-trip ==\n")
## =============================================================================
p <- list(eval = "1E-5", threads = 2L, min_identity = 30, min_qcov = 50,
          max_targets = 10000, sensitivity = "fast", rbh_mode = "family")
st <- list(orthologr = "0.4.3", diamond_version = "2.2.8")
fo <- hits[hits$rbh_class == "forward_only", , drop = FALSE]
report <- list(mode = "family", n_hit_total = 3L)
out_dir <- file.path(tmp, "Results_family")
og_family_write(hits, sm, mt, fo, per, p, list(), ref_ids, st, report, out_dir)

for (f in c("hits.tsv", "summary.tsv", "matrix.tsv", "forward_only.tsv",
            "hits_all.faa", "METHODS.txt", "run_report.json", "hits"))
  chk(paste0("产物存在: ", f), file.exists(file.path(out_dir, f)))

res <- og_family_read_results(tmp)
chk("read_results 返回非 NULL", !is.null(res))
chk("读回 hits 行数一致", identical(NROW(res$hits), NROW(hits)))
chk("读回 summary 1 行", identical(NROW(res$summary), 1L))
chk("读回 matrix 4 列", identical(NCOL(res$matrix), 4L))
chk("读回 forward_only 1 行", identical(NROW(res$forward_only), 1L))
chk("METHODS 含 orthologr 版本", grepl("orthologr 0.4.3", res$methods, fixed = TRUE))
chk("METHODS 含三级判定说明", grepl("forward_only", res$methods, fixed = TRUE))
rr <- paste(readLines(file.path(out_dir, "run_report.json"), warn = FALSE), collapse = "")
chk("run_report.json 含 mode=family", grepl('"mode": "family"', rr, fixed = TRUE) ||
      grepl('"mode":"family"', rr, fixed = TRUE))
chk("无结果目录时返回 NULL", is.null(og_family_read_results(file.path(tmp, "nothing"))))

## =============================================================================
cat("\n== G. submit 的 task.json 字段（mode / ref_path / params）==\n")
## =============================================================================
eng <- tryCatch(og_local_status(), error = function(e) list(ok = FALSE, error = conditionMessage(e)))
if (!isTRUE(eng$ok)) {
  skip("og_local_submit task.json", "本机引擎不可用")
} else {
  ## app_dir 故意指向一个没有 scripts/ 的目录：worker 检查会失败、不会起后台进程，
  ## 但 task.json 已经写好，正好用来验证字段而没有任何副作用。
  fake_app <- file.path(tmp, "fake_app")
  dir.create(fake_app, recursive = TRUE, showWarnings = FALSE)
  job <- file.path(tmp, "job_family")
  sub <- og_local_submit(
    paths = prot_fa, species = "S1", job_dir = job, app_dir = fake_app,
    threads = 2L, mode = "family", ref_path = prot_fa,
    params = list(min_identity = 35, min_qcov = 60, rbh_mode = "strict"))
  chk("worker 缺失时 submit 返回 ok=FALSE（符合预期）", !isTRUE(sub$ok))
  tp <- file.path(job, "task.json")
  chk("task.json 已写出", file.exists(tp))
  tk <- jsonlite::fromJSON(tp, simplifyVector = FALSE)
  chk("task.json mode=family", identical(tk$mode, "family"))
  chk("task.json ref_path 非空", nzchar(tk$ref_path %||% ""))
  chk("task.json out_dir=Results_family",
      grepl("Results_family", tk$out_dir, fixed = TRUE))
  chk("task.json params 透传", identical(as.character(tk$params$rbh_mode), "strict") &&
        identical(as.numeric(tk$params$min_identity), 35))

  job2 <- file.path(tmp, "job_avsa")
  sub2 <- og_local_submit(
    paths = prot_fa, species = "S1", job_dir = job2, app_dir = fake_app,
    threads = 2L)
  tk2 <- jsonlite::fromJSON(file.path(job2, "task.json"), simplifyVector = FALSE)
  chk("默认 mode=all_vs_all", identical(tk2$mode, "all_vs_all"))
  chk("默认 out_dir=Results_local", grepl("Results_local", tk2$out_dir, fixed = TRUE))
  chk("未知 mode 被拒", !isTRUE(og_local_submit(
    paths = prot_fa, species = "S1", job_dir = file.path(tmp, "job_bad"),
    app_dir = fake_app, mode = "nope")$ok))
}

## =============================================================================
cat("\n== H. 源码静态断言（接线不被改回去）==\n")
## =============================================================================
read_src <- function(p) paste(readLines(p, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
gl  <- read_src("global.R")
wr  <- read_src("scripts/og_local_worker.R")
md  <- read_src("R/og_module.R")
lo  <- read_src("R/og_local.R")
fam <- read_src("R/og_family.R")

chk("global.R 在 og_local.R 之后 source og_family.R",
    regexpr("R/og_local.R", gl, fixed = TRUE)[1] < regexpr("R/og_family.R", gl, fixed = TRUE)[1])
chk("global.R 在 og_module.R 之前 source og_family.R",
    regexpr("R/og_family.R", gl, fixed = TRUE)[1] < regexpr("R/og_module.R", gl, fixed = TRUE)[1])
chk("worker source 了 og_family.R", grepl('"R", "og_family.R"', wr, fixed = TRUE))
chk("worker 按 task$mode 分派 family", grepl('task$mode %||% "all_vs_all", "family"', wr, fixed = TRUE))
chk("worker family 分支调 og_family_compute", grepl("og_family_compute(", wr, fixed = TRUE))
chk("og_local_submit 有 mode/ref_path/params",
    grepl('mode = "all_vs_all", ref_path = NULL', lo, fixed = TRUE))
chk("family 输出到 Results_family", grepl('"Results_family"', lo, fixed = TRUE))
chk("og_family.R 不含 Shiny 代码", !grepl("shiny::", fam, fixed = TRUE))
## 2026-11-08 口径：正向全命中（参考可对应多个基因）+ 反向唯一最佳 + 多对多
chk("定义了 og_family_hits（DIAMOND 原始全命中）",
    grepl("og_family_hits <- function", fam, fixed = TRUE) &&
      grepl("orthologr::diamond(", fam, fixed = TRUE))
chk("正向调用 og_family_hits（不再按 query 取最佳）",
    grepl("og_family_hits(ref_work, g_work[i], d, p, log)", fam, fixed = TRUE) &&
      !grepl("og_family_bh(ref_work", fam, fixed = TRUE))
chk("反向仍用 og_family_bh 按候选基因取唯一最佳",
    grepl("og_family_bh(cand_fa, ref_work, d, p, log)", fam, fixed = TRUE))
chk("classify 默认 many_to_many = TRUE",
    grepl("many_to_many = TRUE) {", fam, fixed = TRUE))
chk("参数默认 identity/qcov = 0（正向只按 E 值收）",
    grepl("min_identity = 0, min_qcov = 0", fam, fixed = TRUE))
chk("report 的 n_hit_total 按基因去重",
    grepl("length(unique(as.character(hits$gene_id[hits$in_set])))", fam, fixed = TRUE))
chk("METHODS 写明正向不取唯一最佳",
    grepl("不按 query 只取最佳", fam, fixed = TRUE))

chk("og_module.R 有模式切换", grepl('"og_mode"', md, fixed = TRUE))
chk("og_module.R 有参考文件输入", grepl('"og_ref"', md, fixed = TRUE))
chk("og_module.R 有家族检索结果页签", grepl("家族检索结果", md, fixed = TRUE))
chk("og_module.R 有 .finish_family", grepl(".finish_family <- function", md, fixed = TRUE))
chk("family 完成时不走 og_convert_result",
    grepl('if (identical(st$mode, "family")) .finish_family() else .convert_local()',
          md, fixed = TRUE))
## 2026-11-08 口径变更：family 结果按要求可载入 ② 供 ③–⑧ 分析。
## 红线收窄为「完成时不直接写 rv$gc / rv$og」——只允许挂一个指针 rv$family_last，
## 真正的转换发生在 ② 页的 pg_bridge_family()，且结果带 source 标记。
## 顺带修掉一个假断言：原来用 !grepl("rv$gc <- ") 却没写 fixed=TRUE，正则里 $ 是
## 行尾锚点，"rv$gc <- " 永远匹配不到，这条检查此前恒为真。
.fam_seg <- substr(md, regexpr(".finish_family <- function", md, fixed = TRUE)[1],
                   regexpr("## ---- 取结果 + 转换（本机）", md, fixed = TRUE)[1])
chk("D4：family 完成时不直接写 rv$gc / rv$og（只挂 rv$family_last）",
    !grepl("rv$gc <- ", .fam_seg, fixed = TRUE) &&
      !grepl("rv$og <- ", .fam_seg, fixed = TRUE) &&
      grepl("rv$family_last", .fam_seg, fixed = TRUE))
chk("7 个下载按钮已注册",
    sum(vapply(c("og_dl_hits", "og_dl_summary", "og_dl_matrix", "og_dl_forward_only",
                 "og_dl_fasta", "og_dl_methods", "og_dl_report"),
               function(k) grepl(paste0('"', k, '"'), md, fixed = TRUE), logical(1))) == 7L)
chk("远端模式拦截家族检索", grepl("参考基因家族检索只在本机引擎", md, fixed = TRUE))
vl <- read_src("R/og_validate.R")
chk("family 阈值放宽到 1 个物种在 og_validate.R 定义",
    grepl("min_species[[:space:]]*=[[:space:]]*1L", vl))
chk(".OG_FAMILY_LIMITS 三项规模上限为 Inf",
    grepl("max_seqs_per_file[[:space:]]*=[[:space:]]*Inf", vl) &&
      grepl("max_total_seqs[[:space:]]*=[[:space:]]*Inf", vl) &&
      grepl("max_bytes_file[[:space:]]*=[[:space:]]*Inf", vl))
chk("og_module.R family 分支使用 .OG_FAMILY_LIMITS",
    grepl("limits <- if (is_fam) .OG_FAMILY_LIMITS else .OG_LIMITS", md, fixed = TRUE))
chk("og_module.R family 模式关闭全对全耗时外推",
    grepl("estimate = !is_fam", md, fixed = TRUE))
chk("og_validate_inputs 有 estimate 参数且仅 TRUE 时外推",
    grepl("estimate = TRUE) {", vl, fixed = TRUE) &&
      grepl("isTRUE(estimate) && n_total > 0", vl, fixed = TRUE))
chk("all_vs_all 默认上限未被改动",
    grepl("max_seqs_per_file = 5000L", vl, fixed = TRUE) &&
      grepl("max_total_seqs    = 30000L", vl, fixed = TRUE))

## =============================================================================
cat(sprintf("\n==== 通过 %d / 失败 %d / 跳过 %d ====\n", PASS, FAIL, SKIP))
if (FAIL > 0L) quit(save = "no", status = 1L)
