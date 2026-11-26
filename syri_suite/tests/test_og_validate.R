## =============================================================================
##  test_og_validate.R  --  FASTA 输入校验层测试
##
##  用法（在 syri_suite 目录下）：
##    Rscript tests/test_og_validate.R
##
##  重点覆盖三件事：
##    1) header 粘连必须被拦住 —— 这一条漏掉会让 diamond 建库静默卡死；
##    2) 正常输入不能被误杀（避免校验层变成阻断层）；
##    3) 阈值与提示的边界（超规模、重复物种名、非法物种名）。
## =============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

base_dir <- normalizePath(".")
setwd(base_dir)
source("R/og_validate.R", encoding = "UTF-8")

PASS <- 0L; FAIL <- 0L
chk <- function(label, cond, extra = "") {
  ok <- isTRUE(cond)
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  cat(sprintf("  [%s] %s %s\n", if (ok) "PASS" else "FAIL", label,
              if (nzchar(extra)) paste0("(", extra, ")") else ""))
}

td <- file.path(tempdir(), "ogval_test")
unlink(td, recursive = TRUE)
dir.create(td, recursive = TRUE, showWarnings = FALSE)

## 写一个 FASTA；末尾是否带换行可控（粘连测试要用）
## 必须用 writeBin 写纯 "\n"：Windows 上 writeLines 会写 "\r\n"，
## 去掉末尾的 \n 后残留 \r 仍被 readLines 当换行，模拟不出真实的 cat 拼接现场
wr_fa <- function(name, seqs, trailing_nl = TRUE, header_prefix = ">") {
  p <- file.path(td, name)
  txt <- unlist(lapply(names(seqs), function(id) {
    c(paste0(header_prefix, id), seqs[[id]])
  }))
  body <- paste0(paste(txt, collapse = "\n"), if (trailing_nl) "\n" else "")
  writeBin(charToRaw(enc2utf8(body)), p)
  p
}

set.seed(11)
aa <- strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1]]
rand_seq <- function(n) paste(sample(aa, n, replace = TRUE), collapse = "")

## ---------------------------------------------------------------- 正常输入
cat("\n== 正常输入 ==\n")
f1 <- wr_fa("spA.faa", list(g1 = rand_seq(120), g2 = rand_seq(150), g3 = rand_seq(90)))
f2 <- wr_fa("spB.faa", list(g4 = rand_seq(110), g5 = rand_seq(130)))

r1 <- og_validate_fasta(f1)
chk("单文件校验通过", r1$ok, paste(r1$errors, collapse = ";"))
chk("序列数正确 = 3", identical(r1$info$n_seq, 3L), r1$info$n_seq)
chk("长度均值 ≈ 120", abs(r1$info$len_mean - 120) < 1, round(r1$info$len_mean, 1))
chk("最短/最长正确", r1$info$len_min == 90L && r1$info$len_max == 150L,
    paste(r1$info$len_min, r1$info$len_max))
chk("sha256 已计算", nzchar(r1$info$sha256 %||% ""), substr(r1$info$sha256, 1, 12))
chk("无重复 ID", r1$info$n_dup == 0L)
chk("未被标记为粘连", isFALSE(r1$info$glued))

batch <- og_validate_inputs(c(f1, f2), species = c("BnaA", "BnaC"), threads = 2)
chk("批量校验通过", batch$ok, paste(batch$errors, collapse = ";"))
chk("物种名保留", identical(batch$species, c("BnaA", "BnaC")))
chk("总序列数 = 5", batch$totals$n_seq == 5L, batch$totals$n_seq)
chk("正常输入无阻断", length(batch$errors) == 0L)
chk("有耗时预估提示", any(grepl("预计计算耗时", batch$warnings)), 
    paste(batch$warnings, collapse = "|"))

## 文件名推断物种名
batch2 <- og_validate_inputs(c(f1, f2), species = c("", ""))
chk("物种名可由文件名推断", identical(batch2$species, c("spA", "spB")),
    paste(batch2$species, collapse = ","))

## ------------------------------------------------------- header 粘连（核心）
cat("\n== header 粘连（最关键） ==\n")
glued <- file.path(td, "glued.faa")
## 手工构造：第二条 header 粘在上一条序列尾部
writeLines(c(">g1", paste0(rand_seq(50), ">g2"), rand_seq(60), ">g3", rand_seq(40)), glued)

rg <- og_validate_fasta(glued)
chk("粘连被拒绝", isFALSE(rg$ok))
chk("被标记 glued=TRUE", isTRUE(rg$info$glued))
chk("报出问题行号", length(rg$info$glued_at) > 0L,
    paste(rg$info$glued_at, collapse = ","))
chk("错误文案提到 diamond 卡死", any(grepl("diamond", rg$errors)),
    substr(paste(rg$errors, collapse = "|"), 1, 60))

## cat 拼接现场：第一个文件无末尾换行
p1 <- wr_fa("cat_a.faa", list(a1 = rand_seq(40)), trailing_nl = FALSE)
p2 <- wr_fa("cat_b.faa", list(b1 = rand_seq(40)), trailing_nl = TRUE)
joined <- file.path(td, "joined.faa")
writeBin(c(readBin(p1, "raw", n = file.size(p1)),
           readBin(p2, "raw", n = file.size(p2))), joined)
rj <- og_validate_fasta(joined)
chk("cat 拼接缺换行 -> 拒绝", isFALSE(rj$ok))
chk("cat 拼接 -> glued=TRUE", isTRUE(rj$info$glued))

## ---------------------------------------------------------------- 结构错误
cat("\n== 其他结构错误 ==\n")
empty <- file.path(td, "empty.faa"); file.create(empty)
re <- og_validate_fasta(empty)
chk("空文件被拒绝", isFALSE(re$ok), paste(re$errors, collapse = ";"))

notfa <- file.path(td, "not.faa"); writeLines(c("MKAVL", "MKAVL"), notfa)
rn <- og_validate_fasta(notfa)
chk("首行不是 > 被拒绝", isFALSE(rn$ok), substr(paste(rn$errors, collapse = ";"), 1, 40))

dup <- wr_fa("dup.faa", list(d1 = rand_seq(50), d1 = rand_seq(60)))
## 上面的 list 同名会被覆盖，手工构造重复
writeLines(c(">d1", rand_seq(50), ">d1", rand_seq(60)), dup)
rd <- og_validate_fasta(dup)
chk("重复序列 ID 被拒绝", isFALSE(rd$ok))
chk("重复数统计 = 1", rd$info$n_dup == 1L, rd$info$n_dup)

digit <- file.path(td, "digit.faa")
writeLines(c(">s1", paste0(rand_seq(30), "123"), ">s2", rand_seq(30)), digit)
rdi <- og_validate_fasta(digit)
chk("序列区出现数字被拒绝", isFALSE(rdi$ok))
chk("记录了非法字符", rdi$info$n_bad > 0L, rdi$info$n_bad)

nofile <- og_validate_fasta(file.path(td, "no_such.faa"))
chk("文件不存在被拒绝", isFALSE(nofile$ok))

## ---------------------------------------------------------------- 仅警告
cat("\n== 仅警告，不阻断 ==\n")
amb <- file.path(td, "amb.faa")
writeLines(c(">a1", paste0(rand_seq(40), "XXBZ"), ">a2", rand_seq(40)), amb)
ra <- og_validate_fasta(amb)
chk("模糊残基 X/B/Z 不阻断", isTRUE(ra$ok), paste(ra$errors, collapse = ";"))
chk("模糊残基给出警告", any(grepl("模糊残基", ra$warnings)),
    paste(ra$warnings, collapse = "|"))
chk("模糊残基被计数", sum(ra$info$amb_chars) == 4L, sum(ra$info$amb_chars))

emptyseq <- file.path(td, "emptyseq.faa")
writeLines(c(">e1", ">e2", rand_seq(50)), emptyseq)
rs <- og_validate_fasta(emptyseq)
chk("空序列仅警告", isTRUE(rs$ok), paste(rs$errors, collapse = ";"))
chk("空序列被计数", rs$info$n_empty_seq == 1L, rs$info$n_empty_seq)

short <- file.path(td, "short.faa")
writeLines(c(">s1", "MKAVL", ">s2", rand_seq(100)), short)
rsh <- og_validate_fasta(short)
chk("短序列仅警告", isTRUE(rsh$ok), paste(rsh$errors, collapse = ";"))
chk("短序列提示存在", any(grepl("短于 30", rsh$warnings)),
    paste(rsh$warnings, collapse = "|"))

## ---------------------------------------------------------------- 物种名
cat("\n== 物种名 ==\n")
chk("正常物种名通过", og_check_species_name("BnaA01")$ok)
chk("含空格被拒绝", !og_check_species_name("Bna A01")$ok)
chk("中文被拒绝", !og_check_species_name("油菜")$ok)
chk("保留名 Total 被拒绝", !og_check_species_name("Total")$ok)
chk("保留名 orthogroup 大小写不敏感被拒绝", !og_check_species_name("orthogroup")$ok)
chk("超长被拒绝", !og_check_species_name(paste(rep("a", 50), collapse = ""))$ok)
chk("空名被拒绝", !og_check_species_name("")$ok)

dupname <- og_validate_inputs(c(f1, f2), species = c("BnaA", "bnaa"))
chk("物种重名（大小写不敏感）被拒绝", isFALSE(dupname$ok))
chk("重名提示指出两个文件", any(grepl("物种名重复", dupname$errors)),
    substr(paste(dupname$errors, collapse = "|"), 1, 50))

one <- og_validate_inputs(f1, species = "BnaA")
chk("单物种被拒绝", isFALSE(one$ok), paste(one$errors, collapse = ";"))

badname <- og_validate_inputs(c(f1, f2), species = c("Bna A", "BnaC"))
chk("非法物种名被拒绝", isFALSE(badname$ok))

## ---------------------------------------------------------------- 规模边界
cat("\n== 规模边界 ==\n")
many <- wr_fa("many.faa", setNames(lapply(1:20, function(i) rand_seq(50)),
                                   paste0("m", 1:20)))
rlim <- og_validate_fasta(many, limits = modifyList(.OG_LIMITS, list(max_seqs_per_file = 10L)))
chk("超单文件序列上限被拒绝", isFALSE(rlim$ok))
chk("提示为「序列数过多」", any(grepl("序列数过多", rlim$errors)),
    substr(paste(rlim$errors, collapse = "|"), 1, 40))

rtot <- og_validate_inputs(c(f1, f2), species = c("A", "B"),
                           limits = modifyList(.OG_LIMITS, list(max_total_seqs = 3L)))
chk("超总序列上限被拒绝", isFALSE(rtot$ok))

rthr <- og_validate_inputs(c(f1, f2), species = c("A", "B"),
                           threads = 64, max_threads = 2)
chk("线程超核数被拒绝", isFALSE(rthr$ok), paste(rthr$errors, collapse = ";"))

## ------------------------------------------- family 模式：不限制序列数 / 大小
cat("\n== family 模式阈值（不限制序列数与文件大小）==\n")

chk(".OG_FAMILY_LIMITS 单文件序列数无上限",
    identical(.OG_FAMILY_LIMITS$max_seqs_per_file, Inf))
chk(".OG_FAMILY_LIMITS 总序列数无上限",
    identical(.OG_FAMILY_LIMITS$max_total_seqs, Inf))
chk(".OG_FAMILY_LIMITS 单文件字节无上限",
    identical(.OG_FAMILY_LIMITS$max_bytes_file, Inf))
chk(".OG_FAMILY_LIMITS 允许 1 个物种",
    identical(.OG_FAMILY_LIMITS$min_species, 1L))
chk("family 阈值其余保护项与 all_vs_all 完全一致",
    identical(.OG_FAMILY_LIMITS$max_species, .OG_LIMITS$max_species) &&
      identical(.OG_FAMILY_LIMITS$min_seqs_per_file, .OG_LIMITS$min_seqs_per_file) &&
      identical(.OG_FAMILY_LIMITS$max_name_len, .OG_LIMITS$max_name_len))
chk("all_vs_all 默认仍保留 5000 / 30000 / 64MB 上限",
    identical(.OG_LIMITS$max_seqs_per_file, 5000L) &&
      identical(.OG_LIMITS$max_total_seqs, 30000L) &&
      identical(.OG_LIMITS$max_bytes_file, 64 * 1024^2))

## 复现用户现场：6 个全蛋白组，每个 5100 条（> 5000），合计 30600 条（> 30000）
mk_big <- function(name, prefix, n) {
  ids <- paste0(prefix, seq_len(n))
  txt <- paste0(">", ids, "\n", rep("MKAVL", n), "\n", collapse = "")
  p <- file.path(td, name)
  writeBin(charToRaw(txt), p)
  p
}
big_files <- vapply(LETTERS[1:6],
                    function(L) mk_big(paste0("big", L, ".faa"), L, 5100L),
                    character(1))

r_big_av <- og_validate_inputs(big_files, species = LETTERS[1:6], threads = 2)
chk("all_vs_all：5100×6 触发单文件与总数两条上限",
    any(grepl("序列数过多", r_big_av$errors)) &&
      any(grepl("序列总数过多", r_big_av$errors)),
    paste(r_big_av$errors, collapse = "|"))

r_big_fam <- og_validate_inputs(big_files, species = LETTERS[1:6], threads = 2,
                                limits = .OG_FAMILY_LIMITS, estimate = FALSE)
chk("family：5100×6 = 30600 条整批通过", isTRUE(r_big_fam$ok),
    paste(r_big_fam$errors, collapse = ";"))
chk("family：无「序列数过多 / 总数过多 / 文件过大」",
    !any(grepl("序列数过多|序列总数过多|文件过大", r_big_fam$errors)))
chk("family：总序列数统计正确 = 30600",
    identical(r_big_fam$totals$n_seq, 30600L),
    r_big_fam$totals$n_seq)
chk("family：estimate=FALSE 不产生全对全耗时外推",
    !any(grepl("预计计算耗时", r_big_fam$warnings)),
    paste(r_big_fam$warnings, collapse = "|"))

r_est_default <- og_validate_inputs(c(f1, f2), species = c("BnaA", "BnaC"), threads = 2)
chk("estimate 默认 TRUE 时仍给耗时提示（all_vs_all 不受影响）",
    any(grepl("预计计算耗时", r_est_default$warnings)))

one_fam <- og_validate_inputs(f1, species = "BnaA",
                              limits = .OG_FAMILY_LIMITS, estimate = FALSE)
chk("family：单物种允许（min_species = 1）", isTRUE(one_fam$ok),
    paste(one_fam$errors, collapse = ";"))

## ---------------------------------------------------------------- 清单与报告
cat("\n== 清单与报告 ==\n")
mani <- og_input_manifest(batch)
chk("清单行数 = 文件数", nrow(mani) == 2L, nrow(mani))
chk("清单含 sha256 列", "sha256" %in% names(mani))
chk("清单含序列数列", "n_seq" %in% names(mani))
chk("清单物种名正确", identical(mani$species, c("BnaA", "BnaC")))

rep_ok <- og_validate_report(batch)
chk("通过时报告含「通过」", grepl("通过", rep_ok))
rep_bad <- og_validate_report(og_validate_inputs(glued, species = c("A", "B")))
chk("失败时报告含「阻断问题」", grepl("阻断问题", rep_bad))

## ---------------------------------------------------------------- 汇总
cat(sprintf("\n==== 结果：%d 通过 / %d 失败 ====\n", PASS, FAIL))
quit(save = "no", status = if (FAIL > 0L) 1L else 0L)
