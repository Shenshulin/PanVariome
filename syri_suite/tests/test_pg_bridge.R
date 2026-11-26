## =============================================================================
##  test_pg_bridge.R  --  ① 同源鉴定结果 → ② 泛基因组数据 的转换层
##
##  用法（在 syri_suite 目录下）：Rscript tests/test_pg_bridge.R
##
##  为什么要这个测试：
##    「两种鉴定方法都能进下游」是产品决定，但两边的产物形状并不一样：
##      · 家族检索：matrix.tsv 是 基因组 × 参考成员（值＝计入命中集的基因数）
##      · HMMER   ：all_hits.csv 是逐条命中，要按 (model, species) 自己计数
##    转换层一旦把行/列搞反，③–⑧ 会安静地算出另一套数字（不报错），
##    所以这里逐项钉住形状、方向、过滤口径与失败分支。
##
##  语义红线（同样是测试对象）：
##    这份矩阵的行是家族成员 / 模型，不是 OrthoFinder 的 OG。转换结果必须带
##    source / note，界面上要能看出处，不允许伪装成 GeneCount 导入。
## =============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

base_dir <- normalizePath(".")
setwd(base_dir)
source("R/pg_utils.R",   encoding = "UTF-8")
source("R/pg_bridge.R",  encoding = "UTF-8")
source("R/hmmer_task.R", encoding = "UTF-8")

PASS <- 0L; FAIL <- 0L
chk <- function(label, cond, extra = "") {
  ok <- isTRUE(cond)
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  cat(sprintf("  [%s] %s %s\n", if (ok) "PASS" else "FAIL", label,
              if (nzchar(extra)) paste0("(", extra, ")") else ""))
}

## ---------------------------------------------------------- ① 家族检索 → 矩阵
cat("\n== 家族检索结果转换 ==\n")

fm <- data.frame(genome = c("A.bahd", "B.bahd", "C.bahd"),
                 R1 = c(1L, 0L, 2L),
                 R2 = c(0L, 1L, 1L),
                 check.names = FALSE, stringsAsFactors = FALSE)
res <- pg_bridge_family(list(matrix = fm))

chk("转换成功", isTRUE(res$ok))
chk("矩阵方向是『成员 × 基因组』", identical(dim(res$mat), c(2L, 3L)),
    paste(dim(res$mat), collapse = "x"))
chk("行名 = 参考成员", identical(rownames(res$mat), c("R1", "R2")))
chk("列名 = 基因组", identical(colnames(res$mat), c("A.bahd", "B.bahd", "C.bahd")))
chk("值按转置对应（R1/A = 1）", identical(as.integer(res$mat["R1", "A.bahd"]), 1L))
chk("值按转置对应（R1/C = 2）", identical(as.integer(res$mat["R1", "C.bahd"]), 2L))
chk("值按转置对应（R2/B = 1）", identical(as.integer(res$mat["R2", "B.bahd"]), 1L))
chk("缺值不会变成 NA", !anyNA(res$mat))
chk("source 标为 family", identical(res$source, "family"))
chk("file 写的是可读来源名（不是 GeneCount）",
    grepl("参考基因家族检索", res$file, fixed = TRUE) &&
      !grepl("GeneCount", res$file, fixed = TRUE))
chk("note 交代了口径（strict + family，不含 forward_only）",
    grepl("forward_only", res$note, fixed = TRUE))
chk("raw 第一列是 Orthogroup", identical(names(res$raw)[1], "Orthogroup"))
chk("raw 行数与成员数一致", nrow(res$raw) == 2L)
chk("n_rows / n_cols 与矩阵一致",
    res$n_rows == 2L && res$n_cols == 3L)

## 单成员家族（只有 1 个参考成员）——最容易在下游退化成向量的情形
fm1 <- data.frame(genome = c("A", "B"), R1 = c(1L, 1L),
                  check.names = FALSE, stringsAsFactors = FALSE)
res1 <- pg_bridge_family(list(matrix = fm1))
chk("单成员家族仍是 1 × 2 的矩阵", identical(dim(res1$mat), c(1L, 2L)),
    paste(dim(res1$mat), collapse = "x"))

## 失败分支
chk("没有结果时 ok = FALSE 且有 error",
    isFALSE(pg_bridge_family(NULL)$ok) && nzchar(pg_bridge_family(NULL)$error))
chk("matrix 为空表时 ok = FALSE",
    isFALSE(pg_bridge_family(list(matrix = data.frame()))$ok))
chk("只有基因组列时 ok = FALSE 并说明原因",
    isFALSE(pg_bridge_family(list(matrix = data.frame(genome = "A")))$ok))
dup <- data.frame(genome = c("A", "A"), R1 = c(1L, 1L),
                  check.names = FALSE, stringsAsFactors = FALSE)
chk("基因组重名时拒绝（否则下游列名会打架）",
    isFALSE(pg_bridge_family(list(matrix = dup))$ok))

## ------------------------------------------------------------- ① HMMER → 矩阵
cat("\n== HMMER 结果转换 ==\n")

td <- file.path(tempdir(), "pv_bridge_hmmer")
unlink(td, recursive = TRUE)
dir.create(td, recursive = TRUE, showWarnings = FALSE)

hits <- data.frame(
  task_id        = "t1",
  species        = c("sp1", "sp1", "sp2", "sp2", "sp2", "sp1"),
  protein_id     = c("p1", "p2", "p3", "p4", "p5", "p9"),
  model_name     = c("modelA", "modelA", "modelA", "modelB", "modelA", "modelB"),
  evidence_level = c("high_confidence", "partial_domain", "high_confidence",
                     "high_confidence", "low_confidence", "low_confidence"),
  full_score     = c(120, 60, 90, 80, 12, 9),
  stringsAsFactors = FALSE
)
data.table::fwrite(hits, file.path(td, "all_hits.csv"))

hm <- pg_bridge_hmmer(td)
chk("转换成功", isTRUE(hm$ok))
chk("矩阵方向是『模型 × 物种』", identical(dim(hm$mat), c(2L, 2L)),
    paste(dim(hm$mat), collapse = "x"))
chk("行名 = 模型名", identical(rownames(hm$mat), c("modelA", "modelB")))
chk("列名 = 物种", identical(colnames(hm$mat), c("sp1", "sp2")))
chk("modelA/sp1 = 2（high + partial 都计入）",
    identical(as.integer(hm$mat["modelA", "sp1"]), 2L))
chk("modelA/sp2 = 1（low_confidence 不计入）",
    identical(as.integer(hm$mat["modelA", "sp2"]), 1L))
chk("modelB/sp2 = 1", identical(as.integer(hm$mat["modelB", "sp2"]), 1L))
chk("modelB/sp1 = 0（只有 low，计 0 而不是丢列）",
    identical(as.integer(hm$mat["modelB", "sp1"]), 0L))
chk("source 标为 hmmer", identical(hm$source, "hmmer"))
chk("file 写的是可读来源名", grepl("HMMER", hm$file, fixed = TRUE))
chk("note 交代了证据等级口径",
    grepl("low_confidence", hm$note, fixed = TRUE))
chk("统计出 high / partial / low 的条数",
    hm$n_high == 3L && hm$n_partial == 1L && hm$n_low == 2L,
    sprintf("high=%d partial=%d low=%d", hm$n_high, hm$n_partial, hm$n_low))

## 只有 low_confidence 时必须明确拒绝，而不是给一张空表
td2 <- file.path(tempdir(), "pv_bridge_hmmer_low")
unlink(td2, recursive = TRUE)
dir.create(td2, recursive = TRUE, showWarnings = FALSE)
data.table::fwrite(hits[hits$evidence_level == "low_confidence", ],
                   file.path(td2, "all_hits.csv"))
r2 <- pg_bridge_hmmer(td2)
chk("只有 low_confidence 时 ok = FALSE 并说明原因",
    isFALSE(r2$ok) && grepl("high_confidence", r2$error, fixed = TRUE),
    r2$error %||% "")

chk("结果目录不存在时 ok = FALSE",
    isFALSE(pg_bridge_hmmer(file.path(tempdir(), "no_such_dir"))$ok))
chk("目录为空（无 all_hits.csv）时 ok = FALSE",
    isFALSE(pg_bridge_hmmer(tempdir())$ok))

## ------------------------------------------------- 与下游的衔接（③–⑧ 的前提）
cat("\n== 载入后能否直接跑下游 ==\n")

gc_like <- pg_bridge_family(list(matrix = fm))
og <- derive_og_matrix(gc_like, NULL)
chk("能被 derive_og_matrix 接受", !is.null(og) && length(og$mat) > 0)
chk("派生矩阵维度不变（无性状时不裁列）", identical(dim(og$mat), c(2L, 3L)),
    paste(dim(og$mat), collapse = "x"))
pan <- pan_classification(og$mat, softcore = TRUE, shell_min = 2)
chk("能被 ③ 的分类函数接受", nrow(pan) == 2L && all(pan$Class %in% CLASS_LEVELS))
## n = 3 且 soft-core 打开时：occ 2 = Soft-core，occ 3 = Core，occ 1 = Private
chk("n=3 时 R1（occ 2）= Soft-core",
    identical(as.character(pan$Class[pan$Orthogroup == "R1"]), "Soft-core"),
    as.character(pan$Class[pan$Orthogroup == "R1"]))

## 用 5 个基因组的家族矩阵，把 Core / Cloud / Private 都钉住
fm5 <- data.frame(genome = paste0("G", 1:5),
                  R1 = c(1L, 0L, 0L, 1L, 0L),   # occ 2 -> Cloud
                  R2 = c(0L, 0L, 0L, 0L, 1L),   # occ 1 -> Private
                  R3 = c(1L, 1L, 1L, 1L, 1L),   # occ 5 -> Core
                  check.names = FALSE, stringsAsFactors = FALSE)
pan5 <- pan_classification(derive_og_matrix(pg_bridge_family(list(matrix = fm5)), NULL)$mat,
                           softcore = TRUE, shell_min = 3)
cls5 <- function(k) as.character(pan5$Class[pan5$Orthogroup == k])
chk("R3 全基因组出现 -> Core", identical(cls5("R3"), "Core"), cls5("R3"))
chk("R1 出现 2 个基因组 -> Cloud", identical(cls5("R1"), "Cloud"), cls5("R1"))
chk("R2 只出现 1 个 -> Private", identical(cls5("R2"), "Private"), cls5("R2"))

## HMMER 的矩阵同样要能进下游
og2 <- derive_og_matrix(pg_bridge_hmmer(td), NULL)
pan2 <- pan_classification(og2$mat, softcore = TRUE, shell_min = 2)
chk("HMMER 矩阵能被分类（2 行）", nrow(pan2) == 2L)
## 已知口径：n = 2 时 soft-core 的 n-1 也等于 1，会先于 Private 命中，
## 所以只有两个物种时分类只会出现 Core / Soft-core。这里钉住，防止以后悄悄变。
chk("n=2 时 occ=1 先命中 Soft-core（不落到 Private）—— 已知分类口径",
    identical(as.character(pan2$Class[pan2$Orthogroup == "modelB"]), "Soft-core"),
    as.character(pan2$Class[pan2$Orthogroup == "modelB"]))

## ------------------------------------------------------------- 按钮可用性判断
cat("\n== ② 页的可用性提示 ==\n")

st0 <- pg_bridge_status(NULL, NULL)
chk("两个来源都为空时都不可用",
    isFALSE(st0$family$available) && isFALSE(st0$hmmer$available))

st1 <- pg_bridge_status(
  family_last = list(matrix = fm, at = "2026-11-08 00:00:00"),
  hmmer_last  = list(dir = td, n_models = 2L, n_species = 2L, at = "2026-11-08 00:00:00"))
chk("家族检索可用且报出成员/基因组数", isTRUE(st1$family$available),
    st1$family$label)
chk("家族检索的规模数字正确（2 成员 × 3 基因组）",
    grepl("2 个参考成员", st1$family$label, fixed = TRUE) &&
      grepl("3 个基因组", st1$family$label, fixed = TRUE), st1$family$label)
chk("HMMER 可用且报出模型/物种数", isTRUE(st1$hmmer$available), st1$hmmer$label)
chk("HMMER 的规模数字正确（2 模型 × 2 物种）",
    grepl("2 个模型", st1$hmmer$label, fixed = TRUE) &&
      grepl("2 个物种", st1$hmmer$label, fixed = TRUE), st1$hmmer$label)

st2 <- pg_bridge_status(list(matrix = fm), list(n_models = 0L, n_species = 0L))
chk("HMMER 只有 0 个模型时判为不可用（无有效命中）",
    isFALSE(st2$hmmer$available))

## 清理临时目录
unlink(td, recursive = TRUE)
unlink(td2, recursive = TRUE)

## --------------------------------------------------------------------- 汇总
cat(sprintf("\n==== 结果：%d 通过 / %d 失败 ====\n", PASS, FAIL))
quit(save = "no", status = if (FAIL > 0L) 1L else 0L)
