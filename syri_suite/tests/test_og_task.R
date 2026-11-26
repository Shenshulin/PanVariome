## =============================================================================
##  test_og_task.R  --  在线计算客户端 + 端到端测试
##
##  用法（在 syri_suite 目录下）：
##    Rscript tests/test_og_task.R
##
##  这个测试**需要网络**（连到计算服务）。服务不可达时整段标记 SKIP 而不是 FAIL，
##  这样在没有外网的环境下不会误报。
##
##  覆盖链路：校验 → 上传 → 远端计算 → 下载 → 适配层转换 → 现有读表函数
##  也就是用户实际会走的完整路径。
## =============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

base_dir <- normalizePath(".")
setwd(base_dir)
source("R/pg_utils.R",   encoding = "UTF-8")
source("R/og_validate.R", encoding = "UTF-8")
source("R/og_adapter.R", encoding = "UTF-8")
source("R/og_task.R",    encoding = "UTF-8")

PASS <- 0L; FAIL <- 0L; SKIP <- 0L
chk <- function(label, cond, extra = "") {
  ok <- isTRUE(cond)
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  cat(sprintf("  [%s] %s %s\n", if (ok) "PASS" else "FAIL", label,
              if (nzchar(extra)) paste0("(", extra, ")") else ""))
}
skip_all <- function(msg) {
  cat(sprintf("  [SKIP] %s\n", msg))
  SKIP <<- SKIP + 1L
}

fa_dir <- file.path(base_dir, "tests", "fixture", "fasta")
species <- c("Bsub", "Ecoli", "Paer")
paths <- file.path(fa_dir, paste0(species, ".faa"))
if (!all(file.exists(paths))) stop("缺少 FASTA fixture：", fa_dir)

## ---------------------------------------------------------------- 配置
cat("\n== 配置 ==\n")
cfg <- og_api_config()
chk("能读到配置", isTRUE(cfg$ok), cfg$error)
chk("base_url 不以斜杠结尾", !grepl("/$", cfg$base_url), cfg$base_url)
chk("已配置判定", og_api_configured(cfg))

## 没有配置时，函数应返回结构化错误而不是抛异常
bad_cfg <- list(ok = FALSE, base_url = "", token = "", enabled = FALSE,
                error = "测试用：未配置")
r_bad <- og_api_health(bad_cfg)
chk("未配置时返回 ok=FALSE 而非报错", isFALSE(r_bad$ok))
chk("未配置时错误文案可用", nzchar(r_bad$error), r_bad$error)

## ---------------------------------------------------------------- 连通性
cat("\n== 服务连通性 ==\n")
hp <- og_api_health(cfg)
online <- isTRUE(hp$ok)
## 没配 token（config/orthofinder.json 里是占位符）或服务器不在线，都是"环境不具备"，
## 不是代码坏了——本地版默认根本不走这条路径，所以这里记 SKIP。
if (!online) {
  ## 离线/未授权只记 SKIP：文件头约定「服务不可达时整段标记 SKIP 而不是 FAIL」。
  ## 这里原本误写成未定义的 skip()，导致离线环境下 R 直接 Execution halted。
  skip_all(sprintf("健康检查（远端服务不可达/未授权）：%s", hp$error))
} else {
  chk("健康检查", TRUE, paste0("slots=", hp$info$slots, " free_gb=", hp$info$free_gb))
}

if (!online) {
  cat("\n服务不可达，跳过在线部分。\n")
  cat(sprintf("\n==== 结果：%d 通过 / %d 失败 / %d 跳过 ====\n", PASS, FAIL, SKIP))
  quit(save = "no", status = if (FAIL > 0L) 1L else 0L)
}

## ---------------------------------------------------------------- 本地校验
cat("\n== 本地校验（上传前）==\n")
val <- og_validate_inputs(paths, species, threads = 2, max_threads = 2)
chk("三个 FASTA 通过本地校验", isTRUE(val$ok), paste(val$errors, collapse = ";"))
chk("总序列数 = 894", val$totals$n_seq == 894L, val$totals$n_seq)

## 粘连文件必须被本地校验拦下（服务端也会拦，双保险）
glued_path <- file.path(tempdir(), "glued.faa")
writeLines(c(">a", paste0("MKAVLQRT", ">b"), "MKAVLQRT"), glued_path)
val_bad <- og_validate_inputs(c(glued_path, paths[1]), c("A", "B"))
chk("粘连文件被本地校验拒绝", isFALSE(val_bad$ok))

## ---------------------------------------------------------------- 端到端
cat("\n== 端到端：上传 → 远端计算 → 下载 → 转换 ==\n")
cat("  （真实计算，约 30–60 秒）\n")

t0 <- Sys.time()
run <- og_task_run(species, paths, threads = 2, input_scope = "gene_family",
                   cfg = cfg, timeout_sec = 600, poll_sec = 3,
                   progress = function(state, phase, prog, msg) {
                     cat(sprintf("    · %-9s %s\n", state, phase))
                   })
elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

chk("任务完成", isTRUE(run$ok), run$error %||% "")
if (isTRUE(run$ok)) {
  cat(sprintf("  耗时 %.0f 秒\n", elapsed))
  chk("远端报告 OG 数 = 179", run$n_og == 179L, run$n_og)
  chk("耗时在合理范围（10–300 秒）", elapsed > 10 && elapsed < 300, round(elapsed))

  ## 查状态与日志
  st <- og_task_status(run$job_id, cfg)
  chk("状态接口可读", isTRUE(st$ok))
  chk("最终状态为 done", identical(st$state, "done"), st$state)

  lg <- og_task_log(run$job_id, 50, cfg)
  chk("日志接口可读", isTRUE(lg$ok))
  chk("日志含完成信息", grepl("DONE|179", lg$text), substr(lg$text, 1, 40))

  ## 下载
  out_dir <- file.path(tempdir(), paste0("og_e2e_", run$job_id))
  unlink(out_dir, recursive = TRUE)
  dl <- og_task_result(run$job_id, out_dir, cfg)
  chk("结果下载并解压", isTRUE(dl$ok), dl$error %||% "")
  chk("结果包含 GeneCount", isTRUE(dl$has_gene_count))

  ## 转换：zip 解压后 out_dir 下就是 Orthogroups/ Species_Tree/ …
  conv <- og_convert_result(out_dir, file.path(out_dir, "converted"),
                            species_order = species,
                            params = list(job_id = run$job_id, source = "online"))
  chk("结果可转换成三张表", isTRUE(conv$ok),
      paste(conv$report$errors %||% "", collapse = ";"))
  chk("转换后 OG = 179", conv$report$n_og == 179L, conv$report$n_og)
  chk("交叉校验通过", isTRUE(conv$report$cross_check$ok),
      conv$report$cross_check$message)

  ## 关键：与离线 fixture 的结果必须一致
  ## 同一份输入、同一版本 OrthoFinder → 数字应该逐格相同
  fix_dir <- file.path(base_dir, "tests", "fixture", "Results_test")
  if (dir.exists(fix_dir)) {
    fix_gc <- load_gene_count(file.path(fix_dir, "Orthogroups",
                                        "Orthogroups.GeneCount.tsv"))
    new_gc <- load_gene_count(file.path(out_dir, "converted",
                                        "Orthogroups.GeneCount.tsv"))
    common_og <- intersect(rownames(fix_gc$mat), rownames(new_gc$mat))
    chk("在线结果与离线 fixture 的 OG 集合一致",
        length(common_og) == nrow(fix_gc$mat) &&
          nrow(fix_gc$mat) == nrow(new_gc$mat),
        sprintf("fixture=%d, online=%d", nrow(fix_gc$mat), nrow(new_gc$mat)))
    chk("在线结果与离线 fixture 逐格相同",
        all(fix_gc$mat[common_og, ] == new_gc$mat[common_og, ]),
        "同一输入在不同时间跑出的计数应完全一致")
  }

  ## 转换结果可被现有函数读取（矩阵由 GeneCount 派生，不再单独产出 og.txt）
  gc_t <- load_gene_count(file.path(out_dir, "converted", "Orthogroups.GeneCount.tsv"))
  tr_t <- load_trait_table(file.path(out_dir, "converted", "trait_template.txt"))
  chk("GeneCount 可读", !is.null(gc_t$mat))
  chk("不再产出 og.txt", !file.exists(file.path(out_dir, "converted", "og.txt")))
  chk("trait 模板可读", !is.null(tr_t$df))
  ## 性状模板是空表（值为 NA），derive_og_matrix 会按列名取交集，
  ## 仍然是这 3 个物种；这里直接用无性状的派生，口径与页面一致
  og_t <- derive_og_matrix(gc_t, NULL)
  chk("派生矩阵可读", !is.null(og_t$mat))
  chk("派生矩阵与 GeneCount 同维度",
      identical(dim(og_t$mat), dim(gc_t$mat)), paste(dim(og_t$mat), collapse = "x"))
  chk("GeneCount 与性状模板物种一致",
      identical(sort(gc_t$genomes), sort(tr_t$genomes)))

  ## 泛基因组分类能跑（证明 7 页的入口数据是通的）
  pan <- pan_classification(og_t$mat, softcore = TRUE, shell_min = 3)
  chk("能跑泛基因组分类", nrow(pan) == 179L, nrow(pan))
  chk("五类之和 = OG 总数", sum(class_summary(pan)$n) == 179L)

  ## 清理远端任务目录
  del <- og_task_delete(run$job_id, cfg)
  chk("能删除远端任务目录", isTRUE(del$ok), del$error %||% "")
}

## ---------------------------------------------------------------- 错误路径
cat("\n== 错误路径 ==\n")
r404 <- og_task_status("not_a_real_job_id", cfg)
chk("不存在的任务返回错误而非抛异常", isFALSE(r404$ok))
chk("错误文案非空", nzchar(r404$error), r404$error)

rsub <- og_task_submit("not_a_real_job_id", cfg)
chk("提交不存在的任务返回错误", isFALSE(rsub$ok))

## 物种名非法应在创建阶段被拒
rbad <- og_task_create(c("Bna A", "BnaC"), cfg = cfg)
chk("非法物种名被服务端拒绝", isFALSE(rbad$ok), rbad$error)

## ---------------------------------------------------------------- 汇总
cat(sprintf("\n==== 结果：%d 通过 / %d 失败 / %d 跳过 ====\n", PASS, FAIL, SKIP))
quit(save = "no", status = if (FAIL > 0L) 1L else 0L)
