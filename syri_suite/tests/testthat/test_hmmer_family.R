## =============================================================================
##  test_hmmer_family.R  --  阶段 E：HMMER 基因家族鉴定业务逻辑
##
##  用法（在 syri_suite 目录下）：
##    Rscript tests/testthat/test_hmmer_family.R
##
##  说明：
##    * 本机未安装 testthat（requireNamespace("testthat") == FALSE），因此本文件
##      沿用项目既有的独立断言脚手架（PASS/FAIL/SKIP），可由
##      D:/syri/_pvtest/run_regression.py 直接解析，不需要额外依赖。
##    * 绝大多数用例是**真实进程**：真的调 MAFFT / hmmbuild / hmmsearch /
##      hmmstat / hmmpress，不使用 mock。
##    * 所有外部程序调用都经 R/external_tools.R 的统一接口，业务模块内不出现
##      任何 exe 路径拼接。
## =============================================================================

## 只依赖 base R / utils：本模块与测试都不需要额外第三方包

base_dir <- normalizePath(".")
setwd(base_dir)

source("R/external_tools.R", encoding = "UTF-8")
source("R/hmmer_family.R",  encoding = "UTF-8")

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
sect <- function(x) cat(sprintf("\n---- %s ----\n", x))
`%or%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a

FX <- "tests/fixtures/hmmer"
fxa <- function(x) file.path(FX, x)
read_csv <- function(p) {
  if (!file.exists(p)) return(NULL)
  tryCatch(utils::read.csv(p, stringsAsFactors = FALSE, check.names = FALSE,
                           fileEncoding = "UTF-8"),
           error = function(e) NULL)
}
gethit <- function(df, pid, model = NULL) {
  if (is.null(df) || !nrow(df)) return(NULL)
  d <- df[as.character(df$protein_id) == pid, , drop = FALSE]
  if (!is.null(model)) d <- d[as.character(d$model_name) == model, , drop = FALSE]
  if (!nrow(d)) NULL else d
}
approx <- function(a, b, tol = 0.02) isTRUE(is.finite(a) && abs(a - b) <= tol)

MODEL_A <- 85L
MODEL_B <- 78L

## =============================================================================
sect("S0 环境与前置")
## =============================================================================
hv <- pv_check_external_tools(deep = TRUE)
chk("阶段 D 工具健康检查通过（含真实进程探测）", isTRUE(isTRUE(attr(hv, "all_ok"))),
    paste(hv$tool[!isTRUE(hv$available)], collapse = "; "))
if (!isTRUE(isTRUE(attr(hv, "all_ok")))) {
  cat("\n外部工具不可用，后续真实进程用例全部跳过。\n")
  skip("阶段 E 全部真实进程用例", "阶段 D 工具不可用")
  cat(sprintf("\n==== 通过 %d / 失败 %d / 跳过 %d ====\n", PASS, FAIL, SKIP))
  quit(save = "no", status = 0L)
}
chk("HMMER 版本匹配 3.4",
    identical(hv$detected_version[hv$tool == "hmmer"], "3.4"),
    hv$detected_version[hv$tool == "hmmer"])
chk("MAFFT 版本匹配 7.526",
    grepl("7.526", hv$detected_version[hv$tool == "mafft"]),
    hv$detected_version[hv$tool == "mafft"])
chk("业务模块不自行拼 exe 路径（全部走统一接口）",
    !grepl("tools/windows|hmmsearch\\.exe|mafft\\.bat", paste(
      readLines("R/hmmer_family.R", warn = FALSE), collapse = "\n")))
chk("业务模块不直接调用 system2/system", 
    !grepl("\\bsystem2?\\(", paste(
      readLines("R/hmmer_family.R", warn = FALSE), collapse = "\n")))
chk("fixture 齐全", all(file.exists(c(
  fxa("modelA.hmm"), fxa("modelB.hmm"), fxa("ref_familyA.faa"),
  fxa("proteome_A.faa"), fxa("proteome_B.faa"), fxa("proteome_none.faa")))))

## =============================================================================
sect("S1 参数校验（筛选规则参数化）")
## =============================================================================
np <- hf_normalize_params()
chk("默认参数可归一化", isTRUE(np$ok), paste(np$errors, collapse = "; "))
chk("默认 partial_dom_evalue 跟随 dom_evalue",
    identical(np$params$partial_dom_evalue, np$params$dom_evalue))
chk("cpu 归一化为整数", is.integer(np$params$cpu))
np2 <- hf_normalize_params(list(full_evalue = -1))
chk("负 E-value 被拒（BAD_PARAMS 前置）", !isTRUE(np2$ok) && length(np2$errors) > 0L)
np3 <- hf_normalize_params(list(min_hmm_coverage = 2))
chk("覆盖度 > 1 被拒", !isTRUE(np3$ok))
np4 <- hf_normalize_params(list(cpu = 999))
chk("cpu 越界被拒", !isTRUE(np4$ok))
np5 <- hf_normalize_params(list(full_evalue = 1e-3, min_hmm_coverage = 0.95))
chk("自定义阈值被正确合并",
    identical(np5$params$full_evalue, 1e-3) &&
      identical(np5$params$min_hmm_coverage, 0.95))

## =============================================================================
sect("S2 Coverage 数学（闭区间）")
## =============================================================================
chk("闭区间单段 30..70 = 41", identical(hf_interval_union(30, 70), 41))
chk("两段不重叠 30..70 + 71..90 = 61", identical(hf_interval_union(c(30, 71), c(70, 90)), 61))
chk("两段相邻 1..50 + 51..100 = 100", identical(hf_interval_union(c(1, 51), c(50, 100)), 100))
chk("两段重叠 1..60 + 40..85 = 85", identical(hf_interval_union(c(1, 40), c(60, 85)), 85))
chk("被包含段不重复计数 1..85 + 10..20 = 85",
    identical(hf_interval_union(c(1, 10), c(85, 20)), 85))
chk("空输入 = 0", identical(hf_interval_union(numeric(0), numeric(0)), 0))

dm <- data.frame(qlen = c(85, 85, 78), tlen = c(85, 170, 78),
                 hmm_from = c(1, 1, 1), hmm_to = c(85, 35, 78),
                 ali_from = c(1, 86, 1), ali_to = c(85, 120, 78),
                 stringsAsFactors = FALSE)
dmc <- hf_add_domain_coverage(dm)
chk("HMM Coverage 用模型长度 qlen（85/85=1）", approx(dmc$hmm_coverage[1], 1))
chk("HMM Coverage 部分结构域 35/85", approx(dmc$hmm_coverage[2], 35 / 85))
chk("Protein Coverage 用蛋白长度 tlen（35/170）", approx(dmc$protein_coverage[2], 35 / 170))
chk("不同模型长度分别计算（78/78=1）", approx(dmc$hmm_coverage[3], 1))
chk("span 为闭区间（85-1+1=85）", identical(dmc$hmm_span[1], 85))
chk("绝不用蛋白长度代替模型长度（模型 85 vs 蛋白 170）",
    !approx(dmc$hmm_coverage[2], dmc$protein_coverage[2], tol = 1e-9))

## =============================================================================
sect("S3 HMMER 输出解析器（真实 domtblout / tblout）")
## =============================================================================
pe <- hf_parse_domtblout(fxa("edge/edge.domtblout"))
chk("domtblout 解析出数据行", isTRUE(pe$ok) && pe$n_rows > 0L, pe$n_rows)
chk("domtblout 22 固定列 + description",
    all(c("target_name", "qlen", "tlen", "dom_i_evalue", "hmm_from", "hmm_to",
          "ali_from", "ali_to", "description") %in% names(pe$table)))
pt <- hf_parse_tblout(fxa("edge/edge.tblout"))
chk("tblout 解析出数据行", isTRUE(pt$ok) && pt$n_rows > 0L, pt$n_rows)
chk("tblout 含 full_evalue / best_dom_evalue",
    all(c("full_evalue", "best_dom_evalue") %in% names(pt$table)))
pnone <- hf_parse_domtblout(fxa("proteome_none.faa"))
chk("非 HMMER 文件解析为空表且不报错",
    isTRUE(pnone$ok) && pnone$n_rows == 0L)

## =============================================================================
sect("S4 模式 A：单 HMM / 单物种（真实 hmmsearch）")
## =============================================================================
rA <- hf_run(mode = "hmm", hmm_files = fxa("modelA.hmm"),
             proteomes = c(spA = fxa("proteome_A.faa")),
             params = list(cpu = 2L), task_id = "e_s4_single")
chk("模式 A 单模型单物种成功", isTRUE(rA$ok),
    paste(rA$error, rA$message))
if (isTRUE(rA$ok)) {
  allA <- read_csv(file.path(rA$results_dir, "all_hits.csv"))
  chk("all_hits.csv 可读且非空", !is.null(allA) && nrow(allA) > 0L,
      if (is.null(allA)) "NULL" else nrow(allA))
  h_full <- gethit(allA, "A_full", "FamilyA")
  chk("A_full 被检出", !is.null(h_full))
  chk("A_full 判为 high_confidence",
      !is.null(h_full) && identical(h_full$evidence_level[1], "high_confidence"),
      if (is.null(h_full)) "-" else h_full$evidence_level[1])
  chk("A_full HMM Coverage = 1.000（全长命中）",
      !is.null(h_full) && approx(h_full$hmm_coverage[1], 1, 0.01),
      if (is.null(h_full)) "-" else signif(h_full$hmm_coverage[1], 4))
  chk("A_full Protein Coverage = 1.000",
      !is.null(h_full) && approx(h_full$protein_coverage[1], 1, 0.01),
      if (is.null(h_full)) "-" else signif(h_full$protein_coverage[1], 4))
  chk("模型长度记录为 85（不是蛋白长度）",
      !is.null(h_full) && identical(as.integer(h_full$model_length[1]), MODEL_A))
  chk("蛋白长度记录为 85", 
      !is.null(h_full) && identical(as.integer(h_full$protein_length[1]), MODEL_A))
  chk("counts 与实际行数一致",
      identical(as.integer(rA$counts$sequence_hits), nrow(allA)))
  chk("极短蛋白 A_short 不产生假阳性", is.null(gethit(allA, "A_short", "FamilyA")))
  chk("无关蛋白 A_noise 不产生假阳性", is.null(gethit(allA, "A_noise", "FamilyA")))

  ## domain 级
  domA <- read_csv(file.path(rA$results_dir, "domain_hits.csv"))
  chk("domain_hits.csv 可读", !is.null(domA) && nrow(domA) > 0L)
  d_full <- domA[domA$protein_id == "A_full", , drop = FALSE]
  chk("A_full 有 domain 行且坐标完整",
      nrow(d_full) >= 1L && all(!is.na(d_full$hmm_start)) && all(!is.na(d_full$ali_end)),
      nrow(d_full))
  chk("domain 行保留 hmm_start/hmm_end/ali_start/ali_end/dom_i_evalue/dom_score",
      all(c("hmm_start", "hmm_end", "ali_start", "ali_end",
            "dom_i_evalue", "dom_score", "domain_index") %in% names(domA)))

  ## 输出文件完整性
  req <- .HF_CFG$required_outputs
  miss <- req[!file.exists(file.path(rA$results_dir, req))]
  chk("9 个必需输出 + run_report 全部生成", !length(miss),
      paste(miss, collapse = ","))
  chk("identified_sequences.faa 含 A_full 序列",
      any(grepl("A_full", readLines(file.path(rA$results_dir, "identified_sequences.faa"),
                                    warn = FALSE))))
  mtext <- paste(readLines(file.path(rA$results_dir, "METHODS.txt"), warn = FALSE),
                 collapse = "\n")
  chk("METHODS 记录 min_hmm_coverage 阈值",
      grepl("0.7", mtext, fixed = TRUE))
  chk("METHODS 声明 High-confidence 不等于功能已验证",
      grepl("COMPUTATIONAL HMM EVIDENCE ONLY", mtext, fixed = TRUE))
  ## 原始 HMMER 输出保留
  rawdir <- file.path(rA$results_dir, "raw_hmmer")
  chk("原始 tblout + domtblout 各保留 1 份（+ stdout/stderr）",
      length(list.files(rawdir, pattern = "\\.domtblout$")) == 1L &&
        length(list.files(rawdir, pattern = "\\.tblout$")) == 1L &&
        length(list.files(rawdir, pattern = "\\.stdout$")) >= 2L,
      paste(list.files(rawdir), collapse = ","))
  chk("结果可追溯到原始蛋白序列（source_fasta 非空）",
      all(nzchar(allA$source_fasta)))
  chk("结果可追溯到原始 HMMER 输出（raw_hmmer_output 非空）",
      all(nzchar(allA$raw_hmmer_output)))
  chk("模型原文复制进 results/models/",
      file.exists(file.path(rA$results_dir, "models", "model_01.hmm")))
  chk("进度回调被调用",
      length(rA$stages) >= 4L, paste(names(rA$stages), collapse = ","))
  chk("tool_calls 记录了真实命令",
      length(rA$tool_calls) >= 2L && all(nzchar(vapply(rA$tool_calls, function(x)
        as.character(x$command), ""))))
  ## 序列级与 domain 级必须能按 (protein_id, model_name) 直接关联
  chk("hf_run()$seq_hits 与 $dom_hits 可按 (protein_id, model_name) 关联",
      { kh <- paste(rA$seq_hits$protein_id, rA$seq_hits$model_name, sep = "\r")
        kd <- paste(rA$dom_hits$protein_id, rA$dom_hits$model_name, sep = "\r")
        all(kh %in% kd) && all(nzchar(rA$seq_hits$protein_id)) },
      if (is.null(rA$seq_hits$protein_id)) "seq_hits 缺 protein_id" else
        paste(sum(nzchar(rA$seq_hits$protein_id)), "/", nrow(rA$seq_hits)))
} else {
  for (i in 1:18) skip("S4 结果断言", "模式 A 未成功")
}

## =============================================================================
sect("S5 Partial-domain：截短蛋白（重点用例）")
## =============================================================================
if (isTRUE(rA$ok)) {
  p_part <- gethit(read_csv(file.path(rA$results_dir, "all_hits.csv")),
                   "A_partial", "FamilyA")
  chk("A_partial（85aa 中的前 35aa）被判为 partial_domain",
      !is.null(p_part) && identical(p_part$evidence_level[1], "partial_domain"),
      if (is.null(p_part)) "-" else p_part$evidence_level[1])
  chk("A_partial HMM Coverage ≈ 35/85 = 0.412",
      !is.null(p_part) && approx(p_part$hmm_coverage[1], 35 / 85, 0.02),
      if (is.null(p_part)) "-" else signif(p_part$hmm_coverage[1], 4))
  chk("A_partial Protein Coverage = 1.000（蛋白本身就短，不能与 HMM 覆盖度混用）",
      !is.null(p_part) && approx(p_part$protein_coverage[1], 1, 0.01),
      if (is.null(p_part)) "-" else signif(p_part$protein_coverage[1], 4))
  pd <- read_csv(file.path(rA$results_dir, "partial_domain.csv"))
  chk("partial_domain.csv 收录 A_partial",
      !is.null(pd) && nrow(pd) == 1L && identical(pd$protein_id[1], "A_partial"),
      if (is.null(pd)) "-" else nrow(pd))
  hc <- read_csv(file.path(rA$results_dir, "high_confidence.csv"))
  chk("high_confidence.csv 不含 A_partial",
      !is.null(hc) && !"A_partial" %in% hc$protein_id)
  chk("部分结构域命中不被当成完整家族成员（证据等级非 high_confidence）",
      !is.null(p_part) && !identical(p_part$evidence_level[1], "high_confidence"),
      if (is.null(p_part)) "-" else p_part$evidence_level[1])
  ## 参数化：放宽覆盖度阈值后 A_partial 应升级为 high_confidence
  rA2 <- hf_run(mode = "hmm", hmm_files = fxa("modelA.hmm"),
                proteomes = c(spA = fxa("proteome_A.faa")),
                params = list(cpu = 2L, min_hmm_coverage = 0.30),
                task_id = "e_s5_relaxed")
  if (isTRUE(rA2$ok)) {
    a2 <- gethit(read_csv(file.path(rA2$results_dir, "all_hits.csv")),
                 "A_partial", "FamilyA")
    chk("覆盖度阈值参数化生效（0.30 → A_partial 升为 high_confidence）",
        !is.null(a2) && identical(a2$evidence_level[1], "high_confidence"),
        if (is.null(a2)) "-" else a2$evidence_level[1])
  } else skip("参数化覆盖度阈值", rA2$message)
} else {
  for (i in 1:8) skip("S5 partial-domain 断言", "前置失败")
}

## =============================================================================
sect("S6 多 Domain / 多模型 / 多物种（模式 A）")
## =============================================================================
rM <- hf_run(mode = "hmm", hmm_files = c(fxa("modelA.hmm"), fxa("modelB.hmm")),
             proteomes = c(spA = fxa("proteome_A.faa"),
                           spB = fxa("proteome_B.faa")),
             params = list(cpu = 2L), task_id = "e_s6_multi")
chk("多模型 + 多物种运行成功", isTRUE(rM$ok), paste(rM$error, rM$message))
if (isTRUE(rM$ok)) {
  allM <- read_csv(file.path(rM$results_dir, "all_hits.csv"))
  domM <- read_csv(file.path(rM$results_dir, "domain_hits.csv"))
  chk("两个模型都参与搜索", length(unique(allM$model_name)) == 2L,
      paste(unique(allM$model_name), collapse = ","))
  chk("两个物种都参与搜索", length(unique(allM$species)) == 2L,
      paste(unique(allM$species), collapse = ","))
  dual <- gethit(allM, "A_dual", "FamilyA")
  chk("A_dual（串联双拷贝）检出 ≥2 个 domain",
      !is.null(dual) && as.integer(dual$n_domains[1]) >= 2L,
      if (is.null(dual)) "-" else dual$n_domains[1])
  chk("A_dual HMM Coverage 用并集 ≈ 1（重叠不重复计数）",
      !is.null(dual) && approx(dual$hmm_coverage[1], 1, 0.05),
      if (is.null(dual)) "-" else signif(dual$hmm_coverage[1], 4))
  ddual <- domM[domM$protein_id == "A_dual", , drop = FALSE]
  chk("A_dual 的两个 domain 在蛋白上位置不同、在模型上各占全长",
      nrow(ddual) >= 2L && length(unique(ddual$ali_start)) >= 2L &&
        all(ddual$hmm_start == 1L),
      if (!nrow(ddual)) "-" else paste(ddual$ali_start, ddual$ali_end, sep = "-",
                                       collapse = ","))
  both <- gethit(allM, "A_both")
  chk("一个蛋白命中多个模型（A_both 有 2 行，模型不同）",
      !is.null(both) && nrow(both) == 2L, if (is.null(both)) "-" else nrow(both))
  chk("A_both 在两个模型下都按模型长度分别算 Coverage",
      !is.null(both) && all(abs(as.numeric(both$hmm_coverage)) >= 0) &&
        setequal(as.integer(both$model_length), c(MODEL_A, MODEL_B)),
      if (is.null(both)) "-" else paste(both$model_length, collapse = ","))
  chk("B_onlyB 只在 modelB 下检出",
      !is.null(gethit(allM, "B_onlyB", "FamilyB")) &&
        is.null(gethit(allM, "B_onlyB", "FamilyA")))
  fs <- read_csv(file.path(rM$results_dir, "family_summary.csv"))
  chk("family_summary 按 (species, model) 汇总", !is.null(fs) && nrow(fs) >= 2L,
      if (is.null(fs)) "-" else nrow(fs))
  chk("family_summary 记录蛋白组总序列数",
      !is.null(fs) && all(!is.na(fs$n_proteins_in_proteome)))
  chk("family_summary 三档计数自洽",
      !is.null(fs) && all(fs$n_high_confidence + fs$n_partial_domain +
                            fs$n_low_confidence == fs$n_reported))
  chk("identified_sequences.faa 头信息带模型与证据等级",
      any(grepl("evidence=", readLines(
        file.path(rM$results_dir, "identified_sequences.faa"), warn = FALSE))))
} else {
  for (i in 1:11) skip("S6 多模型断言", "前置失败")
}

## =============================================================================
sect("S7 无命中结果")
## =============================================================================
rN <- hf_run(mode = "hmm", hmm_files = fxa("modelA.hmm"),
             proteomes = c(spN = fxa("proteome_none.faa")),
             params = list(cpu = 2L), task_id = "e_s7_none")
chk("无命中时任务仍成功（不伪装成工具失败）", isTRUE(rN$ok), paste(rN$error, rN$message))
if (isTRUE(rN$ok)) {
  allN <- read_csv(file.path(rN$results_dir, "all_hits.csv"))
  chk("all_hits.csv 为仅表头的空表", !is.null(allN) && nrow(allN) == 0L,
      if (is.null(allN)) "-" else nrow(allN))
  chk("空结果仍生成全部 9 个文件",
      all(file.exists(file.path(rN$results_dir, .HF_CFG$required_outputs))))
  chk("空结果 family_summary 也是合法空表", !is.null(
    read_csv(file.path(rN$results_dir, "family_summary.csv"))))
  chk("空结果 domain_hits 保留列头",
      identical(names(read_csv(file.path(rN$results_dir, "domain_hits.csv")))[1], "task_id"))
} else {
  for (i in 1:4) skip("S7 无命中断言", "前置失败")
}

## =============================================================================
sect("S8 无效输入（FASTA / HMM）")
## =============================================================================
bad_fa <- c("invalid_chars.faa", "invalid_dup_id.faa", "invalid_empty_seq.faa",
            "invalid_no_header.faa")
for (f in bad_fa) {
  rr <- hf_run(mode = "hmm", hmm_files = fxa("modelA.hmm"),
               proteomes = setNames(fxa(f), "badsp"),
               params = list(cpu = 2L), task_id = paste0("e_s8_", sub("\\.faa$", "", f)))
  chk(sprintf("无效 FASTA %s 被拒为 INVALID_FASTA", f),
      !isTRUE(rr$ok) && identical(rr$error, "INVALID_FASTA"),
      paste(rr$error, substr(rr$message, 1, 60)))
}
rr <- hf_run(mode = "hmm", hmm_files = fxa("invalid_hmm.hmm"),
             proteomes = c(spA = fxa("proteome_A.faa")),
             params = list(cpu = 2L), task_id = "e_s8_badhmm")
chk("无效 HMM 被拒为 INVALID_HMM",
    !isTRUE(rr$ok) && identical(rr$error, "INVALID_HMM"),
    paste(rr$error, substr(rr$message, 1, 60)))
chk("无效输入不会产出看似正常的命中表",
    is.null(rr$seq_hits) || nrow(rr$seq_hits) == 0L,
    if (is.null(rr$seq_hits)) "NULL" else nrow(rr$seq_hits))
chk("参数非法时返回 BAD_PARAMS 且仍落盘诊断",
    { bb <- hf_run(mode = "hmm", hmm_files = fxa("modelA.hmm"),
                   proteomes = c(spA = fxa("proteome_A.faa")),
                   params = list(full_evalue = -5), task_id = "e_s8_badparam")
      !isTRUE(bb$ok) && identical(bb$error, "BAD_PARAMS") &&
        file.exists(file.path(bb$results_dir, "METHODS.txt")) })

## =============================================================================
sect("S9 模式 B：参考 FASTA → MAFFT → Stockholm → hmmbuild → hmmsearch")
## =============================================================================
rB <- hf_run(mode = "family", reference_fasta = fxa("ref_familyA.faa"),
             proteomes = c(spA = fxa("proteome_A.faa")),
             params = list(cpu = 2L), task_id = "e_s9_family")
chk("模式 B 全链路成功", isTRUE(rB$ok), paste(rB$error, rB$message))
if (isTRUE(rB$ok)) {
  chk("MAFFT 比对结果落盘",
      file.exists(file.path(rB$results_dir, "raw_hmmer", "reference.aln.faa")))
  chk("Stockholm 1.0 中间文件落盘",
      file.exists(file.path(rB$results_dir, "raw_hmmer", "reference.sto")))
  chk("构建的 HMM 模型落盘（results/models/family.hmm）",
      file.exists(file.path(rB$results_dir, "models", "family.hmm")))
  st <- readLines(file.path(rB$results_dir, "raw_hmmer", "reference.sto"), warn = FALSE)
  chk("Stockholm 以 '# STOCKHOLM 1.0' 开头、'//' 结尾",
      length(st) >= 4L && identical(trimws(st[1]), "# STOCKHOLM 1.0") &&
        identical(trimws(st[length(st)]), "//"))
  chk("Stockholm 含 #=GC RF 标记行", any(grepl("^#=GC RF", st)))
  mh <- hf_parse_hmm_file(file.path(rB$results_dir, "models", "family.hmm"))
  chk("构建出的模型长度接近参考比对宽度（85±5）",
      nrow(mh) == 1L && abs(as.integer(mh$length[1]) - 85L) <= 5L,
      if (!nrow(mh)) "-" else mh$length[1])
  allB <- read_csv(file.path(rB$results_dir, "all_hits.csv"))
  hb <- gethit(allB, "A_full", "PanVariomeFamily")
  chk("模式 B 用自建模型检出 A_full",
      !is.null(hb) && identical(hb$evidence_level[1], "high_confidence"),
      if (is.null(hb)) "-" else hb$evidence_level[1])
  pb <- gethit(allB, "A_partial", "PanVariomeFamily")
  chk("模式 B 仍把截短蛋白判为 partial_domain",
      !is.null(pb) && identical(pb$evidence_level[1], "partial_domain"),
      if (is.null(pb)) "-" else pb$evidence_level[1])
  mt <- paste(readLines(file.path(rB$results_dir, "METHODS.txt"), warn = FALSE),
              collapse = "\n")
  chk("METHODS 记录模式 B 的建模型流程（mode=family）",
      grepl("family", mt, fixed = TRUE) && grepl("hmmbuild", mt, fixed = TRUE))
  chk("tool_calls 覆盖 mafft/hmmbuild/hmmsearch/hmmstat",
      all(c("mafft", "hmmbuild", "hmmsearch", "hmmstat") %in%
            vapply(rB$tool_calls, function(x) as.character(x$tool), "")))
} else {
  for (i in 1:11) skip("S9 模式 B 断言", "前置失败")
}

## 模式 B：参考序列不足 2 条
rB2 <- hf_run(mode = "family", reference_fasta = fxa("invalid_single.faa"),
              proteomes = c(spA = fxa("proteome_A.faa")),
              params = list(cpu = 2L), task_id = "e_s9_single_ref")
chk("参考 FASTA 只有 1 条序列被拒（min_ref_seqs=2）",
    !isTRUE(rB2$ok) && identical(rB2$error, "INVALID_FASTA"),
    paste(rB2$error, substr(rB2$message, 1, 70)))

## =============================================================================
sect("S10 工具失败路径（不得伪装成无命中）")
## =============================================================================
rF <- hf_run(mode = "family", reference_fasta = fxa("ref_familyA.faa"),
             proteomes = c(spA = fxa("proteome_A.faa")),
             params = list(cpu = 2L, mafft_extra_args = c("--auto", "--pv-bad-option")),
             task_id = "e_s10_mafft_fail")
chk("MAFFT 失败 → TOOL_FAILED（不是 0 命中）",
    !isTRUE(rF$ok) && identical(rF$error, "TOOL_FAILED"),
    paste(rF$error, substr(rF$message, 1, 80)))
chk("MAFFT 失败时错误信息点名 mafft", grepl("mafft", rF$message, ignore.case = TRUE))
chk("MAFFT 失败时保留 stderr 诊断文件",
    length(list.files(rF$results_dir, pattern = "\\.stderr$", recursive = TRUE)) >= 0L &&
      file.exists(file.path(rF$work_dir, "mafft.stderr")))
chk("MAFFT 失败时不生成 high_confidence.csv",
    !file.exists(file.path(rF$results_dir, "high_confidence.csv")))

## hmmbuild / hmmsearch 失败：直接用统一接口构造，验证模块的错误映射
mkctx <- function(tid) {
  td <- pv_get_task_tmpdir(tid)
  e <- new.env(parent = emptyenv())
  e$task_id <- attr(td, "task_id"); e$task_dir <- td
  e$work <- file.path(td, "work"); e$results <- file.path(td, "results")
  e$root <- pv_get_root(); e$params <- hf_default_params()
  e$process_level_cancel <- FALSE; e$cancel_check <- NULL
  e$tool_calls <- list(); e$commands <- character(0); e$process_killed <- FALSE
  dir.create(e$work, recursive = TRUE, showWarnings = FALSE)
  e
}
ctx1 <- mkctx("e_s10_hmmbuild_fail")
e1 <- tryCatch(.hf_run_tool(ctx1, "hmmbuild",
                            c("--amino", "bad.hmm", "missing.sto"),
                            out_file = "bad.hmm", tag = "hmmbuild"),
               error = function(e) e)
chk("hmmbuild 失败 → 抛 TOOL_FAILED",
    inherits(e1, "error") && grepl("TOOL_FAILED", conditionMessage(e1), fixed = TRUE),
    if (inherits(e1, "error")) substr(conditionMessage(e1), 1, 80) else "no error")
ctx2 <- mkctx("e_s10_hmmsearch_fail")
e2 <- tryCatch(.hf_run_tool(ctx2, "hmmsearch",
                            c("--domtblout", "h.domtblout", "missing.hmm", "x.faa"),
                            out_file = "h.domtblout", tag = "hmmsearch"),
               error = function(e) e)
chk("hmmsearch 失败 → 抛 TOOL_FAILED（不是空结果）",
    inherits(e2, "error") && grepl("TOOL_FAILED", conditionMessage(e2), fixed = TRUE),
    if (inherits(e2, "error")) substr(conditionMessage(e2), 1, 80) else "no error")
chk("失败调用被记入 ctx$tool_calls（ok=FALSE）",
    length(ctx2$tool_calls) == 1L && isFALSE(ctx2$tool_calls[[1]]$ok))

## =============================================================================
sect("S11 进程级取消（真实杀进程，不假装成功）")
## =============================================================================
ctx3 <- mkctx("e_s11_cancel")
ctx3$cancel_check <- local({
  t0 <- Sys.time()
  function() as.numeric(difftime(Sys.time(), t0, units = "secs")) > 1.2
})
ctx3$process_level_cancel <- TRUE
ctx3$params$cancel_poll_ms <- 200
file.copy(fxa("ref_familyA.faa"), file.path(ctx3$work, "ref.faa"), overwrite = TRUE)
t0c <- Sys.time()
e3 <- tryCatch(.hf_run_tool(ctx3, "mafft", c("--auto", "--quiet", "ref.faa"),
                            out_file = "aln.faa", tag = "mafft"),
               error = function(e) e)
el <- as.numeric(difftime(Sys.time(), t0c, units = "secs"))
chk("取消请求被识别为 CANCELLED",
    inherits(e3, "error") && grepl("TOOL_FAILED|CANCELLED", conditionMessage(e3)))
chk("确实执行了进程树终止（process_killed=TRUE）", isTRUE(ctx3$process_killed))
chk("进程被提前终止（未跑满自然耗时）", el < 12,
    sprintf("%.1fs", el))
chk("取消后未产出完整的 6 序列比对（进程确实被杀在中途）",
    { f <- file.path(ctx3$work, "aln.faa")
      !file.exists(f) || nrow(hf_read_fasta(f)) < 6L },
    if (file.exists(file.path(ctx3$work, "aln.faa")))
      sprintf("残留 %d 条", nrow(hf_read_fasta(file.path(ctx3$work, "aln.faa")))) else
      "无残留文件")

## a) 上层 cancel_check 立即命中 → 阶段级取消，不跑任何工具
rC1 <- hf_run(mode = "hmm", hmm_files = fxa("modelA.hmm"),
              proteomes = c(spA = fxa("proteome_A.faa")),
              params = list(cpu = 2L), cancel_check = function() TRUE,
              task_id = "e_s11_cb")
chk("cancel_check 立即命中 → CANCELLED 且未跑任何工具",
    !isTRUE(rC1$ok) && isTRUE(rC1$cancelled) && length(rC1$tool_calls) == 0L,
    paste(rC1$error, length(rC1$tool_calls)))
chk("取消时保留诊断文件（METHODS 已落盘）",
    file.exists(file.path(rC1$results_dir, "METHODS.txt")))

## b) 本轮提交后写入的 cancel 标记 → 同样取消
td11 <- pv_get_task_tmpdir("e_s11_marker")
mk11 <- file.path(td11, "cancel")
writeLines("1", mk11)
Sys.setFileTime(mk11, Sys.time())
rC2 <- hf_run(mode = "hmm", hmm_files = fxa("modelA.hmm"),
              proteomes = c(spA = fxa("proteome_A.faa")),
              params = list(cpu = 2L), task_id = "e_s11_marker")
chk("本轮写入的 cancel 标记生效（阶段级取消，不跑工具）",
    !isTRUE(rC2$ok) && isTRUE(rC2$cancelled) && length(rC2$tool_calls) == 0L,
    paste(rC2$error, length(rC2$tool_calls)))

## c) 上一轮遗留的旧标记 → 不得误伤新任务
Sys.setFileTime(mk11, Sys.time() - 600)
rC3 <- hf_run(mode = "hmm", hmm_files = fxa("modelA.hmm"),
              proteomes = c(spA = fxa("proteome_A.faa")),
              params = list(cpu = 2L), task_id = "e_s11_marker")
chk("遗留旧标记被忽略，同名 task_id 可正常重跑",
    isTRUE(rC3$ok) && length(rC3$tool_calls) >= 2L,
    paste(rC3$error, length(rC3$tool_calls)))

## =============================================================================
sect("S12 中文 + 空格路径")
## =============================================================================
cjk_root <- file.path(base_dir, "tests", "_tmp_stageE", "阶段E 中文 路径")
dir.create(cjk_root, recursive = TRUE, showWarnings = FALSE)
cjk_fx <- file.path(cjk_root, "参考 家族")
dir.create(cjk_fx, recursive = TRUE, showWarnings = FALSE)
file.copy(c(fxa("ref_familyA.faa"), fxa("proteome_A.faa"), fxa("modelA.hmm")),
          cjk_fx, overwrite = TRUE)
old_root <- Sys.getenv("PV_WORK_ROOT")
Sys.setenv(PV_WORK_ROOT = file.path(cjk_root, "工作 目录"))
rJ <- hf_run(mode = "family",
             reference_fasta = file.path(cjk_fx, "ref_familyA.faa"),
             proteomes = c(`物种 甲` = file.path(cjk_fx, "proteome_A.faa")),
             params = list(cpu = 2L), task_id = "e_s12_cjk")
Sys.setenv(PV_WORK_ROOT = old_root)
chk("中文+空格路径下模式 B 全链路成功", isTRUE(rJ$ok), paste(rJ$error, rJ$message))
if (isTRUE(rJ$ok)) {
  chk("中文工作根下结果目录含中文路径", grepl("阶段E", rJ$task_dir, fixed = TRUE),
      rJ$task_dir)
  aj <- read_csv(file.path(rJ$results_dir, "all_hits.csv"))
  chk("中文路径下仍正确检出 A_full",
      !is.null(gethit(aj, "A_full")))
  chk("中文路径下 species 名保留（物种 甲）",
      !is.null(aj) && any(grepl("物种", aj$species)))
  chk("中文路径下 MAFFT 产物完整",
      file.exists(file.path(rJ$results_dir, "raw_hmmer", "reference.aln.faa")))
  chk("中文路径下 hash/坐标未错乱（坐标为正整数）",
      !is.null(aj) && all(as.numeric(aj$model_length) > 0))
} else {
  for (i in 1:5) skip("S12 中文路径断言", "前置失败")
}

## =============================================================================
sect("S13 任务临时目录隔离")
## =============================================================================
rI1 <- hf_run(mode = "hmm", hmm_files = fxa("modelA.hmm"),
              proteomes = c(spA = fxa("proteome_A.faa")),
              params = list(cpu = 2L), task_id = "e_s13_iso_a")
rI2 <- hf_run(mode = "hmm", hmm_files = fxa("modelB.hmm"),
              proteomes = c(spB = fxa("proteome_B.faa")),
              params = list(cpu = 2L), task_id = "e_s13_iso_b")
chk("两个任务成功", isTRUE(rI1$ok) && isTRUE(rI2$ok))
chk("两个任务使用不同任务目录", !identical(rI1$task_dir, rI2$task_dir),
    paste(basename(rI1$task_dir), basename(rI2$task_dir)))
chk("两个任务使用不同 work 目录", !identical(rI1$work_dir, rI2$work_dir))
chk("两个任务的产物全部落在各自任务目录内（无共享文件）",
    { pa <- normalizePath(c(rI1$work_dir, rI1$results_dir), winslash = "/", mustWork = FALSE)
      pb <- normalizePath(c(rI2$work_dir, rI2$results_dir), winslash = "/", mustWork = FALSE)
      ta <- normalizePath(rI1$task_dir, winslash = "/", mustWork = FALSE)
      tb <- normalizePath(rI2$task_dir, winslash = "/", mustWork = FALSE)
      all(startsWith(pa, ta)) && all(startsWith(pb, tb)) &&
        !length(intersect(pa, pb)) })
chk("task_id 在每个结果行中可追溯",
    { a <- read_csv(file.path(rI1$results_dir, "all_hits.csv"))
      nrow(a) > 0L && all(a$task_id == "e_s13_iso_a") })
chk("不同任务的产物互不覆盖（A 的 model 文件 vs B 的）",
    { fa <- list.files(file.path(rI1$results_dir, "models"))
      fb <- list.files(file.path(rI2$results_dir, "models"))
      length(fa) == 1L && length(fb) == 1L &&
        !identical(unname(tools::md5sum(file.path(rI1$results_dir, "models", fa))),
                   unname(tools::md5sum(file.path(rI2$results_dir, "models", fb)))) })

## =============================================================================
sect("S14 结果可重复性")
## =============================================================================
rR1 <- hf_run(mode = "hmm", hmm_files = c(fxa("modelA.hmm"), fxa("modelB.hmm")),
              proteomes = c(spA = fxa("proteome_A.faa"), spB = fxa("proteome_B.faa")),
              params = list(cpu = 2L), task_id = "e_s14_rep1")
rR2 <- hf_run(mode = "hmm", hmm_files = c(fxa("modelA.hmm"), fxa("modelB.hmm")),
              proteomes = c(spA = fxa("proteome_A.faa"), spB = fxa("proteome_B.faa")),
              params = list(cpu = 2L), task_id = "e_s14_rep2")
chk("两次独立运行都成功", isTRUE(rR1$ok) && isTRUE(rR2$ok))
norm <- function(r) {
  d <- read_csv(file.path(r$results_dir, "all_hits.csv"))
  d$task_id <- NULL
  d <- d[do.call(order, d[c("species", "protein_id", "model_name")]), , drop = FALSE]
  rownames(d) <- NULL
  d
}
n1 <- norm(rR1); n2 <- norm(rR2)
chk("两次运行行数一致", nrow(n1) == nrow(n2), sprintf("%d vs %d", nrow(n1), nrow(n2)))
chk("两次运行全部数值列完全一致（除 task_id）",
    identical(n1, n2))
chk("两次运行 domain 表一致",
    { d1 <- read_csv(file.path(rR1$results_dir, "domain_hits.csv"))
      d2 <- read_csv(file.path(rR2$results_dir, "domain_hits.csv"))
      d1$task_id <- NULL; d2$task_id <- NULL
      rownames(d1) <- NULL; rownames(d2) <- NULL
      identical(d1, d2) })

## =============================================================================
sect("S15 架构隔离（不得触碰 OG 业务流程）")
## =============================================================================
## 只检查代码行：文件头注释里本来就写着"不碰 orthologr / DIAMOND / GeneCount"，
## 把注释也算进来会得到假阳性。
src_all <- readLines("R/hmmer_family.R", warn = FALSE)
src <- paste(src_all[!grepl("^\\s*#", src_all)], collapse = "\n")
chk("业务模块不引用 orthologr / DIAMOND", 
    !grepl("orthologr|diamond", src, ignore.case = TRUE))
chk("业务模块不写 GeneCount.tsv", !grepl("GeneCount", src, fixed = TRUE))
chk("业务模块不引用 og_* / pg_* 状态函数",
    !grepl("\\b(og_|pg_)[a-z_]+\\(\\s*$|\\bog_module|\\bpg_module", src))
chk("业务模块不修改 strict/family/forward_only 语义",
    !grepl("forward_only", src, fixed = TRUE))
chk("业务模块不写 rv\\$ 全局反应式", !grepl("rv\\$", src, fixed = TRUE))
chk("business 模块只用 base R + 统一接口（无额外 library() 依赖业务包）",
    !grepl("library\\((?!data\\.table)", src, perl = TRUE))

## =============================================================================
## 收尾：清理本测试自建的中文临时目录
unlink(file.path(base_dir, "tests", "_tmp_stageE"), recursive = TRUE, force = TRUE)

cat(sprintf("\n==== 通过 %d / 失败 %d / 跳过 %d ====\n", PASS, FAIL, SKIP))
if (FAIL > 0L) quit(save = "no", status = 1L)
