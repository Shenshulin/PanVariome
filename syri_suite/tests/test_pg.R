## =============================================================================
##  test_pg.R  --  泛基因组分析 8 页的统计口径回归测试
##
##  用法（在 syri_suite 目录下）：Rscript tests/test_pg.R
##
##  为什么要这个测试：
##    第二阶段给泛基因组模块加了 ① 在线计算，虽然声称「统计与绘图一行不改」，
##    但这句话本身需要被验证。这里把各页依赖的统计函数逐个钉住，
##    用示例数据与一份真实在线计算结果做双基线。
##
##  黄金值来自 data/pangenome 的示例数据（2026-10-31 换的 16 基因组版）：
##    GeneCount 204 OG × 16 基因组
##      -> Core 13 / Soft-core 29 / Shell 149 / Cloud 10 / Private 3
##    性状表 9 性状 × 7 基因组
##    OG 矩阵由 GeneCount 按性状基因组派生：193 OG × 7 基因组（剔掉 11 个全 0 行）
##      -> Core 33 / Soft-core 47 / Shell 62 / Cloud 32 / Private 19
## =============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

base_dir <- normalizePath(".")
setwd(base_dir)
source("R/pg_utils.R",   encoding = "UTF-8")
source("R/og_adapter.R", encoding = "UTF-8")

PASS <- 0L; FAIL <- 0L
chk <- function(label, cond, extra = "") {
  ok <- isTRUE(cond)
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  cat(sprintf("  [%s] %s %s\n", if (ok) "PASS" else "FAIL", label,
              if (nzchar(extra)) paste0("(", extra, ")") else ""))
}

demo <- file.path(base_dir, "data", "pangenome")
if (!dir.exists(demo)) stop("缺少示例数据：", demo)

## ---------------------------------------------------------------- ② 数据
cat("\n== ② 数据载入 ==\n")
gc <- load_gene_count(file.path(demo, "Orthogroups.GeneCount.tsv"))
tp <- load_trait_table(file.path(demo, "trait.txt"))
og <- derive_og_matrix(gc, tp)

chk("GeneCount 204 × 16", identical(dim(gc$mat), c(204L, 16L)), paste(dim(gc$mat), collapse = "x"))
chk("GeneCount 已剔除 Total", !("Total" %in% gc$genomes), paste(gc$genomes, collapse = ","))
chk("trait 9 × 7", nrow(tp$df) == 9L && length(tp$genomes) == 7L,
    sprintf("%d x %d", nrow(tp$df), length(tp$genomes)))
chk("GeneCount 无 NA", !anyNA(gc$mat))
chk("派生矩阵 193 × 7", identical(dim(og$mat), c(193L, 7L)), paste(dim(og$mat), collapse = "x"))
chk("派生矩阵无 NA", !anyNA(og$mat))
chk("派生矩阵的列 = 性状基因组", setequal(colnames(og$mat), tp$genomes),
    paste(colnames(og$mat), collapse = ","))
chk("示例数据不再带 og.txt", !file.exists(file.path(demo, "og.txt")))

## 派生的两条规则：按性状表裁列 + 剔掉这批基因组里一个拷贝都没有的 OG
proj <- gc$mat[rownames(og$mat), colnames(og$mat), drop = FALSE]
chk("派生矩阵 = GeneCount 按性状基因组投影", isTRUE(all.equal(og$mat, proj)),
    sprintf("%d 个单元格", length(og$mat)))
chk("剔除了 11 个全 0 的 OG", og$dropped == 11L, og$dropped)
chk("派生矩阵里没有全 0 行", sum(rowSums(og$mat) == 0) == 0L)

## ---------------------------------------------------------------- ③ 组成
cat("\n== ③ 泛基因组组成（GeneCount 的 16 个基因组）==\n")
pan <- pan_classification(gc$mat, softcore = TRUE, shell_min = 3)
cs <- class_summary(pan)
get_n <- function(k) cs$n[as.character(cs$Class) == k]

chk("Core = 13", get_n("Core") == 13L, get_n("Core"))
chk("Soft-core = 29", get_n("Soft-core") == 29L, get_n("Soft-core"))
chk("Shell = 149", get_n("Shell") == 149L, get_n("Shell"))
chk("Cloud = 10", get_n("Cloud") == 10L, get_n("Cloud"))
chk("Private = 3", get_n("Private") == 3L, get_n("Private"))
chk("五类之和 = 204", sum(cs$n) == 204L, sum(cs$n))
chk("百分比之和 ≈ 100", abs(sum(cs$percentage) - 100) < 1e-6, round(sum(cs$percentage), 4))

## occupancy 与分类自洽
chk("Core 的 occupancy 全为 16", all(pan$Occupancy[pan$Class == "Core"] == 16L))
chk("Private 的 occupancy 全为 1", all(pan$Occupancy[pan$Class == "Private"] == 1L))

## 关闭 Soft-core 后的口径
pan2 <- pan_classification(gc$mat, softcore = FALSE, shell_min = 3)
cs2 <- class_summary(pan2)
chk("关闭 Soft-core 后该类为 0",
    cs2$n[as.character(cs2$Class) == "Soft-core"] == 0L)
chk("关闭 Soft-core 后 Shell 吸收 29 个", cs2$n[as.character(cs2$Class) == "Shell"] == 178L,
    cs2$n[as.character(cs2$Class) == "Shell"])
chk("关闭 Soft-core 后总和不变", sum(cs2$n) == 204L, sum(cs2$n))

## 切到派生矩阵（7 个有性状的基因组）后是另一套数
cs_og <- class_summary(pan_classification(og$mat, softcore = TRUE, shell_min = 3))
get_og <- function(k) cs_og$n[as.character(cs_og$Class) == k]
chk("派生矩阵 7 基因组：33 / 47 / 62 / 32 / 19",
    identical(as.integer(c(get_og("Core"), get_og("Soft-core"), get_og("Shell"),
                           get_og("Cloud"), get_og("Private"))), c(33L, 47L, 62L, 32L, 19L)),
    paste(cs_og$n, collapse = "/"))

## 各基因组五类计数（堆叠图数据）
pgc <- per_genome_class_counts(gc$mat, pan)
chk("per_genome_class_counts 行数 = 16 × 5", nrow(pgc) == 80L, nrow(pgc))
## 按基因组名对齐再比：tapply 会按因子水平重排，不能直接和 colSums 的列序比
cnt_by_genome <- tapply(pgc$OG_number, as.character(pgc$Genome), sum)
presence_by_genome <- colSums(gc$mat > 0)
chk("每个基因组的计数之和 = 该基因组的 OG 数",
    all(cnt_by_genome[names(presence_by_genome)] == presence_by_genome),
    "各基因组 presence 数应与分类矩阵一致")

## ---------------------------------------------------------------- ④ 曲线
cat("\n== ④ Core-Pan 累积曲线 ==\n")
set.seed(123)
cv <- pan_accumulation(gc$mat, n_perm = 20, seed = 123)
chk("曲线行数 = 20 × 16", nrow(cv) == 320L, nrow(cv))
csum <- summarise_curve(cv)
chk("汇总行数 = 16", nrow(csum) == 16L, nrow(csum))
chk("末点 Pan = 204", csum$Pan_mean[16] == 204, csum$Pan_mean[16])
chk("末点 Core = 13", csum$Core_mean[16] == 13, csum$Core_mean[16])
chk("Pan 单调不减", all(diff(csum$Pan_mean) >= 0))
chk("Core 单调不增", all(diff(csum$Core_mean) <= 0))
chk("区间带包住均值",
    all(csum$Pan_lo <= csum$Pan_mean & csum$Pan_mean <= csum$Pan_hi))

## 同一 seed 必须可复现
cv2 <- pan_accumulation(gc$mat, n_perm = 20, seed = 123)
chk("同种子结果可复现", identical(cv$Pan, cv2$Pan), "随机置换可复现")

long <- curve_to_long(csum)
chk("长格式 32 行", nrow(long) == 32L, nrow(long))
chk("长格式含两类", setequal(unique(long$Type), c("Pan genome", "Core genome")))

## ---------------------------------------------------------------- ⑤ 热图
cat("\n== ⑤ 拷贝数热图 ==\n")
m <- og$mat
chk("拷贝数矩阵无 NA", !anyNA(m))
chk("拷贝数非负", all(m >= 0))
chk("有拷贝数信息的 OG = 193", sum(rowSums(m) > 0) == 193L, sum(rowSums(m) > 0))
chk("全零 OG 已被剔除（0 个）", sum(rowSums(m) == 0) == 0L)

## ---------------------------------------------------------------- ⑥⑦ 关联
cat("\n== ⑥ 多状态关联（Spearman）==\n")
gen <- intersect(colnames(m), names(tp$df))
chk("关联共有 7 个物种", length(gen) == 7L, length(gen))

ms <- multi_state_spearman(m, tp$df, gen, min_n = 3, min_states = 3)
chk("多状态结果非空", !is.null(ms))
chk("多状态 225 行", nrow(ms) == 225L, nrow(ms))
chk("覆盖 9 个性状", length(unique(ms$Trait)) == 9L, length(unique(ms$Trait)))
chk("未校正 P<0.05 有 21 条", sum(ms$P < 0.05) == 21L, sum(ms$P < 0.05))
chk("相关系数在 [-1,1]", all(abs(ms$EffectSize) <= 1))
chk("States 均 ≥ 3", all(ms$States >= 3), min(ms$States))

cat("\n== ⑦ 双状态关联（Welch t）==\n")
ts <- two_state_ttest(m, tp$df, gen)
chk("双状态结果非空", !is.null(ts))
chk("双状态 711 行", nrow(ts) == 711L, nrow(ts))
chk("按性状分别做 BH（P_adj ≥ P）", all(ts$P_adj >= ts$P - 1e-12))
chk("Direction 只有正负两种",
    setequal(unique(ts$Direction), c("Positive", "Negative")),
    paste(unique(ts$Direction), collapse = ","))
## 7 个基因组做 Welch t 功效很低，示例数据校正后没有显著项 —— 这是数据规模决定的，
## 不是 bug；页面上「显著 OG 箱线图」会显示空状态提示。这里把两件事都钉住。
chk("示例数据 BH 校正后无显著项", sum(ts$P_adj < 0.05) == 0L, sum(ts$P_adj < 0.05))

## 箱线图取数函数本身要能在「给定若干行」时正常出数据（不依赖显著性）
sig <- ts[order(ts$P_adj), ][seq_len(5), ]
bxp <- two_state_plot_data(sig, m, tp$df, gen, max_facet = 12)
chk("箱线图数据非空", !is.null(bxp))
chk("facet 数 ≤ 12", nlevels(bxp$data$Facet) <= 12L, nlevels(bxp$data$Facet))
chk("箱线图数据无 NA 值", !anyNA(bxp$data$Value))
chk("空输入返回 NULL", is.null(two_state_plot_data(ts[0, ], m, tp$df, gen)))

## ---------------------------------------------------------------- ⑧ 单 OG
cat("\n== ⑧ 单 OG 检索 ==\n")
og_id <- rownames(m)[1]
tr_name <- tp$df$ID[1]
d <- single_og_table(og_id, m, tp$df, gen, tr_name)
chk("单 OG 明细行数 = 物种数", nrow(d) == length(gen), nrow(d))
chk("含 CopyNumber 与性状列", all(c("CopyNumber", tr_name) %in% names(d)),
    paste(names(d), collapse = ","))
chk("CopyNumber 与矩阵一致",
    all(d$CopyNumber == as.numeric(m[og_id, gen])))

## ---------------------------------------------------------------- 在线结果
cat("\n== 在线计算结果走同一套统计 ==\n")
fix <- file.path(base_dir, "tests", "fixture", "Results_test")
if (dir.exists(fix)) {
  out <- file.path(tempdir(), "pg_from_online")
  unlink(out, recursive = TRUE)
  conv <- og_convert_result(fix, out, species_order = c("Bsub", "Ecoli", "Paer"))
  chk("fixture 转换成功", isTRUE(conv$ok), paste(conv$report$errors, collapse = ";"))
  chk("转换结果不再产出 og.txt", !file.exists(file.path(out, "og.txt")))

  gc2 <- load_gene_count(file.path(out, "Orthogroups.GeneCount.tsv"))
  ## 在线结果只有 GeneCount，没有性状表：派生矩阵应退回全部物种、不裁列
  og2 <- derive_og_matrix(gc2, NULL)
  chk("在线 GeneCount 179 × 3", identical(dim(gc2$mat), c(179L, 3L)),
      paste(dim(gc2$mat), collapse = "x"))
  chk("无性状表时派生矩阵保留全部 3 个物种", identical(dim(og2$mat), c(179L, 3L)),
      paste(dim(og2$mat), collapse = "x"))

  pan3 <- pan_classification(og2$mat, softcore = TRUE, shell_min = 3)
  cs3 <- class_summary(pan3)
  chk("在线结果可分类", sum(cs3$n) == 179L, sum(cs3$n))
  ## n = 3 且开 Soft-core 时 Shell 区间为 [3,1]，必然为空 —— 这是现有口径的固有行为
  chk("n=3 时 Shell 恒为 0（口径固有行为）",
      cs3$n[as.character(cs3$Class) == "Shell"] == 0L,
      paste(cs3$Class, cs3$n, sep = "=", collapse = " "))
  chk("n=3 时 Core + Soft-core + Private = 总数",
      sum(cs3$n[as.character(cs3$Class) %in% c("Core", "Soft-core", "Private")]) == 179L)

  ## 曲线也能跑（n=3 时点数少）
  cv3 <- pan_accumulation(og2$mat, n_perm = 10, seed = 1)
  cs3s <- summarise_curve(cv3)
  chk("在线结果曲线 3 个点", nrow(cs3s) == 3L, nrow(cs3s))
  chk("在线曲线末点 Pan = 179", cs3s$Pan_mean[3] == 179, cs3s$Pan_mean[3])
} else {
  cat("  [SKIP] 缺少 tests/fixture/Results_test\n")
}

## ---------------------------------------------------------------- 汇总
cat(sprintf("\n==== 结果：%d 通过 / %d 失败 ====\n", PASS, FAIL))
quit(save = "no", status = if (FAIL > 0L) 1L else 0L)
