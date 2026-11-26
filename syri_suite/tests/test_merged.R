## =============================================================================
##  test_merged.R  --  syri_suite 双模式冒烟测试
##
##  验证两套数据源在同一 app 里都正常，且**页面功能对齐**：
##    ① 已有油菜数据（预建库 db/test.db）：看板 / 基因查询 / 类型统计 / 明细
##    ② 上传自有数据：扫描 → 建临时索引 → 同样的看板与基因查询
##
##  用法（在 syri_suite 目录下）：Rscript tests/test_merged.R
##
##  说明：断言都打在 output 上（而不是内部 reactive），这样重构实现时
##  （例如把看板/基因查询抽成共享模块）测试不会跟着碎。
##    renderPlot  → list
##    renderDT / renderGirafe（server = TRUE / girafe）→ json 字符串
##    renderUI    → shiny.tag 列表
## =============================================================================

suppressPackageStartupMessages({
  library(shiny); library(data.table); library(ggplot2); library(DT)
  library(bslib); library(DBI); library(RSQLite); library(scales)
})

base_dir <- normalizePath(".")
setwd(base_dir)
demo_dir <- normalizePath(file.path(base_dir, "..", "app", "tests", "demo"))
## 示例数据 = 预建库 + 目录里的 .out：这里用 db/test.db 与 tests/demo 下的两份 .out
## GB_DEMO_DIR 也要指过来：否则 gb_demo_gff() 会先去随包分发的 data/demo/
## 找到 Bna_ZS11.gff3.gz，参考行就变成 ZS11 而不是 fixture 里的 synth_ref
Sys.setenv(GB_DB_PATH = normalizePath(file.path(base_dir, "db", "test.db")),
           GB_DATA_DIR = demo_dir,
           GB_DEMO_DIR = demo_dir,
           GB_NO_BROWSER = "1")
outA <- file.path(demo_dir, "sampleA_syri.out")
outB <- file.path(demo_dir, "sampleB_syri.out")
gff  <- file.path(demo_dir, "synth_ref.gff3")
if (!all(file.exists(c(outA, outB, gff)))) {
  stop("缺少演示数据：", demo_dir)
}

PASS <- 0L; FAIL <- 0L
chk <- function(label, cond, extra = "") {
  ok <- isTRUE(cond)
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  cat(sprintf("  [%s] %s %s\n", if (ok) "PASS" else "FAIL", label,
              if (nzchar(extra)) paste0("(", extra, ")") else ""))
}
cls <- function(x) paste(class(x), collapse = "/")
txt <- function(x) paste(as.character(x), collapse = "")

shiny::testServer(app = base_dir, {
  session$setInputs(main_nav = "sv",
                    sv_types = GB_ALL_TYPES, len_min = NA, len_max = NA,
                    apply_filter = 1, b_shared_min = 2, b_shared_min_gene = 1)

  ## testServer(app=) 只跑 server，ui.R 是**惰性**的（shinyAppDir 的 ui 是个函数，
  ## 要等真请求才求值）。所以 UI 层写错（比如给 bslib::navset_pill 传了它不认的
  ## 参数）时这里的断言全绿、app 却起不来 —— 单独构建一遍把这类错误挡在测试里。
  cat("\n== UI 能真正构建 ==\n")
  chk("source ui.R 不报错", isTRUE(tryCatch({
    sys.source("ui.R", envir = new.env(parent = environment()))
    TRUE
  }, error = function(e) {
    cat("   UI 构建失败:", conditionMessage(e), "\n")
    FALSE
  })))

  cat("\n== 数据源 ① 示例数据（预建库 + .out，一键载入）==\n")
  chk("载入前说明「尚未载入」", grepl("尚未载入", txt(output$demo_status)),
      gsub("\\s+", " ", substr(txt(output$demo_status), 1, 60)))

  session$setInputs(load_demo_sv = 1)
  session$flushReact()
  chk("示例数据识别 2 个文件", identical(output$vb_files, "2"), output$vb_files)
  chk("示例数据自带索引（不需要构建）",
      grepl("示例数据自带索引", gsub("<[^>]+>", "", txt(output$index_status))))
  chk("看板 kpi_samples == 2", identical(output$b_kpi_samples, "2"))
  chk("看板 5 张图都能渲染", all(!vapply(list(
      output$b_plot_sample_class, output$b_plot_sample_type, output$b_plot_chr_heatmap,
      output$b_plot_len_box, output$b_plot_sharing), is.null, logical(1))))
  chk("共享 SV 表渲染", identical(cls(output$b_tbl_shared), "json"))
  chk("样本×类型矩阵渲染", identical(cls(output$b_tbl_overview), "json"))

  session$setInputs(b_gene_id = "gene1", b_flank = 2000, b_gene_query = 1,
                    b_insdel_len_min = 50, b_struct_samples = "__auto__",
                    b_struct_diff_min = 50, b_merge_pos_tol = 100, b_merge_len_tol = 100)
  session$flushReact()
  note <- gsub("<[^>]+>", "", txt(output$b_gene_note))
  chk("基因查询（gene1）命中", grepl("找到 1 个", note), gsub("\\s+", " ", note))
  chk("基因信息表渲染", nchar(gsub("<[^>]+>", "", txt(output$b_gene_info))) > 20)
  chk("窗口内 SV 计数图", !is.null(output$b_plot_gene_sample))
  chk("窗口内 SV 计数图（全部基因汇总）", !is.null(output$b_plot_gene_sample_all))
  chk("区域分布图", !is.null(output$b_plot_gene_region))
  chk("INS/DEL 轨道出图", nchar(txt(output$b_plot_gene_insdel)) > 1000)
  chk("结构对比出图", nchar(txt(output$b_plot_gene_structure)) > 1000)
  chk("参考行用示例注释名", grepl("synth_ref \\(ref\\)", txt(output$b_plot_gene_structure)),
      "示例数据的参考名取自 Bna_ZS11.gff3 这类文件名")
  chk("SV 矩阵热图", !is.null(output$b_plot_sv_matrix))
  chk("SV 矩阵宽表渲染", identical(cls(output$b_tbl_sv_matrix), "json"))
  chk("基因明细表渲染", identical(cls(output$b_tbl_gene_detail), "json"))

  chk("类型统计矩阵渲染", identical(cls(output$tbl_counts), "json"))
  chk("类型堆叠图", !is.null(output$plot_stack))
  chk("长度密度图", !is.null(output$plot_density))
  session$setInputs(detail_sample = "sampleA", detail_load = 1)
  session$flushReact()
  chk("结构变异明细表渲染", identical(cls(output$tbl_detail), "json"))

  ## ---- 数据源 ② 上传自有数据 ----
  cat("\n== 数据源 ② 上传自有数据（替换掉示例数据）==\n")
  session$setInputs(main_nav = "sv",
    out_files = data.frame(
      name = c("sampleA_syri.out", "sampleB_syri.out"),
      size = c(file.size(outA), file.size(outB)),
      type = "text/plain", datapath = c(outA, outB), stringsAsFactors = FALSE))
  session$flushReact()
  chk("上传后识别到 2 个文件", identical(output$vb_files, "2"))
  ## SNP 不纳入分析：扫描阶段就要把它单独拎出来计数，而不是混进 ShV
  chk("扫描把 SNP 单独计数（193,468 条）",
      identical(output$vb_snp, "193,468"), output$vb_snp)
  chk("未建索引时看板给提示", grepl("构建分析索引", txt(output$b_dash_gate)))
  chk("未建索引时基因查询给提示", grepl("构建分析索引", txt(output$b_gene_gate)))

  ## GFF3 是可选的，但基因查询要用
  session$setInputs(gff_file = data.frame(
    name = "synth_ref.gff3", size = file.size(gff), type = "text/plain",
    datapath = gff, stringsAsFactors = FALSE))
  session$flushReact()

  session$setInputs(build_index = 1)
  session$flushReact()
  st <- gsub("<[^>]+>", " ", txt(output$index_status))
  chk("索引建成", grepl("索引就绪", st), gsub("\\s+", " ", substr(st, 1, 90)))
  chk("索引含基因数", grepl("基因", st))
  chk("建成后看板提示消失", is.null(output$b_dash_gate))
  chk("看板 kpi_samples == 2（上传）", identical(output$b_kpi_samples, "2"))

  ## 索引库本身：SNP 行必须一条不剩，但条数要记在 meta 里
  ## （库按会话 token 放在子目录里，所以递归找最新的那个）
  cand <- list.files(GB_UPLOAD_INDEX_DIR, pattern = "^session_index\\.db$",
                     recursive = TRUE, full.names = TRUE)
  idx_db <- if (length(cand)) cand[which.max(file.mtime(cand))] else ""
  if (nzchar(idx_db) && file.exists(idx_db)) {
    cc <- DBI::dbConnect(RSQLite::SQLite(), idx_db)
    n_snp_row <- DBI::dbGetQuery(cc, "SELECT COUNT(*) n FROM sv WHERE type = 'SNP'")$n
    n_snp_meta <- DBI::dbGetQuery(cc, "SELECT value FROM meta WHERE key = 'n_snp'")$value
    n_rows <- DBI::dbGetQuery(cc, "SELECT COALESCE(SUM(n_total),0) n FROM agg_sample")$n
    DBI::dbDisconnect(cc)
    chk("索引里没有 SNP 行", identical(as.integer(n_snp_row), 0L), n_snp_row)
    chk("meta 记下被排除的 SNP 条数 193,468",
        length(n_snp_meta) == 1L && identical(as.numeric(n_snp_meta), 193468), n_snp_meta)
    chk("agg_sample 的 n_total 不含 SNP", n_rows > 0 && n_rows < 193468, n_rows)
  } else {
    chk("索引里没有 SNP 行", FALSE, "找不到索引库")
  }
  chk("看板类型图", !is.null(output$b_plot_sample_class))
  chk("看板共享表", identical(cls(output$b_tbl_shared), "json"))

  session$setInputs(b_gene_id = "gene1", b_flank = 2000, b_gene_query = 1,
                    b_shared_min_gene = 1, b_insdel_len_min = 50,
                    b_struct_samples = "__auto__", b_struct_diff_min = 50,
                    b_merge_pos_tol = 100, b_merge_len_tol = 100)
  session$flushReact()
  bnote <- gsub("<[^>]+>", "", txt(output$b_gene_note))
  chk("上传数据基因查询命中", grepl("找到 1 个", bnote), gsub("\\s+", " ", bnote))
  chk("上传数据 INS/DEL 出图", nchar(txt(output$b_plot_gene_insdel)) > 800)
  bst <- txt(output$b_plot_gene_structure)
  chk("上传数据结构对比出图", nchar(bst) > 800)
  chk("结构图参考行用上传 GFF 的名字", grepl("synth_ref \\(ref\\)", bst))
  chk("上传数据 SV 矩阵", identical(cls(output$b_tbl_sv_matrix), "json"))
  chk("上传数据明细表", identical(cls(output$b_tbl_gene_detail), "json"))

  session$setInputs(drop_index = 1)
  session$flushReact()
  chk("清除索引后回到提示态", grepl("构建分析索引", txt(output$b_dash_gate)))

  ## ---- 统一类型过滤（两个模式共用侧栏）----
  cat("\n== 侧栏统一过滤 ==\n")
  session$setInputs(sv_types = "DEL")
  chk("统一 sv_types() == DEL", identical(sv_types(), "DEL"))
})

cat(sprintf("\n== 结果: PASS = %d  FAIL = %d ==\n", PASS, FAIL))
## 注意 exit code：本机 R 4.6.0 加载任何「用 4.6.1 编译」的扩展包后，进程退出阶段必崩
## （`Rscript -e 'library(ggplot2)'` 也是 139，与项目代码无关）。所以别拿 $? 判成败，
## 以上面的 PASS/FAIL 为准；这里仍返回真实 status，方便真修好环境后 CI 直接用。
quit(save = "no", status = if (FAIL > 0L) 1L else 0L)
