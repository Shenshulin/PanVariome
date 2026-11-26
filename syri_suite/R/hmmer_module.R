## =============================================================================
##  R/hmmer_module.R  --  ① 同源推断页里的 HMMER 基因家族鉴定模式（阶段 F）
##
##  五个区域（对应用户阶段 F 任务书第三节）：
##    1. 分析模式选择   hm_submode：已有 HMM / 参考蛋白建模型
##    2. 输入文件       模型或参考 FASTA + 多个物种蛋白组（物种名可改、独立 ID）
##    3. 分析参数       Full E / Domain E / HMM Coverage / Bit Score（可选）/ 线程
##    4. 运行状态       开始 / 取消 / 进度 / 当前步骤 / 当前物种与模型 / 日志
##    5. 结果展示       摘要、每物种计数、三档分级、Coverage 与 Bit Score 分布、
##                      Domain 详情、蛋白详情、全部下载 + ZIP
##
##  ---- 架构约束（本阶段最重要的一条）----
##    这里**不碰**任何 OG 状态：不写 rv$gc / rv$og / rv$gc_file，不生成
##    GeneCount.tsv，不调用 og_convert_result()。结果在本模块内展示 + 下载；
##    需要进下游时只把「结果目录 + 摘要」挂到共享 rv$hmmer_last（2026-11-08 起），
##    由 ② 数据页自己调 pg_bridge_hmmer() 去转换 —— 本模块仍然不碰 rv$gc / rv$og。
##
##  ---- 复用而不是重建 ----
##    业务逻辑：R/hmmer_family.R（阶段 E）的 hf_run()
##    工具与进程：R/external_tools.R（阶段 D）的 pv_* / cancel_poll_ms
##    任务与轮询：R/hmmer_task.R（本阶段），仍是「一个 job_dir 一份 status.json」
##                的同一套 worker 模式，没有第二套工具管理机制。
## =============================================================================

## 占位表：直接用 data.frame(提示 = ...) 在 C locale 下会解析失败
## （非 ASCII 标识符），统一走这个构造器。
.hm_note_df <- function(txt) {
  d <- data.frame(x = txt, stringsAsFactors = FALSE)
  names(d) <- "提示"
  d
}

## =============================================================================
##  UI -- 区域 1–4（左侧栏）
## =============================================================================

hmmer_control_ui <- function() {
  p <- hf_default_params()
  shiny::tagList(
    ## ---------- 区域 1：子模式 ----------
    shiny::radioButtons("hm_submode", "HMMER 分析方式",
      choices = c("使用已有 HMM 模型" = "hmm",
                  "用参考蛋白构建自定义 HMM" = "family"),
      selected = "hmm"),
    .pg_hint("已有 profile HMM（如 Pfam 下载的 .hmm）选第一种；",
             "只有一组家族成员的蛋白序列、需要现场建模型时选第二种",
             "（MAFFT → Stockholm → hmmbuild → hmmsearch，全程本机完成）。"),
    shiny::uiOutput("hm_tools_box"),

    ## ---------- 区域 2：输入文件 ----------
    shiny::conditionalPanel(
      condition = "input.hm_submode == 'hmm'",
      shiny::fileInput("hm_models", "HMM 模型文件（可多选）",
        multiple = TRUE, width = "100%", accept = c(".hmm")),
      .pg_hint("可一次给多个模型：每个模型分别检索、分别计入结果，",
               "不会把不同模型的命中合并成一条。")
    ),
    shiny::conditionalPanel(
      condition = "input.hm_submode == 'family'",
      shiny::fileInput("hm_ref", "参考家族蛋白 FASTA（单选）",
        multiple = FALSE, width = "100%",
        accept = c(".fa", ".faa", ".fasta", ".fas", ".pep")),
      .pg_hint("至少 2 条序列（MAFFT 与 hmmbuild 都需要）。",
               "文件内每条序列视为该家族的一个成员，含旁系同源也可以。")
    ),

    shiny::fileInput("hm_proteomes", "各物种蛋白质 FASTA（可多选）",
      multiple = TRUE, width = "100%",
      accept = c(".fa", ".faa", ".fasta", ".fas", ".pep")),
    .pg_hint("每个文件一个物种的完整预测蛋白组。文件同名不影响识别：",
             "每个蛋白组有独立 ID，物种名以下方填写为准。"),
    shiny::uiOutput("hm_species_inputs"),

    ## ---------- 区域 3：参数 ----------
    shiny::tags$details(
      class = "hm-adv",
      shiny::tags$summary("分析参数（点击展开；默认值适用于大多数情况）"),
      shiny::numericInput("hm_full_evalue", "Full E-value 上限", p$full_evalue,
                          min = 0, step = 1e-10),
      .pg_hint("整条序列的显著性阈值：full sequence E-value 超过它就只算 low-confidence。"),
      shiny::numericInput("hm_dom_evalue", "Domain E-value 上限", p$dom_evalue,
                          min = 0, step = 1e-10),
      .pg_hint("单个结构域的条件 E-value（i-Evalue）阈值。"),
      shiny::numericInput("hm_min_cov", "最低 HMM Coverage（0–1）", p$min_hmm_coverage,
                          min = 0, max = 1, step = 0.05),
      .pg_hint("HMM Coverage = 命中覆盖的模型区间长度 ÷ HMM 模型长度，",
               "衡量的是「命中区域覆盖模型的程度」，不是蛋白质全长的覆盖程度。",
               "模型 100 aa、命中覆盖 41 aa 时 Coverage = 0.41，",
               "即使这条蛋白有 800 aa 也一样。低于此值判为 partial-domain。"),
      shiny::checkboxInput("hm_use_bit", "启用最低 Bit Score 要求", FALSE),
      shiny::conditionalPanel(
        condition = "input.hm_use_bit == true",
        shiny::numericInput("hm_bit_score", "最低 Bit Score", 25, min = 0, step = 1),
        .pg_hint("整条序列的 bit score 低于此值时判为 low-confidence（不会被丢弃，",
                 "仍保留在表里供人工复核）。默认不启用。")
      ),
      shiny::numericInput("hm_cpu", "CPU 线程数", p$cpu, min = 1, max = 8, step = 1),
      .pg_hint("传给 hmmsearch --cpu。线程越多单次检索越快，但多物种并发时不要占满机器。")
    ),

    shiny::hr(),
    ## ---------- 区域 4：运行状态 ----------
    shiny::div(class = "pg-btn-row",
      shiny::actionButton("hm_check", "检查输入",
        class = "btn-sm btn-outline-primary", icon = shiny::icon("clipboard-check")),
      shiny::actionButton("hm_start", "开始分析",
        class = "btn-sm btn-primary", icon = shiny::icon("play"))),
    shiny::uiOutput("hm_validate_box"),
    shiny::hr(),
    shiny::uiOutput("hm_status"),
    shiny::div(class = "pg-btn-row", shiny::uiOutput("hm_action_box"))
  )
}

## 右侧栏：HMMER 自己的日志与说明（与 OG 的「输入清单/转换报告」完全分开）
hmmer_side_ui <- function() {
  bslib::navset_card_tab(
    bslib::nav_panel("运行日志", shiny::verbatimTextOutput("hm_log")),
    bslib::nav_panel("运行报告", shiny::verbatimTextOutput("hm_run_report")),
    bslib::nav_panel("说明", shiny::div(class = "pg-help",
      shiny::tags$h5("1. 这个模式做什么"),
      shiny::tags$p("用 profile HMM 在蛋白组里找基因家族成员。它和「参考基因家族检索」是两种互不依赖的鉴定方法，结果都只在本页展示与下载；想让它们进下游，去 ②数据 页「从 ① 的结果载入」——HMMER 会按「模型 × 物种」计数成矩阵。注意那份矩阵的行是 profile 模型，不是 OrthoFinder 的直系同源群，③ 的 Core/Pan 在它上面只表示模型层面的分布。"),
      shiny::tags$h5("2. 两种方式"),
      shiny::tags$ul(
        shiny::tags$li("已有 HMM：直接给 .hmm 文件（Pfam / InterPro 下载的都行），一个或多个。"),
        shiny::tags$li("参考蛋白建模型：给一组家族成员的蛋白序列，本机依次跑 MAFFT → Stockholm → hmmbuild → hmmsearch。")
      ),
      shiny::tags$h5("3. HMM Coverage 是什么"),
      shiny::tags$p("HMM Coverage = (HMM_End − HMM_Start + 1) ÷ HMM 模型长度（闭区间）。它衡量命中区域覆盖模型本身的程度，与蛋白质总长无关。所以一条很长的蛋白只命中模型的局部时，HMM Coverage 会明显小于 1，被判为 partial-domain；反过来，一条很短的蛋白只要完整覆盖模型，HMM Coverage 仍然接近 1。"),
      shiny::tags$h5("4. 三档分级"),
      shiny::tags$ul(
        shiny::tags$li("High-confidence：full E-value、domain E-value 达标，且 HMM Coverage ≥ 阈值（默认 0.70）。"),
        shiny::tags$li("Partial-domain：显著命中，但 HMM Coverage 低于阈值——只命中了模型的一部分。"),
        shiny::tags$li("Low-confidence：显著但不满足其它条件（例如可选的 bit score 门槛）。")
      ),
      shiny::tags$p("High-confidence 只是「计算证据支持」，不等于功能已经过实验验证；写文章时请连同 METHODS.txt 一起引用。"),
      shiny::tags$h5("5. 无命中不是失败"),
      shiny::tags$p("某物种确实没有该家族成员时，任务仍然算成功，结果表为空、计数为 0，并在摘要里明确写「无命中」。只有工具报错、输入非法、进程被杀才算失败。"),
      shiny::tags$h5("6. 取消"),
      shiny::tags$p("点「取消」会杀掉正在运行的 HMMER / MAFFT 进程（进程级取消），不是只停进度条。取消后该任务不会再写任何结果。"),
      shiny::tags$h5("7. 数据去向"),
      shiny::tags$p("输入、中间文件与原始 HMMER 输出都在本机任务目录里，不上传任何位置。结果下载只打包本次任务真实产出的文件。")
    ))
  )
}

## =============================================================================
##  UI -- 区域 5（页面下方全宽结果区）
## =============================================================================

hmmer_result_ui <- function() {
  shiny::div(class = "hm-result",
    shiny::uiOutput("hm_result_summary"),
    shiny::uiOutput("hm_result_downloads"),

    bslib::layout_columns(col_widths = c(6, 6), gap = "1rem",
      bslib::card(fill = FALSE,
        bslib::card_header(.card_head("HMM Coverage 分布", "chart-column")),
        shiny::plotOutput("hm_plot_cov", height = "230px")),
      bslib::card(fill = FALSE,
        bslib::card_header(.card_head("Bit Score 分布", "chart-column")),
        shiny::plotOutput("hm_plot_bit", height = "230px"))),

    bslib::card(fill = FALSE,
      bslib::card_header(.card_head("每物种候选数", "table-cells-large")),
      DT::DTOutput("hm_tbl_counts")),

    bslib::card(fill = FALSE,
      bslib::card_header(.card_head("序列级命中", "table-list")),
      shiny::div(class = "pg-hint", "点任意一行查看该蛋白的模型、Domain 位置、E-value、Bit Score 与 Coverage。"),
      DT::DTOutput("hm_tbl_hits")),

    shiny::uiOutput("hm_protein_detail"),

    bslib::card(fill = FALSE,
      bslib::card_header(.card_head("Domain 命中详情", "table-list")),
      DT::DTOutput("hm_tbl_dom")),

    bslib::card(fill = FALSE,
      bslib::card_header(.card_head("方法学（METHODS.txt）", "file-lines")),
      shiny::verbatimTextOutput("hm_methods"))
  )
}

## =============================================================================
##  Server
## =============================================================================

#' @param rv 不接收、不使用（只为签名一致留位）；HMMER 不写任何全局状态
hmmer_server <- function(input, output, session, rv = NULL) {

  hm <- shiny::reactiveValues(
    submode   = "hmm",
    tools     = NULL,
    check     = NULL,
    files     = NULL,          # hm_proteomes 的 data.frame
    species   = character(0),
    job_id    = NULL,
    job_dir   = NULL,
    task_id   = NULL,
    state     = "idle",        # idle / running / cancelling / done / failed / cancelled
    run_mode  = NULL,          # 提交时快照；运行中切换子模式不改变已提交任务的步骤表
    phase     = "",
    step      = "",
    progress  = 0,
    message   = "",
    error     = "",
    started   = NULL,
    cancel_at = NULL,
    log_checked = NULL,
    report    = NULL,
    results   = NULL,
    seq_index = NULL,
    finished_at = NULL
  )

  ## 结果是否属于「当前这次提交」——切模式/换文件后旧结果要作废，但不能误删
  hm_has_result <- function() {
    isTRUE(hm$state %in% c("done", "failed", "cancelled")) && !is.null(hm$job_dir)
  }

  ## 把「最近一次成功的结果」暴露给 ② 泛基因组数据页。
  ## 跨模块只通过共享的 rv 传一个指针与摘要，不共享本模块的 reactiveValues；
  ## ② 页拿到 dir 后自己用 pg_bridge_hmmer() 解析，失败也只影响它自己。
  .publish_last <- function(results_dir) {
    if (is.null(rv) || is.null(results_dir) || !nzchar(results_dir)) return(invisible(NULL))
    h <- tryCatch(hm_read_results(results_dir)$all_hits, error = function(e) NULL)
    keep <- if (is.null(h) || !NROW(h)) h else
      h[as.character(h$evidence_level) %in% c("high_confidence", "partial_domain"), , drop = FALSE]
    rv$hmmer_last <- list(
      dir       = results_dir,
      at        = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
      n_models  = if (is.null(keep) || !NROW(keep)) 0L else length(unique(keep$model_name)),
      n_species = if (is.null(keep) || !NROW(keep)) 0L else length(unique(keep$species)),
      n_hits    = if (is.null(h) || !NROW(h)) 0L else NROW(h),
      n_keep    = if (is.null(keep) || !NROW(keep)) 0L else NROW(keep)
    )
    invisible(NULL)
  }

  ## ---- 工具状态 --------------------------------------------------------------
  .refresh_tools <- function() {
    hm$tools <- hm_tools_status(need_mafft = identical(input$hm_submode %||% "hmm", "family"))
    hm$tools
  }

  output$hm_tools_box <- shiny::renderUI({
    t <- hm$tools %||% .refresh_tools()
    if (isTRUE(t$ok))
      return(shiny::div(class = "syri-note syri-note-ok",
        sprintf("HMMER %s%s", t$hmmer_version %||% "",
                if (nzchar(t$mafft_version %||% "")) sprintf(" · MAFFT %s", t$mafft_version) else "")))
    shiny::div(class = "syri-note syri-note-warn",
      shiny::strong("外部工具未就绪："),
      shiny::tags$span(t$error %||% "未知原因"),
      shiny::tags$br(),
      shiny::tags$span("HMMER 与 MAFFT 随本项目分发，位于 tools/windows/ 下；",
                       "缺失时请联系管理员或查看 docs/stageD_tool_checks.md。"))
  })

  shiny::observeEvent(input$hm_submode, {
    ## 换方式后旧的检查结果与结果表都不再适用；**不动** input 里已选的文件
    hm$check <- NULL
    hm$results <- NULL
    hm$report <- NULL
    if (identical(hm$state, "idle")) .refresh_tools()
  }, ignoreInit = TRUE)

  shiny::observeEvent(TRUE, { .refresh_tools() }, once = TRUE)

  ## ---- 物种名：默认取文件名，可改 -------------------------------------------------
  shiny::observeEvent(input$hm_proteomes, {
    f <- input$hm_proteomes
    if (is.null(f) || !nrow(f)) {
      hm$files <- NULL; hm$species <- character(0); hm$check <- NULL
      return()
    }
    hm$files <- f
    hm$species <- vapply(seq_len(nrow(f)), function(i) og_species_from_filename(f$name[i]),
                         character(1))
    hm$check <- NULL
    hm$results <- NULL; hm$report <- NULL
  })

  output$hm_species_inputs <- shiny::renderUI({
    f <- hm$files
    if (is.null(f) || !nrow(f)) return(NULL)
    rows <- lapply(seq_len(nrow(f)), function(i) {
      shiny::div(class = "og-sp-row",
        shiny::tags$span(class = "og-sp-file",
                         title = f$name[i],
                         sprintf("sp%02d · %s", i, f$name[i])),
        shiny::textInput(paste0("hm_sp_", i), NULL,
                         value = hm$species[i] %||% "", width = "100%"))
    })
    shiny::tagList(
      shiny::div(class = "og-sp-head",
                 shiny::tags$span("文件（独立 ID）"),
                 shiny::tags$span("物种名（可改）")),
      rows)
  })

  .read_species <- function() {
    f <- hm$files
    if (is.null(f) || !nrow(f)) return(character(0))
    vapply(seq_len(nrow(f)), function(i) {
      v <- input[[paste0("hm_sp_", i)]]
      if (is.null(v)) hm$species[i] else trimws(v)
    }, character(1))
  }

  ## ---- 参数 ------------------------------------------------------------------
  .params <- function() {
    bit <- if (isTRUE(input$hm_use_bit)) (input$hm_bit_score %||% NULL) else NULL
    if (!is.null(bit) && (length(bit) != 1L || is.na(bit))) bit <- NULL
    hf_normalize_params(list(
      full_evalue      = input$hm_full_evalue %||% 1e-5,
      dom_evalue       = input$hm_dom_evalue %||% 1e-5,
      min_hmm_coverage = input$hm_min_cov %||% 0.70,
      min_bit_score    = bit,
      cpu              = input$hm_cpu %||% 2L
    ))
  }

  ## ---- 输入校验 --------------------------------------------------------------
  .do_check <- function() {
    mode <- input$hm_submode %||% "hmm"
    np <- .params()
    if (!isTRUE(np$ok)) {
      hm$check <- list(ok = FALSE, errors = np$errors, warnings = character(0),
                       items = NULL, totals = NULL, submode = mode, n_models = 0L)
      return(hm$check)
    }
    prot <- hm$files
    prot_paths <- if (is.null(prot)) character(0) else as.character(prot$datapath)
    prot_names <- if (is.null(prot)) character(0) else as.character(prot$name)
    models <- input$hm_models
    model_paths <- if (identical(mode, "hmm") && !is.null(models) && nrow(models))
      as.character(models$datapath) else character(0)
    model_names <- if (length(model_paths)) as.character(models$name) else character(0)
    ref <- input$hm_ref
    ref_path <- if (identical(mode, "family") && !is.null(ref) && nrow(ref))
      as.character(ref$datapath[1]) else NULL
    ref_name <- if (!is.null(ref_path)) as.character(ref$name[1]) else NULL

    hm$check <- hm_validate_inputs(
      mode = mode, hmm_paths = model_paths, hmm_names = model_names,
      ref_path = ref_path, ref_name = ref_name,
      proteome_paths = prot_paths, species = .read_species(),
      orig_names = prot_names, params = np$params)
    ## 记住这份检查结果属于哪种方式：切换子模式后必须重新检查，不能复用
    hm$check$submode <- mode
    hm$check$n_models <- length(model_paths)
    hm$check
  }

  shiny::observeEvent(input$hm_check, { .do_check() })

  output$hm_validate_box <- shiny::renderUI({
    ck <- hm$check
    if (is.null(ck)) return(NULL)
    if (length(ck$errors))
      return(shiny::div(class = "syri-note syri-note-err",
        shiny::strong("输入有问题，已阻止提交："),
        shiny::tags$ul(lapply(ck$errors, shiny::tags$li))))
    n_sp <- ck$totals$n_files %||% 0L
    n_model <- if (identical(input$hm_submode %||% "hmm", "hmm"))
      length(input$hm_models$name %||% character(0)) else 1L
    shiny::div(class = "syri-note syri-note-ok",
      sprintf("输入检查通过：%d 个物种，共 %d 条序列；%s。",
              n_sp, ck$totals$n_seq %||% 0L,
              if (identical(input$hm_submode %||% "hmm", "hmm"))
                sprintf("%d 个 HMM 模型", n_model) else "1 个参考家族"),
      if (length(ck$warnings))
        shiny::tags$ul(lapply(ck$warnings, shiny::tags$li)))
  })

  ## ---- 提交 ------------------------------------------------------------------
  shiny::observeEvent(input$hm_start, {
    if (hm$state %in% c("running", "cancelling")) return()
    mode <- input$hm_submode %||% "hmm"

    t <- .refresh_tools()
    if (!isTRUE(t$ok)) {
      hm$state <- "failed"
      hm$error <- paste0("外部工具未就绪：", t$error)
      return()
    }

    ck <- hm$check
    if (is.null(ck) || !identical(ck$submode %||% mode, mode)) ck <- .do_check()
    if (!isTRUE(ck$ok)) {
      hm$state <- "failed"; hm$error <- "输入未通过检查，请先修正"
      return()
    }

    np <- .params()
    if (!isTRUE(np$ok)) {
      hm$state <- "failed"; hm$error <- paste(np$errors, collapse = "；")
      return()
    }

    prot <- hm$files
    models <- input$hm_models
    ref <- input$hm_ref

    job <- hm_new_job(session$token)
    r <- hm_submit(
      session_token = session$token, mode = mode,
      hmm_paths = if (identical(mode, "hmm")) as.character(models$datapath) else character(0),
      hmm_names = if (identical(mode, "hmm")) as.character(models$name) else NULL,
      ref_path = if (identical(mode, "family")) as.character(ref$datapath[1]) else NULL,
      ref_name = if (identical(mode, "family")) as.character(ref$name[1]) else NULL,
      proteome_paths = as.character(prot$datapath),
      species = .read_species(),
      proteome_names = as.character(prot$name),
      params = np$params, app_dir = getwd(), job = job)

    if (!isTRUE(r$ok)) {
      hm$state <- "failed"
      hm$error <- paste0("启动后台任务失败：", r$error %||% "")
      return()
    }

    ## 新任务：旧结果全部作废（不删目录，用户可能还想下载上一次的）
    hm$results <- NULL; hm$report <- NULL; hm$seq_index <- NULL
    hm$job_id <- r$job_id; hm$job_dir <- r$job_dir; hm$task_id <- r$task_id
    hm$state <- "running"; hm$phase <- "已提交"; hm$step <- ""
    hm$run_mode <- mode
    hm$progress <- 0; hm$message <- "后台进程已启动"; hm$error <- ""
    hm$started <- Sys.time(); hm$cancel_at <- NULL; hm$log_checked <- NULL
    hm$finished_at <- NULL
    shiny::showNotification("HMMER 分析已提交，进度见左侧状态。", type = "message",
                            duration = 5)
  })

  ## ---- 轮询 ------------------------------------------------------------------
  shiny::observe({
    if (!hm$state %in% c("running", "cancelling")) return()
    shiny::invalidateLater(.HM_CFG$poll_ms, session)
    if (is.null(hm$job_dir)) return()

    p <- hm_poll(hm$job_dir)
    if (!isTRUE(p$ok)) {
      el <- as.numeric(difftime(Sys.time(), hm$started %||% Sys.time(), units = "secs"))
      if (el > .HM_CFG$startup_grace_s) {
        hm$state <- "failed"
        hm$error <- sprintf("后台进程 %.0f 秒内没有写出状态（可能启动失败）。日志末尾：\n%s",
                            el, hm_log_tail(hm$job_dir, 15))
      }
      return()
    }

    hm$phase <- p$phase %||% hm$phase
    hm$step <- p$step %||% hm$step
    hm$progress <- max(hm$progress, p$progress %||% 0)
    hm$message <- p$message %||% ""

    ## 取消超时：worker 没在宽限期内退出就杀整棵进程树（不留后台残留）
    if (identical(hm$state, "cancelling") && !is.null(hm$cancel_at)) {
      el <- as.numeric(difftime(Sys.time(), hm$cancel_at, units = "secs"))
      if (el > .HM_CFG$cancel_grace_s) {
        hm_force_kill(hm$job_dir)
        hm$state <- "cancelled"
        hm$phase <- "已取消"
        hm$message <- "已强制终止后台进程"
        hm$error <- ""
        return()
      }
    }

    if (p$state %in% c("done", "failed", "cancelled")) {
      rep <- hm_report(hm$job_dir)
      hm$report <- rep
      hm$finished_at <- Sys.time()
      if (identical(p$state, "done")) {
        inner <- rep$report
        hm$results <- hm_read_results(inner$results_dir %||% "")
        hm$seq_index <- hm_sequence_index(inner$results_dir %||% "")
        hm$state <- "done"; hm$progress <- 1; hm$phase <- "完成"
        hm$error <- ""
        ## ② 数据页要用最近一次成功的结果，这里把指针与摘要挂到共享 rv 上
        .publish_last(inner$results_dir %||% "")
        cnt <- inner$counts %||% list()
        if (as.integer(cnt$sequence_hits %||% 0L) == 0L)
          hm$message <- "分析完成：所有物种均无命中（这是正常结果，不是失败）"
        else
          hm$message <- sprintf("分析完成：%d 条序列级命中",
                                as.integer(cnt$sequence_hits))
      } else if (identical(p$state, "cancelled")) {
        hm$state <- "cancelled"; hm$phase <- "已取消"; hm$error <- ""
        hm$message <- if (isTRUE(rep$report$process_killed))
          "已取消（后台 HMMER 进程已终止）" else "已取消"
      } else {
        hm$state <- "failed"; hm$phase <- "失败"
        hm$error <- rep$error %||% p$message %||% "未知错误"
        hm$message <- ""
      }
    }
  })

  ## ---- 取消 ------------------------------------------------------------------
  shiny::observeEvent(input$hm_cancel, {
    if (!identical(hm$state, "running")) return()
    if (is.null(hm$job_dir)) return()
    hm_cancel(hm$job_dir)
    hm$state <- "cancelling"
    hm$cancel_at <- Sys.time()
    hm$phase <- "正在取消"
    hm$message <- "已请求取消：正在终止 HMMER / MAFFT 进程…"
  })

  ## ---- 状态展示 --------------------------------------------------------------
  output$hm_status <- shiny::renderUI({
    if (identical(hm$state, "idle")) {
      return(shiny::div(class = "syri-note syri-note-info",
        "尚未提交 HMMER 分析。左栏填好输入与参数后点「开始分析」。"))
    }
    label <- switch(hm$state,
      running = "分析中", cancelling = "正在取消", done = "已完成",
      failed = "失败", cancelled = "已取消", hm$state)
    cls <- switch(hm$state,
      done = "syri-note-ok", failed = "syri-note-err",
      cancelled = "syri-note-warn", cancelling = "syri-note-warn",
      "syri-note-info")

    mode <- hm$run_mode %||% input$hm_submode %||% "hmm"
    tb <- hm_steps(mode)
    cur <- match(hm$step %||% "", tb$key)
    done_all <- identical(hm$state, "done")

    steps_ui <- lapply(seq_len(nrow(tb)), function(i) {
      st <- if (done_all || (!is.na(cur) && i < cur)) "done"
            else if (!is.na(cur) && i == cur) "active" else "todo"
      shiny::tags$div(class = paste("hm-step", st),
        shiny::tags$span(class = "hm-step-dot"),
        shiny::tags$span(sprintf("%d. %s", i, tb$label[i])))
    })

    shiny::tagList(
      shiny::div(class = paste("syri-note", cls),
        shiny::strong(sprintf("%s · %s", label, hm$phase %||% "")),
        if (nzchar(hm$message %||% "")) shiny::tags$br(),
        if (nzchar(hm$message %||% "")) shiny::tags$span(hm$message),
        if (nzchar(hm$error %||% "")) shiny::tags$br(),
        if (nzchar(hm$error %||% "")) shiny::tags$span(hm$error)),
      shiny::div(class = "og-progress",
        shiny::div(class = "og-progress-bar",
                   style = sprintf("width:%.0f%%", 100 * (hm$progress %||% 0)))),
      shiny::div(class = "hm-steps", steps_ui),
      if (!is.null(hm$task_id))
        shiny::tags$div(class = "og-jobid", sprintf("任务号 %s", hm$task_id))
    )
  })

  output$hm_action_box <- shiny::renderUI({
    if (identical(hm$state, "running")) {
      return(shiny::actionButton("hm_cancel", "取消分析",
        class = "btn-sm btn-outline-danger", icon = shiny::icon("xmark")))
    }
    if (identical(hm$state, "cancelling"))
      return(shiny::div(class = "pg-hint", "正在终止进程…"))
    if (hm$state %in% c("done", "failed", "cancelled") && !is.null(hm$job_dir))
      return(shiny::div(class = "pg-hint",
        "历史任务目录保留在临时目录中，会话结束后由系统清理。"))
    NULL
  })

  ## ---- 日志 / 报告 ------------------------------------------------------------
  output$hm_log <- shiny::renderText({
    if (is.null(hm$job_dir)) return("提交任务后这里显示后台进程日志。")
    if (hm$state %in% c("running", "cancelling")) shiny::invalidateLater(1500, session)
    hm_log_tail(hm$job_dir, 200)
  })

  output$hm_run_report <- shiny::renderText({
    rep <- hm$report
    if (is.null(rep)) return("任务完成后这里显示运行报告。")
    inner <- rep$report
    if (is.null(inner)) return(rep$error %||% "（没有报告）")
    cnt <- inner$counts %||% list()
    stg <- inner$stages %||% list()
    stg_lab <- if (length(stg))
      paste(sprintf("  · %-22s %s", names(stg),
                    vapply(stg, function(s) if (isTRUE(s$ok)) "OK" else
                      paste0("FAILED ", s$error %||% ""), "")), collapse = "\n") else "  (无)"
    paste(c(
      sprintf("任务号：%s", inner$task_id %||% hm$task_id %||% ""),
      sprintf("模式：%s", if (identical(inner$mode, "family"))
        "参考蛋白 → MAFFT → hmmbuild → hmmsearch" else "已有 HMM 模型 → hmmsearch"),
      sprintf("物种：%d 个（%s）", length(inner$species %||% list()),
              paste(unlist(inner$species %||% list()), collapse = ", ")),
      sprintf("耗时：%.1f 秒", as.numeric(inner$elapsed_sec %||% NA_real_)),
      "",
      "计数：",
      sprintf("  序列级命中    %s", as.integer(cnt$sequence_hits %||% 0L)),
      sprintf("  domain 命中   %s", as.integer(cnt$domain_hits %||% 0L)),
      sprintf("  High-confidence %s", as.integer(cnt$high_confidence %||% 0L)),
      sprintf("  Partial-domain  %s", as.integer(cnt$partial_domain %||% 0L)),
      sprintf("  Low-confidence  %s", as.integer(cnt$low_confidence %||% 0L)),
      "",
      "阶段：",
      stg_lab,
      "",
      if (length(inner$warnings %||% list()))
        c("提示：", paste0("  · ", unlist(inner$warnings))) else "无提示。",
      "",
      sprintf("结果目录：%s", inner$results_dir %||% ""),
      sprintf("取消：%s%s", if (isTRUE(inner$cancelled)) "是" else "否",
              if (isTRUE(inner$process_killed)) "（进程已终止）" else "")
    ), collapse = "\n")
  })

  ## ---- 结果：摘要 -------------------------------------------------------------
  .hits <- function() {
    r <- hm$results
    if (is.null(r) || !isTRUE(r$ok)) return(NULL)
    r$all_hits
  }

  output$hm_result_summary <- shiny::renderUI({
    if (identical(hm$state, "idle") || is.null(hm$job_dir))
      return(shiny::div(class = "syri-note syri-note-info",
        "HMMER 分析完成后，结果摘要、分布图、命中明细与下载入口会显示在这里。"))
    if (!identical(hm$state, "done")) {
      if (identical(hm$state, "failed"))
        return(shiny::div(class = "syri-note syri-note-err",
          "本次任务失败，没有可展示的结果。", shiny::tags$br(),
          shiny::tags$span(hm$error %||% "")))
      if (identical(hm$state, "cancelled"))
        return(shiny::div(class = "syri-note syri-note-warn",
          "任务已取消，没有结果。取消后不会继续写入任何内容。"))
      return(NULL)
    }
    r <- hm$results
    inner <- hm$report$report %||% list()
    cnt <- inner$counts %||% list()
    hits <- .hits()
    n <- if (is.null(hits)) 0L else nrow(hits)
    sp <- if (is.null(hits) || !n) character(0) else unique(hits$species)
    mdl <- if (is.null(hits) || !n) character(0) else unique(hits$model_name)

    box_cls <- if (n == 0L) "syri-note syri-note-warn" else "syri-note syri-note-ok"
    head <- if (n == 0L)
      "分析完成：所有物种都没有命中（正常结果，不是失败）。"
    else sprintf("分析完成：%d 条序列级命中，覆盖 %d 个物种、%d 个 HMM 模型。",
                 n, length(sp), length(mdl))

    shiny::div(class = box_cls,
      shiny::strong(head),
      shiny::tags$div(style = "margin-top:6px; font-size:13px;",
        sprintf("任务号 %s · %s · 耗时 %.1f 秒 · 参数：Full E ≤ %s，Domain E ≤ %s，HMM Coverage ≥ %s%s",
                inner$task_id %||% hm$task_id %||% "",
                if (identical(inner$mode, "family")) "参考蛋白建模型" else "已有 HMM",
                as.numeric(inner$elapsed_sec %||% NA_real_),
                format(as.numeric(inner$params$full_evalue %||% 1e-5), scientific = TRUE),
                format(as.numeric(inner$params$dom_evalue %||% 1e-5), scientific = TRUE),
                sprintf("%.2f", as.numeric(inner$params$min_hmm_coverage %||% 0.7)),
                if (!is.null(inner$params$min_bit_score) &&
                    !is.na(inner$params$min_bit_score))
                  sprintf("，Bit Score ≥ %s", inner$params$min_bit_score) else "")),
      shiny::tags$div(style = "margin-top:4px; font-size:13px;",
        sprintf("High-confidence %d · Partial-domain %d · Low-confidence %d · Domain 行 %d",
                as.integer(cnt$high_confidence %||% 0L),
                as.integer(cnt$partial_domain %||% 0L),
                as.integer(cnt$low_confidence %||% 0L),
                as.integer(cnt$domain_hits %||% 0L))),
      shiny::tags$div(class = "pg-hint", style = "margin-top:6px;",
        "想拿这次结果做 ③–⑧ 的分析：去 ②数据 页点「载入 HMMER 结果」（按模型 × 物种计数；low_confidence 默认不计入）。"))
  })

  ## ---- 结果：每物种计数 -------------------------------------------------------
  output$hm_tbl_counts <- DT::renderDT({
    hits <- .hits()
    if (is.null(hits) || !nrow(hits)) {
      d <- .hm_note_df("暂无命中（或尚未完成分析）")
      return(DT::datatable(d, rownames = FALSE,
                           options = list(dom = "t", ordering = FALSE)))
    }
    key <- paste(hits$species, hits$model_name, sep = "\r")
    lv <- unique(key)
    rows <- lapply(lv, function(k) {
      d <- hits[key == k, , drop = FALSE]
      data.frame(
        `物种` = d$species[1], `HMM 模型` = d$model_name[1],
        `候选数` = nrow(d),
        `High-confidence` = sum(d$evidence_level == "high_confidence"),
        `Partial-domain` = sum(d$evidence_level == "partial_domain"),
        `Low-confidence` = sum(d$evidence_level == "low_confidence"),
        `Domain 数` = suppressWarnings(sum(as.numeric(d$n_domains), na.rm = TRUE)),
        `最高 Bit Score` = suppressWarnings(max(as.numeric(d$full_score), na.rm = TRUE)),
        stringsAsFactors = FALSE, check.names = FALSE)
    })
    dd <- do.call(rbind, rows)
    DT::datatable(dd, rownames = FALSE,
      options = list(dom = "tip", pageLength = 15, scrollX = TRUE, order = list(list(2, "desc"))))
  })

  ## ---- 结果：序列级表 ---------------------------------------------------------
  .hit_table <- shiny::reactive({
    hits <- .hits()
    if (is.null(hits) || !nrow(hits)) return(NULL)
    keep <- c("species", "protein_id", "model_name", "model_length", "protein_length",
              "full_evalue", "full_score", "n_domains", "hmm_coverage",
              "protein_coverage", "evidence_level", "description")
    keep <- keep[keep %in% names(hits)]
    d <- hits[, keep, drop = FALSE]
    names(d) <- c(species = "物种", protein_id = "Protein_ID", model_name = "HMM 模型",
                  model_length = "模型长度", protein_length = "蛋白长度",
                  full_evalue = "Full E-value", full_score = "Bit Score",
                  n_domains = "Domain 数", hmm_coverage = "HMM Coverage",
                  protein_coverage = "蛋白 Coverage", evidence_level = "分级",
                  description = "描述")[keep]
    d$`HMM Coverage` <- round(suppressWarnings(as.numeric(d$`HMM Coverage`)), 4)
    d$`蛋白 Coverage` <- round(suppressWarnings(as.numeric(d$`蛋白 Coverage`)), 4)
    d$`Bit Score` <- round(suppressWarnings(as.numeric(d$`Bit Score`)), 2)
    d
  })

  output$hm_tbl_hits <- DT::renderDT({
    d <- .hit_table()
    if (is.null(d))
      return(DT::datatable(.hm_note_df("暂无序列级命中"),
        rownames = FALSE, options = list(dom = "t", ordering = FALSE)))
    DT::datatable(d, rownames = FALSE, filter = "top", selection = "single",
      options = list(pageLength = 15, scrollX = TRUE, autoWidth = TRUE,
                     search = list(regex = TRUE, caseInsensitive = TRUE),
                     columnDefs = list(list(className = "dt-left", targets = "_all"))))
  })

  ## ---- 结果：蛋白详情 ---------------------------------------------------------
  output$hm_protein_detail <- shiny::renderUI({
    d <- .hit_table()
    if (is.null(d)) return(NULL)
    sel <- input$hm_tbl_hits_rows_selected
    if (is.null(sel) || !length(sel) || sel > nrow(d))
      return(shiny::div(class = "pg-hint",
        "上表选中一行即可查看该蛋白的命中模型、Domain 位置、E-value、Bit Score 与 Coverage。"))
    row <- d[sel[1], , drop = FALSE]
    sp <- row$`物种`; pid <- row$`Protein_ID`; mdl <- row$`HMM 模型`
    dom <- hm$results$domains
    dd <- if (is.null(dom) || !nrow(dom)) NULL else
      dom[dom$species == sp & dom$protein_id == pid & dom$model_name == mdl, , drop = FALSE]
    seq <- hm$seq_index[[paste0(sp, "|", pid)]]

    dom_ui <- if (is.null(dd) || !nrow(dd)) {
      shiny::div(class = "pg-hint", "该蛋白没有可展示的 domain 行。")
    } else {
      shiny::tags$table(class = "hm-detail-tbl",
        shiny::tags$thead(shiny::tags$tr(
          lapply(c("Domain", "HMM 起-止", "蛋白起-止", "i-Evalue", "Bit Score",
                   "HMM Coverage", "蛋白 Coverage"), shiny::tags$th))),
        shiny::tags$tbody(lapply(seq_len(nrow(dd)), function(i) {
          shiny::tags$tr(
            shiny::tags$td(sprintf("%s/%s", dd$domain_index[i], dd$domain_of[i])),
            shiny::tags$td(sprintf("%s-%s", dd$hmm_start[i], dd$hmm_end[i])),
            shiny::tags$td(sprintf("%s-%s", dd$ali_start[i], dd$ali_end[i])),
            shiny::tags$td(format(as.numeric(dd$dom_i_evalue[i]), scientific = TRUE)),
            shiny::tags$td(round(as.numeric(dd$dom_score[i]), 2)),
            shiny::tags$td(round(as.numeric(dd$hmm_coverage[i]), 4)),
            shiny::tags$td(round(as.numeric(dd$protein_coverage[i]), 4)))
        })))
    }

    bslib::card(fill = FALSE, class = "hm-detail",
      bslib::card_header(.card_head(sprintf("蛋白详情 · %s", pid), "dna")),
      shiny::div(class = "hm-detail-body",
        shiny::tags$div(class = "hm-kv",
          shiny::tags$span("物种"), shiny::tags$b(sp),
          shiny::tags$span("模型"), shiny::tags$b(mdl),
          shiny::tags$span("分级"), shiny::tags$b(row$`分级`),
          shiny::tags$span("Full E-value"),
          shiny::tags$b(format(as.numeric(row$`Full E-value`), scientific = TRUE)),
          shiny::tags$span("Bit Score"), shiny::tags$b(row$`Bit Score`),
          shiny::tags$span("HMM Coverage"), shiny::tags$b(row$`HMM Coverage`),
          shiny::tags$span("蛋白长度"), shiny::tags$b(row$`蛋白长度`)),
        dom_ui,
        if (!is.null(seq) && nzchar(seq))
          shiny::tags$pre(class = "hm-seq", paste(strsplit(seq, "")[[1]], collapse = ""))
        else shiny::div(class = "pg-hint", "序列未包含在结果目录中（只导出被报告的蛋白）。")))
  })

  ## ---- 结果：Domain 表 --------------------------------------------------------
  output$hm_tbl_dom <- DT::renderDT({
    dom <- hm$results$domains
    if (is.null(dom) || !nrow(dom)) {
      return(DT::datatable(.hm_note_df("暂无 domain 命中"),
        rownames = FALSE, options = list(dom = "t", ordering = FALSE)))
    }
    keep <- c("species", "protein_id", "model_name", "domain_index", "domain_of",
              "hmm_start", "hmm_end", "ali_start", "ali_end",
              "dom_i_evalue", "dom_score", "hmm_coverage", "protein_coverage")
    keep <- keep[keep %in% names(dom)]
    d <- dom[, keep, drop = FALSE]
    names(d) <- c(species = "物种", protein_id = "Protein_ID", model_name = "HMM 模型",
                  domain_index = "Domain", domain_of = "Domain 总数",
                  hmm_start = "HMM 起", hmm_end = "HMM 止",
                  ali_start = "蛋白起", ali_end = "蛋白止",
                  dom_i_evalue = "i-Evalue", dom_score = "Domain Bit Score",
                  hmm_coverage = "HMM Coverage",
                  protein_coverage = "蛋白 Coverage")[keep]
    d$`HMM Coverage` <- round(suppressWarnings(as.numeric(d$`HMM Coverage`)), 4)
    d$`蛋白 Coverage` <- round(suppressWarnings(as.numeric(d$`蛋白 Coverage`)), 4)
    DT::datatable(d, rownames = FALSE, filter = "top", selection = "none",
      options = list(pageLength = 15, scrollX = TRUE))
  })

  ## ---- 结果：分布图 -----------------------------------------------------------
  .hist_plot <- function(df, col, xlab, fill) {
    if (is.null(df) || !nrow(df) || !col %in% names(df))
      return(ggplot2::ggplot() +
               ggplot2::annotate("text", x = 0, y = 0, label = "无命中", size = 4,
                                 colour = "#6B7A8F") +
               ggplot2::theme_void())
    v <- suppressWarnings(as.numeric(df[[col]]))
    v <- v[is.finite(v)]
    if (!length(v))
      return(ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0,
                                                   label = "无有效数值", size = 4,
                                                   colour = "#6B7A8F") +
               ggplot2::theme_void())
    ggplot2::ggplot(data.frame(v = v), ggplot2::aes(x = v)) +
      ggplot2::geom_histogram(bins = 24, fill = fill, colour = "white", linewidth = 0.2) +
      ggplot2::labs(x = xlab, y = "蛋白数") +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                     plot.margin = ggplot2::margin(4, 8, 4, 4))
  }

  output$hm_plot_cov <- shiny::renderPlot({
    .hist_plot(.hits(), "hmm_coverage", "HMM Coverage（命中覆盖模型的比例）", "#2471A3")
  })
  output$hm_plot_bit <- shiny::renderPlot({
    .hist_plot(.hits(), "full_score", "Full sequence Bit Score", "#2E8B57")
  })

  ## ---- 结果：下载 -------------------------------------------------------------
  .results_dir <- function() {
    r <- hm$report
    if (is.null(r) || is.null(r$report)) return("")
    as.character(r$report$results_dir %||% "")
  }

  .file_dl <- function(id, fname, label, cls = "btn-sm btn-outline-primary") {
    ## 文件名只能用 basename：fname 可能是 models/family.hmm 这样的子目录路径，
    ## 直接拼进 downloadHandler 的 filename 会让浏览器/服务端去写一个不存在的
    ## 子目录（阶段 G 点「构建的 HMM」下载时实测报 cannot open file .../models/...）。
    out_name <- basename(fname)
    output[[id]] <- shiny::downloadHandler(
      filename = function() sprintf("%s_%s", hm$task_id %||% "hmmer", out_name),
      content = function(file) {
        rd <- .results_dir()
        ## 同一份结果可能落在 results/ 根下、results/raw_hmmer/（工具原始输出）
        ## 或 results/models/（模型与比对中间产物）。曾经只查根目录，导致模式 B
        ## 的「MAFFT 比对」「Stockholm」两个下载按钮恒定输出「文件不存在」占位
        ## 文本（阶段 G 实测 77 字节）。这里按顺序找，找到第一个存在的就发。
        cand <- if (nzchar(rd))
          c(file.path(rd, fname),
            file.path(rd, "raw_hmmer", out_name),
            file.path(rd, "models", out_name)) else character(0)
        hit <- cand[file.exists(cand)]
        if (length(hit)) file.copy(hit[1], file, overwrite = TRUE)
        else writeLines(sprintf("（%s 不存在：本次任务可能没有产出该文件）", fname),
                        file, useBytes = TRUE)
      },
      contentType = if (grepl("\\.faa$", fname)) "text/plain"
                    else if (grepl("\\.txt$", fname)) "text/plain"
                    else if (grepl("\\.hmm$", fname)) "text/plain"
                    else "text/csv")
  }
  .file_dl("hm_dl_all",      "all_hits.csv")
  .file_dl("hm_dl_high",     "high_confidence.csv")
  .file_dl("hm_dl_partial",  "partial_domain.csv")
  .file_dl("hm_dl_low",      "low_confidence.csv")
  .file_dl("hm_dl_summary",  "family_summary.csv")
  .file_dl("hm_dl_dom",      "domain_hits.csv")
  .file_dl("hm_dl_faa",      "identified_sequences.faa")
  .file_dl("hm_dl_faa_all",  "all_protein_sequences.faa")
  .file_dl("hm_dl_methods",  "METHODS.txt")
  .file_dl("hm_dl_report",   "run_report.txt")
  .file_dl("hm_dl_mafft",    "reference.aln.faa")
  .file_dl("hm_dl_sto",      "reference.sto")
  .file_dl("hm_dl_hmm",      "models/family.hmm")

  ## 表格当前视图另存 CSV（列名与界面一致，便于直接对照）
  output$hm_dl_tbl_hits <- shiny::downloadHandler(
    filename = function() sprintf("%s_hits_view.csv", hm$task_id %||% "hmmer"),
    content = function(file) {
      d <- .hit_table()
      if (is.null(d)) d <- data.frame()
      utils::write.csv(d, file, row.names = FALSE, fileEncoding = "UTF-8")
    })

  output$hm_dl_zip <- shiny::downloadHandler(
    filename = function() sprintf("%s_hmmer_results.zip", hm$task_id %||% "hmmer"),
    content = function(file) {
      rd <- .results_dir()
      z <- hm_zip_task(rd, file, task_id = hm$task_id)
      if (!isTRUE(z$ok))
        writeLines(c("ZIP 打包失败：", z$error %||% ""), file, useBytes = TRUE)
    },
    contentType = "application/zip"
  )

  output$hm_result_downloads <- shiny::renderUI({
    if (!identical(hm$state, "done")) return(NULL)
    inner <- hm$report$report %||% list()
    is_b <- identical(inner$mode, "family")
    shiny::div(class = "hm-dl",
      shiny::div(class = "pg-btn-row",
        shiny::downloadButton("hm_dl_zip", "下载完整结果 ZIP",
          class = "btn-sm btn-success", icon = shiny::icon("file-zipper")),
        shiny::downloadButton("hm_dl_all", "all_hits.csv",
          class = "btn-sm btn-outline-primary"),
        shiny::downloadButton("hm_dl_high", "high_confidence.csv",
          class = "btn-sm btn-outline-primary"),
        shiny::downloadButton("hm_dl_partial", "partial_domain.csv",
          class = "btn-sm btn-outline-primary"),
        shiny::downloadButton("hm_dl_low", "low_confidence.csv",
          class = "btn-sm btn-outline-primary"),
        shiny::downloadButton("hm_dl_summary", "family_summary.csv",
          class = "btn-sm btn-outline-primary"),
        shiny::downloadButton("hm_dl_dom", "domain_hits.csv",
          class = "btn-sm btn-outline-primary"),
        shiny::downloadButton("hm_dl_faa", "identified_sequences.faa",
          class = "btn-sm btn-outline-primary"),
        shiny::downloadButton("hm_dl_faa_all", "all_protein_sequences.faa",
          class = "btn-sm btn-outline-secondary"),
        shiny::downloadButton("hm_dl_methods", "METHODS.txt",
          class = "btn-sm btn-outline-secondary"),
        shiny::downloadButton("hm_dl_report", "run_report.txt",
          class = "btn-sm btn-outline-secondary"),
        shiny::downloadButton("hm_dl_tbl_hits", "当前表格视图 CSV",
          class = "btn-sm btn-outline-secondary"),
        if (is_b) shiny::downloadButton("hm_dl_mafft", "MAFFT 比对 (reference.aln.faa)",
          class = "btn-sm btn-outline-secondary"),
        if (is_b) shiny::downloadButton("hm_dl_sto", "Stockholm (reference.sto)",
          class = "btn-sm btn-outline-secondary"),
        if (is_b) shiny::downloadButton("hm_dl_hmm", "构建的 HMM (family.hmm)",
          class = "btn-sm btn-outline-secondary")),
      shiny::div(class = "pg-hint",
        "所有下载都直接取自本次任务的 results 目录，不重新计算、不补造内容。"))
  })

  output$hm_methods <- shiny::renderText({
    r <- hm$results
    if (is.null(r) || !isTRUE(r$ok)) return("分析完成后这里显示 METHODS.txt 全文。")
    if (!nzchar(r$methods %||% "")) return("（本次任务没有产出 METHODS.txt）")
    r$methods
  })

  ## ---- 会话结束 --------------------------------------------------------------
  ## 浏览器关掉/刷新后，本会话的轮询 observe 随之销毁，但后台 worker 还在跑。
  ## 这时要走阶段 E 的进程级取消，否则会留下孤儿进程；已经在终态的任务则把
  ## 进程控制目录删掉（输入副本、status/report 都在里面，结果目录不受影响）。
  ## 注意不在这里同步等 worker 退出：Shiny 是单线程，阻塞会拖住别的会话，
  ## 所以运行中的任务只写取消标记，目录留给系统临时目录回收。
  session$onSessionEnded(function() {
    jd <- tryCatch(shiny::isolate(hm$job_dir), error = function(e) NULL)
    if (is.null(jd) || !length(jd) || !nzchar(jd) || !dir.exists(jd))
      return(invisible(NULL))
    st <- tryCatch(shiny::isolate(hm$state), error = function(e) "idle")
    if (identical(st, "running") || identical(st, "cancelling")) {
      try(hm_cancel(jd), silent = TRUE)
    } else {
      try(hm_cleanup_job(jd, retries = 3L, wait_ms = 100), silent = TRUE)
    }
    invisible(NULL)
  })
}
