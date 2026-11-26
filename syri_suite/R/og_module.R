## =============================================================================
##  og_module.R  --  泛基因组分析 · ① 同源推断
##
##  定位：把「上传 FASTA → 算出同源群 → 转成 GeneCount 表」这条路串起来，
##  算完之后把结果灌进 pg_server 的 rv，③–⑧ 页自动跟随，统计与绘图一行不改。
##
##  ---- 两个引擎 ----
##    local  : 本机 orthologr（DIAMOND2 双向最佳命中 + 连通分量），默认
##    remote : 远端 OrthoFinder（原方案，HTTP 客户端在 og_task.R）
##  用环境变量 OG_ENGINE 指定：auto（默认，本机可用就用本机）/ local / remote。
##  分发版没有那台服务器，所以装好 orthologr 后自动就是本机算，数据不出本机。
##
##  ---- 必须说清楚的差异（页面上照实写，不掩盖）----
##    OrthoFinder 用 MCL 对全对全相似度图聚类；orthologr 0.4.x 提供的是成对 RBH，
##    这里再用连通分量合并成组。同一份输入，两者给出的分组不会完全相同：
##    RBH 只保留「互为最佳命中」，结果通常更保守 —— 组更小、更碎、未分配基因更多。
##
##  ---- 与现有 7 页的关系 ----
##    · 不新增任何统计或绘图代码；
##    · 不改任何现有 input/output ID（只新增 og_cancel / og_install_diamond / og_recheck）；
##    · 转换结果走的是同一套 load_gene_count（OG 矩阵由 derive_og_matrix 派生），
##      与用户手工上传 GeneCount 表完全等价。
## =============================================================================

## ---- 引擎选择 ---------------------------------------------------------------

#' 当前用哪个引擎
#'
#' @return list(engine = "local"|"remote"|"none", local = og_local_status(), cfg, error)
og_engine_pick <- function(cfg = og_api_config()) {
  want <- tolower(Sys.getenv("OG_ENGINE", "auto"))
  local <- og_local_status()
  remote_ok <- isTRUE(cfg$ok) && isTRUE(cfg$enabled)

  if (identical(want, "local")) {
    return(list(engine = if (isTRUE(local$ok)) "local" else "none",
                local = local, cfg = cfg,
                error = if (isTRUE(local$ok)) "" else local$error))
  }
  if (identical(want, "remote")) {
    return(list(engine = if (remote_ok) "remote" else "none",
                local = local, cfg = cfg,
                error = if (remote_ok) "" else cfg$error))
  }
  ## auto：本机优先
  if (isTRUE(local$ok)) return(list(engine = "local", local = local, cfg = cfg, error = ""))
  if (remote_ok) return(list(engine = "remote", local = local, cfg = cfg, error = ""))
  list(engine = "none", local = local, cfg = cfg,
       error = if (nzchar(local$error)) local$error else cfg$error)
}

## ---- UI ---------------------------------------------------------------------

og_ui <- function() {
  bslib::nav_panel(
    "① 同源推断", value = "pg_online",

    bslib::card(
      fill = FALSE, class = "pg-side-card mb-3",
      bslib::card_header(.card_head("基因家族检索与鉴定", "diagram-project")),
      shiny::div(class = "pg-side-body",
        .pg_hint(
          "这一页回答「某个已知基因家族在各物种里有哪些成员」，两种独立做法：",
          "「参考基因家族检索」拿一个家族的蛋白序列去每个基因组里找同源基因（R×N）；",
          "「HMMER 基因家族鉴定」用 profile HMM 找家族成员。",
          "两者的结果都可以到 ②数据 页一键载入，变成 ③–⑧ 的分析输入 —— 但那份矩阵的行是",
          "「参考成员」或「profile 模型」，不是 OrthoFinder 的直系同源群。",
          "想把「所有物种的蛋白 FASTA」全对全算成 OG 矩阵，请到 ②数据 页的「从 FASTA 现算」。"),
        shiny::uiOutput("og_service_status")
      )
    ),

    .pg_grid(c(4, 8),
      ## ---- 左：提交区 ----
      .pg_side("提交计算", "play",
        ## 2026-11-07：「全对全同源群（N×N）」已移到 ②数据 页的「从 FASTA 现算」
        ## （它产出的是数据，不是家族成员检索结果）。这里只剩两种「找家族成员」的做法。
        ## 服务端仍认 all_vs_all 这个值（②数据 页用 pg_* 控件驱动同一条管线），
        ## 因此老会话 / 老脚本里 input$og_mode = "all_vs_all" 不会失效。
        shiny::radioButtons("og_mode", "分析模式",
          choices = c("参考基因家族检索（R×N）" = "family",
                      "HMMER 基因家族鉴定" = "hmmer"),
          selected = "family"),
        .pg_hint("「参考基因家族检索」用一个已知家族的蛋白序列去每个基因组里找同源基因，只给结果表和序列下载；",
                 "「HMMER 基因家族鉴定」用 profile HMM 找家族成员，结果同样只在本页展示与下载。",
                 "两者都不产出 OG 矩阵 —— 要算 OG 请到 ②数据 页。"),
        ## 三条路各自独立：HMMER 有自己的一套输入与状态，不与上面两个模式共用任何
        ## 控件或结果，也不会因为切换模式而丢掉已选文件（conditionalPanel 只隐藏、
        ## 不移除 DOM，input 值在会话内保留）。
        shiny::conditionalPanel(
          condition = "input.og_mode != 'hmmer'",

        shiny::conditionalPanel(
          condition = "input.og_mode == 'family'",
          shiny::fileInput("og_ref", "参考基因家族蛋白 FASTA（单选）",
            multiple = FALSE, width = "100%",
            accept = c(".fa", ".faa", ".fasta", ".fas", ".pep")),
          .pg_hint("只接受预测蛋白序列，核酸文件会被拦下。文件内每条序列是一个家族成员，header 第一个字段作为 ID。"),
          shiny::numericInput("og_min_identity", "附加过滤：最小 identity (%)（0 = 不启用）", 0,
            min = 0, max = 100, step = 1),
          shiny::numericInput("og_min_qcov", "附加过滤：最小 query HSP coverage (%)（0 = 不启用）", 0,
            min = 0, max = 100, step = 1),
          shiny::radioButtons("og_rbh_mode", "判定口径",
            choices = c("家族级（strict + family，推荐）" = "family",
                        "仅标准 RBH（strict）" = "strict"),
            selected = "family"),
          .pg_hint("正向比对只按 E ≤ 1e-5 收全部显著命中，不按参考蛋白取唯一最佳，因此一个参考成员可对应多个被鉴定基因；反向按候选基因取唯一最佳参考蛋白来判定归属。同一基因允许归入多个参考成员。"),
          .pg_hint("上面两项是可选附加过滤，留 0 表示不启用（默认）。家族级允许反向最佳命中落在家族内任一成员，避免旁系同源造成漏检；strict 只认互为最佳命中的同一成员，结果更保守。")
        ),

        shiny::fileInput("og_files", "各物种 FASTA（可多选）",
          multiple = TRUE, width = "100%",
          accept = c(".fa", ".faa", ".fasta", ".fas", ".pep")),
        .pg_hint("每个文件一个物种；文件名会作为默认物种名，可在下方修改。全对全模式至少 2 个，家族检索 1 个起。"),
        shiny::uiOutput("og_species_inputs"),
        shiny::numericInput("og_threads", "线程数", 2, min = 1, max = 8, step = 1),
        ## 「输入范围（单个基因家族 / 完整蛋白组）」只对全对全有意义，
        ## 随全对全一起搬到 ②数据 页（id 改成 pg_scope），这里不再出现。
        shiny::hr(),
        shiny::div(class = "pg-btn-row",
          shiny::actionButton("og_check", "检查输入",
            class = "btn-sm btn-outline-primary", icon = shiny::icon("clipboard-check")),
          shiny::actionButton("og_submit", "开始计算",
            class = "btn-sm btn-primary", icon = shiny::icon("play"))),
        shiny::uiOutput("og_validate_box"),
        shiny::hr(),
        shiny::uiOutput("og_job_status"),
        shiny::uiOutput("og_load_btn")
        ),
        shiny::conditionalPanel(
          condition = "input.og_mode == 'hmmer'",
          hmmer_control_ui())
      ),

      ## ---- 右：预览 / 日志 / 报告 ----
      ## OG 两个模式共用原来这一套页签；HMMER 模式换成它自己的日志与说明，
      ## 避免把 OG 的「转换报告 / 家族检索结果」误当成 HMMER 结果。
      shiny::div(
      shiny::conditionalPanel(
        condition = "input.og_mode != 'hmmer'",
      bslib::navset_card_tab(
        bslib::nav_panel("输入清单", DT::DTOutput("og_tbl_inputs")),
        bslib::nav_panel("运行日志", shiny::verbatimTextOutput("og_log")),
        bslib::nav_panel("转换报告", shiny::verbatimTextOutput("og_report")),
        bslib::nav_panel("家族检索结果", shiny::div(class = "pg-help",
          shiny::uiOutput("og_family_downloads"),
          .pg_h5("每基因组汇总"),
          DT::DTOutput("og_family_summary"),
          .pg_h5("逐命中证据"),
          DT::DTOutput("og_family_hits"),
          .pg_h5("拷贝数矩阵（基因组 × 参考蛋白）"),
          DT::DTOutput("og_family_matrix"),
          .pg_h5("方法学（METHODS.txt）"),
          shiny::verbatimTextOutput("og_family_methods")
        )),
        bslib::nav_panel("说明", shiny::div(class = "pg-help",
          shiny::tags$h5("1. 这一页做什么"),
          shiny::tags$p("只回答一件事：某个已知基因家族，在各物种里有哪些成员。两种做法互不影响 ——「参考基因家族检索（R×N）」拿一个家族的蛋白序列去每个基因组里找同源基因；「HMMER 基因家族鉴定」用 profile HMM 找家族成员。"),
          shiny::tags$p("这两条路都不产出 OrthoFinder 的 OG 矩阵。但结果可以在 ②数据 页「从 ① 的结果载入」一键变成「家族成员 / 模型 × 基因组」的矩阵，交给 ③–⑧ 分析 —— 行的语义是家族成员或 profile 模型，不是直系同源群，③ 的 Core/Pan 在那份数据上只表示家族内部成员层面的分布。"),
          shiny::tags$h5("2. 想算 OG 矩阵（全对全 N×N）去哪"),
          shiny::tags$p("去 ②数据 页顶部的「从 FASTA 现算（全对全 N×N）」：上传各物种蛋白 FASTA，本机两两做双向最佳命中，把互为最佳命中的基因连成同源群，产出 GeneCount 表并自动填入该页的表格。那块才是数据入口。"),
          shiny::tags$h5("3. 需要装什么"),
          shiny::tags$ul(
            shiny::tags$li("R 包 orthologr：一条命令 Rscript scripts/install_orthologr.R 装齐（见 README 依赖说明）。参考家族检索与 ② 的全对全都依赖它。"),
            shiny::tags$li("DIAMOND2：页面上「下载 DIAMOND」会放进当前用户缓存目录（约 40 MB），不需要管理员权限，也不用改 PATH。"),
            shiny::tags$li("HMMER / MAFFT：随包带在 tools/windows/ 下，不需要另装。")
          ),
          shiny::tags$p("引擎就绪时页面顶部显示版本号；缺哪个就提示哪个，不会静默失败。"),
          shiny::tags$h5("4. 参考基因家族检索（R×N）怎么用"),
          shiny::tags$p("上传一个已知基因家族的蛋白 FASTA（可含多个旁系同源成员）和任意数量（1 个起）的基因组蛋白 FASTA。对每个基因组独立跑两步："),
          shiny::tags$ul(
            shiny::tags$li("正向：参考蛋白集作 query、基因组全蛋白作 subject，只按 E ≤ 1e-5 收 DIAMOND 的全部显著命中，不取唯一最佳。因此一个参考成员可以对应多个被鉴定基因（旁系同源、家族扩增、多拷贝）。"),
            shiny::tags$li("反向：只以正向命中的候选基因为 query、参考蛋白集为 subject，按候选基因取唯一最佳参考蛋白。特异性由这一步保证。")
          ),
          shiny::tags$p("三级标签（一行 = 一个「基因 × 参考成员」关系）："),
          shiny::tags$ul(
            shiny::tags$li("strict：反向最佳命中恰好是同一个参考蛋白，即标准 reciprocal best hit。"),
            shiny::tags$li("family：反向最佳命中落在家族内任一成员。家族成员多时标准 RBH 会因「最佳命中落在另一成员」而漏检，故默认口径把这类也计入。"),
            shiny::tags$li("forward_only：反向没有显著命中，只列作人工复核，不计入同源基因集。")
          ),
          shiny::tags$p("同一基因允许归入多个参考成员：它相对自己的反向最佳参考是 strict，相对家族内其它成员是 family，两条关系都会出现在 hits.tsv。因此 hits.tsv 行数可能大于实际基因数；summary.tsv 里 n_hit 是唯一基因数、n_pair 是关系数；matrix.tsv 各列可以重叠。参考成员序列彼此越相似，各列越接近，需要「一基因一参考」的保守视图时请改用 strict 判定口径。"),
          shiny::tags$p("identity 与 query HSP coverage 是可选附加过滤，默认 0（不启用）。正向放宽会纳入更多弱同源，需要保守集合时可在结果表里按 identity / bit score 二次筛选。"),
          shiny::tags$p("基因组文件直接给整个基因组的预测蛋白 FASTA 即可（每文件几万到十几万条都正常）：本模式不限制序列数与文件大小。"),
          shiny::tags$h5("5. 结果去哪"),
          shiny::tags$p("参考家族检索的产物是 hits.tsv / summary.tsv / matrix.tsv / forward_only.tsv / hits_all.faa / METHODS.txt，在右侧「家族检索结果」页签下载。其中 matrix.tsv 正是「基因组 × 参考成员」的命中矩阵：到 ②数据 页点「载入家族检索结果」，它会转置成「参考成员 × 基因组」并直接填进该页的表格，③–⑧ 立即可用（HMMER 的结果同理，按「模型 × 物种」计数）。"),
          shiny::tags$h5("6. 数据去向"),
          shiny::tags$p("输入与中间结果都在本机临时目录（会话结束即清理），不上传任何位置。任务完成后可以点「清空任务目录」立即删掉。"),
        ))
      )
      ),
      shiny::conditionalPanel(
        condition = "input.og_mode == 'hmmer'",
        hmmer_side_ui())
      )
    ),

    ## ---- HMMER 结果区（仅 HMMER 模式渲染，全宽，不影响另两个模式）----
    shiny::conditionalPanel(
      condition = "input.og_mode == 'hmmer'",
      hmmer_result_ui())
  )
}

## ---- 服务端 -----------------------------------------------------------------

#' @param rv           pg_server 的 reactiveValues（gc / og / trait / *_file / version）
#' @param bump_version pg_server 里的刷新函数
og_server <- function(input, output, session, rv, bump_version) {

  pick <- og_engine_pick()

  st <- shiny::reactiveValues(
    engine = pick$engine,          # local / remote / none
    local = pick$local,            # og_local_status()
    cfg = pick$cfg,
    online = NA,                   # 仅 remote：服务是否可达
    info = NULL,
    files = NULL,                  # 上传文件 data.frame
    work_paths = character(0),
    species = character(0),
    check = NULL,                  # og_validate_inputs 的结果
    job_id = NULL,
    job_dir = NULL,                # 仅 local
    state = "idle",                # idle / running / done / failed / cancelled
    phase = "",
    progress = 0,
    message = "",
    error = "",
    log = "",
    engine_report = NULL,          # 本机引擎的统计摘要
    converted = NULL,              # og_convert_result 的结果
    mode = "all_vs_all",           # all_vs_all / family（提交时快照，避免运行中切换模式影响结果处理）
    ## 2026-11-07 起 OG 管线有两个入口，靠 ui 区分当前这份输入是从哪个入口来的：
    ##   "og" = ① 同源推断页（参考家族检索，单栏提交）
    ##   "pg" = ② 数据页「从 FASTA 现算」（全对全 N×N）
    ## 两个入口共用同一份 st 与同一条管线，只是控件 id 前缀不同（og_* / pg_*）。
    ## 共用 st 是有意的：同一会话同时只跑一个任务，没必要养两套状态。
    ui = "og",
    check_ui = NULL,               # st$check 是按哪个入口的输入算出来的
    ref_path = NULL,               # family 模式下 materialize 后的参考蛋白 FASTA
    ref_check = NULL,              # og_family_validate_ref() 的结果
    family = NULL,                 # family 模式完成后 og_family_read_results() 的结果
    remote_deleted = FALSE,
    started_at = NULL
  )

  ## ---- 引擎状态 ----
  output$og_service_status <- shiny::renderUI({
    if (identical(st$engine, "local")) {
      if (!isTRUE(st$local$ok)) {
        return(shiny::div(class = "syri-note syri-note-warn",
          shiny::strong("本机引擎还不可用。"),
          shiny::tags$br(), shiny::tags$span(st$local$error),
          shiny::tags$br(),
          shiny::tags$span("装好 orthologr 后点「重新检测」；DIAMOND 可以直接在这里下载。")))
      }
      return(shiny::div(class = "syri-note syri-note-ok",
        sprintf("本机引擎就绪：orthologr %s + DIAMOND2 %s。",
                st$local$orthologr, st$local$diamond_version),
        shiny::tags$br(),
        shiny::tags$span(class = "og-engine-path", st$local$diamond_path)))
    }
    if (identical(st$engine, "remote")) {
      if (is.na(st$online)) {
        return(shiny::div(class = "syri-note syri-note-info", "正在检查计算服务…"))
      }
      if (!isTRUE(st$online)) {
        return(shiny::div(class = "syri-note syri-note-err",
          shiny::strong("远端计算服务不可达。"), shiny::tags$br(),
          shiny::tags$span(st$error %||% "")))
      }
      return(shiny::div(class = "syri-note syri-note-ok",
        sprintf("远端 OrthoFinder 就绪（%s）。", st$cfg$base_url)))
    }
    shiny::div(class = "syri-note syri-note-warn",
      shiny::strong("没有可用的计算引擎。"),
      shiny::tags$br(), shiny::tags$span(st$error %||% ""))
  })

  ## ② 数据页的引擎提示：内容与 ① 的 og_service_status 同类，但 id 必须不同
  output$pg_engine_hint <- shiny::renderUI({
    if (identical(st$engine, "local") && isTRUE(st$local$ok)) {
      return(shiny::div(class = "syri-note syri-note-ok",
        sprintf("本机引擎就绪：orthologr %s + DIAMOND2 %s。",
                st$local$orthologr, st$local$diamond_version)))
    }
    if (identical(st$engine, "local")) {
      return(shiny::div(class = "syri-note syri-note-warn",
        shiny::strong("本机引擎还不可用，没法现算。"),
        shiny::tags$br(), shiny::tags$span(st$local$error %||% st$error %||% ""),
        shiny::tags$br(),
        shiny::tags$span("可以先到 ① 同源推断页点「重新检测」或「下载 DIAMOND」，",
                         "也可以改用下面的「导入已有 OG 矩阵」。")))
    }
    shiny::div(class = "syri-note syri-note-info",
      "当前计算引擎是远端 OrthoFinder；没有远端服务时请改用「导入已有 OG 矩阵」。")
  })

  ## 引擎不可用时的补救按钮（下载 DIAMOND / 重新检测）
  output$og_engine_fix <- shiny::renderUI({
    if (!identical(st$engine, "local") || isTRUE(st$local$ok)) return(NULL)
    shiny::div(class = "pg-btn-row",
      if (!isTRUE(st$local$orthologr_ok)) NULL else
        shiny::actionButton("og_install_diamond", "下载 DIAMOND",
          class = "btn-sm btn-primary", icon = shiny::icon("download")),
      shiny::actionButton("og_recheck", "重新检测",
        class = "btn-sm btn-outline-secondary", icon = shiny::icon("rotate")))
  })

  shiny::observeEvent(input$og_recheck, {
    st$local <- og_local_status(refresh = TRUE)
    pick2 <- og_engine_pick()
    st$engine <- pick2$engine
    st$error <- pick2$error
    shiny::showNotification(
      if (isTRUE(st$local$ok)) "本机引擎已就绪" else st$local$error,
      type = if (isTRUE(st$local$ok)) "message" else "warning", duration = 6)
  })

  shiny::observeEvent(input$og_install_diamond, {
    shiny::withProgress(message = "下载 DIAMOND…", value = 0.3, {
      r <- og_local_install_diamond()
      shiny::incProgress(0.6)
      st$local <- og_local_status(refresh = TRUE)
      if (isTRUE(r$ok)) {
        st$engine <- og_engine_pick()$engine
        shiny::showNotification(sprintf("DIAMOND %s 已就绪", r$version),
                                type = "message", duration = 6)
      } else {
        shiny::showNotification(r$error, type = "error", duration = 10)
      }
    })
  })

  ## 远端模式：首次进入探一次
  shiny::observeEvent(TRUE, {
    if (!identical(st$engine, "remote")) return()
    h <- og_api_health(st$cfg)
    st$online <- isTRUE(h$ok)
    st$info <- if (isTRUE(h$ok)) h$info else NULL
    if (!isTRUE(h$ok)) st$error <- h$error
  }, once = TRUE)

  ## ---- 入口区分：① 家族检索（og_*）还是 ② 全对全（pg_*）----------------------
  ## 两个入口共用 st，用 st$ui 记住「这批文件是从哪个入口选的」。所有读输入的地方
  ## 都走下面这几个访问器，避免把 ② 的线程数读成 ① 的。
  .ui_prefix <- function() if (identical(st$ui, "pg")) "pg" else "og"
  .ui_threads <- function() {
    v <- if (identical(st$ui, "pg")) input$pg_threads else input$og_threads
    as.integer(v %||% 2L)
  }
  .ui_scope <- function() {
    v <- if (identical(st$ui, "pg")) input$pg_scope else input$og_scope
    v %||% "gene_family"
  }
  ## 当前生效的分析模式：② 入口恒为全对全；① 入口看 og_mode（hmmer 由调用方拦掉）
  .current_mode <- function() {
    if (identical(st$ui, "pg")) "all_vs_all" else (input$og_mode %||% "all_vs_all")
  }

  ## ---- 文件选择 → 物种名输入框 ----
  .set_files <- function(f, ui) {
    st$ui <- ui
    if (is.null(f) || !nrow(f)) {
      st$files <- NULL; st$species <- character(0); st$work_paths <- character(0)
      st$check <- NULL; st$check_ui <- NULL
      return(invisible(NULL))
    }
    st$files <- f
    st$species <- vapply(seq_len(nrow(f)), function(i) {
      og_species_from_filename(f$name[i])
    }, character(1))
    st$check <- NULL
    st$check_ui <- NULL
    st$state <- "idle"
    st$converted <- NULL
    st$engine_report <- NULL
    st$family <- NULL
    st$ref_check <- NULL
    st$remote_deleted <- FALSE
    invisible(NULL)
  }
  shiny::observeEvent(input$og_files, {
    .set_files(input$og_files, "og")
  })
  shiny::observeEvent(input$pg_faa, {
    .set_files(input$pg_faa, "pg")
  })

  ## 切换模式 / 换参考文件后，旧的检查结果立即作废，必须重新点「检查输入」
  shiny::observeEvent(input$og_mode, {
    st$check <- NULL; st$ref_check <- NULL; st$family <- NULL
    st$converted <- NULL; st$engine_report <- NULL
  }, ignoreInit = TRUE)
  shiny::observeEvent(input$og_ref, {
    st$check <- NULL; st$ref_check <- NULL; st$family <- NULL
  }, ignoreInit = TRUE)

  .sp_inputs_ui <- function(prefix) {
    if (is.null(st$files) || !nrow(st$files)) return(NULL)
    n <- nrow(st$files)
    rows <- lapply(seq_len(n), function(i) {
      shiny::div(class = "og-sp-row",
        shiny::tags$span(class = "og-sp-file", st$files$name[i]),
        shiny::textInput(paste0(prefix, "_sp_", i), NULL,
                         value = st$species[i] %||% "", width = "100%")
      )
    })
    shiny::tagList(
      shiny::div(class = "og-sp-head",
                 shiny::tags$span("文件"), shiny::tags$span("物种名（可改）")),
      rows
    )
  }
  ## 两个入口各渲染一份，但只有「当前入口」那份会渲染内容 —— 否则两页会同时
  ## 出现同一批文件名，看起来像是传了两遍。
  output$og_species_inputs <- shiny::renderUI({
    if (!identical(st$ui, "og")) return(NULL)
    .sp_inputs_ui("og")
  })
  output$pg_species_inputs <- shiny::renderUI({
    if (!identical(st$ui, "pg")) return(NULL)
    .sp_inputs_ui("pg")
  })

  ## 收集用户改过的物种名
  .read_species <- function() {
    if (is.null(st$files) || !nrow(st$files)) return(character(0))
    prefix <- .ui_prefix()
    vapply(seq_len(nrow(st$files)), function(i) {
      v <- input[[paste0(prefix, "_sp_", i)]]
      if (is.null(v)) st$species[i] else trimws(v)
    }, character(1))
  }

  ## 把 fileInput 的临时文件复制到本会话的稳定目录（fileInput 的 datapath 会失效）
  .materialize <- function() {
    f <- st$files
    d <- file.path(tempdir(), "og_jobs", format(Sys.time(), "%Y%m%d_%H%M%S"))
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    out <- character(nrow(f))
    for (i in seq_len(nrow(f))) {
      dest <- file.path(d, f$name[i])
      ok <- file.copy(f$datapath[i], dest, overwrite = TRUE)
      out[i] <- if (ok) dest else ""
    }
    out
  }

  ## 参考蛋白文件（单选）同样要复制到稳定目录
  .materialize_ref <- function() {
    f <- input$og_ref
    if (is.null(f) || !nrow(f)) return("")
    d <- file.path(tempdir(), "og_jobs", "ref")
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    dest <- file.path(d, f$name[1])
    if (file.copy(f$datapath[1], dest, overwrite = TRUE)) dest else ""
  }

  ## ---- 检查输入 ----
  .do_check <- function() {
    st$check_ui <- st$ui
    if (is.null(st$files) || !nrow(st$files)) {
      st$check <- list(ok = FALSE, errors = "请先选择 FASTA 文件",
                       warnings = character(0), items = list(),
                       totals = NULL, species = character(0), threads = 2)
      return(st$check)
    }
    paths <- .materialize()
    if (any(!nzchar(paths))) {
      st$check <- list(ok = FALSE, errors = "有文件无法读取（临时目录写入失败）",
                       warnings = character(0), items = list(),
                       totals = NULL, species = character(0), threads = 2)
      return(st$check)
    }
    st$work_paths <- paths
    sp <- .read_species()
    st$species <- sp

    mode <- .current_mode()
    is_fam <- identical(mode, "family")

    ## family 模式：额外校验参考蛋白文件；阈值改用 .OG_FAMILY_LIMITS
    ## （1 个物种起、序列数/字节数不设上限 —— 基因组文件就是整个预测蛋白组）
    if (is_fam) {
      ref_path <- .materialize_ref()
      st$ref_path <- ref_path
      st$ref_check <- og_family_validate_ref(ref_path)
    } else {
      st$ref_path <- NULL
      st$ref_check <- NULL
    }

    ## 本机引擎不受远端核数限制；远端才需要看服务端 slots
    max_threads <- if (identical(st$engine, "remote")) (st$info$slots %||% NULL) else NULL
    ## family 模式不套全对全的序列数 / 字节数上限，也关掉按全对全口径的耗时外推
    limits <- if (is_fam) .OG_FAMILY_LIMITS else .OG_LIMITS
    st$check <- og_validate_inputs(paths, sp,
                                   threads = .ui_threads(),
                                   limits = limits,
                                   max_threads = max_threads,
                                   estimate = !is_fam)
    if (is_fam && !is.null(st$ref_check)) {
      st$check$errors <- c(st$check$errors, st$ref_check$errors)
      st$check$warnings <- c(st$check$warnings, st$ref_check$warnings)
      st$check$ok <- !length(st$check$errors)
    }
    st$check
  }

  shiny::observeEvent(input$og_check, {
    st$ui <- "og"
    .do_check()
  })
  shiny::observeEvent(input$pg_check, {
    st$ui <- "pg"
    .do_check()
  })

  output$og_tbl_inputs <- DT::renderDT({
    if (!is.null(st$check) && length(st$check$items)) {
      mani <- og_input_manifest(st$check)
      mani$sha256 <- ifelse(is.na(mani$sha256), "", substr(mani$sha256, 1, 12))
      names(mani) <- c("物种", "文件", "字节", "序列数", "最短", "平均长度", "最长", "sha256")
      return(DT::datatable(mani, rownames = FALSE,
                           options = list(dom = "t", pageLength = 20)))
    }
    if (!is.null(st$files) && nrow(st$files)) {
      d <- data.frame(`物种` = .read_species(), `文件` = st$files$name,
                      `大小(MB)` = round(as.numeric(st$files$size) / 1024^2, 2),
                      stringsAsFactors = FALSE, check.names = FALSE)
      return(DT::datatable(d, rownames = FALSE,
                           options = list(dom = "t", pageLength = 20)))
    }
    DT::datatable(data.frame(x = "还没有选择文件"), rownames = FALSE,
                  colnames = "", options = list(dom = "t", ordering = FALSE))
  })

  ## 两个入口共用同一份检查结果，只是文案不同（全对全讲物种对，家族检索讲基因组数）
  .validate_box_ui <- function() {
    if (is.null(st$check)) return(NULL)
    if (length(st$check$errors)) {
      return(shiny::div(class = "syri-note syri-note-err",
        shiny::strong("输入有问题，已阻止提交："),
        shiny::tags$ul(lapply(st$check$errors, shiny::tags$li))))
    }
    ## 物种对数量：本机引擎的耗时基本与它成正比，提前讲清楚
    n_sp <- st$check$totals$n_files
    n_pair <- if (is.numeric(n_sp) && n_sp >= 2) n_sp * (n_sp - 1) / 2 else 0
    is_fam <- identical(.current_mode(), "family")
    extra <- if (is_fam) {
      shiny::tags$div(style = "margin-top:3px;",
        sprintf("参考家族检索：%d 个基因组，每个跑 1 次正向全命中 + 1 次反向最佳命中。", n_sp),
        shiny::tags$div("基因组蛋白 FASTA 可以是整个预测蛋白组，不限制序列数与文件大小；耗时主要取决于基因组数。"))
    } else if (n_pair > 0) {
      shiny::tags$div(style = "margin-top:3px;",
        sprintf("本机推断要跑 %d 对物种的双向比对。", n_pair))
    } else NULL
    shiny::div(class = "syri-note syri-note-ok",
      sprintf("输入检查通过：%d 个物种，共 %d 条序列。",
              n_sp, st$check$totals$n_seq),
      extra,
      if (length(st$check$warnings)) shiny::tags$ul(
        lapply(st$check$warnings, shiny::tags$li)))
  }
  output$og_validate_box <- shiny::renderUI(.validate_box_ui())
  output$pg_validate_box <- shiny::renderUI(.validate_box_ui())

  ## ---- 提交 ----
  ## 两个入口（① 家族检索 / ② 全对全）共用这一个提交实现，mode 由调用方给定：
  ## ② 恒为 all_vs_all，① 取 og_mode（hmmer 在观察器里就被拦掉）。
  .do_submit <- function(mode) {
    ## 防重复提交：同一会话双击「开始计算」会起两个 worker，两者继承同一个 cwd，
    ## orthologr 的 diamond makedb 会同时写同一个 .dmnd 而报 Permission denied。
    ## 跨会话/多标签并发由 worker 的 job_dir/wd 隔离兜底（见 og_local_worker.R）。
    if (identical(st$state, "running")) return()
    ## 检查结果是另一个入口算出来的就不能直接用：换了文件/换了模式，结果都作废
    if (!is.null(st$check) && !identical(st$check_ui, st$ui)) st$check <- NULL
    ## 参考家族检索是本地版功能，远端 OrthoFinder 服务没有这个接口
    if (identical(mode, "family") && !identical(st$engine, "local")) {
      st$state <- "failed"
      st$error <- "参考基因家族检索只在本机引擎（orthologr + DIAMOND2）下可用；当前是远端模式。"
      return()
    }
    res <- if (is.null(st$check)) .do_check() else st$check
    if (!isTRUE(res$ok)) {
      st$state <- "failed"; st$error <- "输入未通过检查，请先修正"
      return()
    }
    if (identical(mode, "family") &&
        (!isTRUE(st$ref_check$ok) || !nzchar(st$ref_path %||% ""))) {
      st$state <- "failed"; st$error <- "参考蛋白文件未通过检查，请先修正"
      return()
    }

    st$converted <- NULL; st$engine_report <- NULL; st$family <- NULL
    st$error <- ""; st$log <- ""; st$progress <- 0
    st$remote_deleted <- FALSE
    st$mode <- mode                 # 快照：运行中切换模式不影响已完成结果的处理
    st$log_checked <- NULL          # 新任务：worker.log 的限频检查重新计时
    st$started_at <- Sys.time()

    if (identical(st$engine, "local")) {
      st$local <- og_local_status()
      if (!isTRUE(st$local$ok)) {
        st$state <- "failed"; st$error <- st$local$error
        return()
      }
      job_id <- format(Sys.time(), "local_%Y%m%d_%H%M%S")
      job_dir <- file.path(tempdir(), "og_local", job_id)
      params <- if (identical(mode, "family")) list(
        ## 0 = 不启用附加过滤；正向只按 E ≤ 1e-5 收全命中
        min_identity = input$og_min_identity %||% 0,
        min_qcov     = input$og_min_qcov %||% 0,
        rbh_mode     = input$og_rbh_mode %||% "family",
        threads      = .ui_threads()
      ) else list()
      sub <- og_local_submit(st$work_paths, st$species, job_dir,
                             app_dir = getwd(),
                             threads = .ui_threads(),
                             eval = "1E-5", method = "DIAMOND_RBH",
                             mode = mode,
                             ref_path = if (identical(mode, "family")) st$ref_path else NULL,
                             params = params)
      if (!isTRUE(sub$ok)) {
        st$state <- "failed"; st$error <- paste0("启动本机计算失败：", sub$error)
        return()
      }
      st$job_id <- job_id
      st$job_dir <- job_dir
      st$state <- "running"
      st$phase <- "已提交"
      st$message <- "后台进程已启动"
      return()
    }

    ## ---- 远端分支（OG_ENGINE=remote）----
    if (!isTRUE(st$online)) {
      h <- og_api_health(st$cfg)
      st$online <- isTRUE(h$ok)
      if (!isTRUE(st$online)) {
        st$state <- "failed"; st$error <- "远端计算服务不可达"
        return()
      }
    }
    st$state <- "running"; st$phase <- "上传中"
    sp <- st$species
    paths <- st$work_paths

    cr <- og_task_create(sp, threads = .ui_threads(),
                         input_scope = .ui_scope(),
                         cfg = st$cfg)
    if (!cr$ok) {
      st$state <- "failed"; st$error <- paste0("创建任务失败：", cr$error)
      return()
    }
    st$job_id <- cr$job_id
    for (i in seq_along(sp)) {
      up <- og_task_upload(st$job_id, sp[i], paths[i], st$cfg)
      if (!up$ok) {
        st$state <- "failed"
        st$error <- sprintf("上传 %s 失败：%s", sp[i], up$error)
        return()
      }
      st$progress <- i / length(sp) * 0.2
      st$phase <- sprintf("已上传 %d/%d", i, length(sp))
    }
    sb <- og_task_submit(st$job_id, st$cfg)
    if (!sb$ok) {
      st$state <- "failed"; st$error <- paste0("提交失败：", sb$error)
      return()
    }
    st$phase <- "排队中"
    invisible(NULL)
  }

  shiny::observeEvent(input$og_submit, {
    ## HMMER 是另一条独立的路：它的「开始分析」是 hm_start，走 hmmer_server。
    ## 这里显式拦掉，避免在 HMMER 模式下手滑点到隐藏按钮时误触发 OG 计算。
    if (identical(input$og_mode %||% "all_vs_all", "hmmer")) return()
    st$ui <- "og"
    .do_submit(input$og_mode %||% "all_vs_all")
  })
  shiny::observeEvent(input$pg_submit, {
    st$ui <- "pg"
    .do_submit("all_vs_all")
  })

  ## ---- 轮询（本机）----
  shiny::observe({
    if (!identical(st$state, "running") || !identical(st$engine, "local")) return()
    shiny::invalidateLater(1500, session)
    if (is.null(st$job_dir)) return()

    p <- og_local_poll(st$job_dir)
    if (!isTRUE(p$ok)) {
      ## 后台进程刚起时还没有 status.json，给它一点时间；超过 90 秒还没写就是挂了
      el <- as.numeric(difftime(Sys.time(), st$started_at %||% Sys.time(), units = "secs"))
      if (el > 90) {
        st$state <- "failed"
        st$error <- paste0("后台进程没有响应。日志末尾：\n",
                           og_local_log_tail(st$job_dir, 10))
      }
      return()
    }
    st$phase <- p$phase
    st$progress <- max(st$progress, p$progress)
    st$message <- p$message

    ## worker 在写 status 之前就挂掉时（例如库路径不对，读 task.json 失败），
    ## status.json 会一直停在主进程写的 queued，界面就永远转圈。
    ## 判定三条：日志里有 R 的错误行 / queued 超过 60 秒 / 状态超过 5 分钟没更新。
    ## 日志要限频读：Windows 上 worker 正拿着 worker.log 的写句柄，读一次就是一条
    ## "Permission denied" 警告，1.5 秒读一次能把日志刷满。
    if (!p$state %in% c("done", "failed", "cancelled")) {
      now <- Sys.time()
      due <- is.null(st$log_checked) ||
        as.numeric(difftime(now, st$log_checked, units = "secs")) > 10
      lg <- if (due) og_local_log_tail(st$job_dir, 20) else ""
      if (due) st$log_checked <- now
      crashed <- (nzchar(lg) && grepl("Execution halted|Error:", lg)) ||
        (identical(p$state, "queued") && !is.na(p$age_sec) && p$age_sec > 60) ||
        (!is.na(p$age_sec) && p$age_sec > 300)
      if (crashed) {
        if (!nzchar(lg)) lg <- og_local_log_tail(st$job_dir, 20)
        st$state <- "failed"
        st$log <- lg
        st$error <- paste0("后台计算进程异常退出。日志末尾：\n",
                           if (nzchar(lg)) lg else "(worker.log 为空)")
        return()
      }
    }

    if (p$state %in% c("done", "failed", "cancelled")) {
      if (identical(p$state, "done")) {
        ## family 模式只给下载，不走 og_convert_result、不写 rv（D4）
        if (identical(st$mode, "family")) .finish_family() else .convert_local()
      } else if (identical(p$state, "cancelled")) {
        st$state <- "cancelled"
        st$phase <- "已取消"
      } else {
        st$state <- "failed"
        st$error <- p$message
        st$log <- og_local_log_tail(st$job_dir, 40)
      }
    }
  })

  ## ---- 轮询（远端，保持原行为）----
  shiny::observe({
    if (!identical(st$state, "running") || !identical(st$engine, "remote")) return()
    shiny::invalidateLater(3000, session)
    if (is.null(st$job_id)) return()

    r <- og_task_status(st$job_id, st$cfg, timeout = 12)
    if (!r$ok) {
      st$message <- paste0("状态查询失败：", r$error)
      return()
    }
    st$phase <- r$phase
    st$progress <- max(st$progress, r$progress)
    st$message <- r$message

    if (r$state %in% c("done", "failed", "cancelled")) {
      st$state <- r$state
      if (identical(r$state, "done")) {
        .fetch_remote()
      } else {
        st$error <- r$message
        lg <- og_task_log(st$job_id, 80, st$cfg)
        if (isTRUE(lg$ok)) st$log <- lg$text
      }
    }
  })

  ## ---- 取结果（family 模式：只读表与报告，不转换、不写 rv）------------------
  .finish_family <- function() {
    st$phase <- "读取结果"
    rf <- file.path(st$job_dir, "report.json")
    er <- NULL
    if (file.exists(rf)) {
      j <- tryCatch(jsonlite::fromJSON(rf, simplifyVector = FALSE),
                    error = function(e) NULL)
      if (!is.null(j) && isTRUE(j$ok)) er <- j$report
    }
    st$engine_report <- er
    fr <- og_family_read_results(st$job_dir)
    if (is.null(fr)) {
      st$state <- "failed"
      st$error <- "没有读到家族检索结果目录（Results_family）"
      st$log <- og_local_log_tail(st$job_dir, 40)
      return()
    }
    st$family <- fr
    st$state <- "done"; st$progress <- 1; st$phase <- "完成"
    ## ② 数据页要用最近一次家族检索结果：只挂引用与摘要，不在两个模块间共享 st
    if (!is.null(rv)) {
      d <- fr$matrix
      rv$family_last <- list(
        matrix    = d,
        dir       = fr$dir,
        at        = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
        n_ref     = if (is.null(d) || !NCOL(d)) 0L else max(0L, ncol(d) - 1L),
        n_genomes = if (is.null(d) || !NROW(d)) 0L else nrow(d)
      )
    }
  }

  ## ---- 取结果 + 转换（本机）----
  .convert_local <- function() {
    st$phase <- "转换结果表"
    res <- og_local_result(st$job_dir)
    if (is.null(res) || !isTRUE(res$ok)) {
      st$state <- "failed"
      st$error <- paste0("计算失败：", if (is.null(res)) "没有产出报告" else res$error)
      st$log <- og_local_log_tail(st$job_dir, 40)
      return()
    }
    st$engine_report <- res$report

    conv <- og_convert_result(
      file.path(st$job_dir, "Results_local"),
      file.path(st$job_dir, "converted"),
      species_order = st$species,
      params = list(engine = "orthologr",
                    engine_version = res$report$engine_version %||% "",
                    diamond_version = res$report$diamond_version %||% "",
                    method = res$report$method %||% "DIAMOND_RBH",
                    eval = res$report$eval %||% "1E-5",
                    threads = .ui_threads(),
                    input_scope = .ui_scope(),
                    species = st$species))
    st$converted <- conv
    if (!isTRUE(conv$ok)) {
      st$state <- "failed"
      st$error <- paste("转换失败：", paste(conv$report$errors, collapse = "；"))
      return()
    }
    st$state <- "done"
    st$progress <- 1
    st$phase <- "完成"
    ## ② 数据页发起的就是「把 FASTA 变成数据」：算完直接填表，省掉一次点击
    if (identical(st$ui, "pg")) .load_into_rv(quiet = TRUE)
  }

  ## ---- 取结果 + 转换（远端）----
  .fetch_remote <- function() {
    st$phase <- "下载结果"
    out_dir <- file.path(tempdir(), "og_jobs", st$job_id)
    unlink(out_dir, recursive = TRUE)
    dl <- og_task_result(st$job_id, out_dir, st$cfg)
    if (!isTRUE(dl$ok)) {
      st$state <- "failed"; st$error <- paste0("下载结果失败：", dl$error)
      return()
    }
    st$phase <- "转换结果表"
    conv <- og_convert_result(
      out_dir, file.path(out_dir, "converted"),
      species_order = st$species,
      params = list(job_id = st$job_id,
                    threads = .ui_threads(),
                    input_scope = .ui_scope(),
                    species = st$species))
    st$converted <- conv
    if (!isTRUE(conv$ok)) {
      st$state <- "failed"
      st$error <- paste("转换失败：", paste(conv$report$errors, collapse = "；"))
      return()
    }
    st$state <- "done"
    st$progress <- 1
    st$phase <- "完成"
    if (identical(st$ui, "pg")) .load_into_rv(quiet = TRUE)
  }

  ## ---- 取消 ----
  shiny::observeEvent(input$pg_cancel, {
    if (!identical(st$state, "running")) return()
    if (identical(st$engine, "local") && !is.null(st$job_dir)) {
      og_local_cancel(st$job_dir)
      st$message <- "已请求取消，当前这一对物种跑完就停"
      return()
    }
    if (!is.null(st$job_id)) og_task_cancel(st$job_id, st$cfg)
  })
  shiny::observeEvent(input$og_cancel, {
    if (!identical(st$state, "running")) return()
    if (identical(st$engine, "local") && !is.null(st$job_dir)) {
      og_local_cancel(st$job_dir)
      st$message <- "已请求取消，当前这一对物种跑完就停"
      return()
    }
    if (!is.null(st$job_id)) og_task_cancel(st$job_id, st$cfg)
  })

  ## ---- 状态展示 ----
  ## 两个入口各一份状态条：按钮 id 必须跟着入口走，否则 ② 的「取消」点不动
  .status_ui <- function(prefix) {
    if (identical(st$state, "idle")) {
      return(shiny::div(class = "syri-note syri-note-info", "尚未提交任务。"))
    }
    label <- switch(st$state,
      running = "计算中", done = "已完成",
      failed = "失败", cancelled = "已取消", st$state)
    cls <- switch(st$state,
      done = "syri-note-ok",
      failed = "syri-note-err",
      cancelled = "syri-note-warn",
      "syri-note-info")

    ## 进度条与任务号放在提示条外面：.syri-note 是 flex 容器，
    ## 放进去会被压成 0 高度（踩过）
    shiny::tagList(
      shiny::div(class = paste("syri-note", cls),
        shiny::strong(sprintf("%s · %s", label, st$phase %||% "")),
        if (nzchar(st$message %||% "")) shiny::tags$br(),
        if (nzchar(st$message %||% "")) shiny::tags$span(st$message),
        if (nzchar(st$error %||% "")) shiny::tags$br(),
        if (nzchar(st$error %||% "")) shiny::tags$span(st$error)
      ),
      shiny::div(class = "og-progress",
        shiny::div(class = "og-progress-bar",
                   style = sprintf("width:%.0f%%", 100 * (st$progress %||% 0)))),
      if (identical(st$state, "running")) shiny::div(class = "pg-btn-row",
        shiny::actionButton(paste0(prefix, "_cancel"), "取消",
          class = "btn-sm btn-outline-danger", icon = shiny::icon("xmark"))),
      if (!is.null(st$job_id)) shiny::tags$div(
        class = "og-jobid", sprintf("任务号 %s", st$job_id)),
      ## og_engine_fix 是固定 id 的 output，只能出现一次（① 页的引擎状态卡里）
      if (identical(prefix, "og")) shiny::uiOutput("og_engine_fix")
    )
  }
  output$og_job_status <- shiny::renderUI(.status_ui("og"))
  output$pg_job_status <- shiny::renderUI(.status_ui("pg"))

  ## ---- 日志 ----
  .log_text <- shiny::reactive({
    if (!identical(st$engine, "local")) {
      if (!identical(st$state, "running")) return(st$log)
      shiny::invalidateLater(4000, session)
      if (is.null(st$job_id)) return("")
      lg <- og_task_log(st$job_id, 60, st$cfg)
      if (!isTRUE(lg$ok)) return(st$log)
      st$log <- lg$text
      return(st$log)
    }
    ## 本机：直接跟后台进程的日志文件
    if (is.null(st$job_dir)) return("")
    if (identical(st$state, "running")) shiny::invalidateLater(2000, session)
    og_local_log_tail(st$job_dir, 120)
  })
  output$og_log <- shiny::renderText(.log_text())
  output$pg_log <- shiny::renderText(.log_text())

  ## ---- 转换报告 ----
  .report_text <- shiny::reactive({
    if (identical(st$mode, "family")) {
      if (is.null(st$engine_report))
        return("参考家族检索完成后，这里会显示运行摘要。")
      er <- st$engine_report
      return(paste(c(
        sprintf("引擎：orthologr %s + DIAMOND2 %s（正向全命中 + 反向 DIAMOND_BH 取最佳）",
                er$engine_version %||% "?", er$diamond_version %||% "?"),
        sprintf("参考蛋白：%d 条；基因组：%d 个（%s）",
                length(er$ref_ids %||% list()), as.integer(er$n_genomes %||% 0),
                paste(unlist(er$genomes %||% list()), collapse = ", ")),
        sprintf("命中基因：%d（基因 × 参考成员关系 %d 条：strict %d / family %d）；仅正向命中：%d",
                as.integer(er$n_hit_total %||% 0),
                as.integer(er$n_pair_total %||% 0),
                as.integer(er$n_strict_total %||% 0),
                as.integer(er$n_family_total %||% 0),
                as.integer(er$n_forward_only_total %||% 0)),
        sprintf("判定口径：%s（正向只按 E ≤ 1e-5 收，不取唯一最佳；同一基因可归多个参考成员）",
                er$params$rbh_mode %||% "family"),
        sprintf("附加过滤：identity ≥ %s%%，query HSP coverage ≥ %s%%（0%% = 不启用）",
                er$params$min_identity %||% 0,
                er$params$min_qcov %||% 0),
        "",
        "逐基因组的正向 / 反向命中数、耗时与错误见「家族检索结果」页签的汇总表。",
        if (length(er$errors %||% list()))
          c("", sprintf("%d 个基因组比对失败（结果只含成功部分）：", length(er$errors)),
            unlist(er$errors)) else "全部基因组比对成功。"
      ), collapse = "\n"))
    }
    if (is.null(st$converted)) return("转换完成后这里会显示报告。")
    r <- st$converted$report
    er <- st$engine_report
    lines <- c(
      if (!is.null(er)) c(
        sprintf("引擎：orthologr %s（%s，E ≤ %s）",
                er$engine_version %||% "?", er$method %||% "DIAMOND_RBH",
                er$eval %||% "1E-5"),
        sprintf("DIAMOND2：%s", er$diamond_version %||% "?"),
        sprintf("物种对：%d 对；命中基因对：%d 条",
                as.integer(er$n_species_pairs %||% 0), as.integer(er$n_pairs %||% 0)),
        sprintf("输入基因：%d 条（%s）", as.integer(er$n_gene_total %||% 0),
                paste(sprintf("%s %d", names(er$n_gene), unlist(er$n_gene)),
                      collapse = ", ")),
        if (length(er$pair_errors)) c("以下物种对计算失败（结果里缺这一对）:",
          paste0("  · ", names(er$pair_errors), "：", unlist(er$pair_errors))),
        ""),
      sprintf("同源群（OG）数：%d", r$n_og),
      sprintf("物种数：%d（%s）", r$n_species, paste(r$species, collapse = ", ")),
      sprintf("已分配基因：%d", r$n_genes_assigned),
      sprintf("未分配基因：%d", r$n_genes_unassigned),
      "",
      sprintf("交叉校验：%s", r$cross_check$message),
      "说明：本机引擎的 GeneCount 由同一份成员表写出，这道校验验证的是「落盘 → 解析」一致。",
      sprintf("HOG 文件：%s（%s）",
              r$hog$file %||% "无", r$hog$reason %||% ""),
      "",
      if (length(r$warnings)) c("提示：", paste0("  · ", r$warnings)) else "无提示。"
    )
    paste(lines, collapse = "\n")
  })
  output$og_report <- shiny::renderText(.report_text())
  output$pg_report <- shiny::renderText(.report_text())

  ## ---- 载入到分析页 ----
  ## quiet = TRUE 时不弹「已载入」提示（② 数据页算完自动填表用，避免连弹两条）
  .load_into_rv <- function(quiet = FALSE) {
    if (!isTRUE(st$state == "done") || is.null(st$converted)) return(invisible(FALSE))
    d <- dirname(st$converted$paths$gene_count)
    gc <- load_gene_count(file.path(d, "Orthogroups.GeneCount.tsv"))
    ## og.txt 自 2026-10-31 起停产（转换只写 GeneCount / 性状模板），
    ## 这里必须用 derive_og_matrix() 从 GeneCount 派生——否则 fread 找不到
    ## og.txt 会抛错，前端停在 recalculating，整页变灰。
    og <- derive_og_matrix(gc)
    if (is.null(og) || !length(og$mat)) {
      shiny::showNotification(
        "GeneCount 里没有可用的拷贝数矩阵，无法载入分析页。",
        type = "error", duration = 10)
      return(invisible(FALSE))
    }

    rv$gc <- gc
    rv$og <- og
    tag <- sprintf("%s %s", if (identical(st$engine, "local")) "本机 orthologr" else "在线计算",
                   st$job_id)
    rv$gc_file <- tag
    rv$og_file <- "由 GeneCount 派生"
    bump_version()

    if (!quiet) shiny::showNotification(
      sprintf("已载入 %d 个 OG × %d 个物种；性状表需自行填写后上传。",
              nrow(og$mat), ncol(og$mat)),
      type = "message", duration = 8)
    invisible(TRUE)
  }
  shiny::observeEvent(input$og_load, {
    .load_into_rv()
  })
  shiny::observeEvent(input$pg_load, {
    .load_into_rv()
  })

  output$og_load_btn <- shiny::renderUI({
    if (!identical(st$state, "done")) return(NULL)
    if (identical(st$mode, "family")) {
      return(shiny::tagList(
        shiny::div(class = "syri-note syri-note-info",
          "结果表与序列请到右侧「家族检索结果」页签下载；",
          "想把这次结果直接拿去做 ③–⑧ 的分析，去 ②数据 页点「载入家族检索结果」。"),
        shiny::div(class = "pg-btn-row",
          shiny::actionButton("og_delete", "清空任务目录",
            class = "btn-sm btn-outline-danger", icon = shiny::icon("trash")))
      ))
    }
    shiny::tagList(
      shiny::div(class = "syri-note syri-note-info",
        "载入后 ③–⑧ 页即可使用。性状表（trait）需要你自行填写，",
        "转换结果里给了只有表头的空模板。"),
      shiny::div(class = "pg-btn-row",
        shiny::actionButton("og_load", "载入分析页",
          class = "btn-sm btn-success", icon = shiny::icon("download")),
        shiny::actionButton("og_delete",
          if (identical(st$engine, "local")) "清空任务目录" else "删除远端任务",
          class = "btn-sm btn-outline-danger", icon = shiny::icon("trash")))
    )
  })

  output$pg_load_btn <- shiny::renderUI({
    if (!identical(st$state, "done")) return(NULL)
    if (!identical(st$ui, "pg")) return(NULL)
    shiny::tagList(
      shiny::div(class = "syri-note syri-note-ok",
        "结果已自动填入右侧表格（GeneCount / OG 矩阵），性状表需要你另行准备。",
        "③–⑧ 页现在就可以用了。"),
      shiny::div(class = "pg-btn-row",
        shiny::actionButton("pg_load", "重新载入表格",
          class = "btn-sm btn-success", icon = shiny::icon("download")),
        shiny::actionButton("pg_delete",
          if (identical(st$engine, "local")) "清空任务目录" else "删除远端任务",
          class = "btn-sm btn-outline-danger", icon = shiny::icon("trash")))
    )
  })

  .do_delete <- function() {
    if (identical(st$engine, "local")) {
      if (is.null(st$job_dir)) return()
      unlink(st$job_dir, recursive = TRUE, force = TRUE)
      shiny::showNotification("已清空本机任务目录（已载入的数据不受影响）。",
                              type = "message", duration = 5)
      return()
    }
    if (is.null(st$job_id) || isTRUE(st$remote_deleted)) return()
    del <- og_task_delete(st$job_id, st$cfg)
    if (isTRUE(del$ok)) {
      st$remote_deleted <- TRUE
      shiny::showNotification("已删除远端任务目录（本地结果仍可载入）。",
                              type = "message", duration = 5)
    } else {
      shiny::showNotification(paste0("删除失败：", del$error),
                              type = "error", duration = 8)
    }
  }
  shiny::observeEvent(input$og_delete, .do_delete())
  shiny::observeEvent(input$pg_delete, .do_delete())

  ## ---- 参考家族检索：结果表 / 序列下载（D4：只给下载，不接 ② / ③–⑧ 页）------
  .fam_dl <- function(id, fname) {
    output[[id]] <- shiny::downloadHandler(
      filename = function() fname,
      content  = function(file) {
        p <- if (!is.null(st$job_dir))
          file.path(st$job_dir, "Results_family", fname) else ""
        if (nzchar(p) && file.exists(p)) {
          file.copy(p, file, overwrite = TRUE)
        } else {
          writeLines("（结果文件不存在，请先跑完参考家族检索）", file, useBytes = TRUE)
        }
      },
      contentType = if (grepl("\\.faa$|\\.txt$", fname)) "text/plain"
                    else if (grepl("\\.json$", fname)) "application/json"
                    else "text/tab-separated-values"
    )
  }
  .fam_dl("og_dl_hits",         "hits.tsv")
  .fam_dl("og_dl_summary",      "summary.tsv")
  .fam_dl("og_dl_matrix",       "matrix.tsv")
  .fam_dl("og_dl_forward_only", "forward_only.tsv")
  .fam_dl("og_dl_fasta",        "hits_all.faa")
  .fam_dl("og_dl_methods",      "METHODS.txt")
  .fam_dl("og_dl_report",       "run_report.json")

  output$og_family_downloads <- shiny::renderUI({
    if (!identical(st$state, "done") || !identical(st$mode, "family") ||
        is.null(st$family)) {
      return(shiny::div(class = "syri-note syri-note-info",
        "参考家族检索完成后，这里会出现结果表与序列的下载按钮。"))
    }
    er <- st$engine_report %||% list()
    shiny::tagList(
      shiny::div(class = "syri-note syri-note-ok",
        sprintf("完成：%d 条参考蛋白 × %d 个基因组，命中 %d 个基因（基因 × 参考成员关系 %d 条：strict %d / family %d），仅正向命中 %d 条。",
                length(er$ref_ids %||% list()), as.integer(er$n_genomes %||% 0),
                as.integer(er$n_hit_total %||% 0),
                as.integer(er$n_pair_total %||% 0),
                as.integer(er$n_strict_total %||% 0),
                as.integer(er$n_family_total %||% 0),
                as.integer(er$n_forward_only_total %||% 0))),
      shiny::div(class = "pg-btn-row",
        shiny::downloadButton("og_dl_hits", "hits.tsv",
          class = "btn-sm btn-outline-primary"),
        shiny::downloadButton("og_dl_summary", "summary.tsv",
          class = "btn-sm btn-outline-primary"),
        shiny::downloadButton("og_dl_matrix", "matrix.tsv",
          class = "btn-sm btn-outline-primary"),
        shiny::downloadButton("og_dl_forward_only", "forward_only.tsv",
          class = "btn-sm btn-outline-primary"),
        shiny::downloadButton("og_dl_fasta", "hits_all.faa",
          class = "btn-sm btn-outline-primary"),
        shiny::downloadButton("og_dl_methods", "METHODS.txt",
          class = "btn-sm btn-outline-secondary"),
        shiny::downloadButton("og_dl_report", "run_report.json",
          class = "btn-sm btn-outline-secondary"))
    )
  })

  .fam_tbl <- function(x) {
    if (is.null(x) || !NROW(x)) {
      d <- data.frame(x = "暂无结果（先跑完参考家族检索）",
                      stringsAsFactors = FALSE)
      names(d) <- "提示"
      return(d)
    }
    x
  }
  output$og_family_summary <- DT::renderDT({
    DT::datatable(.fam_tbl(if (is.null(st$family)) NULL else st$family$summary),
      rownames = FALSE, options = list(dom = "t", pageLength = 20, scrollX = TRUE))
  })
  output$og_family_hits <- DT::renderDT({
    DT::datatable(.fam_tbl(if (is.null(st$family)) NULL else st$family$hits),
      rownames = FALSE, options = list(dom = "t", pageLength = 25, scrollX = TRUE))
  })
  output$og_family_matrix <- DT::renderDT({
    DT::datatable(.fam_tbl(if (is.null(st$family)) NULL else st$family$matrix),
      rownames = FALSE, options = list(dom = "t", pageLength = 20, scrollX = TRUE))
  })
  output$og_family_methods <- shiny::renderText({
    if (is.null(st$family)) return("参考家族检索完成后，这里显示 METHODS.txt 全文。")
    st$family$methods %||% ""
  })

  ## ---- HMMER 基因家族鉴定（阶段 F）------------------------------------------
  ## 完全独立的子模块：用自己的 input id（hm_*）、自己的 reactiveValues、
  ## 自己的后台任务目录；这里不传 rv，也不读取上面的 st。
  ## 传 rv：HMMER 完成时把结果指针挂到共享 rv，② 数据页才能取到最近一次结果
  hmmer_server(input, output, session, rv = rv)
}
