## =============================================================================
##  server.R  --  syri_online 服务端（在线版：只有「已有油菜数据」一个数据源）
##  A 统一过滤（类型+长度）  B 基因查询/看板（SQLite）
##  C 类型统计 / 可视化 / 结构变异明细（SQLite + RDS）
##  D 泛基因组分析（R/pg_module.R）
##  本地版另有「上传自有数据」模式（实时读 .out + 现场建索引），在线版不含。
## =============================================================================

server <- function(input, output, session) {

  ## ======================================================================
  ##  A. 统一：变异类型 + 长度过滤
  ## ======================================================================

  shiny::observeEvent(input$types_all, {
    shiny::updateCheckboxGroupInput(session, "sv_types", selected = GB_ALL_TYPES)
  })
  shiny::observeEvent(input$set_struct_types, {
    shiny::updateCheckboxGroupInput(session, "sv_types", selected = GB_STRUCTURAL_TYPES)
  })
  shiny::observeEvent(input$types_default, {
    shiny::updateCheckboxGroupInput(session, "sv_types", selected = SYRI_DEFAULT_TYPES)
  })
  shiny::observeEvent(input$types_none, {
    shiny::updateCheckboxGroupInput(session, "sv_types", selected = character(0))
  })

  sv_types <- shiny::reactive({
    t <- input$sv_types
    if (is.null(t) || !length(t)) character(0) else as.character(t)
  })

  output$types_note <- shiny::renderUI({
    n <- length(sv_types())
    if (n == 0L) {
      shiny::tags$div(class = "text-danger", style = "font-size:0.8rem; margin-top:4px;",
                      "No variant types selected yet.")
    } else {
      shiny::tags$div(class = "text-muted", style = "font-size:0.8rem; margin-top:4px;",
                      sprintf("%d types selected.", n))
    }
  })

  len_min <- shiny::reactive({
    x <- input$len_min; if (is.null(x) || is.na(x)) NULL else as.numeric(x)
  })
  len_max <- shiny::reactive({
    x <- input$len_max; if (is.null(x) || is.na(x)) NULL else as.numeric(x)
  })

  len_lim <- shiny::reactive({
    lo <- len_min(); hi <- len_max()
    if (is.null(lo) || lo < 1) lo <- 1
    if (is.null(hi) || hi <= 0) hi <- Inf
    list(lo = lo, hi = hi)
  })
  len_filtering <- shiny::reactive({
    lim <- len_lim(); syri_is_filtering(lim$lo, lim$hi)
  })
  len_label <- shiny::reactive({
    if (!len_filtering()) return(NULL)
    lim <- len_lim()
    if (lim$hi < lim$lo) return(NULL)
    if (is.finite(lim$hi)) sprintf("length filtered to %s-%s bp",
        format(lim$lo, big.mark = ","), format(lim$hi, big.mark = ","))
    else sprintf("length \u2265 %s bp", format(lim$lo, big.mark = ","))
  })

  set_len <- function(lo, hi) {
    shiny::updateNumericInput(session, "len_min", value = lo)
    shiny::updateNumericInput(session, "len_max", value = hi)
  }
  shiny::observeEvent(input$len_all,   set_len(NA, NA))
  shiny::observeEvent(input$len_ge50,  set_len(50, NA))
  shiny::observeEvent(input$len_ge1k,  set_len(1000, NA))
  shiny::observeEvent(input$len_ge10k, set_len(10000, NA))

  output$len_note <- shiny::renderUI({
    if (!len_filtering()) {
      return(shiny::tags$div(class = "text-muted", style = "font-size:0.78rem;",
                             "No length filter applied."))
    }
    lim <- len_lim()
    if (lim$hi < lim$lo) {
      return(shiny::tags$div(class = "text-danger", style = "font-size:0.78rem;",
                             "Max length is smaller than min length; the range is empty."))
    }
    lb <- len_by_file_a()
    if (is.null(lb) || !length(lb)) {
      return(shiny::tags$div(class = "text-muted", style = "font-size:0.78rem;",
                             "Length data not loaded (length cache .len_by_file.rds is missing)."))
    }
    r <- syri_len_retained(lb, lim$lo, lim$hi)
    pct <- if (r[["total"]] > 0) 100 * r[["kept"]] / r[["total"]] else 0
    shiny::tags$div(style = "font-size:0.78rem;",
      shiny::tags$div(class = if (r[["kept"]] > 0) "text-success" else "text-danger",
        sprintf("%s / %s records in range (%.1f%%)",
                formatC(r[["kept"]], format = "d", big.mark = ","),
                formatC(r[["total"]], format = "d", big.mark = ","), pct)))
  })

  ## ======================================================================
  ##  B. 基因查询 / 数据总看板（走 SQLite）
  ## ======================================================================
  con <- if (gb_db_exists()) gb_open_db(GB_DB_PATH) else NULL
  onStop(function() if (!is.null(con)) try(DBI::dbDisconnect(con), silent = TRUE))
  db_ok <- shiny::reactive(!is.null(con))

  filter_applied <- shiny::reactiveVal(list(types = GB_ALL_TYPES, len_min = NULL, len_max = NULL))
  shiny::observeEvent(input$apply_filter, {
    filter_applied(list(types = sv_types(), len_min = len_min(), len_max = len_max()))
  })

  output$db_status <- shiny::renderUI({
    if (db_ok()) return(NULL)
    bslib::card(fill = FALSE, class = "border-warning", bslib::card_header(
      shiny::tags$span(shiny::icon("triangle-exclamation", class = "text-warning"), " Index database not found")),
      shiny::div(style = "padding:12px;",
        shiny::tags$p(class = "text-warning", style = "margin-bottom:6px;",
          sprintf("Index database not found: %s", normalizePath(GB_DB_PATH, mustWork = FALSE))),
        shiny::tags$p(class = "text-muted", style = "margin-bottom:0;",
          "The index ships with the release package (db/gene_browser.db plus the matching .len_by_file.rds);",
          "restore it from the package if it is missing, or set GB_DB_PATH to point elsewhere.")))
  })

  ## 全部样本名（来自聚合表，一行一个样本，开销可忽略）
  samples_a <- shiny::reactive({
    if (!db_ok()) return(character(0))
    sort(unique(as.character(
      data.table::as.data.table(DBI::dbReadTable(con, "agg_sample"))$sample)))
  })

  ## ---- 数据总看板 / 基因查询 -------------------------------------------------
  ## 这两块页面在「已有油菜数据」与「上传自有数据」下是同一份实现（R/gb_shared.R），
  ## 差别只有 con_r 指向哪个库。p = "" 保持历史 id 不变。
  gb_dashboard_server(input, output, session, p = "",
    con_r    = function() if (db_ok()) con else NULL,
    filter_r = function() filter_applied()) -> dash_a

  gb_gene_query_server(input, output, session, p = "",
    con_r      = function() if (db_ok()) con else NULL,
    types_r    = sv_types,
    len_min_r  = len_min,
    len_max_r  = len_max,
    samples_r  = samples_a,
    ref_name_r = function() "ZS11")

  ## ======================================================================
  ##  C. 分析视图：类型统计 / 可视化 / 结构变异明细（全走 SQLite/RDS，秒开）
  ## ======================================================================
  ## 参与绘图的样本 = 索引库里的 15 个样本
  analysis_samples <- shiny::reactive({ samples_a() })
  shiny::observe({
    ss <- analysis_samples()
    shiny::updateSelectizeInput(session, "samples", choices = ss, selected = ss, server = TRUE)
    shiny::updateSelectInput(session, "detail_sample_a", choices = ss,
                             selected = if (length(ss)) ss[1] else character(0))
  })

  ## 选中的样本（未选任何项视为全选）
  sel_samples_a <- shiny::reactive({
    s <- input$samples
    all <- analysis_samples()
    if (is.null(s) || !length(s)) return(all)
    intersect(s, all)
  })

  ## 类型计数长表（Sample / Class / Type / N），来自 SQLite 聚合
  type_long_a <- shiny::reactive({
    d <- dash_a()$type_chr
    if (is.null(d) || !nrow(d)) return(NULL)
    d[, .(N = sum(n)), by = .(Sample = sample, Class = class, Type = type)]
  })

  ## 类型统计矩阵
  counts_wide_a <- shiny::reactive({
    d <- type_long_a()
    if (is.null(d) || !nrow(d)) return(NULL)
    w <- syri_type_matrix(d)
    if (is.null(w) || !nrow(w)) return(NULL)
    w[, Description := unname(SYRI_TYPE_LABEL[as.character(Type)])]
    front <- c("Class", "Type", "Description")
    data.table::setcolorder(w, c(front, setdiff(names(w), front)))
    w
  })
  output$tbl_counts_a <- DT::renderDT({
    w <- counts_wide_a()
    if (is.null(w)) {
      return(DT::datatable(data.table::data.table(Note = "Index not built yet"),
                           rownames = FALSE, options = list(dom = "t")))
    }
    DT::datatable(w, rownames = FALSE,
      options = list(pageLength = 25, dom = "tip", scrollX = TRUE))
  })
  output$dl_counts_a <- shiny::downloadHandler(
    filename = function() paste0("syri_type_counts_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      w <- counts_wide_a()
      if (is.null(w)) w <- data.table::data.table(Note = "No data")
      data.table::fwrite(w, file, bom = TRUE)
    })

  ## 长度汇总表（已移除：Mode A 类型统计不再展示变异长度汇总）

  ## 堆叠柱状图数据：不过滤用 SQLite 聚合；按长度过滤用预存长度向量精确统计
  stack_data_a <- shiny::reactive({
    if (!len_filtering()) {
      d <- type_long_a()
      if (is.null(d) || !nrow(d)) return(NULL)
      d <- d[Sample %in% sel_samples_a()]
      return(d[Type %in% sv_types()])
    }
    lim <- len_lim()
    syri_count_by_length(len_by_file_a(), sv_types(), lim$lo, lim$hi)
  })
  plot_stack_a_obj <- shiny::reactive({
    shiny::validate(shiny::need(length(sv_types()) > 0L, "Please select at least one variant type."))
    d <- stack_data_a()
    shiny::validate(shiny::need(!is.null(d) && nrow(d) > 0,
      if (len_filtering()) "No variants match the current length range." else "No data yet."))
    syri_plot_type_stack(d, sv_types(),
      mode = if (is.null(input$bar_mode)) "stack" else input$bar_mode,
      show_labels = isTRUE(input$bar_labels), extra_sub = len_label())
  })
  output$plot_stack_a <- shiny::renderPlot({ plot_stack_a_obj() }, res = 96)
  output$dl_stack_a_svg <- shiny::downloadHandler(
    filename = function() paste0("syri_type_stack_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".svg"),
    content = function(file) {
      p <- tryCatch(plot_stack_a_obj(), error = function(e) NULL)
      if (is.null(p)) .syri_save_svg_placeholder(file, "No data") else .syri_save_svg(p, file, 10, 5.8)
    })

  ## 密度曲线：复用 syri_length_density_data，长度向量从预存 RDS 读取（秒开）
  len_by_file_a <- shiny::reactive({
    all <- gb_load_lengths(GB_LEN_RDS)
    if (is.null(all)) return(NULL)
    sel <- sel_samples_a()
    all[names(all) %in% sel]
  })
  density_res_a <- shiny::reactive({
    nobs <- function(msg) list(data = NULL, n_by_type = numeric(0),
                               skipped = character(0), msg = msg)
    lim <- len_lim()
    if (lim$hi < lim$lo) return(nobs("Max length cannot be smaller than min length."))
    d <- len_by_file_a()
    if (is.null(d) || !length(d)) return(nobs("Length data not loaded (rebuild the index first)"))
    syri_length_density_data(d, sv_types(),
      adjust = if (is.null(input$dens_adjust)) 1 else as.numeric(input$dens_adjust),
      lo = lim$lo, hi = lim$hi)
  })
  plot_density_a_obj <- shiny::reactive({
    res <- density_res_a()
    shiny::validate(shiny::need(!is.null(res$data), res$msg))
    syri_plot_density_from_data(res,
      facet = TRUE, fill_area = isTRUE(input$dens_fill),
      extra_sub = len_label())
  })
  output$plot_density_a <- shiny::renderPlot({ plot_density_a_obj() }, res = 96)
  output$dl_density_a_svg <- shiny::downloadHandler(
    filename = function() paste0("syri_length_density_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".svg"),
    content = function(file) {
      p <- tryCatch(plot_density_a_obj(), error = function(e) NULL)
      if (is.null(p)) .syri_save_svg_placeholder(file, "No data") else .syri_save_svg(p, file, 10, 5.8)
    })

  ## 结构变异明细：从 sv_detail 秒开
  ## 裁剪后 sv_detail 里只剩 SR（TRANS / DUP / INV），界面上也没有大类勾选框了，
  ## 所以这里直接固定取 SR。
  detail_data_a <- shiny::eventReactive(input$detail_load_a, {
    ss <- input$detail_sample_a
    shiny::req(ss)
    gb_detail(con, ss, "SR")
  })
  output$detail_note_a <- shiny::renderUI({
    if (is.null(input$detail_load_a) || input$detail_load_a == 0) {
      return(shiny::tags$p(class = "text-muted", style = "font-size:0.85rem;",
        "Read from the prebuilt index; loads instantly."))
    }
    d <- detail_data_a()
    shiny::tags$p(class = "text-muted", style = "font-size:0.85rem;",
      sprintf("%s records in total (samples: %s).",
              formatC(nrow(d), format = "d", big.mark = ","), input$detail_sample_a))
  })
  output$tbl_detail_a <- DT::renderDT({
    if (is.null(input$detail_load_a) || input$detail_load_a == 0) {
      return(data.frame(Note = "Click \"Load details\" to display", check.names = FALSE))
    }
    as.data.frame(detail_data_a())
  }, server = TRUE, rownames = FALSE,
     options = list(pageLength = 15, dom = "tip", scrollX = TRUE))
  output$dl_detail_a <- shiny::downloadHandler(
    filename = function() paste0("syri_detail_",
      if (is.null(input$detail_sample_a)) "sample" else input$detail_sample_a,
      "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      if (is.null(input$detail_load_a) || input$detail_load_a == 0) {
        data.table::fwrite(data.table::data.table(Note = "Details not loaded"), file, bom = TRUE)
      } else data.table::fwrite(detail_data_a(), file, bom = TRUE)
    })

  ## ======================================================================
  ##  D. 泛基因组分析（独立模块，见 R/pg_module.R）
  ##     不复用上面的类型/长度过滤，自带一套数据与参数
  ## ======================================================================
  pg_server(input, output, session)
}
