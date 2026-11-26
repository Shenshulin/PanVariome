## =============================================================================
##  server.R  --  syri_suite 服务端
##  A 统一过滤（类型+长度）  B 基因查询/看板（SQLite）  C 全景分析（实时读 .out）
## =============================================================================

server <- function(input, output, session) {

  ## ======================================================================
  ##  A. 统一：变异类型 + 长度过滤（两套功能共用）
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
                      "尚未勾选任何类型。")
    } else {
      shiny::tags$div(class = "text-muted", style = "font-size:0.8rem; margin-top:4px;",
                      sprintf("已勾选 %d 个类型。", n))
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
                             "当前不过滤。"))
    }
    lim <- len_lim()
    if (lim$hi < lim$lo) {
      return(shiny::tags$div(class = "text-danger", style = "font-size:0.78rem;",
                             "最大长度小于最小长度，区间为空。"))
    }
    lb <- len_by_file()
    if (is.null(lb) || !length(lb)) {
      return(shiny::tags$div(class = "text-muted", style = "font-size:0.78rem;",
                             "尚未扫描到数据。"))
    }
    r <- syri_len_retained(lb, lim$lo, lim$hi)
    pct <- if (r[["total"]] > 0) 100 * r[["kept"]] / r[["total"]] else 0
    shiny::tags$div(style = "font-size:0.78rem;",
      shiny::tags$div(class = if (r[["kept"]] > 0) "text-success" else "text-danger",
        sprintf("区间内 %s / %s 条（%.1f%%）",
                formatC(r[["kept"]], format = "d", big.mark = ","),
                formatC(r[["total"]], format = "d", big.mark = ","), pct)))
  })

  ## ======================================================================
  ##  B. 「应用过滤到看板」的快照
  ##     看板不跟勾选实时变，点按钮才重算（侧栏已写明这一点）
  ## ======================================================================
  filter_applied <- shiny::reactiveVal(list(types = GB_ALL_TYPES, len_min = NULL, len_max = NULL))
  shiny::observeEvent(input$apply_filter, {
    filter_applied(list(types = sv_types(), len_min = len_min(), len_max = len_max()))
  })

  ## ======================================================================
  ##  C. 上传自有数据（实时读 .out）
  ## ======================================================================
  scan_data <- shiny::reactiveVal(list())
  scan_meta <- shiny::reactiveVal(list(state = "idle", n = 0L, when = NULL, dir = ""))
  upload_dir  <- shiny::reactiveVal(NULL)

  ## 上传 .out：拷到临时工作目录，再触发扫描
  shiny::observeEvent(input$out_files, {
    files <- input$out_files
    if (is.null(files) || !nrow(files)) {
      upload_dir(NULL); scan_data(list())
      scan_meta(list(state = "idle", n = 0L, when = NULL, dir = ""))
      return(invisible(NULL))
    }
    d <- file.path(tempdir(), "syri_upload")
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    unlink(list.files(d, full.names = TRUE, recursive = TRUE), force = TRUE)
    for (i in seq_len(nrow(files))) {
      nm <- basename(files$name[i])
      file.copy(files$datapath[i], file.path(d, nm), overwrite = TRUE)
    }
    upload_dir(d)
  })

  shiny::observeEvent(upload_dir(), {
    d <- upload_dir()
    if (is.null(d) || !nzchar(d) || !dir.exists(d)) {
      scan_data(list()); scan_meta(list(state = "idle", n = 0L, when = NULL, dir = ""))
      return(invisible(NULL))
    }
    fs <- syri_find_files(d, "\\.out$", recursive = FALSE)
    if (!length(fs)) {
      scan_data(list()); scan_meta(list(state = "empty", n = 0L, when = Sys.time(), dir = d))
      return(invisible(NULL))
    }
    shiny::withProgress(message = "正在解析上传的 .out 文件…", value = 0, {
      res <- vector("list", length(fs))
      for (i in seq_along(fs)) {
        shiny::setProgress(value = (i - 1) / length(fs), detail = basename(fs[i]))
        res[[i]] <- syri_scan_file(fs[i], use_cache = FALSE)
        shiny::setProgress(value = i / length(fs), detail = basename(fs[i]))
      }
      ok <- vapply(res, function(x) isTRUE(x$ok), logical(1))
      if (any(ok)) {
        ss <- vapply(res, function(x) x$sample, character(1))
        ss[ok] <- make.unique(ss[ok])
        for (i in seq_along(res)) res[[i]]$sample <- ss[i]
      }
      scan_data(res)
      scan_meta(list(state = "done", n = length(fs), when = Sys.time(), dir = d))
    })
  }, ignoreNULL = FALSE)

  ok_results <- shiny::reactive(Filter(function(x) isTRUE(x$ok), scan_data()))
  totals     <- shiny::reactive(syri_grand_totals(scan_data()))
  long_types <- shiny::reactive(syri_bind_types(scan_data()))
  len_summ   <- shiny::reactive(syri_bind_lensummary(scan_data()))
  sample_choices <- shiny::reactive(unique(vapply(ok_results(), function(x) x$sample, character(1))))

  shiny::observeEvent(scan_data(), {
    ss <- sample_choices()
    ## 侧栏「参与绘图的文件」跟着数据走（上传或载入示例数据都会重设）
    shiny::updateSelectizeInput(session, "samples", choices = ss, selected = ss, server = TRUE)
    shiny::updateSelectInput(session, "detail_sample", choices = ss,
                             selected = if (length(ss)) ss[1] else character(0))
  })

  sel_results <- shiny::reactive({
    res <- ok_results()
    s <- input$samples
    if (!is.null(s) && length(s)) res <- Filter(function(x) x$sample %in% s, res)
    res
  })
  sel_samples <- shiny::reactive(vapply(sel_results(), function(x) x$sample, character(1)))

  output$upload_note <- shiny::renderUI({
    m <- scan_meta()
    msg <- switch(m$state,
      idle  = list(cls = "text-muted",   txt = "尚未上传 .out 文件。"),
      empty = list(cls = "text-warning", txt = "未找到匹配的 .out 文件。"),
      done  = list(cls = "text-success", txt = sprintf("已解析 %d 个文件。", m$n)),
      demo  = list(cls = "text-muted",   txt = "当前是示例数据；选择文件上传后会替换掉它。"),
      list(cls = "text-muted", txt = ""))
    nfail <- sum(!vapply(scan_data(), function(x) isTRUE(x$ok), logical(1)))
    shiny::tagList(
      shiny::tags$div(class = msg$cls, style = "font-size:0.85rem; font-weight:600;", msg$txt),
      if (nfail > 0) shiny::tags$div(class = "text-danger", style = "font-size:0.8rem;",
                                     sprintf("%d 个文件读取失败。", nfail))
    )
  })

  fmt_int <- function(x) formatC(as.numeric(x), format = "d", big.mark = ",")
  output$vb_files   <- shiny::renderText(fmt_int(totals()$n_files))
  output$vb_records <- shiny::renderText(fmt_int(totals()$n_records))
  output$vb_sr      <- shiny::renderText(fmt_int(totals()$SR))
  output$vb_al      <- shiny::renderText(fmt_int(totals()$AL))
  output$vb_shv     <- shiny::renderText(fmt_int(totals()$ShV))
  output$vb_notal   <- shiny::renderText(fmt_int(totals()$NOTAL))
  output$vb_snp     <- shiny::renderText(fmt_int(totals()$n_snp))

  output$files_note <- shiny::renderUI({
    m <- scan_meta()
    if (identical(m$state, "done")) {
      n_snp <- totals()$n_snp
      shiny::tagList(
        shiny::tags$p(class = "text-muted", style = "font-size:0.85rem;",
          sprintf("在 %s 下共识别到 %d 个文件。", m$dir, m$n)),
        if (n_snp > 0) shiny::tags$p(class = "text-muted", style = "font-size:0.8rem;",
          sprintf(paste0("SNP（单碱基置换，长度恒为 1 bp）共 %s 条，已排除在分析范围外：",
                         "不计入下方的类型统计、可视化、索引库与基因查询，只在「SNP 已排除」和本表里计数。"),
                  formatC(n_snp, format = "d", big.mark = ",")))
      )
    } else NULL
  })

  output$tbl_files <- DT::renderDT({
    res <- scan_data()
    if (!length(res)) {
      return(DT::datatable(data.table::data.table(提示 = "未找到匹配的 .out 文件"),
                           rownames = FALSE, options = list(dom = "t")))
    }
    d <- data.table::rbindlist(lapply(res, function(x) data.table::data.table(
      样本 = x$sample, 文件 = x$file,
      大小MB = if (length(x$size_mb) && is.finite(x$size_mb)) as.numeric(x$size_mb) else NA_real_,
      记录数 = x$n_records,
      SNP = if (is.null(x$n_snp)) 0L else as.integer(x$n_snp),
      修改时间 = if (length(x$mtime) && !is.na(x$mtime)) format(x$mtime, "%Y-%m-%d %H:%M") else "-",
      状态 = if (isTRUE(x$ok)) "成功" else paste0("失败：", x$message),
      读自缓存 = if (isTRUE(x$from_cache)) "是" else "否")), use.names = TRUE, fill = TRUE)
    data.table::setnames(d, "记录数", "记录数（不含 SNP）")
    DT::datatable(d, rownames = FALSE,
      options = list(pageLength = 25, dom = "tip", order = list(list(3, "desc"))))
  })

  counts_wide <- shiny::reactive({
    lt <- long_types()
    if (is.null(lt) || !nrow(lt)) return(NULL)
    w <- syri_type_matrix(lt)
    if (is.null(w) || !nrow(w)) return(NULL)
    w[, 说明 := unname(SYRI_TYPE_LABEL[as.character(Type)])]
    front <- c("Class", "Type", "说明")
    data.table::setcolorder(w, c(front, setdiff(names(w), front)))
    w
  })
  output$tbl_counts <- DT::renderDT({
    w <- counts_wide()
    if (is.null(w)) {
      return(DT::datatable(data.table::data.table(提示 = "尚未扫描到数据"),
                           rownames = FALSE, options = list(dom = "t")))
    }
    DT::datatable(w, rownames = FALSE,
      options = list(pageLength = 25, dom = "tip", scrollX = TRUE))
  })
  output$dl_counts <- shiny::downloadHandler(
    filename = function() paste0("syri_type_counts_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      w <- counts_wide()
      if (is.null(w)) w <- data.table::data.table(提示 = "无数据")
      data.table::fwrite(w, file, bom = TRUE)
    })

  output$tbl_len <- DT::renderDT({
    sl <- len_summ()
    if (is.null(sl) || !nrow(sl)) {
      return(DT::datatable(data.table::data.table(提示 = "尚未扫描到数据"),
                           rownames = FALSE, options = list(dom = "t")))
    }
    d <- sl[order(-N)]
    d[, 说明 := unname(SYRI_TYPE_LABEL[as.character(Type)])]
    data.table::setcolorder(d, c("Sample", "Class", "Type", "说明",
                                 "N", "Min", "Q1", "Median", "Q3", "Max", "TotalBp"))
    DT::datatable(d, rownames = FALSE, options = list(pageLength = 20, dom = "tip", scrollX = TRUE))
  })

  stack_data <- shiny::reactive({
    if (!len_filtering()) {
      d <- long_types()
      if (is.null(d)) return(NULL)
      return(d[Sample %in% sel_samples()])
    }
    lim <- len_lim()
    syri_count_by_length(len_by_file(), sv_types(), lim$lo, lim$hi)
  })

  plot_stack_obj <- shiny::reactive({
    lim <- len_lim()
    shiny::validate(
      shiny::need(lim$hi >= lim$lo, "最大长度不能小于最小长度。"),
      shiny::need(length(sv_types()) > 0L, "请至少勾选一个变异类型。"))
    d <- stack_data()
    shiny::validate(shiny::need(!is.null(d) && nrow(d) > 0,
      if (len_filtering()) "当前长度区间内没有符合条件的变异，请放宽区间。"
      else "尚未扫描到数据，请先在左侧选择包含 SYRI .out 的目录。"))
    syri_plot_type_stack(d, sv_types(),
      mode = if (is.null(input$bar_mode)) "stack" else input$bar_mode,
      show_labels = isTRUE(input$bar_labels), extra_sub = len_label())
  })
  output$plot_stack <- shiny::renderPlot({ plot_stack_obj() }, res = 96)
  output$dl_stack_svg <- shiny::downloadHandler(
    filename = function() paste0("syri_type_stack_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".svg"),
    content = function(file) {
      p <- tryCatch(plot_stack_obj(), error = function(e) NULL)
      if (is.null(p)) .syri_save_svg_placeholder(file, "当前条件下没有可绘制的数据")
      else .syri_save_svg(p, file, width = 10, height = 5.8)
    })

  len_by_file <- shiny::reactive({
    res <- sel_results()
    if (!length(res)) return(NULL)
    ## 示例数据：长度向量早在建库时存成 RDS（0.12 MB，裁剪后），读它是毫秒级
    if (isTRUE(demo_on()) && file.exists(GB_LEN_RDS)) {
      all <- gb_load_lengths(GB_LEN_RDS)
      if (!is.null(all)) {
        d <- all[names(all) %in% sel_samples()]
        if (length(d)) return(d)
      }
    }
    shiny::withProgress(message = "正在读取长度数据…", value = 0, {
      out <- vector("list", length(res))
      for (i in seq_along(res)) {
        shiny::setProgress(value = i / length(res), detail = res[[i]]$sample)
        out[[i]] <- syri_read_lengths(res[[i]]$path)
      }
      names(out) <- vapply(res, function(x) x$sample, character(1))
      out
    })
  })

  density_res <- shiny::reactive({
    nobs <- function(msg) list(data = NULL, n_by_type = numeric(0), skipped = character(0), msg = msg)
    lim <- len_lim()
    if (lim$hi < lim$lo) return(nobs("最大长度不能小于最小长度。"))
    d <- len_by_file()
    if (is.null(d) || !length(d)) return(nobs("尚未扫描到数据"))
    syri_length_density_data(d, sv_types(),
      adjust = if (is.null(input$dens_adjust)) 1 else as.numeric(input$dens_adjust),
      lo = lim$lo, hi = lim$hi)
  })

  plot_density_obj <- shiny::reactive({
    res <- density_res()
    shiny::validate(shiny::need(!is.null(res$data), res$msg))
    syri_plot_density_from_data(res,
      facet = TRUE, fill_area = isTRUE(input$dens_fill),
      extra_sub = len_label())
  })
  output$plot_density <- shiny::renderPlot({ plot_density_obj() }, res = 96)
  output$dl_density_svg <- shiny::downloadHandler(
    filename = function() paste0("syri_length_density_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".svg"),
    content = function(file) {
      p <- tryCatch(plot_density_obj(), error = function(e) NULL)
      if (is.null(p)) .syri_save_svg_placeholder(file, "当前条件下没有可估计密度的变异")
      else .syri_save_svg(p, file, width = 10, height = 5.8)
    })

  plot_counts_wide <- shiny::reactive({
    d <- stack_data()
    if (is.null(d) || !nrow(d)) return(NULL)
    d <- d[Type %in% sv_types()]
    if (!nrow(d)) return(NULL)
    w <- syri_type_matrix(d)
    if (is.null(w) || !nrow(w)) return(NULL)
    w[, 说明 := unname(SYRI_TYPE_LABEL[as.character(Type)])]
    front <- c("Class", "Type", "说明")
    data.table::setcolorder(w, c(front, setdiff(names(w), front)))
    w
  })
  output$plot_counts_note <- shiny::renderUI({
    lim <- len_lim()
    msg <- if (!len_filtering()) "当前未启用长度过滤。"
           else if (is.finite(lim$hi)) sprintf("已按长度过滤：%s \u2013 %s bp。", format(lim$lo, big.mark=","), format(lim$hi, big.mark=","))
           else sprintf("已按长度过滤：\u2265 %s bp。", format(lim$lo, big.mark=","))
    shiny::tags$p(class = "text-muted", style = "font-size:0.85rem;", msg)
  })
  output$tbl_plot_counts <- DT::renderDT({
    w <- plot_counts_wide()
    if (is.null(w)) {
      return(DT::datatable(data.table::data.table(提示 = "当前条件下没有数据"),
                           rownames = FALSE, options = list(dom = "t")))
    }
    DT::datatable(w, rownames = FALSE, options = list(pageLength = 25, dom = "tip", scrollX = TRUE))
  })
  output$dl_plot_counts <- shiny::downloadHandler(
    filename = function() paste0("syri_plot_type_counts_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      w <- plot_counts_wide()
      if (is.null(w)) w <- data.table::data.table(提示 = "无数据")
      data.table::fwrite(w, file, bom = TRUE)
    })

  output$plot_density_note <- shiny::renderUI({
    res <- density_res()
    if (is.null(res$data)) return(shiny::tags$p(class = "text-muted", style = "font-size:0.85rem;", res$msg))
    d <- res$data
    shiny::tags$p(class = "text-muted", style = "font-size:0.85rem;",
      sprintf("共 %s 行 = %d 个类型 × %d 个文件 × 每条曲线 512 个采样点。",
              formatC(nrow(d), format = "d", big.mark = ","),
              length(unique(d$Type)), length(unique(d$Sample))))
  })
  output$tbl_plot_density <- DT::renderDT({
    res <- density_res()
    if (is.null(res$data)) return(data.frame(提示 = "当前条件下没有可估计密度的变异", check.names = FALSE))
    as.data.frame(res$data)
  }, server = TRUE, rownames = FALSE, options = list(pageLength = 15, dom = "tip", scrollX = TRUE))
  output$dl_plot_density <- shiny::downloadHandler(
    filename = function() paste0("syri_length_density_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      res <- density_res()
      if (is.null(res$data)) data.table::fwrite(data.table::data.table(提示 = "无数据"), file, bom = TRUE)
      else data.table::fwrite(res$data, file, bom = TRUE)
    })

  detail_data <- shiny::eventReactive(input$detail_load, {
    ss <- input$detail_sample
    shiny::req(ss)
    hit <- Filter(function(x) x$sample == ss, ok_results())
    shiny::req(length(hit) > 0)
    cls <- input$detail_classes
    if (is.null(cls) || !length(cls)) cls <- c("SR", "AL", "NOTAL")
    ## 示例数据没有 .out 文件：明细从索引库的 sv_detail 表读，
    ## 那正是当初建库时从 .out 抄进去的同一份内容（含 AL 比对块与 NOTAL）。
    if (isTRUE(demo_on())) {
      con <- con_b()
      shiny::req(!is.null(con))
      return(gb_detail(con, ss, classes = cls))
    }
    shiny::withProgress(message = "正在读取明细数据…", value = 0.35, {
      d <- syri_read_detail_filtered(hit[[1]]$path, classes = cls, use_cache = TRUE)
      shiny::setProgress(1); d
    })
  })
  output$detail_note <- shiny::renderUI({
    if (is.null(input$detail_load) || input$detail_load == 0) {
      return(shiny::tags$p(class = "text-muted", style = "font-size:0.85rem;",
        if (isTRUE(demo_on()))
          "明细按需加载（读示例索引库的 sv_detail 表），已加载过的结果会缓存。"
        else
          "明细需要读取整个 .out 文件，故设为按需加载；已加载过的结果会缓存。"))
    }
    d <- detail_data()
    shiny::tags$p(class = "text-muted", style = "font-size:0.85rem;",
      sprintf("共 %s 条记录（文件：%s）。", formatC(nrow(d), format = "d", big.mark = ","), input$detail_sample))
  })
  output$tbl_detail <- DT::renderDT({
    if (is.null(input$detail_load) || input$detail_load == 0) {
      return(data.frame(提示 = "点击「加载明细」后显示", check.names = FALSE))
    }
    as.data.frame(detail_data())
  }, server = TRUE, rownames = FALSE,
     options = list(pageLength = 15, dom = "tip", scrollX = TRUE))
  output$dl_detail <- shiny::downloadHandler(
    filename = function() paste0("syri_detail_",
      if (is.null(input$detail_sample)) "sample" else input$detail_sample,
      "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      if (is.null(input$detail_load) || input$detail_load == 0) {
        data.table::fwrite(data.table::data.table(提示 = "尚未加载明细"), file, bom = TRUE)
      } else data.table::fwrite(detail_data(), file, bom = TRUE)
    })

  ## ---- 基因组注释 ----
  out_chrs <- shiny::reactive({
    res <- ok_results()
    if (!length(res)) return(character(0))
    z <- unique(unlist(lapply(res, function(x) unique(as.character(x$by_chr$ChrA)))))
    sort(setdiff(z, SYRI_UNPLACED))
  })

  ## GFF3 来自上传（可选）；没上传时 gff_data() 为 NULL，基因注释相关功能给提示
  gff_data <- shiny::reactive({
    ## 示例数据自带参考注释（syri_out/Bna_ZS11.gff3），不用用户再传一遍
    if (isTRUE(demo_on())) {
      gf <- gb_demo_gff()
      if (length(gf)) return(syri_read_gff(gf))
    }
    f <- input$gff_file
    if (is.null(f) || !nrow(f)) return(NULL)
    syri_read_gff(f$datapath[1])
  })

  output$gff_note <- shiny::renderUI({
    g <- gff_data()
    if (is.null(g)) {
      return(shiny::tags$p(class = "text-warning", style = "font-size:0.85rem;",
        "尚未上传 GFF3/GTF。只有「基因注释 / 指定基因集」需要它；",
        "做文件扫描、类型统计、可视化不需要注释文件。"))
    }
    if (!isTRUE(g$ok)) {
      return(shiny::tags$p(class = "text-danger", style = "font-size:0.85rem;",
        paste0("解析失败：", g$msg)))
    }
    oc <- out_chrs()
    matched  <- intersect(g$chr_levels, oc)
    only_gff <- setdiff(g$chr_levels, oc)
    only_out <- setdiff(oc, g$chr_levels)
    badge <- if (!length(matched)) "text-danger"
             else if (length(only_gff) || length(only_out)) "text-warning" else "text-success"
    n_of <- function(x) formatC(if (is.null(x)) 0L else nrow(x), format = "d", big.mark = ",")
    shiny::tagList(
      shiny::tags$div(style = "font-size:0.85rem;",
        sprintf("共 %s 行特征；基因 %s 个，CDS %s 段，5'UTR %s 段，3'UTR %s 段。",
                formatC(g$n_rows, format = "d", big.mark = ","),
                n_of(g$genes), n_of(g$cds), n_of(g$utr5), n_of(g$utr3))),
      shiny::tags$div(class = badge, style = "font-size:0.85rem;",
        sprintf("染色体匹配：GFF %d 条，.out %d 条，可对上 %d 条。",
                length(g$chr_levels), length(oc), length(matched))))
  })

  len_lim_ann <- shiny::debounce(len_lim, 600)
  annot_res <- shiny::eventReactive({
    list(input$annot_run, sv_types(), len_lim_ann(), input$promoter_up, sel_samples(), gff_data())
  }, {
    if (is.null(input$annot_run) || input$annot_run == 0) return(NULL)
    g <- gff_data()
    if (is.null(g) || !isTRUE(g$ok)) return(NULL)
    up <- input$promoter_up
    if (is.null(up) || is.na(up) || up < 1) up <- SYRI_PROMOTER_DEFAULT
    res <- sel_results()
    if (!length(res)) return(NULL)
    types <- sv_types()
    shiny::validate(shiny::need(length(types) > 0, "请先在左侧勾选至少一个变异类型。"))
    lim  <- len_lim_ann()
    filt <- syri_is_filtering(lim$lo, lim$hi)
    shiny::withProgress(message = "正在注释 SV 区域…", value = 0, {
      parts <- vector("list", length(res)); dropped <- 0L
      for (i in seq_along(res)) {
        shiny::setProgress(value = 0.7 * i / length(res), detail = res[[i]]$sample)
        ## 示例数据没有 .out：从索引库的 sv 表合成同构的位置表
        pos <- if (isTRUE(demo_on())) gb_demo_positions(con_b(), res[[i]]$sample)
               else syri_read_positions(res[[i]]$path)
        pos <- pos[Type %in% types]
        if (filt) pos <- pos[!is.na(Len) & Len >= lim$lo & Len <= lim$hi]
        if (!nrow(pos)) next
        pos[, Sample := res[[i]]$sample]
        a <- syri_annotate_sv(pos, g, upstream = up)
        if (is.null(a) || !nrow(a)) next
        nd <- attr(a, "n_dropped_no_coord")
        dropped <- dropped + if (is.null(nd)) 0L else as.integer(nd)
        parts[[i]] <- a
      }
      shiny::setProgress(1)
      a <- data.table::rbindlist(parts, use.names = TRUE, fill = TRUE)
      list(annot = a, dropped = dropped, promoter = up, filtered = filt,
           types = types, lo = lim$lo, hi = lim$hi,
           files = vapply(res, function(x) x$sample, character(1)))
    })
  }, ignoreNULL = FALSE)

  annot_data <- shiny::reactive({ tryCatch(annot_res(), error = function(e) NULL) })

  output$annot_note <- shiny::renderUI({
    if (is.null(gff_data())) {
      return(shiny::tags$p(class = "text-warning", style = "font-size:0.85rem;",
        "请先在上方上传 GFF3/GTF 注释文件。"))
    }
    if (is.null(input$annot_run) || input$annot_run == 0) {
      return(shiny::tags$p(class = "text-muted", style = "font-size:0.85rem;",
        "点「开始注释」后才会读取坐标并做区间重叠。之后改类型或长度过滤会自动重算。"))
    }
    if (!length(sv_types())) return(shiny::tags$p(class = "text-warning", style = "font-size:0.85rem;", "请先勾选至少一个变异类型。"))
    r <- annot_data()
    if (is.null(r)) return(shiny::tags$p(class = "text-muted", style = "font-size:0.85rem;", "正在重新注释…"))
    a <- r$annot
    if (is.null(a) || !nrow(a)) return(shiny::tags$p(class = "text-warning", style = "font-size:0.85rem;", "当前条件下没有可注释的变异。"))
    in_gene <- sum(as.character(a$Region) != "基因间")
    len_txt <- if (!r$filtered) "未做长度过滤"
               else if (is.finite(r$hi)) sprintf("长度 %s–%s bp", format(r$lo, big.mark=","), format(r$hi, big.mark=","))
               else sprintf("长度 ≥ %s bp", format(r$lo, big.mark=","))
    shiny::tagList(
      shiny::tags$div(style = "font-size:0.85rem;",
        sprintf("已注释 %s 条（%d 个文件）；落在基因内或启动子的 %s 条（%.2f%%）。",
                formatC(nrow(a), format="d", big.mark=","), length(r$files),
                formatC(in_gene, format="d", big.mark=","), 100*in_gene/nrow(a))),
      shiny::tags$div(class = "text-muted", style = "font-size:0.8rem;",
        sprintf("启动子上游 %s bp；类型：%s；%s。",
                format(r$promoter, big.mark=","), paste(r$types, collapse="/"), len_txt)))
  })

  region_summary <- shiny::reactive({
    a <- annot_data()$annot
    if (is.null(a) || !nrow(a)) return(NULL)
    syri_region_summary(a)
  })
  plot_region_obj <- shiny::reactive({
    s <- region_summary()
    shiny::validate(shiny::need(!is.null(s) && nrow(s) > 0, "尚无注释结果。请导入 GFF 并点「开始注释」。"))
    syri_plot_region_by_type(s,
      mode = if (isTRUE(input$annot_pct)) "percent" else "stack",
      drop_intergenic = isTRUE(input$annot_drop_ig),
      facet_by_sample = isTRUE(input$annot_facet))
  })
  output$plot_region <- shiny::renderPlot({ plot_region_obj() }, res = 96)
  output$dl_region_svg <- shiny::downloadHandler(
    filename = function() paste0("syri_sv_region_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".svg"),
    content = function(file) {
      p <- tryCatch(plot_region_obj(), error = function(e) NULL)
      if (is.null(p)) .syri_save_svg_placeholder(file, "尚无注释结果") else .syri_save_svg(p, file, 10, 4.8)
    })

  output$tbl_region <- DT::renderDT({
    s <- region_summary()
    if (is.null(s) || !nrow(s)) return(data.frame(提示 = "尚无注释结果", check.names = FALSE))
    w <- data.table::dcast(s, Region + Type ~ Sample, value.var = "N", fill = 0L)
    w[, Total := rowSums(.SD), .SDcols = setdiff(names(w), c("Region", "Type"))]
    as.data.frame(w[order(-Total)])
  }, server = TRUE, rownames = FALSE, options = list(pageLength = 20, dom = "tip", scrollX = TRUE))
  output$dl_region <- shiny::downloadHandler(
    filename = function() paste0("syri_region_summary_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      s <- region_summary()
      if (is.null(s)) s <- data.table::data.table(提示 = "无数据")
      data.table::fwrite(s, file, bom = TRUE)
    })

  annot_detail <- shiny::reactive({
    a <- annot_data()$annot
    if (is.null(a) || !nrow(a)) return(NULL)
    sel <- input$annot_region
    if (!is.null(sel) && length(sel)) a <- a[as.character(Region) %in% sel]
    if (!nrow(a)) return(NULL)
    cols <- c("Sample", "Region", "Gene", "Type", "ID", "ChrA", "StartA", "EndA", "TSS距离", "Len")
    data.table::setcolorder(a, intersect(cols, names(a)))
    a
  })
  output$annot_detail_note <- shiny::renderUI({
    d <- annot_detail()
    if (is.null(d)) return(NULL)
    tot <- annot_data()$annot
    shiny::tags$div(class = "text-muted", style = "font-size:0.85rem; padding-bottom:6px;",
      sprintf("筛选后 %s 行（全表 %s 行）。",
              formatC(nrow(d), format="d", big.mark=","),
              formatC(if (is.null(tot)) 0L else nrow(tot), format="d", big.mark=",")))
  })
  output$tbl_annot <- DT::renderDT({
    d <- annot_detail()
    if (is.null(d) || !nrow(d)) return(data.frame(提示 = "尚无注释结果", check.names = FALSE))
    as.data.frame(d)
  }, server = TRUE, rownames = FALSE, options = list(pageLength = 15, dom = "tip", scrollX = TRUE))
  output$dl_annot <- shiny::downloadHandler(
    filename = function() paste0("syri_sv_annotation_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      d <- annot_detail()
      if (is.null(d)) d <- data.table::data.table(提示 = "无数据")
      data.table::fwrite(d, file, bom = TRUE)
    })

  ## ---- 指定基因集 × SV 重叠 ----
  gene_ids <- shiny::reactive(syri_parse_gene_ids(input$gene_set))
  gene_res <- shiny::eventReactive({
    list(input$gene_run, annot_data(), gff_data(), input$promoter_up)
  }, {
    if (is.null(input$gene_run) || input$gene_run == 0) return(NULL)
    g <- gff_data()
    if (is.null(g) || !isTRUE(g$ok)) return(NULL)
    ids <- gene_ids()
    shiny::validate(shiny::need(length(ids) > 0, "\u8bf7\u5148\u7c98\u8d34\u81f3\u5c11\u4e00\u4e2a\u57fa\u56e0 ID\u3002"))
    a <- annot_data()$annot
    shiny::validate(shiny::need(!is.null(a) && nrow(a) > 0,
      "\u8bf7\u5148\u70b9\u300c\u5f00\u59cb\u6ce8\u91ca\u300d\uff0c\u672c\u529f\u80fd\u590d\u7528\u540c\u4e00\u6279 SV\u3002"))
    up <- input$promoter_up
    if (is.null(up) || is.na(up) || up < 1) up <- SYRI_PROMOTER_DEFAULT
    shiny::withProgress(message = "\u6b63\u5728\u8ba1\u7b97\u57fa\u56e0\u4e0e SV \u7684\u91cd\u53e0\u2026", value = 0.5, {
      r <- syri_gene_sv_overlap(a, g$genes, ids, upstream = up)
      shiny::setProgress(1); r
    })
  }, ignoreNULL = FALSE)

  output$geneset_note <- shiny::renderUI({
    if (is.null(input$gene_run) || input$gene_run == 0) {
      return(shiny::tags$div(class = "text-muted", style = "font-size:0.85rem;",
        "\u8f93\u5165\u57fa\u56e0 ID \u540e\u70b9\u300c\u5206\u6790\u91cd\u53e0\u300d\u3002"))
    }
    ids <- gene_ids()
    if (!length(ids)) return(shiny::tags$div(class = "text-warning", style = "font-size:0.85rem;", "\u8bf7\u5148\u7c98\u8d34\u81f3\u5c11\u4e00\u4e2a\u57fa\u56e0 ID\u3002"))
    r <- tryCatch(gene_res(), error = function(e) NULL)
    if (is.null(r)) return(shiny::tags$div(class = "text-muted", style = "font-size:0.85rem;", "\u6b63\u5728\u91cd\u7b97\u2026"))
    hit <- if (is.null(r$summary)) 0L else sum(r$summary$n_SV > 0L)
    shiny::tagList(
      shiny::tags$div(style = "font-size:0.85rem;",
        sprintf("\u8f93\u5165 %d \u4e2a\u57fa\u56e0 ID\uff1b\u627e\u5230 %d \u4e2a\uff0c\u5176\u4e2d %d \u4e2a\u6709 SV \u91cd\u53e0\u3002",
                length(ids), r$n_found, hit)),
      if (r$n_missing > 0) shiny::tags$div(class = "text-warning", style = "font-size:0.8rem;",
        sprintf("\u672a\u627e\u5230\uff1a%s", paste(utils::head(r$missing, 8), collapse = ", "))))
  })

  output$plot_gene_overlap <- shiny::renderPlot({
    r <- gene_res()
    shiny::validate(shiny::need(!is.null(r), "\u5c1a\u672a\u5206\u6790\u3002"))
    syri_plot_gene_overlap(r$detail)
  }, res = 96)
  output$dl_geneset_svg <- shiny::downloadHandler(
    filename = function() paste0("syri_gene_overlap_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".svg"),
    content = function(file) {
      p <- tryCatch(syri_plot_gene_overlap(gene_res()$detail), error = function(e) NULL)
      if (is.null(p)) .syri_save_svg_placeholder(file, "No overlapping SVs to plot")
      else .syri_save_svg(p, file, width = 11, height = 5.5)
    })

  output$tbl_gene_summary <- DT::renderDT({
    r <- gene_res()
    if (is.null(r) || is.null(r$summary) || !nrow(r$summary)) return(data.frame(提示 = "尚无结果", check.names = FALSE))
    as.data.frame(r$summary)
  }, server = TRUE, rownames = FALSE, options = list(pageLength = 20, dom = "tip", scrollX = TRUE))
  output$dl_gene_summary <- shiny::downloadHandler(
    filename = function() paste0("syri_gene_overlap_summary_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      r <- gene_res()
      d <- if (is.null(r)) NULL else r$summary
      if (is.null(d)) d <- data.table::data.table(提示 = "无数据")
      data.table::fwrite(d, file, bom = TRUE)
    })

  output$tbl_geneset_detail <- DT::renderDT({
    r <- gene_res()
    if (is.null(r) || is.null(r$detail) || !nrow(r$detail)) return(data.frame(提示 = "这些基因没有与任何 SV 重叠", check.names = FALSE))
    as.data.frame(r$detail)
  }, server = TRUE, rownames = FALSE, options = list(pageLength = 15, dom = "tip", scrollX = TRUE))
  output$dl_geneset_detail <- shiny::downloadHandler(
    filename = function() paste0("syri_gene_overlap_detail_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      r <- gene_res()
      d <- if (is.null(r)) NULL else r$detail
      if (is.null(d)) d <- data.table::data.table(提示 = "无数据")
      data.table::fwrite(d, file, bom = TRUE)
    })

  ## ======================================================================
  ##  D. 上传数据的现场索引 + 与模式 A 同构的看板 / 基因查询
  ##
  ##  上传的 .out 只有逐行记录，看板要「按样本 × 类型聚合」、基因查询要
  ##  「按区间检索」，都得有索引。做法与 db/gene_browser.db 完全一致
  ##  （同一个 gb_build_index），建完把连接交给共享的 gb_*_server，
  ##  于是两个模式下这些页面的代码就是一份。
  ## ======================================================================
  con_b    <- shiny::reactiveVal(NULL)
  idx_info <- shiny::reactiveVal(NULL)     # gb_build_index() 的返回

  .idx_token <- {
    tk <- tryCatch(session$token, error = function(e) "")
    if (is.null(tk) || !nzchar(tk)) paste0("p", Sys.getpid()) else tk
  }
  idx_dir <- file.path(GB_UPLOAD_INDEX_DIR, .idx_token)

  .close_index <- function() {
    ## isolate：本函数也会在会话结束回调里被调用，那里没有反应式上下文
    cur <- shiny::isolate(con_b())
    if (!is.null(cur)) {
      try(DBI::dbDisconnect(cur), silent = TRUE)
      con_b(NULL)
    }
    invisible(NULL)
  }
  .drop_index <- function(rm_file = TRUE) {
    .close_index()
    idx_info(NULL)
    if (isTRUE(rm_file)) try(unlink(idx_dir, recursive = TRUE), silent = TRUE)
    invisible(NULL)
  }
  ## 会话结束就把临时库删掉：几百 MB 不该留在用户机器上
  session$onSessionEnded(function() {
    .close_index()
    try(unlink(idx_dir, recursive = TRUE), silent = TRUE)
  })

  ## ======================================================================
  ##  D0. 示例数据（本机自带的油菜 15 个基因组）
  ##
  ##  载入 = 把预建库挂到 con_b + 用聚合表合成 scan_data（R/demo_data.R），
  ##  秒级完成，之后所有页签与上传数据走同一套代码：
  ##    · 文件扫描 / 类型统计 / 可视化 —— 合成自聚合表；明细 / 注释 —— 读 sv_detail / sv 表；
  ##    · 数据总看板 / 基因查询 —— 用 con_b 指向的预建库。
  ##  完全不碰 .out（示例数据本来就不带）、也不往磁盘写任何东西。
  ## ======================================================================
  demo_on   <- shiny::reactiveVal(FALSE)
  demo_note <- shiny::reactiveVal(NULL)    # 载入失败时的说明

  output$demo_status <- shiny::renderUI({
    if (!gb_demo_available()) {
      return(shiny::div(class = "syri-note syri-note-warn", shiny::icon("circle-info"),
        shiny::tags$span(sprintf(
          "没有找到随包分发的示例索引库：%s 不存在或不是有效的示例库。",
          normalizePath(GB_DB_PATH, winslash = "/", mustWork = FALSE)))))
    }
    err <- demo_note()
    if (!is.null(err)) {
      return(shiny::div(class = "syri-note syri-note-err", shiny::icon("circle-xmark"),
        shiny::tags$span(err)))
    }
    if (!isTRUE(demo_on())) {
      mb <- round(file.size(GB_DB_PATH) / 1024^2, 1)
      return(shiny::tags$div(class = "text-muted", style = "font-size:0.85rem;",
        sprintf("示例索引库已就绪（%.0f MB），尚未载入。", mb)))
    }
    ss <- sample_choices()
    shiny::tagList(
      shiny::div(class = "syri-note syri-note-ok", shiny::icon("circle-check"),
        shiny::tags$span(sprintf("示例数据已载入：%d 个样本 / %s 条记录。",
          length(ss),
          formatC(sum(vapply(ok_results(), function(x) x$n_records, numeric(1))),
                  format = "d", big.mark = ",")))),
      shiny::tags$div(class = "text-muted", style = "font-size:0.8rem;",
        "下面所有页签都可以直接用了；要换成自己的数据，在上传卡片里选文件即可。",
        "示例库裁掉了约 96% 的小变异，所以「基因查询」的侧翼窗口已自动放宽到 20 kb，",
        "默认 2 kb 在新口径下常常一条都命中不了。"))
  })

  shiny::observeEvent(input$load_demo_sv, {
    demo_note(NULL)
    if (!gb_demo_available()) {
      demo_note("没有可用的示例数据。")
      return(invisible(NULL))
    }
    con <- tryCatch(gb_open_db(GB_DB_PATH), error = function(e) e)
    if (inherits(con, "error")) {
      demo_note(paste0("打开示例索引库失败：", conditionMessage(con)))
      return(invisible(NULL))
    }
    out <- tryCatch(gb_demo_scan(con), error = function(e) e)
    if (inherits(out, "error") || !length(out)) {
      try(DBI::dbDisconnect(con), silent = TRUE)
      demo_note(paste0("读取示例数据失败：",
        if (inherits(out, "error")) conditionMessage(out) else "索引库里没有样本"))
      return(invisible(NULL))
    }

    .close_index()
    con_b(con)
    scan_data(out)
    scan_meta(list(state = "demo", n = length(out), when = Sys.time(), dir = gb_demo_dir()))
    upload_dir(NULL)

    ## 索引状态：示例数据自带库，直接用 meta 表里的统计
    mi <- tryCatch({
      m <- data.table::as.data.table(DBI::dbReadTable(con, "meta"))
      stats::setNames(as.list(m$value), m$key)
    }, error = function(e) list())
    num <- function(k) suppressWarnings(as.numeric(mi[[k]]))
    idx_info(list(ok = TRUE, demo = TRUE, db_path = GB_DB_PATH, elapsed = 0,
      n_samples  = if (is.null(num("n_samples")))  length(out) else num("n_samples"),
      n_total    = if (is.null(num("n_total_sv"))) 0 else num("n_total_sv"),
      n_genes    = if (is.null(num("n_genes")))    0 else num("n_genes"),
      n_shared   = if (is.null(num("n_shared_sv"))) 0 else num("n_shared_sv"),
      n_distinct = if (is.null(num("n_distinct_sv"))) 0 else num("n_distinct_sv"),
      n_snp      = if (is.null(num("n_snp"))) 0 else num("n_snp"),
      gff_ok     = length(gb_demo_gff()) > 0))

    demo_on(TRUE)
    ## 示例库按「5 类 + len≥10」裁过，SV 密度只有全量的约 1/36：
    ## 默认 ±2 kb 窗口经常一条都命中不了，看起来像坏了。载入时把侧翼窗口放到 20 kb，
    ## 「清除示例数据」时再恢复默认值（GB_DEFAULT_FLANK）。
    shiny::updateNumericInput(session, "b_flank", value = 20000L)
    showNotification(sprintf("已载入示例数据：%d 个基因组", length(out)),
                     type = "message", duration = 5)
    invisible(NULL)
  })

  shiny::observeEvent(input$clear_demo_sv, {
    demo_on(FALSE)
    demo_note(NULL)
    .drop_index(FALSE)
    scan_data(list())
    scan_meta(list(state = "idle", n = 0L, when = NULL, dir = ""))
    upload_dir(NULL)
    shiny::updateNumericInput(session, "b_flank", value = GB_DEFAULT_FLANK)
  })

  ## 换了上传文件，索引里的样本就对不上了 —— 直接作废，避免"面板写着 A、数据是 B"
  shiny::observeEvent(input$out_files, {
    demo_on(FALSE)
    .drop_index(TRUE)
  }, ignoreInit = TRUE)

  shiny::observeEvent(input$drop_index, {
    .drop_index(TRUE)
  })

  shiny::observeEvent(input$build_index, {
    ## 示例数据自带索引，不必也不该重建（示例数据没有 .out，重建也无从谈起）
    if (isTRUE(demo_on())) {
      showNotification("当前是示例数据，它自带的索引可以直接用；要分析自己的数据请先上传 .out。",
                       type = "message", duration = 6)
      return(invisible(NULL))
    }
    res <- ok_results()
    if (!length(res)) {
      idx_info(list(ok = FALSE, message = "还没有可用的 .out 文件：请先在上方上传。"))
      return(invisible(NULL))
    }
    paths <- vapply(res, function(x) as.character(x$path), character(1))
    smp   <- vapply(res, function(x) as.character(x$sample), character(1))
    g     <- gff_data()
    if (!is.null(g) && !isTRUE(g$ok)) g <- NULL

    .drop_index(TRUE)
    dir.create(idx_dir, recursive = TRUE, showWarnings = FALSE)
    dbp <- file.path(idx_dir, "session_index.db")

    out <- tryCatch(
      shiny::withProgress(message = "正在构建分析索引…", value = 0, {
        shiny::incProgress(0.01, detail = "读取 .out")
        r <- gb_build_index(paths, smp, dbp, gff = g,
          progress = function(frac, detail) {
            shiny::setProgress(value = max(0, min(1, frac)), detail = detail)
          })
        shiny::setProgress(1)
        r
      }),
      error = function(e) list(ok = FALSE, message = conditionMessage(e)))

    if (!isTRUE(out$ok)) {
      idx_info(out)
      return(invisible(NULL))
    }
    c2 <- tryCatch(DBI::dbConnect(RSQLite::SQLite(), dbp), error = function(e) NULL)
    if (is.null(c2)) {
      out$ok <- FALSE
      out$message <- "索引已生成但无法打开（可能磁盘空间不足）"
      idx_info(out)
      return(invisible(NULL))
    }
    con_b(c2)
    idx_info(out)
    ## 「最少出现在几个样本」的上限跟着实际样本数走
    try(shiny::updateNumericInput(session, "b_shared_min",
      max = max(2L, length(smp))), silent = TRUE)
    invisible(NULL)
  })

  output$index_status <- shiny::renderUI({
    inf <- idx_info()
    if (is.null(inf)) {
      return(shiny::tags$div(class = "text-muted", style = "font-size:0.85rem;",
        "尚未构建索引。没有索引时：文件扫描、类型统计、可视化、明细、基因注释照常可用；",
        "「数据总看板」与「基因查询」需要它。"))
    }
    if (!isTRUE(inf$ok)) {
      return(shiny::div(class = "syri-note syri-note-err", shiny::icon("circle-xmark"),
        shiny::tags$span(paste0("构建失败：", if (is.null(inf$message)) "未知原因" else inf$message))))
    }
    if (isTRUE(inf$demo)) {
      return(shiny::tagList(
        shiny::div(class = "syri-note syri-note-ok", shiny::icon("circle-check"),
          shiny::tags$span(sprintf("示例数据自带索引：%d 个样本 / %s 条记录 / %s 个基因（无需构建）",
                  inf$n_samples,
                  formatC(inf$n_total, format = "d", big.mark = ","),
                  formatC(inf$n_genes, format = "d", big.mark = ",")))),
        shiny::tags$div(class = "text-muted", style = "font-size:0.8rem;",
          sprintf("索引库 %s（%.0f MB），只读打开，不会修改。", inf$db_path, file.size(inf$db_path) / 1024^2)),
        shiny::tags$div(class = "text-muted", style = "font-size:0.8rem;",
          "口径：5 类结构变异（DEL / INS / DUP / INV / TRANS）且长度 ≥ 10 bp，",
          "与在线版示例数据完全一致。",
          "因此看板的「AL 比对块 / NOTAL 区」计数为 0 —— 变异表里没有这两类；",
          "而「结构变异明细」与「基因结构跨基因组对比」读的是全量保留的比对块与未比对区，不受裁剪影响。")))
    }
    shiny::tagList(
      shiny::div(class = "syri-note syri-note-ok", shiny::icon("circle-check"),
        shiny::tags$span(sprintf("索引就绪：%d 个样本 / %s 条记录 / %s 个基因（%.0f s，%.0f MB）",
                inf$n_samples,
                formatC(inf$n_total, format = "d", big.mark = ","),
                formatC(inf$n_genes, format = "d", big.mark = ","),
                inf$elapsed,
                if (file.exists(inf$db_path)) file.size(inf$db_path) / 1024^2 else 0))),
      shiny::tags$div(class = "text-muted", style = "font-size:0.8rem;",
        sprintf("共享 SV（≥2 样本）%s 条；不同 SV %s 条。现在可以打开「数据总看板」与「基因查询」了。",
                formatC(inf$n_shared, format = "d", big.mark = ","),
                formatC(inf$n_distinct, format = "d", big.mark = ","))),
      if (!is.null(inf$n_snp) && inf$n_snp > 0)
        shiny::tags$div(class = "text-muted", style = "font-size:0.8rem;",
          sprintf("已排除 SNP %s 条（单碱基置换，长度恒为 1 bp，不参与任何坐标/结构分析）—— 上面的记录数与库体积因此小了很多。",
                  formatC(inf$n_snp, format = "d", big.mark = ","))),
      if (!isTRUE(inf$gff_ok))
        shiny::tags$div(class = "text-warning", style = "font-size:0.8rem;",
          "本次没有可用的 GFF3，所以基因表是空的：「基因查询」与「基因结构对比」不可用；",
          "上传 GFF3 后重新构建索引即可。")
    )
  })

  ## 没建索引时，在看板 / 基因查询页顶部给出明确的下一步，而不是让用户对着一堆空图
  .b_gate_card <- function(title, msg) bslib::card(
    fill = FALSE, class = "border-warning",
    bslib::card_header(shiny::tags$span(
      shiny::icon("triangle-exclamation", class = "text-warning"), " ", title)),
    shiny::div(style = "padding:12px;",
      shiny::tags$p(class = "text-muted", style = "margin-bottom:0;", msg)))

  output$b_dash_gate <- shiny::renderUI({
    if (!is.null(con_b())) return(NULL)
    .b_gate_card("还没有分析索引",
      "「数据总看板」需要按坐标检索与聚合：请回到上方「分析索引」卡片点「构建分析索引」。")
  })
  output$b_gene_gate <- shiny::renderUI({
    if (!is.null(con_b())) return(NULL)
    .b_gate_card("还没有分析索引",
      paste0("「基因查询」需要按区间检索：请先构建分析索引；",
             "并且需要一份参考注释 GFF3（没有注释就不知道基因在哪里）。"))
  })

  ## 参考行的显示名：取上传 GFF 的文件名（去掉扩展名），没有就用「参考」
  ref_label <- function() {
    ## 示例数据的参考就是 Bna_ZS11.gff3，去掉 Bna_ 前缀给个干净的参考名
    if (isTRUE(demo_on())) {
      gf <- gb_demo_gff()
      if (length(gf)) {
        nm <- sub("\\.gz$", "", basename(gf), ignore.case = TRUE)
        nm <- sub("\\.(gff3|gff|gtf)$", "", nm, ignore.case = TRUE)
        nm <- sub("^Bna_", "", nm)
        if (nzchar(nm)) return(nm)
      }
    }
    f <- input$gff_file
    if (is.null(f) || !nrow(f)) return("参考")
    nm <- basename(as.character(f$name[1]))
    nm <- sub("\\.gz$", "", nm, ignore.case = TRUE)
    nm <- sub("\\.(gff3|gff|gtf)$", "", nm, ignore.case = TRUE)
    if (nzchar(nm)) nm else "参考"
  }

  gb_dashboard_server(input, output, session, p = "b_",
    con_r    = function() con_b(),
    filter_r = function() filter_applied())

  gb_gene_query_server(input, output, session, p = "b_",
    con_r      = con_b,
    types_r    = sv_types,
    len_min_r  = len_min,
    len_max_r  = len_max,
    samples_r  = sample_choices,
    ref_name_r = ref_label)

  ## ======================================================================
  ##  D. 泛基因组分析（独立模块，见 R/pg_module.R）
  ##     不复用上面的类型/长度过滤，自带一套数据与参数
  ## ======================================================================
  pg_server(input, output, session)
}
