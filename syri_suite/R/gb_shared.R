## =============================================================================
##  gb_shared.R  --  「数据总看板」「基因查询」的共享 UI / 服务端实现
##
##  背景：两套数据源（预建库 db/gene_browser.db 与 上传后现场建库）用的是**同一套
##  表结构**（见 R/upload_index.R），所以页面与反应链不该写两份 —— 否则同一张图
##  在两个模式下的口径迟早会分叉。
##
##  做法：所有控件 id / output id 都由前缀 p 生成
##      p = ""    → 模式 A（已有油菜数据），id 与历史版本逐字一致
##      p = "b_"  → 模式 B（上传自有数据）
##  查询层只认「连接」：con_r() 给哪个库，页面就画哪个库。
##
##  注意：本文件在 global.R 里 source，早于 ui.R；里面的 UI 函数会用到 ui.R 定义的
##  .plot_card / .tbl_card / svg_btn / csv_btn，这些只在**调用时**（ui.R 里）解析，
##  所以顺序没问题。
## =============================================================================

.gb_pid <- function(p, nm) paste0(p, nm)

## =============================================================================
##  UI · 数据总看板
##    shared_min_max : 「最少出现在几个样本」的上限（= 样本数）
## =============================================================================
gb_dashboard_ui <- function(p = "", shared_min_max = 15L) {
  id <- function(nm) .gb_pid(p, nm)
  shiny::tagList(
    bslib::layout_column_wrap(width = "220px",
      bslib::value_box("样本数", shiny::textOutput(id("kpi_samples")),
        theme = "primary", showcase = shiny::icon("layer-group")),
      bslib::value_box("SV 记录数（不含 SNP）", shiny::textOutput(id("kpi_total")),
        theme = "info", showcase = shiny::icon("database")),
      bslib::value_box("结构重排 SR", shiny::textOutput(id("kpi_sr")),
        theme = "danger", showcase = shiny::icon("code-branch")),
      bslib::value_box("短变异 ShV（不含 SNP）", shiny::textOutput(id("kpi_shv")),
        theme = "warning", showcase = shiny::icon("ruler"))),
    ## SNP 不参与分析（GB_DROP_SNP），但它有多少条用户仍该看得见 —— 单独一行小字
    shiny::uiOutput(id("kpi_note")),
    bslib::layout_column_wrap(width = "50%", heights_equal = "row",
      .plot_card("每个样本的 SV 总数（按大类）", "chart-column",
        id("plot_sample_class"), "430px", id("dl_sample_class_svg")),
      .plot_card("每个样本的类型构成", "chart-pie",
        id("plot_sample_type"), "430px", id("dl_sample_type_svg")),
      .plot_card("染色体 × 样本 SV 密度", "table-cells",
        id("plot_chr_heatmap"), "450px", id("dl_chr_heatmap_svg")),
      .plot_card("每个样本的 SV 长度分布（非 SNP）", "ruler",
        id("plot_len_box"), "430px", id("dl_len_box_svg")),
      .plot_card("SV 跨样本共享分布", "share-nodes",
        id("plot_sharing"), "390px", id("dl_sharing_svg"))),
    bslib::card(fill = FALSE,
      bslib::card_header(.card_head("共享 SV（在多个样本里位置+长度+类型一致）", "share-nodes")),
      shiny::div(style = "padding:12px; display:flex; gap:16px; align-items:flex-end; flex-wrap:wrap;",
        shiny::div(style = "width:200px;", shiny::numericInput(id("shared_min"), "最少出现在几个样本",
          value = 2, min = 2, max = as.integer(shared_min_max), step = 1)),
        shiny::div(shiny::uiOutput(id("shared_note")))),
      DT::DTOutput(id("tbl_shared"))),
    .tbl_card("样本 × 类型 计数矩阵", "table", id("tbl_overview"), id("dl_overview_csv"))
  )
}

## =============================================================================
##  UI · 基因查询
##    struct_note   : 「基因结构跨基因组对比」卡片里的说明文字（两个模式措辞不同）
##    max_materials : 结构对比最多可选材料数
##    placeholder   : 基因 ID 输入框示例
## =============================================================================
gb_gene_query_ui <- function(p = "", struct_note = NULL,
                             max_materials = 15L,
                             placeholder = "例如 BnaA01G0000300ZS\nBnaC01G0000100ZS") {
  id <- function(nm) .gb_pid(p, nm)
  if (is.null(struct_note)) {
    struct_note <- paste0(
      "每行一个基因组，最多 ", max_materials + 1L, " 行（ZS11 + ", max_materials, " 个材料）：",
      "默认自动挑差异最大的 3 个，也可多选材料或直接选「全部」。",
      "方块 = 外显子（深色 CDS / 浅色 UTR），细线 = 内含子；",
      "相邻两行的灰带连接同一个外显子，带子倾斜或收窄 = 这段长度变了。",
      "横轴是「距该行基因起点的偏移」，所以行末端长度差就是基因跨度差。",
      "灰虚线框 = 对方材料里没有对应序列（NOTAL 或落在重排区），",
      "琥珀虚线 = 易位到别的染色体，琥珀色带 = 倒位。",
      "注意：另外 ", max_materials, " 个材料没有自己的注释，",
      "外显子是由 ZS11 经比对块线性投影得到的（块内小 indel 会有几十 bp 偏差）。")
  }
  shiny::tagList(
    bslib::card(fill = FALSE,
      bslib::card_header(.card_head("查询条件", "magnifying-glass")),
      shiny::div(style = "padding:12px; display:flex; gap:16px; align-items:flex-end; flex-wrap:wrap;",
        shiny::div(style = "min-width:400px;", shiny::textAreaInput(id("gene_id"),
          "基因 ID（可多个，换行 / 逗号 / 空格分隔）", rows = 3, width = "100%",
          placeholder = placeholder)),
        shiny::div(style = "width:170px;", shiny::numericInput(id("flank"), "侧翼窗口 (bp)",
          value = GB_DEFAULT_FLANK, min = 0, max = GB_MAX_FLANK, step = 100, width = "100%")),
        shiny::div(style = "width:220px;", shiny::numericInput(id("shared_min_gene"),
          "只看出现在 ≥ N 个样本的 SV", value = 1, min = 1, max = 15, step = 1, width = "100%")),
        shiny::div(shiny::actionButton(id("gene_query"), "查询", class = "btn-primary",
          icon = shiny::icon("magnifying-glass")))),
      shiny::div(style = "padding:0 12px 12px;",
        shiny::tags$p(class = "text-muted", style = "font-size:0.85rem; margin-bottom:0;",
          "查询区间 = 每个基因体 [start, end] 向两侧各扩 N bp；可一次查多个基因，结果按基因分面。",
          "类型与长度来自左侧过滤面板。"))),
    shiny::uiOutput(id("gene_note")),
    bslib::card(fill = FALSE,
      bslib::card_header(.card_head("基因信息", "address-card")),
      shiny::div(style = "padding:12px;", shiny::uiOutput(id("gene_info")))),
    ## 「窗口内 SV 计数」这张卡有两个视图，同一份数据的两个看法：
    ##   ① 全部基因汇总 —— 查询的基因窗口合并，每个样本一根柱（按类型堆叠）
    ##   ② 按基因分面   —— 原来那张图，逐个基因分开看
    ## 用页签切换而不是上下摆两张卡：它们回答的是同一个问题（"每个样本在这个
    ## 窗口里有多少 SV"），并排摆容易被当成两份不同的数据。
    bslib::card(fill = FALSE,
      bslib::card_header(.card_head("窗口内 SV：每个样本的计数", "chart-column",
        svg_btn(id("dl_gene_sample_svg")))),
      bslib::card_body(fillable = FALSE, class = "p-0",
        shiny::div(style = "padding:10px 14px 0;",
          bslib::navset_pill(
            id = id("gene_sample_view"),
            bslib::nav_panel("全部基因汇总", value = "all",
              shiny::div(style = "padding:6px 0 0;",
                shiny::plotOutput(id("plot_gene_sample_all"),
                  height = "auto", fill = FALSE))),
            bslib::nav_panel("按基因分面", value = "bygene",
              shiny::div(style = "padding:6px 0 0;",
                shiny::plotOutput(id("plot_gene_sample"),
                  height = "auto", fill = FALSE))))))),
    ## 高度必须交给 renderPlot 决定：多基因时这张图要按分面数长高，
    ## 写死 430px 会把 N 个分面全压进同一个盒子，基因越多糊得越狠。
    .plot_card("窗口内 SV 的区域分布", "chart-pie",
      id("plot_gene_region"), "auto", id("dl_gene_region_svg")),
    bslib::card(fill = FALSE,
      bslib::card_header(.card_head(
        "INS / DEL 真实比例轨道（IGV 风格，标注长度）", "dna",
        svg_btn(id("dl_gene_insdel_svg")), csv_btn(id("dl_gene_insdel_csv")))),
      shiny::div(style = "padding:12px; display:flex; gap:16px; align-items:flex-end; flex-wrap:wrap;",
        shiny::uiOutput(id("insdel_gene_ui")),
        shiny::div(style = "width:170px;", shiny::numericInput(id("insdel_len_min"), "最小长度 (bp)",
          value = GB_INSDEL_LEN_MIN, min = 0, step = 10, width = "100%")),
        shiny::div(style = "width:190px;", shiny::selectInput(id("insdel_order"), "泳道排序",
          choices = c("按事件数降序" = "n", "按样本名" = "name"), width = "100%")),
        shiny::div(style = "padding-bottom:6px;", shiny::checkboxInput(id("insdel_only_event"),
          "仅显示有事件的基因组", value = FALSE)),
        shiny::tags$span(class = "text-muted", style = "font-size:0.8rem; padding-bottom:10px; max-width:520px;",
          "条的宽度 = 真实 bp 跨度（不放大），长度直接标在条上：DEL 记 \u2212N bp、INS 记 +N bp；",
          "INS 是点插入，画成竖刻度。默认 50 bp（SV 级），调到 0 可看 1\u20132 bp 的小 indel。",
          "标注只给放得下的那些（每行优先最长者），其余鼠标悬停查看坐标与区域；",
          "底部比例尺 + 说明里的「1 px \u2248 N bp」可用于估读。本图固定只看 INS / DEL，不受左侧类型与长度勾选影响。")),
      shiny::div(style = "padding:0 12px 12px;", shiny::uiOutput(id("insdel_plot_ui")))),
    bslib::card(fill = FALSE,
      bslib::card_header(.card_head(
        "基因结构跨基因组对比（外显子投影 + 同源梯形）", "sitemap",
        svg_btn(id("dl_gene_structure_svg")), csv_btn(id("dl_gene_structure_csv")))),
      shiny::div(style = "padding:12px; display:flex; gap:16px; align-items:flex-end; flex-wrap:wrap;",
        shiny::uiOutput(id("struct_gene_ui")),
        shiny::div(style = "width:300px;", shiny::uiOutput(id("struct_samples_ui"))),
        shiny::div(style = "width:180px;", shiny::numericInput(id("struct_diff_min"), "标注长度差 (bp)",
          value = 50, min = 0, step = 10, width = "100%")),
        shiny::tags$span(class = "text-muted", style = "font-size:0.8rem; padding-bottom:10px; max-width:520px;",
          struct_note)),
      shiny::div(style = "padding:0 12px 12px;", shiny::uiOutput(id("struct_plot_ui")))),
    bslib::card(fill = FALSE,
      bslib::card_header(.card_head("SV 存在/缺失矩阵（跨样本合并）", "table-cells",
        svg_btn(id("dl_sv_matrix_svg")), csv_btn(id("dl_sv_matrix_csv")))),
      shiny::div(style = "padding:12px; display:flex; gap:16px; align-items:flex-end; flex-wrap:wrap;",
        shiny::div(style = "width:180px;", shiny::numericInput(id("merge_pos_tol"), "位置差异容差 (bp)",
          value = 100, min = 0, step = 10, width = "100%")),
        shiny::div(style = "width:180px;", shiny::numericInput(id("merge_len_tol"), "长度差异容差 (bp)",
          value = 100, min = 0, step = 10, width = "100%")),
        shiny::div(shiny::tags$span(class = "text-muted", style = "font-size:0.8rem;",
          "同染色体、同类型，且起止位置差与长度差都在容差内 → 视为同一条 SV。"))),
      shiny::div(style = "padding:0 12px 12px;",
        shiny::plotOutput(id("plot_sv_matrix"), height = "auto", fill = FALSE)),
      DT::DTOutput(id("tbl_sv_matrix"))),
    bslib::card(fill = FALSE,
      bslib::card_header(.card_head("窗口内 SV 明细（N样本 = 该 SV 在多少个样本里出现）", "table-list",
        csv_btn(id("dl_gene_detail_csv")))),
      DT::DTOutput(id("tbl_gene_detail")))
  )
}

## =============================================================================
##  服务端 · 数据总看板
##    con_r    : reactive，返回 DBI 连接（NULL = 还没有可用的库）
##    filter_r : reactive，返回 list(types, len_min, len_max)
## =============================================================================
gb_dashboard_server <- function(input, output, session, p, con_r, filter_r) {
  id <- function(nm) .gb_pid(p, nm)
  fmt <- function(x) formatC(as.numeric(x), format = "d", big.mark = ",")

  dash <- shiny::reactive({
    con <- con_r()
    shiny::req(!is.null(con))
    f <- filter_r()
    gb_dashboard(con, f$types, f$len_min, f$len_max)
  })

  kpi_value <- function(f) {
    d <- dash()
    if (is.null(d) || is.null(d$sample) || !nrow(d$sample)) return("\u2014")
    fmt(f(d))
  }
  output[[id("kpi_samples")]] <- shiny::renderText({ kpi_value(function(d) as.numeric(d$meta$n_samples)) })
  output[[id("kpi_total")]]   <- shiny::renderText({ kpi_value(function(d) sum(d$sample$n_total)) })
  output[[id("kpi_sr")]]      <- shiny::renderText({ kpi_value(function(d) sum(d$sample$n_SR)) })
  output[[id("kpi_shv")]]     <- shiny::renderText({ kpi_value(function(d) sum(d$sample$n_ShV)) })

  ## 「SNP 已排除多少条」—— 只读 meta 里那一个数，不碰 sv 表
  output[[id("kpi_note")]] <- shiny::renderUI({
    d <- dash()
    if (is.null(d) || is.null(d$meta)) return(NULL)
    n_snp <- suppressWarnings(as.numeric(d$meta$n_snp))
    ## 老库（没有 meta$n_snp）这里是 numeric(0)，别让 if 拿到零长度逻辑值
    if (!length(n_snp) || is.na(n_snp) || n_snp <= 0) return(NULL)
    shiny::div(class = "syri-note syri-note-info",
      shiny::icon("circle-info"),
      shiny::tags$span(
        sprintf(paste0("已排除 SNP（单碱基置换，长度恒为 1 bp）%s 条 —— ",
                       "它不参与任何坐标/结构分析，因此上面四个数字与下面各图都是「不含 SNP」口径，",
                       "索引文件也因此小了约 6 成。"),
                formatC(n_snp, format = "d", big.mark = ","))))
  })

  ## 一张图 = 反应式 + renderPlot + 下载 SVG，四行模板重复五次，抽成局部函数
  ## （下载按钮的 id 历史上不是统一前缀，所以单独传，别去猜）
  .emit_plot <- function(nm, dl_nm, fn, w, h) {
    obj <- shiny::reactive({ fn() })
    output[[id(nm)]] <- shiny::renderPlot({ obj() }, res = 96)
    output[[id(dl_nm)]] <- shiny::downloadHandler(
      filename = function() paste0(nm, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".svg"),
      content = function(file) {
        g <- tryCatch(obj(), error = function(e) NULL)
        if (is.null(g)) .syri_save_svg_placeholder(file, "No data")
        else .syri_save_svg(g, file, w, h)
      })
    invisible(obj)
  }

  .emit_plot("plot_sample_class", "dl_sample_class_svg",
    function() { shiny::req(dash()); gb_plot_sample_class(dash()$sample) }, 10, 5.5)
  .emit_plot("plot_sample_type", "dl_sample_type_svg",
    function() { shiny::req(dash()); gb_plot_sample_type(dash()$type_chr) }, 10, 5.5)
  .emit_plot("plot_chr_heatmap", "dl_chr_heatmap_svg",
    function() { shiny::req(dash()); gb_plot_chr_heatmap(dash()$type_chr) }, 12, 5.5)
  .emit_plot("plot_len_box", "dl_len_box_svg",
    function() { shiny::req(dash()); gb_plot_len_box(dash()$slen) }, 10, 5.5)

  sharing_hist <- shiny::reactive({
    con <- con_r(); shiny::req(!is.null(con))
    gb_sharing_hist(con)
  })
  .emit_plot("plot_sharing", "dl_sharing_svg",
    function() gb_plot_sharing(sharing_hist()), 9, 4.5)

  shared_sv <- shiny::reactive({
    con <- con_r(); shiny::req(!is.null(con))
    smin <- input[[id("shared_min")]]
    if (is.null(smin) || is.na(smin) || smin < 2) smin <- 2
    f <- filter_r()
    gb_shared_sv(con, min_samples = as.integer(smin), types = f$types,
                 len_min = f$len_min, len_max = f$len_max, limit = 1000)
  })
  output[[id("shared_note")]] <- shiny::renderUI({
    d <- shared_sv()
    n <- if (is.null(d)) 0L else nrow(d)
    cap <- if (!is.null(d) && nrow(d) >= 1000) "（最多显示 1000 条）" else ""
    shiny::tags$span(class = "text-muted", style = "font-size:0.85rem;",
      sprintf("符合条件：%s 条 %s", fmt(n), cap))
  })
  output[[id("tbl_shared")]] <- DT::renderDT({
    d <- shared_sv()
    if (is.null(d) || !nrow(d)) return(data.frame(提示 = "没有符合条件的共享 SV", check.names = FALSE))
    out <- data.table::copy(d)
    data.table::setnames(out, c("chr","start","end","type","len","n_samples"),
                         c("染色体","起点","终点","类型","长度","样本数"))
    DT::datatable(as.data.frame(out), rownames = FALSE,
      options = list(pageLength = 15, dom = "tip", scrollX = TRUE)) |>
      DT::formatRound("长度", digits = 0)
  }, server = TRUE)

  overview_wide <- shiny::reactive({
    d <- dash()$type_chr
    if (is.null(d) || !nrow(d)) return(NULL)
    d <- d[, .(n = sum(n)), by = .(sample, type)]
    w <- data.table::dcast(d, sample ~ type, value.var = "n", fill = 0)
    data.table::setnames(w, "sample", "样本")
    w[]
  })
  output[[id("tbl_overview")]] <- DT::renderDT({
    w <- overview_wide()
    if (is.null(w)) return(data.frame(提示 = "当前过滤条件下没有数据", check.names = FALSE))
    DT::datatable(as.data.frame(w), rownames = FALSE,
      options = list(pageLength = 15, dom = "tip", scrollX = TRUE))
  }, server = TRUE)
  output[[id("dl_overview_csv")]] <- shiny::downloadHandler(
    filename = function() paste0("sv_overview_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      w <- overview_wide()
      if (is.null(w)) w <- data.table::data.table(提示 = "无数据")
      data.table::fwrite(w, file, bom = TRUE)
    })
  ## 返回看板数据本身：模式 A 的「类型统计」还要从同一份聚合里取数
  invisible(dash)
}

## =============================================================================
##  服务端 · 基因查询
##    types_r / len_min_r / len_max_r : 左侧过滤面板（与模式 A 共用同一套反应式）
##    samples_r  : 全部样本名（补空泳道、SV 矩阵的列全集）
##    ref_name_r : 参考基因组显示名（图里「xxx (ref)」那一行）
## =============================================================================
gb_gene_query_server <- function(input, output, session, p, con_r,
                                 types_r, len_min_r, len_max_r, samples_r,
                                 ref_name_r = function() "ZS11") {
  id <- function(nm) .gb_pid(p, nm)
  fmt <- function(x) formatC(as.numeric(x), format = "d", big.mark = ",")
  val <- function(nm) input[[id(nm)]]
  con0 <- function() shiny::req(con_r())
  ref_name <- function() {
    v <- tryCatch(ref_name_r(), error = function(e) NULL)
    if (is.null(v) || !nzchar(as.character(v))) "ZS11" else as.character(v)
  }

  ## ---- 主查询 --------------------------------------------------------------
  gene_ids_clean <- shiny::reactive({
    x <- val("gene_id")
    if (is.null(x)) return(character(0))
    ids <- strsplit(as.character(x), "[,;\r\n\t ]+", perl = TRUE)[[1]]
    ids <- trimws(ids); unique(ids[nzchar(ids)])
  })
  gene_result <- shiny::eventReactive(val("gene_query"), {
    ids <- gene_ids_clean()
    shiny::validate(shiny::need(length(ids) > 0L,
      "\u8bf7\u8f93\u5165\u81f3\u5c11\u4e00\u4e2a\u57fa\u56e0 ID\u3002"))
    flank <- val("flank")
    if (is.null(flank) || is.na(flank) || flank < 0) flank <- GB_DEFAULT_FLANK
    gb_gene_query_multi(con0(), ids, as.integer(flank),
                        types = types_r(), len_min = len_min_r(), len_max = len_max_r())
  })
  gene_hits <- shiny::reactive({
    r <- gene_result()
    if (!isTRUE(r$ok) || is.null(r$hits)) return(NULL)
    smin <- val("shared_min_gene")
    if (is.null(smin) || is.na(smin) || smin < 1) smin <- 1
    if (smin <= 1) return(r$hits)
    r$hits[n_samples >= smin]
  })
  gene_summary <- shiny::reactive({
    h <- gene_hits()
    if (is.null(h) || !nrow(h)) return(NULL)
    h[, .(n = .N), keyby = .(Gene, sample, type)][order(Gene, sample, -n)]
  })
  gene_region_summary <- shiny::reactive({
    h <- gene_hits()
    if (is.null(h) || !nrow(h)) return(NULL)
    h[, .(n = .N), keyby = .(Gene, region)][order(Gene, -n)]
  })

  output[[id("gene_note")]] <- shiny::renderUI({
    if (is.null(val("gene_query")) || val("gene_query") == 0) {
      return(shiny::tags$p(class = "text-muted", style = "font-size:0.85rem;",
        "\u8f93\u5165\u4e00\u4e2a\u6216\u591a\u4e2a\u57fa\u56e0 ID \u540e\u70b9\u300c\u67e5\u8be2\u300d\u3002"))
    }
    r <- tryCatch(gene_result(), error = function(e) NULL)
    if (is.null(r)) return(NULL)
    if (!isTRUE(r$ok)) {
      return(shiny::div(class = "syri-note syri-note-warn", shiny::icon("triangle-exclamation"),
        shiny::tags$span(r$message)))
    }
    n_hit <- if (is.null(gene_hits())) 0L else nrow(gene_hits())
    n_smp <- if (is.null(gene_summary())) 0L else length(unique(gene_summary()$sample))
    n_gene_hit <- if (is.null(gene_hits())) 0L else data.table::uniqueN(gene_hits()$Gene)
    txt <- sprintf("\u67e5\u8be2 %d \u4e2a\u57fa\u56e0\uff0c\u627e\u5230 %d \u4e2a\uff1b\u7a97\u53e3\u5185 %s \u6761 SV\uff0c\u6d89\u53ca %d \u4e2a\u6837\u672c\u3002",
                   r$n_genes, r$n_found, fmt(n_hit), n_smp)
    if (length(r$not_found)) {
      txt <- paste0(txt, "\u3000\u672a\u627e\u5230\uff1a", paste(r$not_found, collapse = "\u3001"))
    }
    shiny::tagList(
      shiny::tags$p(class = "text-muted", style = "font-size:0.85rem;", txt),
      ## 分面有上限：图只画前 GB_FACET_MAX_GENES 个基因，这里说清楚，免得用户
      ## 以为后面的基因没查到（数据是全的，只是没往图上塞）。
      ## 必须单独成一个段落：英文词典是**整段**匹配的，拼进上一句会让两条模板都失效。
      if (n_gene_hit > GB_FACET_MAX_GENES)
        shiny::tags$p(class = "text-muted", style = "font-size:0.85rem; margin-top:-8px;",
          sprintf("\u6309\u57fa\u56e0\u5206\u9762\u7684 3 \u5f20\u56fe\u53ea\u753b\u524d %d \u4e2a\u57fa\u56e0\uff08\u5171 %d \u4e2a\uff09\uff0c\u5206\u9762\u518d\u591a\u5c31\u770b\u4e0d\u6e05\u4e86\uff1b\u5b8c\u6574\u7ed3\u679c\u89c1\u4e0b\u65b9\u660e\u7ec6\u8868\uff0c\u4e5f\u53ef\u5206\u6279\u67e5\u8be2\u3002",
                  GB_FACET_MAX_GENES, n_gene_hit))
    )
  })

  output[[id("gene_info")]] <- shiny::renderUI({
    r <- tryCatch(gene_result(), error = function(e) NULL)
    if (is.null(r) || !isTRUE(r$ok) || is.null(r$genes) || !nrow(r$genes)) return(NULL)
    g <- r$genes
    header <- shiny::tags$tr(
      shiny::tags$th("\u57fa\u56e0"), shiny::tags$th("\u67d3\u8272\u4f53"),
      shiny::tags$th("\u4f4d\u7f6e"), shiny::tags$th("\u94fe"),
      shiny::tags$th("\u957f\u5ea6 (bp)"), shiny::tags$th("CDS / 5'UTR / 3'UTR"))
    rows <- lapply(seq_len(nrow(g)), function(i) {
      shiny::tags$tr(
        shiny::tags$td(g$gene[i]), shiny::tags$td(g$chr[i]),
        shiny::tags$td(sprintf("%s \u2013 %s", fmt(g$start[i]), fmt(g$end[i]))),
        shiny::tags$td(if (is.na(g$strand[i])) "\u672a\u77e5" else g$strand[i]),
        shiny::tags$td(fmt(g$length[i])),
        shiny::tags$td(sprintf("%s / %s / %s", fmt(g$n_cds[i]), fmt(g$n_utr5[i]), fmt(g$n_utr3[i]))))
    })
    shiny::tagList(
      shiny::tags$table(class = "table table-sm table-striped align-middle",
        style = "font-size:0.85rem; margin-bottom:0;",
        shiny::tags$thead(header), shiny::tags$tbody(rows)),
      if (length(r$not_found))
        shiny::tags$p(class = "text-warning", style = "font-size:0.85rem; margin-top:8px;",
          "\u672a\u627e\u5230\uff1a", paste(r$not_found, collapse = "\u3001"))
    )
  })

  gene_n_genes <- shiny::reactive({
    h <- gene_hits()
    if (is.null(h) || !nrow(h)) return(1L)
    data.table::uniqueN(h$Gene)
  })
  ## 实际会分面的基因数：绘图函数内部按 GB_FACET_MAX_GENES 截断，
  ## 高度必须跟着「截断后的数量」算，否则又回到"总高固定、分面均分"的老毛病。
  gene_n_facet <- shiny::reactive(min(gene_n_genes(), GB_FACET_MAX_GENES))

  ## ---- 视图①：全部查询基因的汇总（不分面） --------------------------------
  ## 把命中压成 sample × type：一个样本一根柱，柱高 = 它在**所有**查询基因窗口里
  ## 的 SV 数之和。列里不带 Gene，gb_plot_gene_sample 就不会去分面；pooled_genes
  ## 只是让标题换成"汇总"口径（单基因时自动不加副标题，因为那时两张图等价）。
  gene_summary_all <- shiny::reactive({
    h <- gene_hits()
    if (is.null(h) || !nrow(h)) return(NULL)
    h[, .(n = .N), keyby = .(sample, type)][order(sample, -n)]
  })
  plot_gene_sample_all <- shiny::reactive({
    s <- gene_summary_all()
    shiny::validate(shiny::need(!is.null(s) && nrow(s), "\u5f53\u524d\u6761\u4ef6\u4e0b\u65e0\u547d\u4e2d SV"))
    gb_plot_gene_sample(s, pooled_genes = gene_n_genes())
  })
  output[[id("plot_gene_sample_all")]] <- shiny::renderPlot({
    plot_gene_sample_all()
  }, res = 96, height = 430)
  ## 两个视图都保持渲染：切页签时图已经算好了，不会先白一下再画
  shiny::outputOptions(output, id("plot_gene_sample_all"), suspendWhenHidden = FALSE)

  ## ---- 视图②：按基因分面（原图） ------------------------------------------
  plot_gene_sample <- shiny::reactive({
    s <- gene_summary()
    shiny::validate(shiny::need(!is.null(s) && nrow(s), "\u5f53\u524d\u6761\u4ef6\u4e0b\u65e0\u547d\u4e2d SV"))
    gb_plot_gene_sample(s)
  })
  output[[id("plot_gene_sample")]] <- shiny::renderPlot({ plot_gene_sample() }, res = 96,
    height = function() gb_facet_height(gene_n_facet()))
  shiny::outputOptions(output, id("plot_gene_sample"), suspendWhenHidden = FALSE)

  ## 下载按钮只有一个，跟着当前页签走 —— 否则用户切到汇总、点下载，拿到的却是分面图
  sample_view <- function() {
    v <- val("gene_sample_view")
    if (is.null(v) || !nzchar(as.character(v))) "all" else as.character(v)
  }
  output[[id("dl_gene_sample_svg")]] <- shiny::downloadHandler(
    filename = function() paste0(
      if (identical(sample_view(), "bygene")) "gene_sample_bygene_"
      else "gene_sample_all_",
      format(Sys.time(), "%Y%m%d_%H%M%S"), ".svg"),
    content = function(file) {
      by_gene <- identical(sample_view(), "bygene")
      g <- tryCatch(if (by_gene) plot_gene_sample() else plot_gene_sample_all(),
                    error = function(e) NULL)
      if (is.null(g)) .syri_save_svg_placeholder(file, "No SV in this window")
      else .syri_save_svg(g, file, if (by_gene) 11 else 10,
                          if (by_gene) max(4, gb_facet_height(gene_n_facet()) / 96)
                          else 5.5)
    })

  plot_gene_region <- shiny::reactive({
    s <- gene_region_summary()
    shiny::validate(shiny::need(!is.null(s) && nrow(s), "\u5f53\u524d\u6761\u4ef6\u4e0b\u65e0\u547d\u4e2d SV"))
    gb_plot_gene_region(s)
  })
  output[[id("plot_gene_region")]] <- shiny::renderPlot({ plot_gene_region() }, res = 96,
    height = function() gb_facet_height(gene_n_facet(), per = 190L))
  output[[id("dl_gene_region_svg")]] <- shiny::downloadHandler(
    filename = function() paste0("gene_region_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".svg"),
    content = function(file) {
      g <- tryCatch(plot_gene_region(), error = function(e) NULL)
      if (is.null(g)) .syri_save_svg_placeholder(file, "No SV in this window")
      else .syri_save_svg(g, file, 8, max(3, gb_facet_height(gene_n_facet(), per = 190L) / 96))
    })

  ## ---- INS / DEL 真实比例轨道 ---------------------------------------------
  insdel_gene_choices <- shiny::reactive({
    r <- tryCatch(gene_result(), error = function(e) NULL)
    if (is.null(r) || !isTRUE(r$ok) || is.null(r$genes) || !nrow(r$genes)) return(character(0))
    g <- unique(as.character(r$genes$gene))
    g[nzchar(g)]
  })
  output[[id("insdel_gene_ui")]] <- shiny::renderUI({
    ch <- insdel_gene_choices()
    if (!length(ch)) {
      return(shiny::div(style = "width:260px; padding-bottom:10px;",
        shiny::tags$span(class = "text-muted", style = "font-size:0.8rem;",
          "查询基因后，可在这里选择本图要显示的基因。")))
    }
    shiny::div(style = "width:260px;",
      shiny::selectInput(id("insdel_gene"), "显示基因",
        choices = stats::setNames(ch, ch), selected = ch[[1]], width = "100%"))
  })
  insdel_gene_sel <- shiny::reactive({
    ch <- insdel_gene_choices()
    if (!length(ch)) return(NULL)
    sel <- val("insdel_gene")
    if (is.null(sel) || !nzchar(sel) || !(sel %in% ch)) sel <- ch[[1]]
    as.character(sel)
  })
  insdel_data <- shiny::reactive({
    r <- gene_result()
    if (!isTRUE(r$ok) || is.null(r$genes) || !nrow(r$genes)) return(NULL)
    sel <- insdel_gene_sel()
    genes <- data.table::as.data.table(r$genes)
    if (!is.null(sel)) genes <- genes[as.character(gene) == sel]
    if (!nrow(genes)) return(NULL)
    flank <- val("flank")
    if (is.null(flank) || is.na(flank) || flank < 0) flank <- GB_DEFAULT_FLANK
    lmin <- val("insdel_len_min")
    if (is.null(lmin) || is.na(lmin) || lmin < 0) lmin <- GB_INSDEL_LEN_MIN
    gb_gene_insdel(con0(), genes, as.integer(flank), as.numeric(lmin),
                   all_samples = samples_r())
  })
  insdel_len_min <- shiny::reactive({
    lmin <- suppressWarnings(as.numeric(val("insdel_len_min")))
    if (!is.finite(lmin) || lmin < 0) GB_INSDEL_LEN_MIN else lmin
  })
  insdel_plot_obj <- shiny::reactive({
    d <- insdel_data()
    shiny::validate(shiny::need(!is.null(d) && !is.null(d$window) && nrow(d$window),
      "\u8bf7\u5148\u8f93\u5165\u57fa\u56e0 ID \u5e76\u70b9\u300c\u67e5\u8be2\u300d\u3002"))
    lmin <- insdel_len_min()
    g_sel <- insdel_gene_sel()
    msg <- if (lmin > 0) {
      base <- sprintf("No INS / DEL with length >= %s bp", fmt(lmin))
      if (!is.null(d$n_all) && is.finite(d$n_all) && d$n_all > 0)
        paste0(base, "\n",
               sprintf("This window has %s INS / DEL in total \u2014 all shorter than %s bp\n",
                       fmt(d$n_all), fmt(lmin)),
               sprintf("Set \u2018minimum length\u2019 to 0 to inspect those small indels"))
      else paste0(base, "\n", "No INS / DEL at any length in this window either")
    } else "No INS / DEL event in this window"
    if (!is.null(g_sel)) msg <- paste0(msg, "\n(", g_sel, ")")
    gb_plot_gene_insdel(d,
      order_by = if (identical(val("insdel_order"), "name")) "name" else "n",
      only_event = isTRUE(val("insdel_only_event")),
      empty_msg = msg,
      len_min = lmin,
      ref_name = ref_name(),
      plot_px = GB_INSDEL_PLOT_PX)
  })
  insdel_height <- shiny::reactive({
    d <- insdel_data()
    if (is.null(d) || is.null(d$events) || !nrow(d$events)) return(220L)
    ng <- if (is.null(d$window)) 1L else max(1L, nrow(d$window))
    lanes <- max(1L, gb_insdel_n_lanes(d, isTRUE(val("insdel_only_event"))))
    per <- (lanes + 1L) * GB_INSDEL_LANE_PX + 62L
    as.integer(min(1600, max(240, ng * per + 66L)))
  })
  output[[id("insdel_plot_ui")]] <- shiny::renderUI({
    ggiraph::girafeOutput(id("plot_gene_insdel"), width = "100%",
      height = paste0(insdel_height(), "px"))
  })
  output[[id("plot_gene_insdel")]] <- ggiraph::renderGirafe({
    g <- insdel_plot_obj()
    h <- insdel_height()
    ggiraph::girafe(ggobj = g,
      width_svg = 11, height_svg = max(3.2, h / 100),
      options = list(
        ggiraph::opts_hover(css = "stroke:#0B3C5D;stroke-width:1.8;cursor:pointer;"),
        ggiraph::opts_tooltip(css = paste0(
          "background-color:#FFFFFF;color:#1F2937;border:1px solid #CBD5E1;",
          "border-radius:6px;padding:6px 9px;font-size:12px;",
          "font-family:'Segoe UI','Microsoft YaHei',sans-serif;")),
        ggiraph::opts_toolbar(saveaspng = FALSE)))
  })
  output[[id("dl_gene_insdel_svg")]] <- shiny::downloadHandler(
    filename = function() paste0("gene_insdel_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".svg"),
    content = function(file) {
      g <- tryCatch(insdel_plot_obj(), error = function(e) NULL)
      if (is.null(g)) .syri_save_svg_placeholder(file, "No INS / DEL in this window")
      else .syri_save_svg(g, file, 11, max(3.5, insdel_height() / 108))
    })
  output[[id("dl_gene_insdel_csv")]] <- shiny::downloadHandler(
    filename = function() paste0("gene_insdel_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      d <- insdel_data()
      ev <- if (is.null(d)) NULL else d$events
      if (is.null(ev) || !nrow(ev)) {
        ev <- data.table::data.table(提示 = "当前条件下没有 INS / DEL 事件")
      } else {
        ev <- ev[, .(Gene, Sample = sample, Type = type, Start = start, End = end,
                     Length = len, Region = region, Records = n_rec)]
        data.table::setorder(ev, Gene, Sample, Type, Start)
      }
      data.table::fwrite(ev, file, bom = TRUE)
    })

  ## ---- 基因结构跨基因组对比 -----------------------------------------------
  output[[id("struct_gene_ui")]] <- shiny::renderUI({
    ch <- insdel_gene_choices()
    if (!length(ch)) {
      return(shiny::div(style = "width:260px; padding-bottom:10px;",
        shiny::tags$span(class = "text-muted", style = "font-size:0.8rem;",
          "查询基因后，可在这里选择要对比的基因。")))
    }
    shiny::div(style = "width:260px;",
      shiny::selectInput(id("struct_gene"), "对比基因",
        choices = stats::setNames(ch, ch), selected = ch[[1]], width = "100%"))
  })
  struct_gene_sel <- shiny::reactive({
    ch <- insdel_gene_choices()
    if (!length(ch)) return(NULL)
    sel <- val("struct_gene")
    if (is.null(sel) || !nzchar(sel) || !(sel %in% ch)) sel <- ch[[1]]
    as.character(sel)
  })
  struct_all_samples <- shiny::reactive({
    s <- tryCatch(samples_r(), error = function(e) NULL)
    if (is.null(s) || !length(s)) return(character(0))
    sort(unique(as.character(s)))
  })
  output[[id("struct_samples_ui")]] <- shiny::renderUI({
    smp <- struct_all_samples()
    if (!length(smp)) return(NULL)
    rn <- ref_name()
    shiny::selectizeInput(id("struct_samples"), "显示材料（可多选）",
      choices = c(setNames(sprintf("\u81ea\u52a8\uff1a\u6311\u5dee\u5f02\u6700\u5927\u7684 3 \u4e2a"), "__auto__"),
                  stats::setNames(
                    sprintf("\u5168\u90e8\uff1a%s + \u5168\u90e8 %d \u4e2a\u6750\u6599\uff08%d \u884c\uff09",
                            rn, length(smp), length(smp) + 1L), "__all__"),
                  stats::setNames(smp, smp)),
      selected = "__auto__", multiple = TRUE, width = "100%",
      options = list(maxItems = GB_STRUCT_MAX_ROWS - 1L,
                     plugins = list("remove_button"),
                     placeholder = sprintf("\u6700\u591a %d \u4e2a\u6750\u6599", GB_STRUCT_MAX_ROWS - 1L)))
  })
  struct_samples <- shiny::reactive({
    v <- val("struct_samples")
    if (is.null(v) || !length(v) || any(v == "__auto__")) return(NULL)
    if (any(v == "__all__")) return(struct_all_samples())
    as.character(v)
  })
  shiny::observeEvent(val("struct_samples"), {
    v <- val("struct_samples")
    if (is.null(v) || length(v) < 2L) return()
    keep <- setdiff(as.character(v), c("__auto__", "__all__"))
    if (length(keep) == length(v)) return()
    shiny::updateSelectizeInput(session, id("struct_samples"), selected = keep)
  }, ignoreInit = TRUE)
  struct_data <- shiny::reactive({
    r <- gene_result()
    if (!isTRUE(r$ok) || is.null(r$genes) || !nrow(r$genes)) return(NULL)
    sel <- struct_gene_sel()
    genes <- data.table::as.data.table(r$genes)
    if (!is.null(sel)) genes <- genes[as.character(gene) == sel]
    if (!nrow(genes)) return(NULL)
    flank <- val("flank")
    if (is.null(flank) || is.na(flank) || flank < 0) flank <- GB_DEFAULT_FLANK
    gb_gene_structure(con0(), genes, as.integer(flank))
  })
  struct_diff_min <- shiny::reactive({
    v <- suppressWarnings(as.numeric(val("struct_diff_min")))
    if (!is.finite(v) || v < 0) 50 else v
  })
  struct_plot_obj <- shiny::reactive({
    d <- struct_data()
    shiny::validate(shiny::need(!is.null(d) && !is.null(d$window) && nrow(d$window),
      "\u8bf7\u5148\u8f93\u5165\u57fa\u56e0 ID \u5e76\u70b9\u300c\u67e5\u8be2\u300d\u3002"))
    gb_plot_gene_structure(d, samples = struct_samples(),
      diff_min = struct_diff_min(), plot_px = GB_INSDEL_PLOT_PX,
      ref_name = ref_name(), max_rows = GB_STRUCT_MAX_ROWS)
  })
  struct_height <- shiny::reactive({
    d <- struct_data()
    if (is.null(d) || is.null(d$exons) || !nrow(d$exons)) return(240L)
    n <- gb_structure_n_rows(d, struct_samples(), max_rows = GB_STRUCT_MAX_ROWS)
    as.integer(max(240, n * GB_STRUCT_ROW_PX + 168L))
  })
  output[[id("struct_plot_ui")]] <- shiny::renderUI({
    ggiraph::girafeOutput(id("plot_gene_structure"), width = "100%",
      height = paste0(struct_height(), "px"))
  })
  output[[id("plot_gene_structure")]] <- ggiraph::renderGirafe({
    g <- struct_plot_obj()
    h <- struct_height()
    ggiraph::girafe(ggobj = g,
      width_svg = 11, height_svg = max(2.6, h / 100),
      options = list(
        ggiraph::opts_hover(css = "stroke:#0B3C5D;stroke-width:1.6;cursor:pointer;"),
        ggiraph::opts_tooltip(css = paste0(
          "background-color:#FFFFFF;color:#1F2937;border:1px solid #CBD5E1;",
          "border-radius:6px;padding:6px 9px;font-size:12px;",
          "font-family:'Segoe UI','Microsoft YaHei',sans-serif;")),
        ggiraph::opts_toolbar(saveaspng = FALSE)))
  })
  output[[id("dl_gene_structure_svg")]] <- shiny::downloadHandler(
    filename = function() paste0("gene_structure_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".svg"),
    content = function(file) {
      g <- tryCatch(struct_plot_obj(), error = function(e) NULL)
      if (is.null(g)) .syri_save_svg_placeholder(file, "No gene structure data")
      else .syri_save_svg(g, file, 11, max(2.8, struct_height() / 108))
    })
  output[[id("dl_gene_structure_csv")]] <- shiny::downloadHandler(
    filename = function() paste0("gene_structure_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      d <- struct_data()
      pc <- if (is.null(d)) NULL else d$pieces
      if (is.null(pc) || !nrow(pc)) {
        pc <- data.table::data.table(提示 = "当前基因没有可投影的外显子")
      } else {
        ex <- data.table::as.data.table(d$exons)[, .(exon_id, ref_len = len, kind)]
        pc <- merge(pc, ex, by = "exon_id", all.x = TRUE)
        pc <- pc[, .(Gene = as.character(d$gene), Sample = sample, Exon = exon_id,
                     Feature = kind, ChrRef = as.character(d$window$chr),
                     RefStart = ref_start, RefEnd = ref_end,
                     ChrQuery = chrB, QueryStart = q_start, QueryEnd = q_end,
                     QueryLen = (q_end - q_start + 1L),
                     LenDiff = (q_end - q_start + 1L) - ref_len,
                     Block = block, Inverted = reversed, OnPrimaryChr = on_primary)]
        data.table::setorder(pc, Sample, Exon, RefStart)
      }
      data.table::fwrite(pc, file, bom = TRUE)
    })

  ## ---- SV 存在/缺失矩阵 ---------------------------------------------------
  merge_tol <- shiny::reactive(list(
    pos = if (is.null(val("merge_pos_tol")) || is.na(val("merge_pos_tol"))) 100L else as.integer(val("merge_pos_tol")),
    len = if (is.null(val("merge_len_tol")) || is.na(val("merge_len_tol"))) 100L else as.integer(val("merge_len_tol"))))
  sv_matrix_data <- shiny::reactive({
    r <- gene_result()
    if (!isTRUE(r$ok) || is.null(r$hits)) return(NULL)
    tol <- merge_tol()
    all_s <- tryCatch(sort(unique(as.character(samples_r()))), error = function(e) NULL)
    if (!length(all_s)) all_s <- NULL
    gb_sv_presence_matrix(r$hits, tol$pos, tol$len, all_samples = all_s)
  })
  plot_sv_matrix_obj <- shiny::reactive({
    m <- sv_matrix_data()
    shiny::validate(shiny::need(!is.null(m) && !is.null(m$mat) && nrow(m$mat),
      "\u5f53\u524d\u6761\u4ef6\u4e0b\u65e0\u53ef\u5c55\u793a\u7684 SV\u3002"))
    gb_plot_sv_matrix(m)
  })
  ## 绘图函数内部按 GB_MATRIX_MAX_ROWS 截行、按 GB_FACET_MAX_GENES 截基因，
  ## 这里用同一组上限算高度，屏幕显示与导出的 SVG 才对得上。
  sv_matrix_height <- shiny::reactive({
    m <- sv_matrix_data()
    if (is.null(m) || is.null(m$svs)) return(320L)
    n  <- min(nrow(m$svs), GB_MATRIX_MAX_ROWS)
    ng <- min(data.table::uniqueN(m$svs$Gene), GB_FACET_MAX_GENES)
    as.integer(max(320L, min(GB_FACET_MAX_PX,
                             n * GB_MATRIX_ROW_PX + ng * 40L + 90L)))
  })
  output[[id("plot_sv_matrix")]] <- shiny::renderPlot({
    plot_sv_matrix_obj()
  }, res = 96, height = function() sv_matrix_height())
  output[[id("dl_sv_matrix_svg")]] <- shiny::downloadHandler(
    filename = function() paste0("sv_matrix_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".svg"),
    content = function(file) {
      g <- tryCatch(plot_sv_matrix_obj(), error = function(e) NULL)
      if (is.null(g)) .syri_save_svg_placeholder(file, "No SV to show")
      else .syri_save_svg(g, file, 11, max(3.5, sv_matrix_height() / 96))
    })
  sv_matrix_wide <- shiny::reactive({
    m <- sv_matrix_data()
    if (is.null(m) || is.null(m$svs) || !nrow(m$svs)) return(NULL)
    grid <- m$svs[, .(sample = m$all_samples), by = .(Gene, sv_ord, label)]
    grid <- merge(grid, m$mat[, .(Gene, sv_ord, sample, present = 1L)],
                  by = c("Gene", "sv_ord", "sample"), all.x = TRUE)
    grid[is.na(present), present := 0L]
    grid[, present := ifelse(present == 1L, "\u6709", "\u65e0")]
    wide <- data.table::dcast(grid, Gene + sv_ord + label ~ sample,
                              value.var = "present", fill = "\u65e0")
    wide <- wide[order(Gene, sv_ord)]
    wide[, sv_ord := NULL]
    data.table::setnames(wide, c("label"), c("SV"))
    wide
  })
  output[[id("tbl_sv_matrix")]] <- DT::renderDT({
    w <- sv_matrix_wide()
    if (is.null(w) || !nrow(w)) {
      return(DT::datatable(data.table::data.table(提示 = "当前条件下没有可展示的 SV"),
                           rownames = FALSE, options = list(dom = "t")))
    }
    DT::datatable(as.data.frame(w), rownames = FALSE,
      options = list(pageLength = 15, dom = "tip", scrollX = TRUE))
  }, server = TRUE)
  output[[id("dl_sv_matrix_csv")]] <- shiny::downloadHandler(
    filename = function() paste0("sv_matrix_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      w <- sv_matrix_wide()
      if (is.null(w)) w <- data.table::data.table(提示 = "无数据")
      data.table::fwrite(w, file, bom = TRUE)
    })

  ## ---- 窗口内 SV 明细 -----------------------------------------------------
  gene_detail <- shiny::reactive({
    h <- gene_hits()
    if (is.null(h) || !nrow(h)) return(NULL)
    d <- data.table::copy(h)
    data.table::setnames(d,
      c("Gene","sample","type","len","region","chr","start","end","id","n_samples"),
      c("Gene","Sample","Type","Length","Region","Chr","Start","End","ID","N样本"))
    keep <- intersect(c("Gene","Sample","Type","Length","Region","Chr","Start","End","ID","N样本"), names(d))
    data.table::setcolorder(d, keep)
    d[order(Gene, -`N样本`, Sample, Start, End)]
  })
  output[[id("tbl_gene_detail")]] <- DT::renderDT({
    d <- gene_detail()
    if (is.null(d)) return(data.frame(提示 = "该窗口内没有命中任何 SV", check.names = FALSE))
    DT::datatable(as.data.frame(d), rownames = FALSE,
      options = list(pageLength = 15, dom = "tip", scrollX = TRUE)) |>
      DT::formatRound("Length", digits = 0)
  }, server = TRUE)
  output[[id("dl_gene_detail_csv")]] <- shiny::downloadHandler(
    filename = function() paste0("gene_sv_detail_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      d <- gene_detail()
      if (is.null(d)) d <- data.table::data.table(提示 = "该窗口内没有命中任何 SV")
      data.table::fwrite(d, file, bom = TRUE)
    })
  invisible(NULL)
}
