## =============================================================================
##  gb_shared.R  --  「数据总看板」「基因查询」的共享 UI / 服务端实现
##
##  背景：本地版曾有两套数据源（预建库 db/gene_browser.db 与 上传后现场建库），
##  用的是**同一套表结构**，所以页面与反应链写一份、靠前缀 p 区分 id。
##  在线版只剩「预建库」一个数据源，p 恒为 ""（id 与历史版本逐字一致）；
##  签名里保留 p，是为了这一份代码在两个版本之间能逐字互拷。
##
##  做法：所有控件 id / output id 都由前缀 p 生成
##      p = ""    → 预建库（在线版只走这一条）
##      p = "b_"  → 上传后现场建库（仅本地版）
##  查询层只认「连接」：con_r() 给哪个库，页面就画哪个库。
##
##  注意：本文件在 global.R 里 source，早于 ui.R；里面的 UI 函数会用到 ui.R 定义的
##  .plot_card / .tbl_card / svg_btn / csv_btn，这些只在**调用时**（ui.R 里）解析，
##  所以顺序没问题。
## =============================================================================

.gb_pid <- function(p, nm) paste0(p, nm)

## =============================================================================
##  看板顶部的「口径说明」：两个版本说的不是一回事
##    meta$edition == "online" : 裁剪库（五类 + len >= 10）→ 报「源库多少、剔除多少」
##    其它（全量库）            : 只报「SNP 已排除多少条」
##  返回 shiny tag；没有可报内容时返回 NULL。
##  抽成顶层函数（而不是写在 renderUI 里）是为了能脱离 Shiny 单测。
## =============================================================================
.gb_meta_note <- function(meta) {
  if (is.null(meta)) return(NULL)
  num <- function(k) {
    v <- suppressWarnings(as.numeric(meta[[k]]))
    if (!length(v) || is.na(v)) NA_real_ else v
  }
  fmt <- function(x) if (is.na(x)) "?" else formatC(x, format = "d", big.mark = ",")

  if (identical(as.character(meta$edition), "online")) {
    types  <- if (is.null(meta$keep_types)) "" else gsub(",", " / ", as.character(meta$keep_types))
    minlen <- if (is.null(meta$min_len)) "" else as.character(meta$min_len)
    n_src  <- num("src_n_total_sv"); n_drop <- num("n_dropped_sv")
    n_keep <- num("n_total_sv");     n_snp  <- num("n_snp")
    body <- if (!is.na(n_src) && !is.na(n_drop)) {
      sprintf("Non-SNP source records: %s kept %s, removed %s.",
              fmt(n_src), fmt(n_keep), fmt(n_drop))
    } else ""
    tail <- if (!is.na(n_snp) && n_snp > 0) {
      sprintf("A further %s SNPs are never included in this edition.", fmt(n_snp))
    } else ""
    return(shiny::div(class = "syri-note syri-note-info",
      shiny::icon("circle-info"),
      shiny::tags$span(
        sprintf("Scope of this edition: only five SV types (%s), length ≥ %s bp.", types, minlen),
        body,
        "The four numbers above and every plot below use this scope — smaller numbers than the full database mean filtering, not lost data.",
        tail)))
  }

  n_snp <- num("n_snp")
  ## 老库（没有 meta$n_snp）这里是 NA，别让 if 拿到零长度逻辑值
  if (is.na(n_snp) || n_snp <= 0) return(NULL)
  shiny::div(class = "syri-note syri-note-info",
    shiny::icon("circle-info"),
    shiny::tags$span(
      sprintf(paste0("Excluded %s SNPs (single-base substitutions, always 1 bp) — ",
                     "they take part in no coordinate or structural analysis, so the numbers above and the plots below are all SNP-free,",
                     "which also makes the index file about 60%% smaller."),
              formatC(n_snp, format = "d", big.mark = ","))))
}

## =============================================================================
##  UI · 数据总看板
##    shared_min_max : 「最少出现在几个样本」的上限（= 样本数）
## =============================================================================
gb_dashboard_ui <- function(p = "", shared_min_max = 15L) {
  id <- function(nm) .gb_pid(p, nm)
  shiny::tagList(
    bslib::layout_column_wrap(width = "220px",
      bslib::value_box("Samples", shiny::textOutput(id("kpi_samples")),
        theme = "primary", showcase = shiny::icon("layer-group")),
      bslib::value_box("SV records (excluding SNP)", shiny::textOutput(id("kpi_total")),
        theme = "info", showcase = shiny::icon("database")),
      bslib::value_box("Structural rearrangements (SR)", shiny::textOutput(id("kpi_sr")),
        theme = "danger", showcase = shiny::icon("code-branch")),
      bslib::value_box("Short variants, ShV (excluding SNP)", shiny::textOutput(id("kpi_shv")),
        theme = "warning", showcase = shiny::icon("ruler"))),
    ## SNP 不参与分析（GB_DROP_SNP），但它有多少条用户仍该看得见 —— 单独一行小字
    shiny::uiOutput(id("kpi_note")),
    bslib::layout_column_wrap(width = "50%", heights_equal = "row",
      .plot_card("Total SVs per sample (by class)", "chart-column",
        id("plot_sample_class"), "430px", id("dl_sample_class_svg")),
      .plot_card("Type composition per sample", "chart-pie",
        id("plot_sample_type"), "430px", id("dl_sample_type_svg")),
      .plot_card("Chromosome × sample SV density", "table-cells",
        id("plot_chr_heatmap"), "450px", id("dl_chr_heatmap_svg")),
      .plot_card("SV length distribution per sample (non-SNP)", "ruler",
        id("plot_len_box"), "430px", id("dl_len_box_svg")),
      .plot_card("Cross-sample sharing of SVs", "share-nodes",
        id("plot_sharing"), "390px", id("dl_sharing_svg"))),
    bslib::card(fill = FALSE,
      bslib::card_header(.card_head("Shared SVs (same position + length + type across samples)", "share-nodes")),
      shiny::div(style = "padding:12px; display:flex; gap:16px; align-items:flex-end; flex-wrap:wrap;",
        shiny::div(style = "width:200px;", shiny::numericInput(id("shared_min"), "Minimum number of samples",
          value = 2, min = 2, max = as.integer(shared_min_max), step = 1)),
        shiny::div(shiny::uiOutput(id("shared_note")))),
      DT::DTOutput(id("tbl_shared"))),
    .tbl_card("Sample × type count matrix", "table", id("tbl_overview"), id("dl_overview_csv"))
  )
}

## =============================================================================
##  UI · 基因查询
##    placeholder : 基因 ID 输入框示例
##
##  2026-10-30 移除「基因结构跨基因组对比（外显子投影 + 同源梯形）」卡片：
##  在线版索引库按五类口径裁剪，sv_detail 里没有任何比对块（AL / NOTAL）行，
##  这张图永远画不出来，卡片上只能挂一段「本版画不出来，请用本地版」的说明，
##  用户看到的是噪音，故整张卡下线。底层取数与绘图函数（gb_gene_structure /
##  gb_plot_gene_structure）仍留在 R/query.R 与 R/gb_plot.R，未删除；若将来
##  在线版换成带比对块的库，把 UI 卡与服务端接线加回来即可。
## =============================================================================
gb_gene_query_ui <- function(p = "",
                             placeholder = "e.g. BnaA01G0000300ZS\nBnaC01G0000100ZS") {
  id <- function(nm) .gb_pid(p, nm)
  shiny::tagList(
    bslib::card(fill = FALSE,
      bslib::card_header(.card_head("Query", "magnifying-glass")),
      shiny::div(style = "padding:12px; display:flex; gap:16px; align-items:flex-end; flex-wrap:wrap;",
        shiny::div(style = "min-width:400px;", shiny::textAreaInput(id("gene_id"),
          "Gene IDs (multiple allowed; separated by newline, comma or space)", rows = 3, width = "100%",
          placeholder = placeholder)),
        shiny::div(style = "width:170px;", shiny::numericInput(id("flank"), "Flanking window (bp)",
          value = GB_DEFAULT_FLANK, min = 0, max = GB_MAX_FLANK, step = 100, width = "100%")),
        shiny::div(style = "width:220px;", shiny::numericInput(id("shared_min_gene"),
          "Only SVs present in ≥ N samples", value = 1, min = 1, max = 15, step = 1, width = "100%")),
        shiny::div(shiny::actionButton(id("gene_query"), "Search", class = "btn-primary",
          icon = shiny::icon("magnifying-glass")))),
      shiny::div(style = "padding:0 12px 12px;",
        shiny::tags$p(class = "text-muted", style = "font-size:0.85rem; margin-bottom:0;",
          "Query window = each gene body [start, end] extended by N bp on both sides; multiple genes are allowed and results are faceted by gene.",
          "Types and length limits come from the filter panel on the left."))),
    shiny::uiOutput(id("gene_note")),
    ## 查询汇总（KPI 行 + 未查到基因清单）：先看结果规模，再往下看逐基因注释。
    ## 与看板顶部同一套 value_box 样式，四个数字一行，窄屏自动折行。
    shiny::uiOutput(id("gene_stats")),
    bslib::card(fill = FALSE,
      bslib::card_header(.card_head("Gene information", "address-card")),
      ## 基因数可以很多（批量粘贴上百个 ID），固定高度 + 每页 5 行，卡片不会被撑爆
      DT::DTOutput(id("tbl_gene_info"), height = "auto", fill = FALSE)),
    ## 「窗口内 SV 计数」这张卡有两个视图，同一份数据的两个看法：
    ##   ① 全部基因汇总 —— 查询的基因窗口合并，每个样本一根柱（按类型堆叠）
    ##   ② 基因 × 基因组热图 —— 一行一个基因、一列一个基因组，格子里是计数；
    ##      基因多的时候靠它一屏看全，不用翻十几个分面
    ## 用页签切换而不是上下摆两张卡：它们回答的是同一个问题（"每个样本在这个
    ## 窗口里有多少 SV"），并排摆容易被当成两份不同的数据。
    ## （原来这里的「按基因分面」页签已挪到下面「区域分布」卡里 —— 分面图与
    ##  区域分布图都是"逐基因看"的长图，放在一起比挤在柱状图里更合逻辑。）
    bslib::card(fill = FALSE,
      bslib::card_header(.card_head("SVs in window: counts per sample", "chart-column",
        svg_btn(id("dl_gene_sample_svg")), csv_btn(id("dl_gene_sample_csv")))),
      bslib::card_body(fillable = FALSE, class = "p-0",
        shiny::div(style = "padding:10px 14px 0;",
          bslib::navset_pill(
            id = id("gene_sample_view"),
            bslib::nav_panel("All genes pooled", value = "all",
              shiny::div(style = "padding:6px 0 0;",
                shiny::plotOutput(id("plot_gene_sample_all"),
                  height = "auto", fill = FALSE))),
            bslib::nav_panel("Gene \u00d7 genome heatmap", value = "heat",
              shiny::div(style = "padding:6px 0 0;",
                ## 类型选择器只作用于这张热图：左栏是"全局过滤"，这里再按单类
                ## 拆开看，不用为了看 DEL 去把左栏另外四类全取消。
                shiny::div(style = paste("display:flex; gap:14px; align-items:flex-end;",
                                         "flex-wrap:wrap; padding:2px 0 6px;"),
                  shiny::div(style = "width:220px;", shiny::uiOutput(id("gene_heat_type_ui"))),
                  shiny::tags$span(class = "text-muted",
                    style = "font-size:0.8rem; padding-bottom:8px; max-width:560px;",
                    ## 一句话拼成单个字符串：前端 i18n 按文本节点整段匹配，
                    ## 拆成几个参数就会变成几个节点，词典里对不上
                    paste0("Only affects this heatmap: pick one SV type to compare, or keep ",
                           "\"All types\" to see the same numbers as the left filter panel. ",
                           "The CSV download always contains the full matrix (not truncated ",
                           "by the row / column limits of the plot)."))),
                shiny::plotOutput(id("plot_gene_heatmap"),
                  height = "auto", fill = FALSE))))))),
    ## ── 逐基因视图（合并卡）──────────────────────────────────────────────
    ## 原来这里是两张卡：「区域分布」（By region / Faceted by gene 两个页签）与
    ## 「INS / DEL 真实比例轨道」。三张图本身都是"一次看一个基因"的长图，而轨道卡
    ## 早就有自己的基因下拉 —— 同一页两个下拉、两套口径，用户得在两处各选一次，
    ## 很容易把两张图当成不同基因的结果。这里合并成一张卡：
    ##   顶部一个基因下拉（**只列当前过滤条件下真有 SV 的基因**），
    ##   下面三个页签 区域分布 / 各样本计数 / INS-DEL 轨道，切基因三张图一起换。
    ## 因为一次只画一个基因，原来那套「最多 12 个基因分面、超出截断写副标题」的
    ## 逻辑在这里不再适用，图高也不随基因数变化了。
    bslib::card(fill = FALSE,
      bslib::card_header(.card_head("Per-gene view: region, counts, INS / DEL track", "chart-pie",
        svg_btn(id("dl_gene_focus_svg")), csv_btn(id("dl_gene_focus_csv")))),
      bslib::card_body(fillable = FALSE, class = "p-0",
        shiny::div(style = paste("padding:12px 14px 0; display:flex; gap:16px;",
                                 "align-items:flex-end; flex-wrap:wrap;"),
          shiny::uiOutput(id("gene_focus_ui")),
          shiny::div(style = "padding-bottom:10px; flex:1 1 320px; min-width:240px;",
            shiny::tags$span(class = "text-muted", style = "font-size:0.8rem;",
              paste0("Only genes with at least one SV under the current filters are listed; ",
                     "switching the gene redraws all three tabs below.")))),
        shiny::div(style = "padding:6px 14px 0;",
          bslib::navset_pill(
            id = id("gene_focus_view"),
            bslib::nav_panel("By region", value = "region",
              shiny::div(style = "padding:6px 0 0;",
                shiny::plotOutput(id("plot_gene_region"),
                  height = "auto", fill = FALSE))),
            bslib::nav_panel("Counts per sample", value = "counts",
              shiny::div(style = "padding:6px 0 0;",
                shiny::plotOutput(id("plot_gene_sample"),
                  height = "auto", fill = FALSE))),
            bslib::nav_panel("INS / DEL track", value = "track",
              shiny::div(style = paste("display:flex; gap:16px; align-items:flex-end;",
                                       "flex-wrap:wrap; padding:8px 0 10px;"),
                shiny::div(style = "width:170px;", shiny::numericInput(id("insdel_len_min"), "Min length (bp)",
                  value = GB_INSDEL_LEN_MIN, min = 0, step = 10, width = "100%")),
                shiny::div(style = "width:190px;", shiny::selectInput(id("insdel_order"), "Lane order",
                  choices = c("By event count (descending)" = "n", "By sample name" = "name"), width = "100%")),
                shiny::div(style = "padding-bottom:6px;", shiny::checkboxInput(id("insdel_only_event"),
                  "Only genomes with events", value = FALSE)),
                shiny::tags$span(class = "text-muted",
                  style = "font-size:0.8rem; padding-bottom:10px; max-width:520px;",
                  ## 整段拼成一个字符串：前端 i18n 按文本节点整段匹配
                  paste0("Bar width = true bp span (not scaled); DEL is labelled \u2212N bp, INS +N bp ",
                         "and drawn as a vertical tick. Default 50 bp; set 0 to see 1\u20132 bp indels. ",
                         "Hover a bar for coordinates and region. This tab always shows INS / DEL ",
                         "only, regardless of the type and length filters on the left."))),
              shiny::div(style = "padding:0 0 12px;", shiny::uiOutput(id("insdel_plot_ui")))))))),
    bslib::card(fill = FALSE,
      bslib::card_header(.card_head("SV presence/absence matrix (merged across samples)", "table-cells",
        svg_btn(id("dl_sv_matrix_svg")), csv_btn(id("dl_sv_matrix_csv")))),
      shiny::div(style = "padding:12px; display:flex; gap:16px; align-items:flex-end; flex-wrap:wrap;",
        shiny::div(style = "width:180px;", shiny::numericInput(id("merge_pos_tol"), "Position tolerance (bp)",
          value = 100, min = 0, step = 10, width = "100%")),
        shiny::div(style = "width:180px;", shiny::numericInput(id("merge_len_tol"), "Length tolerance (bp)",
          value = 100, min = 0, step = 10, width = "100%")),
        shiny::div(shiny::tags$span(class = "text-muted", style = "font-size:0.8rem;",
          "Same chromosome, same type, and start/end plus length differences within tolerance → treated as the same SV."))),
      bslib::navset_pill(id = id("sv_matrix_view"),
        bslib::nav_panel("All SVs merged", value = "merged",
          shiny::div(style = "padding:8px 12px 12px;",
            shiny::plotOutput(id("plot_sv_matrix_merged"), height = "auto", fill = FALSE))),
        bslib::nav_panel("By gene", value = "gene",
          shiny::div(style = "padding:10px 12px 0;", shiny::uiOutput(id("sv_matrix_gene_ui"))),
          shiny::div(style = "padding:0 12px 12px;",
            shiny::plotOutput(id("plot_sv_matrix"), height = "auto", fill = FALSE)))),
      shiny::div(style = "padding:2px 12px 4px;",
        shiny::tags$span(class = "text-muted", style = "font-size:0.8rem;",
          "Table and CSV use 0 / 1 per sample: 1 = that sample carries the SV, 0 = it does not.")),
      DT::DTOutput(id("tbl_sv_matrix"))),
    bslib::card(fill = FALSE,
      bslib::card_header(.card_head("SVs in window (N samples = number of samples carrying the SV)", "table-list",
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

  ## 「口径说明」—— 只读 meta 里那几个数，不碰 sv 表。
  ## 两个版本说的不是一回事，按 meta$edition 分支（实现见下方 .gb_meta_note，
  ## 抽成函数是为了能脱离 Shiny 单测）。
  output[[id("kpi_note")]] <- shiny::renderUI({
    d <- dash()
    if (is.null(d) || is.null(d$meta)) return(NULL)
    .gb_meta_note(d$meta)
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
    cap <- if (!is.null(d) && nrow(d) >= 1000) "(showing at most 1000 rows)" else ""
    shiny::tags$span(class = "text-muted", style = "font-size:0.85rem;",
      sprintf("Matching records: %s %s", fmt(n), cap))
  })
  output[[id("tbl_shared")]] <- DT::renderDT({
    d <- shared_sv()
    if (is.null(d) || !nrow(d)) return(data.frame(Note = "No shared SVs match the current filters", check.names = FALSE))
    out <- data.table::copy(d)
    data.table::setnames(out, c("chr","start","end","type","len","n_samples"),
                         c("Chromosome","Start","End","Type","Length","Samples"))
    DT::datatable(as.data.frame(out), rownames = FALSE,
      options = list(pageLength = 15, dom = "tip", scrollX = TRUE)) |>
      DT::formatRound("Length", digits = 0)
  }, server = TRUE)

  overview_wide <- shiny::reactive({
    d <- dash()$type_chr
    if (is.null(d) || !nrow(d)) return(NULL)
    d <- d[, .(n = sum(n)), by = .(sample, type)]
    w <- data.table::dcast(d, sample ~ type, value.var = "n", fill = 0)
    data.table::setnames(w, "sample", "Sample")
    w[]
  })
  output[[id("tbl_overview")]] <- DT::renderDT({
    w <- overview_wide()
    if (is.null(w)) return(data.frame(Note = "No data under the current filters", check.names = FALSE))
    DT::datatable(as.data.frame(w), rownames = FALSE,
      options = list(pageLength = 15, dom = "tip", scrollX = TRUE))
  }, server = TRUE)
  output[[id("dl_overview_csv")]] <- shiny::downloadHandler(
    filename = function() paste0("sv_overview_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      w <- overview_wide()
      if (is.null(w)) w <- data.table::data.table(Note = "No data")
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
      "Please enter at least one gene ID."))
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
        "Enter one or more gene IDs, then click \"Search\"."))
    }
    r <- tryCatch(gene_result(), error = function(e) NULL)
    if (is.null(r)) return(NULL)
    ## 「一个都没查到」不算错误：下面的汇总卡会把查询数、未查到清单都列出来，
    ## 这里只报真正的输入错误（没填 ID、库里没连接等）。
    if (!isTRUE(r$ok) && !length(r$not_found)) {
      return(shiny::div(class = "syri-note syri-note-warn", shiny::icon("triangle-exclamation"),
        shiny::tags$span(r$message)))
    }
    ## 数字与「未查到」清单都搬到了下面的汇总卡（gene_stats）。逐基因的三张图
    ## 改成「一个基因下拉 + 三个页签」后不再有分面截断问题，但用户未必知道下面
    ## 那张卡一次只画一个基因 —— 多于一个时提示一句去哪里换。
    n_gene_hit <- if (is.null(gene_hits())) 0L else data.table::uniqueN(gene_hits()$Gene)
    if (n_gene_hit > 1L)
      shiny::tags$p(class = "text-muted", style = "font-size:0.85rem;",
        sprintf(paste0("%s genes have SVs in their windows \u2014 the per-gene views below ",
                       "(region / counts / INS-DEL track) show one gene at a time; ",
                       "switch it with the \u201cGene\u201d dropdown there."), fmt(n_gene_hit)))
  })

  ## ---- 搜索汇总：查询规模 + 未查到清单 -------------------------------------
  ##  四个数字的口径（都在「本次提交」范围内，不是全库）：
  ##    Genes queried : 提交并去重后的基因 ID 数（r$n_genes）
  ##    Not found     : 参考注释里查不到的基因（r$not_found）
  ##    Genes with SV : 窗口内至少命中一条 SV 的基因数
  ##    SV records    : 命中行数，一行 = 一条 SV 在某个样本里的一次记录
  ##  后两个走 gene_hits()，因此与下面三张图、两张表**同一口径**（含左侧类型/
  ##  长度过滤 与「≥N 样本」过滤），图上 0 条时这里也一定是 0。
  gene_sv_stats <- shiny::reactive({
    h <- gene_hits()
    if (is.null(h) || !nrow(h)) return(list(n_gene = 0L, n_sv = 0L, n_smp = 0L))
    list(n_gene = as.integer(data.table::uniqueN(h$Gene)),
         n_sv   = as.integer(nrow(h)),
         n_smp  = as.integer(data.table::uniqueN(h$sample)))
  })
  output[[id("gene_stats")]] <- shiny::renderUI({
    if (is.null(val("gene_query")) || val("gene_query") == 0) return(NULL)
    r <- tryCatch(gene_result(), error = function(e) NULL)
    ## 「一个都没查到」时 gb_gene_query_multi 会返回 ok = FALSE，但那恰恰是最该
    ## 显示「查了几个 / 都没查到」的时候，所以这里不能跟着 ok 一起退回 ——
    ## 只有「连基因 ID 都没提交」这种真错误才交给 gene_note。
    if (is.null(r)) return(NULL)
    n_not <- length(r$not_found)
    has_gene <- !is.null(r$genes) && nrow(r$genes) > 0L
    if (!has_gene && n_not == 0L) return(NULL)
    s <- gene_sv_stats()
    shiny::tagList(
      bslib::layout_column_wrap(width = "220px", gap = "12px",
        bslib::value_box("Genes queried", fmt(r$n_genes),
          shiny::tags$p(class = "small text-muted mb-0", "in this search"),
          theme = "primary", showcase = shiny::icon("magnifying-glass")),
        bslib::value_box("Not found", fmt(n_not),
          shiny::tags$p(class = "small text-muted mb-0",
            if (n_not > 0L) "not in the annotation" else "all genes found"),
          theme = if (n_not > 0L) "warning" else "success",
          showcase = shiny::icon("circle-question")),
        bslib::value_box("Genes with SV", fmt(s$n_gene),
          shiny::tags$p(class = "small text-muted mb-0", "at least one SV in window"),
          theme = "info", showcase = shiny::icon("dna")),
        bslib::value_box("SV records", fmt(s$n_sv),
          shiny::tags$p(class = "small text-muted mb-0",
            sprintf("in these windows, across %d samples", s$n_smp)),
          theme = "secondary", showcase = shiny::icon("layer-group"))),
      if (n_not > 0L)
        shiny::div(class = "syri-note syri-note-warn",
          shiny::icon("triangle-exclamation"),
          ## 三段各自独立成元素：前端 i18n 是按文本节点整段匹配的，串在一段里
          ## 就没法逐句翻（数字与基因名还得原样保留）。
          shiny::tags$span(
            shiny::tags$strong(sprintf("Not found (%d):", n_not)),
            " ",
            shiny::tags$code(paste(r$not_found, collapse = ", ")),
            shiny::tags$span(class = "d-block mt-1",
              sprintf("Check the spelling, or the gene is absent from the %s annotation.",
                      ref_name())))),
      ## 基因找到了但一条 SV 都没落在窗口里：单独说一句，别让用户以为查询失败。
      ## （一个基因都没查到时上面的黄条已经说清楚了，这里不重复。）
      if (s$n_sv == 0L && has_gene)
        shiny::div(class = "syri-note syri-note-info", shiny::icon("circle-info"),
          shiny::tags$span(paste0("No SV falls in the windows of these genes under the ",
                                  "current type / length / sample filters.")))
    )
  })

  ## ---- 基因信息表（每页 5 行） --------------------------------------------
  ##  原先是手写 <table>，基因一多就一路拉到底，把下面的图和表全推下去；
  ##  换成 DT 后固定每页 5 行、自带翻页与排序，Start / End 也从小字串拆成
  ##  数值列，点表头就能按坐标排。
  gene_info_table <- shiny::reactive({
    r <- tryCatch(gene_result(), error = function(e) NULL)
    if (is.null(r) || !isTRUE(r$ok) || is.null(r$genes) || !nrow(r$genes)) return(NULL)
    g <- r$genes
    n <- nrow(g)
    ## 老库可能没有某列：缺列按 NA 补齐，别让 sprintf 拿到 NULL 返回长度 0
    col_num <- function(x) if (is.null(x)) rep(NA_real_, n) else as.numeric(x)
    col_chr <- function(x, na = "Unknown") {
      if (is.null(x)) return(rep(na, n))
      x <- as.character(x); x[is.na(x) | !nzchar(x)] <- na; x
    }
    data.table::data.table(
      Gene = col_chr(g$gene, ""),
      Chromosome = col_chr(g$chr, ""),
      Start = col_num(g$start),
      End = col_num(g$end),
      Strand = col_chr(g$strand),
      `Length (bp)` = col_num(g$length),
      `CDS / 5'UTR / 3'UTR` = sprintf("%s / %s / %s",
        fmt(col_num(g$n_cds)), fmt(col_num(g$n_utr5)), fmt(col_num(g$n_utr3))))
  })
  output[[id("tbl_gene_info")]] <- DT::renderDT({
    d <- gene_info_table()
    if (is.null(d) || !nrow(d)) {
      note <- if (is.null(val("gene_query")) || val("gene_query") == 0)
        "Query one or more genes to see their annotation here"
      else "None of the queried genes were found in the annotation"
      return(DT::datatable(data.frame(Note = note, check.names = FALSE),
        rownames = FALSE, options = list(dom = "t")))
    }
    DT::datatable(as.data.frame(d), rownames = FALSE,
      options = list(pageLength = 5, lengthChange = FALSE, dom = "tip",
                     scrollX = TRUE, order = list(list(0, "asc")))) |>
      DT::formatRound(c("Start", "End", "Length (bp)"), digits = 0)
  }, server = TRUE)

  gene_n_genes <- shiny::reactive({
    h <- gene_hits()
    if (is.null(h) || !nrow(h)) return(1L)
    data.table::uniqueN(h$Gene)
  })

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
    shiny::validate(shiny::need(!is.null(s) && nrow(s), "No SVs hit under the current conditions"))
    gb_plot_gene_sample(s, pooled_genes = gene_n_genes())
  })
  output[[id("plot_gene_sample_all")]] <- shiny::renderPlot({
    plot_gene_sample_all()
  }, res = 96, height = 430)
  ## 两个视图都保持渲染：切页签时图已经算好了，不会先白一下再画
  shiny::outputOptions(output, id("plot_gene_sample_all"), suspendWhenHidden = FALSE)

  ## ---- 视图②：基因 × 基因组 SV 计数热图 ------------------------------------
  ## 行 = 本次查询里查到的基因（按提交顺序），列 = 库里的基因组（有 SV 的按数量
  ## 从多到少，一条都没有的按名字排在右边）。
  ## 这里**不**套用 GB_FACET_MAX_GENES（12）—— 热图本来就是为了"一屏看几十行"
  ## 准备的，一屏能看全才是它的意义；行/列各有独立上限（GB_HEAT_*）。
  ## 0 格子照样画：它表示"该基因组在这个基因窗口里没有 SV"，是结论不是缺数据。
  gene_heat_genes <- shiny::reactive({
    r <- tryCatch(gene_result(), error = function(e) NULL)
    found <- if (is.null(r) || is.null(r$genes) || !nrow(r$genes)) character(0)
             else unique(as.character(r$genes$gene))
    found <- found[nzchar(found)]
    if (!length(found)) return(character(0))
    ## 先按用户提交顺序（提交了但库里没有的不算），其余的（正常情况下不会有）
    ## 按库返回的顺序补在后面 —— 保证热图行序和提交顺序、分面顺序一致
    ids <- gene_ids_clean()
    c(ids[ids %in% found], setdiff(found, ids))
  })
  gene_heat_rows <- shiny::reactive(
    max(1L, min(length(gene_heat_genes()), GB_HEAT_MAX_GENES)))
  ## 列数只用于算导出宽度：取「库里的样本」与「命中里出现的样本」的较大者，
  ## 同样受 GB_HEAT_MAX_SAMPLES 限制
  gene_heat_cols <- shiny::reactive({
    h <- gene_hits()
    n_smp <- if (is.null(h) || !nrow(h)) 0L else data.table::uniqueN(h$sample)
    s <- tryCatch(samples_r(), error = function(e) NULL)
    max(1L, min(as.integer(max(n_smp, length(s))), GB_HEAT_MAX_SAMPLES))
  })

  ## 计数卡的两个下载按钮都跟着当前页签走（all = 汇总柱状 / heat = 热图），
  ## 否则用户切到热图、点下载，拿到的却是柱状图
  sample_view <- function() {
    v <- val("gene_sample_view")
    if (is.null(v) || !nzchar(as.character(v))) "all" else as.character(v)
  }

  ## ---- 热图的「SV 类型」选择器 --------------------------------------------
  ## 口径说明：左栏是全局过滤（决定"能拿到哪些 SV"），这里只是在这批命中里
  ## 再按单类拆开看，**不会**把左栏没勾的类型放进来 —— 所以选项直接取左栏
  ## 当前勾选的类型，避免出现"选了 DUP 却是全 0，因为左栏把 DUP 取消了"。
  heat_type_choices <- shiny::reactive({
    t <- tryCatch(types_r(), error = function(e) NULL)
    t <- as.character(t)
    t <- t[t %in% SYRI_TYPE_DISPLAY_ORDER]         # 按固定展示顺序，不随勾选顺序跳
    SYRI_TYPE_DISPLAY_ORDER[SYRI_TYPE_DISPLAY_ORDER %in% t]
  })
  heat_type_sel <- shiny::reactive({
    ch <- heat_type_choices()
    v <- val("gene_heat_type")
    v <- if (is.null(v) || !length(v)) "all" else as.character(v)[[1]]
    if (!identical(v, "all") && !(v %in% ch)) "all" else v
  })
  output[[id("gene_heat_type_ui")]] <- shiny::renderUI({
    ch <- heat_type_choices()
    shiny::selectInput(id("gene_heat_type"), "SV type shown",
      choices = c("All types (per the left filters)" = "all", stats::setNames(ch, ch)),
      selected = heat_type_sel(), width = "100%")
  })

  ## 命中按选中的类型再过滤一次；该类一条都没有时返回 NULL —— 热图会画出
  ## 全 0 网格（"这类 SV 在这些窗口里没有"本身就是结论），而不是空白/报错
  gene_heat_agg <- shiny::reactive({
    h <- gene_hits()
    if (is.null(h) || !nrow(h)) return(NULL)
    t <- heat_type_sel()
    if (!identical(t, "all")) {
      h <- h[as.character(h$type) == t]
      if (!nrow(h)) return(NULL)
    }
    h[, .(n = .N), keyby = .(Gene, sample)]
  })
  plot_gene_heatmap <- shiny::reactive({
    g <- gene_heat_genes()
    shiny::validate(shiny::need(length(g) > 0L,
      "No queried gene was found in the annotation, so there is nothing to show"))
    t <- heat_type_sel()
    gb_plot_gene_heatmap(gene_heat_agg(), genes = g, samples = samples_r(),
                         sv_type = if (identical(t, "all")) NULL else t)
  })
  output[[id("plot_gene_heatmap")]] <- shiny::renderPlot({
    plot_gene_heatmap()
  }, res = 96, height = function() gb_heat_height(gene_heat_rows()))
  shiny::outputOptions(output, id("plot_gene_heatmap"), suspendWhenHidden = FALSE)

  ## SVG 也只有一个按钮，跟着页签走（all = 汇总柱状 / heat = 热图）
  output[[id("dl_gene_sample_svg")]] <- shiny::downloadHandler(
    filename = function() paste0(
      if (identical(sample_view(), "heat")) "gene_heatmap_" else "gene_sample_all_",
      format(Sys.time(), "%Y%m%d_%H%M%S"), ".svg"),
    content = function(file) {
      if (identical(sample_view(), "heat")) {
        g <- tryCatch(plot_gene_heatmap(), error = function(e) NULL)
        if (is.null(g)) return(.syri_save_svg_placeholder(file, "No gene to show"))
        ## 格子宽度固定（约 0.32in/列），基因组多时导出图跟着变宽，数字不挤
        return(.syri_save_svg(g, file,
                              max(7, 2.6 + 0.32 * gene_heat_cols()),
                              gb_heat_height(gene_heat_rows()) / 96))
      }
      g <- tryCatch(plot_gene_sample_all(), error = function(e) NULL)
      if (is.null(g)) .syri_save_svg_placeholder(file, "No SV in this window")
      else .syri_save_svg(g, file, 10, 5.5)
    })

  ## 与其它卡一致：CSV 跟着当前页签走（热图 → 基因 × 基因组矩阵；汇总 → 样本 × 类型）
  ## 热图的 CSV **不做行/列截断**：图为了可读只画前 60 行 / 40 列，数据本身是全的。
  output[[id("dl_gene_sample_csv")]] <- shiny::downloadHandler(
    filename = function() {
      ts <- format(Sys.time(), "%Y%m%d_%H%M%S")
      if (!identical(sample_view(), "heat")) return(paste0("gene_sample_counts_", ts, ".csv"))
      ## 文件名带上类型口径，两个 CSV 混在一个文件夹里也分得清
      t <- heat_type_sel()
      paste0("gene_genome_matrix_", if (identical(t, "all")) "alltypes" else t, "_", ts, ".csv")
    },
    content = function(file) {
      if (identical(sample_view(), "heat")) {
        g <- gene_heat_genes()
        gh <- if (!length(g)) NULL
              else gb_gene_heat_grid(gene_heat_agg(), genes = g, samples = samples_r(),
                                     max_genes = Inf, max_samples = Inf)
        if (is.null(gh) || is.null(gh$grid)) {
          data.table::fwrite(data.table::data.table(Note = "No gene to show"), file, bom = TRUE)
          return(invisible(NULL))
        }
        w <- gb_gene_heat_wide(gh$grid, gh$genes, gh$samples)
        data.table::fwrite(w, file, bom = TRUE)
        return(invisible(NULL))
      }
      d <- gene_summary_all()
      if (is.null(d) || !nrow(d)) {
        data.table::fwrite(data.table::data.table(Note = "No SV in this window"), file, bom = TRUE)
        return(invisible(NULL))
      }
      d <- data.table::copy(d)
      data.table::setnames(d, c("sample", "type", "n"), c("Genome", "SV_type", "SV_count"))
      data.table::fwrite(d, file, bom = TRUE)
    })

  ## =====================================================================
  ##  逐基因视图：一个基因下拉 + 三个页签（区域分布 / 各样本计数 / INS-DEL 轨道）
  ##  三张图都是"一次看一个基因"，共用同一个下拉，切基因一起换。
  ## =====================================================================
  ## 下拉只列「窗口里真有 SV」的基因：一条都没命中的基因选过去只会是三张空图。
  gene_focus_choices <- shiny::reactive({
    h <- tryCatch(gene_hits(), error = function(e) NULL)
    if (is.null(h) || !nrow(h)) return(character(0))
    r <- tryCatch(gene_result(), error = function(e) NULL)
    found <- if (is.null(r) || is.null(r$genes)) character(0)
             else as.character(r$genes$gene)
    gb_focus_genes(found, as.character(h$Gene))
  })
  ## 当前选中的基因：选项缩水（换过滤条件）后原选择可能已不在列表里，退回第一个
  gene_focus_sel <- shiny::reactive({
    ch <- gene_focus_choices()
    if (!length(ch)) return(NULL)
    sel <- val("gene_focus")
    sel <- if (is.null(sel)) "" else as.character(sel)
    if (!nzchar(sel) || !(sel %in% ch)) sel <- ch[[1L]]
    sel
  })
  output[[id("gene_focus_ui")]] <- shiny::renderUI({
    ch <- gene_focus_choices()
    if (!length(ch)) {
      return(shiny::div(style = "width:300px; padding-bottom:10px;",
        shiny::tags$span(class = "text-muted", style = "font-size:0.8rem;",
          "No queried gene has an SV in its window under the current filters.")))
    }
    shiny::div(style = "width:280px;",
      shiny::selectInput(id("gene_focus"), "Gene",
        choices = stats::setNames(ch, ch),
        selected = gene_focus_sel(), width = "100%"))
  })

  ## 逐基因口径的汇总表：同一份命中，按当前选中的基因过滤
  gene_summary_focus <- shiny::reactive({
    s <- gene_summary(); sel <- gene_focus_sel()
    if (is.null(s) || !nrow(s) || is.null(sel)) return(NULL)
    s[as.character(Gene) == sel]
  })
  gene_region_focus <- shiny::reactive({
    s <- gene_region_summary(); sel <- gene_focus_sel()
    if (is.null(s) || !nrow(s) || is.null(sel)) return(NULL)
    s[as.character(Gene) == sel]
  })

  ## ---- 页签①：各样本计数（单基因，不再分面） ------------------------------
  plot_gene_sample <- shiny::reactive({
    s <- gene_summary_focus()
    shiny::validate(shiny::need(!is.null(s) && nrow(s), "No SVs hit under the current conditions"))
    gb_plot_gene_sample(s, focus_gene = gene_focus_sel())
  })
  output[[id("plot_gene_sample")]] <- shiny::renderPlot({ plot_gene_sample() }, res = 96,
    height = function() gb_facet_height(1L))
  shiny::outputOptions(output, id("plot_gene_sample"), suspendWhenHidden = FALSE)

  ## ---- 页签②：区域分布（单基因） ------------------------------------------
  plot_gene_region <- shiny::reactive({
    s <- gene_region_focus()
    shiny::validate(shiny::need(!is.null(s) && nrow(s), "No SVs hit under the current conditions"))
    gb_plot_gene_region(s, focus_gene = gene_focus_sel())
  })
  output[[id("plot_gene_region")]] <- shiny::renderPlot({ plot_gene_region() }, res = 96,
    height = function() gb_facet_height(1L, per = 190L))
  shiny::outputOptions(output, id("plot_gene_region"), suspendWhenHidden = FALSE)

  ## ---- 合并卡的下载：一对按钮跟着当前页签走 -------------------------------
  ## 切到哪个页签就导哪张图/哪份数据，不能出现"在看轨道、下载到区域分布"。
  focus_view <- function() {
    v <- val("gene_focus_view")
    if (is.null(v) || !nzchar(as.character(v))) "region" else as.character(v)
  }
  focus_tag <- function() {
    g <- gene_focus_sel()
    paste0(if (is.null(g)) "gene" else g, "_", focus_view(), "_",
           format(Sys.time(), "%Y%m%d_%H%M%S"))
  }
  output[[id("dl_gene_focus_svg")]] <- shiny::downloadHandler(
    filename = function() paste0("gene_", focus_tag(), ".svg"),
    content = function(file) {
      v <- focus_view()
      g <- tryCatch({
        if (identical(v, "track")) insdel_plot_obj()
        else if (identical(v, "counts")) plot_gene_sample()
        else plot_gene_region()
      }, error = function(e) NULL)
      if (is.null(g)) return(.syri_save_svg_placeholder(file, "No SV in this window"))
      if (identical(v, "track"))
        .syri_save_svg(g, file, 11, max(3.5, insdel_height() / 108))
      else if (identical(v, "counts"))
        .syri_save_svg(g, file, 10, max(3, gb_facet_height(1L) / 96))
      else
        .syri_save_svg(g, file, 8, max(3, gb_facet_height(1L, per = 190L) / 96))
    })
  output[[id("dl_gene_focus_csv")]] <- shiny::downloadHandler(
    filename = function() paste0("gene_", focus_tag(), ".csv"),
    content = function(file) {
      v <- focus_view()
      ## 轨道页签的事件表由下面的 gene_insdel_csv_fill() 统一导出（只留一处逻辑）
      if (identical(v, "track")) {
        return(gene_insdel_csv_fill(file))
      }
      if (identical(v, "counts")) {
        s <- gene_summary_focus()
        d <- if (is.null(s) || !nrow(s))
          data.table::data.table(Note = "No SV in this window under the current conditions")
        else {
          x <- data.table::data.table(
            Gene = as.character(s$Gene), Genome = as.character(s$sample),
            SV_type = as.character(s$type), SV_count = as.integer(s$n))
          data.table::setorder(x, Genome, SV_type)
          x
        }
        return(data.table::fwrite(d, file, bom = TRUE))
      }
      s <- gene_region_focus()
      d <- if (is.null(s) || !nrow(s))
        data.table::data.table(Note = "No SV in this window under the current conditions")
      else {
        x <- data.table::data.table(
          Gene = as.character(s$Gene), Region = as.character(s$region),
          SV_count = as.integer(s$n))
        data.table::setorder(x, -SV_count)
        x
      }
      data.table::fwrite(d, file, bom = TRUE)
    })

  ## ---- 页签③：INS / DEL 真实比例轨道 --------------------------------------
  ## 基因下拉在合并卡的顶部（gene_focus_sel），这里不再有自己的下拉 ——
  ## 原来两个下拉会让用户在两处各选一次，看图时容易错位。
  insdel_data <- shiny::reactive({
    r <- gene_result()
    if (!isTRUE(r$ok) || is.null(r$genes) || !nrow(r$genes)) return(NULL)
    sel <- gene_focus_sel()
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
      "Enter a gene ID and click \"Search\" first."))
    lmin <- insdel_len_min()
    g_sel <- gene_focus_sel()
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
  ## 轨道页签的 CSV：合并卡的按钮（dl_gene_focus_csv）在轨道页签下调用这个函数，
  ## 保持只有一处导出逻辑。
  gene_insdel_csv_fill <- function(file) {
    d <- insdel_data()
    ev <- if (is.null(d)) NULL else d$events
    if (is.null(ev) || !nrow(ev)) {
      ev <- data.table::data.table(Note = "No INS / DEL events under the current conditions")
    } else {
      ev <- ev[, .(Gene, Sample = sample, Type = type, Start = start, End = end,
                   Length = len, Region = region, Records = n_rec)]
      data.table::setorder(ev, Gene, Sample, Type, Start)
    }
    data.table::fwrite(ev, file, bom = TRUE)
    invisible(NULL)
  }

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
  ## 「按基因」页签的基因下拉：选项来自当前矩阵里的基因，即窗口内真有 SV 的
  ## 基因（左侧类型/长度过滤变了，选项跟着变，选中的基因掉了就退回第一个）。
  sv_matrix_genes <- shiny::reactive({
    m <- sv_matrix_data()
    if (is.null(m) || is.null(m$svs) || !nrow(m$svs)) return(character(0))
    unique(as.character(m$svs$Gene))
  })
  sv_matrix_gene_sel <- shiny::reactive({
    ch <- sv_matrix_genes()
    if (!length(ch)) return(NULL)
    sel <- val("sv_matrix_gene")
    sel <- if (is.null(sel)) "" else as.character(sel)
    if (!nzchar(sel) || !(sel %in% ch)) sel <- ch[[1L]]
    sel
  })
  output[[id("sv_matrix_gene_ui")]] <- shiny::renderUI({
    ch <- sv_matrix_genes()
    if (!length(ch)) {
      return(shiny::div(style = "padding-bottom:10px;",
        shiny::tags$span(class = "text-muted", style = "font-size:0.8rem;",
          "No queried gene has an SV in its window under the current filters.")))
    }
    shiny::div(style = "width:280px; padding-bottom:10px;",
      shiny::selectInput(id("sv_matrix_gene"), "Gene",
        choices = stats::setNames(ch, ch),
        selected = sv_matrix_gene_sel(), width = "100%"))
  })
  plot_sv_matrix_obj <- shiny::reactive({
    m <- sv_matrix_data()
    shiny::validate(shiny::need(!is.null(m) && !is.null(m$mat) && nrow(m$mat),
      "No SVs to display under the current conditions."))
    gb_plot_sv_matrix(m, gene = sv_matrix_gene_sel())
  })
  ## 同一个数据源，第二种画法：所有 SV 池化成一张图（不分面、不按基因截断）
  plot_sv_matrix_merged_obj <- shiny::reactive({
    m <- sv_matrix_data()
    shiny::validate(shiny::need(!is.null(m) && !is.null(m$mat) && nrow(m$mat),
      "No SVs to display under the current conditions."))
    gb_plot_sv_matrix(m, merged = TRUE)
  })
  ## 绘图函数内部按 GB_MATRIX_MAX_ROWS 截行、按 GB_FACET_MAX_GENES 截基因，
  ## 这里用同一组上限算高度，屏幕显示与导出的 SVG 才对得上。
  ## 「按基因」现在是单基因视图：行数 = 选中基因的 SV 数，没有分面条。
  sv_matrix_height <- shiny::reactive({
    m <- sv_matrix_data(); sel <- sv_matrix_gene_sel()
    if (is.null(m) || is.null(m$svs) || is.null(sel)) return(320L)
    s <- m$svs[as.character(Gene) == sel]
    n <- min(nrow(s), GB_MATRIX_MAX_ROWS)
    as.integer(max(320L, min(GB_FACET_MAX_PX, n * GB_MATRIX_ROW_PX + 90L)))
  })
  ## 池化图没有分面，行数是唯一变量；高度只按行算，多留 110px 给标题与 x 轴
  sv_matrix_merged_height <- shiny::reactive({
    m <- sv_matrix_data()
    if (is.null(m) || is.null(m$svs)) return(320L)
    n <- min(nrow(m$svs), GB_MATRIX_MAX_ROWS)
    as.integer(max(320L, min(GB_FACET_MAX_PX, n * GB_MATRIX_ROW_PX + 110L)))
  })
  output[[id("plot_sv_matrix")]] <- shiny::renderPlot({
    plot_sv_matrix_obj()
  }, res = 96, height = function() sv_matrix_height())
  shiny::outputOptions(output, id("plot_sv_matrix"), suspendWhenHidden = FALSE)
  output[[id("plot_sv_matrix_merged")]] <- shiny::renderPlot({
    plot_sv_matrix_merged_obj()
  }, res = 96, height = function() sv_matrix_merged_height())
  shiny::outputOptions(output, id("plot_sv_matrix_merged"), suspendWhenHidden = FALSE)
  ## 哪张图在屏幕上，SVG / 表格 / CSV 就跟着哪张（两张图的横轴一样，行组织方式不同）。
  ## 页签值还没送到服务端时，按默认显示的「全部 SV 合并」处理。
  sv_matrix_is_merged <- function() {
    v <- val("sv_matrix_view")
    if (is.null(v)) return(TRUE)
    identical(as.character(v), "merged")
  }
  output[[id("dl_sv_matrix_svg")]] <- shiny::downloadHandler(
    filename = function() paste0("sv_matrix_",
      if (sv_matrix_is_merged()) "merged_" else "",
      format(Sys.time(), "%Y%m%d_%H%M%S"), ".svg"),
    content = function(file) {
      merged <- sv_matrix_is_merged()
      g <- tryCatch(if (merged) plot_sv_matrix_merged_obj() else plot_sv_matrix_obj(),
                    error = function(e) NULL)
      if (is.null(g)) .syri_save_svg_placeholder(file, "No SV to show")
      else .syri_save_svg(g, file, 11,
             max(3.5, (if (merged) sv_matrix_merged_height() else sv_matrix_height()) / 96))
    })
  sv_matrix_wide <- shiny::reactive({
    m <- sv_matrix_data()
    if (is.null(m) || is.null(m$svs) || !nrow(m$svs)) return(NULL)
    grid <- m$svs[, .(sample = m$all_samples), by = .(Gene, sv_ord, label)]
    grid <- merge(grid, m$mat[, .(Gene, sv_ord, sample, present = 1L)],
                  by = c("Gene", "sv_ord", "sample"), all.x = TRUE)
    grid[is.na(present), present := 0L]
    ## 0/1 而不是 Present/None：表格里一眼扫过去是数字矩阵，导出的 CSV 也直接能算
    ## （求和 = 携带该 SV 的样本数），不用再做文本替换。
    grid[, present := as.integer(present == 1L)]
    wide <- data.table::dcast(grid, Gene + sv_ord + label ~ sample,
                              value.var = "present", fill = 0L)
    wide <- wide[order(Gene, sv_ord)]
    wide[, sv_ord := NULL]
    data.table::setnames(wide, c("label"), c("SV"))
    ## 表格与 CSV 都跟随页签：「全部 SV 合并」= 全部基因；「按基因」= 当前选中的那一个
    ## 基因。看图看到哪个基因、下面的表就是哪个基因，不会出现「图是 B、表是 A」。
    ## 两种口径都不受绘图 120 行上限截断，导出的仍是完整矩阵。
    if (!sv_matrix_is_merged()) {
      sel <- sv_matrix_gene_sel()
      if (!is.null(sel)) wide <- wide[as.character(Gene) == sel]
    }
    wide
  })
  output[[id("tbl_sv_matrix")]] <- DT::renderDT({
    w <- sv_matrix_wide()
    if (is.null(w) || !nrow(w)) {
      return(DT::datatable(data.table::data.table(Note = "No SVs to display under the current conditions"),
                           rownames = FALSE, options = list(dom = "t")))
    }
    DT::datatable(as.data.frame(w), rownames = FALSE,
      options = list(pageLength = 15, dom = "tip", scrollX = TRUE))
  }, server = TRUE)
  output[[id("dl_sv_matrix_csv")]] <- shiny::downloadHandler(
    filename = function() {
      tag <- if (sv_matrix_is_merged()) "merged" else {
        s <- sv_matrix_gene_sel(); if (is.null(s)) "by_gene" else s }
      paste0("sv_matrix_", tag, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv")
    },
    content = function(file) {
      w <- sv_matrix_wide()
      if (is.null(w)) w <- data.table::data.table(Note = "No data")
      data.table::fwrite(w, file, bom = TRUE)
    })

  ## ---- 窗口内 SV 明细 -----------------------------------------------------
  gene_detail <- shiny::reactive({
    h <- gene_hits()
    if (is.null(h) || !nrow(h)) return(NULL)
    d <- data.table::copy(h)
    data.table::setnames(d,
      c("Gene","sample","type","len","region","chr","start","end","id","n_samples"),
      c("Gene","Sample","Type","Length","Region","Chr","Start","End","ID","N samples"))
    keep <- intersect(c("Gene","Sample","Type","Length","Region","Chr","Start","End","ID","N samples"), names(d))
    data.table::setcolorder(d, keep)
    d[order(Gene, -`N samples`, Sample, Start, End)]
  })
  output[[id("tbl_gene_detail")]] <- DT::renderDT({
    d <- gene_detail()
    if (is.null(d)) return(data.frame(Note = "No SVs hit in this window", check.names = FALSE))
    DT::datatable(as.data.frame(d), rownames = FALSE,
      options = list(pageLength = 15, dom = "tip", scrollX = TRUE)) |>
      DT::formatRound("Length", digits = 0)
  }, server = TRUE)
  output[[id("dl_gene_detail_csv")]] <- shiny::downloadHandler(
    filename = function() paste0("gene_sv_detail_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      d <- gene_detail()
      if (is.null(d)) d <- data.table::data.table(Note = "No SVs hit in this window")
      data.table::fwrite(d, file, bom = TRUE)
    })
  invisible(NULL)
}
