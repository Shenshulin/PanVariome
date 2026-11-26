## =============================================================================
##  pg_module.R  --  泛基因组分析（PanGenome Explorer）
##
##  由 D:\TYS\PEP-UGT\OrthoFinder\PanGenomeShiny 整体并入 syri_suite，作为
##  顶层导航「泛基因组分析」一个页签，内部再分 8 个子页：
##    ① 在线计算  ② 数据  ③ 泛基因组组成  ④ Core-Pan 曲线  ⑤ 拷贝数热图
##    ⑥ 多状态 OG 关联  ⑦ 双状态 OG 关联  ⑧ 单 OG 检索  说明
##
##  与独立版的关系：
##    · 计算与绘图逻辑 100% 沿用 R/pg_utils.R + R/pg_plots.R（未改一行）；
##    · 界面改用 syri_suite 的设计系统（bslib 卡片 + #2471A3 主色），
##      以免和本应用的白卡/浅灰底风格冲突；
##    · 所有 input/output ID 与独立版逐字一致，server.R 里的反应链也是同一套，
##      因此本文件里的 pg_server() 与独立版 app.R 的 server 等价。
##
##  依赖：pg_utils.R / pg_plots.R 必须在本文件之前 source（见 global.R）。
## =============================================================================

## ---- 导出控件（宽高 dpi + PNG/PDF）------------------------------------------
##
##  2026-11-04：预览与导出共用同一份尺寸。改宽度/高度输入框后：
##    · 预览画布按「导出宽高比」立刻重画（见 pg_preview_h()）；
##    · 输入框右侧实时显示英寸与像素，用户能直接判断这个尺寸够不够用。
##  以前两者是脱钩的：输入框只影响下载文件，屏幕上的图永远一个样子，
##  只有下载下来才发现字号/图例挤在一起。

## 各图的默认导出尺寸（英寸）。预览与 export_ui 都从这里取，避免两处写错。
PG_EXPORT_SIZE <- list(
  p_donut   = c(w = 7,  h = 5),
  p_occ     = c(w = 7,  h = 5),
  p_stack   = c(w = 8,  h = 6),
  p_curve   = c(w = 9,  h = 6),
  p_heat    = c(w = 12, h = 7),
  p_volcano = c(w = 12, h = 8),
  p_two     = c(w = 14, h = 10),
  p_single  = c(w = 6,  h = 5)
)

## 取某个图的导出尺寸（输入框为空/非法时回落到默认值）
pg_export_size <- function(input, id, suffix = c("w", "h")) {
  sz <- PG_EXPORT_SIZE[[id]] %||% c(w = 8, h = 6)
  v <- lapply(suffix, function(s) {
    x <- suppressWarnings(as.numeric(input[[paste0(id, "_", s)]]))
    if (!length(x) || is.na(x) || x <= 0) sz[[s]] else x
  })
  stats::setNames(unlist(v), suffix)
}

#' 预览画布高度（px）
#'
#' 画布宽度就是卡片内容区宽度（plotOutput 的 width = "auto"），
#' 这里按导出尺寸的 h/w 反推高度，于是预览的长宽比 = 下载文件的长宽比。
#' 高度上下限只是为了防止 2×60 这种极端输入把页面撑爆，
#' 触到限值时预览会偏一点，输入框右侧的像素提示仍然是准确的。
pg_preview_h <- function(session, input, id, min_px = 120, max_px = 1000) {
  sz <- pg_export_size(input, id)
  cw <- session$clientData[[paste0("output_", id, "_width")]]
  if (is.null(cw) || !is.finite(cw) || cw < 80) cw <- 760   # 首帧/隐藏页签时的兜底宽度
  ## 宽度按 20px 取整：图变高可能把页面竖向滚动条挤出来，视口宽度跟着变 15px 左右，
  ## 若直接用它算高度会和「滚动条出现/消失」形成来回抖动，取整后基本只落同一档。
  cw <- round(cw / 20) * 20
  as.integer(max(min_px, min(max_px, round(cw * sz[["h"]] / sz[["w"]]))))
}

export_ui <- function(id, label = NULL) {
  sz <- PG_EXPORT_SIZE[[id]] %||% c(w = 8, h = 6)
  shiny::div(
    class = "pg-export-row",
    shiny::strong(
      paste0("Export", if (!is.null(label)) paste0(" · ", label) else "", ": "),
      class = "pg-export-label"
    ),
    shiny::numericInput(paste0(id, "_w"), "Width (in)", sz[["w"]], min = 2, max = 60, step = 0.5, width = "78px"),
    shiny::numericInput(paste0(id, "_h"), "Height (in)", sz[["h"]], min = 2, max = 60, step = 0.5, width = "78px"),
    shiny::numericInput(paste0(id, "_dpi"), "dpi", 300, min = 72, max = 900, step = 50, width = "78px"),
    shiny::downloadButton(paste0(id, "_png"), "PNG", class = "btn-sm btn-outline-secondary"),
    shiny::downloadButton(paste0(id, "_pdf"), "PDF", class = "btn-sm btn-outline-secondary"),
    export_info_ui(id)
  )
}

## 输出尺寸提示（跟着输入框走，用来判断这个尺寸导出来够不够用）
export_info_ui <- function(id) {
  shiny::uiOutput(paste0(id, "_info"))
}

## 尺寸读数文案：7.0 × 5.0 in · 2,100 × 1,500 px @ 300 dpi
pg_export_label <- function(sz, dpi = 300) {
  sprintf("%.1f × %.1f in · %s × %s px @ %s dpi",
          sz[["w"]], sz[["h"]],
          format(round(sz[["w"]] * dpi), big.mark = ","),
          format(round(sz[["h"]] * dpi), big.mark = ","),
          format(dpi))
}

## 注册 PNG / PDF 下载；plot_fun 为返回 ggplot/patchwork 的函数
add_downloads <- function(output, input, id, plot_fun, prefix = "figure") {
  getv <- function(suffix, default) {
    v <- input[[paste0(id, "_", suffix)]]
    if (is.null(v) || is.na(v) || v <= 0) default else v
  }

  ## 尺寸读数：跟着输入框实时更新，改完就知道导出来是多少像素
  output[[paste0(id, "_info")]] <- shiny::renderUI({
    shiny::tags$span(class = "pg-export-info",
                     pg_export_label(pg_export_size(input, id), getv("dpi", 300)))
  })

  output[[paste0(id, "_png")]] <- shiny::downloadHandler(
    filename = function() sprintf("%s_%s.png", prefix, format(Sys.time(), "%Y%m%d_%H%M")),
    content = function(file) {
      p <- plot_fun()
      shiny::req(!is.null(p))
      ggplot2::ggsave(file, p,
                      width = getv("w", 8), height = getv("h", 6),
                      dpi = getv("dpi", 300), bg = "white", limitsize = FALSE)
    }
  )

  output[[paste0(id, "_pdf")]] <- shiny::downloadHandler(
    filename = function() sprintf("%s_%s.pdf", prefix, format(Sys.time(), "%Y%m%d_%H%M")),
    content = function(file) {
      p <- plot_fun()
      shiny::req(!is.null(p))
      dev <- if (capabilities("cairo")) grDevices::cairo_pdf else "pdf"
      ggplot2::ggsave(file, p,
                      width = getv("w", 8), height = getv("h", 6),
                      device = dev, limitsize = FALSE)
    }
  )
}

## ---- 版式小组件 -------------------------------------------------------------

## 两列网格（左控制 / 右图表），窄屏自动堆叠
.pg_grid <- function(widths, ...) {
  bslib::layout_columns(col_widths = widths, gap = "1rem", ...)
}

## 左侧控制卡
.pg_side <- function(title, icon, ...) bslib::card(
  fill = FALSE, class = "pg-side-card",
  bslib::card_header(.card_head(title, icon)),
  shiny::div(class = "pg-side-body", ...)
)

## 图表卡（不含下载按钮，下载由下方 export_ui 统一给出）
## 高度交给 renderPlot 决定（plotOutput height = "auto"）：每张图在服务端按
## 导出宽高比算高度，输入框一改，图就跟着变成那个长宽比。
.pg_plot <- function(title, icon, out_id) bslib::card(
  fill = FALSE,
  bslib::card_header(.card_head(title, icon)),
  bslib::card_body(fillable = FALSE,
    shiny::plotOutput(out_id, height = "auto", fill = FALSE))
)

## 表格卡（标题可带右侧小字说明）
.pg_tbl <- function(title, icon, ui_id, note = NULL) bslib::card(
  fill = FALSE,
  bslib::card_header(.card_head(title, icon,
    if (!is.null(note)) shiny::tags$span(class = "pg-card-note", note))),
  DT::DTOutput(ui_id)
)

.pg_hint <- function(...) shiny::tags$p(class = "pg-hint", ...)
.pg_h5   <- function(...) shiny::tags$h5(class = "pg-h5", ...)

## =============================================================================
##  UI
## =============================================================================

pg_ui <- function() {
  shiny::div(class = "pg-wrap",
    bslib::navset_underline(
      id = "pg_nav",

      ## ------------------- ① OrthoFinder 在线计算 -------------------
      ## 2026-10-31 移到最前：在线算完直接把结果灌进 rv，后续 ②–⑧ 页自动跟随。
      ## 它是整条流程的入口（没有数据时用户第一个要点的就是这里），故排在 ② Data 之前。
      ## UI 与服务端都在 R/og_module.R，不涉及任何统计与绘图逻辑。
      og_ui(),

      ## ------------------------------ ② 数据 ------------------------------
      bslib::nav_panel(
        "② Data", value = "pg_data",
        .pg_grid(c(4, 8),
          .pg_side("Data import", "file-import",
            .pg_hint("Accepts the GeneCount table produced by OrthoFinder and a trait table (rows = traits, columns = genomes). Both are optional; whatever is loaded is listed under \"Current data\" below."),
            .pg_hint("There is no separate og.txt upload: the OG copy-number matrix is derived from the GeneCount table, keeping the genomes named in the trait table."),
            shiny::fileInput("gc_upload", "Orthogroups.GeneCount.tsv",
              accept = c(".tsv", ".txt", ".csv"), width = "100%"),
            shiny::fileInput("tp_upload", "trait.txt (trait table)",
              accept = c(".tsv", ".txt", ".csv"), width = "100%"),
            shiny::div(class = "pg-btn-row",
              shiny::actionButton("load_demo", "Load demo data",
                class = "btn-sm btn-primary", icon = shiny::icon("arrow-rotate-right")),
              shiny::actionButton("reset_data", "Clear",
                class = "btn-sm btn-outline-secondary", icon = shiny::icon("eraser"))),
            shiny::hr(),
            .pg_h5("Current data"),
            shiny::uiOutput("data_status")
          ),
          shiny::div(
            bslib::navset_card_tab(
              bslib::nav_panel("GeneCount", DT::DTOutput("tbl_gc")),
              bslib::nav_panel("OG matrix (derived)", DT::DTOutput("tbl_og")),
              bslib::nav_panel("Trait table", DT::DTOutput("tbl_tp"))
            ),
            shiny::div(style = "margin-top:10px;", shiny::uiOutput("data_notes"))
          )
        )
      ),

      ## ------------------------- ③ 泛基因组组成 -------------------------
      bslib::nav_panel(
        "③ Pangenome composition", value = "pg_pan",
        .pg_grid(c(3, 9),
          .pg_side("Composition", "chart-pie",
            shiny::radioButtons("pan_source", "Data source",
              choices = c("GeneCount table" = "gc", "og matrix" = "og"), selected = "gc"),
            shiny::checkboxGroupInput("pan_genomes", "Genomes included", choices = NULL),
            shiny::hr(),
            shiny::checkboxInput("use_softcore", "Separate Soft-core class", TRUE),
            shiny::numericInput("shell_min", "Minimum genomes for Shell", 3, min = 2, max = 20, step = 1),
            .pg_hint("Core = all genomes; Soft-core = n−1; Shell = [shell_min, n−2]; Cloud = 2; Private = 1."),
            shiny::hr(),
            shiny::checkboxInput("donut_label", "Show numeric labels on the donut", TRUE),
            shiny::downloadButton("dl_class_csv", "Download classification CSV",
              class = "btn-sm btn-outline-primary")
          ),
          shiny::div(
            .pg_grid(c(5, 7),
              .pg_plot("Pangenome gene composition", "chart-pie", "p_donut"),
              .pg_plot("OG occupancy distribution", "chart-column", "p_occ")
            ),
            .pg_plot("Five-class OG counts per genome", "chart-simple", "p_stack"),
            shiny::div(class = "pg-export-inline",
              export_ui("p_donut", "Donut"),
              export_ui("p_occ", "occupancy")
            ),
            export_ui("p_stack", "Five-class stacks"),
            .pg_tbl("Classification summary", "table", "tbl_class")
          )
        )
      ),

      ## ------------------------- ④ Core-Pan 曲线 -------------------------
      bslib::nav_panel(
        "④ Core-Pan curve", value = "pg_curve",
        .pg_grid(c(3, 9),
          .pg_side("Accumulation curve", "chart-line",
            .pg_hint("Genome order is randomly permuted and Core / Pan OG counts are recorded at every size."),
            shiny::numericInput("curve_perm", "Permutations", 100, min = 1, max = 2000, step = 10),
            shiny::numericInput("curve_seed", "Random seed", 123, min = 1, step = 1),
            shiny::radioButtons("curve_ci", "Interval display",
              c("95% ribbon" = "ribbon", "Error bars" = "errorbar"), inline = TRUE),
            shiny::actionButton("run_curve", "Recompute",
              class = "btn-sm btn-primary", icon = shiny::icon("play")),
            shiny::downloadButton("dl_curve_csv", "Download curve data CSV",
              class = "btn-sm btn-outline-primary")
          ),
          shiny::div(
            .pg_plot("Core / Pan accumulation curve", "chart-line", "p_curve"),
            export_ui("p_curve", "Accumulation curve"),
            .pg_tbl("Means and 95% intervals", "table", "tbl_curve")
          )
        )
      ),

      ## -------------------------- ⑤ 拷贝数热图 --------------------------
      bslib::nav_panel(
        "⑤ Copy-number heatmap", value = "pg_heat",
        .pg_grid(c(3, 9),
          .pg_side("Heatmap", "table-cells-large",
            .pg_hint("Rows = genomes, columns = OGs, ordered from Core to Private."),
            shiny::numericInput("heat_max", "Max OGs shown", 400, min = 20, max = 5000, step = 20),
            shiny::checkboxInput("heat_bar", "Show five-class OG bars on the right", TRUE),
            shiny::radioButtons("heat_legend", "Legend position",
              c("Right" = "right", "Bottom" = "bottom"), inline = TRUE),
            shiny::downloadButton("dl_heat_csv", "Download heatmap matrix CSV",
              class = "btn-sm btn-outline-primary")
          ),
          shiny::div(
            .pg_plot("OG copy-number heatmap", "table-cells-large", "p_heat"),
            export_ui("p_heat", "Heatmap"),
            .pg_hint("The preview keeps the export aspect ratio: raise Height (in) if the genome labels look cramped.")
          )
        )
      ),

      ## ------------------------ ⑥ 多状态 OG 关联 ------------------------
      bslib::nav_panel(
        "⑥ Multi-state OG association", value = "pg_multi",
        .pg_grid(c(3, 9),
          .pg_side("Spearman association", "braille",
            .pg_hint("For OGs with ≥3 copy-number states, compute Spearman correlations against each trait."),
            shiny::checkboxGroupInput("assoc_genomes", "Genomes used for pairing", choices = NULL),
            shiny::checkboxGroupInput("assoc_traits", "Traits analysed", choices = NULL),
            shiny::numericInput("multi_min_n", "Minimum valid samples", 3, min = 3, max = 50),
            shiny::numericInput("multi_min_states", "Minimum copy-number states", 3, min = 2, max = 20),
            shiny::radioButtons("multi_adjust", "Multiple-testing correction",
              c("P values" = "none", "FDR (BH, per trait)" = "BH"), inline = FALSE),
            shiny::actionButton("run_multi", "Run association analysis",
              class = "btn-sm btn-primary", icon = shiny::icon("play")),
            shiny::downloadButton("dl_multi_csv", "Download full results CSV",
              class = "btn-sm btn-outline-primary")
          ),
          shiny::div(
            bslib::card(
              fill = FALSE,
              bslib::card_header(.card_head("Volcano plot", "braille")),
              shiny::div(class = "pg-ctrl-inline",
                shiny::numericInput("multi_pcut", "Significance threshold", 0.05, min = 0.001, max = 0.5, step = 0.005, width = "95px"),
                shiny::numericInput("multi_label", "OGs labelled per trait", 3, min = 0, max = 20, width = "110px"),
                shiny::numericInput("multi_ncol", "Facet columns", 3, min = 1, max = 6, width = "90px"),
                shiny::checkboxInput("multi_freey", "Independent Y axis", FALSE)
              ),
              shiny::plotOutput("p_volcano", height = "auto")
            ),
            export_ui("p_volcano", "Volcano plot"),
            .pg_tbl("Association results", "table", "tbl_multi")
          )
        )
      ),

      ## ------------------------ ⑦ 双状态 OG 关联 ------------------------
      bslib::nav_panel(
        "⑦ Two-state OG association", value = "pg_two",
        .pg_grid(c(3, 9),
          .pg_side("Welch t-test", "scale-balanced",
            .pg_hint("For OGs with only two copy-number states, compare trait means between the two groups."),
            shiny::numericInput("two_min_group", "Minimum samples per group", 2, min = 2, max = 20),
            shiny::radioButtons("two_adjust", "Multiple-testing correction",
              c("FDR (BH, per trait)" = "BH", "P values" = "none"), selected = "BH"),
            shiny::actionButton("run_two", "Run differential test",
              class = "btn-sm btn-primary", icon = shiny::icon("play")),
            shiny::downloadButton("dl_two_csv", "Download full results CSV",
              class = "btn-sm btn-outline-primary")
          ),
          shiny::div(
            bslib::card(
              fill = FALSE,
              bslib::card_header(.card_head("Boxplot matrix of significant OGs", "chart-simple")),
              shiny::div(class = "pg-ctrl-inline",
                shiny::numericInput("two_pcut", "Significance threshold", 0.05, min = 0.001, max = 0.5, step = 0.005, width = "95px"),
                shiny::numericInput("two_max_facet", "Max OGs shown", 48, min = 1, max = 200, width = "120px"),
                shiny::numericInput("two_ncol", "Facet columns", 8, min = 1, max = 12, width = "90px")
              ),
              shiny::plotOutput("p_two", height = "auto")
            ),
            export_ui("p_two", "Boxplot matrix"),
            .pg_tbl("Test results", "table", "tbl_two")
          )
        )
      ),

      ## -------------------------- ⑧ 单 OG 检索 --------------------------
      bslib::nav_panel(
        "⑧ Single-OG lookup", value = "pg_single",
        .pg_grid(c(3, 9),
          .pg_side("Look up a single OG", "magnifying-glass",
            shiny::selectizeInput("og_pick", "Orthogroup", choices = NULL,
              options = list(placeholder = "Type or select an OG ID", maxOptions = 2000)),
            shiny::selectInput("og_trait", "Trait", choices = NULL),
            .pg_hint("Points are grouped by copy-number state; Welch's t-test (two states) or Spearman correlation (multiple states) is used."),
            shiny::downloadButton("dl_og_csv", "Download this OG's data CSV",
              class = "btn-sm btn-outline-primary")
          ),
          shiny::div(
            .pg_plot("OG × trait", "magnifying-glass", "p_single"),
            export_ui("p_single", "Single-OG boxplots"),
            .pg_tbl("Details", "table", "tbl_single")
          )
        )
      ),

      ## ------------------------------ 说明 ------------------------------
      bslib::nav_panel(
        "Description", value = "pg_help",
        bslib::card(
          fill = FALSE,
          bslib::card_header(.card_head("Pangenome analysis methods", "circle-info")),
          shiny::div(class = "pg-help",
          shiny::tags$h5("1. Pangenome classification (presence / absence)"),
          shiny::tags$p("A copy number > 0 counts as present. With n genomes, an OG found in k genomes falls into:"),
          shiny::tags$ul(
            shiny::tags$li("Core: k = n"),
            shiny::tags$li("Soft-core: k = n − 1"),
            shiny::tags$li("Shell: shell_min ≤ k ≤ n − 2 (default shell_min = 3)"),
            shiny::tags$li("Cloud: k = 2"),
            shiny::tags$li("Private: k = 1")
          ),
          shiny::tags$h5("2. Core / Pan accumulation curve"),
          shiny::tags$p("Genome order is shuffled and the process repeated N times; at step i, Pan = OGs present in at least one genome and Core = OGs present in all i genomes. The mean and the 2.5%–97.5% quantile range over the N runs are reported."),
          shiny::tags$h5("3. Multi-state OG association (Spearman)"),
          shiny::tags$p("For OGs with ≥3 copy-number states among the selected genomes, the Spearman ρ between copy number and trait value is computed per trait; the number of valid samples must reach the threshold and the OG must have at least 2 states."),
          shiny::tags$h5("4. Two-state OG association (Welch's t-test)"),
          shiny::tags$p("For OGs with exactly two states, genomes are split into two groups and compared with Welch's t-test (no equal-variance assumption); both groups must reach the minimum sample size. BH-FDR correction is applied per trait by default."),
          shiny::tags$h5("5. Data format"),
          shiny::tags$p("All tables are tab-separated plain text with a header row. The GeneCount table must contain an Orthogroup column (a Total column is ignored); the first column of the trait table is ID (trait name) and the remaining columns are phenotype values per genome. No og.txt is needed: the OG copy-number matrix is derived from the GeneCount table, keeping only the genomes named in the trait table, so genome names line up by construction."),
          shiny::tags$h5("6. Export"),
          shiny::tags$p("Every plot has an export control below it where width/height (inches) and dpi can be set; output is PNG or vector PDF for publication."),
          shiny::hr(),
          .pg_hint("The methods were rebuilt from the OrthoFinder analysis scripts an.R and fig123.R, keeping the original statistical definitions.")
          )
        )
      )
    )
  )
}


## =============================================================================
##  服务端（与独立版 app.R 的 server 等价，ID 未改动）
## =============================================================================

pg_server <- function(input, output, session) {

  rv <- reactiveValues(
    gc = NULL, og = NULL, trait = NULL,
    gc_file = NULL, tp_file = NULL,
    version = 0
  )

  demo_dir <- PG_DATA_DIR

  # 版本号用于触发各输入框刷新；用本地计数器避免在响应式上下文读取 rv
  .ver <- 0L
  bump_version <- function() {
    .ver <<- .ver + 1L
    rv$version <- .ver
  }

  # ---------- 数据载入 ----------
  # 注意：本函数在 server 顶层（非响应式上下文）被调用，因此只做赋值、不读取 rv
  load_demo_data <- function() {
    gc_path <- file.path(demo_dir, "Orthogroups.GeneCount.tsv")
    tp_path <- file.path(demo_dir, "trait.txt")

    gc <- if (file.exists(gc_path)) tryCatch(load_gene_count(gc_path), error = function(e) NULL) else NULL
    tp <- if (file.exists(tp_path)) tryCatch(load_trait_table(tp_path), error = function(e) NULL) else NULL
    ## OG 矩阵不再单独读 og.txt：由 GeneCount 按 trait 表的基因组名派生
    og <- derive_og_matrix(gc, tp)

    rv$gc <- gc
    rv$og <- og
    rv$trait <- tp
    rv$gc_file <- if (is.null(gc)) NULL else "Demo Orthogroups.GeneCount.tsv"
    rv$tp_file <- if (is.null(tp)) NULL else "Demo trait.txt"

    bump_version()
    invisible(NULL)
  }

  load_demo_data()

  observeEvent(input$load_demo, {
    load_demo_data()
    showNotification("Demo data loaded", type = "message")
  })

  observeEvent(input$reset_data, {
    rv$gc <- NULL; rv$og <- NULL; rv$trait <- NULL
    rv$gc_file <- NULL; rv$tp_file <- NULL
    bump_version()
  })

  ## OG 矩阵永远由 GeneCount 派生（列取 trait 表里的基因组）。凡是 gc 或 trait 变动，
  ## 都调一次这里重新派生 —— 否则「后传 trait 表」时矩阵列不会跟着收窄。
  rebuild_og <- function() {
    rv$og <- derive_og_matrix(rv$gc, rv$trait)
    invisible(NULL)
  }

  observeEvent(input$gc_upload, {
    req(input$gc_upload)
    res <- tryCatch(load_gene_count(input$gc_upload$datapath), error = function(e) e)
    if (inherits(res, "error")) {
      showNotification(paste("Failed to read GeneCount: ", conditionMessage(res)), type = "error")
    } else {
      rv$gc <- res; rv$gc_file <- input$gc_upload$name
      rebuild_og(); bump_version()
    }
  })

  observeEvent(input$tp_upload, {
    req(input$tp_upload)
    res <- tryCatch(load_trait_table(input$tp_upload$datapath), error = function(e) e)
    if (inherits(res, "error")) {
      showNotification(paste("Failed to read the trait table: ", conditionMessage(res)), type = "error")
    } else {
      rv$trait <- res; rv$tp_file <- input$tp_upload$name
      rebuild_og(); bump_version()
    }
  })

  # 数据变化 -> 刷新各输入选项
  observeEvent(rv$version, {
    g_pan <- if (!is.null(rv$gc)) colnames(rv$gc$mat) else if (!is.null(rv$og)) colnames(rv$og$mat) else character()
    updateCheckboxGroupInput(session, "pan_genomes", choices = g_pan, selected = g_pan)

    updateRadioButtons(session, "pan_source",
                       choices = c("GeneCount table" = "gc",
                                   "OG matrix (derived, trait genomes)" = "og")[
                         c(!is.null(rv$gc), !is.null(rv$og))],
                       selected = if (!is.null(rv$gc)) "gc" else "og")

    g_assoc <- if (!is.null(rv$og) && !is.null(rv$trait)) {
      intersect(colnames(rv$og$mat), names(rv$trait$df))
    } else character()

    updateCheckboxGroupInput(session, "assoc_genomes", choices = g_assoc, selected = g_assoc)

    tr_all <- if (!is.null(rv$trait)) rv$trait$df$ID else character()
    updateCheckboxGroupInput(session, "assoc_traits", choices = tr_all, selected = tr_all)
    updateSelectInput(session, "og_trait", choices = tr_all,
                      selected = if (length(tr_all)) tr_all[1] else NULL)
    updateSelectizeInput(session, "og_pick",
                         choices = if (!is.null(rv$og)) rownames(rv$og$mat) else character(),
                         selected = if (!is.null(rv$og)) rownames(rv$og$mat)[1] else NULL,
                         server = TRUE)
  })

  # ---------- 数据状态与预览 ----------
  output$data_status <- renderUI({
    tagList(
      p(strong("GeneCount: "), rv$gc_file %||% "not loaded",
        if (!is.null(rv$gc)) sprintf(" (%d OGs × %d genomes)", nrow(rv$gc$mat), ncol(rv$gc$mat))),
      p(strong("OG matrix (derived): "),
        if (is.null(rv$og)) "not available"
        else paste0(sprintf("%d OGs × %d genomes, taken from the GeneCount table",
                            nrow(rv$og$mat), ncol(rv$og$mat)),
                    if (isTRUE(rv$og$dropped > 0))
                      sprintf("; %d OGs with no copy in these genomes dropped", rv$og$dropped)
                    else "")),
      p(strong("Trait table: "), rv$tp_file %||% "not loaded",
        if (!is.null(rv$trait)) sprintf(" (%d traits × %d genomes)", nrow(rv$trait$df), length(rv$trait$genomes)))
    )
  })

  ## 数据对齐提示：OG 矩阵本身就是「GeneCount ∩ trait 基因组」派生的，所以这里不再
  ## 比两个矩阵的列，而是分三种情况说话：
  ##   · 没传 trait 表          → 关联页跑不了，提醒
  ##   · trait 里有 GeneCount 没有的基因组 → 名字对不上，是真错，报出来
  ##   · 反过来（GeneCount 多）  → 正常现象（示例数据就是这样），说明这些基因组只进 ③–⑤
  output$data_notes <- renderUI({
    if (is.null(rv$gc)) return(NULL)
    g1 <- colnames(rv$gc$mat)
    ## 派生矩阵剔掉的全 0 行（只出现在性状表以外的基因组上），三种情况都要交代
    drop_note <- if (!is.null(rv$og) && isTRUE(rv$og$dropped > 0))
      p(sprintf(paste0("%d OGs have zero copies in all %d genomes of the OG matrix and were dropped: ",
                       "they occur only in genomes outside the trait table, so they say nothing about these %d."),
                rv$og$dropped, ncol(rv$og$mat), ncol(rv$og$mat)))
    else NULL

    if (is.null(rv$trait)) {
      return(div(class = "note-warn",
        "Trait table not loaded: the OG matrix currently keeps all genomes of the GeneCount table, and the association pages (⑥–⑦) need a trait table to run.",
        drop_note))
    }
    g2 <- rv$trait$genomes
    only1 <- setdiff(g1, g2)   # 只在 GeneCount：没有性状，进不了关联分析
    only2 <- setdiff(g2, g1)   # 只在 trait：名字对不上，要改
    if (length(only2)) {
      return(div(class = "note-warn",
        sprintf("The OG matrix keeps %d genomes (GeneCount ∩ trait table).", length(intersect(g1, g2))),
        p(paste0("In the trait table but not in the GeneCount table (nothing to match, check the spelling): ",
                 paste(only2, collapse = ", "))),
        drop_note))
    }
    div(class = "note-ok",
        sprintf("%d of the %d genomes in the GeneCount table have trait records; the OG matrix keeps these %d and the association pages (⑥–⑦) run on them.",
                length(g2), length(g1), length(g2)),
        if (length(only1)) p(paste0("The remaining ", length(only1),
                                    " have no trait record, so they count towards pages ③–⑤ only: ",
                                    paste(only1, collapse = ", "))),
        drop_note)
  })

  output$tbl_gc <- renderDT({
    if (is.null(rv$gc)) return(datatable(data.frame(msg = "No data loaded")))
    datatable(rv$gc$raw, rownames = FALSE, filter = "top",
              options = list(pageLength = 8, scrollX = TRUE, autoWidth = TRUE))
  })

  output$tbl_og <- renderDT({
    if (is.null(rv$og)) return(datatable(data.frame(msg = "No data loaded")))
    datatable(rv$og$raw, rownames = FALSE, filter = "top",
              options = list(pageLength = 8, scrollX = TRUE))
  })

  output$tbl_tp <- renderDT({
    if (is.null(rv$trait)) return(datatable(data.frame(msg = "No data loaded")))
    datatable(rv$trait$df, rownames = FALSE, filter = "top",
              options = list(pageLength = 10, scrollX = TRUE))
  })

  # ---------- 泛基因组矩阵与分类 ----------
  pan_mat_raw <- reactive({
    if (identical(input$pan_source, "gc") && !is.null(rv$gc)) return(rv$gc$mat)
    if (!is.null(rv$og)) return(rv$og$mat)
    NULL
  })

  pan_mat <- reactive({
    m <- pan_mat_raw()
    req(!is.null(m))
    g <- input$pan_genomes
    if (is.null(g) || !length(g)) g <- colnames(m)
    g <- intersect(g, colnames(m))
    req(length(g) >= 2)
    m[, g, drop = FALSE]
  })

  pan_df <- reactive({
    m <- pan_mat()
    pan_classification(m, softcore = isTRUE(input$use_softcore),
                       shell_min = max(2, input$shell_min %||% 3))
  })

  pan_sum <- reactive(class_summary(pan_df()))

  output$p_donut <- renderPlot({
    if (is.null(pan_mat_raw())) return(empty_plot())
    plot_class_donut(pan_sum(), show_label = isTRUE(input$donut_label))
  }, height = function() pg_preview_h(session, input, "p_donut"))

  output$p_occ <- renderPlot({
    if (is.null(pan_mat_raw())) return(empty_plot())
    plot_occupancy(pan_df(), ncol(pan_mat()))
  }, height = function() pg_preview_h(session, input, "p_occ"))

  output$p_stack <- renderPlot({
    if (is.null(pan_mat_raw())) return(empty_plot())
    m <- pan_mat()
    cnt <- per_genome_class_counts(m, pan_df())
    plot_class_stacked(cnt)
  }, height = function() pg_preview_h(session, input, "p_stack"))

  output$tbl_class <- renderDT({
    if (is.null(pan_mat_raw())) return(datatable(data.frame(msg = "No data loaded")))
    d <- pan_sum()
    d$percentage <- round(d$percentage, 2)
    names(d) <- c("Class", "OGs", "Percent (%)")
    datatable(d, rownames = FALSE, options = list(dom = "t", pageLength = 10))
  })

  output$dl_class_csv <- downloadHandler(
    filename = function() paste0("OG_pan_classification_", format(Sys.time(), "%Y%m%d"), ".csv"),
    content = function(file) data.table::fwrite(pan_df(), file)
  )

  add_downloads(output, input, "p_donut", function() {
    if (is.null(pan_mat_raw())) return(NULL)
    plot_class_donut(pan_sum(), show_label = isTRUE(input$donut_label))
  }, "pangenome_composition")

  add_downloads(output, input, "p_occ", function() {
    if (is.null(pan_mat_raw())) return(NULL)
    plot_occupancy(pan_df(), ncol(pan_mat()))
  }, "occupancy_distribution")

  add_downloads(output, input, "p_stack", function() {
    if (is.null(pan_mat_raw())) return(NULL)
    plot_class_stacked(per_genome_class_counts(pan_mat(), pan_df()))
  }, "class_stacked_bar")

  # ---------- 累积曲线 ----------
  curve_res <- eventReactive(list(input$run_curve, rv$version, pan_mat()),
                             ignoreNULL = FALSE, {
    m <- pan_mat()
    n_perm <- max(1, input$curve_perm %||% 100)
    withProgress(message = "Computing the accumulation curve…", value = 0, {
      cd <- pan_accumulation(m, n_perm = n_perm, seed = input$curve_seed %||% 123,
                             progress = function(x) incProgress(x * 0.9))
      cs <- summarise_curve(cd)
      list(curve = cd, summary = cs)
    })
  })

  output$p_curve <- renderPlot({
    res <- curve_res()
    if (is.null(res)) return(empty_plot())
    long <- curve_to_long(res$summary)
    plot_accumulation(long, ncol(pan_mat()), ribbon = identical(input$curve_ci, "ribbon"))
  }, height = function() pg_preview_h(session, input, "p_curve"))

  output$tbl_curve <- renderDT({
    res <- curve_res(); req(res)
    d <- res$summary
    num <- vapply(d, is.numeric, logical(1))
    d[num] <- lapply(d[num], function(x) round(x, 1))
    names(d) <- c("Genomes", "Pan mean", "Pan 2.5%", "Pan 97.5%",
                  "Core mean", "Core 2.5%", "Core 97.5%")
    datatable(d, rownames = FALSE, options = list(pageLength = 8, dom = "tp"))
  })

  output$dl_curve_csv <- downloadHandler(
    filename = function() "Core_Pan_accumulation_curve.csv",
    content = function(file) data.table::fwrite(curve_res()$summary, file)
  )

  add_downloads(output, input, "p_curve", function() {
    res <- curve_res()
    if (is.null(res)) return(NULL)
    plot_accumulation(curve_to_long(res$summary), ncol(pan_mat()),
                      ribbon = identical(input$curve_ci, "ribbon"))
  }, "core_pan_curve")

  # ---------- 热图 ----------
  heat_plot <- reactive({
    if (is.null(pan_mat_raw())) return(NULL)
    m  <- pan_mat()
    pf <- pan_df()
    pf <- pf[match(rownames(m), pf$Orthogroup), ]
    plot_heatmap(m, pf,
                 max_og = input$heat_max %||% 400,
                 show_bar = isTRUE(input$heat_bar),
                 legend_position = input$heat_legend %||% "right")
  })

  output$p_heat <- renderPlot({
    p <- heat_plot()
    if (is.null(p)) return(empty_plot())
    p
  }, height = function() pg_preview_h(session, input, "p_heat"))

  add_downloads(output, input, "p_heat", function() heat_plot(), "OG_copy_number_heatmap")

  output$dl_heat_csv <- downloadHandler(
    filename = function() "OG_copy_number_matrix.csv",
    content = function(file) {
      m <- pan_mat()
      df <- data.frame(Orthogroup = rownames(m), m, check.names = FALSE)
      data.table::fwrite(df, file)
    }
  )

  # ---------- 关联分析：公共数据 ----------
  assoc_genomes <- reactive({
    g <- input$assoc_genomes
    if (is.null(rv$og) || is.null(rv$trait)) return(character())
    avail <- intersect(colnames(rv$og$mat), names(rv$trait$df))
    if (is.null(g)) return(avail)
    intersect(g, avail)
  })

  og_mat <- reactive({
    req(rv$og)
    m <- rv$og$mat
    g <- assoc_genomes()
    req(length(g) >= 3)
    m[, g, drop = FALSE]
  })

  trait_df <- reactive({
    req(rv$trait)
    tr <- input$assoc_traits
    d <- rv$trait$df
    if (!is.null(tr) && length(tr)) d <- d[d$ID %in% tr, , drop = FALSE]
    req(nrow(d) > 0)
    d
  })

  # ---------- 多状态 Spearman ----------
  multi_res <- eventReactive(
    list(input$run_multi, rv$version, input$assoc_genomes, input$assoc_traits,
         input$multi_min_n, input$multi_min_states, input$multi_adjust),
    ignoreNULL = FALSE, {
    m <- req(og_mat()); tr <- req(trait_df())
    withProgress(message = "Running Spearman association…", value = 0.2, {
      r <- multi_state_spearman(
        m, tr, assoc_genomes(),
        min_n = max(3, input$multi_min_n %||% 3),
        min_states = max(2, input$multi_min_states %||% 3),
        adjust = input$multi_adjust %||% "none"
      )
      incProgress(0.8)
      r
    })
  })

  multi_filtered <- reactive({
    r <- multi_res()
    if (is.null(r)) return(NULL)
    r$Direction <- ifelse(r$P_adj < input$multi_pcut & r$EffectSize > 0, "Positive",
                   ifelse(r$P_adj < input$multi_pcut & r$EffectSize < 0, "Negative",
                          "Not significant"))
    r
  })

  output$p_volcano <- renderPlot({
    r <- multi_filtered()
    if (is.null(r)) return(empty_plot("No results yet: select the data and click \"Run association analysis\""))
    plot_volcano(r, p_col = "P_adj", p_cut = input$multi_pcut,
                 labels = input$multi_label, ncol = input$multi_ncol,
                 free_y = isTRUE(input$multi_freey))
  }, height = function() pg_preview_h(session, input, "p_volcano"))

  output$tbl_multi <- renderDT({
    r <- multi_res()
    if (is.null(r)) return(datatable(data.frame(msg = "No results yet")))
    d <- r[order(r$P_adj), ]
    d$EffectSize <- round(d$EffectSize, 4)
    d$P <- signif(d$P, 3)
    d$P_adj <- signif(d$P_adj, 3)
    d$negLog10P <- round(d$negLog10P, 2)
    names(d)[names(d) == "P_adj"] <- if (identical(input$multi_adjust, "BH")) "FDR" else "P_used"
    datatable(d, rownames = FALSE, filter = "top",
              options = list(pageLength = 10, scrollX = TRUE))
  })

  output$dl_multi_csv <- downloadHandler(
    filename = function() paste0("Multi_state_OG_Spearman_", format(Sys.time(), "%Y%m%d"), ".csv"),
    content = function(file) {
      r <- multi_res()
      if (is.null(r)) return(data.table::fwrite(data.frame(), file))
      data.table::fwrite(r, file)
    }
  )

  add_downloads(output, input, "p_volcano", function() {
    r <- multi_filtered()
    if (is.null(r)) return(NULL)
    plot_volcano(r, p_col = "P_adj", p_cut = input$multi_pcut,
                 labels = input$multi_label, ncol = input$multi_ncol,
                 free_y = isTRUE(input$multi_freey))
  }, "multi_state_volcano")

  # ---------- 双状态 Welch t ----------
  two_res <- eventReactive(
    list(input$run_two, rv$version, input$assoc_genomes, input$assoc_traits,
         input$two_min_group, input$two_adjust),
    ignoreNULL = FALSE, {
    m <- req(og_mat()); tr <- req(trait_df())
    withProgress(message = "Running Welch t-test…", value = 0.2, {
      r <- two_state_ttest(m, tr, assoc_genomes(),
                           min_group = max(2, input$two_min_group %||% 2),
                           adjust = input$two_adjust %||% "BH")
      incProgress(0.8)
      r
    })
  })

  two_sig <- reactive({
    r <- two_res()
    if (is.null(r)) return(NULL)
    r[r$P_adj < input$two_pcut, , drop = FALSE]
  })

  two_plot_obj <- reactive({
    s <- two_sig()
    if (is.null(s) || !nrow(s)) return(NULL)
    pd <- two_state_plot_data(s, og_mat(), trait_df(), assoc_genomes(),
                              max_facet = input$two_max_facet %||% 48)
    if (is.null(pd)) return(NULL)
    plot_two_state_box(pd, ncol = input$two_ncol %||% 8)
  })

  output$p_two <- renderPlot({
    p <- two_plot_obj()
    if (is.null(p)) {
      return(empty_plot("No results above the threshold (or the test has not been run)"))
    }
    p
  }, height = function() pg_preview_h(session, input, "p_two"))

  output$tbl_two <- renderDT({
    r <- two_res()
    if (is.null(r)) return(datatable(data.frame(msg = "No results yet")))
    d <- r[order(r$Trait, r$P_adj), ]
    d$Mean1 <- round(d$Mean1, 4); d$Mean2 <- round(d$Mean2, 4)
    d$Difference <- round(d$Difference, 4)
    d$SD1 <- round(d$SD1, 4); d$SD2 <- round(d$SD2, 4)
    d$P <- signif(d$P, 3); d$P_adj <- signif(d$P_adj, 3)
    d$negLog10P <- round(d$negLog10P, 2)
    datatable(d, rownames = FALSE, filter = "top",
              options = list(pageLength = 10, scrollX = TRUE))
  })

  output$dl_two_csv <- downloadHandler(
    filename = function() paste0("Two_state_OG_Welch_", format(Sys.time(), "%Y%m%d"), ".csv"),
    content = function(file) {
      r <- two_res()
      if (is.null(r)) return(data.table::fwrite(data.frame(), file))
      data.table::fwrite(r, file)
    }
  )

  add_downloads(output, input, "p_two", function() two_plot_obj(), "two_state_boxplot")

  # ---------- 单 OG 检索 ----------
  single_df <- reactive({
    req(input$og_pick, input$og_trait, rv$og, rv$trait)
    g <- assoc_genomes()
    req(length(g) >= 3)
    og <- input$og_pick
    req(og %in% rownames(rv$og$mat))

    idx <- which(rv$trait$df$ID == input$og_trait)
    req(length(idx) >= 1)
    idx <- idx[1]

    cn  <- as.numeric(rv$og$mat[og, g])
    val <- as.numeric(rv$trait$df[idx, g])

    data.frame(Genome = g, CopyNumber = cn, Value = val, stringsAsFactors = FALSE)
  })

  single_test <- reactive({
    d <- single_df()
    d <- d[!is.na(d$Value) & !is.na(d$CopyNumber), ]
    st <- sort(unique(d$CopyNumber))
    if (length(st) < 2) return(list(method = "—", p = NA_real_))
    if (length(st) == 2 && all(table(d$CopyNumber) >= 2)) {
      tt <- tryCatch(suppressWarnings(t.test(Value ~ CopyNumber, data = d, var.equal = FALSE)),
                     error = function(e) NULL)
      if (!is.null(tt)) return(list(method = "Welch t-test", p = tt$p.value))
    }
    ct <- tryCatch(suppressWarnings(cor.test(d$CopyNumber, d$Value,
                                             method = "spearman", exact = FALSE)),
                   error = function(e) NULL)
    if (is.null(ct)) return(list(method = "—", p = NA_real_))
    list(method = "Spearman", p = ct$p.value)
  })

  output$p_single <- renderPlot({
    d <- single_df()
    d <- d[!is.na(d$Value), ]
    if (!nrow(d)) return(empty_plot("No valid values for this OG / trait combination"))
    tst <- single_test()
    plot_single_og(d, input$og_pick, input$og_trait, p_value = tst$p,
                   title = paste0(input$og_pick, " vs ", input$og_trait, "  (", tst$method, ")"))
  }, height = function() pg_preview_h(session, input, "p_single"))

  output$tbl_single <- renderDT({
    d <- single_df()
    d$Value <- round(d$Value, 4)
    datatable(d, rownames = FALSE, options = list(dom = "t", pageLength = 30))
  })

  output$dl_og_csv <- downloadHandler(
    filename = function() paste0("OG_", input$og_pick %||% "detail", ".csv"),
    content = function(file) data.table::fwrite(single_df(), file)
  )

  add_downloads(output, input, "p_single", function() {
    d <- single_df(); d <- d[!is.na(d$Value), ]
    if (!nrow(d)) return(NULL)
    tst <- single_test()
    plot_single_og(d, input$og_pick, input$og_trait, p_value = tst$p,
                   title = paste0(input$og_pick, " vs ", input$og_trait, "  (", tst$method, ")"))
  }, "single_OG_detail")

  ## ---------------- ① OrthoFinder 在线计算（R/og_module.R）----------------
  ## 永远在最后注册（UI 在最前）：它只用自己那套 og_* 输入 ID，算完写 rv$gc / rv$og 再调
  ## bump_version() 触发上面的刷新链，因此 ②–⑧ 页一行不用改。
  og_server(input, output, session, rv = rv, bump_version = bump_version)
}
