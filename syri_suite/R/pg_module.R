## =============================================================================
##  pg_module.R  --  泛基因组分析（PanGenome Explorer）
##
##  由 D:\TYS\PEP-UGT\OrthoFinder\PanGenomeShiny 整体并入 syri_suite，作为
##  顶层导航「泛基因组分析」一个页签，内部再分 8 个子页：
##    ① 数据  ② 泛基因组组成  ③ Core-Pan 曲线  ④ 拷贝数热图
##    ⑤ 多状态 OG 关联  ⑥ 双状态 OG 关联  ⑦ 单 OG 检索  说明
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

## 尺寸读数文案：7.0 × 5.0 in · 2,100 × 1,500 px @ 300 dpi
pg_export_label <- function(sz, dpi = 300) {
  sprintf("%.1f × %.1f in · %s × %s px @ %s dpi",
          sz[["w"]], sz[["h"]],
          format(round(sz[["w"]] * dpi), big.mark = ","),
          format(round(sz[["h"]] * dpi), big.mark = ","),
          format(dpi))
}

export_ui <- function(id, label = NULL) {
  sz <- PG_EXPORT_SIZE[[id]] %||% c(w = 8, h = 6)
  shiny::div(
    class = "pg-export-row",
    shiny::strong(
      paste0("导出", if (!is.null(label)) paste0(" · ", label) else "", "："),
      class = "pg-export-label"
    ),
    shiny::numericInput(paste0(id, "_w"), "宽(in)", sz[["w"]], min = 2, max = 60, step = 0.5, width = "78px"),
    shiny::numericInput(paste0(id, "_h"), "高(in)", sz[["h"]], min = 2, max = 60, step = 0.5, width = "78px"),
    shiny::numericInput(paste0(id, "_dpi"), "dpi", 300, min = 72, max = 900, step = 50, width = "78px"),
    shiny::downloadButton(paste0(id, "_png"), "PNG", class = "btn-sm btn-outline-secondary"),
    shiny::downloadButton(paste0(id, "_pdf"), "PDF", class = "btn-sm btn-outline-secondary"),
    shiny::uiOutput(paste0(id, "_info"))
  )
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

      ## --------------------- ① OrthoFinder 在线计算 ---------------------
      ## UI 与服务端都在 R/og_module.R：只负责「上传 → 远端算 → 转成表」，
      ## 不涉及任何统计与绘图逻辑；算完把结果灌进 rv，③–⑧ 页自动跟随。
      ## 放在最前面：没有自己的数据的人从这里开始，算完直接往下分析。
      og_ui(),

      ## ------------------------------ ② 数据 ------------------------------
      bslib::nav_panel(
        "② 数据", value = "pg_data",
        .pg_grid(c(4, 8),
          ## 左栏上下两块：上面「从 FASTA 现算」（全对全 N×N，产出 OG 矩阵），
          ## 下面「导入已有 OG 矩阵」。两者互为替代，不要求都做。
          shiny::div(
            .pg_side("从 FASTA 现算（全对全 N×N）", "gears",
              .pg_hint("给每个物种一个预测蛋白 FASTA，本机用 orthologr + DIAMOND2 两两做双向最佳命中，",
                       "把互为最佳命中的基因连成同源群，直接得到下面要的 GeneCount 矩阵。",
                       "不需要联网，也不需要预先跑过 OrthoFinder。"),
              shiny::uiOutput("pg_engine_hint"),
              shiny::fileInput("pg_faa", "各物种蛋白 FASTA（可多选）",
                multiple = TRUE, width = "100%",
                accept = c(".fa", ".faa", ".fasta", ".fas", ".pep")),
              .pg_hint("每个文件一个物种，至少 2 个。文件名会作为默认物种名，可在下方改。"),
              shiny::uiOutput("pg_species_inputs"),
              shiny::numericInput("pg_threads", "线程数", 2, min = 1, max = 8, step = 1),
              shiny::radioButtons("pg_scope", "输入范围",
                choices = c("单个基因家族" = "gene_family",
                            "完整蛋白组" = "whole_proteome"),
                selected = "gene_family"),
              .pg_hint("选「单个基因家族」时，同源群表示家族内部的同源亚群；",
                       "整蛋白组建议控制在 5 个物种以内，并把线程数调大。"),
              shiny::div(class = "pg-btn-row",
                shiny::actionButton("pg_check", "检查输入",
                  class = "btn-sm btn-outline-primary", icon = shiny::icon("clipboard-check")),
                shiny::actionButton("pg_submit", "开始计算",
                  class = "btn-sm btn-primary", icon = shiny::icon("play"))),
              shiny::uiOutput("pg_validate_box"),
              shiny::uiOutput("pg_job_status"),
              shiny::uiOutput("pg_load_btn")
            ),
            shiny::div(style = "margin-top:12px;",
              .pg_side("导入已有 OG 矩阵", "file-import",
                .pg_hint("已经有 OrthoFinder（或本页上半「从 FASTA 现算」）的结果时走这条路：",
                         "上传 GeneCount 表与性状表即可，不必再算一遍。两份表都可缺省；",
                         "OG 拷贝数矩阵不单独上传 —— 它由 GeneCount 按性状表的基因组名自动派生。"),
                shiny::fileInput("gc_upload", "Orthogroups.GeneCount.tsv",
                  accept = c(".tsv", ".txt", ".csv"), width = "100%"),
                shiny::fileInput("tp_upload", "trait.txt（性状表）",
                  accept = c(".tsv", ".txt", ".csv"), width = "100%"),
                shiny::div(class = "pg-btn-row",
                  shiny::actionButton("load_demo", "载入示例数据",
                    class = "btn-sm btn-primary", icon = shiny::icon("arrow-rotate-right")),
                  shiny::actionButton("reset_data", "清空",
                    class = "btn-sm btn-outline-secondary", icon = shiny::icon("eraser"))),
                shiny::hr(),
                .pg_h5("从 ① 的结果载入"),
                .pg_hint("① 页算完的家族检索 / HMMER 结果可以直接变成这套数据，不必再导文件。",
                         "矩阵的行是「参考成员」或「profile 模型」，不是 OrthoFinder 的直系同源群；",
                         "③ 的 Core / Pan 在这份数据上是「家族内部成员层面」的分布。"),
                shiny::uiOutput("bridge_status"),
                shiny::div(class = "pg-btn-row",
                  shiny::actionButton("bridge_load_family", "载入家族检索结果",
                    class = "btn-sm btn-outline-primary", icon = shiny::icon("arrow-left")),
                  shiny::actionButton("bridge_load_hmmer", "载入 HMMER 结果",
                    class = "btn-sm btn-outline-primary", icon = shiny::icon("arrow-left"))),
                shiny::hr(),
                .pg_h5("当前数据"),
                shiny::uiOutput("data_status")
              )
            )
          ),
          shiny::div(
            bslib::navset_card_tab(
              bslib::nav_panel("GeneCount",       DT::DTOutput("tbl_gc")),
              bslib::nav_panel("OG 矩阵（派生）", DT::DTOutput("tbl_og")),
              bslib::nav_panel("性状表",          DT::DTOutput("tbl_tp")),
              bslib::nav_panel("计算日志",        shiny::verbatimTextOutput("pg_log")),
              bslib::nav_panel("转换报告",        shiny::verbatimTextOutput("pg_report"))
            ),
            shiny::div(style = "margin-top:10px;", shiny::uiOutput("data_notes"))
          )
        )
      ),

      ## ------------------------- ③ 泛基因组组成 -------------------------
      bslib::nav_panel(
        "③ 泛基因组组成", value = "pg_pan",
        .pg_grid(c(3, 9),
          .pg_side("组成分析", "chart-pie",
            shiny::radioButtons("pan_source", "数据来源",
              choices = c("GeneCount 表" = "gc", "OG 矩阵（派生，含性状基因组）" = "og"), selected = "gc"),
            shiny::checkboxGroupInput("pan_genomes", "纳入分析的基因组", choices = NULL),
            shiny::hr(),
            shiny::checkboxInput("use_softcore", "单独划分 Soft-core", TRUE),
            shiny::numericInput("shell_min", "Shell 最少基因组数", 3, min = 2, max = 20, step = 1),
            .pg_hint("Core = 全部基因组；Soft-core = n-1；Shell = [shell_min, n-2]；Cloud = 2；Private = 1。"),
            shiny::hr(),
            shiny::checkboxInput("donut_label", "环形图显示数值标签", TRUE),
            shiny::downloadButton("dl_class_csv", "下载分类结果 CSV",
              class = "btn-sm btn-outline-primary")
          ),
          shiny::div(
            .pg_grid(c(5, 7),
              .pg_plot("泛基因组基因组成", "chart-pie", "p_donut"),
              .pg_plot("OG occupancy 分布", "chart-column", "p_occ")
            ),
            .pg_plot("各基因组五类 OG 数量", "chart-simple", "p_stack"),
            shiny::div(class = "pg-export-inline",
              export_ui("p_donut", "环形图"),
              export_ui("p_occ", "occupancy")
            ),
            export_ui("p_stack", "五类堆叠"),
            .pg_tbl("分类统计", "table", "tbl_class")
          )
        )
      ),

      ## ------------------------- ④ Core-Pan 曲线 -------------------------
      bslib::nav_panel(
        "④ Core-Pan 曲线", value = "pg_curve",
        .pg_grid(c(3, 9),
          .pg_side("累积曲线", "chart-line",
            .pg_hint("随机置换基因组加入顺序，统计每个规模下的 Core / Pan OG 数。"),
            shiny::numericInput("curve_perm", "置换次数", 100, min = 1, max = 2000, step = 10),
            shiny::numericInput("curve_seed", "随机种子", 123, min = 1, step = 1),
            shiny::radioButtons("curve_ci", "区间展示",
              c("95% 区间带" = "ribbon", "误差棒" = "errorbar"), inline = TRUE),
            shiny::actionButton("run_curve", "重新计算",
              class = "btn-sm btn-primary", icon = shiny::icon("play")),
            shiny::downloadButton("dl_curve_csv", "下载曲线数据 CSV",
              class = "btn-sm btn-outline-primary")
          ),
          shiny::div(
            .pg_plot("Core / Pan 累积曲线", "chart-line", "p_curve"),
            export_ui("p_curve", "累积曲线"),
            .pg_tbl("均值与 95% 区间", "table", "tbl_curve")
          )
        )
      ),

      ## -------------------------- ⑤ 拷贝数热图 --------------------------
      bslib::nav_panel(
        "⑤ 拷贝数热图", value = "pg_heat",
        .pg_grid(c(3, 9),
          .pg_side("热图", "table-cells-large",
            .pg_hint("行 = 基因组，列 = OG，列顺序按 Core → Private 排列。"),
            shiny::numericInput("heat_max", "最多显示 OG 数", 400, min = 20, max = 5000, step = 20),
            shiny::checkboxInput("heat_bar", "右侧显示五类 OG 数量柱", TRUE),
            shiny::radioButtons("heat_legend", "图例位置",
              c("右侧" = "right", "底部" = "bottom"), inline = TRUE),
            shiny::downloadButton("dl_heat_csv", "下载热图矩阵 CSV",
              class = "btn-sm btn-outline-primary")
          ),
          shiny::div(
            .pg_plot("OG 拷贝数热图", "table-cells-large", "p_heat"),
            export_ui("p_heat", "热图"),
            .pg_hint("预览保持与导出一致的长宽比：基因组名挤在一起时，把 Height (in) 调大。")
          )
        )
      ),

      ## ------------------------ ⑥ 多状态 OG 关联 ------------------------
      bslib::nav_panel(
        "⑥ 多状态 OG 关联", value = "pg_multi",
        .pg_grid(c(3, 9),
          .pg_side("Spearman 关联", "braille",
            .pg_hint("对具有 ≥3 种拷贝数状态的 OG，与各性状做 Spearman 相关。"),
            shiny::checkboxGroupInput("assoc_genomes", "参与配对的基因组", choices = NULL),
            shiny::checkboxGroupInput("assoc_traits", "参与分析的性状", choices = NULL),
            shiny::numericInput("multi_min_n", "最少有效样本数", 3, min = 3, max = 50),
            shiny::numericInput("multi_min_states", "最少拷贝数状态数", 3, min = 2, max = 20),
            shiny::radioButtons("multi_adjust", "显著性校正",
              c("不校正，直接用 P 值" = "none",
                "FDR (BH，全部检验一起校正)" = "BH"), inline = FALSE),
            .pg_hint("本页的 BH 是把「所有 OG × 所有性状」的检验放在一起校正；",
                     "⑦ 双状态页则是按性状分组各自校正 —— 两页口径不同，数字不可直接对比。"),
            shiny::actionButton("run_multi", "运行关联分析",
              class = "btn-sm btn-primary", icon = shiny::icon("play")),
            shiny::downloadButton("dl_multi_csv", "下载完整结果 CSV",
              class = "btn-sm btn-outline-primary")
          ),
          shiny::div(
            bslib::card(
              fill = FALSE,
              bslib::card_header(.card_head("火山图", "braille")),
              shiny::div(class = "pg-ctrl-inline",
                shiny::numericInput("multi_pcut", "显著阈值", 0.05, min = 0.001, max = 0.5, step = 0.005, width = "95px"),
                shiny::numericInput("multi_label", "每性状标注 OG 数", 3, min = 0, max = 20, width = "110px"),
                shiny::numericInput("multi_ncol", "分面列数", 3, min = 1, max = 6, width = "90px"),
                shiny::checkboxInput("multi_freey", "Y 轴独立", FALSE)
              ),
              shiny::plotOutput("p_volcano", height = "auto")
            ),
            export_ui("p_volcano", "火山图"),
            .pg_tbl("关联结果", "table", "tbl_multi")
          )
        )
      ),

      ## ------------------------ ⑦ 双状态 OG 关联 ------------------------
      bslib::nav_panel(
        "⑦ 双状态 OG 关联", value = "pg_two",
        .pg_grid(c(3, 9),
          .pg_side("Welch t 检验", "scale-balanced",
            .pg_hint("对只有 2 种拷贝数状态的 OG，比较两种状态下性状均值差异。"),
            shiny::numericInput("two_min_group", "每组最少样本数", 2, min = 2, max = 20),
            shiny::radioButtons("two_adjust", "显著性校正",
              c("FDR (BH，按性状)" = "BH", "P 值" = "none"), selected = "BH"),
            shiny::actionButton("run_two", "运行差异检验",
              class = "btn-sm btn-primary", icon = shiny::icon("play")),
            shiny::downloadButton("dl_two_csv", "下载完整结果 CSV",
              class = "btn-sm btn-outline-primary")
          ),
          shiny::div(
            bslib::card(
              fill = FALSE,
              bslib::card_header(.card_head("显著 OG 的箱线图矩阵", "chart-simple")),
              shiny::div(class = "pg-ctrl-inline",
                shiny::numericInput("two_pcut", "显著阈值", 0.05, min = 0.001, max = 0.5, step = 0.005, width = "95px"),
                shiny::numericInput("two_max_facet", "最多展示 OG 数", 48, min = 1, max = 200, width = "120px"),
                shiny::numericInput("two_ncol", "分面列数", 8, min = 1, max = 12, width = "90px")
              ),
              shiny::plotOutput("p_two", height = "auto")
            ),
            export_ui("p_two", "箱线图矩阵"),
            .pg_tbl("检验结果", "table", "tbl_two")
          )
        )
      ),

      ## -------------------------- ⑧ 单 OG 检索 --------------------------
      bslib::nav_panel(
        "⑧ 单 OG 检索", value = "pg_single",
        .pg_grid(c(3, 9),
          .pg_side("查询单个 OG", "magnifying-glass",
            shiny::selectizeInput("og_pick", "Orthogroup", choices = NULL,
              options = list(placeholder = "输入或选择 OG ID", maxOptions = 2000)),
            shiny::selectInput("og_trait", "性状", choices = NULL),
            .pg_hint("散点按拷贝数状态分组，使用 Welch t 检验（两状态）或 Spearman 相关（多状态）。"),
            shiny::downloadButton("dl_og_csv", "下载该 OG 明细 CSV",
              class = "btn-sm btn-outline-primary")
          ),
          shiny::div(
            .pg_plot("OG × 性状", "magnifying-glass", "p_single"),
            export_ui("p_single", "单 OG 箱线图"),
            .pg_tbl("明细", "table", "tbl_single")
          )
        )
      ),

      ## ------------------------------ 说明 ------------------------------
      bslib::nav_panel(
        "说明", value = "pg_help",
        bslib::card(
          fill = FALSE,
          bslib::card_header(.card_head("泛基因组分析方法说明", "circle-info")),
          shiny::div(class = "pg-help",
          shiny::tags$h5("1. 泛基因组分类（Presence / Absence）"),
          shiny::tags$p("将拷贝数 > 0 记为 presence。设基因组数为 n，OG 出现在 k 个基因组中："),
          shiny::tags$ul(
            shiny::tags$li("Core：k = n"),
            shiny::tags$li("Soft-core：k = n − 1"),
            shiny::tags$li("Shell：shell_min ≤ k ≤ n − 2（默认 shell_min = 3）"),
            shiny::tags$li("Cloud：k = 2"),
            shiny::tags$li("Private：k = 1")
          ),
          shiny::tags$h5("2. Core / Pan 累积曲线"),
          shiny::tags$p("随机打乱基因组加入顺序，重复 N 次；第 i 步的 Pan = 至少出现在 1 个基因组中的 OG 数，Core = 出现在全部 i 个基因组中的 OG 数。取 N 次的均值与 2.5%–97.5% 分位区间。"),
          shiny::tags$h5("3. 多状态 OG 关联（Spearman）"),
          shiny::tags$p("对在所选基因组中具有 ≥3 种拷贝数状态的 OG，逐个性状计算拷贝数与性状值的 Spearman ρ；要求有效样本数 ≥ 设定值，且 OG 至少有 2 种状态。"),
          shiny::tags$p("选 FDR 时，BH 校正把本页所有「OG × 性状」检验**放在一起**校正；⑦ 页的 BH 则是**按性状分组**各自校正。两页的校正口径不同，P 值不可直接跨页比较。"),
          shiny::tags$h5("4. 双状态 OG 关联（Welch t 检验）"),
          shiny::tags$p("对只有 2 种状态的 OG，按状态把基因组分成两组，做 Welch's t-test（不假设方差齐性），两组样本量均需 ≥ 设定值；默认按性状分别做 BH-FDR 校正。"),
          shiny::tags$h5("5. 数据格式与 OG 矩阵的来源"),
          shiny::tags$p("所有表格为制表符分隔的纯文本，第一行是表头。GeneCount 表需含 Orthogroup 列（Total 列会自动忽略）；性状表第一列为 ID（性状名称），其余列为各基因组的表型值。"),
          shiny::tags$p("OG 拷贝数矩阵不需要单独准备：它由 GeneCount 按性状表的基因组名派生，列 = 两表共有的基因组，行 = 在这批基因组里至少有一个拷贝的 OG。GeneCount 里有、性状表里没有的基因组只参与组成 / 曲线 / 热图（③–⑤），不参与关联分析（⑥–⑦）。"),
          shiny::tags$h5("6. 导出"),
          shiny::tags$p("每个图下方均有导出控件，可自定义宽高（英寸）与 dpi，输出 PNG 或矢量 PDF 供投稿使用。"),
          shiny::hr(),
          .pg_hint("方法由 OrthoFinder 结果分析脚本 an.R 与 fig123.R 重构而来，统计口径与原脚本保持一致。")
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
    gc_file = NULL, og_file = NULL, tp_file = NULL,
    version = 0
  )

  demo_dir <- PG_DATA_DIR

  # 版本号用于触发各输入框刷新；用本地计数器避免在非响应式上下文读取 rv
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
    og <- derive_og_matrix(gc, tp)

    rv$gc <- gc
    rv$og <- og
    rv$trait <- tp
    rv$gc_file <- if (is.null(gc)) NULL else "示例 Orthogroups.GeneCount.tsv"
    rv$og_file <- if (is.null(og)) NULL else "由 GeneCount 派生"
    rv$tp_file <- if (is.null(tp)) NULL else "示例 trait.txt"

    bump_version()
    invisible(NULL)
  }

  load_demo_data()

  # 换了 GeneCount 或性状表，派生矩阵都要重算：它俩任一变，列（基因组）和行（OG）都可能变
  rebuild_og <- function() {
    rv$og <- derive_og_matrix(rv$gc, rv$trait)
    ## 来源可能是上传的 GeneCount，也可能是 ① 的鉴定结果，别写死成同一个说法
    rv$og_file <- if (is.null(rv$og)) NULL else
      sprintf("由 %s 派生", rv$gc_file %||% "GeneCount")
    invisible(NULL)
  }

  observeEvent(input$load_demo, {
    load_demo_data()
    showNotification("示例数据已载入", type = "message")
  })

  observeEvent(input$reset_data, {
    rv$gc <- NULL; rv$og <- NULL; rv$trait <- NULL
    rv$gc_file <- NULL; rv$og_file <- NULL; rv$tp_file <- NULL
    bump_version()
  })

  ## ---- 从 ① 的同源鉴定结果载入（家族检索 / HMMER）------------------------
  ## 两条路都产出「家族 × 基因组」的拷贝数矩阵，形状与 GeneCount 一致，
  ## 但行是家族成员 / 模型，不是 OrthoFinder 的 OG —— 来源记在 rv$gc$source，
  ## 由 .data_source_note() 在页面上讲清楚，不假装成外部 OG 结果。
  .bridge_install <- function(res) {
    if (!isTRUE(res$ok)) {
      shiny::showNotification(res$error %||% "载入失败", type = "error", duration = 9)
      return(invisible(FALSE))
    }
    rv$gc      <- res
    rv$gc_file <- res$file
    rebuild_og()
    bump_version()
    shiny::showNotification(
      sprintf("已从 %s 载入 %d × %d；性状表仍需另行上传才能跑 ⑥–⑧。",
              res$file, res$n_rows, res$n_cols),
      type = "message", duration = 10)
    invisible(TRUE)
  }

  output$bridge_status <- shiny::renderUI({
    s <- pg_bridge_status(rv$family_last, rv$hmmer_last)
    line <- function(name, z) shiny::div(
      class = if (isTRUE(z$available)) "syri-note syri-note-ok" else "syri-note syri-note-info",
      shiny::strong(paste0(name, "：")),
      shiny::span(z$label %||% ""),
      if (nzchar(z$detail %||% "")) shiny::tags$br(),
      if (nzchar(z$detail %||% "")) shiny::tags$span(class = "ts", z$detail))
    shiny::tagList(line("家族检索", s$family), line("HMMER", s$hmmer))
  })

  shiny::observeEvent(input$bridge_load_family, {
    .bridge_install(pg_bridge_family(rv$family_last))
  })
  shiny::observeEvent(input$bridge_load_hmmer, {
    .bridge_install(pg_bridge_hmmer(rv$hmmer_last$dir %||% ""))
  })

  observeEvent(input$gc_upload, {
    req(input$gc_upload)
    res <- tryCatch(load_gene_count(input$gc_upload$datapath), error = function(e) e)
    if (inherits(res, "error")) {
      showNotification(paste("GeneCount 读取失败：", conditionMessage(res)), type = "error")
    } else {
      rv$gc <- res; rv$gc_file <- input$gc_upload$name
      rebuild_og(); bump_version()
    }
  })

  observeEvent(input$tp_upload, {
    req(input$tp_upload)
    res <- tryCatch(load_trait_table(input$tp_upload$datapath), error = function(e) e)
    if (inherits(res, "error")) {
      showNotification(paste("性状表读取失败：", conditionMessage(res)), type = "error")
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
                       choices = c("GeneCount 表" = "gc",
                                   "OG 矩阵（派生，含性状基因组）" = "og")[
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
    ndrop <- if (is.null(rv$og)) 0L else as.integer(rv$og$dropped %||% 0L)
    tagList(
      p(strong("GeneCount："), rv$gc_file %||% "未载入",
        if (!is.null(rv$gc)) sprintf("（%d OG × %d 基因组）", nrow(rv$gc$mat), ncol(rv$gc$mat))),
      p(strong("OG 矩阵（派生）："), rv$og_file %||% "未载入",
        if (!is.null(rv$og)) sprintf("（%d OG × %d 基因组）", nrow(rv$og$mat), ncol(rv$og$mat)),
        if (ndrop > 0L) sprintf("，另有 %d 个 OG 在这批基因组里无拷贝，已剔除", ndrop)),
      p(strong("性状表："), rv$tp_file %||% "未载入",
        if (!is.null(rv$trait)) sprintf("（%d 个性状 × %d 基因组）", nrow(rv$trait$df), length(rv$trait$genomes)))
    )
  })

  ## 行是 OG 还是家族成员 / 模型，直接影响下面几句提示的措辞
  .row_unit <- function() {
    if (is.null(rv$gc) || is.null(rv$gc$source)) return("OG")
    if (identical(rv$gc$source, "family")) "参考成员" else "模型"
  }
  .src_label <- function() {
    if (is.null(rv$gc) || is.null(rv$gc$source)) "GeneCount" else rv$gc_file %||% "当前数据"
  }

  .data_notes_base <- function() {
    if (is.null(rv$gc)) return(NULL)
    g1 <- colnames(rv$gc$mat)
    ndrop0 <- as.integer(rv$og$dropped %||% 0L)
    if (is.null(rv$trait)) {
      return(div(class = "note-warn",
        sprintf("性状表未载入：矩阵目前保留全部 %d 个基因组，关联分析页（⑥–⑦）需要性状表才能跑。", length(g1)),
        if (ndrop0 > 0L) p(sprintf(
          "另有 %d 个%s在这批基因组里一个都没有命中，已剔除（它们会是全 0 行）。",
          ndrop0, .row_unit()))))
    }
    g2 <- rv$trait$genomes
    only1 <- setdiff(g1, g2)   # 只在 GeneCount：没有性状，进不了关联分析
    only2 <- setdiff(g2, g1)   # 只在 trait：名字对不上，要改
    ndrop <- as.integer(rv$og$dropped %||% 0L)
    drop_note <- if (ndrop > 0L) {
      why <- if (is.null(rv$gc$source))
        "只出现在这些没有性状的基因组上，在派生矩阵里一个拷贝都没有"
      else "在这批基因组里一个都没有命中"
      p(sprintf("另有 %d 个%s%s，已一并剔除（否则会被计入 Shell）。",
                ndrop, .row_unit(), why))
    }

    if (length(only2)) {
      return(div(class = "note-warn",
        sprintf("OG 矩阵保留 %d 个基因组（与性状表的交集）。", length(intersect(g1, g2))),
        p(paste0("在性状表里、但矩阵里没有这个基因组名（对不上，请检查拼写）：",
                 paste(only2, collapse = ", "))),
        drop_note))
    }
    div(class = "note-ok",
        sprintf("%s 的 %d 个基因组里有 %d 个带性状记录；OG 矩阵保留这 %d 个，关联分析页（⑥–⑦）跑在它们上面。",
                .src_label(), length(g1), length(g2), length(g2)),
        if (length(only1)) p(paste0("其余 ", length(only1),
                                    " 个没有性状记录，只参与 ③–⑤ 页：",
                                    paste(only1, collapse = ", "))),
        drop_note)
  }

  ## 数据来自 ① 的鉴定结果时，先把语义说清楚：行是家族成员/模型，不是 OG
  .data_source_note <- function() {
    if (is.null(rv$gc) || is.null(rv$gc$source)) return(NULL)
    shiny::div(class = "note-warn",
      shiny::strong("这份矩阵来自 ① 的同源鉴定结果，不是 OrthoFinder 的 OG 矩阵。"),
      shiny::tags$p(sprintf(paste0("行是%s；③ 的 Core / Pan 在这份数据上表示",
                                   "「该家族内部成员层面」的分布，不能当作全基因组的 Core/Pan 比例。"),
                            if (identical(rv$gc$source, "family")) "参考家族的成员" else "profile 模型")),
      shiny::tags$p(rv$gc$note %||% ""))
  }

  output$data_notes <- renderUI({
    src  <- .data_source_note()
    base <- .data_notes_base()
    if (is.null(src)) return(base)
    if (is.null(base)) return(src)
    shiny::tagList(src, base)
  })

  output$tbl_gc <- renderDT({
    if (is.null(rv$gc)) return(datatable(data.frame(msg = "未载入数据")))
    datatable(rv$gc$raw, rownames = FALSE, filter = "top",
              options = list(pageLength = 8, scrollX = TRUE, autoWidth = TRUE))
  })

  output$tbl_og <- renderDT({
    if (is.null(rv$og)) return(datatable(data.frame(msg = "未载入数据")))
    datatable(rv$og$raw, rownames = FALSE, filter = "top",
              options = list(pageLength = 8, scrollX = TRUE))
  })

  output$tbl_tp <- renderDT({
    if (is.null(rv$trait)) return(datatable(data.frame(msg = "未载入数据")))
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
    if (is.null(pan_mat_raw())) return(datatable(data.frame(msg = "未载入数据")))
    d <- pan_sum()
    d$percentage <- round(d$percentage, 2)
    names(d) <- c("类别", "OG 数", "百分比(%)")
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
    withProgress(message = "计算累积曲线…", value = 0, {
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
    names(d) <- c("基因组数", "Pan 均值", "Pan 2.5%", "Pan 97.5%",
                  "Core 均值", "Core 2.5%", "Core 97.5%")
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
    withProgress(message = "Spearman 关联分析…", value = 0.2, {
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
    if (is.null(r)) return(empty_plot("暂无结果：请选择数据后点击「运行关联分析」"))
    plot_volcano(r, p_col = "P_adj", p_cut = input$multi_pcut,
                 labels = input$multi_label, ncol = input$multi_ncol,
                 free_y = isTRUE(input$multi_freey))
  }, height = function() pg_preview_h(session, input, "p_volcano"))

  output$tbl_multi <- renderDT({
    r <- multi_res()
    if (is.null(r)) return(datatable(data.frame(msg = "暂无结果")))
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
    withProgress(message = "Welch t 检验…", value = 0.2, {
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
      return(empty_plot("没有达到阈值的结果（或尚未运行检验）"))
    }
    p
  }, height = function() pg_preview_h(session, input, "p_two"))

  output$tbl_two <- renderDT({
    r <- two_res()
    if (is.null(r)) return(datatable(data.frame(msg = "暂无结果")))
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
    if (!nrow(d)) return(empty_plot("该 OG / 性状组合没有有效数值"))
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

  ## ---------------- ⑧ OrthoFinder 在线计算（R/og_module.R）----------------
  ## 放在最后：它只用自己那套 og_* 输入 ID，算完写 rv$gc / rv$og 再调
  ## bump_version() 触发上面的刷新链，因此 ①–⑦ 页一行不用改。
  og_server(input, output, session, rv = rv, bump_version = bump_version)
}
