## =============================================================================
##  ui_kit.R  --  通用 UI 小组件（卡片头 / 图卡 / 表卡 / 下载按钮）
##
##  原先这些函数写在 ui.R 里。Shiny 把 ui.R 的产物放进 global 的**子环境**，
##  而 R/ 下的函数（如 gb_shared.R 的 gb_dashboard_ui）在 globalenv 里查找，
##  于是就找不到 .plot_card —— 启动时报 could not find function ".plot_card"。
##  把这一组纯排版工具移到 globalenv 里，ui.R 与共享模块就都能用了。
## =============================================================================

## ---- 通用小组件 ---------------------------------------------------------------

svg_btn <- function(id) shiny::downloadButton(id, "Download SVG",
  class = "btn-sm btn-outline-secondary", icon = shiny::icon("image"))
csv_btn <- function(id) shiny::downloadButton(id, "Download CSV",
  class = "btn-sm btn-outline-primary")

.syri_ic <- function(name) shiny::tags$span(class = "syri-ic", shiny::icon(name))

.side_head <- function(txt, icon) shiny::tags$div(
  class = "syri-side-head",
  shiny::tags$span(class = "syri-side-chip", shiny::icon(icon)),
  shiny::tags$span(txt))

.side_note <- function(...) shiny::tags$div(class = "syri-side-note", ...)

## 页脚：访客分布地图 + 备案号 + 访问计数。
## 备案号依据《非经营性互联网信息服务备案管理办法》第十条：主页底部中央标明
## 备案编号并链接备案管理系统。地图与数字由 /stats/map.js 异步填充，
## 即使脚本失败，备案号本身仍照常显示（合规信息不能依赖 JS）。
.app_footer <- function() shiny::tagList(
  shiny::tags$div(
    id = "syri-visit",
    ## data-lang 决定 /stats/map.js 里那句访客统计用哪种语言（在线版英文）
    `data-lang` = "en",
    style = paste("display:flex; align-items:center; justify-content:center;",
                  "flex-wrap:wrap; gap:18px; padding:12px 10px 16px;"),
    shiny::tags$canvas(
      class = "sv-globe", width = "180", height = "180",
      role = "img",
      `aria-label` = "Visitor globe, drag to rotate",
      style = paste("display:block; width:180px; height:180px;",
                    "flex:0 0 auto;")),
    shiny::tags$div(
      style = paste("text-align:left; font-size:.74rem; line-height:1.75;",
                    "color:#8A94A6; letter-spacing:.01em;"),
      shiny::tags$a(
        href = "https://beian.miit.gov.cn/", target = "_blank",
        rel = "noopener noreferrer",
        style = "color:#8A94A6; text-decoration:none;",
        "\u8700ICP\u59072025156243\u53f7-1"),
      shiny::tags$div(class = "sv-txt", style = "margin-top:3px;",
                      "Collecting…"))),
  shiny::tags$script(src = "/stats/map.js?v=4", defer = ""))

## 页面容器：等价于 shiny::div(class="syri-page", ...)，但自动在内容末尾追加
## 备案号页脚。放进 page_navbar(footer=) 在本 fill 布局下会被溢出的卡片盖住，
## 因此挂在每个页面内容流的最末端——即真正的「页面底部」。
.app_page <- function(...) shiny::tags$div(class = "syri-page", ..., .app_footer())

## 卡片头：图标徽章 + 标题（左），按钮组（右）
.card_head <- function(title, icon = NULL, ...) {
  btns <- list(...)
  shiny::tags$div(class = "syri-card-head",
    if (is.null(icon)) shiny::tags$span(title)
    else shiny::tags$span(class = "syri-card-title", .syri_ic(icon), shiny::tags$span(title)),
    if (length(btns)) shiny::tags$div(class = "syri-card-btns", btns))
}

## 图卡片：标题 + 下载 SVG 按钮
.plot_card <- function(title, icon, out_id, height, svg_id) bslib::card(
  fill = FALSE,
  bslib::card_header(.card_head(title, icon, svg_btn(svg_id))),
  bslib::card_body(fillable = FALSE, shiny::plotOutput(out_id, height = height, fill = FALSE)))

## 表卡片：标题 + 下载 CSV 按钮（无前置内容时用）
.tbl_card <- function(title, icon, ui_id, csv_id = NULL) bslib::card(
  fill = FALSE,
  bslib::card_header(.card_head(title, icon, if (!is.null(csv_id)) csv_btn(csv_id))),
  DT::DTOutput(ui_id))
