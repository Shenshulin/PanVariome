## =============================================================================
##  ui.R  --  syri_suite：双模式入口
##
##  ① 已有油菜数据：查询预建 SQLite 索引（数据总看板 / 基因查询）
##  ② 上传自有数据：上传 .out（可多个）+ 可选 GFF3（文件扫描/类型统计/可视化/明细/基因注释）
##  共享侧栏：① 变异类型 ② 长度过滤 ③ 绘图选项
##
##  【界面设计系统】bslib 0.11 + Bootstrap 5，浅色主题：
##   - 页面底色 #EDF2F8，内容白卡，主色 #2471A3（品牌蓝）
##   - 卡片 12px 圆角 + 细边框 + 微阴影，卡片头带彩色图标徽章
##   - 统一 helper：.card_head()（图标+标题+右侧按钮组）、.plot_card()/.tbl_card()
##   - 仅改动表现层；所有 input/output ID 与 server.R 一一对应，未增删
## =============================================================================

## ---- 设计系统：自定义 CSS（经 bslib::bs_add_rules 注入）---------------------
GB_CSS <- '
/* ============================================================================
   PanVariome 视觉层 v2（原名 SYRI Suite）
   设计原则：白卡 + 细线 + 单一主色点缀。颜色只出现在「标识」上（左侧色条、
   图标、选中态），不再用大块高饱和背景，避免 KPI 区抢走图表的注意力。
   ============================================================================ */

:root {
  --syri-accent:   #2471A3;
  --syri-accent-d: #1B5B87;
  --syri-accent-s: rgba(36, 113, 163, .10);
  --syri-ink:      #16202E;
  --syri-ink-2:    #334155;
  --syri-muted:    #64748B;
  --syri-line:     rgba(15, 23, 42, .075);
  --syri-line-2:   rgba(15, 23, 42, .14);
  --syri-tint:     #F7FAFD;
}

body {
  background: #F1F5FA;
  background-image: linear-gradient(180deg, #E9F0F8 0, #F1F5FA 340px);
  background-repeat: no-repeat;
  color: var(--syri-ink-2);
  font-size: 14px;
  -webkit-font-smoothing: antialiased;
}

/* ============================ 顶部导航 ============================ */
.navbar {
  background-color: #FFFFFF;
  border-bottom: 1px solid var(--syri-line);
  box-shadow: 0 1px 2px rgba(15, 23, 42, .04);
  padding-block: .4rem;
}
.navbar .navbar-brand {
  color: var(--syri-ink);
  display: inline-flex;
  align-items: center;
  gap: 9px;
  font-size: 1.02rem;
  padding-right: 1.2rem;
}
/* 品牌图标做成圆角色块，和卡片头的图标徽章同一套语言 */
.navbar .navbar-brand > span { display: inline-flex; align-items: center; gap: 9px; }
.navbar .navbar-brand > span > i {
  display: inline-flex; align-items: center; justify-content: center;
  width: 32px; height: 32px; margin-right: 0 !important;
  border-radius: 10px;
  background: var(--syri-accent);
  color: #FFFFFF !important;
  font-size: .95rem;
  box-shadow: 0 2px 6px rgba(36, 113, 163, .28);
}
.navbar .navbar-brand span[style*="0.8em"] {
  color: var(--syri-muted);
  font-size: .76rem !important;
  opacity: 1 !important;
  letter-spacing: .01em;
}
.navbar .nav-link {
  color: var(--syri-ink-2);
  font-weight: 500;
  font-size: .9rem;
  border-radius: 9px;
  margin: 0 2px;
  padding: .38rem .82rem;
  transition: background-color .14s ease, color .14s ease;
}
.navbar .nav-link:hover { color: var(--syri-accent-d); background: rgba(36, 113, 163, .06); }
.navbar .nav-link.active {
  color: var(--syri-accent-d);
  background: #EAF2FA;
  box-shadow: inset 0 -2px 0 var(--syri-accent);
}
/* 窄屏收掉副标题，别让品牌区挤掉三个入口 */
@media (max-width: 1180px) {
  .navbar .navbar-brand span[style*="0.8em"] { display: none !important; }
}

.syri-page { padding: 18px 20px 34px; }

/* ============================ 左侧栏 ============================ */
.sidebar {
  background: #FFFFFF;
  border-right: 1px solid var(--syri-line);
  padding-top: 6px;
}
.sidebar .sidebar-content { padding-bottom: 8px; }
.syri-side-head {
  display: flex; align-items: center; gap: 8px;
  font-weight: 600; font-size: .88rem; color: var(--syri-ink);
  margin: 18px 0 6px; padding-left: 9px;
  position: relative;
}
.syri-side-head::before {
  content: ""; position: absolute; left: 0; top: 50%; transform: translateY(-50%);
  width: 3px; height: 15px; border-radius: 2px; background: var(--syri-accent);
}
.syri-side-head:first-child { margin-top: 2px; }
.syri-side-chip {
  display: inline-flex; align-items: center; justify-content: center;
  width: 22px; height: 22px; border-radius: 7px;
  background: var(--syri-accent-s); color: var(--syri-accent);
  font-size: .72rem; flex: none;
}
.syri-side-note { color: var(--syri-muted); font-size: .76rem; line-height: 1.5; margin-bottom: 8px; }

/* 19 个类型的复选框列表：收进带边框的滚动区，别把侧栏拉成一条长河 */
.sidebar .shiny-options-group {
  max-height: 286px;
  overflow-y: auto;
  padding: 7px 9px;
  border: 1px solid var(--syri-line);
  border-radius: 10px;
  background: var(--syri-tint);
}
.sidebar .shiny-options-group .checkbox { margin: 2px 0; }
.sidebar .shiny-options-group label { font-size: .82rem; color: var(--syri-ink-2); }
.sidebar .form-check-input { margin-top: .18em; }
.sidebar .shiny-input-container { margin-bottom: .55rem; }
.sidebar label, .sidebar .control-label { font-size: .8rem; color: var(--syri-ink-2); font-weight: 500; margin-bottom: 3px; }
.sidebar hr { margin: 14px 0; border-color: var(--syri-line); }
/* 收起侧栏的小箭头：默认只是一个裸字符，做成有边界的圆角按钮 */
.bslib-sidebar-layout > .collapse-toggle {
  background: #FFFFFF;
  border: 1px solid var(--syri-line-2);
  border-radius: 8px;
  width: 26px; height: 26px;
  color: var(--syri-muted);
  box-shadow: 0 1px 2px rgba(15, 23, 42, .06);
  transition: color .14s ease, border-color .14s ease;
}
.bslib-sidebar-layout > .collapse-toggle:hover { color: var(--syri-accent); border-color: var(--syri-accent); }
.sidebar .shiny-text-output, .sidebar .shiny-html-output p {
  font-size: .76rem; color: var(--syri-muted); line-height: 1.55;
}

/* ============================ 卡片 ============================ */
.bslib-card, .card {
  border: 1px solid var(--syri-line);
  border-radius: 14px;
  background: #FFFFFF;
  box-shadow: 0 1px 2px rgba(15, 23, 42, .045);
  transition: box-shadow .16s ease, border-color .16s ease;
}
.bslib-card:hover, .card:hover {
  box-shadow: 0 6px 18px -8px rgba(15, 23, 42, .18);
  border-color: var(--syri-line-2);
}
.card-header {
  background-color: #FFFFFF;
  border-bottom: 1px solid var(--syri-line);
  color: var(--syri-ink);
  font-weight: 600;
  font-size: .88rem;
  padding: .5rem .9rem;
  border-radius: 14px 14px 0 0;
}
.card-header:has(> .card-header-tabs) { background-color: var(--syri-tint); padding: .3rem .45rem; }
.card.border-primary { border-color: rgba(36, 113, 163, .38) !important; }
.card.border-warning { border-color: rgba(180, 83, 9, .35) !important; }
.syri-card-head { display: flex; justify-content: space-between; align-items: center; gap: 10px; flex-wrap: wrap; }
.syri-card-btns { display: flex; gap: 7px; flex-wrap: wrap; align-items: center; }
.syri-card-title { display: inline-flex; align-items: center; gap: 9px; letter-spacing: .005em; }
.syri-ic {
  display: inline-flex; align-items: center; justify-content: center;
  width: 25px; height: 25px; border-radius: 8px;
  background: var(--syri-accent-s); color: var(--syri-accent);
  font-size: .76rem; flex: none;
}
/* 卡片头里的下载按钮：降为「幽灵按钮」，别和主操作抢 */
.card-header .btn, .card-header .shiny-download-link {
  border-radius: 8px;
  font-size: .76rem;
  padding: .2rem .58rem;
  color: var(--syri-muted);
  background: #FFFFFF;
  border: 1px solid var(--syri-line-2);
  box-shadow: none;
}
.card-header .btn:hover, .card-header .shiny-download-link:hover {
  color: var(--syri-accent-d); border-color: var(--syri-accent); background: var(--syri-accent-s);
}

/* ============================ KPI 卡（value box） ============================ */
/* 原生 value_box 用 bg-primary 铺满整块，四个并列就是四面彩墙。这里统一翻成
   白卡：左侧 3px 色条承担「标识」，数字回到墨色，颜色只留在图标上。 */
.bslib-value-box {
  position: relative;
  border-radius: 14px;
  overflow: hidden;
  padding-left: 4px;
}
.bslib-value-box.card { background-color: #FFFFFF !important; }
.bslib-value-box::before {
  content: ""; position: absolute; left: 0; top: 0; bottom: 0; width: 4px;
  border-radius: 13px 0 0 13px; background: var(--kpi, var(--syri-accent));
}
.bslib-value-box.bg-primary   { --kpi: #2471A3; }
.bslib-value-box.bg-secondary { --kpi: #64748B; }
.bslib-value-box.bg-info      { --kpi: #0E7490; }
.bslib-value-box.bg-success   { --kpi: #15803D; }
.bslib-value-box.bg-warning   { --kpi: #B45309; }
.bslib-value-box.bg-danger    { --kpi: #B42318; }
.bslib-value-box .value-box-title {
  color: var(--syri-muted) !important;
  font-size: .76rem !important;
  font-weight: 600;
  letter-spacing: .02em;
  margin-bottom: 3px !important;
}
.bslib-value-box .value-box-value {
  color: var(--syri-ink) !important;
  font-size: 1.52rem !important;
  font-weight: 700;
  line-height: 1.1 !important;
  font-variant-numeric: tabular-nums;
  letter-spacing: -.01em;
}
.bslib-value-box .value-box-grid { align-items: center; }
.bslib-value-box .value-box-showcase {
  color: var(--kpi, var(--syri-accent)) !important;
  opacity: 1;
  display: flex; align-items: center; justify-content: center;
}
.bslib-value-box .value-box-showcase i {
  display: inline-flex; align-items: center; justify-content: center;
  width: 40px; height: 40px; border-radius: 11px;
  background: var(--syri-tint);
  border: 1px solid var(--syri-line);
  font-size: 1rem;
}
/* 支持 color-mix 的浏览器里，图标底色取各自的 KPI 色（10% 淡化）；
   不支持的浏览器保留上面的中性底色，不影响可读性 */
@supports (background: color-mix(in srgb, red 10%, white)) {
  .bslib-value-box .value-box-showcase i {
    background: color-mix(in srgb, var(--kpi, var(--syri-accent)) 10%, #FFFFFF);
    border-color: color-mix(in srgb, var(--kpi, var(--syri-accent)) 22%, transparent);
  }
}
.bslib-value-box .value-box-title { white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }

/* ============================ 说明条 ============================ */
.syri-note {
  display: flex; align-items: flex-start; gap: 8px;
  font-size: .8rem; line-height: 1.6;
  border-radius: 10px; padding: 8px 12px; margin: 2px 2px 10px;
}
.syri-note i { margin-top: 3px; flex: none; }
.syri-note-info { background: var(--syri-accent-s); border: 1px solid rgba(36, 113, 163, .18); color: #1D4F73; }
.syri-note-warn { background: #FFF9EC; border: 1px solid #F3E2BE; color: #8A5B00; }
.syri-note-ok   { background: #F0F9F4; border: 1px solid #CDE8DA; color: #1E6B47; }
.syri-note-err  { background: #FDF2F2; border: 1px solid #F5D2D2; color: #96231F; }

/* 空状态：Shiny 的 validate(need()) 默认把灰字打在输出区左上角，
   放在这么高的卡片里像是排版错位。改成在整块输出区里居中、降饱和。 */
.shiny-output-error-validation {
  display: flex; align-items: center; justify-content: center;
  height: 100%; padding: 16px; text-align: center;
  color: #94A3B8 !important; font-size: .85rem; font-weight: 400;
}

/* ============================ 标签页 ============================ */
.card-header-tabs { border-bottom: none; margin: 0; gap: 2px; }
.card-header-tabs .nav-link {
  border: 1px solid transparent;
  border-radius: 9px;
  color: var(--syri-muted);
  font-weight: 500;
  font-size: .85rem;
  padding: .34rem .8rem;
  margin: 2px;
}
.card-header-tabs .nav-link:hover { color: var(--syri-accent-d); background: rgba(36, 113, 163, .06); }
.card-header-tabs .nav-link.active {
  color: var(--syri-accent-d);
  background: #FFFFFF;
  border-color: var(--syri-line);
  box-shadow: 0 1px 2px rgba(15, 23, 42, .06);
}

/* ============================ 按钮 ============================ */
.btn { border-radius: 9px; font-weight: 500; font-size: .85rem; }
.btn-sm { border-radius: 8px; font-size: .78rem; padding: .26rem .68rem; }
.btn-primary { background-color: var(--syri-accent); border-color: var(--syri-accent); }
.btn-primary:hover, .btn-primary:focus, .btn-primary:active {
  background-color: var(--syri-accent-d) !important; border-color: var(--syri-accent-d) !important; box-shadow: none !important;
}
.btn-outline-primary { color: var(--syri-accent); border-color: rgba(36, 113, 163, .45); }
.btn-outline-primary:hover { background-color: var(--syri-accent); color: #FFFFFF; border-color: var(--syri-accent); }
.btn-outline-secondary { color: var(--syri-muted); border-color: var(--syri-line-2); background: #FFFFFF; }
.btn-outline-secondary:hover { background-color: var(--syri-tint); color: var(--syri-ink-2); border-color: #94A3B8; }
.btn:focus-visible { outline: 2px solid rgba(36, 113, 163, .35); outline-offset: 2px; box-shadow: none; }

/* ============================ 表单 ============================ */
.form-control, .form-select {
  border-radius: 9px; border-color: #D3DCE6; font-size: .85rem; color: var(--syri-ink-2);
  background-color: #FFFFFF;
}
.form-control:focus, .form-select:focus {
  border-color: var(--syri-accent);
  box-shadow: 0 0 0 3px rgba(36, 113, 163, .13);
}
.selectize-input {
  border-radius: 9px !important; border-color: #D3DCE6 !important;
  padding: .4rem .7rem !important; box-shadow: none !important; font-size: .85rem; min-height: 36px;
}
.selectize-input.focus { border-color: var(--syri-accent) !important; box-shadow: 0 0 0 3px rgba(36, 113, 163, .13) !important; }
.selectize-dropdown { border-radius: 10px; border-color: var(--syri-line-2); box-shadow: 0 8px 22px -10px rgba(15, 23, 42, .3); }
.irs--shiny .irs-bar, .irs--shiny .irs-handle { border-color: var(--syri-accent); }
.irs--shiny .irs-single, .irs--shiny .irs-from, .irs--shiny .irs-to { background: var(--syri-accent); }
.irs--shiny .irs-handle { box-shadow: 0 1px 3px rgba(15, 23, 42, .2); }
.form-check-input:checked { background-color: var(--syri-accent); border-color: var(--syri-accent); }
.form-check-input:focus { border-color: var(--syri-accent); box-shadow: 0 0 0 3px rgba(36, 113, 163, .13); }
input[type="file"].form-control { border-radius: 9px; border-color: #D3DCE6; padding: .38rem .7rem; background: #FFFFFF; }
.btn-file {
  background: #FFFFFF; border: 1px solid var(--syri-line-2); color: var(--syri-ink-2);
  border-radius: 9px 0 0 9px; font-size: .82rem; font-weight: 500; padding: .4rem .85rem;
  cursor: pointer; transition: background-color .14s ease, color .14s ease, border-color .14s ease;
}
.btn-file:hover { background: var(--syri-tint); border-color: #94A3B8; color: var(--syri-accent-d); }
.input-group > .form-control { border-radius: 0 9px 9px 0; }
.form-group > label, .control-label { font-size: .82rem; font-weight: 500; color: var(--syri-ink-2); margin-bottom: 4px; }

/* ============================ 表格 ============================ */
table.dataTable { font-size: .84rem; border-collapse: separate; border-spacing: 0; }
table.dataTable thead th {
  background-color: var(--syri-tint);
  color: var(--syri-ink-2);
  font-weight: 600; font-size: .78rem; letter-spacing: .01em;
  white-space: nowrap;
  border-bottom: 1px solid var(--syri-line-2) !important;
}
table.dataTable tbody td { vertical-align: middle; border-color: var(--syri-line) !important; font-variant-numeric: tabular-nums; }
table.dataTable tbody tr:hover > * { background-color: rgba(36, 113, 163, .05) !important; }
.dataTables_wrapper .dataTables_length, .dataTables_wrapper .dataTables_info,
.dataTables_wrapper .dataTables_paginate { font-size: .78rem; color: var(--syri-muted); }
.dataTables_wrapper .dataTables_paginate .paginate_button { border-radius: 7px; }
.dataTables_wrapper .dataTables_paginate .paginate_button.current,
.dataTables_wrapper .dataTables_paginate .paginate_button.current:hover {
  background: var(--syri-accent) !important; color: #FFFFFF !important; border-color: var(--syri-accent) !important;
}

/* ============================ 文本与滚动条 ============================ */
.card .text-muted, .bslib-card .text-muted { font-size: .8rem; }
.sidebar .text-muted { font-size: .76rem; }
h1, h2, h3, h4, h5 { color: var(--syri-ink); letter-spacing: -.005em; }
::-webkit-scrollbar { width: 10px; height: 10px; }
::-webkit-scrollbar-thumb { background: #CBD5E1; border-radius: 8px; border: 3px solid transparent; background-clip: content-box; }
::-webkit-scrollbar-thumb:hover { background: #AEBACB; background-clip: content-box; }
::-webkit-scrollbar-track { background: transparent; }

/* ============================ 强制浅色防御 ============================
   本设计系统为浅色专用。bslib 0.11 / Bootstrap 5.3 默认跟随系统配色
   （data-bs-theme=auto → 系统深色时整页变暗）。除 GB_HEAD 的 meta 与 JS 外，
   这里再兜底：万一 <html> 被写上 data-bs-theme="dark"，也用浅色值覆盖回去。
   变量值与主题浅色 :root 一致；本块经 bs_add_rules 追加在主题 CSS 末尾，
   级联上晚于 Bootstrap 自带的 [data-bs-theme="dark"] 规则，覆盖必然生效。 */
[data-bs-theme="dark"] {
  --bs-body-bg: #F1F5FA;
  --bs-body-color: #334155;
  --bs-body-color-rgb: 51,65,85;
  --bs-tertiary-bg: #E4EAF2;
  --bs-secondary-bg: #D3DCE6;
  --bs-border-color: #C3CCD8;
  --bs-emphasis-color: #16202E;
  --bs-secondary-color: rgba(51,65,85,.75);
  --bs-link-color: #2471A3;
  --bs-link-hover-color: #1D5A82;
  --bs-primary: #2471A3;
  --bs-primary-rgb: 36,113,163;
}
[data-bs-theme="dark"], [data-bs-theme="dark"] body { background-color: #F1F5FA; color: #334155; }
[data-bs-theme="dark"] .navbar { background-color: #FFFFFF; }
[data-bs-theme="dark"] .sidebar { background-color: #FFFFFF; }
[data-bs-theme="dark"] .card, [data-bs-theme="dark"] .bslib-card {
  background-color: #FFFFFF; color: #16202E; border-color: rgba(15,23,42,.075);
}
[data-bs-theme="dark"] .card-header { background-color: #FFFFFF; color: #16202E; border-bottom-color: rgba(15,23,42,.075); }
[data-bs-theme="dark"] .form-control, [data-bs-theme="dark"] .form-select,
[data-bs-theme="dark"] .selectize-input, [data-bs-theme="dark"] .dropdown-menu,
[data-bs-theme="dark"] .modal-content, [data-bs-theme="dark"] .popover,
[data-bs-theme="dark"] .input-group-text, [data-bs-theme="dark"] .list-group-item {
  background-color: #FFFFFF; color: #16202E; border-color: #D3DCE6;
}
[data-bs-theme="dark"] .dropdown-item { color: #16202E; }
[data-bs-theme="dark"] .dropdown-item:hover, [data-bs-theme="dark"] .dropdown-item:focus { background-color: #F1F5F9; }
[data-bs-theme="dark"] table.dataTable { color: #16202E; }
[data-bs-theme="dark"] table.dataTable thead th { background-color: #F7FAFD; color: #334155; }
[data-bs-theme="dark"] table.dataTable tbody td { background-color: #FFFFFF; color: #16202E; }
[data-bs-theme="dark"] .text-muted { color: #64748B; }
[data-bs-theme="dark"] .text-warning { color: #9A6700; }
[data-bs-theme="dark"] .text-danger { color: #C10000; }
[data-bs-theme="dark"] .text-success { color: #00891A; }
[data-bs-theme="dark"] .btn-outline-secondary { color: #64748B; border-color: rgba(15,23,42,.14); }
[data-bs-theme="dark"] .btn-outline-secondary:hover { background-color: #F7FAFD; color: #334155; }
[data-bs-theme="dark"] .bslib-value-box.card { background-color: #FFFFFF !important; }
[data-bs-theme="dark"] .bslib-value-box .value-box-title { color: #64748B !important; }
[data-bs-theme="dark"] .bslib-value-box .value-box-value { color: #16202E !important; }
'

GB_THEME <- bslib::bs_theme(
  version = 5,
  primary = "#2471A3",
  base_font = GB_UI_FONT,
  bg = "#EDF2F8",
  fg = "#1F2937",
  "navbar-bg" = "#FFFFFF"
) |>
  bslib::bs_add_rules(GB_CSS)

## =============================================================================
##  已有油菜数据（唯一的 SYRI 数据模式）
##
##  在线版只有这一个数据来源：随发行包提供的裁剪版索引库
##  db/gene_browser.db（五类结构变异 + len >= 10 bp）。
##  「上传自有数据」模式属于本地版，这里没有入口。
## =============================================================================
.mode_a <- bslib::nav_panel(
  "Existing rapeseed data",
  value = "existing",
  .app_page(
    shiny::uiOutput("db_status"),
    bslib::navset_card_tab(
      ## 「数据总看板」与「基因查询」的 UI 来自 gb_shared.R；
      ## p = "" 保证所有 id 与历史版本逐字一致（server.R 里也是同一套反应链）
      bslib::nav_panel("Dashboard",
        gb_dashboard_ui(p = "", shared_min_max = 15L)),
      ## ---- 类型统计（表格 + 可视化两图，SQLite/RDS 秒开）----
      bslib::nav_panel("Type statistics",
        .tbl_card("SV type count matrix per sample", "table", "tbl_counts_a", "dl_counts_a"),
        .plot_card("SV type composition per sample (stacked bars)", "chart-column",
          "plot_stack_a", "480px", "dl_stack_a_svg"),
        .plot_card("Length density curves for selected types", "chart-line",
          "plot_density_a", "480px", "dl_density_a_svg")
      ),
      bslib::nav_panel("Gene query",
        gb_gene_query_ui(p = "")),
      ## ---- 结构变异明细（SQLite，秒开）----
      ## sv_detail 只存了 SR（TRANS / DUP / INV）：裁剪后 AL 与 NOTAL 一条不剩，
      ## 所以这里不再给「包含大类」勾选框 —— 只留一个选项的勾选框等于没有控件，
      ## 反倒让用户以为能切到别的大类。口径直接写在按钮行里。
      bslib::nav_panel("Structural variant details",
        bslib::card(fill = FALSE,
          bslib::card_header(.card_head("Browse structural variants per sample (SR only: TRANS / DUP / INV)", "table-list")),
          shiny::div(style = "padding:12px; display:flex; gap:14px; align-items:flex-end; flex-wrap:wrap;",
            shiny::div(style = "min-width:240px;", shiny::selectInput("detail_sample_a", "Sample", choices = NULL)),
            shiny::div(style = "min-width:260px; padding-bottom:6px;",
              shiny::tags$span(class = "text-muted", style = "font-size:0.85rem;",
                "Class: SR structural rearrangements (the only class in this edition)")),
            shiny::actionButton("detail_load_a", "Load details", class = "btn-primary", icon = shiny::icon("table")),
            shiny::downloadButton("dl_detail_a", "Download details CSV", class = "btn-outline-primary")),
          shiny::div(style = "padding:0 12px;", shiny::uiOutput("detail_note_a")),
          DT::DTOutput("tbl_detail_a"))
      )
    )
  )
)

## =============================================================================
##  泛基因组分析（由 PanGenomeShiny 并入）
##
##  数据是 OrthoFinder 的 Orthogroups.GeneCount / og.txt / trait.txt，
##  与 SYRI 的结构变异无关，所以独立成一个顶级页签，内部再分 8 个子页。
##  UI 与服务端都在 R/pg_module.R（pg_ui / pg_server）。
## =============================================================================
.mode_pg <- bslib::nav_panel(
  "Pangenome analysis",
  value = "pangenome",
  .app_page(pg_ui())
)

## =============================================================================
##  强制浅色模式（三重保险，缺一不可）
## =============================================================================
##  背景：bslib 0.11 / Bootstrap 5.3 默认跟随系统配色（navbar 上可见
##  data-bs-theme="auto"）。系统/浏览器处于深色时，整页会被压暗，而本设计
##  系统（灰底白卡、浅色表格表单）是浅色专用，深色下会明显难看。
##  保险 1：meta 声明本页仅支持浅色 → 遵守标准的浏览器不做自动深色渲染
##  保险 2：JS 把 data-bs-theme="light" 写到 <html> → Bootstrap 的
##          [data-bs-theme="dark"] 深色规则永远不匹配
##          （经 page_navbar(header=) 注入，在导航栏后、正文前执行，
##            早于任何 bslib 组件初始化；不能用 tagList 包裹整页——
##            那会让 Shiny 重建 <html> 并丢掉 lang="zh-CN"）
##  保险 3：GB_CSS 末尾的 [data-bs-theme="dark"] 防御块 → 属性万一被第三方
##          （扩展、未来版本行为）改成 dark，也用浅色值覆盖回去
GB_HEAD <- shiny::tagList(
  shiny::tags$meta(name = "color-scheme", content = "light"),
  shiny::tags$meta(name = "supported-color-schemes", content = "light"),
  shiny::tags$link(rel = "stylesheet", type = "text/css", href = "pg.css"),
  ## ---- 界面语言切换（中文 / English）--------------------------------------
  ## 图里的文字一律保持英文：翻译在浏览器端做，跳过 <svg> / <img>，
  ## 所以图注、坐标轴、图例都不受影响。详见 www/i18n.js 头部说明。
  shiny::tags$style(shiny::HTML(
    ".lang-switch{display:inline-flex;align-items:center;gap:2px;padding:2px;
       border-radius:999px;background:rgba(36,113,163,.08);}
     .lang-switch .lang-btn{border:0;background:transparent;color:#33566F;
       font-size:12.5px;line-height:1;padding:6px 11px;border-radius:999px;
       cursor:pointer;transition:background .15s,color .15s;white-space:nowrap;}
     .lang-switch .lang-btn:hover{background:rgba(36,113,163,.14);}
     .lang-switch .lang-btn.active{background:#2471A3;color:#fff;}
     @media (max-width: 600px){ .lang-switch .lang-btn{padding:5px 8px;font-size:12px;} }")),
  shiny::tags$script(src = "i18n.zh.js?v=11"),
  shiny::tags$script(src = "i18n.js?v=5"),
  shiny::tags$script(shiny::HTML(
    "document.documentElement.setAttribute('data-bs-theme','light');")),
  ## ---- 泛基因组页签：收起页面级侧栏 ----------------------------------------
  ## 全局侧栏（变异类型 / 长度过滤 / 绘图选项）只对「已有油菜数据」有意义；
  ## 「泛基因组分析」自带一套控制面板，留在页面上只会让人误以为要一起调。
  ## 这里按导航项的 data-value 切换 body.pg-mode，由 www/pg.css 收起侧栏。
  shiny::tags$script(shiny::HTML(
    "(function(){
       function setMode(on){ document.body.classList.toggle('pg-mode', !!on); }
       function syncFromActive(){
         var a = document.querySelector('.navbar a[data-value].active');
         setMode(a && a.getAttribute('data-value') === 'pangenome');
       }
       document.addEventListener('DOMContentLoaded', syncFromActive);
       document.addEventListener('shiny:connected', syncFromActive);
       document.addEventListener('click', function(e){
         var a = e.target.closest ? e.target.closest('.navbar a[data-value]') : null;
         if (!a) return;
         setTimeout(function(){
           setMode(a.getAttribute('data-value') === 'pangenome');
         }, 0);
       }, true);
     })();"))
)

ui <- bslib::page_navbar(
  id = "main_nav",
  ## 没配 SYRI 数据（分发版）时默认进泛基因组页；有数据时保持原有的第一个页签
  selected = GB_DEFAULT_TAB,
  title = shiny::tags$span(
    shiny::icon("dna", style = "color:#2471A3; margin-right:7px;"),
    shiny::tags$span(style = "font-weight:600;", "PanVariome"),
    shiny::tags$span(style = "font-weight:400; font-size:0.8em; opacity:.65;", " · Online edition · structural variation · pangenome")),
  theme = GB_THEME,
  lang = "zh-CN",
  window_title = "PanVariome Online · Structural variation and pangenome analysis",
  header = GB_HEAD,

  sidebar = bslib::sidebar(
    width = 340, open = "desktop",

    .side_head("SV types", "filter"),
    ## 在线版只带五类（GB_TYPE_CHOICES 已收窄），这里把口径写在最显眼处，
    ## 免得用户以为「类型少了」是页面出错
    .side_note("Drives the dashboard, gene query and every plot. This edition includes only five types (DUP / INS / DEL / INV / TRANS) with length ≥ 10 bp."),
    shiny::div(style = "display:flex; gap:6px; margin:4px 0 8px; flex-wrap:wrap;",
      shiny::actionButton("types_all", "All", class = "btn-outline-secondary btn-sm"),
      shiny::actionButton("set_struct_types", "Structural variants", class = "btn-outline-primary btn-sm"),
      shiny::actionButton("types_default", "Default 5 types", class = "btn-outline-secondary btn-sm"),
      shiny::actionButton("types_none", "Clear", class = "btn-outline-secondary btn-sm")),
    shiny::checkboxGroupInput("sv_types", NULL,
      choices = GB_TYPE_CHOICES, selected = GB_ALL_TYPES, width = "100%"),
    shiny::uiOutput("types_note"),

    .side_head("Length filter", "ruler"),
    .side_note("Only count variants whose length falls in the range. Leave blank for no limit (minimum in this database: 10 bp)."),
    shiny::div(style = "display:flex; flex-wrap:wrap; gap:6px; margin:6px 0 8px;",
      shiny::actionButton("len_all",   "No filter",    class = "btn-outline-secondary btn-sm"),
      shiny::actionButton("len_ge50",  "\u2265 50 bp",  class = "btn-outline-primary btn-sm"),
      shiny::actionButton("len_ge1k",  "\u2265 1 kb",   class = "btn-outline-primary btn-sm"),
      shiny::actionButton("len_ge10k", "\u2265 10 kb",  class = "btn-outline-primary btn-sm")),
    shiny::div(style = "display:flex; gap:10px;",
      shiny::div(style = "flex:1;", shiny::numericInput("len_min", "Min length (bp)", value = NA, min = 1, step = 100)),
      shiny::div(style = "flex:1;", shiny::numericInput("len_max", "Max length (bp)", value = NA, min = 1, step = 100))),
    shiny::actionButton("apply_filter", "Apply filter to dashboard", class = "btn-primary btn-sm", width = "100%"),
    .side_note("The dashboard recomputes after you click \"Apply filter\"; type statistics, plots and gene query update immediately."),
    shiny::uiOutput("len_note"),

    .side_head("Plot options", "sliders"),
    shiny::selectizeInput("samples", "Samples included in plots", choices = NULL, multiple = TRUE, width = "100%"),
    shiny::radioButtons("bar_mode", "Y axis of the stacked bars",
      choices = c("Absolute counts (stacked)" = "stack", "Percentages (stacked)" = "percent",
                  "Absolute counts (grouped, log10)" = "dodge_log"), selected = "stack"),
    shiny::checkboxInput("bar_labels", "Label counts on bars (segments ≥ 2%)", value = TRUE),
    shiny::sliderInput("dens_adjust", "Density bandwidth multiplier", min = 0.2, max = 3, value = 1, step = 0.1),
    shiny::checkboxInput("dens_fill", "Fill area under the curve", value = FALSE)
  ),

  .mode_a,
  .mode_pg,

  ## 语言切换放在导航栏最右端；no-i18n 让翻译引擎跳过这段按钮本身
  bslib::nav_spacer(),
  bslib::nav_item(
    shiny::tags$div(
      class = "lang-switch no-i18n", role = "group", `aria-label` = "Language / 语言",
      shiny::tags$button(type = "button", class = "lang-btn", `data-lang` = "zh",
                         onclick = "SyriLang.set('zh')", "中文"),
      shiny::tags$button(type = "button", class = "lang-btn", `data-lang` = "en",
                         onclick = "SyriLang.set('en')", "EN")))
)
