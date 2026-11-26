## =============================================================================
##  test_i18n.R  --  本地版中英切换（词典 / 引擎 / 界面接线）
##
##  用法（在 syri_suite 目录下）：Rscript tests/test_i18n.R
##
##  为什么要有这个测试：
##    语言切换是纯浏览器端的东西，R 这一侧看不见它，所以最容易「改着改着就断了」
##    却没人发现。这里把三件事钉住：
##      1. 界面真的引了那两个脚本、真的有切换按钮；
##      2. 词典文件结构对、条数不掉、关键文案都在、英文值里不再含中文；
##      3. 引擎默认中文、导出 SyriLang、并且保留了「跳过图」的规则。
##    真正的渲染效果由 _i18n/check_en.py 与 check_roundtrip.py 用无头浏览器验。
## =============================================================================

base_dir <- normalizePath(".")
setwd(base_dir)

PASS <- 0L; FAIL <- 0L
chk <- function(label, cond, extra = "") {
  ok <- isTRUE(cond)
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  cat(sprintf("  [%s] %s %s\n", if (ok) "PASS" else "FAIL", label,
              if (nzchar(extra)) paste0("(", extra, ")") else ""))
}

read_txt <- function(p) {
  if (!file.exists(p)) return("")
  paste(readLines(p, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}

ui   <- read_txt("ui.R")
eng  <- read_txt("www/i18n.js")
dict <- read_txt("www/i18n.en.js")

## ------------------------------------------------------------------ 界面接线
cat("\n== 界面接线 ==\n")

chk("www/i18n.js 存在", nzchar(eng))
chk("www/i18n.en.js 存在", nzchar(dict))
chk("ui.R 引入 i18n.en.js", grepl('src = "i18n.en.js', ui, fixed = TRUE))
chk("ui.R 引入 i18n.js",    grepl('src = "i18n.js', ui, fixed = TRUE))
## 必须先加载词典再加载引擎
pos_dict <- regexpr('src = "i18n.en.js', ui, fixed = TRUE)[1]
pos_eng  <- regexpr('src = "i18n.js', ui, fixed = TRUE)[1]
chk("词典在引擎之前加载", pos_dict > 0 && pos_eng > pos_dict,
    sprintf("%d < %d", pos_dict, pos_eng))
chk("导航栏有两个语言按钮", grepl("lang-btn", ui, fixed = TRUE) &&
      grepl('data-lang` = "zh"', ui, fixed = TRUE) &&
      grepl('data-lang` = "en"', ui, fixed = TRUE))
chk("切换按钮标记 no-i18n（引擎不碰它自己）", grepl("lang-switch no-i18n", ui, fixed = TRUE))
chk("按钮 onclick 调 SyriLang.set", grepl("SyriLang.set('en')", ui, fixed = TRUE) &&
      grepl("SyriLang.set('zh')", ui, fixed = TRUE))
chk("语言按钮在导航栏最右端（nav_spacer + nav_item）",
    grepl("bslib::nav_spacer()", ui, fixed = TRUE) &&
      grepl("bslib::nav_item(", ui, fixed = TRUE))

## ------------------------------------------------------------------ 页脚
## 访客统计地球图 + 访问计数 + ICP 备案号只属于「在线版」：脚本挂在服务器的
## /stats/map.js 上，备案号对应已备案域名。离线打包版两者都没有，页脚必须整块消失，
## 否则本地打开就是个空地球 + 一条与 127.0.0.1 无关的备案号，英文界面里还多两行中文。
cat("\n== 页脚（仅在线版）==\n")

source("R/ui_kit.R", encoding = "UTF-8")
gb_online_env <- Sys.getenv("GB_ONLINE")
GB_ONLINE <- FALSE
h_off <- paste(as.character(.app_page("x")), collapse = " ")
GB_ONLINE <- TRUE
h_on <- paste(as.character(.app_page("x")), collapse = " ")
rm(GB_ONLINE)
chk("离线版不渲染页脚（无地球图 / 备案号 / 统计脚本）",
    !grepl("syri-visit", h_off, fixed = TRUE) &&
      !grepl("ICP", h_off, fixed = TRUE) &&
      !grepl("stats/map.js", h_off, fixed = TRUE))
chk("在线版仍渲染页脚（GB_ONLINE=1，合规信息不能丢）",
    grepl("syri-visit", h_on, fixed = TRUE) &&
      grepl("ICP", h_on, fixed = TRUE) &&
      grepl("stats/map.js", h_on, fixed = TRUE),
    "在线版靠 nginx 的 /stats/map.js")
chk("GB_ONLINE 默认关闭（global.R）",
    grepl('Sys.getenv("GB_ONLINE", "0")', read_txt("global.R"), fixed = TRUE))
chk("在线部署单元里打开 GB_ONLINE=1",
    grepl("Environment=GB_ONLINE=1",
          read_txt(file.path("deploy", "syri-suite.service")), fixed = TRUE))

## ------------------------------------------------------------------ 引擎
cat("\n== 引擎（www/i18n.js）==\n")

chk("默认语言是中文", grepl('var lang = "zh"', eng, fixed = TRUE))
chk("语言优先级：?lang= > localStorage > 默认中文",
    grepl('get("lang")', eng, fixed = TRUE) &&
      grepl("localStorage.getItem", eng, fixed = TRUE) &&
      !grepl("navigator.language", eng, fixed = TRUE),
    "本地版不看浏览器语言")
chk("导出 window.SyriLang", grepl("window.SyriLang = {", eng, fixed = TRUE))
chk("有 set / get / toggle", grepl("set: function", eng, fixed = TRUE) &&
      grepl("get: function", eng, fixed = TRUE) &&
      grepl("toggle: function", eng, fixed = TRUE))
## 图里的文字必须保持原样：这几个标签在 SKIP_TAG 里
for (tg in c("SVG: 1", "CANVAS: 1", "SCRIPT: 1", "STYLE: 1")) {
  chk(sprintf("跳过 <%s>", sub(": 1", "", tg, fixed = TRUE)), grepl(tg, eng, fixed = TRUE))
}
chk("跳过 .no-i18n 区域", grepl('indexOf("no-i18n")', eng, fixed = TRUE))
chk("用 WeakMap 记中文原文（切回是还原，不是再翻一次）",
    grepl("new WeakMap()", eng, fixed = TRUE) && grepl("origText", eng, fixed = TRUE))
chk("MutationObserver 盯动态内容", grepl("new MutationObserver", eng, fixed = TRUE))
chk("也盯属性变化（DataTables 事后写 aria-label）",
    grepl("attributes: true", eng, fixed = TRUE) &&
      grepl('attributeFilter: ["placeholder", "title", "aria-label"]', eng, fixed = TRUE))
chk("翻 document.title", grepl("document.title", eng, fixed = TRUE))
chk("同一节点多段时逐段翻（segment）",
    grepl("function segment(", eng, fixed = TRUE))
chk("DataTables 排序提示拆开处理（DT_SORT）",
    grepl("activate to sort column", eng, fixed = TRUE) &&
      grepl("DT_SORT", eng, fixed = TRUE))
chk("同步 <html lang>", grepl('documentElement.setAttribute("lang"', eng, fixed = TRUE))

## ------------------------------------------------------------------ 词典
cat("\n== 词典（www/i18n.en.js）==\n")

chk("有 window.SYRI_I18N_EN", grepl("window.SYRI_I18N_EN = {", dict, fixed = TRUE))
chk("有 window.SYRI_I18N_PAT_EN", grepl("window.SYRI_I18N_PAT_EN = [", dict, fixed = TRUE))

## 逐行解析成 name -> value（文件是生成出来的，格式固定：两空格缩进的 "键": "值",）
kv <- list()
for (ln in strsplit(dict, "\n", fixed = TRUE)[[1]]) {  m <- regmatches(ln, regexec('^  "((?:[^"\\\\]|\\\\.)*)": "(.*)",?$', ln))[[1]]
  if (length(m) == 3L) kv[[length(kv) + 1L]] <- c(m[2], m[3])
}
n_kv <- length(kv)
cat(sprintf("  词表条目：%d\n", n_kv))
chk("词表规模不掉（>= 600 条）", n_kv >= 600, as.character(n_kv))

## 模板条数（文件里模板行长这样：  ["^中文模板$", "English $1"],
lines_all <- strsplit(dict, "\n", fixed = TRUE)[[1]]
n_pat <- sum(startsWith(lines_all, '  ["'))
cat(sprintf("  模板条目：%d\n", n_pat))
chk("模板规模不掉（>= 60 条）", n_pat >= 60, as.character(n_pat))

keys <- vapply(kv, `[`, "", 1)
keys <- gsub('\\\\n', "\n", keys)
vals <- vapply(kv, `[`, "", 2)

chk("键不重复", !anyDuplicated(keys))
chk("英文值里不再含中文（除白名单外一律干净）",
    !any(grepl("[\u4e00-\u9fff]", vals)))

## 关键文案抽查：这些是最常被看见的字
must <- c(
  "结构变异分析"        = "Structural",
  "数据总看板"          = "Dashboard",
  "基因查询"            = "Gene",
  "泛基因组分析"        = "Pangenome",
  "示例数据"            = "Example",
  "载入示例数据（油菜 15 个基因组）" = "example",
  "清除示例数据"        = "example",
  "或：上传自有数据"    = "upload",
  "① 在线计算"          = "Online",
  "② 数据"              = "Data",
  "⑧ 单 OG 检索"        = "lookup",
  "OG 矩阵（派生）"     = "derived",
  "由 GeneCount 派生"   = "Derived",
  "分析索引（「数据总看板」「基因查询」需要）" = "index",
  "结构变异明细"        = "details",
  "基因注释"            = "annotation"
)
for (k in names(must)) {
  got <- if (k %in% keys) vals[[match(k, keys)]] else NA_character_
  chk(sprintf("词条：%s", k),
      !is.na(got) && grepl(must[[k]], got, ignore.case = TRUE),
      if (is.na(got)) "缺失" else substr(got, 1, 40))
}

## 词条的键必须带中文（纯英文键没有意义）
chk("所有键都含中文", all(grepl("[\u4e00-\u9fff]", keys)))

## 模板与词典不重叠：带占位符的键不该留在精确词典里
chk("精确词典里没有遗留的 printf 键", !any(grepl("%[ds]", keys)))

## 对齐错位的词条：自动生成那一路偶而会把 A 段的英文配给 B 段，
## 表现出来就是「短键配长英文」（"在" -> "Cannot find ... under"），
## 这类条目宁可留中文也不要错英文。build 脚本的 DROP 里剔除，这里守着不许回来。
chk("错位词条「在」已剔除", !("在" %in% keys))
chk("错位词条「下找不到 Orthogroups…」已剔除",
    !any(grepl("^下找不到 Orthogroups", keys)))
chk("没有「单字键配整句英文」的错配",
    !any(nchar(keys) <= 1L & nchar(vals) >= 18L & grepl("[A-Za-z]{4}", vals)))

## ------------------------------------------- 参考基因家族检索（R×N）词表覆盖
## 2026-11-05 新增功能：① 页内的模式切换、参考文件校验、结果页签。
## 这些文案由 renderUI / <li> / DT 表头渲染，是浏览器端可见文本，必须进词典。
## 反过来，METHODS.txt 全文、运行日志、转换报告都用 verbatimTextOutput 渲染成
## <pre>，而引擎 SKIP_TAG 里有 PRE: 1 —— 它们本来就不翻译，词表不必含那些中文行，
## 也不该为了「让扫描脚本报 0」去硬塞一堆用不上的词条（见 _pvtest/i18n_gap.py）。
cat("\n== 参考基因家族检索（R×N）==\n")

fam_keys <- c(
  "分析模式", "全对全同源群（N×N，现有）", "参考基因家族检索（R×N）",
  "参考基因家族蛋白 FASTA（单选）", "附加过滤：最小 identity (%)（0 = 不启用）",
  "附加过滤：最小 query HSP coverage (%)（0 = 不启用）", "判定口径",
  "家族级（strict + family，推荐）", "仅标准 RBH（strict）",
  "家族检索结果", "每基因组汇总", "逐命中证据",
  "拷贝数矩阵（基因组 × 参考蛋白）", "方法学（METHODS.txt）",
  "4. 参考基因家族检索（R×N）怎么用",
  "三级标签（一行 = 一个「基因 × 参考成员」关系）：",
  "正向比对只按 E ≤ 1e-5 收全部显著命中，不按参考蛋白取唯一最佳，因此一个参考成员可对应多个被鉴定基因；反向按候选基因取唯一最佳参考蛋白来判定归属。同一基因允许归入多个参考成员。",
  "参考基因家族检索只在本机引擎（orthologr + DIAMOND2）下可用；当前是远端模式。",
  "请先选择参考基因家族的蛋白 FASTA 文件（单选）",
  "参考家族检索完成后，这里显示 METHODS.txt 全文。",
  "基因组蛋白 FASTA 可以是整个预测蛋白组，不限制序列数与文件大小；耗时主要取决于基因组数。",
  "基因组文件直接给整个基因组的预测蛋白 FASTA 即可（每文件几万到十几万条都正常）：本模式不限制序列数与文件大小，序列数上限只作用于「全对全」模式。"
)
miss <- setdiff(fam_keys, keys)
chk(sprintf("family 模式 UI 词条齐全（抽查 %d 条）", length(fam_keys)),
    length(miss) == 0L,
    if (length(miss)) paste(miss, collapse = " / ") else "全部在词典")
## 2026-11-08 口径：正向全命中 + 反向最佳 + 多对多，报告模板换了几个前缀
fam_tpl <- c("参考家族检索：", "命中基因：", "完成：", "判定口径：",
             "附加过滤：identity", "正向全命中")
chk("family 报告 printf 模板进入 PAT_EN",
    all(vapply(fam_tpl, function(k) grepl(k, dict, fixed = TRUE), logical(1))))
## 校验错误是 paste0 拼出来的整句，由 PAT 正则兜住（源码里只有片段）
chk("参考文件校验的整句错误由 PAT 覆盖",
    grepl("里没有读到任何以", dict, fixed = TRUE) &&
      grepl("里有重复的序列 ID", dict, fixed = TRUE) &&
      grepl("看起来是核酸序列", dict, fixed = TRUE))
## METHODS / 日志 / 报告不翻译的设计依据，别被人误删
fam_src <- read_txt("R/og_module.R")
chk("METHODS / 日志 / 报告用 <pre> 渲染且引擎跳过 PRE",
    grepl("PRE: 1", eng, fixed = TRUE) &&
      grepl('verbatimTextOutput("og_family_methods")', fam_src, fixed = TRUE) &&
      grepl('verbatimTextOutput("og_log")', fam_src, fixed = TRUE) &&
      grepl('verbatimTextOutput("og_report")', fam_src, fixed = TRUE))
## 词典改过就必须升版本号，否则浏览器仍用旧缓存
grab_v <- function(pat) {
  m <- regmatches(ui, regexec(pat, ui))[[1]]
  if (length(m) < 2L) return(NA_integer_)
  as.integer(m[2])
}
v_en <- grab_v('i18n\\.en\\.js\\?v=([0-9]+)')
v_js <- grab_v('i18n\\.js\\?v=([0-9]+)')
chk("i18n 脚本缓存版本号 >= 6",
    !is.na(v_en) && !is.na(v_js) && v_en >= 6L && v_js >= 6L,
    sprintf("v=%s/%s", v_en, v_js))

cat(sprintf("\n== 结果：%d 通过 / %d 失败 ==\n", PASS, FAIL))
if (FAIL > 0L) quit(status = 1)
