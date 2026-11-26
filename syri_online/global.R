## =============================================================================
##  global.R  --  syri_online（在线版：已有油菜数据 + 泛基因组分析）
##
##  由 syri_suite 拆分而来。与本地版的差异：
##    · 不含「上传自有数据」模式（无 R/upload_index.R、无 shinyFiles）
##    · 只读唯一的裁剪版索引库（五类 SV + len>=10，约 100 MB）
##    · 「泛基因组分析」里的 ⑧ 在线计算走远程 OrthoFinder 服务
##  两个版本目录互不引用，公共逻辑（pg_* / og_*）改动需同步。
## =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(data.table)
  library(ggplot2)
  library(DT)
  library(bslib)
  library(DBI)
  library(RSQLite)
  library(scales)
  library(ggiraph)
  ## 泛基因组页里的拼图（热图 = 顶部类别条 / 主体 / 右侧柱）用的是 patchwork
  ## 的 `/` 与 `|` 运算符，必须 attach 才会被 ggplot 对象识别
  library(patchwork)
})

options(shiny.useragg = TRUE)
options(datatable.showProgress = FALSE)
## ⑧ 在线计算要上传 FASTA（一个基因家族通常几百 KB ~ 几 MB），256 MB 绰绰有余。
## 本地版的 2 GB 是为了照顾 .out 文件，在线版没有这个入口。
options(shiny.maxRequestSize = 256 * 1024^2)

## 模块加载顺序有依赖：io -> gff -> plot -> util -> query -> gb_plot -> ui_kit -> gb_shared
source("R/syri_io.R",      encoding = "UTF-8")
source("R/syri_gff.R",     encoding = "UTF-8")
source("R/syri_plot.R",    encoding = "UTF-8")
source("R/gb_util.R",      encoding = "UTF-8")
source("R/pg_utils.R",     encoding = "UTF-8")   # 泛基因组：读表 / 分类 / 累积曲线 / 关联统计
source("R/pg_plots.R",     encoding = "UTF-8")   # 泛基因组：组成图 / 曲线 / 热图 / 火山图 / 箱线图
source("R/query.R",        encoding = "UTF-8")
source("R/gb_plot.R",      encoding = "UTF-8")
source("R/ui_kit.R",       encoding = "UTF-8")   # 卡片/按钮小组件（ui.R 与共享模块共用）
source("R/gb_shared.R",    encoding = "UTF-8")   # 看板 / 基因查询 的共享 UI+服务端
## OrthoFinder 在线计算（⑧ 页）：校验 → 适配 → 客户端 → 页面
## 加载顺序有依赖：validate/adapter 被 task 与 module 共用；module 依赖 ui_kit 的 .card_head
source("R/og_validate.R",  encoding = "UTF-8")
source("R/og_adapter.R",   encoding = "UTF-8")
source("R/og_task.R",      encoding = "UTF-8")
source("R/og_module.R",    encoding = "UTF-8")
source("R/pg_module.R",    encoding = "UTF-8")   # 泛基因组分析：UI + 服务端（依赖 ui_kit 的 .card_head）

## ---- 配置（环境变量可覆盖，便于上服务器） ------------------------------------
## GB_DATA_DIR 不存在时要静默（分发版服务器上没有这份 6.6 GB 数据），
## 所以不能把 normalizePath 塞进 Sys.getenv 的默认值里——那会在目录缺失时
## 每次启动都打一行难看的 warning。
GB_DATA_DIR      <- Sys.getenv("GB_DATA_DIR")
if (!nzchar(GB_DATA_DIR)) {
  GB_DATA_DIR    <- normalizePath(file.path(getwd(), "..", "syri_out"), mustWork = FALSE)
}
GB_DB_PATH       <- Sys.getenv("GB_DB_PATH", "db/gene_browser.db")
GB_LEN_RDS       <- paste0(sub("\\.db$", "", GB_DB_PATH), ".len_by_file.rds")  # 长度向量（密度曲线秒开）
GB_HOST          <- Sys.getenv("GB_HOST", "127.0.0.1")
GB_PORT          <- as.integer(Sys.getenv("GB_PORT", "7800"))
GB_DEFAULT_FLANK <- 2000L
GB_MAX_FLANK     <- 100000L
## INS / DEL 真实比例轨道的默认最小长度：50 bp 是 SV 分析的常规下限，
## 低于它的绝大多数是 1–2 bp 的小 indel（全库 99%+），在基因窗口尺度上不足 1 px
GB_INSDEL_LEN_MIN <- 50L
## 画布宽度（pt/px 估算）：用于换算「1 px ≈ N bp」和标注是否放得下
GB_INSDEL_PLOT_PX <- 900
## 基因结构对比最多几行 = 参考行 + 最多 15 个材料 = 16 个基因组
GB_STRUCT_MAX_ROWS <- 16L

## ---- 泛基因组分析（「泛基因组分析」页签）-------------------------------------
## 示例数据：Orthogroups.GeneCount.tsv / trait.txt
## （og.txt 自 2026-10-31 起不再上传，OG 矩阵由 GeneCount 按 trait 的基因组名派生）
## 页面上传的表优先；这份只是「载入示例数据」按钮的默认来源。
PG_DATA_DIR <- Sys.getenv("PG_DATA_DIR", file.path(getwd(), "data", "pangenome"))

GB_UI_FONT <- bslib::font_collection(
  "Segoe UI", "Microsoft YaHei", "PingFang SC", "sans-serif")

## 类型勾选选项与预设定义在 R/gb_util.R（GB_TYPE_CHOICES / GB_ALL_TYPES / GB_STRUCTURAL_TYPES）

gb_db_exists <- function() file.exists(GB_DB_PATH) && file.size(GB_DB_PATH) > 0

## ---- 部署形态检测 -----------------------------------------------------------
## 分发版常常只带泛基因组那三份示例表（36 KB），不带 6.6 GB 的 .out 与
## 3.8 GB 的索引库。ui 在整个进程里只求值一次，所以在这里（global.R 末尾）
## 判定一次即可，供 ui.R 决定默认落在哪个页签。
##   GB_HAS_DB   : 索引库可用      -> 「已有油菜数据」模式有内容
##   GB_HAS_OUT  : 目录里有 .out   -> 「已有油菜数据」的绘图/扫描有默认来源
##   GB_HAS_SYRI : 两者任一可用    -> SYRI 侧整体可用
GB_HAS_DB   <- gb_db_exists()
GB_HAS_OUT  <- dir.exists(GB_DATA_DIR) && length(syri_find_files(GB_DATA_DIR)) > 0
GB_HAS_SYRI <- GB_HAS_DB || GB_HAS_OUT
## 没有 SYRI 数据时直接进泛基因组页，避免打开就是一片「未找到索引库」的警告
GB_DEFAULT_TAB <- if (GB_HAS_SYRI) NULL else "pangenome"

## 说明：原先这里还有个 GB_HAS_AL（启动时探一次 sv_detail 里有没有 SYNAL /
## NOTAL 等比对块行），用来决定「基因结构跨基因组对比」那张卡显示图还是显示
## 「本版画不出来」。2026-10-30 该卡在在线版整张下线，探针随之删除 ——
## 现在页面不再有需要它开关的东西。
