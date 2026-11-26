## =============================================================================
##  global.R  --  syri_suite（PanVariome：结构变异 + 泛基因组）全局
##
##  整合自 D:\syri\app（全景分析）与 D:\syri\gene_browser（基因查询+看板+共享）。
##  数据：D:\syri\syri_out 下的 15 个 .out + Bna_ZS11.gff3。
## =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(data.table)
  library(ggplot2)
  library(DT)
  library(bslib)
  library(shinyFiles)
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
## 允许上传较大的 .out 文件（最大 2 GB）
options(shiny.maxRequestSize = 2 * 1024^3)

## 模块加载顺序有依赖：io -> gff -> plot -> util -> query -> upload_index -> gb_plot -> ui_kit -> gb_shared
source("R/syri_io.R",      encoding = "UTF-8")
source("R/syri_gff.R",     encoding = "UTF-8")
source("R/syri_plot.R",    encoding = "UTF-8")
source("R/gb_util.R",      encoding = "UTF-8")
source("R/demo_data.R",    encoding = "UTF-8")   # 示例数据（预建库 + 15 个 .out）的载入
source("R/pg_utils.R",     encoding = "UTF-8")   # 泛基因组：读表 / 分类 / 累积曲线 / 关联统计
source("R/pg_plots.R",     encoding = "UTF-8")   # 泛基因组：组成图 / 曲线 / 热图 / 火山图 / 箱线图
## ① 同源鉴定 → ② 泛基因组数据 的桥：把家族检索 / HMMER 结果整理成
## Orthogroup × 基因组 矩阵（行是家族成员或模型，不伪装成 OrthoFinder 的 OG）。
## 只定义纯函数，不注册 UI；hm_read_results 在运行时才解析，故不必等 hmmer_task.R。
source("R/pg_bridge.R",    encoding = "UTF-8")
## Windows 原生外部工具统一管理（阶段 D）。独立模块，只用 base R，
## 不依赖任何 og_*/pg_* 状态，也不改动现有同源推断 / 泛基因组业务逻辑。
source("R/external_tools.R", encoding = "UTF-8")
## HMMER 基因家族鉴定业务逻辑（阶段 E）。只定义函数，不注册任何 UI、不改 OG 流程；
## 阶段 F 的 ① 页 HMMER 模式会直接调用 hf_run()。
source("R/hmmer_family.R",  encoding = "UTF-8")
## 阶段 F：HMMER 任务层（后台 worker 的提交/轮询/取消/打包）与 ① 页模块。
## 二者都只读 external_tools.R 与 hmmer_family.R，不引用 og_*/pg_* 状态。
source("R/hmmer_task.R",    encoding = "UTF-8")
source("R/hmmer_module.R",  encoding = "UTF-8")
source("R/query.R",        encoding = "UTF-8")
source("R/upload_index.R", encoding = "UTF-8")   # 上传数据的现场索引（与 db 同构）
source("R/gb_plot.R",      encoding = "UTF-8")
source("R/ui_kit.R",       encoding = "UTF-8")   # 卡片/按钮小组件（ui.R 与共享模块共用）
source("R/gb_shared.R",    encoding = "UTF-8")   # 看板 / 基因查询 的共享 UI+服务端
## OrthoFinder 在线计算（⑧ 页）：校验 → 适配 → 客户端 → 页面
## 加载顺序有依赖：validate/adapter 被 task 与 module 共用；module 依赖 ui_kit 的 .card_head
source("R/og_validate.R",  encoding = "UTF-8")
source("R/og_adapter.R",   encoding = "UTF-8")
source("R/og_local.R",     encoding = "UTF-8")   # 本机同源推断（orthologr + DIAMOND2）
source("R/og_family.R",    encoding = "UTF-8")   # 参考家族锚定的 RBH 鉴定（依赖 og_local.R）
source("R/og_task.R",      encoding = "UTF-8")   # 远端 OrthoFinder 客户端（OG_ENGINE=remote 时用）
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
## 示例数据自带的东西（随包分发，与 .out 无关）：
##   db/gene_browser.db（裁剪库）、db/…len_by_file.rds（长度向量）、
##   data/demo/Bna_ZS11.gff3.gz（参考注释，约 12 MB）
GB_DEMO_DIR      <- Sys.getenv("GB_DEMO_DIR", file.path(getwd(), "data", "demo"))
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
## 示例数据：Orthogroups.GeneCount.tsv / og.txt / trait.txt
## 页面上传的表优先；这份只是「载入示例数据」按钮的默认来源。
PG_DATA_DIR <- Sys.getenv("PG_DATA_DIR", file.path(getwd(), "data", "pangenome"))

## 「上传自有数据」的现场索引目录：建在临时目录，绝不碰 db/ 下的正式库。
## 每个样本约 20 s 解析 + 350~400 MB 磁盘（页面里会提前写明）。
GB_UPLOAD_INDEX_DIR <- Sys.getenv("GB_UPLOAD_INDEX_DIR",
                                  file.path(tempdir(), "syri_index"))

GB_UI_FONT <- bslib::font_collection(
  "Segoe UI", "Microsoft YaHei", "PingFang SC", "sans-serif")

## 类型勾选选项与预设定义在 R/gb_util.R（GB_TYPE_CHOICES / GB_ALL_TYPES / GB_STRUCTURAL_TYPES）

## ---- shinyFiles 根目录与默认目录 --------------------------------------------
.syri_roots <- function() {
  v <- tryCatch(shinyFiles::getVolumes()(), error = function(e) NULL)
  if (is.null(v) || !length(v)) v <- c(Computer = "/")
  v <- v[!duplicated(unname(v))]
  wd <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
  if (!wd %in% unname(v)) v <- c(v, stats::setNames(wd, "app 目录"))
  v
}
.syri_default_dir <- function() {
  if (dir.exists(GB_DATA_DIR) && length(syri_find_files(GB_DATA_DIR)) > 0) {
    return(normalizePath(GB_DATA_DIR, winslash = "/"))
  }
  for (d in c(getwd(), dirname(getwd()))) {
    if (length(syri_find_files(d)) > 0) return(normalizePath(d, winslash = "/"))
  }
  normalizePath(GB_DATA_DIR, winslash = "/")
}

gb_db_exists <- function() file.exists(GB_DB_PATH) && file.size(GB_DB_PATH) > 0

## ---- 在线版标记（页脚的访问统计 / 备案号）------------------------------------
## 页面底部的访客地球图、访问计数与蜀ICP备案号，是「已备案域名下的在线站点」才需要的：
## 地球图与数字由服务器上的 /stats/map.js 异步填充，备案号对应已备案的那个域名。
## 离线打包版既没有这个服务（脚本必然 404、地球图空白），也不在备案域名下运行，
## 所以默认关闭；只有部署单元里显式 Environment=GB_ONLINE=1 才显示。
GB_ONLINE <- tolower(Sys.getenv("GB_ONLINE", "0")) %in% c("1", "true", "yes", "on")

## ---- ①页的同源推断引擎 -------------------------------------------------------
##   auto  （默认）：本机装好 orthologr + DIAMOND 就用本机；否则退回远端 OrthoFinder
##   local        ：只允许本机（orthologr），没有就地报错，不发任何网络请求
##   remote       ：只允许远端（原方案），服务器上保持原有行为
## 分发版没有那台服务器，装好 orthologr 后这里自动就是 local。
OG_ENGINE <- tolower(Sys.getenv("OG_ENGINE", "auto"))

## ---- 部署形态检测 -----------------------------------------------------------
## 示例数据自 2026-10-31 起不再依赖 ../syri_out 的 15 个 .out：打包版只带
## 裁剪后的索引库 + 长度向量 + 参考注释（约 280 MB），文件清单存在库的 demo_file 表里。
## ui 在整个进程里只求值一次，所以在这里（global.R 末尾）判定即可。
##   GB_HAS_DB   : 索引库可用      -> 「载入示例数据」按钮可用
##   GB_HAS_OUT  : 目录里有 .out   -> 上传模式的默认目录有内容
##   GB_HAS_SYRI : 任一可用        -> SYRI 侧整体可用
GB_HAS_DB   <- gb_db_exists()
GB_HAS_OUT  <- dir.exists(GB_DATA_DIR) && length(syri_find_files(GB_DATA_DIR)) > 0
GB_HAS_SYRI <- GB_HAS_DB || GB_HAS_OUT
## 没有示例数据时直接进泛基因组页，避免打开就是一句「本机没有找到示例数据」
GB_DEFAULT_TAB <- if (GB_HAS_SYRI) "sv" else "pangenome"
