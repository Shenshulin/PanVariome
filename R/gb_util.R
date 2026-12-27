## =============================================================================
##  gb_util.R  --  gene_browser 公共工具
##
##  依赖 syri_io.R（提供 syri_class / .syri_variant_len / .syri_coerce_numeric），
##  所以必须在 syri_io.R 之后 source。
## =============================================================================

## 样本显示名：从文件名去掉参考基因组前缀。
##   zs_HTR001syri.out   -> HTR001
##   zs11_zs4syri.out    -> zs4
##   ZS_ZS9syri.out      -> ZS9
##   sampleA_syri.out    -> sampleA
gb_sample_name <- function(path) {
  b <- basename(path)
  b <- sub("\\.gz$", "", b, ignore.case = TRUE)
  b <- sub("\\.(out|txt|tsv)$", "", b, ignore.case = TRUE)   # 去掉扩展名
  b <- sub("syri$", "", b, ignore.case = TRUE)               # 去掉冗余的 syri 后缀
  b <- sub("[_.[:space:]-]+$", "", b)                        # 清掉末尾分隔符
  b <- sub("^(zs11_|zs_|ZS_)", "", b)                        # 去掉参考前缀
  ifelse(nzchar(b), b, basename(path))
}

## 在目录里找参考 GFF/GTF（若有多个则报错，避免选错参考）
gb_find_gff <- function(data_dir) {
  f <- list.files(data_dir, pattern = "\\.(gff3?|gtf)(\\.gz)?$", full.names = TRUE,
                  ignore.case = TRUE)
  f <- f[!dir.exists(f)]
  if (!length(f)) return(character(0))
  if (length(f) > 1L) stop("Multiple GFF/GTF files in the directory: ", paste(basename(f), collapse = ", "),
                            ". Please specify the reference annotation explicitly.")
  f
}

## 读一个 .out 为建索引用的窄表（一次性，不缓存）：
##   sample / chr / start / end / type / class / len / id
## chr 为 NA 表示「参考基因组上无坐标」（B 侧未比对区），保留但坐标与长度为 NULL。
gb_read_sv <- function(path, sample) {
  dt <- suppressWarnings(data.table::fread(
    path, sep = "\t", header = FALSE,
    select = c(1L, 2L, 3L, 4L, 5L, 9L, 11L),
    col.names = c("ChrA", "StartA", "EndA", "RefSeq", "AltSeq", "ID", "Type"),
    na.strings = c("-", "."),
    showProgress = FALSE, data.table = TRUE))
  .syri_coerce_numeric(dt, c("StartA", "EndA"))
  dt[, Len := .syri_variant_len(Type, StartA, EndA, RefSeq, AltSeq)]
  dt[, c("RefSeq", "AltSeq") := NULL]                 # 长序列不入库
  dt[, Class := syri_class(Type)]
  dt[, .(sample = as.character(sample),
         chr    = as.character(ChrA),
         start  = as.integer(StartA),
         end    = as.integer(EndA),
         type   = as.character(Type),
         class  = as.character(Class),
         len    = as.numeric(Len),
         id     = as.character(ID))]
}

## ---- 分析口径：SNP 是否纳入 -------------------------------------------------
## SNP 是单碱基置换，长度恒为 1 bp，在 .out 里一条一行、动辄上千万行：
##   本库 15 个样本 77,374,742 条记录里 ShV 占 75,796,144 条，其中绝大部分是 SNP。
## 它几乎不参与任何坐标/结构分析（区间查询、共享 SV、基因窗口、外显子投影都不用），
## 却撑出了 9.6 GB 的库文件。所以默认**不纳入分析范围**：
##   · 建索引时不写入 sv / 聚合表 / 共享 SV；
##   · 文件扫描的类型计数也不统计它，只单独留一个 n_snp 数字供核对；
##   · 看板与各图因此统一是「不含 SNP」口径，不会出现两处数字对不上。
## 需要回到旧口径时设环境变量 GB_DROP_SNP=0（仅在核对历史数据时才需要）。
GB_DROP_SNP <- !(tolower(trimws(Sys.getenv("GB_DROP_SNP", "true"))) %in%
                 c("0", "false", "no", "off"))

## ---- 类型勾选的选项与预设（UI 与测试共用） ----------------------------------
## 在线版：索引库按「五类结构变异 + len >= 10 bp」裁剪（scripts/build_online_db.py），
## 库里只有这五类。若侧栏仍列全部 20 类，用户勾 CPG / SNP 只会得到空表，看起来像
## bug（与明细页只剩 SR 是同一类问题），所以把「全部」的口径收窄到本版本实际收录
## 的类型。本地版（全量库）此处仍是 SYRI_TYPE_DISPLAY_ORDER 全 20 类。
GB_KEEP_TYPES       <- c("DUP", "INS", "DEL", "INV", "TRANS")
GB_ALL_TYPES        <- GB_KEEP_TYPES                               # 本版本「全部」= 五类
GB_TYPE_CHOICES     <- stats::setNames(GB_KEEP_TYPES, SYRI_TYPE_LABEL[GB_KEEP_TYPES])
## 「结构变异」预设 = 「除 SNP 外」。本版本收录的五类全部属于结构变异，故与「全部」等价；
## 这也让看板/基因查询的默认视图走预聚合快路径（gb_filter_active 判定为「未过滤」）。
GB_STRUCTURAL_TYPES <- GB_KEEP_TYPES

## ---- 分面图的可读性底线 ------------------------------------------------------
## 「按基因分面」的图在基因数一多时会画成废图。旧算法是「总高度封顶 1600px，
## 再让分面均分」：50 个基因时每个分面只剩 32px，柱子高度不到 1px，y 轴刻度
## 叠成 "0 0 0"，整张图看着像坏了 —— 分面越多压得越扁，这是结构性缺陷。
##
## 改成反过来的算法：先定「每个分面最少多少像素」，乘分面上限得到总高；
## 基因数超过上限就不再往下画（并在图上写明省略了多少），而不是继续压缩。
GB_FACET_MIN_PX    <- 170L   # 每个基因分面的最低可读高度（strip + 刻度 + 柱子）
GB_FACET_MAX_GENES <- 12L    # 一张图最多分面多少个基因
GB_FACET_MAX_PX    <- 2400L  # 单张图像素高度硬上限（防极端数据把画布撑爆）
GB_MATRIX_ROW_PX   <- 16L    # 存在/缺失矩阵每行 SV 的高度
GB_MATRIX_MAX_ROWS <- 120L   # 矩阵图最多画多少行 SV（超出按基因预算截断）

## 基因 × 基因组热图（一行一个基因，一格一个计数）。它不受「每张图 12 个基因」
## 的限制：热图本来就是为「一屏看很多行」设计的，一格 24px 就能看清数字，
## 所以行数上限放到 60、列上限 40 —— 再多就靠滚动/分批查询，而不是把格子压成线。
GB_HEAT_ROW_PX     <- 24L    # 每行基因的高度
GB_HEAT_MAX_GENES  <- 60L    # 热图最多画多少行（基因）
GB_HEAT_MAX_SAMPLES <- 40L   # 热图最多画多少列（基因组）
## 热图高度：行数 × 每行像素 + 标题/横轴开销，与分面图共用同一套上下限。
gb_heat_height <- function(n) gb_facet_height(n, per = GB_HEAT_ROW_PX,
                                              pad = 120L, min_px = 240L)

## 分面图高度：n 个分面各 per 像素 + 轴/标题开销 pad，夹在 [min_px, 上限] 之间。
gb_facet_height <- function(n, per = GB_FACET_MIN_PX, pad = 90L, min_px = 320L) {
  n <- suppressWarnings(as.integer(n))
  if (!length(n) || is.na(n) || n < 1L) n <- 1L
  per <- as.integer(per); pad <- as.integer(pad); min_px <- as.integer(min_px)
  as.integer(min(GB_FACET_MAX_PX, max(min_px, n * per + pad)))
}

## 挑要分面的基因：保持传入顺序（= 用户输入顺序），不重排，避免"图里少了几个
## 但不知道少的是哪几个"。
##   sizes     : 每个基因的规模（矩阵图传 SV 簇数；其它图不用传，按 1 计）
##   max_total : 总规模预算（矩阵图用行数上限）；NULL = 不限
## 返回 list(genes, n_all, n_show, dropped, budget_hit)
gb_facet_pick <- function(genes, max_genes = GB_FACET_MAX_GENES,
                          sizes = NULL, max_total = NULL) {
  g <- as.character(genes)
  g <- unique(g[nzchar(g)])
  n_all <- length(g)
  if (!n_all) {
    return(list(genes = character(0), n_all = 0L, n_show = 0L,
                dropped = 0L, budget_hit = FALSE))
  }
  keep <- min(n_all, max(1L, as.integer(max_genes)))
  budget_hit <- FALSE
  if (!is.null(max_total) && length(sizes) == n_all) {
    cum <- cumsum(as.numeric(sizes))[seq_len(keep)]
    over <- which(cum > as.numeric(max_total))
    if (length(over)) {
      keep <- max(1L, min(keep, over[[1L]] - 1L))
      budget_hit <- TRUE
    }
  }
  list(genes = g[seq_len(keep)], n_all = n_all, n_show = keep,
       dropped = n_all - keep, budget_hit = budget_hit)
}

## 逐基因视图（区域分布 / 各样本计数 / INS-DEL 轨道）的下拉选项：
##   只列「窗口里确实有 SV」的基因 —— 一个基因在这个查询里一条 SV 都没命中时，
##   把它列进下拉，用户选过去只会看到三张空图，看着像坏了。
##   found     : 本次查询在注释里查到的基因，按用户提交顺序
##   hit_genes : 命中表里的基因（= 当前过滤条件下真有 SV 的）
## 顺序沿用 found 的顺序（与热图行序、明细表一致）；命中里出现、但 found 里没有的
## 基因（理论上不该有，防御性处理）按名字排在最后，宁可多列也不要悄悄丢。
gb_focus_genes <- function(found, hit_genes) {
  f <- unique(as.character(found)); f <- f[!is.na(f) & nzchar(f)]
  h <- unique(as.character(hit_genes)); h <- h[!is.na(h) & nzchar(h)]
  if (!length(h)) return(character(0))
  c(f[f %in% h], sort(setdiff(h, f)))
}
