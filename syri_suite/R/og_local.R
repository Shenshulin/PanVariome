## =============================================================================
##  og_local.R  --  本机同源推断（orthologr + DIAMOND2），替代远端 OrthoFinder
##
##  背景：①页原本把 FASTA 传到服务器跑 OrthoFinder，再下载结果。本地分发版没有
##  那台服务器，也不该依赖网络，所以改成在本机算：
##
##      orthologr::orthologs(ortho_detection = "DIAMOND_RBH")
##        —— 逐物种对做双向最佳命中（RBH），返回直系同源基因对
##      基因对 → 连通分量 → 同源群（OG）
##      写出与 OrthoFinder 同构的 Results_*/ 目录 → og_adapter.R 原样接管
##
##  ---- 为什么还要「写出 OrthoFinder 同构目录」而不是直接给三张表 ----
##  转换、交叉校验、未分配基因清单、报告这些逻辑已经写在 og_adapter.R 里，
##  下游 ③–⑧ 页也只认 GeneCount。这里只负责**产出与 OrthoFinder 同形的结果目录**，
##  于是两条路径（远端 OrthoFinder / 本机 orthologr）共用同一段转换代码，
##  不会出现「本地算的和服务器算的走两套统计」。
##
##  ---- 必须说清楚的差异（页面上也照实写）----
##    · OrthoFinder 用 MCL 对全对全相似度图做聚类；orthologr 0.4.x 是**成对 RBH**，
##      这里再用连通分量合并成组。两者对同一份输入不会给出完全相同的分组：
##      RBH 偏保守（只保留互为最佳命中），得到的组通常更小、更碎。
##    · 组内出现「同一物种多个基因」是正常的（它们各自与对方物种互为最佳命中）。
##    · 没有任何 RBH 命中的基因进 Orthogroups_UnassignedGenes.tsv，不会被静默丢掉。
##
##  ---- 依赖 ----
##    R 包 orthologr（GitHub: drostlab/orthologr）+ DIAMOND2 可执行文件。
##    DIAMOND 可由 orthologr::diamond_install() 自动下载到用户缓存目录，不需要管理员权限。
##    （orthologr 也支持 BLAST+ 的 RBH，但慢一个量级，这里默认 DIAMOND2。）
## =============================================================================

if (!exists("%||%", mode = "function")) {
  `%||%` <- function(a, b) if (is.null(a)) b else a
}

.og_local_env <- new.env(parent = emptyenv())
.og_local_env$diamond <- NULL      # list(exe, dir, version)
.og_local_env$checked <- FALSE

## ---- DIAMOND 定位 ------------------------------------------------------------

.og_diamond_exe_name <- function() {
  if (.Platform$OS.type == "windows") "diamond.exe" else "diamond"
}

#' 找 DIAMOND 可执行文件：先 PATH，再 orthologr 的用户缓存目录
#' @return list(exe, dir, version) 或 NULL
.og_diamond_find <- function(refresh = FALSE) {
  if (!refresh && !is.null(.og_local_env$diamond)) return(.og_local_env$diamond)

  cand <- character(0)
  on_path <- Sys.which("diamond")
  if (nzchar(on_path)) cand <- c(cand, unname(on_path))
  ## orthologr 的缓存位置（diamond_install 下到这里）
  cache <- tryCatch(
    file.path(tools::R_user_dir("orthologr", which = "cache"), "diamond",
              .og_diamond_exe_name()),
    error = function(e) "")
  if (nzchar(cache)) cand <- c(cand, cache)
  ## 项目内自带（随包分发时可放 bin/diamond.exe）
  cand <- c(cand, file.path(getwd(), "bin", .og_diamond_exe_name()))
  ## worker 会 setwd 到任务专属目录，getwd()/bin 会失效；用 worker 设下来的
  ## OG_APP_DIR 再补一条绝对路径候选，保证 TBtools 分发时自带 diamond 仍可找到。
  app <- Sys.getenv("OG_APP_DIR", unset = "")
  if (nzchar(app)) cand <- c(cand, file.path(app, "bin", .og_diamond_exe_name()))

  cand <- cand[nzchar(cand) & file.exists(cand)]
  if (!length(cand)) {
    .og_local_env$diamond <- NULL
    return(NULL)
  }
  exe <- normalizePath(cand[1], winslash = "/", mustWork = FALSE)
  ver <- tryCatch({
    out <- suppressWarnings(system2(exe, "version", stdout = TRUE, stderr = TRUE))
    m <- regmatches(out, regexpr("[0-9]+\\.[0-9]+\\.[0-9]+", out))
    if (length(m)) m[1] else "unknown"
  }, error = function(e) "unknown")
  .og_local_env$diamond <- list(exe = exe, dir = dirname(exe), version = ver)
  .og_local_env$diamond
}

#' 估算可执行文件能否跑起来（有的机器只下载不解压/被杀软隔离）
.og_diamond_runs <- function(d) {
  if (is.null(d)) return(FALSE)
  out <- tryCatch(suppressWarnings(system2(d$exe, "version", stdout = TRUE, stderr = TRUE)),
                  error = function(e) NULL)
  !is.null(out) && any(grepl("diamond", out, ignore.case = TRUE))
}

#' 本机引擎是否可用
#'
#' @param refresh 重新检测（用户点「重新检测」时用）
#' @return list(ok, orthologr, orthologr_ok, diamond_ok, diamond, diamond_path,
#'              method_default, error)
og_local_status <- function(refresh = FALSE) {
  has_pkg <- requireNamespace("orthologr", quietly = TRUE)
  pkg_ver <- if (has_pkg) tryCatch(as.character(utils::packageVersion("orthologr")),
                                   error = function(e) "?") else ""
  d <- .og_diamond_find(refresh = refresh)
  d_ok <- .og_diamond_runs(d)
  if (refresh) .og_local_env$checked <- TRUE

  err <- character(0)
  if (!has_pkg) {
    err <- c(err, paste0("没有安装 orthologr 包（运行 Rscript scripts/install_orthologr.R 安装）"))
  }
  if (!d_ok) {
    err <- c(err, "没有可用的 DIAMOND2（点「下载 DIAMOND」自动安装，约 40 MB）")
  }

  list(
    ok = has_pkg && d_ok,
    orthologr = pkg_ver,
    orthologr_ok = has_pkg,
    diamond_ok = d_ok,
    diamond = d,
    diamond_path = if (is.null(d)) "" else d$exe,
    diamond_version = if (is.null(d)) "" else d$version,
    method_default = "DIAMOND_RBH",
    error = paste(err, collapse = "；")
  )
}

#' 下载 DIAMOND 到用户缓存（orthologr 自带实现，无需管理员权限）
og_local_install_diamond <- function(force = FALSE) {
  if (!requireNamespace("orthologr", quietly = TRUE)) {
    return(list(ok = FALSE, error = "需要先安装 orthologr 包"))
  }
  r <- tryCatch(
    orthologr::diamond_install(force = force, quiet = TRUE),
    error = function(e) e)
  if (inherits(r, "error")) {
    return(list(ok = FALSE, error = paste0("下载失败：", conditionMessage(r))))
  }
  d <- .og_diamond_find(refresh = TRUE)
  if (!.og_diamond_runs(d)) {
    return(list(ok = FALSE, error = "下载完成但无法执行（可能被杀毒软件拦截）"))
  }
  list(ok = TRUE, path = d$exe, version = d$version)
}

## ---- FASTA 基因 ID -----------------------------------------------------------

#' 只取 FASTA 的 header 里的基因 ID（第一个空白之前的部分）
#' @return 字符向量，保持文件顺序
og_fasta_ids <- function(path) {
  if (!file.exists(path)) return(character(0))
  con <- file(path, open = "r")
  on.exit(close(con), add = TRUE)
  ids <- character(0)
  repeat {
    ln <- readLines(con, n = 20000L, warn = FALSE)
    if (!length(ln)) break
    h <- ln[startsWith(ln, ">")]
    if (length(h)) {
      h <- sub("^>\\s*", "", h)
      ids <- c(ids, sub("\\s.*$", "", h))
    }
  }
  ids[nzchar(ids)]
}

## ---- 物种对的展开 -----------------------------------------------------------

.og_pair_index <- function(n) {
  if (n < 2L) return(data.frame(i = integer(0), j = integer(0)))
  out <- utils::combn(n, 2L)
  data.frame(i = out[1, ], j = out[2, ])
}

## ---- RBH：逐物种对调用 orthologr --------------------------------------------

#' 逐对跑 RBH，返回基因对
#'
#' @param paths    各物种 FASTA
#' @param species  物种名（与 paths 等长）
#' @param threads  comp_cores（每个 DIAMOND 进程的线程数）
#' @param eval     E-value 阈值
#' @param method   "DIAMOND_RBH"（默认）或 "RBH"（BLAST+，慢）
#' @param log      可选，function(text) 写日志
#' @param progress 可选，function(done, total, phase, message)
#' @param cancel   可选，function() 返回 TRUE 则尽快停止
#'
#' @return list(ok, pairs(data.frame q_sp, q_id, s_sp, s_id), n_pair_pairs,
#'               errors(字符向量), cancelled)
og_local_rbh <- function(paths, species, threads = 2L, eval = "1E-5",
                         method = "DIAMOND_RBH", log = NULL, progress = NULL,
                         cancel = NULL) {
  stopifnot(length(paths) == length(species))
  n <- length(species)
  if (n < 2L) return(list(ok = FALSE, error = "至少需要 2 个物种"))

  idx <- .og_pair_index(n)
  total <- nrow(idx)
  acc <- vector("list", total)
  errs <- character(0)
  say <- function(...) if (is.function(log)) log(paste0(...))

  d <- .og_diamond_find()
  path_arg <- if (identical(method, "DIAMOND_RBH") && !is.null(d)) d$dir else NULL

  for (k in seq_len(total)) {
    if (is.function(cancel) && isTRUE(cancel())) {
      return(list(ok = FALSE, cancelled = TRUE, error = "已取消",
                  pairs = NULL, n_done = k - 1L))
    }
    i <- idx$i[k]; j <- idx$j[k]
    if (is.function(progress)) {
      progress((k - 1L) / total, total,
               sprintf("%s × %s", species[i], species[j]),
               sprintf("第 %d/%d 对", k, total))
    }
    say(sprintf("[%d/%d] %s × %s", k, total, species[i], species[j]))

    tb <- tryCatch(
      orthologr::orthologs(
        query_file      = paths[i],
        subject_files   = paths[j],
        seq_type        = "protein",
        ortho_detection = method,
        eval            = eval,
        path            = path_arg,
        comp_cores      = as.integer(threads),
        quiet           = TRUE,
        clean_folders   = TRUE
      ),
      error = function(e) e)

    if (inherits(tb, "error")) {
      msg <- conditionMessage(tb)
      ## key 用「A × B」而不是 species[i]：同一 query 物种要和多个 subject 比，
      ## 用物种名当 key 会互相覆盖，失败对数被少算，全失败判定就失效了。
      errs <- c(errs, stats::setNames(msg, sprintf("%s × %s", species[i], species[j])))
      say(paste0("  失败：", msg))
      next
    }
    if (is.null(tb) || !length(tb) || !ncol(tb) || !nrow(tb)) {
      say("  0 个基因对")
      next
    }
    ## 前两列就是 query_id / subject_id（其余列是序列、evalue 等）
    acc[[k]] <- data.frame(
      q_sp = species[i], q_id = as.character(tb[[1]]),
      s_sp = species[j], s_id = as.character(tb[[2]]),
      stringsAsFactors = FALSE)
    say(sprintf("  %d 个基因对", nrow(acc[[k]])))
  }

  if (is.function(progress)) progress(1, total, "基因对汇总", "汇总")

  ## 所有对都失败时必须报错退出：否则会「成功」产出一份 0 个同源群的结果，
  ## 用户拿到一张空表还以为计算没问题（DIAMOND 写不了临时目录时就是这样）。
  ## 注意要和「所有对都成功但确实没有同源」区分开：后者 errs 为空，属正常结果。
  ## acc 是长度 total 的 list（没成功的槽位是 NULL），所以数「非 NULL 的槽」，
  ## 不能用 length(acc)。
  n_ok <- sum(!vapply(acc, is.null, logical(1)))
  if (n_ok == 0L && length(errs) >= total) {
    return(list(ok = FALSE, pairs = NULL, n_species_pairs = total,
                n_pairs = 0L, errors = errs, cancelled = FALSE,
                error = paste0("全部 ", total, " 对物种比对都失败了：", errs[[1L]])))
  }

  acc <- acc[!vapply(acc, is.null, logical(1))]
  pairs <- if (length(acc)) do.call(rbind, acc) else
    data.frame(q_sp = character(0), q_id = character(0),
               s_sp = character(0), s_id = character(0))
  ## 同一对物种只跑了一次（i<j），但组内仍需去重（同一基因可能被重复报）
  pairs <- unique(pairs)
  list(ok = TRUE, pairs = pairs, n_species_pairs = total,
       n_pairs = nrow(pairs), errors = errs, cancelled = FALSE)
}

## ---- 基因对 → 同源群（连通分量）--------------------------------------------

#' 用并查集把基因对合并成同源群
#'
#' 为什么是连通分量：RBH 的边表示「互为最佳命中」，同一组分内的基因通过任意
#' 路径相连，就构成一个同源群。这比 MCL 保守（只认最佳命中），组通常更小更碎。
#'
#' @param nodes 全部基因（命名向量：名字是 "物种|基因"，值是物种名）
#' @param pairs og_local_rbh() 的 pairs
#' @return list(clusters = list(character 向量，每个成员是 "物种|基因"),
#'               unassigned = character 向量（没有任何边的基因）)
og_pairs_cluster <- function(nodes, pairs) {
  key <- names(nodes)
  if (!length(key)) return(list(clusters = list(), unassigned = character(0)))

  ids <- seq_along(key)
  names(ids) <- key
  lab <- ids

  if (nrow(pairs)) {
    e1 <- unname(ids[paste0(pairs$q_sp, "|", pairs$q_id)])
    e2 <- unname(ids[paste0(pairs$s_sp, "|", pairs$s_id)])
    ok <- !is.na(e1) & !is.na(e2)
    e1 <- e1[ok]; e2 <- e2[ok]

    ## 一条边都对不上（节点 key 与基因对写法不一致）时不要进循环：
    ## 空向量进 data.table 会让 min() 吐 "no non-missing arguments" 警告，
    ## 而且结果会变成「全部未分配」这种难以排查的静默退化。
    if (length(e1) && length(e2)) {
      ## 迭代取最小标号，直到不再变化（RBH 图直径小，几轮就收敛）
      repeat {
        mn <- pmin(lab[e1], lab[e2])
        dt <- data.table::data.table(a = c(e1, e2), m = c(mn, mn))
        dt <- dt[, list(m = min(m)), by = "a"]
        chg <- dt$m < lab[dt$a]
        if (!any(chg)) break
        lab[dt$a[chg]] <- dt$m[chg]
      }
    }
  }

  ## 组 = 相同标号
  grp <- split(key, lab)
  sizes <- lengths(grp)
  ## 单点（没有任何 RBH 边）算未分配
  clusters <- grp[sizes >= 2L]
  unassigned <- unlist(grp[sizes < 2L], use.names = FALSE)

  ## 组内排序：先按物种（保持输入顺序），再按基因名，输出稳定
  sp_rank <- seq_along(unique(unname(nodes)))
  names(sp_rank) <- unique(unname(nodes))
  clusters <- lapply(clusters, function(v) {
    sp <- sub("\\|.*$", "", v)
    g <- sub("^[^|]*\\|", "", v)
    v[order(sp_rank[sp], g)]
  })
  ## 组间排序：成员多的在前；同大小按首个基因名
  ord <- order(-lengths(clusters), vapply(clusters, function(v) v[1], ""))
  clusters <- clusters[ord]

  list(clusters = unname(clusters), unassigned = unassigned)
}

## ---- 写出 OrthoFinder 同构目录 ----------------------------------------------

#' 把同源群写成 Orthogroups/*.tsv（OrthoFinder 的目录结构）
#'
#' @param clusters og_pairs_cluster() 的 clusters（元素形如 "物种|基因"）
#' @param unassigned 同上
#' @param species 物种顺序（决定列顺序）
#' @param dir 结果根目录，函数会建 dir/Orthogroups/
og_write_orthofinder <- function(clusters, unassigned, species, dir) {
  od <- file.path(dir, "Orthogroups")
  dir.create(od, recursive = TRUE, showWarnings = FALSE)

  n <- length(clusters)
  og_id <- sprintf("OG%07d", seq_len(n) - 1L)

  cells <- lapply(seq_along(species), function(s) {
    sp <- species[s]
    vapply(clusters, function(mem) {
      g <- sub("^[^|]*\\|", "", mem[startsWith(mem, paste0(sp, "|"))])
      if (length(g)) paste(g, collapse = ", ") else ""
    }, character(1))
  })
  tbl <- data.frame(Orthogroup = og_id, check.names = FALSE,
                    stringsAsFactors = FALSE)
  for (s in seq_along(species)) tbl[[species[s]]] <- cells[[s]]

  utils::write.table(tbl, file.path(od, "Orthogroups.tsv"), sep = "\t",
                     quote = FALSE, row.names = FALSE, na = "")

  ## 一个同源群都没有时 cells 是 character(0)，ifelse() 会退化成 logical(0)，
  ## 再进 strsplit 会报 "non-character argument"——所以这里单独走空矩阵分支。
  ## n == 1 也必须显式 matrix()：vapply(FUN.VALUE = integer(1)) 只会返回**向量**，
  ## cnt[, s] 立刻报 "incorrect number of dimensions"，把「只连出 1 个同源群」
  ## 这种正常结果变成整个任务失败（2026-11-07 用 2 个物种的小蛋白组复现）。
  cnt <- if (n == 0L) {
    matrix(integer(0), nrow = 0L, ncol = length(species))
  } else {
    matrix(
      as.integer(unlist(lapply(seq_along(species), function(s) {
        v <- cells[[s]]
        as.integer(ifelse(v == "", 0L,
                          lengths(strsplit(v, ", ", fixed = TRUE))))
      }), use.names = FALSE)),
      nrow = n, ncol = length(species))
  }
  cnt[is.na(cnt)] <- 0L
  gc <- data.frame(Orthogroup = og_id, check.names = FALSE, stringsAsFactors = FALSE)
  for (s in seq_along(species)) gc[[species[s]]] <- cnt[, s]
  gc$Total <- rowSums(cnt)
  utils::write.table(gc, file.path(od, "Orthogroups.GeneCount.tsv"), sep = "\t",
                     quote = FALSE, row.names = FALSE)

  ## 未分配：每个基因一行，第一列写基因名（OrthoFinder 也是逐基因一行）
  if (length(unassigned)) {
    u_sp <- sub("\\|.*$", "", unassigned)
    u_id <- sub("^[^|]*\\|", "", unassigned)
    u_sp <- factor(u_sp, levels = species)
    ut <- data.frame(Orthogroup = u_id, check.names = FALSE, stringsAsFactors = FALSE)
    for (sp in species) {
      hit <- u_id[!is.na(u_sp) & as.character(u_sp) == sp]
      ut[[sp]] <- c(hit, rep("", max(0, nrow(ut) - length(hit))))[seq_len(nrow(ut))]
    }
    utils::write.table(ut, file.path(od, "Orthogroups_UnassignedGenes.tsv"),
                       sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  } else {
    ut <- data.frame(Orthogroup = character(0), check.names = FALSE)
    for (sp in species) ut[[sp]] <- character(0)
    utils::write.table(ut, file.path(od, "Orthogroups_UnassignedGenes.tsv"),
                       sep = "\t", quote = FALSE, row.names = FALSE)
  }

  ## 让 og_find_results_dir() 认得出来：它找的是 <dir>/Orthogroups/Orthogroups.tsv
  ## 再补一份「结果目录特征文件」，说明这份结果来自本机 orthologr
  writeLines(c(
    "# Produced by syri_suite local engine (orthologr DIAMOND2 RBH)",
    sprintf("# species: %s", paste(species, collapse = ", ")),
    sprintf("# clusters: %d", n)
  ), file.path(dir, "LOCAL_ENGINE.txt"))

  list(ok = TRUE, dir = od,
       gene_count = file.path(od, "Orthogroups.GeneCount.tsv"),
       orthogroups = file.path(od, "Orthogroups.tsv"))
}

## ---- 一站式 -----------------------------------------------------------------

#' 本机算一遍：RBH → 聚类 → 写结果目录
#'
#' @return list(ok, results_dir, report, error)
og_local_compute <- function(paths, species, out_dir, threads = 2L,
                             eval = "1E-5", method = "DIAMOND_RBH",
                             log = NULL, progress = NULL, cancel = NULL) {
  st <- og_local_status()
  if (!isTRUE(st$ok)) return(list(ok = FALSE, error = st$error))

  say <- function(...) if (is.function(log)) log(paste0(...))

  ## 1) 基因清单（组成员从 FASTA 来，不依赖比对结果）
  if (is.function(progress)) progress(0.02, 1, "读取序列", "统计基因数")
  ids <- lapply(paths, og_fasta_ids)
  names(ids) <- species
  n_gene <- vapply(ids, length, integer(1))
  if (any(n_gene == 0L)) {
    return(list(ok = FALSE, error = paste0(
      "这些文件里没有读到任何序列：", paste(species[n_gene == 0L], collapse = ", "))))
  }
  nodes <- stats::setNames(rep(species, n_gene),
                           unlist(Map(function(sp, v) paste0(sp, "|", v),
                                      species, ids), use.names = FALSE))
  say(sprintf("基因数：%s", paste(sprintf("%s %d", species, n_gene), collapse = ", ")))

  ## 2) RBH
  rb <- og_local_rbh(paths, species, threads = threads, eval = eval,
                     method = method, log = log,
                     progress = function(f, tot, phase, msg) {
                       if (is.function(progress)) progress(0.05 + 0.75 * f, 1, phase, msg)
                     }, cancel = cancel)
  if (!isTRUE(rb$ok)) return(list(ok = FALSE, error = rb$error,
                                  cancelled = isTRUE(rb$cancelled)))

  ## 部分物种对比对失败时继续算，但必须说清楚「这份结果只用了成功的那些对」
  if (length(rb$errors))
    say(sprintf("注意：%d/%d 对物种比对失败，结果只包含成功的部分",
                length(rb$errors), rb$n_species_pairs))

  ## 3) 聚类
  if (is.function(progress)) progress(0.85, 1, "合并同源群", "连通分量")
  cl <- og_pairs_cluster(nodes, rb$pairs)
  say(sprintf("同源群：%d 个；未分配基因：%d 个", length(cl$clusters), length(cl$unassigned)))

  ## 4) 写出
  if (is.function(progress)) progress(0.92, 1, "写出结果", "Orthogroups/*.tsv")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  wr <- og_write_orthofinder(cl$clusters, cl$unassigned, species, out_dir)

  n_assigned <- sum(lengths(cl$clusters))
  report <- list(
    engine = "orthologr",
    engine_version = st$orthologr,
    diamond_version = st$diamond_version,
    method = method,
    eval = eval,
    n_species = length(species),
    species = species,
    n_species_pairs = rb$n_species_pairs,
    n_gene = stats::setNames(n_gene, species),
    n_gene_total = sum(n_gene),
    n_pairs = rb$n_pairs,
    n_og = length(cl$clusters),
    n_assigned = n_assigned,
    n_unassigned = length(cl$unassigned),
    pair_errors = rb$errors
  )
  if (is.function(progress)) progress(1, 1, "完成", "")
  list(ok = TRUE, results_dir = out_dir, report = report)
}

## ---- 后台进程（Shiny 用）----------------------------------------------------
## DIAMOND 是分钟级起步的计算，不能跑在 Shiny 的事件循环里（界面会整个僵住）。
## 这里起一个独立 Rscript 进程，主进程只读 job_dir 下的 status.json。

#' 子进程要用的 R_LIBS 值
#'
#' 主进程的库路径未必等于 R 的默认值：run_app.R 在 LOCALAPPDATA 缺失时
#' （例如从 Git Bash 启动，环境里没有这个变量）会用 USERPROFILE 兜底，
#' 把用户库补进 .libPaths()。worker 是裸 Rscript 起的，没有这层兜底，
#' 缺了 R_LIBS 就会退化成"只剩系统库"，jsonlite 之类用户库包直接看不见，
#' 表现为读 task.json 失败。所以把主进程实际在用的库原样传下去。
og_libs_env <- function() paste(.libPaths(), collapse = .Platform$path.sep)

#' 为后台任务挑一个 DIAMOND 真能写入 `.dmnd` 的临时根
#'
#' orthologr 把中间文件固定写进 file.path(tempdir(), "_blast_db")，DIAMOND
#' 会在里面创建 `.dmnd` 二进制数据库。部分 Windows 机器的安全策略/杀软禁止
#' 在 %LOCALAPPDATA%\\Temp 下创建这类文件：R 用 write.fasta 写 `.fasta` 正常，
#' DIAMOND 写 `.dmnd` 却报
#'   "Error opening file ...dmnd. Permission denied"
#' （2026-11-06 实机：C 盘 Temp 下任何新目录都失败，D 盘目录全部成功，
#'  换输出文件名、换线程数都不影响；文件只有 36 MB，也不是磁盘空间问题）。
#' tempdir() 是 R 启动时按 TMPDIR → TMP → TEMP 定下来的，改不了当前会话，
#' 所以必须在启动 worker 之前把这三个变量指到可用目录。
#'
#' 判定标准不是「目录可写」——出问题的 C 盘 Temp 用 file.access(dir, 2) 也
#' 返回 0（可写）——而是真的用 DIAMOND 建一个 2 条序列的迷你库，看 `.dmnd`
#' 能不能落盘。候选顺序：OG_WORK_ROOT 覆盖 → app_dir/.og_work →
#' USERPROFILE/.PanVariome/og_work → job_dir/tmp（最后兜底）。
.og_tmp_root <- function(app_dir, job_dir) {
  tag <- basename(job_dir)
  mk <- function(root) file.path(root, "tmp", tag)
  cands <- character(0)
  override <- Sys.getenv("OG_WORK_ROOT", unset = "")
  if (nzchar(override)) cands <- c(cands, mk(override))
  cands <- c(cands,
             mk(file.path(app_dir, ".og_work")),
             mk(file.path(Sys.getenv("USERPROFILE", unset = tempdir()),
                          ".PanVariome", "og_work")),
             file.path(job_dir, "tmp"))
  cands <- unique(cands[nzchar(cands)])

  exe <- tryCatch(.og_diamond_find()$exe, error = function(e) NULL)
  for (cand in cands) {
    dir.create(cand, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(cand)) next
    root <- normalizePath(cand, winslash = "/", mustWork = FALSE)
    if (is.null(exe)) return(root)     ## 没有 DIAMOND 时退化为「能建目录即可」
    fa  <- file.path(root, "probe.faa")
    pre <- file.path(root, "probe")
    dm  <- paste0(pre, ".dmnd")
    unlink(c(fa, dm))
    writeLines(c(">p1", "MKVLAAGIVGLNLGGPETLEDVRP",
                 ">p2", "ACDEFGHIKLMNPQRSTVWY"), con = fa, useBytes = TRUE)
    tryCatch(suppressWarnings(system2(
      exe,
      c("makedb", "--in", shQuote(fa), "--db", shQuote(pre),
        "--threads", "1", "--quiet"),
      stdout = TRUE, stderr = TRUE)),
      error = function(e) NULL, warning = function(w) NULL)
    ok <- file.exists(dm) && isTRUE(file.info(dm)$size > 0)
    unlink(c(fa, dm))
    if (isTRUE(ok)) return(root)
  }
  ## 全部候选都失败：仍返回一个能建目录的，让 worker 落盘明确报错而不是卡死
  file.path(job_dir, "tmp")
}

#' 起一个本机计算任务
#'
#' @param paths/species 输入
#' @param job_dir 任务目录（会在其中建 Results_local/ 与 converted/）
#' @param app_dir 应用根目录（后台进程要 source 这里的 R/og_local.R）
#' @return list(ok, job_dir, pid, error)
#' @param mode  "all_vs_all"（现有 N×N 同源群）或 "family"（参考家族检索，见 R/og_family.R）
#' @param ref_path  family 模式下的参考蛋白 multi-FASTA
#' @param params    family 模式的额外参数（min_identity / min_qcov / rbh_mode / max_targets / sensitivity）
og_local_submit <- function(paths, species, job_dir, app_dir = getwd(),
                            threads = 2L, eval = "1E-5",
                            method = "DIAMOND_RBH",
                            mode = "all_vs_all", ref_path = NULL,
                            params = list()) {
  st <- og_local_status()
  if (!isTRUE(st$ok)) return(list(ok = FALSE, error = st$error))

  if (!mode %in% c("all_vs_all", "family"))
    return(list(ok = FALSE, error = paste0("未知的计算模式：", mode)))
  if (identical(mode, "family") && (is.null(ref_path) || !nzchar(ref_path)))
    return(list(ok = FALSE, error = "参考家族检索需要先选一个参考蛋白文件"))

  dir.create(job_dir, recursive = TRUE, showWarnings = FALSE)
  unlink(file.path(job_dir, c("status.json", "report.json", "cancel")))

  out_name <- if (identical(mode, "family")) "Results_family" else "Results_local"
  task <- list(app_dir = normalizePath(app_dir, winslash = "/", mustWork = FALSE),
               paths = as.list(normalizePath(paths, winslash = "/", mustWork = FALSE)),
               species = as.list(species),
               out_dir = normalizePath(file.path(job_dir, out_name),
                                       winslash = "/", mustWork = FALSE),
               threads = as.integer(threads), eval = as.character(eval),
               method = method,
               mode = mode,
               ref_path = if (is.null(ref_path)) "" else
                 normalizePath(ref_path, winslash = "/", mustWork = FALSE),
               params = params)
  jsonlite::write_json(task, file.path(job_dir, "task.json"),
                       auto_unbox = TRUE, pretty = TRUE)
  ## 主进程先写一个状态，避免轮询时读到空
  jsonlite::write_json(
    list(state = "queued", phase = "排队", progress = 0, message = "",
         updated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S")),
    file.path(job_dir, "status.json"), auto_unbox = TRUE)

  rscript <- file.path(R.home("bin"),
                       if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  worker <- file.path(app_dir, "scripts", "og_local_worker.R")
  if (!file.exists(worker)) return(list(ok = FALSE, error = paste0("找不到 ", worker)))

  logf <- file.path(job_dir, "worker.log")
  ## 标准输出/错误直接落文件，失败时把最后几行贴给用户
  args <- c(shQuote(worker), shQuote(job_dir))

  ## 给这个任务一个专属、且 DIAMOND 真能写 .dmnd 的临时目录再启动。
  ## orthologr 内部固定把中间文件写进 file.path(tempdir(), "_blast_db")；
  ## tempdir() 是 R 启动时按 TMPDIR → TMP → TEMP 定下来的，改不了当前会话，
  ## 但子进程会继承环境变量，所以在这里改、起完进程再改回去。
  ## 不能直接用 job_dir/tmp：job_dir 在系统 %TEMP% 下，而部分 Windows 机器的
  ## 安全策略/杀软禁止 DIAMOND 在 %TEMP% 下创建 .dmnd（见 .og_tmp_root）。
  tmp_root <- .og_tmp_root(app_dir, job_dir)
  old_tmp <- Sys.getenv(c("TMPDIR", "TMP", "TEMP"))
  old_libs <- Sys.getenv("R_LIBS", unset = NA_character_)
  Sys.setenv(TMPDIR = tmp_root, TMP = tmp_root, TEMP = tmp_root,
             R_LIBS = og_libs_env())
  on.exit({
    for (i in seq_along(old_tmp)) {
      if (nzchar(old_tmp[[i]]))
        do.call(Sys.setenv, stats::setNames(list(old_tmp[[i]]), names(old_tmp)[i]))
    }
    if (is.na(old_libs)) Sys.unsetenv("R_LIBS") else Sys.setenv(R_LIBS = old_libs)
  }, add = TRUE)

  ok <- tryCatch({
    if (.Platform$OS.type == "windows") {
      ## Windows: system2 的 stdout=TRUE 会阻塞，必须重定向到文件
      system2(rscript, args, wait = FALSE, stdout = logf, stderr = logf)
    } else {
      system2(rscript, args, wait = FALSE, stdout = logf, stderr = logf)
    }
    TRUE
  }, error = function(e) FALSE, warning = function(w) FALSE)

  if (!isTRUE(ok)) {
    return(list(ok = FALSE, error = "无法启动后台计算进程（Rscript 启动失败）"))
  }
  list(ok = TRUE, job_dir = job_dir, log_file = logf,
       rscript = rscript, worker = worker)
}

#' 读后台任务状态
#' @return list(ok, state, phase, progress, message, age_sec)
og_local_poll <- function(job_dir) {
  p <- file.path(job_dir, "status.json")
  if (!file.exists(p)) {
    return(list(ok = FALSE, state = "unknown", phase = "", progress = 0,
                message = "", age_sec = NA_real_))
  }
  d <- tryCatch(jsonlite::fromJSON(p, simplifyVector = TRUE),
                error = function(e) NULL)
  if (is.null(d)) {
    return(list(ok = FALSE, state = "unknown", phase = "", progress = 0,
                message = "", age_sec = NA_real_))
  }
  age <- tryCatch(as.numeric(difftime(Sys.time(),
                                      as.POSIXct(d$updated_at, format = "%Y-%m-%dT%H:%M:%S"),
                                      units = "secs")), error = function(e) NA_real_)
  list(ok = TRUE, state = d$state %||% "unknown", phase = d$phase %||% "",
       progress = as.numeric(d$progress %||% 0), message = d$message %||% "",
       age_sec = age)
}

#' 读后台任务结果（report.json）
og_local_result <- function(job_dir) {
  p <- file.path(job_dir, "report.json")
  if (!file.exists(p)) return(NULL)
  tryCatch(jsonlite::fromJSON(p, simplifyVector = FALSE), error = function(e) NULL)
}

#' 请求取消（后台进程在两对物种之间检查这个文件）
og_local_cancel <- function(job_dir) {
  ok <- file.create(file.path(job_dir, "cancel"))
  list(ok = isTRUE(ok))
}

#' worker.log 的末尾几行（失败时给用户看）
#'
#' Windows 上 worker 正拿着 worker.log 的写句柄，此时读会抛
#' "Permission denied" 警告；轮询期间频繁调用会把日志刷满，所以这里静默读，
#' 读不到就返回空串（调用方按"暂时没有日志"处理）。
og_local_log_tail <- function(job_dir, n = 20L) {
  p <- file.path(job_dir, "worker.log")
  if (!file.exists(p)) return("")
  ln <- tryCatch(
    suppressWarnings(readLines(p, warn = FALSE, encoding = "UTF-8")),
    error = function(e) character(0), warning = function(w) character(0))
  if (!length(ln)) return("")
  paste(utils::tail(ln, n), collapse = "\n")
}

