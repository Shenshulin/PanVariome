## =============================================================================
##  og_module.R  --  泛基因组分析 · ① OrthoFinder 在线计算
##
##  定位：把「上传 FASTA → 远端算 OrthoFinder → 转成数据表」这条路串起来，
##  算完之后把结果灌进 pg_server 的 rv，③–⑧ 页自动跟随，统计与绘图一行不改。
##
##  2026-10-31：本页从 ⑧ 移到 ①（整条流程的入口），原 ①–⑦ 顺延为 ②–⑧。
##
##  与其余各页的关系：
##    · 不新增任何统计或绘图代码；
##    · 不改任何现有 input/output ID；
##    · 转换结果走的是同一套 load_gene_count / derive_og_matrix，
##      与用户手工上传 GeneCount + trait 表完全等价。
##    · 2026-10-31 起不再产出 og.txt：OG 矩阵由 GeneCount 按 trait 表的基因组名派生。
##
##  一个重要提示（显示在页面上，不隐藏）：
##    输入是「某个基因家族」时，OrthoFinder 产出的 OG 是该家族内部的同源亚群，
##    不是全基因组层面的直系同源群。③Core/Pan 与 ④累积曲线 的措辞要按此理解；
##    ⑤拷贝数热图 不受影响，而且正是这个场景最有价值的一页。
## =============================================================================

## ---- UI ---------------------------------------------------------------------

og_ui <- function() {
  bslib::nav_panel(
    "① Online compute", value = "pg_online",

    bslib::card(
      fill = FALSE, class = "pg-side-card mb-3",
      bslib::card_header(.card_head("OrthoFinder online run", "cloud-arrow-up")),
      shiny::div(class = "pg-side-body",
        .pg_hint(
          "Upload the protein sequences of the target gene family for each species, run OrthoFinder on the server,",
          "and the results are converted into the tables the Data page needs and loaded automatically, so pages ③–⑧ are ready to use."),
        shiny::uiOutput("og_service_status")
      )
    ),

    .pg_grid(c(4, 8),
      ## ---- 左：提交区 ----
      .pg_side("Submit job", "paper-plane",
        shiny::fileInput("og_files", "FASTA per species (multiple allowed)",
          multiple = TRUE, width = "100%",
          accept = c(".fa", ".faa", ".fasta", ".fas", ".pep")),
        .pg_hint("One file per species; the file name becomes the default species name and can be edited below."),
        shiny::uiOutput("og_species_inputs"),
        shiny::numericInput("og_threads", "Threads", 2, min = 1, max = 8, step = 1),
        shiny::radioButtons("og_scope", "Input scope",
          choices = c("Single gene family" = "gene_family",
                      "Whole proteome" = "whole_proteome"),
          selected = "gene_family"),
        .pg_hint("With \"Single gene family\", an OG represents a homologous subgroup within the family."),
        shiny::hr(),
        shiny::div(class = "pg-btn-row",
          shiny::actionButton("og_check", "Check input",
            class = "btn-sm btn-outline-primary", icon = shiny::icon("clipboard-check")),
          shiny::actionButton("og_submit", "Submit job",
            class = "btn-sm btn-primary", icon = shiny::icon("cloud-arrow-up"))),
        shiny::uiOutput("og_validate_box"),
        shiny::hr(),
        shiny::uiOutput("og_job_status"),
        shiny::uiOutput("og_load_btn"),
        shiny::uiOutput("og_downloads")
      ),

      ## ---- 右：预览 / 日志 / 报告 ----
      bslib::navset_card_tab(
        bslib::nav_panel("Input list", DT::DTOutput("og_tbl_inputs")),
        bslib::nav_panel("Run log", shiny::verbatimTextOutput("og_log")),
        bslib::nav_panel("Conversion report", shiny::verbatimTextOutput("og_report")),
        bslib::nav_panel("Description", shiny::div(class = "pg-help",
          shiny::tags$h5("1. What this page does"),
          shiny::tags$p("Sends the FASTA files to the server, runs OrthoFinder, then converts the results into the tables the Data page needs. The converted GeneCount table is equivalent to uploading it by hand."),
          shiny::tags$h5("2. Why you sometimes see \"invalid FASTA format\""),
          shiny::tags$p("The usual cause is a missing newline at the end of a sequence, so the next \">\" sticks to its tail. Such files make the aligner's database-building step hang without any error, so they are blocked here. Check: the number of \">\" characters in the file must equal the number of lines starting with \">\"."),
          shiny::tags$h5("3. Where the tables come from"),
          shiny::tags$ul(
            shiny::tags$li("GeneCount table: gene counts per species are tallied per OG from Orthogroups.tsv and cross-checked cell by cell against OrthoFinder's own GeneCount table; any mismatch blocks the conversion."),
            shiny::tags$li("Trait table: OrthoFinder produces no phenotype data, so only an empty template is provided for you to fill in."),
            shiny::tags$li("OG matrices: the analysis pages derive them from the GeneCount table, keeping the genomes named in the trait table. The same two matrices are also written out as files you can download once the run finishes (see 7)."),
            shiny::tags$li("Members table: which genes belong to each OG, kept as a lossless side file for tracing.")
          ),
          shiny::tags$h5("4. Genes not assigned to any OG"),
          shiny::tags$p("They are preserved as-is in Orthogroups_UnassignedGenes.tsv and their count is reported in the conversion report; nothing is dropped silently."),
          shiny::tags$h5("5. Where the data goes"),
          shiny::tags$p("Uploaded sequences and results stay in the job directory on the compute server and are cleaned up after 7 days by default; you can also click \"Delete remote job\" once the run finishes."),
          shiny::tags$h5("6. With few species some classes stay at 0"),
          shiny::tags$p("The class ranges are Core = n, Soft-core = n−1, Shell = [shell_min, n−2], Cloud = 2, Private = 1."),
          shiny::tags$p("With n = 3 and Soft-core enabled the Shell range becomes [3, 1], an empty set, so Shell is always 0; Cloud (occupancy = 2) is absorbed by Soft-core first as well. This is inherent to the current definitions, not a computation error. All five classes only appear from five species upwards."),
          shiny::tags$h5("7. The two OG matrices you can download"),
          shiny::tags$p("Both files share the same shape: one row per OG, one column per species, in the order the species were submitted."),
          shiny::tags$ul(
            shiny::tags$li("Count matrix (OG_counts_matrix.tsv): each cell is the number of genes that species contributes to that OG. This is the GeneCount table without the Total column, so it can be used directly as the copy-number matrix."),
            shiny::tags$li("Gene ID matrix (OG_gene_ids_matrix.tsv): the same layout, but each cell lists the member gene IDs separated by a comma. Empty cells mean the species has no gene in that OG."),
            shiny::tags$li("Genes in orthogroup_members.tsv are the same content plus a TotalGenes column; use it when you want per-OG totals in one place.")
          )
        ))
      )
    )
  )
}

## ---- 结果表下载区块 ----------------------------------------------------------
## 单独成函数：界面里由 renderUI 调用，测试里可以直接断言按钮 id 与文案。
## 两张表的行序/列序与 Orthogroups.tsv 一致（行 = OG，列 = 物种，按提交顺序）。
og_downloads_ui <- function(n_og, n_species) {
  shiny::tagList(
    shiny::div(class = "syri-note syri-note-info",
      shiny::strong(sprintf("OG tables · %d OGs × %d species", n_og, n_species)),
      shiny::tags$br(),
      shiny::tags$span(paste(
        "Both files are tab-separated, one row per OG and one column per species:",
        "the count matrix holds gene numbers, the ID matrix holds the member gene IDs",
        "(comma-separated; an empty cell means no gene)."))),
    shiny::div(class = "pg-btn-row",
      shiny::downloadButton("og_dl_counts", "OG × species count matrix (TSV)",
        class = "btn-sm btn-outline-primary", icon = shiny::icon("table-list")),
      shiny::downloadButton("og_dl_ids", "OG × species gene ID matrix (TSV)",
        class = "btn-sm btn-outline-primary", icon = shiny::icon("dna")))
  )
}

## ---- 服务端 -----------------------------------------------------------------

#' @param rv           pg_server 的 reactiveValues（gc / og / trait / *_file / version）
#' @param bump_version pg_server 里的刷新函数
og_server <- function(input, output, session, rv, bump_version) {

  cfg <- og_api_config()

  st <- shiny::reactiveValues(
    cfg = cfg,
    online = NA,          # 服务是否可达
    files = NULL,         # 上传文件 data.frame
    work_paths = character(0),
    species = character(0),
    check = NULL,         # og_validate_inputs 的结果
    job_id = NULL,
    state = "idle",       # idle / uploading / running / done / failed / cancelled
    phase = "",
    progress = 0,
    message = "",
    error = "",
    log = "",
    converted = NULL,     # og_convert_result 的结果
    remote_deleted = FALSE
  )

  ## ---- 服务状态 ----
  output$og_service_status <- shiny::renderUI({
    if (!isTRUE(st$cfg$ok)) {
      return(shiny::div(class = "syri-note syri-note-warn",
        shiny::strong("The compute service is not configured."),
        shiny::tags$br(),
        shiny::tags$span(st$cfg$error),
        shiny::tags$br(),
        shiny::tags$code("{\"base_url\":\"http://<server>/ortho\",\"token\":\"<token>\"}")))
    }
    if (is.na(st$online)) {
      return(shiny::div(class = "syri-note syri-note-info", "Checking the compute service…"))
    }
    if (!isTRUE(st$online)) {
      return(shiny::div(class = "syri-note syri-note-err",
        shiny::strong("The compute service is unreachable."),
        shiny::tags$br(), shiny::tags$span(st$error %||% "")))
    }
    shiny::div(class = "syri-note syri-note-ok",
      sprintf("Compute service OK (%s), %s free slots.",
              st$cfg$base_url, st$info$slots %||% "?"))
  })

  ## 首次进入时探一次
  shiny::observeEvent(TRUE, {
    if (!isTRUE(st$cfg$ok)) return()
    h <- og_api_health(st$cfg)
    st$online <- isTRUE(h$ok)
    st$info <- if (isTRUE(h$ok)) h$info else NULL
    if (!isTRUE(h$ok)) st$error <- h$error
  }, once = TRUE)

  ## ---- 文件选择 → 物种名输入框 ----
  shiny::observeEvent(input$og_files, {
    f <- input$og_files
    if (is.null(f) || !nrow(f)) {
      st$files <- NULL; st$species <- character(0); st$work_paths <- character(0)
      st$check <- NULL
      return()
    }
    st$files <- f
    st$species <- vapply(seq_len(nrow(f)), function(i) {
      og_species_from_filename(f$name[i])
    }, character(1))
    st$check <- NULL
    st$state <- "idle"
    st$converted <- NULL
    st$remote_deleted <- FALSE
  })

  output$og_species_inputs <- shiny::renderUI({
    if (is.null(st$files) || !nrow(st$files)) return(NULL)
    n <- nrow(st$files)
    rows <- lapply(seq_len(n), function(i) {
      shiny::div(class = "og-sp-row",
        shiny::tags$span(class = "og-sp-file", st$files$name[i]),
        shiny::textInput(paste0("og_sp_", i), NULL,
                         value = st$species[i] %||% "", width = "100%")
      )
    })
    shiny::tagList(
      shiny::div(class = "og-sp-head",
                 shiny::tags$span("File"), shiny::tags$span("Species name (editable)")),
      rows
    )
  })

  ## 收集用户改过的物种名
  .read_species <- function() {
    if (is.null(st$files) || !nrow(st$files)) return(character(0))
    vapply(seq_len(nrow(st$files)), function(i) {
      v <- input[[paste0("og_sp_", i)]]
      if (is.null(v)) st$species[i] else trimws(v)
    }, character(1))
  }

  ## 把 fileInput 的临时文件复制到本会话的稳定目录（fileInput 的 datapath 会失效）
  .materialize <- function() {
    f <- st$files
    d <- file.path(tempdir(), "og_jobs", format(Sys.time(), "%Y%m%d_%H%M%S"))
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    out <- character(nrow(f))
    for (i in seq_len(nrow(f))) {
      dest <- file.path(d, f$name[i])
      ok <- file.copy(f$datapath[i], dest, overwrite = TRUE)
      out[i] <- if (ok) dest else ""
    }
    out
  }

  ## ---- 检查输入 ----
  .do_check <- function() {
    if (is.null(st$files) || !nrow(st$files)) {
      st$check <- list(ok = FALSE, errors = "Please choose FASTA files first",
                       warnings = character(0), items = list(),
                       totals = NULL, species = character(0), threads = 2)
      return(st$check)
    }
    paths <- .materialize()
    if (any(!nzchar(paths))) {
      st$check <- list(ok = FALSE, errors = "Some files could not be read (writing to the temp directory failed)",
                       warnings = character(0), items = list(),
                       totals = NULL, species = character(0), threads = 2)
      return(st$check)
    }
    st$work_paths <- paths
    sp <- .read_species()
    st$species <- sp
    st$check <- og_validate_inputs(paths, sp,
                                   threads = input$og_threads %||% 2L,
                                   max_threads = st$info$slots %||% NULL)
    st$check
  }

  shiny::observeEvent(input$og_check, {
    .do_check()
  })

  output$og_tbl_inputs <- DT::renderDT({
    if (!is.null(st$check) && length(st$check$items)) {
      mani <- og_input_manifest(st$check)
      mani$sha256 <- ifelse(is.na(mani$sha256), "", substr(mani$sha256, 1, 12))
      names(mani) <- c("Species", "File", "Bytes", "Sequences", "Min length", "Mean length", "Max length", "sha256")
      return(DT::datatable(mani, rownames = FALSE,
                           options = list(dom = "t", pageLength = 20)))
    }
    if (!is.null(st$files) && nrow(st$files)) {
      d <- data.frame(`Species` = .read_species(), `File` = st$files$name,
                      `Size (MB)` = round(as.numeric(st$files$size) / 1024^2, 2),
                      stringsAsFactors = FALSE, check.names = FALSE)
      return(DT::datatable(d, rownames = FALSE,
                           options = list(dom = "t", pageLength = 20)))
    }
    DT::datatable(data.frame(x = "No files selected yet"), rownames = FALSE,
                  colnames = "", options = list(dom = "t", ordering = FALSE))
  })

  output$og_validate_box <- shiny::renderUI({
    if (is.null(st$check)) return(NULL)
    if (length(st$check$errors)) {
      return(shiny::div(class = "syri-note syri-note-err",
        shiny::strong("The input has problems; submission blocked:"),
        shiny::tags$ul(lapply(st$check$errors, shiny::tags$li))))
    }
    shiny::div(class = "syri-note syri-note-ok",
      sprintf("Input check passed: %d species, %d sequences in total.",
              st$check$totals$n_files, st$check$totals$n_seq),
      if (length(st$check$warnings)) shiny::tags$ul(
        lapply(st$check$warnings, shiny::tags$li)))
  })

  ## ---- 提交 ----
  shiny::observeEvent(input$og_submit, {
    res <- if (is.null(st$check)) .do_check() else st$check
    if (!isTRUE(res$ok)) {
      st$state <- "failed"; st$error <- "The input failed validation; please fix it first"
      return()
    }
    if (!isTRUE(st$online)) {
      h <- og_api_health(st$cfg)
      st$online <- isTRUE(h$ok)
      if (!isTRUE(st$online)) {
        st$state <- "failed"; st$error <- "The compute service is unreachable"
        return()
      }
    }

    st$state <- "uploading"; st$error <- ""; st$converted <- NULL
    st$log <- ""; st$progress <- 0; st$phase <- "Uploading"
    st$remote_deleted <- FALSE

    sp <- st$species
    paths <- st$work_paths

    ## 创建任务
    cr <- og_task_create(sp, threads = input$og_threads %||% 2L,
                         input_scope = input$og_scope %||% "gene_family",
                         cfg = st$cfg)
    if (!cr$ok) {
      st$state <- "failed"; st$error <- paste0("Failed to create the job: ", cr$error)
      return()
    }
    st$job_id <- cr$job_id

    ## 逐个上传
    for (i in seq_along(sp)) {
      up <- og_task_upload(st$job_id, sp[i], paths[i], st$cfg)
      if (!up$ok) {
        st$state <- "failed"
        st$error <- sprintf("Failed to upload %s: %s", sp[i], up$error)
        return()
      }
      st$progress <- i / length(sp) * 0.2
      st$phase <- sprintf("Uploaded %d/%d", i, length(sp))
    }

    sb <- og_task_submit(st$job_id, st$cfg)
    if (!sb$ok) {
      st$state <- "failed"; st$error <- paste0("Failed to submit: ", sb$error)
      return()
    }
    st$state <- "running"; st$phase <- "Queued"
  })

  ## ---- 轮询 ----
  shiny::observe({
    if (!identical(st$state, "running")) return()
    shiny::invalidateLater(3000, session)
    if (is.null(st$job_id)) return()

    r <- og_task_status(st$job_id, st$cfg, timeout = 12)
    if (!r$ok) {
      st$message <- paste0("Status query failed: ", r$error)
      return()
    }
    st$phase <- r$phase
    st$progress <- max(st$progress, r$progress)
    st$message <- r$message

    if (r$state %in% c("done", "failed", "cancelled")) {
      st$state <- r$state
      if (identical(r$state, "done")) {
        .fetch_and_convert()
      } else {
        st$error <- r$message
        lg <- og_task_log(st$job_id, 80, st$cfg)
        if (isTRUE(lg$ok)) st$log <- lg$text
      }
    }
  })

  ## ---- 下载 + 转换 ----
  .fetch_and_convert <- function() {
    st$phase <- "Downloading results"
    out_dir <- file.path(tempdir(), "og_jobs", st$job_id)
    unlink(out_dir, recursive = TRUE)
    dl <- og_task_result(st$job_id, out_dir, st$cfg)
    if (!isTRUE(dl$ok)) {
      st$state <- "failed"; st$error <- paste0("Failed to download results: ", dl$error)
      return()
    }
    st$phase <- "Converting the tables"
    conv <- og_convert_result(
      out_dir, file.path(out_dir, "converted"),
      species_order = st$species,
      params = list(job_id = st$job_id,
                    threads = input$og_threads,
                    input_scope = input$og_scope,
                    species = st$species))
    st$converted <- conv
    if (!isTRUE(conv$ok)) {
      st$state <- "failed"
      st$error <- paste("Conversion failed: ", paste(conv$report$errors, collapse = "; "))
      return()
    }
    st$state <- "done"
    st$progress <- 1
    st$phase <- "Done"
  }

  ## ---- 状态展示 ----
  output$og_job_status <- shiny::renderUI({
    if (identical(st$state, "idle")) {
      return(shiny::div(class = "syri-note syri-note-info", "No job submitted yet."))
    }
    label <- switch(st$state,
      uploading = "Uploading", running = "Running", done = "Finished",
      failed = "Failed", cancelled = "Cancelled", st$state)
    cls <- switch(st$state,
      done = "syri-note-ok",
      failed = "syri-note-err",
      cancelled = "syri-note-warn",
      "syri-note-info")

    ## 进度条与任务号放在提示条外面：.syri-note 是 flex 容器，
    ## 放进去会被压成 0 高度（踩过）
    shiny::tagList(
      shiny::div(class = paste("syri-note", cls),
        shiny::strong(sprintf("%s · %s", label, st$phase %||% "")),
        if (nzchar(st$message %||% "")) shiny::tags$br(),
        if (nzchar(st$message %||% "")) shiny::tags$span(st$message),
        if (nzchar(st$error %||% "")) shiny::tags$br(),
        if (nzchar(st$error %||% "")) shiny::tags$span(st$error)
      ),
      shiny::div(class = "og-progress",
        shiny::div(class = "og-progress-bar",
                   style = sprintf("width:%.0f%%", 100 * (st$progress %||% 0)))),
      if (!is.null(st$job_id)) shiny::tags$div(
        class = "og-jobid", sprintf("Job %s", st$job_id))
    )
  })

  ## ---- 日志 ----
  output$og_log <- shiny::renderText({
    if (!identical(st$state, "running")) return(st$log)
    shiny::invalidateLater(4000, session)
    if (is.null(st$job_id)) return("")
    lg <- og_task_log(st$job_id, 60, st$cfg)
    if (!isTRUE(lg$ok)) return(st$log)
    st$log <- lg$text
    st$log
  })

  ## ---- 转换报告 ----
  output$og_report <- shiny::renderText({
    if (is.null(st$converted)) return("The report appears here once the conversion finishes.")
    r <- st$converted$report
    lines <- c(
      sprintf("OGs: %d", r$n_og),
      sprintf("Species: %d (%s)", r$n_species, paste(r$species, collapse = ", ")),
      sprintf("Assigned genes: %d", r$n_genes_assigned),
      sprintf("Unassigned genes: %d", r$n_genes_unassigned),
      "",
      sprintf("Cross-check: %s", r$cross_check$message),
      sprintf("HOG file: %s (level %s, %s)",
              r$hog$file %||% "None", r$hog$level %||% "-", r$hog$reason %||% ""),
      "Note: HOG files are hierarchical splits whose members differ from OGs; they are not part of the converted tables.",
      "",
      if (length(r$warnings)) c("Warnings: ", paste0("  · ", r$warnings)) else "No warnings."
    )
    paste(lines, collapse = "\n")
  })

  ## ---- 载入到分析页 ----
  shiny::observeEvent(input$og_load, {
    shiny::req(isTRUE(st$state == "done"), st$converted)
    d <- file.path(dirname(st$converted$paths$gene_count))
    gc <- load_gene_count(file.path(d, "Orthogroups.GeneCount.tsv"))
    ## 2026-10-31：不再读 og.txt。OG 矩阵按 trait 表的基因组名从 GeneCount 派生；
    ## 这里 trait 表通常还没上传，所以先按全部基因组派生，用户传了 trait 表后
    ## pg_server 会重新派生一次（见 rebuild_og）。
    og <- derive_og_matrix(gc, rv$trait)

    rv$gc <- gc
    rv$og <- og
    rv$gc_file <- sprintf("Online run %s", st$job_id)
    bump_version()

    shiny::showNotification(
      sprintf("Loaded %d OGs × %d species; fill in the trait table and upload it yourself.",
              nrow(gc$mat), ncol(gc$mat)),
      type = "message", duration = 8)
  })

  output$og_load_btn <- shiny::renderUI({
    if (!identical(st$state, "done")) return(NULL)
    shiny::tagList(
      shiny::div(class = "syri-note syri-note-info",
        "Pages ③–⑧ are ready once loaded. The trait table must be filled in by you;",
        "the conversion output includes a header-only template."),
      shiny::div(class = "pg-btn-row",
        shiny::actionButton("og_load", "Load into analysis pages",
          class = "btn-sm btn-success", icon = shiny::icon("download")),
        shiny::actionButton("og_delete", "Delete remote job",
          class = "btn-sm btn-outline-danger", icon = shiny::icon("trash")))
    )
  })

  shiny::observeEvent(input$og_delete, {
    if (is.null(st$job_id) || isTRUE(st$remote_deleted)) return()
    del <- og_task_delete(st$job_id, st$cfg)
    if (isTRUE(del$ok)) {
      st$remote_deleted <- TRUE
      shiny::showNotification("Remote job directory deleted (local results can still be loaded).",
                              type = "message", duration = 5)
    } else {
      shiny::showNotification(paste0("Delete failed: ", del$error),
                              type = "error", duration = 8)
    }
  })

  ## ---- 结果表下载：OG × 物种 计数矩阵 / 基因 ID 矩阵 ------------------------
  ## 两张表在 og_convert_result() 里落盘（OG_counts_matrix.tsv /
  ## OG_gene_ids_matrix.tsv），这里只负责把它们交给浏览器，不做二次加工，
  ## 保证下载到的就是转换时写出来、且过了交叉校验的那一份。
  .converted_path <- function(key) {
    p <- st$converted$paths[[key]]
    if (is.null(p) || !length(p) || !nzchar(p) || !file.exists(p)) return(NULL)
    p
  }

  .dl_name <- function(tag) {
    stem <- if (nzchar(st$job_id %||% "")) st$job_id else format(Sys.Date(), "%Y%m%d")
    sprintf("%s_%s.tsv", tag, stem)
  }

  output$og_dl_counts <- shiny::downloadHandler(
    filename = function() .dl_name("OG_counts_matrix"),
    content = function(file) {
      p <- .converted_path("counts_matrix")
      if (is.null(p)) {
        writeLines("Orthogroup", file)
        return()
      }
      file.copy(p, file, overwrite = TRUE)
    })

  output$og_dl_ids <- shiny::downloadHandler(
    filename = function() .dl_name("OG_gene_ids_matrix"),
    content = function(file) {
      p <- .converted_path("gene_ids_matrix")
      if (is.null(p)) {
        writeLines("Orthogroup", file)
        return()
      }
      file.copy(p, file, overwrite = TRUE)
    })

  output$og_downloads <- shiny::renderUI({
    if (!identical(st$state, "done") || is.null(st$converted) || !isTRUE(st$converted$ok)) {
      return(NULL)
    }
    r <- st$converted$report
    og_downloads_ui(r$n_og, r$n_species)
  })
}
