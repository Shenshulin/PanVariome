## =============================================================================
##  og_task.R  --  OrthoFinder 在线计算的客户端（HTTP）
##
##  分工：服务端只跑 OrthoFinder，回传原始结果 zip；转换在本地由 og_adapter.R 完成。
##  这样服务端零业务逻辑，版本不会漂移，转换失败也能本地重转。
##
##  配置来源（优先级从高到低）：
##    1) 环境变量 OG_API_BASE / OG_API_TOKEN
##    2) %APPDATA%/syri_suite/orthofinder.json（Windows）
##       ~/.config/syri_suite/orthofinder.json（Linux/macOS）
##    3) 项目内 config/orthofinder.json
##
##  配置文件格式：
##    { "base_url": "http://47.108.196.132/ortho",
##      "token": "……",
##      "enabled": true }
##
##  所有函数都返回 list(ok, ...)，不抛异常 —— 上层（Shiny）只需要看 ok 与 error，
##  不写 tryCatch。唯一例外是参数明显错误时 stop()。
## =============================================================================

if (!exists("%||%", mode = "function")) {
  `%||%` <- function(a, b) if (is.null(a)) b else a
}

## ---- 配置 -------------------------------------------------------------------

.og_config_paths <- function() {
  appdata <- Sys.getenv("APPDATA")
  if (!nzchar(appdata)) appdata <- file.path(Sys.getenv("USERPROFILE"), "AppData", "Roaming")
  c(
    Sys.getenv("OG_API_CONFIG"),
    file.path(appdata, "syri_suite", "orthofinder.json"),
    file.path(path.expand("~"), ".config", "syri_suite", "orthofinder.json"),
    file.path(getwd(), "config", "orthofinder.json")
  )
}

#' 读取 API 配置
#'
#' @param path 指定配置文件；NULL 则按上面顺序找第一个存在的
#' @return list(ok, base_url, token, enabled, source, error)
og_api_config <- function(path = NULL) {
  cfg <- list(
    ok = FALSE, base_url = "", token = "", enabled = FALSE,
    source = "", error = ""
  )

  ## 环境变量优先
  env_base  <- Sys.getenv("OG_API_BASE", "")
  env_token <- Sys.getenv("OG_API_TOKEN", "")

  file_cfg <- list()
  target <- path
  if (is.null(target)) {
    cand <- .og_config_paths()
    cand <- cand[nzchar(cand) & file.exists(cand)]
    if (length(cand)) target <- cand[1]
  }
  if (!is.null(target) && file.exists(target)) {
    file_cfg <- tryCatch(
      jsonlite::fromJSON(target, simplifyVector = TRUE),
      error = function(e) list(.error = conditionMessage(e))
    )
    if (!is.null(file_cfg$.error)) {
      cfg$error <- paste0("Failed to parse the config file: ", file_cfg$.error)
      file_cfg <- list()
    } else {
      cfg$source <- target
    }
  }

  cfg$base_url <- if (nzchar(env_base)) env_base else (file_cfg$base_url %||% "")
  cfg$token    <- if (nzchar(env_token)) env_token else (file_cfg$token %||% "")
  cfg$enabled  <- isTRUE(file_cfg$enabled %||% TRUE)

  ## 去掉尾部斜杠
  cfg$base_url <- sub("/+$", "", cfg$base_url)

  if (!nzchar(cfg$base_url)) {
    cfg$error <- paste0(
      "No compute service URL configured. Expected config file: ", .og_config_paths()[2],
      " with content {\"base_url\":\"http://…/ortho\",\"token\":\"…\"},",
      "or set the OG_API_BASE / OG_API_TOKEN environment variables.")
    return(cfg)
  }
  cfg$ok <- TRUE
  cfg
}

#' 服务是否可用（配置齐全且 enabled）
og_api_configured <- function(cfg = og_api_config()) {
  isTRUE(cfg$ok) && isTRUE(cfg$enabled)
}

## ---- HTTP 基础 ---------------------------------------------------------------

#' 发一个请求，永不抛异常
#'
#' @param cfg    og_api_config() 的结果
#' @param method "GET" / "POST" / "PUT" / "DELETE"
#' @param path   相对路径（以 / 开头）
#' @param body   list（按 JSON 发）或 raw（原样发）
#' @param timeout 秒
#' @return list(ok, status, data, text, error)
.og_request <- function(cfg, method, path, body = NULL, timeout = 30) {
  if (!isTRUE(cfg$ok)) {
    return(list(ok = FALSE, status = NA_integer_, data = NULL,
                text = "", error = cfg$error %||% "Service not configured"))
  }
  if (!requireNamespace("curl", quietly = TRUE)) {
    return(list(ok = FALSE, status = NA_integer_, data = NULL,
                text = "", error = "The curl package is missing"))
  }

  url <- paste0(cfg$base_url, path)
  h <- curl::new_handle(timeout = timeout, connecttimeout = 10)
  hdrs <- list()
  if (nzchar(cfg$token)) hdrs[["X-API-Token"]] <- cfg$token

  is_raw <- inherits(body, "raw")
  if (is_raw) {
    curl::handle_setopt(h, customrequest = method,
                        postfields = body,
                        postfieldsize = length(body))
    hdrs[["Content-Type"]] <- "application/octet-stream"
  } else if (!is.null(body)) {
    js <- jsonlite::toJSON(body, auto_unbox = TRUE, null = "null")
    curl::handle_setopt(h, customrequest = method, postfields = as.character(js))
    hdrs[["Content-Type"]] <- "application/json"
  } else if (!identical(method, "GET")) {
    curl::handle_setopt(h, customrequest = method, postfields = "")
  }
  if (length(hdrs)) curl::handle_setheaders(h, .list = hdrs)

  res <- tryCatch(curl::curl_fetch_memory(url, handle = h),
                  error = function(e) NULL)
  if (is.null(res)) {
    return(list(ok = FALSE, status = NA_integer_, data = NULL, text = "",
                error = paste0("Cannot connect to the compute service (", cfg$base_url, ")")))
  }

  txt <- rawToChar(res$content)
  Encoding(txt) <- "UTF-8"
  data <- tryCatch(jsonlite::fromJSON(txt, simplifyVector = FALSE),
                   error = function(e) NULL)
  ok <- res$status_code >= 200 && res$status_code < 300

  err <- ""
  if (!ok) {
    err <- if (!is.null(data$error)) as.character(data$error)[1]
           else paste0("HTTP ", res$status_code)
    ## 上传失败时把逐文件错误也带上
    if (!is.null(data$errors)) err <- paste(c(err, unlist(data$errors)), collapse = "; ")
  }
  list(ok = ok, status = res$status_code, data = data, text = txt, error = err)
}

## ---- 端点封装 ---------------------------------------------------------------

#' 服务健康检查
og_api_health <- function(cfg = og_api_config(), timeout = 8) {
  r <- .og_request(cfg, "GET", "/health", timeout = timeout)
  if (!r$ok) return(list(ok = FALSE, error = r$error))
  list(ok = TRUE, info = r$data)
}

#' 创建任务
#' @param species 字符向量，物种名
og_task_create <- function(species, threads = 2L, input_scope = "gene_family",
                           cfg = og_api_config(), client = "syri_suite") {
  stopifnot(is.character(species), length(species) >= 2)
  r <- .og_request(cfg, "POST", "/jobs", body = list(
    species = as.list(as.character(species)),
    threads = as.integer(threads),
    input_scope = input_scope,
    client = client
  ))
  if (!r$ok) return(list(ok = FALSE, error = r$error))
  list(ok = TRUE, job_id = r$data$job_id, upload_urls = r$data$upload_urls)
}

#' 上传单个物种的 FASTA
og_task_upload <- function(job_id, species, path, cfg = og_api_config(), timeout = 120) {
  if (!file.exists(path)) return(list(ok = FALSE, error = paste0("File not found: ", path)))
  size <- file.size(path)
  if (is.na(size) || size <= 0) return(list(ok = FALSE, error = "File is empty"))
  raw <- readBin(path, "raw", n = size)
  r <- .og_request(cfg, "PUT",
                   sprintf("/jobs/%s/files/%s", job_id, species),
                   body = raw, timeout = timeout)
  if (!r$ok) return(list(ok = FALSE, error = r$error,
                         n_seq = r$data$n_seq %||% NA_integer_))
  list(ok = TRUE, n_seq = as.integer(r$data$n_seq %||% NA_integer_),
       bytes = as.numeric(r$data$bytes %||% size))
}

#' 提交计算
og_task_submit <- function(job_id, cfg = og_api_config()) {
  r <- .og_request(cfg, "POST", sprintf("/jobs/%s/submit", job_id))
  if (!r$ok) return(list(ok = FALSE, error = r$error, job = r$data$job))
  list(ok = TRUE, job = r$data$job)
}

#' 查状态
og_task_status <- function(job_id, cfg = og_api_config(), timeout = 15) {
  r <- .og_request(cfg, "GET", sprintf("/jobs/%s", job_id), timeout = timeout)
  if (!r$ok) return(list(ok = FALSE, error = r$error, state = NA_character_))
  job <- r$data$job
  list(
    ok = TRUE,
    job = job,
    state = job$state %||% "unknown",
    phase = job$phase %||% "",
    progress = as.numeric(job$progress %||% 0),
    message = job$message %||% "",
    n_og = as.integer(job$n_og %||% NA_integer_),
    updated_at = job$updated_at %||% ""
  )
}

#' 看日志
og_task_log <- function(job_id, tail = 200L, cfg = og_api_config()) {
  r <- .og_request(cfg, "GET", sprintf("/jobs/%s/log?tail=%d", job_id, as.integer(tail)))
  if (!r$ok) return(list(ok = FALSE, error = r$error, text = ""))
  list(ok = TRUE, text = r$text)
}

#' 取消
og_task_cancel <- function(job_id, cfg = og_api_config()) {
  r <- .og_request(cfg, "POST", sprintf("/jobs/%s/cancel", job_id))
  if (!r$ok) return(list(ok = FALSE, error = r$error))
  list(ok = TRUE, job = r$data$job)
}

#' 删除任务目录
og_task_delete <- function(job_id, cfg = og_api_config()) {
  r <- .og_request(cfg, "DELETE", sprintf("/jobs/%s", job_id))
  if (!r$ok) return(list(ok = FALSE, error = r$error))
  list(ok = TRUE)
}

#' 下载结果 zip 并解压
#'
#' @param dest_dir 解压目标目录（会自动创建）
#' @param keep_zip 是否保留 zip（默认删除）
#' @return list(ok, dir, files, error)
og_task_result <- function(job_id, dest_dir, cfg = og_api_config(),
                           timeout = 300, keep_zip = FALSE) {
  dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
  zp <- file.path(dest_dir, paste0(job_id, "_result.zip"))

  if (!requireNamespace("curl", quietly = TRUE)) {
    return(list(ok = FALSE, error = "The curl package is missing"))
  }
  url <- paste0(cfg$base_url, sprintf("/jobs/%s/result", job_id))
  h <- curl::new_handle(timeout = timeout, connecttimeout = 10)
  if (nzchar(cfg$token)) curl::handle_setheaders(h, "X-API-Token" = cfg$token)

  got <- tryCatch({
    curl::curl_download(url, zp, handle = h, quiet = TRUE)
    TRUE
  }, error = function(e) FALSE)
  if (!got || !file.exists(zp) || file.size(zp) < 100) {
    ## 可能是 409/404 的 JSON 错误体
    unlink(zp)
    st <- og_task_status(job_id, cfg)
    return(list(ok = FALSE, error = if (!st$ok) st$error else
      paste0("Results not ready yet (current state: ", st$state, ")")))
  }

  ex <- tryCatch(utils::unzip(zp, exdir = dest_dir), error = function(e) NULL)
  if (!keep_zip) unlink(zp)
  if (is.null(ex)) return(list(ok = FALSE, error = "Failed to extract the result archive"))

  list(ok = TRUE, dir = dest_dir, files = ex,
       has_gene_count = file.exists(file.path(dest_dir, "Orthogroups",
                                              "Orthogroups.GeneCount.tsv")))
}

## ---- 一站式（阻塞）----------------------------------------------------------

#' 提交并等待完成（供 CLI / 测试使用；Shiny 里不要直接调）
#'
#' @param species 物种名向量
#' @param paths   与 species 等长的 FASTA 路径
#' @param timeout_sec 最长等待
#' @param poll_sec    轮询间隔
#' @param progress    可选回调 function(state, phase, progress, message)
og_task_run <- function(species, paths, threads = 2L, input_scope = "gene_family",
                        cfg = og_api_config(), timeout_sec = 1800,
                        poll_sec = 3, progress = NULL) {
  stopifnot(length(species) == length(paths))

  cr <- og_task_create(species, threads, input_scope, cfg)
  if (!cr$ok) return(list(ok = FALSE, stage = "create", error = cr$error))
  jid <- cr$job_id

  for (i in seq_along(species)) {
    up <- og_task_upload(jid, species[i], paths[i], cfg)
    if (!up$ok) {
      return(list(ok = FALSE, stage = "upload", job_id = jid,
                  error = sprintf("%s: %s", species[i], up$error)))
    }
  }

  sb <- og_task_submit(jid, cfg)
  if (!sb$ok) return(list(ok = FALSE, stage = "submit", job_id = jid, error = sb$error))

  t0 <- Sys.time()
  repeat {
    Sys.sleep(poll_sec)
    st <- og_task_status(jid, cfg)
    if (!is.null(progress) && st$ok) {
      progress(st$state, st$phase, st$progress, st$message)
    }
    if (!st$ok) {
      ## 网络抖动不立刻放弃
      if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > timeout_sec) {
        return(list(ok = FALSE, stage = "poll", job_id = jid, error = st$error))
      }
      next
    }
    if (st$state %in% c("done", "failed", "cancelled")) {
      return(list(ok = identical(st$state, "done"), stage = "done", job_id = jid,
                  state = st$state, message = st$message, n_og = st$n_og))
    }
    if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > timeout_sec) {
      og_task_cancel(jid, cfg)
      return(list(ok = FALSE, stage = "timeout", job_id = jid,
                  error = "Timed out waiting; cancellation requested"))
    }
  }
}

## ---- 配置模板 ---------------------------------------------------------------

#' 写一份配置模板（首次使用时引导用户填写）
og_api_write_template <- function(path = NULL, base_url = "http://47.108.196.132/ortho",
                                  token = "") {
  if (is.null(path)) path <- .og_config_paths()[2]
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  jsonlite::write_json(
    list(base_url = base_url, token = token, enabled = TRUE),
    path, auto_unbox = TRUE, pretty = TRUE)
  path
}
