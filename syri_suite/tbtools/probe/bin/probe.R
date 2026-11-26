## =============================================================================
##  probe.R  --  TBtools plugin P0 probe (minimal)
##
##  Purpose: prove/disprove the five assumptions in docs/tbtools_plugin_plan.md §6
##  WITHOUT involving any PanVariome business code.
##
##  Deliberately pure ASCII English: Rscript reads this file using the platform
##  locale, and non-ASCII inside comments is what broke source() on a C locale.
##
##  Invoked by TBtools as:  Rscript probe.R <workdir> <port> <open_browser>
##
##  Output: <workdir>/probe_report.txt (UTF-8) + same text on stdout.
## =============================================================================

args <- commandArgs(trailingOnly = TRUE)

workdir <- if (length(args) >= 1 && nzchar(args[1])) args[1] else "."
port_in <- if (length(args) >= 2 && nzchar(args[2])) args[2] else "7800"
open_br <- if (length(args) >= 3 && nzchar(args[3])) args[3] else "1"
mode <- if (length(args) >= 4 && nzchar(args[4])) tolower(args[4]) else "bg"

## ---- where is this script? ------------------------------------------------
full_args <- commandArgs(trailingOnly = FALSE)
farg <- grep("^--file=", full_args, value = TRUE)
self <- if (length(farg)) sub("^--file=", "", farg[1]) else "(unknown)"
self_dir <- tryCatch(dirname(normalizePath(self, winslash = "/", mustWork = FALSE)),
                     error = function(e) "(unknown)")

## ---- writability -----------------------------------------------------------
writable <- function(d) {
  if (!nzchar(d) || !dir.exists(d)) return("no-such-dir")
  f <- file.path(d, paste0(".wtest_", Sys.getpid()))
  ok <- tryCatch({ writeLines("x", f); unlink(f); TRUE },
                 error = function(e) FALSE, warning = function(w) FALSE)
  if (isTRUE(ok)) "WRITABLE" else "READ-ONLY"
}

## ---- port occupancy --------------------------------------------------------
## NOTE: serverSocket() is NOT reliable on Windows for this job: R binds with
## SO_REUSEADDR, so it can "succeed" on a port another process already owns.
## A TCP connect is the honest test - if something answers, the port is taken.
port_taken <- function(p) {
  con <- NULL
  ok <- tryCatch({
    con <- socketConnection("127.0.0.1", as.integer(p), open = "r+",
                            timeout = 1, blocking = TRUE)
    TRUE
  }, error = function(e) FALSE, warning = function(w) FALSE)
  if (!is.null(con)) try(close(con), silent = TRUE)
  ok
}
pick_port <- function(start) {
  s <- suppressWarnings(as.integer(start))
  if (is.na(s) || s < 1024) s <- 7800L
  for (p in s:(s + 30L)) if (!port_taken(p)) return(p)
  NA_integer_
}

## ---- report ----------------------------------------------------------------
out_file <- file.path(workdir, "probe_report.txt")
lines <- character(0)
say <- function(...) {
  txt <- paste0(...)
  lines <<- c(lines, txt)
  cat(txt, "\n", sep = "")
}

say("==== TBtools plugin P0 probe ====")
say("time            : ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
say("")
say("---- P0-4: R runtime actually used ----")
say("R version       : ", R.version.string)
say("R.home()        : ", R.home())
say("Rscript         : ", file.path(R.home("bin"), "Rscript.exe"))
say(".libPaths()     : ", paste(.libPaths(), collapse = " | "))
say("R_LIBS          : ", Sys.getenv("R_LIBS", "(unset)"))
say("R_LIBS_USER     : ", Sys.getenv("R_LIBS_USER", "(unset)"))
## Check availability WITHOUT loading the namespace. requireNamespace("shiny")
## pulls in lifecycle -> rlang, and on this machine (R 4.6.0) merely having
## rlang loaded makes the process segfault on exit (0xC0000005). A launcher
## that dies with a non-zero code looks like a failure to TBtools even though
## the service started fine, so we keep this process free of rlang.
shiny_pkg <- tryCatch(find.package("shiny", quiet = TRUE), error = function(e) "")
shiny_ver <- if (nzchar(shiny_pkg)) {
  d <- tryCatch(read.dcf(file.path(shiny_pkg, "DESCRIPTION")), error = function(e) NULL)
  if (!is.null(d) && "Version" %in% colnames(d)) d[1, "Version"] else "unknown"
} else NA_character_
say("shiny available : ", if (nzchar(shiny_pkg)) paste("YES, version", shiny_ver) else "NO")
say("")
say("---- P0-2: plugin directory / writability ----")
say("getwd()         : ", getwd())
say("script path     : ", self)
say("script dir      : ", self_dir)
say("writable: cwd   : ", writable(getwd()))
say("writable: script: ", writable(self_dir))
say("writable: work  : ", writable(workdir))
say("writable: temp  : ", writable(tempdir()))
say("tempdir()       : ", tempdir())
say("")
say("---- arguments TBtools passed ----")
say("n args          : ", length(args))
if (length(args)) {
  for (i in seq_along(args)) say(sprintf("  arg[%d]        : [%s]", i, args[i]))
} else {
  say("  (none)")
}
say("")
say("---- environment hints ----")
env_all <- Sys.getenv()
hit <- grep("TBTOOLS|PLUGIN|R_LIBS|R_HOME|LOCALAPPDATA|APPDATA", names(env_all),
            ignore.case = TRUE)
if (length(hit)) {
  for (k in sort(names(env_all)[hit])) say(sprintf("  %-16s: %s", k, env_all[[k]]))
} else {
  say("  (none visible)")
}
say("")
say("---- P0-1: service start ----")
port <- pick_port(port_in)
if (is.na(port)) {
  say("port            : NO FREE PORT in ", port_in, " .. ", as.integer(port_in) + 30L)
} else {
  say("port requested  : ", port_in,
      if (identical(as.character(port), as.character(port_in))) " (free)"
      else paste0(" (taken, moved to ", port, ")"))
}

app_r <- file.path(self_dir, "app.R")
say("app.R           : ", app_r, " (", if (file.exists(app_r)) "found" else "MISSING", ")")
say("open browser    : ", open_br)
say("")

started <- FALSE
statusf <- file.path(workdir, "app_status.txt")
rscript <- file.path(R.home("bin"), "Rscript.exe")
if (!is.na(port) && file.exists(app_r)) {
  unlink(statusf)
  if (identical(mode, "fg")) {
    ## FOREGROUND: block until the service stops. Same shape as the official
    ## WGCNAshiny plugin - TBtools keeps a child it can later kill by port
    ## (Maker.RshinyAppClose.trackViaPort -> taskkill /pid). Tests whether
    ## TBtools tolerates a launcher that never returns before "Start".
    say("launch mode     : fg (blocking)")
    started <- tryCatch({
      system2(rscript, c(shQuote(app_r), as.character(port), open_br, shQuote(workdir)),
              wait = TRUE)
      TRUE
    }, error = function(e) { say("spawn error    : ", conditionMessage(e)); FALSE })
  } else {
    ## BACKGROUND: `start` gives the service an independent lifetime so the
    ## launcher can return at once. A plain system2(wait = FALSE) child stays
    ## attached to this console and dies with it.
    say("launch mode     : bg (detached)")
    cmdline <- sprintf('start "" /b "%s" "%s" %d %s "%s"',
                       rscript, app_r, port, open_br, workdir)
    started <- tryCatch({
      ## shell() (not system()) goes through cmd.exe, which is what makes the
      ## `start` builtin available.
      shell(cmdline, wait = FALSE, invisible = TRUE)
      TRUE
    }, error = function(e) { say("spawn error    : ", conditionMessage(e)); FALSE })
  }
}
say("spawn returned  : ", started)

## ---- wait for the child to prove it is alive -------------------------------
## Do NOT read shiny.log here: the child holds that file open as its stdout and
## Windows refuses a second reader (Permission denied). The honest signal is a
## TCP connect on the port we just picked - it was free a moment ago, so if it
## answers now, our child is the one answering.
listening <- FALSE
if (started) {
  deadline <- Sys.time() + 15
  while (Sys.time() < deadline) {
    Sys.sleep(0.5)
    if (port_taken(port)) { listening <- TRUE; break }
  }
}
say("child listening : ", listening)
say("")

## app.R writes its own status file (it cannot rely on stdout being captured,
## and reading a file another process holds open is a Permission denied trap
## on Windows). One short write, then closed - safe to read.
tail_txt <- if (file.exists(statusf)) {
  suppressWarnings(tryCatch(readLines(statusf, warn = FALSE, encoding = "UTF-8"),
                            error = function(e) character(0)))
} else character(0)
if (length(tail_txt)) {
  say("---- app_status.txt ----")
  for (l in tail_txt) say("  ", l)
  say("")
}

if (isTRUE(listening)) {
  say("RESULT: P0-1 PASS - service is up on http://127.0.0.1:", port)
  say("        Browser should have opened. Closing this window does NOT stop it.")
} else if (started) {
  say("RESULT: P0-1 FAIL - launcher returned but the service did not come up.")
  say("        See shiny.log above.")
} else {
  say("RESULT: P0-1 INCONCLUSIVE - child process was not spawned.")
}

tryCatch({
  con <- file(out_file, open = "w", encoding = "UTF-8")
  writeLines(lines, con)
  close(con)
}, error = function(e) cat("WARN: cannot write report: ", conditionMessage(e), "\n"))
