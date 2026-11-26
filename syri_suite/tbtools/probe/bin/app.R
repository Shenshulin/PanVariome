## =============================================================================
##  app.R  --  minimal Shiny page for the TBtools P0 probe
##
##  Started by probe.R as a DETACHED child (cmd `start /b`):
##      Rscript app.R <port> <open_browser> <workdir>
##
##  Its only job: prove that a long-running Shiny service can be spawned from a
##  TBtools plugin and reached from the browser. No PanVariome code involved.
##
##  Pure ASCII English on purpose (see probe.R header).
## =============================================================================

args <- commandArgs(trailingOnly = TRUE)
port <- suppressWarnings(as.integer(if (length(args) >= 1) args[1] else 7800))
if (is.na(port)) port <- 7800L
open_br <- if (length(args) >= 2) args[2] else "1"
workdir <- if (length(args) >= 3 && nzchar(args[3])) args[3] else "."

## Status file: the launcher cannot read our stdout (we own it), so we leave a
## short note it can safely read back.
statusf <- file.path(workdir, "app_status.txt")
say <- function(...) {
  ## cat(..., append=) - writeLines() has no append argument, and wrapping a
  ## wrong call in tryCatch turns the whole status file into a silent no-op.
  tryCatch(cat(paste0(...), "\n", sep = "", file = statusf, append = TRUE),
           error = function(e) NULL)
  invisible(NULL)
}
say("time    : ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
say("pid     : ", Sys.getpid())
say("port    : ", port)
say("R       : ", R.version.string)
say("rlang   : loaded=", "rlang" %in% loadedNamespaces())

suppressPackageStartupMessages(library(shiny))
say("state   : shiny ", as.character(packageVersion("shiny")), " loaded")

ui <- fluidPage(
  tags$head(tags$style(HTML("
    body { font-family: -apple-system, Segoe UI, Roboto, sans-serif; }
    .kv { font-family: Consolas, monospace; font-size: 13px; }
    .ok { color: #1a7f37; font-weight: 600; }
  "))),
  titlePanel("TBtools plugin probe - PASS if you can read this"),
  fluidRow(
    column(7,
      h4("Runtime"),
      div(class = "kv", verbatimTextOutput("info")),
      hr(),
      h4("A plot, to prove the graphics device works"),
      plotOutput("p", height = "240px")
    ),
    column(5,
      h4("What this proves"),
      tags$ul(
        tags$li("A Shiny service can be spawned from a TBtools plugin."),
        tags$li("The launcher returns immediately (no blocking)."),
        tags$li("The browser can reach 127.0.0.1."),
        tags$li("R graphics work inside the plugin runtime.")
      ),
      hr(),
      actionButton("stop", "Stop service (port release test)", class = "btn-warning"),
      p(style = "margin-top:12px; color:#666;",
        "Click it, then check that the port is released and can be reused.")
    )
  )
)

server <- function(input, output, session) {
  output$info <- renderText({
    paste(
      sprintf("R version   : %s", R.version.string),
      sprintf("R.home()    : %s", R.home()),
      sprintf("shiny       : %s", as.character(packageVersion("shiny"))),
      sprintf("PID         : %d", Sys.getpid()),
      sprintf("port        : %d", port),
      sprintf("getwd()     : %s", getwd()),
      sprintf("tempdir()   : %s", tempdir()),
      sprintf("started at  : %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
      sep = "\n"
    )
  })

  output$p <- renderPlot({
    barplot(c(Structural = 5, Query = 3, Pangenome = 8, Ortholog = 4),
            col = "#4a7ebb", border = NA, las = 1,
            main = "Base graphics inside the plugin", ylab = "units")
  })

  observeEvent(input$stop, {
    say("state   : stop requested from the page")
    stopApp()
  })
}

res <- tryCatch({
  shiny::runApp(
    shinyApp(ui, server),
    port = port,
    host = "127.0.0.1",
    launch.browser = identical(open_br, "1")
  )
  "state   : exited cleanly (stopApp)"
}, error = function(e) {
  paste("state   : ERROR", conditionMessage(e))
})
say(res)
