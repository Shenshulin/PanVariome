## =============================================================================
##  run_app.R  --  PanVariome 在线版启动入口
## =============================================================================

## ---- 库路径兜底 -------------------------------------------------------------
## 精简 shell / 计划任务里常常没有 LOCALAPPDATA，此时 R 的默认用户库会退化成
## "/R/win-library/4.6" 这种无效路径，library(shiny) 直接报 no package called。
## 这里按 LOCALAPPDATA -> USERPROFILE 的顺序兜底把用户库补进 .libPaths()。
local({
  base <- Sys.getenv("LOCALAPPDATA")
  if (!nzchar(base)) base <- file.path(Sys.getenv("USERPROFILE"), "AppData", "Local")
  ver  <- paste0(R.version$major, ".", strsplit(R.version$minor, "\\.")[[1]][1])
  cand <- file.path(base, "R", "win-library", ver)
  if (dir.exists(cand) && !(cand %in% .libPaths())) {
    .libPaths(c(cand, .libPaths()))
  }
})

port   <- as.integer(Sys.getenv("GB_PORT", "7800"))
host   <- Sys.getenv("GB_HOST", "127.0.0.1")
launch <- !nzchar(Sys.getenv("GB_NO_BROWSER"))

cat("PanVariome Online · structural variation + pangenome\n")
cat("  目录:", normalizePath("."), "\n")
cat("  地址:", sprintf("http://%s:%d", host, port), "\n")
cat("  库路径:", .libPaths()[1], "\n")

shiny::runApp(".", host = host, port = port, launch.browser = launch)
