# =============================================================================
#  verify_clean_windows.ps1 -- PanVariome / HMMER clean-machine acceptance
#
#  Purpose: run the SAME acceptance checks on a clean Windows x64 machine
#  (VM / Sandbox / freshly imaged laptop) WITHOUT any developer toolchain
#  (no Rtools, no MSYS2, no Cygwin, no Conda, no WSL, no HMMER, no MAFFT).
#
#  What it proves (and what it cannot):
#    * the packaged folder runs from an arbitrary path (Chinese + spaces)
#    * all external tools resolve INSIDE the package, never from PATH
#    * a real HMMER search (mode A and mode B) completes and produces hits
#    * no Linux ELF binaries are shipped
#    * shipped binaries match tools/windows/SHA256SUMS.txt
#    It does NOT prove license compliance -- see
#    docs/PanVariome_Third_Party_Licenses.md for that separate gate.
#
#  Usage (from an elevated-free normal PowerShell window):
#     powershell -ExecutionPolicy Bypass -File .\scripts\verify_clean_windows.ps1
#     powershell -ExecutionPolicy Bypass -File .\scripts\verify_clean_windows.ps1 `
#                -Root "D:\test\PanVariome copy" -Rscript "C:\Program Files\R\R-4.6.0\bin\Rscript.exe"
#
#  Exit code: 0 = every executed check passed, 1 = at least one FAIL,
#             2 = blocked (missing prerequisite, e.g. R not installed).
#
#  NOTE: this file is intentionally ASCII-only. Windows PowerShell 5.1 reads
#  .ps1 without BOM as ANSI; non-ASCII text here would be mangled on a clean
#  machine whose code page is not UTF-8.
# =============================================================================

param(
  [string]$Root = "",
  [string]$Rscript = "",
  [string]$WorkRoot = ""
)

$ErrorActionPreference = "Stop"
$script:Pass = 0
$script:Fail = 0
$script:Skip = 0
$script:Lines = New-Object System.Collections.Generic.List[string]

function Say([string]$msg) {
  Write-Host $msg
  $script:Lines.Add($msg)
}
function Check([string]$label, [bool]$cond, [string]$extra = "") {
  if ($cond) { $script:Pass++; Say ("  [PASS] " + $label + " " + $extra) }
  else       { $script:Fail++; Say ("  [FAIL] " + $label + " " + $extra) }
}
function Skip([string]$label, [string]$why) {
  $script:Skip++; Say ("  [SKIP] " + $label + " (" + $why + ")")
}

# ---------------------------------------------------------------- locate root
if (-not $Root -or $Root -eq "") { $Root = (Get-Location).Path }
if (-not (Test-Path (Join-Path $Root "global.R"))) {
  Say "FATAL: not a PanVariome folder (global.R not found): $Root"
  exit 2
}
$Root = (Resolve-Path $Root).Path
Say "PanVariome clean-machine acceptance"
Say ("time      : " + (Get-Date -Format "yyyy-MM-dd HH:mm:ss"))
Say ("root      : " + $Root)
Say ("os        : " + (Get-CimInstance Win32_OperatingSystem).Caption + " / " + $env:PROCESSOR_ARCHITECTURE)
Say ("RAM       : " + [math]::Round((Get-CimInstance Win32_ComputerSystem).TotalPhysicalMemory/1GB,1) + " GB")
Say ("=" * 78)

# ---------------------------------------------------------------- steps 1..3
Say ""
Say "---- 1. Package structure ----"
$need = @(
  "global.R", "ui.R", "server.R", "run_app.R",
  "R\external_tools.R", "R\hmmer_family.R", "R\hmmer_task.R", "R\hmmer_module.R",
  "scripts\hmmer_worker.R",
  "tools\windows\hmmer\bin\hmmsearch.exe",
  "tools\windows\hmmer\bin\hmmbuild.exe",
  "tools\windows\mafft\usr\bin\bash.exe",
  "tools\windows\mafft\usr\bin\pv_mafft",
  "tests\test_stageH_portable.R"
)
foreach ($f in $need) {
  Check ("exists: " + $f) (Test-Path (Join-Path $Root $f))
}

Say ""
Say "---- 2. No Linux ELF binaries shipped ----"
$elf = @()
Get-ChildItem (Join-Path $Root "tools") -Recurse -File -ErrorAction SilentlyContinue | ForEach-Object {
  $fs = [System.IO.File]::OpenRead($_.FullName)
  try {
    $buf = New-Object byte[] 4
    $n = $fs.Read($buf, 0, 4)
    if ($n -eq 4 -and $buf[0] -eq 0x7F -and $buf[1] -eq 0x45 -and $buf[2] -eq 0x4C -and $buf[3] -eq 0x46) {
      $elf += $_.FullName
    }
  } finally { $fs.Close() }
}
Check "no ELF in tools/" ($elf.Count -eq 0) ("found=" + $elf.Count)
foreach ($e in $elf) { Say ("      ELF: " + $e) }

Say ""
Say "---- 3. Shipped binaries match SHA256SUMS.txt ----"
$sumFile = Join-Path $Root "tools\windows\SHA256SUMS.txt"
if (-not (Test-Path $sumFile)) {
  Skip "sha256 manifest" "tools\windows\SHA256SUMS.txt missing"
} else {
  $bad = 0; $n = 0
  Get-Content $sumFile | ForEach-Object {
    $line = $_.Trim()
    if ($line -eq "" -or $line.StartsWith("#")) { return }
    $parts = $line -split "\s+"
    if ($parts.Count -lt 2) { return }
    $want = $parts[0].ToLower()
    $rel  = $line.Substring($parts[0].Length).Trim()
    $full = Join-Path $Root ($rel -replace "/", "\")
    if (-not (Test-Path $full)) { $bad++; Say ("      missing: " + $rel); return }
    $n++
    $got = (Get-FileHash $full -Algorithm SHA256).Hash.ToLower()
    if ($got -ne $want) { $bad++; Say ("      mismatch: " + $rel) }
  }
  Check ("all " + $n + " files match the manifest") ($bad -eq 0) ("checked=" + $n + " bad=" + $bad)
}

# ---------------------------------------------------------------- R runtime
Say ""
Say "---- 4. R runtime ----"
if (-not $Rscript -or $Rscript -eq "") {
  $cmd = Get-Command Rscript.exe -ErrorAction SilentlyContinue
  if ($cmd) { $Rscript = $cmd.Source }
}
if (-not $Rscript -or -not (Test-Path $Rscript)) {
  foreach ($c in @("C:\Program Files\R\R-4.6.0\bin\Rscript.exe",
                   "C:\Program Files\R\R-4.6.1\bin\Rscript.exe",
                   "C:\Program Files\R\R-4.5.0\bin\Rscript.exe")) {
    if (Test-Path $c) { $Rscript = $c; break }
  }
}
if (-not $Rscript -or -not (Test-Path $Rscript)) {
  Say "BLOCKED: Rscript.exe not found. Install R 4.6.x for Windows x64 and re-run,"
  Say "         or pass -Rscript <path>."
  Say ""
  Say ("RESULT: PASS=" + $script:Pass + " FAIL=" + $script:Fail + " SKIP=" + $script:Skip)
  Say "STATUS: BLOCKED (R not installed)"
  exit 2
}
Say ("  Rscript  : " + $Rscript)
$rver = & $Rscript -e "cat(R.version.string)"
Say ("  version  : " + $rver)

$pkgs = & $Rscript -e "p<-c('shiny','bslib','DT','ggplot2','jsonlite','data.table','readr','dplyr'); cat(paste(p, sapply(p, requireNamespace, quietly=TRUE), sep='=', collapse=' '))"
Say ("  packages : " + $pkgs)
$miss = @()
foreach ($kv in ($pkgs -split " ")) {
  $p = $kv -split "="
  if ($p[1] -ne "TRUE") { $miss += $p[0] }
}
Check "runtime packages present" ($miss.Count -eq 0) ("missing=" + ($miss -join ","))

# ------------------------------------------------- PATH-cleared acceptance run
Say ""
Say "---- 5. Acceptance run with PATH reduced to System32 only ----"
$outDir = if ($WorkRoot -and $WorkRoot -ne "") { $WorkRoot } else { Join-Path $env:TEMP ("pv_clean_" + (Get-Date -Format "yyyyMMdd_HHmmss")) }
New-Item -ItemType Directory -Force -Path $outDir | Out-Null
$env:PV_H_TEST_ROOT = $outDir
Say ("  work dir : " + $outDir)

$savedPath = $env:PATH
try {
  $env:PATH = "C:\Windows\System32;C:\Windows"
  Say ("  child PATH: " + $env:PATH)
  # A real HMMER-only health check first (fast, isolates tool problems).
  # NOTE 1: pv_check_external_tools() returns a data.frame whose verdict is in
  #         attr(x,"all_ok") and whose versions are in column $detected_version.
  #         Reading $ok / $hmmer$version silently yields FALSE / NA.
  # NOTE 2: single-quoted here-string so PowerShell does NOT interpolate $t /
  #         $detected_version (that would blank out the R code).
  $rprobe = @'
setwd(commandArgs(TRUE)[1]); Sys.setenv(PV_ROOT=getwd()); source('R/external_tools.R', encoding='UTF-8'); t<-pv_check_external_tools(deep=TRUE); cat('HEALTH|', isTRUE(attr(t,'all_ok')), '|', t$detected_version[t$tool=='hmmer'], '|', t$detected_version[t$tool=='mafft'], sep='')
'@
  $health = & $Rscript -e $rprobe --args $Root 2>&1
  Say ("  health   : " + ($health -join " "))
  $hline = ($health | Where-Object { $_ -like "HEALTH|*" } | Select-Object -First 1)
  $hok = $false
  if ($hline) { $hok = (($hline -split "\|")[1] -eq "TRUE") }
  Check "health check passes with empty PATH" $hok $hline

  # Full portable test suite (copies the folder, runs mode A/B with real tools).
  # The suite prints an ASCII "SUMMARY: pass=.. fail=.." line on purpose:
  # this script must stay pure ASCII, so it cannot regex a Chinese summary line.
  $log = Join-Path $outDir "stageH_from_vm.txt"
  & $Rscript (Join-Path $Root "tests\test_stageH_portable.R") *> $log
  $txt = Get-Content $log -Raw -ErrorAction SilentlyContinue
  if ($txt -match "SUMMARY: pass=(\d+) fail=(\d+) skip=(\d+) blocked=(\d+)") {
    $p = [int]$Matches[1]; $f = [int]$Matches[2]; $s = [int]$Matches[3]; $b = [int]$Matches[4]
    Check "portable suite: 0 failures" ($f -eq 0) ("pass=$p fail=$f skip=$s blocked=$b")
  } else {
    Check "portable suite produced a summary line" $false "see $log"
  }
  Say ("  log      : " + $log)
} finally {
  $env:PATH = $savedPath
  Remove-Item Env:\PV_H_TEST_ROOT -ErrorAction SilentlyContinue
}

# ---------------------------------------------------------------- verdict
Say ""
Say ("RESULT: PASS=" + $script:Pass + " FAIL=" + $script:Fail + " SKIP=" + $script:Skip)
if ($script:Fail -gt 0) {
  Say "STATUS: FAIL (see lines marked [FAIL])"
  $res = Join-Path $outDir "clean_windows_result.txt"
  $script:Lines | Set-Content -Path $res -Encoding UTF8
  Say ("report   : " + $res)
  exit 1
}
Say "STATUS: PASS (technical acceptance on this machine)"
Say ""
Say "Reminder: this is TECHNICAL acceptance only."
Say "License / redistribution review is a SEPARATE gate:"
Say "  docs\PanVariome_Third_Party_Licenses.md"
$res = Join-Path $outDir "clean_windows_result.txt"
$script:Lines | Set-Content -Path $res -Encoding UTF8
Say ("report   : " + $res)
exit 0
