# Build MCScanX Windows executables (MinGW-w64) without touching the original source.
#
# Usage:
#   powershell -ExecutionPolicy Bypass -File scripts\build_mcscanx_windows.ps1
#   powershell -ExecutionPolicy Bypass -File scripts\build_mcscanx_windows.ps1 -Source "D:\path\MCScanX-1.0.0"

param(
    [string]$Source = "D:\BAHD_gene_family\MCScanX-1.0.0",
    [string]$Toolchain = "C:\rtools45\x86_64-w64-mingw32.static.posix\bin",
    [string]$OutDir = ""
)

$ErrorActionPreference = "Stop"
$Root = Split-Path -Parent (Split-Path -Parent $MyInvocation.MyCommand.Path)
if (-not $OutDir) { $OutDir = Join-Path $Root "external_tools\mcscanx" }
$Work = Join-Path $Root "build\mcscanx_build"

if (-not (Test-Path $Source)) { throw "MCScanX source not found: $Source" }
$Gxx = Join-Path $Toolchain "g++.exe"
if (-not (Test-Path $Gxx)) { throw "g++ not found: $Gxx" }

Write-Host "[mcscanx] source: $Source"
Write-Host "[mcscanx] work:   $Work"
if (Test-Path $Work) { Remove-Item $Work -Recurse -Force }
New-Item -ItemType Directory -Path $Work -Force | Out-Null

Copy-Item (Join-Path $Source "*") $Work -Recurse -Force

$Msa = Join-Path $Work "msa.cc"
$Raw = [System.IO.File]::ReadAllText($Msa)
$Patched = $Raw.Replace("mkdir(html_fn,S_IRWXU|S_IRGRP|S_IXGRP);", "mkdir(html_fn);")
if ($Patched -eq $Raw) { throw "mkdir patch target not found in msa.cc (already patched?)" }
[System.IO.File]::WriteAllText($Msa, $Patched, (New-Object System.Text.UTF8Encoding($false)))
Write-Host "[mcscanx] patched msa.cc (mkdir 1-arg)"

$env:PATH = "$Toolchain;$env:PATH"

function Build-One {
    param([string]$Name, [string[]]$Sources)
    Write-Host "[mcscanx] compiling $Name.exe"
    Push-Location $Work
    try {
        & $Gxx -O2 @Sources "-o" "$Name.exe"
        if ($LASTEXITCODE -ne 0) { throw "compile failed: $Name (exit $LASTEXITCODE)" }
    } finally {
        Pop-Location
    }
    if (-not (Test-Path (Join-Path $Work "$Name.exe"))) { throw "missing output: $Name.exe" }
}

Build-One -Name "MCScanX" -Sources @(
    "struct.cc", "mcscan.cc", "read_data.cc", "out_utils.cc",
    "dagchainer.cc", "msa.cc", "permutation.cc"
)
Build-One -Name "duplicate_gene_classifier" -Sources @(
    "struct.cc", "dup_classifier.cc", "read_data.cc", "out_utils.cc",
    "dagchainer.cc", "cls.cc", "permutation.cc"
)

if (-not (Test-Path $OutDir)) { New-Item -ItemType Directory -Path $OutDir -Force | Out-Null }
foreach ($Name in @("MCScanX", "duplicate_gene_classifier")) {
    $Src = Join-Path $Work "$Name.exe"
    $Dst = Join-Path $OutDir "$Name.exe"
    Copy-Item $Src $Dst -Force
    $Hash = (Get-FileHash $Dst -Algorithm SHA256).Hash.ToLower()
    $Size = (Get-Item $Dst).Length
    Write-Host ("[mcscanx] {0}.exe  {1,10} bytes  sha256={2}" -f $Name, $Size, $Hash)
}
Write-Host "[mcscanx] done -> $OutDir"
