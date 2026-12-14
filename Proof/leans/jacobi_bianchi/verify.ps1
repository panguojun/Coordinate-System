# verify.ps1 — compile check for JacobiBianchi.lean
# Compile with Lean 4.30.0, check exit code, scan for sorry/admit, count theorems.

$ErrorActionPreference = "Stop"
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$file = Join-Path $here "JacobiBianchi.lean"

$lean = "D:\Research\Tools\_lean_downloads\lean430\lean-4.30.0-windows\bin\lean.exe"
if (-not (Test-Path $lean)) {
    $lean = Join-Path $env:USERPROFILE ".elan\bin\lean.exe"
}
if (-not (Test-Path $lean)) {
    $lean = "D:\Research\Lean\lean_viewer\dist\win-unpacked\resources\lean\bin\lean.exe"
}
if (-not (Test-Path $lean)) { throw "Lean compiler not found." }

Write-Host "lean  : $lean"
Write-Host "file  : $file"
Write-Host "---- compile ----"
& $lean $file
if ($LASTEXITCODE -ne 0) { throw "Compilation failed (exit $LASTEXITCODE)." }

$src = Get-Content -LiteralPath $file -Raw
if ($src -match '(?m)^\s*sorry\b' -or $src -match '(?m)^\s*admit\b') {
    throw "Found sorry/admit in the file."
}

$theorems = ([regex]::Matches($src, '(?m)^(?:private\s+)?theorem\s+')).Count
Write-Host ("---- {0} theorems, no sorry, exit 0 ----" -f $theorems)
