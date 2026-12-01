<#
.SYNOPSIS
  Launch EnzyStab V1 locally on Windows (FastAPI + SQLite WAL Worker + Next.js UI).
.PARAMETER OfflineDemo
  Enable zero-network Offline Demo Mode using artifacts/demo_fixtures (default: $true).
#>
param(
    [switch]$OfflineDemo = $true,
    [switch]$DevFrontend = $false
)

$ErrorActionPreference = "Stop"
$Root = Split-Path -Parent $PSScriptRoot
Set-Location $Root

if ($OfflineDemo) {
    $env:ENZYSTAB_OFFLINE_DEMO = "true"
    Write-Host "[EnzyStab] Offline Demo Mode ENABLED (zero external biological API calls)." -ForegroundColor Cyan
} else {
    $env:ENZYSTAB_OFFLINE_DEMO = "false"
    Write-Host "[EnzyStab] Live Network Resolution Mode ENABLED." -ForegroundColor Yellow
}

$env:PYTHONUNBUFFERED = "1"
$apiProc = $null
$workerProc = $null
$feProc = $null

try {
    Write-Host "[1/3] Starting FastAPI backend on http://127.0.0.1:8000 ..."
    $apiProc = Start-Process -FilePath "python" -ArgumentList "-m", "uvicorn", "backend.app.main:app", "--host", "127.0.0.1", "--port", "8000" -PassThru -NoNewWindow

    Write-Host "[2/3] Starting SQLite WAL background scan worker ..."
    $workerProc = Start-Process -FilePath "python" -ArgumentList "-m", "backend.app.workers.scan_worker", "--poll-interval", "1.0" -PassThru -NoNewWindow

    Write-Host "[3/3] Starting Next.js UI on http://127.0.0.1:3000 ..."
    $feCmd = if ($DevFrontend -or -not (Test-Path "frontend\.next")) { "dev" } else { "start" }
    $feProc = Start-Process -FilePath "cmd.exe" -ArgumentList "/c", "npm --prefix frontend run $feCmd" -PassThru -NoNewWindow

    Write-Host "`nEnzyStab V1 running! Open http://localhost:3000 (API docs: http://127.0.0.1:8000/docs). Press Ctrl+C to stop." -ForegroundColor Green
    Wait-Process -Id $apiProc.Id
}
finally {
    Write-Host "`nShutting down EnzyStab services..." -ForegroundColor Yellow
    foreach ($p in @($feProc, $workerProc, $apiProc)) {
        if ($null -ne $p -and -not $p.HasExited) {
            Stop-Process -Id $p.Id -Force -ErrorAction SilentlyContinue
        }
    }
}
