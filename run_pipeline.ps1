$ErrorActionPreference = "Stop"
Set-Location $PSScriptRoot
if (-not (Test-Path ".\.venv\Scripts\python.exe")) {
    Write-Host "Virtual environment missing. Running setup_env.ps1 first."
    & .\setup_env.ps1
}
& .\.venv\Scripts\python.exe .\py\run_pipeline.py
