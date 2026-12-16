# Independent stages in console kernels; all output stays in this folder.
param([string]$Kernel = $env:BMHV_WOLFRAM)
$ErrorActionPreference = 'Stop'
if (-not $Kernel) { $Kernel = 'math' }
$stages = @(
    @{ File = 'validate_integrals.wl'; Result = 'integrals' },
    @{ File = 'calculate.wl'; Result = 'momentum' },
    @{ File = 'compare.wl'; Result = 'comparison' }
)
foreach ($stage in $stages) {
    Write-Output "Running $($stage.File)"
    $stageStarted = [DateTime]::UtcNow
    & $Kernel -noinit -noprompt -script (Join-Path $PSScriptRoot "src/$($stage.File)")
    if ($LASTEXITCODE -ne 0) { throw "Stage $($stage.File) failed: $LASTEXITCODE" }
    $checkPath = Join-Path $PSScriptRoot "out/$($stage.Result)_checks.json"
    if (-not (Test-Path -LiteralPath $checkPath)) { throw "Missing report: $checkPath" }
    if ((Get-Item -LiteralPath $checkPath).LastWriteTimeUtc -lt $stageStarted) {
        throw "No fresh report for $($stage.File)."
    }
    $checks = Get-Content -LiteralPath $checkPath -Raw -Encoding UTF8 | ConvertFrom-Json
    if ($checks.AllPassed -ne $true) { throw "Checks failed for $($stage.File)." }
}
