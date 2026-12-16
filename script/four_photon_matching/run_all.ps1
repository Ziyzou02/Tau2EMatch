# Run each matching stage in a fresh Wolfram kernel.
param([string]$Kernel = $env:BMHV_WOLFRAM)
$ErrorActionPreference = 'Stop'
if (-not $Kernel) { $Kernel = 'math' }
$taskRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '../..')).Path
Push-Location -LiteralPath $taskRoot
try {
    foreach ($stage in @('constant_field.wl', 'dipole.wl', 'contact.wl', 'assemble.wl')) {
        Write-Output "Running $stage"
        & $Kernel -noinit -noprompt -script (Join-Path $PSScriptRoot $stage)
        if ($LASTEXITCODE -ne 0) { throw "Stage $stage failed with exit $LASTEXITCODE." }
    }
} finally {
    Pop-Location
}
