# Assemble the existing symbolic inputs and the refined endpoint numerical inputs.
# Raw traces, reductions and quadrature are separate reproduce.py stages.
$ErrorActionPreference = 'Stop'
$taskRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '../../..')).Path
$pythonPath = if ($env:BMHV_PYTHON) { $env:BMHV_PYTHON } else { 'python' }
Push-Location -LiteralPath $taskRoot
try {
    & $pythonPath -B script/reproduce.py --run assembly
    if ($LASTEXITCODE -ne 0) {
        throw "Static assembly stopped with exit $LASTEXITCODE; see the missing-input or stage diagnostic above."
    }
} finally {
    Pop-Location
}
