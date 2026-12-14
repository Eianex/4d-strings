# Windows setup. Installs EVERYTHING inside ./local (never globally):
#   local/.venv   Python virtual environment with requirements-dev.txt + this package (editable)
#   local/elan    Lean version manager + the toolchain pinned in lean/lean-toolchain
# Usage (from repo root):   .\scripts\setup.ps1            # Python + Lean
#                           .\scripts\setup.ps1 -Mathlib   # also download prebuilt Mathlib (~GBs)
# If scripts are blocked:   powershell -ExecutionPolicy Bypass -File .\scripts\setup.ps1
param([switch]$Mathlib)
$ErrorActionPreference = 'Stop'

# Run a native command; fail on non-zero exit code (stderr progress output is not an error).
# Uses raw $args (no param block) so flags like -e / -m are passed through, not bound by PowerShell.
function Invoke-Checked {
    $Exe = $args[0]
    $Arguments = @($args | Select-Object -Skip 1)   # always an array, even for one argument
    $prev = $ErrorActionPreference
    $ErrorActionPreference = 'Continue'
    try { & $Exe @Arguments 2>&1 | ForEach-Object { "$_" } } finally { $ErrorActionPreference = $prev }
    if ($LASTEXITCODE -ne 0) { throw "'$Exe $Arguments' failed with exit code $LASTEXITCODE" }
}

$Root  = Split-Path -Parent $PSScriptRoot
$Local = Join-Path $Root 'local'
$Venv  = Join-Path $Local '.venv'
$Elan  = Join-Path $Local 'elan'

# --- Python ---------------------------------------------------------------
$Py = Join-Path $Venv 'Scripts\python.exe'
if (-not (Test-Path $Py)) { Invoke-Checked python -m venv $Venv }
Invoke-Checked $Py -m pip install --upgrade pip
Invoke-Checked $Py -m pip install -r (Join-Path $Root 'requirements-dev.txt') -e $Root

# --- Lean (elan) ----------------------------------------------------------
$env:ELAN_HOME = $Elan
if (-not (Test-Path (Join-Path $Elan 'bin\elan.exe'))) {
    $Dl = Join-Path $Local 'downloads'
    New-Item -ItemType Directory -Force $Dl | Out-Null
    $Zip = Join-Path $Dl 'elan.zip'
    Invoke-WebRequest 'https://github.com/leanprover/elan/releases/latest/download/elan-x86_64-pc-windows-msvc.zip' -OutFile $Zip
    Expand-Archive $Zip -DestinationPath $Dl -Force
    Invoke-Checked (Join-Path $Dl 'elan-init.exe') -y --no-modify-path --default-toolchain none
}
$env:PATH = (Join-Path $Elan 'bin') + ';' + $env:PATH

Push-Location (Join-Path $Root 'lean')
try {
    Invoke-Checked lake --version      # installs the toolchain pinned in lean/lean-toolchain
    if ($Mathlib) { Invoke-Checked lake exe cache get }
} finally { Pop-Location }

Write-Host "`nDone. In each new shell run:  . .\scripts\env.ps1"
