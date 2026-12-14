# Dot-source in every new PowerShell session:   . .\scripts\env.ps1
# Activates local/.venv and puts the local Lean toolchain (local/elan) on PATH.
$Root  = Split-Path -Parent $PSScriptRoot
$Local = Join-Path $Root 'local'

$env:ELAN_HOME = Join-Path $Local 'elan'
$env:PATH = (Join-Path $env:ELAN_HOME 'bin') + ';' + $env:PATH
$env:PIP_REQUIRE_VIRTUALENV = 'true'   # refuse pip installs outside a venv

. (Join-Path $Local '.venv\Scripts\Activate.ps1')
