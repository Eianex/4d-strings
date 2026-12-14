# Source in every new shell:   source scripts/env.sh
# Activates local/.venv and puts the local Lean toolchain (local/elan) on PATH.
_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")/.." && pwd)"
export ELAN_HOME="$_ROOT/local/elan"
export PATH="$ELAN_HOME/bin:$PATH"
export PIP_REQUIRE_VIRTUALENV=true   # refuse pip installs outside a venv
if [ -f "$_ROOT/local/.venv/bin/activate" ]; then
  . "$_ROOT/local/.venv/bin/activate"
else
  . "$_ROOT/local/.venv/Scripts/activate"   # Git Bash on Windows
fi
unset _ROOT
