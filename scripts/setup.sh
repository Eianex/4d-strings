#!/usr/bin/env bash
# Linux / macOS setup. Installs EVERYTHING inside ./local (never globally):
#   local/.venv   Python virtual environment with requirements-dev.txt + this package (editable)
#   local/elan    Lean version manager + the toolchain pinned in lean/lean-toolchain
# Usage (from repo root):  ./scripts/setup.sh            # Python + Lean
#                          ./scripts/setup.sh --mathlib  # also download prebuilt Mathlib (~GBs)
# On Windows use scripts/setup.ps1 instead.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
LOCAL="$ROOT/local"
VENV="$LOCAL/.venv"
export ELAN_HOME="$LOCAL/elan"

case "$(uname -s)" in MINGW*|MSYS*|CYGWIN*)
  echo "Windows detected: run scripts/setup.ps1 from PowerShell instead." >&2; exit 1;;
esac

# --- Python
[ -x "$VENV/bin/python" ] || python3 -m venv "$VENV"
"$VENV/bin/python" -m pip install --upgrade pip
"$VENV/bin/python" -m pip install -r "$ROOT/requirements-dev.txt" -e "$ROOT"

# --- Lean (elan)
if [ ! -x "$ELAN_HOME/bin/elan" ]; then
  curl -sSfL https://raw.githubusercontent.com/leanprover/elan/master/elan-init.sh \
    | sh -s -- -y --no-modify-path --default-toolchain none
fi
export PATH="$ELAN_HOME/bin:$PATH"
cd "$ROOT/lean"
lake --version   # installs the toolchain pinned in lean/lean-toolchain
if [ "${1:-}" = "--mathlib" ]; then lake exe cache get; fi

echo; echo "Done. In each new shell run:  source scripts/env.sh"
