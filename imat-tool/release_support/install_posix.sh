#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
echo "iMAT-Extended source setup: creates/uses .venv and pinned dependencies."
read -r -p "Continue? [y/N] " answer
[[ "$answer" == [yY] ]] || exit 1
command -v python3.10 >/dev/null || { echo "Install Python 3.10 first."; exit 1; }
exec python3.10 imat_gui.py "$@"
