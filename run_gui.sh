#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

if [[ -d "venv" && -f "venv/bin/activate" ]]; then
  # shellcheck disable=SC1091
  source "venv/bin/activate"
fi

python -m src.gui_app

