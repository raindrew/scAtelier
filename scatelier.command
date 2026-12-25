#!/bin/bash
set -eu

PROJECT_DIR="$(dirname "${BASH_SOURCE[0]}")"
cd "$PROJECT_DIR"
PROJECT_DIR="$PWD"

if [[ -n "${SCATELIER_PYTHON:-}" ]]; then
    PYTHON_BIN="$SCATELIER_PYTHON"
elif [[ -x "$PROJECT_DIR/.venv/bin/python" ]]; then
    PYTHON_BIN="$PROJECT_DIR/.venv/bin/python"
elif [[ -x "$HOME/miniconda3/bin/python3" ]]; then
    PYTHON_BIN="$HOME/miniconda3/bin/python3"
else
    PYTHON_BIN="$(command -v python3)"
fi

export PYTHONPATH="$PROJECT_DIR/src${PYTHONPATH:+:$PYTHONPATH}"
exec "$PYTHON_BIN" -m scatelier.gui.app
