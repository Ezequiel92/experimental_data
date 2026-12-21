#!/usr/bin/env bash
# Run read_ecsv.py in a local virtual environment with astropy.
#
# The venv is rebuilt whenever its Python can't import astropy.
#
# Usage: ./run.sh [input_folder] [output_folder]
# Defaults: ./ECSVs -> ./CSVs

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

VENV=.venv
PY="$VENV/bin/python"

if ! "$PY" -c "import astropy" &>/dev/null; then
    echo "Setting up $VENV ..."
    rm -rf "$VENV"
    python3 -m venv "$VENV"
    "$PY" -m pip install --quiet --upgrade pip astropy
fi

"$PY" read_ecsv.py "${1:-./ECSVs}" "${2:-./CSVs}"
