#!/usr/bin/env bash
set -euo pipefail
src="$1"; out="$2"; here="$(cd "$(dirname "$0")" && pwd)"
PYTHON="${PYTHON:-python3}"
"$PYTHON" "$here/optimize_spatial_selection.py" --input "$src" --out "$out"
"$PYTHON" "$here/optimize_spatial_selection.py" --input "$src" --out "$out/sweep_80" --budgets 50 --retention .8
"$PYTHON" "$here/optimize_spatial_selection.py" --input "$src" --out "$out/sweep_95" --budgets 50 --retention .95
"$PYTHON" "$here/summarize_sweep.py" "$out" "$out/sweep_80" "$out/sweep_95"
"$PYTHON" "$here/plot_spatial_selection.py" "$out" "$src"
"$PYTHON" "$here/verify_spatial_selection.py" "$out"
