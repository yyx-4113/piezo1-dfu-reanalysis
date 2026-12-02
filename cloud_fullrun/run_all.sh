#!/usr/bin/env bash
# One-command cloud full run of the Piezo1/DFU reanalysis.
# Usage:  bash run_all.sh
# Skip pip install (e.g. inside a prebuilt image):  SKIP_PIP_INSTALL=1 bash run_all.sh
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYTHON="${PYTHON:-python}"

echo "=== Piezo1/DFU cloud full run ==="
echo "Script dir : $HERE"
echo "Python     : $PYTHON"

if [[ "${SKIP_PIP_INSTALL:-0}" != "1" ]]; then
  echo "=== Installing pinned dependencies ==="
  "$PYTHON" -m pip install -r "$HERE/requirements.txt"
fi

echo "=== Preflight ==="
"$PYTHON" "$HERE/preflight.py"

STEPS=(
  "b1_01_load_qc.py"
  "b1_02_piezo1_quantify.py"
  "b2_01_load_qc.py"
  "b2_02_fibroblast_senescence.py"
  "b2_03_sensitivity.py"
  "b3_01_ligand_receptor.py"
  "b4_01_figures.py"
)

for step in "${STEPS[@]}"; do
  echo ""
  echo "=== $step ==="
  "$PYTHON" "$HERE/scripts/$step"
done

echo ""
echo "=== ALL DONE ==="
echo "Outputs: $(cd "$HERE" && python -c 'import config; print(config.OUTPUT_DIR)')"
