#!/usr/bin/env bash
# Assemble local analysis scripts, summary CSVs, and publication figures into
# a clean GitHub + Zenodo deposit directory and release archive.
set -euo pipefail

SRC_ROOT="${HOME}/olfaction_reanalysis"
REPO_DIR="$(cd "$(dirname "$0")" && pwd)"

echo "=== 1. Copying analysis scripts ==="
mkdir -p "${REPO_DIR}/scripts"
cp -v "${SRC_ROOT}"/scripts/*.py "${REPO_DIR}/scripts/" || true

echo "=== 2. Copying summary CSV tables (excluding raw data) ==="
mkdir -p "${REPO_DIR}/results"
if [ -d "${SRC_ROOT}/results" ]; then
  rsync -av --include="*/" --include="*.csv" --include="*.xlsx" --exclude="*" "${SRC_ROOT}/results/" "${REPO_DIR}/results/"
fi

echo "=== 3. Copying publication figures (PDF/PNG) ==="
mkdir -p "${REPO_DIR}/figures"
if [ -d "${SRC_ROOT}/figures" ]; then
  rsync -av --include="*.pdf" --include="*.png" --exclude="*" "${SRC_ROOT}/figures/" "${REPO_DIR}/figures/"
fi

echo "=== 4. Compiling multi-sheet Supplementary_Data_Tables.xlsx ==="
if [ -f "${REPO_DIR}/scripts/11_compile_supplementary_excel.py" ]; then
  python3 "${REPO_DIR}/scripts/11_compile_supplementary_excel.py" || echo "Warning: Excel compilation skipped (run inside conda env)."
  cp -v "${SRC_ROOT}/results/Supplementary_Data_Tables.xlsx" "${REPO_DIR}/results/" 2>/dev/null || true
fi

echo "=== 5. Checking for accidental personal paths or oversized files (>25 MB) ==="
find "${REPO_DIR}" -type f -size +25M -print
grep -rn "/Users/" "${REPO_DIR}/scripts" || echo "No hardcoded /Users/ paths found."

echo "=== 6. Creating Zenodo release ZIP ==="
ARCHIVE_NAME="olfaction_npy_insr_v1.0.0_zenodo.zip"
cd "$(dirname "${REPO_DIR}")"
zip -r "${ARCHIVE_NAME}" "$(basename "${REPO_DIR}")" -x "*.git*" "*__pycache__*" "*.DS_Store"
echo "Done! Zenodo archive created at: $(pwd)/${ARCHIVE_NAME}"
