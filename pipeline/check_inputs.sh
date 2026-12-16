#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# Быстрая проверка наличия, размеров, MD5 и gzip-целостности всех файлов HG001.
# Примеры:
#   ./check_inputs.sh --pilot
#   ./check_inputs.sh --pilot --md5 --gzip
#   ./check_inputs.sh
#   ./check_inputs.sh --all
# ==============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

PY=""
if [[ -x "$SCRIPT_DIR/bin/python3" ]]; then
    PY="$SCRIPT_DIR/bin/python3"
elif command -v python3 >/dev/null 2>&1; then
    PY="$(command -v python3)"
elif command -v python >/dev/null 2>&1; then
    PY="$(command -v python)"
else
    echo "[ERROR] Не найден интерпретатор python3/python для запуска scripts/check_inputs.py" >&2
    exit 1
fi

exec "$PY" "$SCRIPT_DIR/scripts/check_inputs.py" --root "$SCRIPT_DIR" "$@"
