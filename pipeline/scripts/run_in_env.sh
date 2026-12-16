#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# Универсальный запускатель команд в изолированном окружении БЕЗ conda activate:
#   ./scripts/run_in_env.sh <qc|align|gatk|qualimap|call|snpeff|happy> <cmd> [args...]
# ==============================================================================

if [[ $# -lt 2 ]]; then
    echo "Usage: $0 <qc|align|gatk|qualimap|call|snpeff|happy> <command> [args...]" >&2
    exit 2
fi

ENV_KEY_RAW="$1"
shift
ENV_KEY="$(printf "%s" "$ENV_KEY_RAW" | tr '[:lower:]' '[:upper:]')"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_ROOT="${PIPELINE_ROOT:-$(cd "$SCRIPT_DIR/.." && pwd)}"
[[ -f "$PIPELINE_ROOT/config/pipeline.env" ]] && source "$PIPELINE_ROOT/config/pipeline.env"
CONF_FILE="${RUN_IN_ENV_CONF:-$PIPELINE_ROOT/${ENVS_CONF:-config/envs.conf}}"
[[ -f "$CONF_FILE" ]] && source "$CONF_FILE"

prefix_var="ENV_PREFIX_${ENV_KEY}"
name_var="ENV_NAME_${ENV_KEY}"
explicit_prefix="${!prefix_var:-}"
env_name="${!name_var:-}"

resolved=""
if [[ -n "$explicit_prefix" && -d "$explicit_prefix/bin" ]]; then
    resolved="$explicit_prefix"
elif [[ -n "${CONDA_PREFIX:-}" && -n "$env_name" && "$(basename "$CONDA_PREFIX")" == "$env_name" && -d "$CONDA_PREFIX/bin" ]]; then
    resolved="$CONDA_PREFIX"
else
    base_list="${CONDA_BASE_DIRS:-}"
    if [[ -n "${CONDA_EXE:-}" ]]; then
        base_list="$(dirname "$(dirname "$CONDA_EXE")"):${base_list}"
    fi
    if [[ -n "$env_name" && -n "$base_list" ]]; then
        IFS=':' read -r -a bases <<< "$base_list"
        for b in "${bases[@]}"; do
            if [[ -n "$b" && -d "$b/envs/$env_name/bin" ]]; then
                resolved="$b/envs/$env_name"
                break
            fi
        done
    fi
fi

if [[ -z "$resolved" ]]; then
    echo "[ERROR] Префикс окружения для '$ENV_KEY_RAW' (env_name='${env_name}') не найден. Проверьте config/envs.conf." >&2
    exit 1
fi

export PATH="$resolved/bin:$PATH"
export CONDA_PREFIX="$resolved"
unset PYTHONHOME PYTHONPATH R_LIBS_USER
if [[ "$ENV_KEY" == "QUALIMAP" ]]; then
    unset DISPLAY
fi

exec "$@"
