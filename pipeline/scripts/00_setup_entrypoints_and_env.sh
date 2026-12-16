#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_ROOT="${PIPELINE_ROOT:-$(cd "$SCRIPT_DIR/.." && pwd)}"
source "$PIPELINE_ROOT/config/pipeline.env"
source "$PIPELINE_ROOT/scripts/lib/checkpoint.sh"

emit_progress "subtask_start" "00_entrypoints" "entrypoints" 0 1 0 0

bash "$PIPELINE_ROOT/scripts/setup_env_entrypoints.sh" --check --force

# Конфигурация speedseq, указывающая на самодостаточные обёртки-входы в bin/
SPEEDSEQ_CFG="$PIPELINE_ROOT/bin/speedseq.config"
cat > "$SPEEDSEQ_CFG" <<EOF
#!/bin/bash -e
SPEEDSEQ_HOME="$PIPELINE_ROOT/tools/speedseq"
SAMBAMBA="$PIPELINE_ROOT/bin/sambamba"
BGZIP="$PIPELINE_ROOT/bin/bgzip"
TABIX="$PIPELINE_ROOT/bin/tabix"
VAWK="$PIPELINE_ROOT/bin/vawk"
PARALLEL="$PIPELINE_ROOT/bin/parallel"
PYTHON="$PIPELINE_ROOT/bin/python3"
BWA="$PIPELINE_ROOT/bin/bwa"
FREEBAYES="$PIPELINE_ROOT/bin/freebayes"
EOF
chmod +x "$SPEEDSEQ_CFG"

mkdir -p "$PIPELINE_ROOT/envs"
VERSIONS_OUT="$PIPELINE_ROOT/envs/versions.txt"
{
    echo "=== SYSTEM ==="
    uname -a || true
    echo "CPUs: $(nproc 2>/dev/null || echo unknown)"
    free -h 2>/dev/null || true
    echo "=== ENVIRONMENT ENTRYPOINTS (no conda activate required) ==="
    cat "$LOG_DIR/entrypoints_report.tsv" 2>/dev/null || true
} > "$VERSIONS_OUT"

emit_progress "subtask_done" "00_entrypoints" "entrypoints" 1 1 1 0
log_info "Входы окружений, speedseq.config и отчёт версий сохранены: $SPEEDSEQ_CFG, $VERSIONS_OUT"
