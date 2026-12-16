#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_ROOT="${PIPELINE_ROOT:-$(cd "$SCRIPT_DIR/.." && pwd)}"
source "$PIPELINE_ROOT/config/pipeline.env"
source "$PIPELINE_ROOT/scripts/lib/checkpoint.sh"

MQC_DIR="$RESULTS_DIR/multiqc"
CUSTOM_DIR="$MQC_DIR/custom_content"
mkdir -p "$MQC_DIR" "$CUSTOM_DIR"

emit_progress "subtask_start" "11_multiqc_summary" "multiqc" 0 1 0 0

python3 "$PIPELINE_ROOT/scripts/build_multiqc_custom.py" \
    --results-dir "$RESULTS_DIR" \
    --log-dir "$LOG_DIR" \
    --out-dir "$CUSTOM_DIR"

scan_dirs=()
for d in "$RESULTS_DIR/qc" "$RESULTS_DIR/trimmed" "$RESULTS_DIR/bam" "$RESULTS_DIR/vcf" "$CUSTOM_DIR"; do
    [[ -d "$d" ]] && scan_dirs+=("$d")
done

profile_cmd "11_multiqc_summary" "multiqc" -- \
    multiqc --force --outdir "$MQC_DIR" --filename "multiqc_report.html" "${scan_dirs[@]}"

verify_nonempty "$MQC_DIR/multiqc_report.html"
emit_progress "subtask_done" "11_multiqc_summary" "multiqc" 1 1 "$LAST_DURATION_SEC" "$LAST_PEAK_RSS_MB"
log_info "Сводный отчёт MultiQC готов: $MQC_DIR/multiqc_report.html"
