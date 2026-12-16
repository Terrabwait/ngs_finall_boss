#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_ROOT="${PIPELINE_ROOT:-$(cd "$SCRIPT_DIR/.." && pwd)}"
source "$PIPELINE_ROOT/config/pipeline.env"
source "$PIPELINE_ROOT/scripts/lib/checkpoint.sh"

FASTQ_LIST_FILE="$STATE_DIR/active_fastq_manifest.tsv"
ACTIVE_LANES_FILE="$STATE_DIR/active_lanes.tsv"
QC_FQC_DIR="$RESULTS_DIR/qc/raw/fastqc"
QC_FASTP_DIR="$RESULTS_DIR/qc/raw/fastp"
mkdir -p "$QC_FQC_DIR" "$QC_FASTP_DIR"

total_lanes=$(( $(wc -l < "$ACTIVE_LANES_FILE") - 1 ))
idx=0

while IFS=$'\t' read -r lib _bc lane _rest; do
    [[ "$lib" == "library" ]] && continue
    idx=$((idx + 1))
    sub_id="02_qc_raw__${lib}_${lane}"
    if ckpt_is_done "$sub_id"; then
        continue
    fi

    mapfile -t r1_parts < <(awk -F'\t' -v root="$PIPELINE_ROOT" -v l="$lib" -v ln="$lane" \
        'NR>1 && $1==l && $3==ln && $4=="R1" {print root "/data/raw/" l "/" $6}' "$FASTQ_LIST_FILE" | sort)
    mapfile -t r2_parts < <(awk -F'\t' -v root="$PIPELINE_ROOT" -v l="$lib" -v ln="$lane" \
        'NR>1 && $1==l && $3==ln && $4=="R2" {print root "/data/raw/" l "/" $6}' "$FASTQ_LIST_FILE" | sort)
    [[ ${#r1_parts[@]} -gt 0 && ${#r1_parts[@]} -eq ${#r2_parts[@]} ]] || { log_err "Несовпадение частей R1/R2 для ${lib}_${lane}"; exit 1; }

    emit_progress "subtask_start" "02_qc_raw" "${lib}_${lane}" "$((idx - 1))" "$total_lanes" 0 0
    t0="$(epoch_now)"

    # FastQC напрямую по исходным частям (0 ГБ лишнего места)
    profile_cmd "02_qc_raw" "fastqc_${lib}_${lane}" -- \
        fastqc -q -t "${FASTQC_THREADS:-16}" --outdir "$QC_FQC_DIR" "${r1_parts[@]}" "${r2_parts[@]}"

    # Потоковый fastp QC-only через FIFO/process substitution без записи склеенного FASTQ на диск
    N_PARTS="${#r1_parts[@]}" profile_cmd "02_qc_raw" "fastp_${lib}_${lane}" -- \
        bash -c '
            set -euo pipefail
            r1_list=("${@:1:$N_PARTS}")
            r2_list=("${@:$((N_PARTS+1)):$N_PARTS}")
            fastp \
                --in1 <(gzip -dc "${r1_list[@]}") \
                --in2 <(gzip -dc "${r2_list[@]}") \
                --disable_adapter_trimming \
                --disable_quality_filtering \
                --disable_length_filtering \
                --thread "'"${FASTP_THREADS:-16}"'" \
                --json "'"$QC_FASTP_DIR/${lib}_${lane}.fastp.json"'" \
                --html "'"$QC_FASTP_DIR/${lib}_${lane}.fastp.html"'" \
                --report_title "HG001 Raw QC '"${lib} ${lane}"'"
        ' _ "${r1_parts[@]}" "${r2_parts[@]}"
    verify_nonempty "$QC_FASTP_DIR/${lib}_${lane}.fastp.json"
    dur=$(( $(epoch_now) - t0 ))
    ckpt_mark_done "$sub_id" "02_qc_raw" "${lib}_${lane}" "$(utc_now)" "$dur" "$LAST_PEAK_RSS_MB" "qc_raw"
    emit_progress "subtask_done" "02_qc_raw" "${lib}_${lane}" "$idx" "$total_lanes" "$dur" "$LAST_PEAK_RSS_MB"
done < "$ACTIVE_LANES_FILE"
