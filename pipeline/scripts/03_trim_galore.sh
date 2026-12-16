#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_ROOT="${PIPELINE_ROOT:-$(cd "$SCRIPT_DIR/.." && pwd)}"
source "$PIPELINE_ROOT/config/pipeline.env"
source "$PIPELINE_ROOT/scripts/lib/checkpoint.sh"

FASTQ_LIST_FILE="$STATE_DIR/active_fastq_manifest.tsv"
ACTIVE_LANES_FILE="$STATE_DIR/active_lanes.tsv"
TRIM_DIR="$RESULTS_DIR/trimmed"
QC_TRIM_FQC="$RESULTS_DIR/qc/trimmed/fastqc"
TMP_CAT_DIR="$STATE_DIR/tmp_cat"
mkdir -p "$TRIM_DIR" "$QC_TRIM_FQC" "$TMP_CAT_DIR"

cleanup_tmp_cat() {
    rm -f "$TMP_CAT_DIR"/*.fq.gz 2>/dev/null || true
}
trap cleanup_tmp_cat EXIT

total_lanes=$(( $(wc -l < "$ACTIVE_LANES_FILE") - 1 ))
idx=0

tg_params_hash="$(ckpt_hash_str "v${TG_VERSION}|q=${TG_QUALITY}|l=${TG_LENGTH}|s=${TG_STRINGENCY}|${TG_EXTRA_ARGS}")"

while IFS=$'\t' read -r lib _bc lane _rest; do
    [[ "$lib" == "library" ]] && continue
    idx=$((idx + 1))
    sub_id="03_trim_galore__${lib}_${lane}"
    out_sub="$TRIM_DIR/${lib}_${lane}"
    trim_r1="$out_sub/${lib}_${lane}_R1_val_1.fq.gz"
    trim_r2="$out_sub/${lib}_${lane}_R2_val_2.fq.gz"

    if ckpt_is_done "$sub_id" && [[ -s "$trim_r1" && -s "$trim_r2" ]]; then
        continue
    fi

    check_disk_headroom "${MIN_FREE_DISK_GB:-15}"

    mapfile -t r1_parts < <(awk -F'\t' -v root="$PIPELINE_ROOT" -v l="$lib" -v ln="$lane" \
        'NR>1 && $1==l && $3==ln && $4=="R1" {print root "/data/raw/" l "/" $6}' "$FASTQ_LIST_FILE" | sort)
    mapfile -t r2_parts < <(awk -F'\t' -v root="$PIPELINE_ROOT" -v l="$lib" -v ln="$lane" \
        'NR>1 && $1==l && $3==ln && $4=="R2" {print root "/data/raw/" l "/" $6}' "$FASTQ_LIST_FILE" | sort)
    [[ ${#r1_parts[@]} -gt 0 && ${#r1_parts[@]} -eq ${#r2_parts[@]} ]] || { log_err "Несовпадение частей R1/R2 для ${lib}_${lane}"; exit 1; }

    mkdir -p "$out_sub"
    emit_progress "subtask_start" "03_trim_galore" "${lib}_${lane}" "$((idx - 1))" "$total_lanes" 0 0
    t0="$(epoch_now)"

    # Быстрая конкатенация multi-member gzip без пересжатия (Trim Galore v2.6.0 читает MultiGzDecoder)
    # Сразу после завершения тримминга временные файлы удаляются (~3.7 ГБ пик только на 1 лейн).
    tmp_r1="$TMP_CAT_DIR/${lib}_${lane}_R1.fq.gz"
    tmp_r2="$TMP_CAT_DIR/${lib}_${lane}_R2.fq.gz"
    cat "${r1_parts[@]}" > "$tmp_r1"
    cat "${r2_parts[@]}" > "$tmp_r2"

    # Trim Galore v2.6.0 (Rust static binary)
    # shellcheck disable=SC2086
    profile_cmd "03_trim_galore" "trim_${lib}_${lane}" -- \
        trim_galore \
        --paired \
        ${TG_EXTRA_ARGS:-} \
        --quality "${TG_QUALITY:-20}" \
        --length "${TG_LENGTH:-30}" \
        --stringency "${TG_STRINGENCY:-1}" \
        --cores "${TG_CORES:-8}" \
        --output_dir "$out_sub" \
        "$tmp_r1" "$tmp_r2"

    rm -f "$tmp_r1" "$tmp_r2"
    verify_gzip "$trim_r1"
    verify_gzip "$trim_r2"

    profile_cmd "03_trim_galore" "fastqc_trim_${lib}_${lane}" -- \
        fastqc -q -t "${FASTQC_THREADS:-16}" --outdir "$QC_TRIM_FQC" "$trim_r1" "$trim_r2"

    dur=$(( $(epoch_now) - t0 ))
    ckpt_mark_done "$sub_id" "03_trim_galore" "${lib}_${lane}" "$(utc_now)" "$dur" "$LAST_PEAK_RSS_MB" "$tg_params_hash"

    if [[ "${CLEANUP_RAW_AFTER_TRIM:-0}" == "1" ]]; then
        rm -f "${r1_parts[@]}" "${r2_parts[@]}"
        log_info "Очищены исходные raw FASTQ части для ${lib}_${lane} (CLEANUP_RAW_AFTER_TRIM=1)."
    fi

    emit_progress "subtask_done" "03_trim_galore" "${lib}_${lane}" "$idx" "$total_lanes" "$dur" "$LAST_PEAK_RSS_MB"
done < "$ACTIVE_LANES_FILE"
