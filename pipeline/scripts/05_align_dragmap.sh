#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_ROOT="${PIPELINE_ROOT:-$(cd "$SCRIPT_DIR/.." && pwd)}"
source "$PIPELINE_ROOT/config/pipeline.env"
source "$PIPELINE_ROOT/scripts/lib/checkpoint.sh"

TRIM_DIR="$RESULTS_DIR/trimmed"
BAM_LANE_DIR="$RESULTS_DIR/bam/by_lane_dragmap"
mkdir -p "$BAM_LANE_DIR"

DRAG_HT="$PIPELINE_ROOT/$DRAGMAP_HT_DIR"
ACTIVE_LANES_FILE="$STATE_DIR/active_lanes.tsv"
total_lanes=$(( $(wc -l < "$ACTIVE_LANES_FILE") - 1 ))
idx=0

while IFS=$'\t' read -r lib bc lane fc rg_id rg_sm rg_lb rg_pl rg_pu bwa_ctrl _en; do
    [[ "$lib" == "library" ]] && continue
    idx=$((idx + 1))
    sub_id="05_align_dragmap__${lib}_${lane}"
    final_bam="$BAM_LANE_DIR/${lib}_${lane}.dragmap.rg.bam"

    if ckpt_is_done "$sub_id" && [[ -s "$final_bam" && -s "${final_bam}.bai" ]]; then
        continue
    fi

    check_disk_headroom "${MIN_FREE_DISK_GB:-15}"

    r1="$TRIM_DIR/${lib}_${lane}/${lib}_${lane}_R1_val_1.fq.gz"
    r2="$TRIM_DIR/${lib}_${lane}/${lib}_${lane}_R2_val_2.fq.gz"
    verify_gzip "$r1"
    verify_gzip "$r2"

    emit_progress "subtask_start" "05_align_dragmap" "${lib}_${lane}" "$((idx - 1))" "$total_lanes" 0 0
    t0="$(epoch_now)"

    rg_tmp="$BAM_LANE_DIR/${lib}_${lane}.dragmap.rg.tmp.bam"
    drag_log="$LOG_DIR/dragmap_${lib}_${lane}.log"
    rg_line="@RG\tID:${rg_id}\tSM:${rg_sm}\tLB:${rg_lb}\tPL:${rg_pl}\tPU:${rg_pu}"

    # Потоковый пайп DRAGMAP -> samtools addreplacerg (полные 5 тегов @RG) -> samtools sort
    # Экономит ~22 ГБ диска (нет промежуточного raw_bam)
    # shellcheck disable=SC2086
    profile_cmd "05_align_dragmap" "align_${lib}_${lane}" -- \
        bash -c "set -euo pipefail; dragen-os -r '$DRAG_HT' -1 '$r1' -2 '$r2' --num-threads '${DRAGMAP_THREADS:-16}' --RGID '$rg_id' --RGSM '$rg_sm' ${DRAGMAP_EXTRA_ARGS:-} 2>'$drag_log' | samtools addreplacerg -w -m overwrite_all -r '$rg_line' -u - | samtools sort -T '$PIPELINE_TMP_DIR/sort_${lib}_${lane}' -@ '${DRAGMAP_SORT_THREADS:-4}' -m '${DRAGMAP_SORT_MEM:-2G}' -o '$rg_tmp' -"

    verify_bam "$rg_tmp"
    atomic_mv "$rg_tmp" "$final_bam"
    samtools index -@ 4 "$final_bam"
    verify_nonempty "${final_bam}.bai"

    dur=$(( $(epoch_now) - t0 ))
    ckpt_mark_done "$sub_id" "05_align_dragmap" "${lib}_${lane}" "$(utc_now)" "$dur" "$LAST_PEAK_RSS_MB" "dragmap"

    # Удаляем очищенные FASTQ сразу после успешного BAM (кроме библиотек BWA-контроля U1a/U1b)
    if [[ "${CLEANUP_TRIMMED_AFTER_ALIGN:-1}" == "1" && "$bwa_ctrl" != "1" ]]; then
        rm -f "$r1" "$r2"
        log_info "Удалены временные trimmed FASTQ для ${lib}_${lane} после верификации BAM."
    fi

    emit_progress "subtask_done" "05_align_dragmap" "${lib}_${lane}" "$idx" "$total_lanes" "$dur" "$LAST_PEAK_RSS_MB"
done < "$ACTIVE_LANES_FILE"
