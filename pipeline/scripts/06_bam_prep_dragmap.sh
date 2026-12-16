#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_ROOT="${PIPELINE_ROOT:-$(cd "$SCRIPT_DIR/.." && pwd)}"
source "$PIPELINE_ROOT/config/pipeline.env"
source "$PIPELINE_ROOT/scripts/lib/checkpoint.sh"

FA="$PIPELINE_ROOT/$REF_FA"
GTF="$PIPELINE_ROOT/$GTF_FILE"
DBSNP="$PIPELINE_ROOT/$DBSNP_VCF"
MILLS="$PIPELINE_ROOT/$MILLS_VCF"
KG_INDELS="$PIPELINE_ROOT/$KG_INDELS_VCF"

BAM_LANE_DIR="$RESULTS_DIR/bam/by_lane_dragmap"
BAM_LIB_DIR="$RESULTS_DIR/bam/by_library_dragmap"
BAM_SAMPLE_DIR="$RESULTS_DIR/bam/sample"
BAM_CTRL_DIR="$RESULTS_DIR/bam/control"
QC_BAM_DIR="$RESULTS_DIR/qc/bam/dragmap"
BQSR_DIR="$RESULTS_DIR/bam/bqsr_work"
mkdir -p "$BAM_LIB_DIR" "$BAM_SAMPLE_DIR" "$BAM_CTRL_DIR" "$QC_BAM_DIR" "$BQSR_DIR"

ACTIVE_LANES_FILE="$STATE_DIR/active_lanes.tsv"
mapfile -t ACTIVE_LIBS < <(awk -F'\t' 'NR>1 {print $1}' "$ACTIVE_LANES_FILE" | sort -u)
total_libs=${#ACTIVE_LIBS[@]}

check_disk_headroom "${MIN_FREE_DISK_GB:-15}"

# 1. Слияние лейнов и GATK MarkDuplicates по каждой библиотеке (параллельно до $MARKDUP_PARALLEL_LIBS)
run_lib_markdup() {
    local lib="$1"
    local sub_id="06_bam_prep_dragmap__lib_${lib}"
    local md_bam="$BAM_LIB_DIR/${lib}.markdup.bam"
    local md_metrics="$QC_BAM_DIR/${lib}.dup_metrics.txt"
    if ckpt_is_done "$sub_id" && [[ -s "$md_bam" && -s "${md_bam}.bai" ]]; then
        return 0
    fi

    local t0
    t0="$(epoch_now)"
    mapfile -t lane_bams < <(ls "$BAM_LANE_DIR/${lib}_"*.dragmap.rg.bam 2>/dev/null | sort)
    [[ ${#lane_bams[@]} -gt 0 ]] || { log_err "Нет BAM лейнов для библиотеки $lib"; return 1; }

    local lib_merged="$BAM_LIB_DIR/${lib}.sorted.bam"
    if [[ ${#lane_bams[@]} -eq 1 ]]; then
        ln -sfn "${lane_bams[0]}" "$lib_merged"
        samtools index -@ 2 "$lib_merged" 2>/dev/null || true
    else
        profile_cmd "06_bam_prep_dragmap" "merge_${lib}" -- \
            samtools merge -f -@ 4 "${lib_merged%.bam}.tmp.bam" "${lane_bams[@]}"
        atomic_mv "${lib_merged%.bam}.tmp.bam" "$lib_merged"
        samtools index -@ 4 "$lib_merged"
    fi

    profile_cmd "06_bam_prep_dragmap" "markdup_${lib}" -- \
        gatk --java-options "-Xmx${MARKDUP_JAVA_MEM:-24g} -Djava.io.tmpdir=$PIPELINE_TMP_DIR" MarkDuplicates \
        -I "$lib_merged" \
        -O "${md_bam%.bam}.tmp.bam" \
        -M "$md_metrics" \
        --TMP_DIR "$PIPELINE_TMP_DIR" \
        --OPTICAL_DUPLICATE_PIXEL_DISTANCE "${OPTICAL_DUP_PIXEL_DIST:-100}" \
        --ASSUME_SORT_ORDER coordinate \
        --CREATE_INDEX true \
        --VALIDATION_STRINGENCY SILENT

    verify_bam "${md_bam%.bam}.tmp.bam"
    atomic_mv "${md_bam%.bam}.tmp.bam" "$md_bam"
    if [[ -s "${md_bam%.bam}.tmp.bai" ]]; then
        atomic_mv "${md_bam%.bam}.tmp.bai" "${md_bam}.bai"
    elif [[ -s "${md_bam}.tmp.bai" ]]; then
        atomic_mv "${md_bam}.tmp.bai" "${md_bam}.bai"
    else
        samtools index -@ 4 "$md_bam"
    fi

    local dur=$(( $(epoch_now) - t0 ))
    ckpt_mark_done "$sub_id" "06_bam_prep_dragmap" "lib_${lib}" "$(utc_now)" "$dur" "$LAST_PEAK_RSS_MB" "markdup"

    if [[ "${CLEANUP_INTERMEDIATE_AFTER_CKPT:-1}" == "1" ]]; then
        rm -f "$lib_merged" "${lib_merged}.bai"
        for lb in "${lane_bams[@]}"; do
            rm -f "$lb" "${lb}.bai"
        done
        log_info "Очищены по-лейновые BAM для $lib после MarkDuplicates."
    fi
}

export -f run_lib_markdup ckpt_is_done ckpt_file ckpt_mark_done profile_cmd verify_bam verify_nonempty atomic_mv log_info log_warn log_err _write_log utc_now epoch_now
export BAM_LANE_DIR BAM_LIB_DIR QC_BAM_DIR MARKDUP_JAVA_MEM OPTICAL_DUP_PIXEL_DIST CLEANUP_INTERMEDIATE_AFTER_CKPT STATE_DIR CKPT_DIR LOG_DIR RESOURCE_PROFILE_TSV PIPELINE_LOG

emit_progress "subtask_start" "06_bam_prep_dragmap" "markdup_libs" 0 "$total_libs" 0 0
PIDS=()
FAIL=0
for lib in "${ACTIVE_LIBS[@]}"; do
    wait_for_slot "${MARKDUP_PARALLEL_LIBS:-2}"
    ( run_lib_markdup "$lib" ) &
    PIDS+=($!)
done
for p in "${PIDS[@]}"; do
    wait "$p" || FAIL=1
done
[[ "$FAIL" -eq 0 ]] || { log_err "Ошибка MarkDuplicates для одной из библиотек."; exit 1; }
emit_progress "subtask_done" "06_bam_prep_dragmap" "markdup_libs" "$total_libs" "$total_libs" 0 0

# 2. Слияние всех библиотек в единый образец HG001.dragmap.markdup.bam
SAMPLE_MD_BAM="$BAM_SAMPLE_DIR/HG001.dragmap.markdup.bam"
if ! ckpt_is_done "06_bam_prep_dragmap__merge_sample"; then
    check_disk_headroom "${MIN_FREE_DISK_GB:-15}"
    mapfile -t md_bams < <(for lib in "${ACTIVE_LIBS[@]}"; do echo "$BAM_LIB_DIR/${lib}.markdup.bam"; done)
    if [[ ${#md_bams[@]} -eq 1 ]]; then
        cp -f "${md_bams[0]}" "${SAMPLE_MD_BAM%.bam}.tmp.bam"
    else
        profile_cmd "06_bam_prep_dragmap" "merge_sample" -- \
            samtools merge -f -@ "${TOTAL_CPUS:-16}" "${SAMPLE_MD_BAM%.bam}.tmp.bam" "${md_bams[@]}"
    fi
    verify_bam "${SAMPLE_MD_BAM%.bam}.tmp.bam"
    atomic_mv "${SAMPLE_MD_BAM%.bam}.tmp.bam" "$SAMPLE_MD_BAM"
    samtools index -@ "${TOTAL_CPUS:-16}" "$SAMPLE_MD_BAM"
    ckpt_mark_done "06_bam_prep_dragmap__merge_sample" "06_bam_prep_dragmap" "merge_sample" "$(utc_now)" "$LAST_DURATION_SEC" "$LAST_PEAK_RSS_MB" "merge"

    if [[ "${CLEANUP_INTERMEDIATE_AFTER_CKPT:-1}" == "1" ]]; then
        rm -f "$BAM_LIB_DIR"/*.markdup.bam "$BAM_LIB_DIR"/*.markdup.bam.bai
        log_info "Очищены по-библиотечные markdup.bam после слияния в HG001.dragmap.markdup.bam."
    fi
fi

# 3. Статистика samtools + Qualimap (с GTF) после MarkDuplicates
if ! ckpt_is_done "06_bam_prep_dragmap__qualimap"; then
    profile_cmd "06_bam_prep_dragmap" "flagstat_md" -- \
        bash -c "samtools flagstat -@ 8 '$SAMPLE_MD_BAM' > '$QC_BAM_DIR/HG001.markdup.flagstat.txt'"
    profile_cmd "06_bam_prep_dragmap" "stats_md" -- \
        bash -c "samtools stats -@ 8 '$SAMPLE_MD_BAM' > '$QC_BAM_DIR/HG001.markdup.samtools_stats.txt'"
    profile_cmd "06_bam_prep_dragmap" "coverage_md" -- \
        bash -c "samtools coverage '$SAMPLE_MD_BAM' > '$QC_BAM_DIR/HG001.markdup.coverage.tsv'"

    unset DISPLAY || true
    gtf_flag=()
    [[ -s "$GTF" ]] && gtf_flag=(-gff "$GTF")
    profile_cmd "06_bam_prep_dragmap" "qualimap_md" -- \
        qualimap bamqc \
        -bam "$SAMPLE_MD_BAM" \
        "${gtf_flag[@]}" \
        -outdir "$QC_BAM_DIR/qualimap_markdup" \
        -nt "${QUALIMAP_THREADS:-16}" \
        --java-mem-size="${QUALIMAP_JAVA_MEM:-32g}"

    ckpt_mark_done "06_bam_prep_dragmap__qualimap" "06_bam_prep_dragmap" "qualimap" "$(utc_now)" "$LAST_DURATION_SEC" "$LAST_PEAK_RSS_MB" "qualimap"
fi

# 4. Параллельный по хромосомам BQSR (BaseRecalibrator -> Gather -> ApplyBQSR -> AnalyzeCovariates)
SAMPLE_BQSR_BAM="$BAM_SAMPLE_DIR/HG001.dragmap.bqsr.bam"
if ! ckpt_is_done "06_bam_prep_dragmap__bqsr"; then
    t0="$(epoch_now)"
    if [[ "$PIPELINE_MODE" == "pilot" ]]; then
        BQSR_CHROMS=("20")
    else
        BQSR_CHROMS=(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X Y MT)
    fi

    # 4a. BaseRecalibrator по хромосомам
    PIDS=()
    FAIL=0
    for c in "${BQSR_CHROMS[@]}"; do
        tbl="$BQSR_DIR/recal_${c}.table"
        [[ -s "$tbl" ]] && continue
        wait_for_slot "${BQSR_PARALLEL_CHROMS:-8}"
        (
            gatk --java-options "-Xmx${BQSR_JAVA_MEM:-8g} -Djava.io.tmpdir=$PIPELINE_TMP_DIR" BaseRecalibrator \
                -R "$FA" -I "$SAMPLE_MD_BAM" \
                -L "$c" \
                --known-sites "$DBSNP" \
                --known-sites "$MILLS" \
                --known-sites "$KG_INDELS" \
                -O "${tbl}.tmp"
            atomic_mv "${tbl}.tmp" "$tbl"
        ) &
        PIDS+=($!)
    done
    for p in "${PIDS[@]}"; do wait "$p" || FAIL=1; done
    [[ "$FAIL" -eq 0 ]] || { log_err "Ошибка BaseRecalibrator на одном из контигов"; exit 1; }

    gather_args=()
    for c in "${BQSR_CHROMS[@]}"; do
        gather_args+=(-I "$BQSR_DIR/recal_${c}.table")
    done
    BEFORE_TBL="$QC_BAM_DIR/recal_before.table"
    profile_cmd "06_bam_prep_dragmap" "gather_bqsr" -- \
        gatk GatherBQSRReports "${gather_args[@]}" -O "$BEFORE_TBL"

    # 4b. ApplyBQSR по хромосомам (+ unmapped в full режиме)
    APPLY_CHROMS=("${BQSR_CHROMS[@]}")
    [[ "$PIPELINE_MODE" != "pilot" ]] && APPLY_CHROMS+=("unmapped")

    PIDS=()
    FAIL=0
    for c in "${APPLY_CHROMS[@]}"; do
        cbam="$BQSR_DIR/apply_${c}.bam"
        [[ -s "$cbam" ]] && continue
        wait_for_slot "${BQSR_PARALLEL_CHROMS:-8}"
        (
            gatk --java-options "-Xmx${BQSR_JAVA_MEM:-8g} -Djava.io.tmpdir=$PIPELINE_TMP_DIR" ApplyBQSR \
                -R "$FA" -I "$SAMPLE_MD_BAM" \
                -L "$c" \
                --bqsr-recal-file "$BEFORE_TBL" \
                --create-output-bam-index false \
                -O "${cbam%.bam}.tmp.bam"
            atomic_mv "${cbam%.bam}.tmp.bam" "$cbam"
        ) &
        PIDS+=($!)
    done
    for p in "${PIDS[@]}"; do wait "$p" || FAIL=1; done
    [[ "$FAIL" -eq 0 ]] || { log_err "Ошибка ApplyBQSR на одном из контигов"; exit 1; }

    cat_bams=()
    for c in "${APPLY_CHROMS[@]}"; do
        cat_bams+=("$BQSR_DIR/apply_${c}.bam")
    done
    if [[ ${#cat_bams[@]} -eq 1 ]]; then
        cp -f "${cat_bams[0]}" "${SAMPLE_BQSR_BAM%.bam}.tmp.bam"
    else
        profile_cmd "06_bam_prep_dragmap" "cat_bqsr" -- \
            samtools cat -o "${SAMPLE_BQSR_BAM%.bam}.tmp.bam" "${cat_bams[@]}"
    fi
    verify_bam "${SAMPLE_BQSR_BAM%.bam}.tmp.bam"
    atomic_mv "${SAMPLE_BQSR_BAM%.bam}.tmp.bam" "$SAMPLE_BQSR_BAM"
    samtools index -@ "${TOTAL_CPUS:-16}" "$SAMPLE_BQSR_BAM"

    if [[ "${CLEANUP_INTERMEDIATE_AFTER_CKPT:-1}" == "1" ]]; then
        rm -f "$BQSR_DIR"/apply_*.bam
        log_info "Временные по-хромосомные apply_*.bam очищены сразу после сборки HG001.dragmap.bqsr.bam."
    fi

    # 4c. Повторный BaseRecalibrator + AnalyzeCovariates (на chr20 для быстроты и сопоставимости)
    AFTER_TBL="$QC_BAM_DIR/recal_after.table"
    profile_cmd "06_bam_prep_dragmap" "bqsr_after_chr20" -- \
        gatk --java-options "-Xmx${BQSR_JAVA_MEM:-8g}" BaseRecalibrator \
        -R "$FA" -I "$SAMPLE_BQSR_BAM" -L 20 \
        --known-sites "$DBSNP" --known-sites "$MILLS" --known-sites "$KG_INDELS" \
        -O "$AFTER_TBL"

    gatk AnalyzeCovariates \
        -before "$BEFORE_TBL" \
        -after "$AFTER_TBL" \
        -csv "$QC_BAM_DIR/AnalyzeCovariates.csv" || log_warn "AnalyzeCovariates CSV завершился с предупреждением."
    gatk AnalyzeCovariates \
        -before "$BEFORE_TBL" \
        -after "$AFTER_TBL" \
        -plots "$QC_BAM_DIR/AnalyzeCovariates.pdf" || log_warn "AnalyzeCovariates PDF пропущен (нет R/gsalib; таблица AnalyzeCovariates.csv сохранена)."

    dur=$(( $(epoch_now) - t0 ))
    ckpt_mark_done "06_bam_prep_dragmap__bqsr" "06_bam_prep_dragmap" "bqsr" "$(utc_now)" "$dur" "$LAST_PEAK_RSS_MB" "bqsr"
fi

# 5. deepTools plotCoverage + Qualimap по финальному BQSR BAM
if ! ckpt_is_done "06_bam_prep_dragmap__post_qc"; then
    samtools flagstat -@ 8 "$SAMPLE_BQSR_BAM" > "$QC_BAM_DIR/HG001.bqsr.flagstat.txt"
    samtools coverage "$SAMPLE_BQSR_BAM" > "$QC_BAM_DIR/HG001.bqsr.coverage.tsv"

    if command -v plotCoverage >/dev/null 2>&1; then
        region_arg=()
        [[ "$PIPELINE_MODE" == "pilot" ]] && region_arg=(--region "20:10000000:11000000")
        profile_cmd "06_bam_prep_dragmap" "plotCoverage" -- \
            plotCoverage -b "$SAMPLE_BQSR_BAM" \
            -p "${DEEPTOOLS_THREADS:-16}" \
            "${region_arg[@]}" \
            -o "$QC_BAM_DIR/plotCoverage.png" \
            --outRawCounts "$QC_BAM_DIR/plotCoverage_counts.tsv" || log_warn "plotCoverage вернул предупреждение."
    fi
    ckpt_mark_done "06_bam_prep_dragmap__post_qc" "06_bam_prep_dragmap" "post_qc" "$(utc_now)" "$LAST_DURATION_SEC" "$LAST_PEAK_RSS_MB" "post_qc"
fi

# Безопасная очистка тяжёлых промежуточных BAM только ПОСЛЕ успешного BQSR (экономия ~44 ГБ для 200 ГБ диска)
if [[ "${CLEANUP_INTERMEDIATE_AFTER_CKPT:-1}" == "1" ]] && ckpt_is_done "06_bam_prep_dragmap__bqsr" && ckpt_is_done "06_bam_prep_dragmap__qualimap"; then
    rm -f "$BQSR_DIR"/apply_*.bam "$BAM_LANE_DIR"/*.dragmap.rg.bam* "$BAM_LIB_DIR"/*.sorted.bam* "$BAM_LIB_DIR"/*.markdup.bam* "$SAMPLE_MD_BAM" "${SAMPLE_MD_BAM}.bai"
    log_info "Временные BAM и markdup-копия очищены после верификации BQSR и Qualimap."
fi
