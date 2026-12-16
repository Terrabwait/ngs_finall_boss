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

TRIM_DIR="$RESULTS_DIR/trimmed"
BWA_DIR="$RESULTS_DIR/bam/control_bwa"
GIAB_DIR="$RESULTS_DIR/bam/control_giab"
BENCH_DIR="$RESULTS_DIR/benchmark"
QC_CTRL_DIR="$RESULTS_DIR/qc/bam/control"
mkdir -p "$BWA_DIR" "$GIAB_DIR" "$BENCH_DIR" "$QC_CTRL_DIR"

# ------------------------------------------------------------------------------
# Вариант А: Контрольный срез GIAB BAM (локальный файл или удалённо при ALLOW_NETWORK_IN_PIPELINE=1)
# ------------------------------------------------------------------------------
GIAB_CHR20_BAM="$GIAB_DIR/giab.chr20_ctrl.bam"
if ! ckpt_is_done "07_control_bwa_and_giab__giab_slice"; then
    emit_progress "subtask_start" "07_control_bwa_and_giab" "giab_slice" 0 3 0 0
    LOCAL_GIAB_CAND="$PIPELINE_ROOT/${LOCAL_GIAB_CHR20_BAM:-refs/giab/giab.chr20_ctrl.bam}"
    if [[ -s "$LOCAL_GIAB_CAND" ]]; then
        ln -sfn "$LOCAL_GIAB_CAND" "$GIAB_CHR20_BAM"
        [[ -s "${LOCAL_GIAB_CAND}.bai" ]] && ln -sfn "${LOCAL_GIAB_CAND}.bai" "${GIAB_CHR20_BAM}.bai" || samtools index -@ 4 "$GIAB_CHR20_BAM"
        samtools view -H "$GIAB_CHR20_BAM" > "$GIAB_DIR/giab.header.sam"
        samtools flagstat "$GIAB_CHR20_BAM" > "$QC_CTRL_DIR/giab.chr20.flagstat.txt"
        log_info "Использован локальный срез GIAB BAM: $LOCAL_GIAB_CAND"
    elif [[ -s "$PIPELINE_ROOT/refs/giab/RMNISTHS_30xdownsample.bam" ]]; then
        # shellcheck disable=SC2086
        profile_cmd "07_control_bwa_and_giab" "giab_slice" -- \
            samtools view -b -o "${GIAB_CHR20_BAM%.bam}.tmp.bam" "$PIPELINE_ROOT/refs/giab/RMNISTHS_30xdownsample.bam" ${GIAB_CONTROL_WINDOWS:-20:9999001-11001000 20:14999001-16001000}
        verify_bam "${GIAB_CHR20_BAM%.bam}.tmp.bam"
        atomic_mv "${GIAB_CHR20_BAM%.bam}.tmp.bam" "$GIAB_CHR20_BAM"
        samtools index -@ 4 "$GIAB_CHR20_BAM"
        samtools view -H "$GIAB_CHR20_BAM" > "$GIAB_DIR/giab.header.sam"
        samtools flagstat "$GIAB_CHR20_BAM" > "$QC_CTRL_DIR/giab.chr20.flagstat.txt"
    elif [[ "${ALLOW_NETWORK_IN_PIPELINE:-0}" == "1" ]] && samtools view -H "$GIAB_BAM_URL" > "$GIAB_DIR/giab.header.sam" 2>"$LOG_DIR/giab_bam_fetch.log"; then
        # shellcheck disable=SC2086
        profile_cmd "07_control_bwa_and_giab" "giab_slice" -- \
            samtools view -b -o "${GIAB_CHR20_BAM%.bam}.tmp.bam" "$GIAB_BAM_URL" ${GIAB_CONTROL_WINDOWS:-20:9999001-11001000 20:14999001-16001000}
        verify_bam "${GIAB_CHR20_BAM%.bam}.tmp.bam"
        atomic_mv "${GIAB_CHR20_BAM%.bam}.tmp.bam" "$GIAB_CHR20_BAM"
        samtools index -@ 4 "$GIAB_CHR20_BAM"
        samtools flagstat "$GIAB_CHR20_BAM" > "$QC_CTRL_DIR/giab.chr20.flagstat.txt"
    else
        log_info "Локальный GIAB BAM не задан (ALLOW_NETWORK_IN_PIPELINE=${ALLOW_NETWORK_IN_PIPELINE:-0}); сравнение идёт с веткой BWA-MEM."
    fi
    ckpt_mark_done "07_control_bwa_and_giab__giab_slice" "07_control_bwa_and_giab" "giab_slice" "$(utc_now)" "$LAST_DURATION_SEC" "$LAST_PEAK_RSS_MB" "giab"
fi

# ------------------------------------------------------------------------------
# Вариант Б: Контрольная ветка BWA-MEM на U1a и U1b (те же очищенные чтения)
# ------------------------------------------------------------------------------
ACTIVE_LANES_FILE="$STATE_DIR/active_lanes.tsv"
CTRL_LANES_FILE="$STATE_DIR/control_bwa_lanes.tsv"
awk -F'\t' 'NR==1 || $10=="1"' "$ACTIVE_LANES_FILE" > "$CTRL_LANES_FILE"

BWA_U1AB_MD="$BWA_DIR/HG001.bwa.U1ab.markdup.bam"
BWA_U1AB_BQSR="$BWA_DIR/HG001.bwa.U1ab.bqsr.bam"

if ! ckpt_is_done "07_control_bwa_and_giab__bwa_align"; then
    emit_progress "subtask_start" "07_control_bwa_and_giab" "bwa_align" 1 3 0 0
    while IFS=$'\t' read -r lib _bc lane _fc rg_id rg_sm rg_lb rg_pl rg_pu _bwactrl _en; do
        [[ "$lib" == "library" ]] && continue
        r1="$TRIM_DIR/${lib}_${lane}/${lib}_${lane}_R1_val_1.fq.gz"
        r2="$TRIM_DIR/${lib}_${lane}/${lib}_${lane}_R2_val_2.fq.gz"
        out_lane="$BWA_DIR/${lib}_${lane}.bwa.rg.bam"
        [[ -s "$out_lane" ]] && continue

        rg_str="@RG\\tID:${rg_id}\\tSM:${rg_sm}\\tLB:${rg_lb}\\tPL:${rg_pl}\\tPU:${rg_pu}"
        # shellcheck disable=SC2086
        profile_cmd "07_control_bwa_and_giab" "bwa_${lib}_${lane}" -- \
            bash -c "set -euo pipefail; bwa mem -t '${BWA_THREADS:-16}' ${BWA_EXTRA_ARGS:-} -R '$rg_str' '$FA' '$r1' '$r2' 2>'$LOG_DIR/bwa_${lib}_${lane}.log' | samtools sort -T '$PIPELINE_TMP_DIR/bwa_sort_${lib}_${lane}' -@ '${BWA_SORT_THREADS:-4}' -m '${BWA_SORT_MEM:-2G}' -o '${out_lane%.bam}.tmp.bam' -"
        verify_bam "${out_lane%.bam}.tmp.bam"
        atomic_mv "${out_lane%.bam}.tmp.bam" "$out_lane"
        samtools index -@ 4 "$out_lane"
    done < "$CTRL_LANES_FILE"

    # MarkDuplicates по библиотекам (U1a, U1b), затем merge
    mapfile -t ctrl_libs < <(awk -F'\t' 'NR>1 {print $1}' "$CTRL_LANES_FILE" | sort -u)
    ctrl_md_bams=()
    for lib in "${ctrl_libs[@]}"; do
        mapfile -t lbams < <(ls "$BWA_DIR/${lib}_"*.bwa.rg.bam | sort)
        lib_in="$BWA_DIR/${lib}.bwa.sorted.bam"
        if [[ ${#lbams[@]} -eq 1 ]]; then
            ln -sfn "${lbams[0]}" "$lib_in"
        else
            samtools merge -f -@ 8 "${lib_in%.bam}.tmp.bam" "${lbams[@]}"
            atomic_mv "${lib_in%.bam}.tmp.bam" "$lib_in"
        fi
        lib_md="$BWA_DIR/${lib}.bwa.markdup.bam"
        profile_cmd "07_control_bwa_and_giab" "bwa_markdup_${lib}" -- \
            gatk --java-options "-Xmx${MARKDUP_JAVA_MEM:-24g} -Djava.io.tmpdir=$PIPELINE_TMP_DIR" MarkDuplicates \
            -I "$lib_in" -O "${lib_md%.bam}.tmp.bam" -M "$QC_CTRL_DIR/${lib}.bwa.dup_metrics.txt" \
            --TMP_DIR "$PIPELINE_TMP_DIR" \
            --OPTICAL_DUPLICATE_PIXEL_DISTANCE "${OPTICAL_DUP_PIXEL_DIST:-100}" \
            --ASSUME_SORT_ORDER coordinate --CREATE_INDEX true --VALIDATION_STRINGENCY SILENT
        atomic_mv "${lib_md%.bam}.tmp.bam" "$lib_md"
        samtools index -@ 4 "$lib_md" 2>/dev/null || true
        if [[ "${CLEANUP_INTERMEDIATE_AFTER_CKPT:-1}" == "1" ]]; then
            rm -f "$lib_in" "${lib_in}.bai"
            for lb in "${lbams[@]}"; do
                rm -f "$lb" "${lb}.bai"
            done
        fi
        ctrl_md_bams+=("$lib_md")
    done

    if [[ ${#ctrl_md_bams[@]} -eq 1 ]]; then
        cp -f "${ctrl_md_bams[0]}" "${BWA_U1AB_MD%.bam}.tmp.bam"
    else
        samtools merge -f -@ 16 "${BWA_U1AB_MD%.bam}.tmp.bam" "${ctrl_md_bams[@]}"
    fi
    atomic_mv "${BWA_U1AB_MD%.bam}.tmp.bam" "$BWA_U1AB_MD"
    samtools index -@ 8 "$BWA_U1AB_MD"
    ckpt_mark_done "07_control_bwa_and_giab__bwa_align" "07_control_bwa_and_giab" "bwa_align" "$(utc_now)" "$LAST_DURATION_SEC" "$LAST_PEAK_RSS_MB" "bwa"

    if [[ "${CLEANUP_TRIMMED_AFTER_ALIGN:-1}" == "1" ]]; then
        while IFS=$'\t' read -r lib _bc lane _rest; do
            [[ "$lib" == "library" ]] && continue
            rm -f "$TRIM_DIR/${lib}_${lane}/${lib}_${lane}_R1_val_1.fq.gz" "$TRIM_DIR/${lib}_${lane}/${lib}_${lane}_R2_val_2.fq.gz"
        done < "$CTRL_LANES_FILE"
        log_info "Удалены trimmed FASTQ контрольных библиотек после картирования BWA-MEM."
    fi
    if [[ "${CLEANUP_INTERMEDIATE_AFTER_CKPT:-1}" == "1" ]]; then
        rm -f "$BWA_DIR"/*.bwa.rg.bam* "$BWA_DIR"/*.bwa.sorted.bam* "$BWA_DIR"/*.bwa.markdup.bam*
    fi
fi

# Идентичный BQSR на BWA U1ab и выборка DRAGMAP U1ab из HG001.dragmap.bqsr.bam + Qualimap multi-bamqc + compare_bams.py
DRAG_FULL_BQSR="$RESULTS_DIR/bam/sample/HG001.dragmap.bqsr.bam"
DRAG_U1AB_BQSR="$RESULTS_DIR/bam/control/HG001.dragmap.U1ab.bqsr.bam"
mkdir -p "$RESULTS_DIR/bam/control"

run_fast_bqsr() {
    local in_bam="$1" out_bam="$2" tag="$3"
    local work="$BWA_DIR/bqsr_${tag}"
    mkdir -p "$work"
    local l_flag=()
    [[ "$PIPELINE_MODE" == "pilot" ]] && l_flag=(-L 20)
    gatk --java-options "-Xmx${BQSR_JAVA_MEM:-8g}" BaseRecalibrator \
        -R "$FA" -I "$in_bam" "${l_flag[@]}" \
        --known-sites "$DBSNP" --known-sites "$MILLS" --known-sites "$KG_INDELS" \
        -O "$work/recal.table"
    gatk --java-options "-Xmx${BQSR_JAVA_MEM:-8g}" ApplyBQSR \
        -R "$FA" -I "$in_bam" "${l_flag[@]}" \
        --bqsr-recal-file "$work/recal.table" \
        -O "${out_bam%.bam}.tmp.bam"
    atomic_mv "${out_bam%.bam}.tmp.bam" "$out_bam"
    samtools index -@ 8 "$out_bam"
}

if ! ckpt_is_done "07_control_bwa_and_giab__compare"; then
    emit_progress "subtask_start" "07_control_bwa_and_giab" "compare" 2 3 0 0
    [[ -s "$BWA_U1AB_BQSR" ]] || run_fast_bqsr "$BWA_U1AB_MD" "$BWA_U1AB_BQSR" "bwa"

    if [[ ! -s "$DRAG_U1AB_BQSR" ]]; then
        if [[ "$PIPELINE_MODE" == "pilot" ]]; then
            ln -sfn "$DRAG_FULL_BQSR" "$DRAG_U1AB_BQSR"
            ln -sfn "${DRAG_FULL_BQSR}.bai" "${DRAG_U1AB_BQSR}.bai"
        else
            awk -F'\t' 'NR>1 {print $5}' "$CTRL_LANES_FILE" > "$BWA_DIR/u1ab_rg_ids.txt"
            samtools view -@ 8 -R "$BWA_DIR/u1ab_rg_ids.txt" -b -o "${DRAG_U1AB_BQSR%.bam}.tmp.bam" "$DRAG_FULL_BQSR"
            atomic_mv "${DRAG_U1AB_BQSR%.bam}.tmp.bam" "$DRAG_U1AB_BQSR"
            samtools index -@ 8 "$DRAG_U1AB_BQSR"
        fi
    fi

    # Qualimap multi-bamqc (BWA vs DRAGMAP на одинаковых чтениях U1a+U1b)
    unset DISPLAY || true
    printf "DRAGMAP_U1ab\t%s\nBWA_MEM_U1ab\t%s\n" "$DRAG_U1AB_BQSR" "$BWA_U1AB_BQSR" > "$QC_CTRL_DIR/multi_bamqc.list"
    qualimap multi-bamqc -d "$QC_CTRL_DIR/multi_bamqc.list" -r -outdir "$QC_CTRL_DIR/qualimap_multi" \
        --java-mem-size="${QUALIMAP_JAVA_MEM:-32g}" || log_warn "Qualimap multi-bamqc завершился с предупреждением."

    giab_arg=()
    [[ -s "$GIAB_CHR20_BAM" ]] && giab_arg=(--giab-chr20 "$GIAB_CHR20_BAM")
    full_arg=()
    [[ -s "$DRAG_FULL_BQSR" ]] && full_arg=(--dragmap-full "$DRAG_FULL_BQSR")

    profile_cmd "07_control_bwa_and_giab" "compare_bams" -- \
        python3 "$PIPELINE_ROOT/scripts/compare_bams.py" \
        --dragmap-u1ab "$DRAG_U1AB_BQSR" \
        --bwa-u1ab "$BWA_U1AB_BQSR" \
        "${full_arg[@]}" \
        "${giab_arg[@]}" \
        --depth-region "${TUNE_WIN1:-20:10000001-11000000}" \
        --max-reads "${COMPARE_MAX_READS:-200000}" \
        --out-summary "$BENCH_DIR/bam_comparison.tsv" \
        --out-diffs "$BENCH_DIR/bam_read_diffs.tsv"

    if [[ "${CLEANUP_INTERMEDIATE_AFTER_CKPT:-1}" == "1" ]]; then
        rm -f "$BWA_U1AB_MD" "${BWA_U1AB_MD}.bai" "$DRAG_U1AB_BQSR" "${DRAG_U1AB_BQSR}.bai"
        rm -rf "$BWA_DIR/bqsr_bwa"
        log_info "Очищены временные BAM сравнения и bqsr_bwa после завершения compare_bams."
    fi

    ckpt_mark_done "07_control_bwa_and_giab__compare" "07_control_bwa_and_giab" "compare" "$(utc_now)" "$LAST_DURATION_SEC" "$LAST_PEAK_RSS_MB" "compare"
    emit_progress "subtask_done" "07_control_bwa_and_giab" "compare" 3 3 "$LAST_DURATION_SEC" "$LAST_PEAK_RSS_MB"
fi
