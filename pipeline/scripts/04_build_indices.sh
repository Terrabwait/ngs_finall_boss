#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_ROOT="${PIPELINE_ROOT:-$(cd "$SCRIPT_DIR/.." && pwd)}"
source "$PIPELINE_ROOT/config/pipeline.env"
source "$PIPELINE_ROOT/scripts/lib/checkpoint.sh"

FA_GZ="$PIPELINE_ROOT/$REF_FA_GZ"
FA="$PIPELINE_ROOT/$REF_FA"
DICT="$PIPELINE_ROOT/$REF_DICT"
DRAG_DIR="$PIPELINE_ROOT/$DRAGMAP_HT_DIR"
GTF_GZ_PATH="$PIPELINE_ROOT/$GTF_GZ"
GTF_OUT="$PIPELINE_ROOT/$GTF_FILE"

# 1. Распаковка hs37d5.fa + faidx + dict
if ! ckpt_is_done "04_build_indices__faidx_dict"; then
    emit_progress "subtask_start" "04_build_indices" "faidx_dict" 0 6 0 0
    if [[ ! -s "$FA" ]]; then
        verify_gzip "$FA_GZ"
        gzip -dc "$FA_GZ" > "${FA}.tmp"
        atomic_mv "${FA}.tmp" "$FA"
    fi
    sha256sum "$FA" > "${FA}.sha256"
    if [[ ! -s "${FA}.fai" || ! -s "$DICT" ]]; then
        profile_cmd "04_build_indices" "samtools_faidx" -- samtools faidx "$FA"
        rm -f "$DICT"
        profile_cmd "04_build_indices" "gatk_dict" -- gatk CreateSequenceDictionary -R "$FA" -O "$DICT"
    else
        log_info "Индексы ${FA}.fai и $DICT уже построены — пропуск."
    fi
    verify_nonempty "${FA}.fai"
    verify_nonempty "$DICT"
    ckpt_mark_done "04_build_indices__faidx_dict" "04_build_indices" "faidx_dict" "$(utc_now)" "${LAST_DURATION_SEC:-0}" "${LAST_PEAK_RSS_MB:-0}" "fa"
    emit_progress "subtask_done" "04_build_indices" "faidx_dict" 1 6 "${LAST_DURATION_SEC:-0}" "${LAST_PEAK_RSS_MB:-0}"
fi

# 2. Хеш-таблица DRAGMAP
if ! ckpt_is_done "04_build_indices__dragmap_ht"; then
    emit_progress "subtask_start" "04_build_indices" "dragmap_ht" 1 6 0 0
    mkdir -p "$DRAG_DIR"
    if [[ ! -s "$DRAG_DIR/hash_table.cfg" || ( ! -s "$DRAG_DIR/hash_table.cmp" && ! -s "$DRAG_DIR/hash_table.bin" ) ]]; then
        profile_cmd "04_build_indices" "dragmap_ht" -- \
            dragen-os --build-hash-table true --ht-reference "$FA" --output-directory "$DRAG_DIR" --ht-num-threads "${DRAGMAP_HT_THREADS:-16}"
    else
        log_info "Хеш-таблица DRAGMAP уже построена в $DRAG_DIR — пропуск пересборки."
    fi
    verify_nonempty "$DRAG_DIR/hash_table.cfg"
    if [[ -s "$DRAG_DIR/hash_table.cmp" ]]; then
        verify_nonempty "$DRAG_DIR/hash_table.cmp"
    else
        verify_nonempty "$DRAG_DIR/hash_table.bin"
    fi
    ckpt_mark_done "04_build_indices__dragmap_ht" "04_build_indices" "dragmap_ht" "$(utc_now)" "${LAST_DURATION_SEC:-0}" "${LAST_PEAK_RSS_MB:-0}" "dragmap_ht"
    emit_progress "subtask_done" "04_build_indices" "dragmap_ht" 2 6 "${LAST_DURATION_SEC:-0}" "${LAST_PEAK_RSS_MB:-0}"
fi

# 3. Индекс BWA
if ! ckpt_is_done "04_build_indices__bwa"; then
    emit_progress "subtask_start" "04_build_indices" "bwa_index" 2 6 0 0
    if [[ ! -s "${FA}.bwt" || ! -s "${FA}.sa" ]]; then
        profile_cmd "04_build_indices" "bwa_index" -- bwa index "$FA"
    else
        log_info "Индекс BWA для $FA уже построен — пропуск пересборки."
    fi
    verify_nonempty "${FA}.bwt"
    ckpt_mark_done "04_build_indices__bwa" "04_build_indices" "bwa_index" "$(utc_now)" "${LAST_DURATION_SEC:-0}" "${LAST_PEAK_RSS_MB:-0}" "bwa"
    emit_progress "subtask_done" "04_build_indices" "bwa_index" 3 6 "${LAST_DURATION_SEC:-0}" "${LAST_PEAK_RSS_MB:-0}"
fi

# 4. Индексация known-sites VCF для GATK BQSR
if ! ckpt_is_done "04_build_indices__known_sites"; then
    emit_progress "subtask_start" "04_build_indices" "known_sites" 3 6 0 0
    t0="$(epoch_now)"
    for ks_rel in "$DBSNP_VCF" "$MILLS_VCF" "$KG_INDELS_VCF"; do
        ks="$PIPELINE_ROOT/$ks_rel"
        verify_gzip "$ks"
        if [[ ! -s "${ks}.tbi" ]]; then
            # GATK legacy bundle иногда использует gzip без BGZF; при необходимости пересжимаем bgzip
            if ! tabix -f -p vcf "$ks" 2>/dev/null; then
                log_warn "Пересжатие $ks в BGZF для tabix..."
                gzip -dc "$ks" | bgzip -@ 4 -c > "${ks}.bgz.tmp"
                atomic_mv "${ks}.bgz.tmp" "$ks"
                tabix -f -p vcf "$ks"
            fi
        fi
        verify_nonempty "${ks}.tbi"
    done
    dur=$(( $(epoch_now) - t0 ))
    ckpt_mark_done "04_build_indices__known_sites" "04_build_indices" "known_sites" "$(utc_now)" "$dur" 0 "known_sites"
    emit_progress "subtask_done" "04_build_indices" "known_sites" 4 6 "$dur" 0
fi

# 5. Распаковка опционального Ensembl GTF для Qualimap
if ! ckpt_is_done "04_build_indices__gtf"; then
    emit_progress "subtask_start" "04_build_indices" "gtf" 4 6 0 0
    if [[ ! -s "$GTF_OUT" && -s "$GTF_GZ_PATH" ]]; then
        gzip -dc "$GTF_GZ_PATH" > "${GTF_OUT}.tmp"
        atomic_mv "${GTF_OUT}.tmp" "$GTF_OUT"
    fi
    if [[ -s "$GTF_OUT" ]]; then
        log_info "GTF для Qualimap подготовлен: $GTF_OUT"
    else
        log_info "Опциональный GTF не предоставлен ($GTF_GZ_PATH); Qualimap будет запущен без -gff."
    fi
    ckpt_mark_done "04_build_indices__gtf" "04_build_indices" "gtf" "$(utc_now)" 1 0 "gtf"
    emit_progress "subtask_done" "04_build_indices" "gtf" 5 6 1 0
fi

# 6. Генерация сбалансированных BED-окон аутосом 1-22 и окон chr20
if ! ckpt_is_done "04_build_indices__windows"; then
    emit_progress "subtask_start" "04_build_indices" "windows" 5 6 0 0
    inc_arg=()
    if [[ "${USE_CEPH18_BED:-1}" == "1" && -s "$PIPELINE_ROOT/$CEPH18_BED" ]]; then
        inc_arg=(--include-bed "$PIPELINE_ROOT/$CEPH18_BED")
    fi
    profile_cmd "04_build_indices" "generate_windows" -- \
        python3 "$PIPELINE_ROOT/scripts/generate_windows.py" \
        --fai "${FA}.fai" \
        --out-dir "$PIPELINE_ROOT/refs/bed" \
        --window-size "${CALL_WINDOW_SIZE_BP:-10000000}" \
        "${inc_arg[@]}" \
        --giab-bed "$PIPELINE_ROOT/$GIAB_TRUTH_BED" \
        --tune-win1 "${TUNE_WIN1:-20:10000001-11000000}" \
        --tune-win2 "${TUNE_WIN2:-20:15000001-16000000}" \
        --pad-bp "${TUNE_PAD_BP:-1000}"
    verify_nonempty "$PIPELINE_ROOT/refs/bed/autosomes_1_22.windows.bed"
    verify_nonempty "$PIPELINE_ROOT/refs/bed/eval_w1.bed"
    verify_nonempty "$PIPELINE_ROOT/refs/bed/eval_w2.bed"
    ckpt_mark_done "04_build_indices__windows" "04_build_indices" "windows" "$(utc_now)" "$LAST_DURATION_SEC" "$LAST_PEAK_RSS_MB" "windows"
    emit_progress "subtask_done" "04_build_indices" "windows" 6 6 "$LAST_DURATION_SEC" "$LAST_PEAK_RSS_MB"
fi
