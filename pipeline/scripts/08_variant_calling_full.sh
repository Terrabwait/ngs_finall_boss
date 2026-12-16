#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_ROOT="${PIPELINE_ROOT:-$(cd "$SCRIPT_DIR/.." && pwd)}"
source "$PIPELINE_ROOT/config/pipeline.env"
source "$PIPELINE_ROOT/scripts/lib/checkpoint.sh"

FA="$PIPELINE_ROOT/$REF_FA"
BQSR_BAM="$RESULTS_DIR/bam/sample/HG001.dragmap.bqsr.bam"
VCF_DIR="$RESULTS_DIR/vcf"
VCF_CHR_DIR="$VCF_DIR/by_chrom"
BENCH_DIR="$RESULTS_DIR/benchmark"
mkdir -p "$VCF_CHR_DIR" "$BENCH_DIR"

verify_bam "$BQSR_BAM"

run_happy_or_fallback() {
    local truth_vcf="$1" query_vcf="$2" eval_bed="$3" out_prefix="$4" region="${5:-}"
    local region_args=()
    [[ -n "$region" ]] && region_args=(-l "$region")

    if command -v hap.py >/dev/null 2>&1; then
        HGREF="$FA" hap.py "$truth_vcf" "$query_vcf" \
            -r "$FA" -f "$eval_bed" "${region_args[@]}" \
            --threads "${HAPPY_THREADS:-16}" \
            -o "$out_prefix"
    elif command -v rtg >/dev/null 2>&1; then
        log_warn "hap.py не найден; выполняем fallback через rtg vcfeval."
        rtg vcfeval -b "$truth_vcf" -c "$query_vcf" -t "$FA" --evaluation-regions "$eval_bed" \
            -T "${HAPPY_THREADS:-16}" -o "${out_prefix}_rtg"
    else
        log_warn "Ни hap.py, ни rtg vcfeval не найдены — пропускаем сравнение $out_prefix."
    fi
}

RAW_BASE_VCF="$VCF_DIR/HG001.speedseq.raw.vcf.gz"
NORM_BASE_VCF="$VCF_DIR/HG001.speedseq.norm.vcf.gz"

if [[ "$PIPELINE_MODE" == "pilot" ]]; then
    if ! ckpt_is_done "08_variant_calling_full__pilot"; then
        emit_progress "subtask_start" "08_variant_calling_full" "pilot_chr20" 0 1 0 0
        ss_tmp="$PIPELINE_TMP_DIR/speedseq_pilot"
        rm -rf "$ss_tmp"
        profile_cmd "08_variant_calling_full" "speedseq_pilot" -- \
            speedseq var \
            -K "$PIPELINE_ROOT/bin/speedseq.config" \
            -T "$ss_tmp" \
            -t "${SPEEDSEQ_THREADS:-16}" \
            -q "${SPEEDSEQ_MIN_QUAL:-1}" \
            -w "$PIPELINE_ROOT/$PILOT_CALL_BED" \
            -o "$VCF_CHR_DIR/HG001.pilot" \
            "$FA" "$BQSR_BAM"
        rm -rf "$ss_tmp"
        mv -f "$VCF_CHR_DIR/HG001.pilot.vcf.gz" "$RAW_BASE_VCF"
        bcftools index -t -f "$RAW_BASE_VCF"
        ckpt_mark_done "08_variant_calling_full__pilot" "08_variant_calling_full" "pilot_chr20" "$(utc_now)" "$LAST_DURATION_SEC" "$LAST_PEAK_RSS_MB" "pilot"
        emit_progress "subtask_done" "08_variant_calling_full" "pilot_chr20" 1 1 "$LAST_DURATION_SEC" "$LAST_PEAK_RSS_MB"
    fi
else
    # Полный прогон: похромосомные подчекпойнты для аутосом 1..22
    if ! ( ckpt_is_done "08_variant_calling_full__concat" && [[ -s "$RAW_BASE_VCF" ]] ); then
        CHR_VCFS=()
        for chr in $(seq 1 22); do
            sub_id="08_variant_calling_full__chr${chr}"
            chr_bed="$PIPELINE_ROOT/refs/bed/by_chrom/chr${chr}.windows.bed"
            chr_prefix="$VCF_CHR_DIR/HG001.chr${chr}"
            chr_vcf="${chr_prefix}.vcf.gz"
            CHR_VCFS+=("$chr_vcf")

            if ckpt_is_done "$sub_id" && [[ -s "$chr_vcf" ]]; then
                continue
            fi

            emit_progress "subtask_start" "08_variant_calling_full" "chr${chr}" "$((chr - 1))" 22 0 0
            ss_tmp="$PIPELINE_TMP_DIR/speedseq_chr${chr}"
            rm -rf "$ss_tmp"
            profile_cmd "08_variant_calling_full" "speedseq_chr${chr}" -- \
                speedseq var \
                -K "$PIPELINE_ROOT/bin/speedseq.config" \
                -T "$ss_tmp" \
                -t "${SPEEDSEQ_THREADS:-16}" \
                -q "${SPEEDSEQ_MIN_QUAL:-1}" \
                -w "$chr_bed" \
                -o "$chr_prefix" \
                "$FA" "$BQSR_BAM"
            rm -rf "$ss_tmp"

            verify_gzip "$chr_vcf"
            bcftools index -t -f "$chr_vcf"
            ckpt_mark_done "$sub_id" "08_variant_calling_full" "chr${chr}" "$(utc_now)" "$LAST_DURATION_SEC" "$LAST_PEAK_RSS_MB" "chr${chr}"
            emit_progress "subtask_done" "08_variant_calling_full" "chr${chr}" "$chr" 22 "$LAST_DURATION_SEC" "$LAST_PEAK_RSS_MB"
        done

        if ! ckpt_is_done "08_variant_calling_full__concat"; then
            profile_cmd "08_variant_calling_full" "concat" -- \
                bcftools concat -a -D --threads 8 -Oz -o "${RAW_BASE_VCF}.tmp" "${CHR_VCFS[@]}"
            atomic_mv "${RAW_BASE_VCF}.tmp" "$RAW_BASE_VCF"
            bcftools index -t -f "$RAW_BASE_VCF"
            ckpt_mark_done "08_variant_calling_full__concat" "08_variant_calling_full" "concat" "$(utc_now)" "$LAST_DURATION_SEC" "$LAST_PEAK_RSS_MB" "concat"

            if [[ "${CLEANUP_INTERMEDIATE_AFTER_CKPT:-1}" == "1" ]]; then
                rm -f "$VCF_CHR_DIR"/HG001.chr*.vcf.gz*
                log_info "Временные по-хромосомные VCF удалены после объединения."
            fi
        fi
    else
        log_info "Объединённый $RAW_BASE_VCF уже готов (чекпойнт concat OK) — пропуск повторного коллинга по хромосомам."
    fi
fi

# Нормализация, проверка имени образца, bcftools stats и baseline hap.py
if ! ckpt_is_done "08_variant_calling_full__norm_bench"; then
    profile_cmd "08_variant_calling_full" "norm" -- \
        bcftools norm -c x -m -any -f "$FA" --threads 8 -Oz -o "${NORM_BASE_VCF}.tmp" "$RAW_BASE_VCF"
    atomic_mv "${NORM_BASE_VCF}.tmp" "$NORM_BASE_VCF"
    bcftools index -t -f "$NORM_BASE_VCF"
    verify_vcf_gz "$NORM_BASE_VCF"

    if [[ "${CLEANUP_INTERMEDIATE_AFTER_CKPT:-1}" == "1" ]]; then
        rm -f "$RAW_BASE_VCF" "${RAW_BASE_VCF}.tbi"
    fi

    sample_list="$(bcftools query -l "$NORM_BASE_VCF" | tr '\n' ' ')"
    log_info "Образец(цы) в нормализованном VCF: $sample_list"
    bcftools stats -F "$FA" -s - "$NORM_BASE_VCF" > "$VCF_DIR/HG001.speedseq.norm.bcftools_stats.txt"

    if [[ "$PIPELINE_MODE" == "pilot" ]]; then
        run_happy_or_fallback "$PIPELINE_ROOT/$GIAB_TRUTH_VCF" "$NORM_BASE_VCF" \
            "$PIPELINE_ROOT/$PILOT_EVAL_BED" "$BENCH_DIR/happy_base_pilot" "$PILOT_EVAL_REGION"
    else
        run_happy_or_fallback "$PIPELINE_ROOT/$GIAB_TRUTH_VCF" "$NORM_BASE_VCF" \
            "$PIPELINE_ROOT/$GIAB_TRUTH_BED" "$BENCH_DIR/happy_base_autosomes"
    fi
    ckpt_mark_done "08_variant_calling_full__norm_bench" "08_variant_calling_full" "norm_bench" "$(utc_now)" "$LAST_DURATION_SEC" "$LAST_PEAK_RSS_MB" "bench"
fi
