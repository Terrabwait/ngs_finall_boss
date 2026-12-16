#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_ROOT="${PIPELINE_ROOT:-$(cd "$SCRIPT_DIR/.." && pwd)}"
source "$PIPELINE_ROOT/config/pipeline.env"
source "$PIPELINE_ROOT/scripts/lib/checkpoint.sh"

FA="$PIPELINE_ROOT/$REF_FA"
DRAG_HT="$PIPELINE_ROOT/$DRAGMAP_HT_DIR"
BQSR_BAM="$RESULTS_DIR/bam/sample/HG001.dragmap.bqsr.bam"
NORM_BASE_VCF="$RESULTS_DIR/vcf/HG001.speedseq.norm.vcf.gz"
TUNE_DIR="$RESULTS_DIR/tuning"
BENCH_DIR="$RESULTS_DIR/benchmark"
VCF_DIR="$RESULTS_DIR/vcf"
mkdir -p "$TUNE_DIR" "$BENCH_DIR" "$VCF_DIR"

W1_PAD_BED="$PIPELINE_ROOT/refs/bed/tune_w1.padded.bed"
W1_EVAL_BED="$PIPELINE_ROOT/refs/bed/eval_w1.bed"
W2_PAD_BED="$PIPELINE_ROOT/refs/bed/tune_w2.padded.bed"
W2_EVAL_BED="$PIPELINE_ROOT/refs/bed/eval_w2.bed"

run_happy_win() {
    local query_vcf="$1" eval_bed="$2" reg="$3" out_prefix="$4"
    if command -v hap.py >/dev/null 2>&1; then
        HGREF="$FA" hap.py "$PIPELINE_ROOT/$GIAB_TRUTH_VCF" "$query_vcf" \
            -r "$FA" -f "$eval_bed" -l "$reg" \
            --threads "${HAPPY_THREADS:-16}" -o "$out_prefix" >/dev/null 2>&1 || true
    fi
}

extract_f1_pair() {
    local summary_csv="$1"
    python3 - "$summary_csv" <<'PYEOF'
import csv, sys
p = sys.argv[1]
pass_f1, all_f1 = {}, {}
try:
    with open(p, "r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            vt = r.get("Type")
            if vt not in ("SNP", "INDEL"):
                continue
            flt = r.get("Filter")
            val = float(r.get("METRIC.F1_Score") or 0.0)
            if flt == "PASS":
                pass_f1[vt] = val
            elif flt == "ALL":
                all_f1[vt] = val
except FileNotFoundError:
    pass
snp_f1 = pass_f1.get("SNP", all_f1.get("SNP", 0.0))
indel_f1 = pass_f1.get("INDEL", all_f1.get("INDEL", 0.0))
print(f"{snp_f1:.6f}\t{indel_f1:.6f}\t{0.5*(snp_f1+indel_f1):.6f}")
PYEOF
}

build_filter_expr() {
    local dp="$1" qual="$2" mqm="${3:-0}"
    if [[ "${mqm:-0}" -gt 0 ]]; then
        printf 'QUAL>=%s && FORMAT/DP>=%s && INFO/MQM>=%s' "$qual" "$dp" "$mqm"
    else
        printf 'QUAL>=%s && FORMAT/DP>=%s' "$qual" "$dp"
    fi
}

GRID_TSV="$TUNE_DIR/tuning_grid.tsv"
if [[ ! -f "$GRID_TSV" ]]; then
    printf "step\tparam_name\tparam_value\twindow\tsnp_f1\tindel_f1\tmean_f1\n" > "$GRID_TSV"
fi

# 1. Тюнинг DRAGMAP Aligner.sw-all на окне W1
if ! ckpt_is_done "09_tune_and_filter__dragmap_sw"; then
    emit_progress "subtask_start" "09_tune_and_filter" "dragmap_sw" 0 4 0 0
    if dragen-os --help 2>&1 | grep -q -- '--sw-all'; then
        w1_bam="$TUNE_DIR/w1_subset.bam"
        samtools view -b -L "$W1_PAD_BED" "$BQSR_BAM" > "$w1_bam"
        samtools collate -u -O "$w1_bam" "$TUNE_DIR/w1_col" | \
            samtools fastq -1 "$TUNE_DIR/w1_R1.fq.gz" -2 "$TUNE_DIR/w1_R2.fq.gz" -0 /dev/null -s /dev/null -
        dragen-os -r "$DRAG_HT" -1 "$TUNE_DIR/w1_R1.fq.gz" -2 "$TUNE_DIR/w1_R2.fq.gz" \
            --num-threads "${DRAGMAP_THREADS:-16}" --sw-all 1 \
            --RGID "TUNE.W1" --RGSM "HG001" 2>"$LOG_DIR/dragmap_sw_all.log" | \
            samtools sort -T "$PIPELINE_TMP_DIR/sort_w1_sw" -@ 4 -o "$TUNE_DIR/w1_sw_all.bam" -
        samtools index "$TUNE_DIR/w1_sw_all.bam"
        ss_tmp="$PIPELINE_TMP_DIR/speedseq_w1_sw"
        rm -rf "$ss_tmp"
        speedseq var -K "$PIPELINE_ROOT/bin/speedseq.config" -T "$ss_tmp" -t "${SPEEDSEQ_THREADS:-16}" -q 1 \
            -w "$W1_PAD_BED" -o "$TUNE_DIR/w1_sw_all" "$FA" "$TUNE_DIR/w1_sw_all.bam"
        rm -rf "$ss_tmp"
        bcftools norm -c x -m -any -f "$FA" -Oz -o "$TUNE_DIR/w1_sw_all.norm.vcf.gz" "$TUNE_DIR/w1_sw_all.vcf.gz"
        bcftools index -t -f "$TUNE_DIR/w1_sw_all.norm.vcf.gz"
        run_happy_win "$TUNE_DIR/w1_sw_all.norm.vcf.gz" "$W1_EVAL_BED" "$TUNE_WIN1" "$BENCH_DIR/tune_w1_sw_all"
        read -r sf1 if1 mf1 < <(extract_f1_pair "$BENCH_DIR/tune_w1_sw_all.summary.csv")
        printf "dragmap_sw\tsw-all\t1\t%s\t%s\t%s\t%s\n" "$TUNE_WIN1" "$sf1" "$if1" "$mf1" >> "$GRID_TSV"
        if [[ "${CLEANUP_INTERMEDIATE_AFTER_CKPT:-1}" == "1" ]]; then
            rm -f "$w1_bam" "$TUNE_DIR/w1_R1.fq.gz" "$TUNE_DIR/w1_R2.fq.gz" \
                "$TUNE_DIR"/w1_sw_all.* "$TUNE_DIR"/w1_col* \
                "$BENCH_DIR"/tune_w1_sw_all.vcf.gz*
        fi
    else
        log_info "Установленный dragen-os не поддерживает флаг --sw-all; фиксируем sw-all=default."
        printf "dragmap_sw\tsw-all\tunsupported_default\t%s\t0\t0\t0\n" "$TUNE_WIN1" >> "$GRID_TSV"
    fi
    ckpt_mark_done "09_tune_and_filter__dragmap_sw" "09_tune_and_filter" "dragmap_sw" "$(utc_now)" 1 0 "sw"
    emit_progress "subtask_done" "09_tune_and_filter" "dragmap_sw" 1 4 1 0
fi

# 2. Свип SpeedSeq var -q на окне W1
if ! ckpt_is_done "09_tune_and_filter__speedseq_q"; then
    emit_progress "subtask_start" "09_tune_and_filter" "speedseq_q" 1 4 0 0
    for qval in ${TUNE_QUAL_SWEEP:-1 5 10 20}; do
        q_pref="$TUNE_DIR/w1_q${qval}"
        ss_tmp="$PIPELINE_TMP_DIR/speedseq_w1_q${qval}"
        rm -rf "$ss_tmp"
        speedseq var -K "$PIPELINE_ROOT/bin/speedseq.config" -T "$ss_tmp" \
            -t "${SPEEDSEQ_THREADS:-16}" -q "$qval" -w "$W1_PAD_BED" \
            -o "$q_pref" "$FA" "$BQSR_BAM"
        rm -rf "$ss_tmp"
        bcftools norm -c x -m -any -f "$FA" -Oz -o "${q_pref}.norm.vcf.gz" "${q_pref}.vcf.gz"
        bcftools index -t -f "${q_pref}.norm.vcf.gz"
        run_happy_win "${q_pref}.norm.vcf.gz" "$W1_EVAL_BED" "$TUNE_WIN1" "$BENCH_DIR/tune_w1_q${qval}"
        read -r sf1 if1 mf1 < <(extract_f1_pair "$BENCH_DIR/tune_w1_q${qval}.summary.csv")
        printf "speedseq_q\tmin_qual\t%s\t%s\t%s\t%s\t%s\n" "$qval" "$TUNE_WIN1" "$sf1" "$if1" "$mf1" >> "$GRID_TSV"
        if [[ "${CLEANUP_INTERMEDIATE_AFTER_CKPT:-1}" == "1" ]]; then
            rm -f "${q_pref}.vcf.gz"* "${q_pref}.norm.vcf.gz"* "$BENCH_DIR/tune_w1_q${qval}.vcf.gz"*
        fi
    done
    ckpt_mark_done "09_tune_and_filter__speedseq_q" "09_tune_and_filter" "speedseq_q" "$(utc_now)" 1 0 "q_sweep"
    emit_progress "subtask_done" "09_tune_and_filter" "speedseq_q" 2 4 1 0
fi

# 3. Сетка фильтров bcftools на W1 и выбор лучших порогов
BEST_ENV="$TUNE_DIR/best_params.env"
if ! ckpt_is_done "09_tune_and_filter__bcftools_grid"; then
    emit_progress "subtask_start" "09_tune_and_filter" "bcftools_grid" 2 4 0 0
    best_mf1="-1.0"
    best_dp="${FILTER_SNV_DP_MIN:-4}"
    best_qual="${FILTER_SNV_QUAL_MIN:-10}"
    best_mqm="${FILTER_MQM_MIN:-25}"

    # Сначала замер базового (без доп. фильтра) на W1
    run_happy_win "$NORM_BASE_VCF" "$W1_EVAL_BED" "$TUNE_WIN1" "$BENCH_DIR/tune_w1_base"
    read -r sf1 if1 mf1 < <(extract_f1_pair "$BENCH_DIR/tune_w1_base.summary.csv")
    printf "baseline\tnone\tunfiltered\t%s\t%s\t%s\t%s\n" "$TUNE_WIN1" "$sf1" "$if1" "$mf1" >> "$GRID_TSV"

    for dp in 2 4 6; do
        for qual in 1 10 20; do
            for mqm in 0 25; do
                tag="dp${dp}_q${qual}_mqm${mqm}"
                fexpr="$(build_filter_expr "$dp" "$qual" "$mqm")"
                fvcf="$TUNE_DIR/w1_${tag}.vcf.gz"
                bcftools view -r "$TUNE_WIN1" "$NORM_BASE_VCF" | \
                    bcftools filter -s "LOW_CONF" -m + \
                    -i "$fexpr" \
                    -Oz -o "$fvcf"
                bcftools index -t -f "$fvcf"
                run_happy_win "$fvcf" "$W1_EVAL_BED" "$TUNE_WIN1" "$BENCH_DIR/tune_w1_${tag}"
                read -r sf1 if1 mf1 < <(extract_f1_pair "$BENCH_DIR/tune_w1_${tag}.summary.csv")
                printf "bcftools_filter\tdp_qual_mqm\t%s\t%s\t%s\t%s\t%s\n" "$tag" "$TUNE_WIN1" "$sf1" "$if1" "$mf1" >> "$GRID_TSV"
                if [[ "${CLEANUP_INTERMEDIATE_AFTER_CKPT:-1}" == "1" ]]; then
                    rm -f "$fvcf" "${fvcf}.tbi" "$BENCH_DIR/tune_w1_${tag}.vcf.gz"*
                fi
                if python3 -c "import sys; sys.exit(0 if float('$mf1') > float('$best_mf1') else 1)"; then
                    best_mf1="$mf1"
                    best_dp="$dp"
                    best_qual="$qual"
                    best_mqm="$mqm"
                fi
            done
        done
    done

    cat > "$BEST_ENV" <<EOF
BEST_DP_MIN=$best_dp
BEST_QUAL_MIN=$best_qual
BEST_MQM_MIN=$best_mqm
BEST_W1_MEAN_F1=$best_mf1
EOF

    # Слепая проверка на контрольном окне W2
    if [[ "$PIPELINE_MODE" != "pilot" && -s "$W2_EVAL_BED" ]]; then
        run_happy_win "$NORM_BASE_VCF" "$W2_EVAL_BED" "$TUNE_WIN2" "$BENCH_DIR/holdout_w2_base"
        w2_expr="$(build_filter_expr "$best_dp" "$best_qual" "$best_mqm")"
        bcftools view -r "$TUNE_WIN2" "$NORM_BASE_VCF" | \
            bcftools filter -s "LOW_CONF" -m + \
            -i "$w2_expr" \
            -Oz -o "$TUNE_DIR/w2_best.vcf.gz"
        bcftools index -t -f "$TUNE_DIR/w2_best.vcf.gz"
        run_happy_win "$TUNE_DIR/w2_best.vcf.gz" "$W2_EVAL_BED" "$TUNE_WIN2" "$BENCH_DIR/holdout_w2_best"
        if [[ "${CLEANUP_INTERMEDIATE_AFTER_CKPT:-1}" == "1" ]]; then
            rm -f "$TUNE_DIR/w2_best.vcf.gz"* "$BENCH_DIR/holdout_w2_base.vcf.gz"* "$BENCH_DIR/holdout_w2_best.vcf.gz"*
        fi
    fi

    ckpt_mark_done "09_tune_and_filter__bcftools_grid" "09_tune_and_filter" "bcftools_grid" "$(utc_now)" 1 0 "grid"
    emit_progress "subtask_done" "09_tune_and_filter" "bcftools_grid" 3 4 1 0
fi

# 4. Применение лучших фильтров ко всему итоговому VCF и финальный hap.py
FINAL_VCF="$VCF_DIR/HG001.final.filtered.vcf.gz"
if ! ckpt_is_done "09_tune_and_filter__apply_full"; then
    source "$BEST_ENV"
    emit_progress "subtask_start" "09_tune_and_filter" "apply_full" 3 4 0 0
    full_expr="$(build_filter_expr "$BEST_DP_MIN" "$BEST_QUAL_MIN" "${BEST_MQM_MIN:-0}")"
    profile_cmd "09_tune_and_filter" "filter_full_vcf" -- \
        bcftools filter -s "LOW_CONF" -m + \
        -i "$full_expr" \
        --threads 8 -Oz -o "${FINAL_VCF}.tmp" "$NORM_BASE_VCF"
    atomic_mv "${FINAL_VCF}.tmp" "$FINAL_VCF"
    bcftools index -t -f "$FINAL_VCF"
    verify_vcf_gz "$FINAL_VCF"

    bcftools stats -F "$FA" -s - "$FINAL_VCF" > "$VCF_DIR/HG001.final.filtered.bcftools_stats.txt"
    if command -v plot-vcfstats >/dev/null 2>&1; then
        plot-vcfstats -p "$VCF_DIR/vcfstats_plots" "$VCF_DIR/HG001.final.filtered.bcftools_stats.txt" || true
    fi

    if command -v hap.py >/dev/null 2>&1; then
        if [[ "$PIPELINE_MODE" == "pilot" ]]; then
            HGREF="$FA" hap.py "$PIPELINE_ROOT/$GIAB_TRUTH_VCF" "$FINAL_VCF" \
                -r "$FA" -f "$W1_EVAL_BED" -l "$TUNE_WIN1" \
                --threads "${HAPPY_THREADS:-16}" -o "$BENCH_DIR/happy_final_pilot" || true
        else
            HGREF="$FA" hap.py "$PIPELINE_ROOT/$GIAB_TRUTH_VCF" "$FINAL_VCF" \
                -r "$FA" -f "$PIPELINE_ROOT/$GIAB_TRUTH_BED" \
                --threads "${HAPPY_THREADS:-16}" -o "$BENCH_DIR/happy_final_autosomes" || true
        fi
    fi

    ckpt_mark_done "09_tune_and_filter__apply_full" "09_tune_and_filter" "apply_full" "$(utc_now)" "$LAST_DURATION_SEC" "$LAST_PEAK_RSS_MB" "final_filter"
    emit_progress "subtask_done" "09_tune_and_filter" "apply_full" 4 4 "$LAST_DURATION_SEC" "$LAST_PEAK_RSS_MB"
fi
