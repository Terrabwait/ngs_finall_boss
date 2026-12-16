#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_ROOT="${PIPELINE_ROOT:-$(cd "$SCRIPT_DIR/.." && pwd)}"
source "$PIPELINE_ROOT/config/pipeline.env"
source "$PIPELINE_ROOT/scripts/lib/checkpoint.sh"

FINAL_VCF="$RESULTS_DIR/vcf/HG001.final.filtered.vcf.gz"
SNPEFF_DIR="$RESULTS_DIR/vcf/snpeff"
mkdir -p "$SNPEFF_DIR"

verify_vcf_gz "$FINAL_VCF"

if ! command -v snpEff >/dev/null 2>&1; then
    log_warn "snpEff не найден в PATH/bin — пропускаем аннотацию с предупреждением."
    exit 0
fi

ANN_VCF="$SNPEFF_DIR/HG001.annotated.vcf.gz"
NO_ANN_VCF="$SNPEFF_DIR/HG001.no_ann.vcf.gz"

emit_progress "subtask_start" "10_annotate_snpeff" "snpeff" 0 1 0 0
profile_cmd "10_annotate_snpeff" "snpeff_ann" -- \
    bash -c "set -euo pipefail; snpEff -Xmx${SNPEFF_JAVA_MEM:-16g} ann -stats '$SNPEFF_DIR/HG001.snpeff.html' -csvStats '$SNPEFF_DIR/HG001.snpeff.csv' '${SNPEFF_GENOME:-GRCh37.75}' '$FINAL_VCF' | bgzip -@ 4 -c > '${ANN_VCF}.tmp'"
atomic_mv "${ANN_VCF}.tmp" "$ANN_VCF"
bcftools index -t -f "$ANN_VCF"

# Вынос записей без аннотации INFO/ANN в отдельный VCF и подсчёт вариантов
bcftools view -i 'INFO/ANN=="."' -Oz -o "${NO_ANN_VCF}.tmp" "$ANN_VCF"
atomic_mv "${NO_ANN_VCF}.tmp" "$NO_ANN_VCF"
bcftools index -t -f "$NO_ANN_VCF"

total_var="$(bcftools view -H "$ANN_VCF" | wc -l | tr -d ' ')"
no_ann_var="$(bcftools view -H "$NO_ANN_VCF" | wc -l | tr -d ' ')"
ann_var=$((total_var - no_ann_var))

{
    printf "metric\tcount\n"
    printf "total_variants\t%s\n" "$total_var"
    printf "annotated_with_ANN\t%s\n" "$ann_var"
    printf "without_ANN\t%s\n" "$no_ann_var"
} > "$SNPEFF_DIR/annotation_counts.tsv"

log_info "snpEff завершён: всего=$total_var, с INFO/ANN=$ann_var, без INFO/ANN=$no_ann_var"
emit_progress "subtask_done" "10_annotate_snpeff" "snpeff" 1 1 "$LAST_DURATION_SEC" "$LAST_PEAK_RSS_MB"
