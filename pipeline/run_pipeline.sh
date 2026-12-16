#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# Главный оркестратор возобновляемого NGS-пайплайна HG001 (NA12878)
# Целевой сервер: aldan (16 CPU, 128 GB RAM, бюджет 24 часа)
# ==============================================================================

PIPELINE_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export PIPELINE_ROOT

CONFIG_FILE="$PIPELINE_ROOT/config/pipeline.env"
PIPELINE_MODE="full"
FROM_STAGE=""
ONLY_STAGE=""
FORCE_STAGES=()
SKIP_STAGES=()
SHOW_STATUS=0
DRY_RUN=0

usage() {
    cat <<'EOF'
Usage: ./run_pipeline.sh [options]
(Предварительный conda activate НЕ требуется: каждая утилита запускается через свой вход в bin/.)

Режимы запуска и восстановления:
  --resume                Продолжить с последней незавершённой контрольной точки (по умолчанию)
  --pilot                 Быстрый тестовый прогон (1 часть U1a + окно chr20) в results_pilot/
  --from-stage ID         Начать проверку/выполнение с указанного этапа
  --only-stage ID         Выполнить только указанный этап
  --force-stage ID        Сбросить чекпойнт этапа и пересчитать заново (можно повторять)
  --skip-stage ID         Пропустить этап (можно повторять)
  --status                Показать статусы всех этапов, память и текущий ETA без запуска
  --dry-run               Показать план выполнения и проверить конфиги без запуска вычислений
  --config FILE           Альтернативный файл конфигурации (по умолчанию config/pipeline.env)
  -h, --help              Показать эту справку

Этапы пайплайна:
  00_entrypoints            Генерация входов в 7 окружений (без activate) и speedseq.config
  01_prepare_inputs         Проверка загруженных FASTQ/референсов (MD5) и парности (0 ГБ копий)
  02_qc_raw                 FastQC + потоковый fastp (QC-only) на сырых чтениях
  03_trim_galore            Тримминг Trim Galore v2.6.0 (Rust) + FastQC
  04_build_indices          Индексация hs37d5 (faidx, dict, DRAGMAP HT, BWA, BED-окна)
  05_align_dragmap          Картирование DRAGMAP (4 библиотеки x 2 лейна) + RG
  06_bam_prep_dragmap       MarkDuplicates, Qualimap (GTF), параллельный BQSR и plotCoverage
  07_control_bwa_and_giab   Контроль BWA-MEM (U1a+U1b) и срез GIAB BAM (chr20)
  08_variant_calling_full   SpeedSeq var (FreeBayes) по аутосомам 1-22 + norm + hap.py
  09_tune_and_filter        Тюнинг параметров на chr20 (W1/W2) и фильтрация полного VCF
  10_annotate_snpeff        Аннотация snpEff (GRCh37.75) и вынос без INFO/ANN
  11_multiqc_summary        Сборка Custom Content таблиц и итоговый MultiQC
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --resume) shift ;;
        --pilot) PIPELINE_MODE="pilot"; shift ;;
        --from-stage) FROM_STAGE="$2"; shift 2 ;;
        --only-stage) ONLY_STAGE="$2"; shift 2 ;;
        --force-stage) FORCE_STAGES+=("$2"); shift 2 ;;
        --skip-stage) SKIP_STAGES+=("$2"); shift 2 ;;
        --status) SHOW_STATUS=1; shift ;;
        --dry-run) DRY_RUN=1; shift ;;
        --config) CONFIG_FILE="$2"; shift 2 ;;
        -h|--help) usage; exit 0 ;;
        *) echo "[ERROR] Неизвестный аргумент: $1" >&2; usage; exit 2 ;;
    esac
done

if [[ ! -f "$CONFIG_FILE" ]]; then
    echo "[ERROR] Файл конфигурации не найден: $CONFIG_FILE" >&2
    exit 1
fi

source "$CONFIG_FILE"
export PIPELINE_MODE

if [[ "$PIPELINE_MODE" == "pilot" ]]; then
    export RESULTS_DIR="$PIPELINE_ROOT/results_pilot"
    export STATE_DIR="$PIPELINE_ROOT/state_pilot"
    export LOG_DIR="$PIPELINE_ROOT/logs_pilot"
else
    export RESULTS_DIR="$PIPELINE_ROOT/results"
    export STATE_DIR="$PIPELINE_ROOT/state"
    export LOG_DIR="$PIPELINE_ROOT/logs"
fi
export PATH="$PIPELINE_ROOT/bin:$PATH"

STAGES=(
    "00_entrypoints"
    "01_prepare_inputs"
    "02_qc_raw"
    "03_trim_galore"
    "04_build_indices"
    "05_align_dragmap"
    "06_bam_prep_dragmap"
    "07_control_bwa_and_giab"
    "08_variant_calling_full"
    "09_tune_and_filter"
    "10_annotate_snpeff"
    "11_multiqc_summary"
)

stage_script() {
    case "$1" in
        00_entrypoints)          echo "$PIPELINE_ROOT/scripts/00_setup_entrypoints_and_env.sh" ;;
        01_prepare_inputs)       echo "$PIPELINE_ROOT/scripts/01_prepare_inputs.sh" ;;
        02_qc_raw)               echo "$PIPELINE_ROOT/scripts/02_qc_raw.sh" ;;
        03_trim_galore)          echo "$PIPELINE_ROOT/scripts/03_trim_galore.sh" ;;
        04_build_indices)        echo "$PIPELINE_ROOT/scripts/04_build_indices.sh" ;;
        05_align_dragmap)        echo "$PIPELINE_ROOT/scripts/05_align_dragmap.sh" ;;
        06_bam_prep_dragmap)     echo "$PIPELINE_ROOT/scripts/06_bam_prep_dragmap.sh" ;;
        07_control_bwa_and_giab) echo "$PIPELINE_ROOT/scripts/07_control_bwa_and_giab.sh" ;;
        08_variant_calling_full) echo "$PIPELINE_ROOT/scripts/08_variant_calling_full.sh" ;;
        09_tune_and_filter)      echo "$PIPELINE_ROOT/scripts/09_tune_and_filter.sh" ;;
        10_annotate_snpeff)      echo "$PIPELINE_ROOT/scripts/10_annotate_snpeff.sh" ;;
        11_multiqc_summary)      echo "$PIPELINE_ROOT/scripts/11_multiqc_summary.sh" ;;
        *) echo "" ;;
    esac
}

in_array() {
    local needle="$1"
    shift
    local item
    for item in "$@"; do
        [[ "$item" == "$needle" ]] && return 0
    done
    return 1
}

PYTHON_BIN="$(command -v python3 || command -v python || true)"

# Проверка режима --status без создания лишних локов
if [[ "$SHOW_STATUS" -eq 1 ]]; then
    if [[ -z "$PYTHON_BIN" ]]; then
        echo "[ERROR] python3/python не найден для --status." >&2
        exit 1
    fi
    "$PYTHON_BIN" "$PIPELINE_ROOT/scripts/eta_monitor.py" \
        --weights "$PIPELINE_ROOT/$STAGE_WEIGHTS_JSON" \
        --events "$STATE_DIR/progress_events.jsonl" \
        --checkpoints "$STATE_DIR/checkpoints" \
        --pipeline-log "$LOG_DIR/pipeline.log" \
        --monitor-log "$LOG_DIR/eta_monitor.log" \
        --status-file "$LOG_DIR/eta_status.txt" \
        --work-dir "$PIPELINE_ROOT" \
        --budget-hours "${BUDGET_HOURS:-24}" \
        --mode "$PIPELINE_MODE" \
        --once
    exit 0
fi

# Построение списка активных этапов
ACTIVE_STAGES=()
FROM_REACHED=0
[[ -z "$FROM_STAGE" ]] && FROM_REACHED=1

for st in "${STAGES[@]}"; do
    if [[ -n "$ONLY_STAGE" ]]; then
        [[ "$st" == "$ONLY_STAGE" ]] && ACTIVE_STAGES+=("$st")
        continue
    fi
    if [[ "$FROM_REACHED" -eq 0 ]]; then
        if [[ "$st" == "$FROM_STAGE" ]]; then
            FROM_REACHED=1
        else
            continue
        fi
    fi
    if [[ ${#SKIP_STAGES[@]} -gt 0 ]] && in_array "$st" "${SKIP_STAGES[@]}"; then
        continue
    fi
    ACTIVE_STAGES+=("$st")
done

if [[ ${#ACTIVE_STAGES[@]} -eq 0 ]]; then
    echo "[ERROR] Ни один этап не выбран для запуска (проверьте --from-stage / --only-stage / --skip-stage)." >&2
    exit 2
fi

if [[ "$DRY_RUN" -eq 1 ]]; then
    echo "[DRY-RUN] Режим: $PIPELINE_MODE | Конфиг: $CONFIG_FILE"
    echo "[DRY-RUN] Серверные квоты: CPU=${TOTAL_CPUS}, RAM=${TOTAL_RAM_GB}GB, Бюджет=${BUDGET_HOURS}ч"
    echo "[DRY-RUN] Каталоги: RESULTS_DIR=$RESULTS_DIR STATE_DIR=$STATE_DIR LOG_DIR=$LOG_DIR"
    echo "[DRY-RUN] План этапов (${#ACTIVE_STAGES[@]}):"
    for st in "${ACTIVE_STAGES[@]}"; do
        sc="$(stage_script "$st")"
        done_mark="PENDING"
        if [[ -f "$STATE_DIR/checkpoints/${st}.done" ]] && grep -q '^status=OK$' "$STATE_DIR/checkpoints/${st}.done" 2>/dev/null; then
            done_mark="DONE (skip on resume)"
        fi
        if [[ ${#FORCE_STAGES[@]} -gt 0 ]] && in_array "$st" "${FORCE_STAGES[@]}"; then
            done_mark="FORCED (rerun)"
        fi
        echo "  - $st -> $sc [$done_mark]"
    done
    exit 0
fi

# Подключение checkpoint.sh и защита от двойного запуска
source "$PIPELINE_ROOT/scripts/lib/checkpoint.sh"

LOCK_FILE="$STATE_DIR/pipeline.lock"
if command -v flock >/dev/null 2>&1; then
    exec 200>"$LOCK_FILE"
    if ! flock -n 200; then
        log_err "Другой экземпляр пайплайна уже выполняется (lock: $LOCK_FILE)."
        exit 1
    fi
fi

# Принудительный сброс указанных контрольных точек
if [[ ${#FORCE_STAGES[@]} -gt 0 ]]; then
    for fst in "${FORCE_STAGES[@]}"; do
        log_warn "Сброс контрольной точки этапа: $fst"
        ckpt_clear "$fst"
    done
fi

# Запуск параллельного ETA-монитора в фоне
ENABLED_CSV="$(IFS=','; echo "${ACTIVE_STAGES[*]}")"
ETA_PID=""
cleanup_monitor() {
    local rc=$?
    if [[ -n "$ETA_PID" ]] && kill -0 "$ETA_PID" 2>/dev/null; then
        kill "$ETA_PID" 2>/dev/null || true
        wait "$ETA_PID" 2>/dev/null || true
    fi
    cleanup_stage_tmp
    if [[ "$rc" -eq 0 ]]; then
        log_info "Пайплайн завершён успешно. Финальный статус: $LOG_DIR/eta_status.txt"
    else
        log_err "Пайплайн остановлен с кодом $rc. Для продолжения с места остановки запустите: ./run_pipeline.sh --resume"
    fi
}
trap cleanup_monitor EXIT INT TERM

emit_progress "pipeline_start" "pipeline" "$PIPELINE_MODE" 0 "${#ACTIVE_STAGES[@]}" 0 0

if [[ -n "$PYTHON_BIN" ]]; then
    "$PYTHON_BIN" "$PIPELINE_ROOT/scripts/eta_monitor.py" \
        --weights "$PIPELINE_ROOT/$STAGE_WEIGHTS_JSON" \
        --events "$PROGRESS_JSONL" \
        --checkpoints "$CKPT_DIR" \
        --pipeline-log "$PIPELINE_LOG" \
        --monitor-log "$LOG_DIR/eta_monitor.log" \
        --status-file "$LOG_DIR/eta_status.txt" \
        --work-dir "$PIPELINE_ROOT" \
        --budget-hours "${BUDGET_HOURS:-24}" \
        --interval "${ETA_INTERVAL_SEC:-60}" \
        --mode "$PIPELINE_MODE" \
        --enabled-stages "$ENABLED_CSV" &
    ETA_PID=$!
    log_info "Запущен параллельный ETA-монитор (PID=$ETA_PID, интервал=${ETA_INTERVAL_SEC:-60}с, бюджет=${BUDGET_HOURS:-24}ч)"
else
    log_warn "python3 не найден; параллельный ETA-монитор отключён."
fi

# Последовательный запуск этапов с проверкой чекпойнтов
for st in "${ACTIVE_STAGES[@]}"; do
    sc="$(stage_script "$st")"
    if [[ ! -f "$sc" ]]; then
        log_err "Скрипт этапа не найден: $sc"
        exit 1
    fi

    if ckpt_is_done "$st"; then
        log_info "Этап [$st] уже выполнен (чекпойнт OK) — пропуск."
        emit_progress "stage_skipped" "$st" "" 1 1 0 0
        continue
    fi

    log_info "=== СТАРТ ЭТАПА: $st ($sc) ==="
    st_started_utc="$(utc_now)"
    st_t0="$(epoch_now)"
    emit_progress "stage_start" "$st" "" 0 1 0 0

    bash "$sc"
    cleanup_stage_tmp

    st_t1="$(epoch_now)"
    st_dur=$((st_t1 - st_t0))
    ckpt_mark_done "$st" "$st" "" "$st_started_utc" "$st_dur" "$LAST_PEAK_RSS_MB" "stage_ok"
    emit_progress "stage_done" "$st" "" 1 1 "$st_dur" "$LAST_PEAK_RSS_MB"
    log_info "=== ЗАВЕРШЁН ЭТАП: $st за ${st_dur}с ==="
done

exit 0
