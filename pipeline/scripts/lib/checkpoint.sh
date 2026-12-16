#!/usr/bin/env bash
# ==============================================================================
# Библиотека контрольных точек, логирования, профилирования и валидации
# Подключается во всех этапных скриптах пайплайна HG001.
# ==============================================================================

if [[ -n "${_CHECKPOINT_SH_LOADED:-}" ]]; then
    return 0
fi
_CHECKPOINT_SH_LOADED=1

STATE_DIR="${STATE_DIR:-$PIPELINE_ROOT/state}"
CKPT_DIR="$STATE_DIR/checkpoints"
LOG_DIR="${LOG_DIR:-$PIPELINE_ROOT/logs}"
RESULTS_DIR="${RESULTS_DIR:-$PIPELINE_ROOT/results}"
PIPELINE_TMP_DIR="${PIPELINE_TMP_DIR:-$STATE_DIR/tmp}"
export PIPELINE_TMP_DIR
export TMPDIR="$PIPELINE_TMP_DIR"
PROGRESS_JSONL="${PROGRESS_JSONL:-$STATE_DIR/progress_events.jsonl}"
RESOURCE_PROFILE_TSV="${RESOURCE_PROFILE_TSV:-$LOG_DIR/resource_profile.tsv}"
PIPELINE_LOG="${PIPELINE_LOG:-$LOG_DIR/pipeline.log}"

mkdir -p "$CKPT_DIR" "$LOG_DIR" "$STATE_DIR" "$RESULTS_DIR" "$PIPELINE_TMP_DIR"

if [[ ! -f "$RESOURCE_PROFILE_TSV" ]]; then
    printf "timestamp_utc\tstage\tsubtask\twall_sec\tuser_sec\tsys_sec\tpeak_rss_mb\texit_code\tcommand\n" > "$RESOURCE_PROFILE_TSV"
fi

utc_now() {
    date -u +"%Y-%m-%dT%H:%M:%SZ"
}

epoch_now() {
    date +%s
}

_write_log() {
    local level="$1"
    shift
    local msg="$*"
    local line="[$(date '+%Y-%m-%d %H:%M:%S')] [$level] $msg"
    echo "$line"
    echo "$line" >> "$PIPELINE_LOG"
}

log_info() { _write_log "INFO" "$@"; }
log_warn() { _write_log "WARN" "$@"; }
log_err()  { _write_log "ERROR" "$@" >&2; }

emit_progress() {
    local event="$1"
    local stage="$2"
    local subtask="${3:-}"
    local units_done="${4:-0}"
    local units_total="${5:-0}"
    local duration_sec="${6:-0}"
    local peak_rss_mb="${7:-0}"
    local ts
    ts="$(python3 -c 'import time; print(f"{time.time():.3f}")' 2>/dev/null || date +%s)"
    local json_line
    json_line=$(printf '{"ts":%s,"event":"%s","stage":"%s","subtask":"%s","units_done":%s,"units_total":%s,"duration_sec":%s,"peak_rss_mb":%s}' \
        "$ts" "$event" "$stage" "$subtask" "$units_done" "$units_total" "$duration_sec" "$peak_rss_mb")
    echo "$json_line" >> "$PROGRESS_JSONL"
}

ckpt_file() {
    local ckpt_id="$1"
    echo "$CKPT_DIR/${ckpt_id}.done"
}

ckpt_is_done() {
    local ckpt_id="$1"
    local f
    f="$(ckpt_file "$ckpt_id")"
    [[ -f "$f" ]] && grep -q '^status=OK$' "$f"
}

ckpt_mark_done() {
    local ckpt_id="${1:?ckpt_id required}"
    local stage="${2:-$ckpt_id}"
    local subtask="${3:-}"
    local started_utc="${4:-$(utc_now)}"
    local duration_sec="${5:-0}"
    local peak_rss_mb="${6:-0}"
    local params_hash="${7:-none}"
    local f
    f="$(ckpt_file "$ckpt_id")"
    local tmp="${f}.tmp.$$"
    cat > "$tmp" <<EOF
stage=$stage
subtask=$subtask
status=OK
started_utc=$started_utc
finished_utc=$(utc_now)
duration_sec=$duration_sec
peak_rss_mb=$peak_rss_mb
params_sha256=$params_hash
EOF
    mv -f "$tmp" "$f"
}

ckpt_clear() {
    local stage_prefix="$1"
    rm -f "$CKPT_DIR/${stage_prefix}.done" "$CKPT_DIR/${stage_prefix}__"*.done
}

ckpt_hash_str() {
    local s="$1"
    if command -v sha256sum >/dev/null 2>&1; then
        printf "%s" "$s" | sha256sum | awk '{print $1}'
    else
        printf "%s" "$s" | cksum | awk '{print $1}'
    fi
}

LAST_DURATION_SEC=0
LAST_PEAK_RSS_MB=0

profile_cmd() {
    local stage="$1"
    local subtask="$2"
    shift 2
    if [[ "${1:-}" == "--" ]]; then
        shift
    fi

    local time_tmp="$STATE_DIR/.time_${stage}_${subtask}_$$.txt"
    local t0 t1 rc=0
    t0="$(epoch_now)"

    if [[ -x /usr/bin/time ]]; then
        /usr/bin/time -v -o "$time_tmp" "$@" || rc=$?
    else
        "$@" || rc=$?
    fi

    t1="$(epoch_now)"
    local wall=$((t1 - t0))
    local user_s="0" sys_s="0" rss_kb="0" rss_mb="0"

    if [[ -f "$time_tmp" ]]; then
        user_s="$(awk -F': ' '/User time \(seconds\)/ {print $2}' "$time_tmp" | tr -d ' \r' || echo 0)"
        sys_s="$(awk -F': ' '/System time \(seconds\)/ {print $2}' "$time_tmp" | tr -d ' \r' || echo 0)"
        rss_kb="$(awk -F': ' '/Maximum resident set size/ {print $2}' "$time_tmp" | tr -d ' \r' || echo 0)"
        rm -f "$time_tmp"
        if [[ -n "$rss_kb" && "$rss_kb" =~ ^[0-9]+$ ]]; then
            rss_mb=$(( (rss_kb + 1023) / 1024 ))
        fi
    fi

    LAST_DURATION_SEC="$wall"
    LAST_PEAK_RSS_MB="$rss_mb"

    local cmd_preview
    cmd_preview="$(printf '%s ' "$@" | tr '\t\n' '  ' | cut -c1-160)"
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
        "$(utc_now)" "$stage" "$subtask" "$wall" "${user_s:-0}" "${sys_s:-0}" "$rss_mb" "$rc" "$cmd_preview" >> "$RESOURCE_PROFILE_TSV"

    return "$rc"
}

atomic_mv() {
    local src="$1"
    local dst="$2"
    mkdir -p "$(dirname "$dst")"
    mv -f "$src" "$dst"
}

verify_nonempty() {
    local f="$1"
    [[ -s "$f" ]] || { log_err "Файл пуст или отсутствует: $f"; return 1; }
}

verify_gzip() {
    local f="$1"
    verify_nonempty "$f"
    gzip -t "$f" || { log_err "Повреждённый gzip-архив: $f"; return 1; }
}

verify_bam() {
    local bam="$1"
    verify_nonempty "$bam"
    samtools quickcheck -v "$bam" || { log_err "Повреждённый BAM: $bam"; return 1; }
}

verify_vcf_gz() {
    local vcf="$1"
    verify_gzip "$vcf"
    if [[ ! -s "${vcf}.tbi" && ! -s "${vcf}.csi" ]]; then
        log_err "Отсутствует индекс (.tbi/.csi) для VCF: $vcf"
        return 1
    fi
}

# Утилита запуска параллельных фоновых заданий с лимитом одновременных процессов
wait_for_slot() {
    local max_jobs="$1"
    while true; do
        local running
        running="$(jobs -rp | wc -l | tr -d ' ')"
        if [[ "$running" -lt "$max_jobs" ]]; then
            break
        fi
        sleep 1
    done
}

# Проверка запаса свободного места на диске (критично при лимите 200 ГБ на aldan)
check_disk_headroom() {
    local min_gb="${1:-${MIN_FREE_DISK_GB:-15}}"
    local avail_gb=""
    avail_gb="$(df -BG --output=avail "$PIPELINE_ROOT" 2>/dev/null | tail -n 1 | tr -dc '0-9' || true)"
    if [[ -z "$avail_gb" ]]; then
        return 0
    fi
    if [[ "$avail_gb" -lt "$min_gb" ]]; then
        log_err "Недостаточно места на диске: доступно ${avail_gb} ГБ, требуется минимум ${min_gb} ГБ (лимит сервера: ${DISK_LIMIT_GB:-200} ГБ)."
        return 1
    fi
    log_info "Запас места на диске: ${avail_gb} ГБ свободно (порог >= ${min_gb} ГБ)."
}

# Очистка временного каталога после завершения/падения этапа
cleanup_stage_tmp() {
    if [[ -n "${PIPELINE_TMP_DIR:-}" && -d "$PIPELINE_TMP_DIR" ]]; then
        rm -rf "${PIPELINE_TMP_DIR:?}"/* 2>/dev/null || true
    fi
}
