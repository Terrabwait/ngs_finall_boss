#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# Этап 01 (OFFLINE, экономия диска <= 200 ГБ):
# Проверка предварительно загруженных на сервер aldan референсов, truth-наборов
# и FASTQ библиотек (MD5 + gzip), статистика seqkit и проверка парности R1/R2
# по исходным частям (БЕЗ создания дублирующей копии merged_fastq на диске).
# ==============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_ROOT="${PIPELINE_ROOT:-$(cd "$SCRIPT_DIR/.." && pwd)}"
source "$PIPELINE_ROOT/config/pipeline.env"
source "$PIPELINE_ROOT/scripts/lib/checkpoint.sh"

verify_by_type() {
    local f="$1"
    local vtype="$2"
    case "$vtype" in
        gzip) verify_gzip "$f" ;;
        nonempty) verify_nonempty "$f" ;;
        *) verify_nonempty "$f" ;;
    esac
}

check_disk_headroom "${MIN_FREE_DISK_GB:-15}"
bash "$PIPELINE_ROOT/scripts/setup_env_entrypoints.sh" --check --quiet

# 1. Проверка предварительно загруженных референсов, аннотаций и архивов инструментов
if ! ckpt_is_done "01_prepare_inputs__refs"; then
    t0="$(epoch_now)"
    emit_progress "subtask_start" "01_prepare_inputs" "refs_check" 0 1 0 0

    tg_tar="$PIPELINE_ROOT/tools/trimgalore/trim_galore-linux-x86_64.tar.gz"
    tg_sha="$PIPELINE_ROOT/tools/trimgalore/trim_galore-linux-x86_64.tar.gz.sha256"
    tg_bin="$PIPELINE_ROOT/tools/trimgalore/trim_galore"
    if [[ -f "$tg_tar" && ! -x "$tg_bin" ]]; then
        if [[ -f "$tg_sha" ]]; then
            (cd "$(dirname "$tg_tar")" && sha256sum -c "$(basename "$tg_sha")") || \
                log_warn "SHA256 Trim Galore не совпал или нестандартный формат; проверяем распаковку."
        fi
        tar -xzf "$tg_tar" -C "$PIPELINE_ROOT/tools/trimgalore"
        find "$PIPELINE_ROOT/tools/trimgalore" -name "trim_galore" -type f -exec chmod +x {} \;
        local_found="$(find "$PIPELINE_ROOT/tools/trimgalore" -name "trim_galore" -type f | head -n 1 || true)"
        if [[ -n "$local_found" && "$local_found" != "$tg_bin" ]]; then
            ln -sfn "$local_found" "$tg_bin"
        fi
    fi

    missing_refs=()
    while IFS=$'\t' read -r ref_id cat relpath url vtype _md5 required; do
        [[ "$ref_id" == "id" || -z "$ref_id" ]] && continue
        dst="$PIPELINE_ROOT/$relpath"

        if [[ "$cat" == "tool" ]]; then
            if [[ "$ref_id" == "trimgalore_v260_tar" && -x "$tg_bin" ]]; then
                continue
            fi
            if [[ "$ref_id" == "trimgalore_v260_sha" && -x "$tg_bin" ]]; then
                continue
            fi
            if [[ "$ref_id" == "speedseq_bin" && ( -x "$dst" || -x "$PIPELINE_ROOT/bin/speedseq" ) ]]; then
                continue
            fi
            if [[ "$ref_id" == "vawk_bin" && ( -x "$dst" || -x "$PIPELINE_ROOT/bin/vawk" ) ]]; then
                continue
            fi
        fi

        if [[ ! -e "$dst" ]]; then
            if [[ "$required" == "1" ]]; then
                missing_refs+=("$relpath  <--  $url")
            else
                log_warn "Опциональный файл отсутствует (пропуск): $relpath"
            fi
            continue
        fi

        verify_by_type "$dst" "$vtype"
    done < "$PIPELINE_ROOT/$REFERENCES_MANIFEST"

    if [[ ${#missing_refs[@]} -gt 0 ]]; then
        log_err "Не найдены обязательные файлы референсов/инструментов (скачивание в пайплайне отключено):"
        for m in "${missing_refs[@]}"; do
            log_err "  - $m"
        done
        log_err "Загрузите указанные файлы в соответствующие пути или укажите SHARED_REF_CACHE_DIR в config/envs.conf."
        exit 1
    fi

    chmod +x "$PIPELINE_ROOT/tools/speedseq/bin/speedseq" "$PIPELINE_ROOT/tools/speedseq/bin/vawk" 2>/dev/null || true
    bash "$PIPELINE_ROOT/scripts/setup_env_entrypoints.sh" --force --quiet

    dur=$(( $(epoch_now) - t0 ))
    ckpt_mark_done "01_prepare_inputs__refs" "01_prepare_inputs" "refs_check" "$(utc_now)" "$dur" 0 "refs_ok"
    emit_progress "subtask_done" "01_prepare_inputs" "refs_check" 1 1 "$dur" 0
fi

# 2. Поиск, привязка и MD5/gzip-проверка загруженных FASTQ библиотек (только enabled=1)
FASTQ_LIST_FILE="$STATE_DIR/active_fastq_manifest.tsv"
python3 - <<PYEOF
import csv, os
manifest = os.path.join("$PIPELINE_ROOT", "$LIBRARIES_MANIFEST")
mode = "$PIPELINE_MODE"
p_lib, p_lane, p_part = "$PILOT_LIBRARY", "$PILOT_LANE", "$PILOT_PART"
out = "$FASTQ_LIST_FILE"
with open(manifest, "r", encoding="utf-8") as fin, open(out, "w", encoding="utf-8", newline="\n") as fout:
    r = csv.DictReader(fin, delimiter="\t")
    w = csv.writer(fout, delimiter="\t", lineterminator="\n")
    w.writerow(r.fieldnames)
    for row in r:
        if row["enabled"] != "1":
            continue
        if mode == "pilot" and not (row["library"] == p_lib and row["lane"] == p_lane and row["part"] == p_part):
            continue
        w.writerow([row[k] for k in r.fieldnames])
PYEOF

locate_uploaded_fastq() {
    local lib="$1" fname="$2"
    local canonical="$PIPELINE_ROOT/data/raw/$lib/$fname"
    if [[ -e "$canonical" ]]; then
        return 0
    fi
    mkdir -p "$PIPELINE_ROOT/data/raw/$lib"
    for cand in \
        "$PIPELINE_ROOT/data/raw/Sample_${lib}/$fname" \
        "$PIPELINE_ROOT/data/raw/$fname" \
        "$PIPELINE_ROOT/data/raw/140127_D00360_0012_BH8GVUADXX/Project_RM8398/Sample_${lib}/$fname"; do
        if [[ -e "$cand" ]]; then
            ln -sfn "$cand" "$canonical"
            return 0
        fi
    done
    return 1
}

verify_one_fastq() {
    local lib="$1" fname="$2" expected_md5="$3"
    local dst="$PIPELINE_ROOT/data/raw/$lib/$fname"
    if [[ "${VERIFY_MD5:-1}" == "1" ]]; then
        local got_md5
        got_md5="$(md5sum "$dst" | awk '{print $1}')"
        if [[ "$got_md5" != "$expected_md5" ]]; then
            log_err "MD5-ошибка $fname: получено $got_md5 != ожидалось $expected_md5 (перезалейте файл)"
            return 1
        fi
    fi
    verify_gzip "$dst"
}

export -f verify_one_fastq verify_gzip verify_nonempty log_info log_warn log_err _write_log
export PIPELINE_ROOT STATE_DIR LOG_DIR PIPELINE_LOG VERIFY_MD5

if ! ckpt_is_done "01_prepare_inputs__verify_fastq"; then
    t0="$(epoch_now)"
    total_fq=$(( $(wc -l < "$FASTQ_LIST_FILE") - 1 ))
    emit_progress "subtask_start" "01_prepare_inputs" "verify_fastq" 0 "$total_fq" 0 0

    missing_fq=()
    while IFS=$'\t' read -r lib _bc _lane _mate _part fname url _md5 _sz _en; do
        [[ "$lib" == "library" ]] && continue
        if ! locate_uploaded_fastq "$lib" "$fname"; then
            missing_fq+=("data/raw/$lib/$fname  <--  $url")
        fi
    done < "$FASTQ_LIST_FILE"

    if [[ ${#missing_fq[@]} -gt 0 ]]; then
        log_err "Отсутствуют ${#missing_fq[@]} FASTQ-файлов из $total_fq ожидаемых:"
        printf '  - %s\n' "${missing_fq[@]}" | head -n 40 >&2
        [[ ${#missing_fq[@]} -gt 40 ]] && log_err "... и ещё $((${#missing_fq[@]} - 40)) файлов (полный список в $FASTQ_LIST_FILE)."
        log_err "Загрузите файлы в data/raw/<библиотека>/ (или задайте SHARED_RAW_FASTQ_DIR в config/envs.conf) и перезапустите ./run_pipeline.sh --resume."
        exit 1
    fi

    log_info "Все $total_fq FASTQ найдены. Проверка MD5 (VERIFY_MD5=${VERIFY_MD5:-1}) и gzip в ${TOTAL_CPUS:-16} потоков..."
    PIDS=()
    FAILED=0
    while IFS=$'\t' read -r lib _bc _lane _mate _part fname _url md5 _sz _en; do
        [[ "$lib" == "library" ]] && continue
        wait_for_slot "${TOTAL_CPUS:-16}"
        (
            verify_one_fastq "$lib" "$fname" "$md5"
        ) &
        PIDS+=($!)
    done < "$FASTQ_LIST_FILE"

    for p in "${PIDS[@]}"; do
        wait "$p" || FAILED=1
    done
    [[ "$FAILED" -eq 0 ]] || { log_err "Один или несколько загруженных FASTQ не прошли проверку MD5/gzip."; exit 1; }

    dur=$(( $(epoch_now) - t0 ))
    ckpt_mark_done "01_prepare_inputs__verify_fastq" "01_prepare_inputs" "verify_fastq" "$(utc_now)" "$dur" 0 "fq_${total_fq}"
    emit_progress "subtask_done" "01_prepare_inputs" "verify_fastq" "$total_fq" "$total_fq" "$dur" 0
fi

# 3. Статистика seqkit строго по активным файлам (без лишних отключённых библиотек)
mkdir -p "$RESULTS_DIR/qc/raw"
if command -v seqkit >/dev/null 2>&1 && ! ckpt_is_done "01_prepare_inputs__seqkit"; then
    mapfile -t active_fq_paths < <(awk -F'\t' -v root="$PIPELINE_ROOT" 'NR>1 {print root "/data/raw/" $1 "/" $6}' "$FASTQ_LIST_FILE")
    profile_cmd "01_prepare_inputs" "seqkit_stats" -- \
        bash -c 'seqkit stats -a -T -j "${1}" "${@:3}" > "${2}"' _ "${TOTAL_CPUS:-16}" "$RESULTS_DIR/qc/raw/seqkit_raw_stats.tsv.tmp" "${active_fq_paths[@]}"
    atomic_mv "$RESULTS_DIR/qc/raw/seqkit_raw_stats.tsv.tmp" "$RESULTS_DIR/qc/raw/seqkit_raw_stats.tsv"
    ckpt_mark_done "01_prepare_inputs__seqkit" "01_prepare_inputs" "seqkit" "$(utc_now)" "$LAST_DURATION_SEC" "$LAST_PEAK_RSS_MB" "seqkit"
fi

# 4. Формирование active_lanes.tsv и проверка парности R1/R2 по исходным частям (0 ГБ на диск)
ACTIVE_LANES_FILE="$STATE_DIR/active_lanes.tsv"
python3 - <<PYEOF
import csv, os
samples = os.path.join("$PIPELINE_ROOT", "$SAMPLES_TSV")
mode = "$PIPELINE_MODE"
p_lib, p_lane = "$PILOT_LIBRARY", "$PILOT_LANE"
with open(samples, "r", encoding="utf-8") as fin, open("$ACTIVE_LANES_FILE", "w", encoding="utf-8", newline="\n") as fout:
    r = csv.DictReader(fin, delimiter="\t")
    w = csv.writer(fout, delimiter="\t", lineterminator="\n")
    w.writerow(r.fieldnames)
    for row in r:
        if row["enabled"] != "1":
            continue
        if mode == "pilot" and not (row["library"] == p_lib and row["lane"] == p_lane):
            continue
        w.writerow([row[k] for k in r.fieldnames])
PYEOF

verify_part_pair() {
    local r1="$1" r2="$2"
    python3 - "$r1" "$r2" <<'PYEOF'
import gzip, sys
r1_p, r2_p = sys.argv[1], sys.argv[2]
n = 0
with gzip.open(r1_p, "rt", encoding="ascii", errors="replace") as f1, \
     gzip.open(r2_p, "rt", encoding="ascii", errors="replace") as f2:
    while True:
        h1 = f1.readline()
        h2 = f2.readline()
        if not h1 and not h2:
            break
        if bool(h1) != bool(h2):
            raise SystemExit(f"Разное число строк в {r1_p} и {r2_p} на записи {n}")
        for _ in range(3):
            f1.readline()
            f2.readline()
        id1 = h1.split()[0].split("/")[0]
        id2 = h2.split()[0].split("/")[0]
        if id1 != id2:
            raise SystemExit(f"Рассинхрон ID пары {n}: {id1} != {id2}")
        n += 1
print(n)
PYEOF
}

if ! ckpt_is_done "01_prepare_inputs__pair_sync"; then
    mapfile -t active_libs < <(awk -F'\t' 'NR>1 {print $1}' "$ACTIVE_LANES_FILE" | sort -u)
    total_libs=${#active_libs[@]}
    lib_idx=0
    for lib in "${active_libs[@]}"; do
        lib_idx=$((lib_idx + 1))
        sub_id="01_prepare_inputs__pairs_${lib}"
        if ckpt_is_done "$sub_id"; then
            continue
        fi
        t0="$(epoch_now)"
        emit_progress "subtask_start" "01_prepare_inputs" "pairs_${lib}" "$((lib_idx - 1))" "$total_libs" 0 0
        total_pairs_lib=0
        while IFS=$'\t' read -r _l _bc lane _m part fname _rest; do
            r1_p="$PIPELINE_ROOT/data/raw/$lib/$fname"
            r2_fname="$(awk -F'\t' -v l="$lib" -v ln="$lane" -v pt="$part" 'NR>1 && $1==l && $3==ln && $4=="R2" && $5==pt {print $6}' "$FASTQ_LIST_FILE")"
            r2_p="$PIPELINE_ROOT/data/raw/$lib/$r2_fname"
            [[ -n "$r2_fname" && -e "$r2_p" ]] || { log_err "Не найдена пара R2 для $fname"; exit 1; }
            cnt="$(verify_part_pair "$r1_p" "$r2_p")"
            total_pairs_lib=$((total_pairs_lib + cnt))
        done < <(awk -F'\t' -v l="$lib" 'NR>1 && $1==l && $4=="R1"' "$FASTQ_LIST_FILE")
        log_info "Проверка парности ${lib}: OK (всего пар: $total_pairs_lib)"
        dur=$(( $(epoch_now) - t0 ))
        ckpt_mark_done "$sub_id" "01_prepare_inputs" "pairs_${lib}" "$(utc_now)" "$dur" 0 "pairs_${total_pairs_lib}"
        emit_progress "subtask_done" "01_prepare_inputs" "pairs_${lib}" "$lib_idx" "$total_libs" "$dur" 0
    done
    ckpt_mark_done "01_prepare_inputs__pair_sync" "01_prepare_inputs" "pair_sync" "$(utc_now)" 1 0 "pair_sync"
fi

bash "$PIPELINE_ROOT/scripts/setup_env_entrypoints.sh" --force --strict --quiet
bash "$PIPELINE_ROOT/scripts/00_setup_entrypoints_and_env.sh"
