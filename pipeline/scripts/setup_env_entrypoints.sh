#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# Генератор прямых входов (entrypoints) в 7 изолированных conda-окружений
# без использования `conda activate`!
# Для каждой команды создаётся исполняемая обёртка bin/<tool>, которая ставит
# PATH/CONDA_PREFIX только на время exec своей команды, плюс кэш-ссылки на данные.
# ==============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_ROOT="${PIPELINE_ROOT:-$(cd "$SCRIPT_DIR/.." && pwd)}"

MODE_CHECK=0
MODE_STRICT=0
MODE_FORCE=0
QUIET=0
ENVS_CONF_ARG=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --check) MODE_CHECK=1; shift ;;
        --strict) MODE_STRICT=1; shift ;;
        --force) MODE_FORCE=1; shift ;;
        --quiet) QUIET=1; shift ;;
        --config) ENVS_CONF_ARG="$2"; shift 2 ;;
        -h|--help)
            cat <<'EOF'
Usage: setup_env_entrypoints.sh [options]
  --check         Проверить и сгенерировать доступные входы в окружения
  --strict        Завершиться с кодом 1, если отсутствует хотя бы один обязательный инструмент
  --force         Перезаписать существующие обёртки/ссылки
  --config FILE   Альтернативный файл конфигурации (по умолчанию config/envs.conf)
  --quiet         Минимум вывода в stdout
EOF
            exit 0
            ;;
        *)
            echo "[ERROR] Неизвестный аргумент setup_env_entrypoints.sh: $1" >&2
            exit 2
            ;;
    esac
done

ENV_FILE="$PIPELINE_ROOT/config/pipeline.env"
[[ -f "$ENV_FILE" ]] && source "$ENV_FILE"

CONF_FILE="${ENVS_CONF_ARG:-$PIPELINE_ROOT/${ENVS_CONF:-config/envs.conf}}"
[[ -f "$CONF_FILE" ]] && source "$CONF_FILE"

LOG_DIR="${LOG_DIR:-$PIPELINE_ROOT/logs}"
BIN_DIR="$PIPELINE_ROOT/bin"
mkdir -p "$BIN_DIR" "$LOG_DIR" "$PIPELINE_ROOT/data/raw" "$PIPELINE_ROOT/data/linked" "$PIPELINE_ROOT/refs"

REPORT_TSV="$LOG_DIR/entrypoints_report.tsv"
printf "name\tenv_key\tmode\tkind\tentrypoint_path\ttarget_path\tversion_snippet\n" > "$REPORT_TSV"

log_ep() {
    if [[ "$QUIET" -eq 0 ]]; then
        echo "[ENTRYPOINTS] $*"
    fi
    return 0
}

# Определение префикса каждого из 7 окружений
declare -A ENV_PREFIXES=()

resolve_env_prefix() {
    local key_upper="$1"
    local prefix_var="ENV_PREFIX_${key_upper}"
    local name_var="ENV_NAME_${key_upper}"
    local explicit_prefix="${!prefix_var:-}"
    local env_name="${!name_var:-}"

    if [[ -n "$explicit_prefix" && -d "$explicit_prefix/bin" ]]; then
        printf "%s" "$explicit_prefix"
        return 0
    fi

    if [[ -n "${CONDA_PREFIX:-}" && -n "$env_name" && "$(basename "$CONDA_PREFIX")" == "$env_name" && -d "$CONDA_PREFIX/bin" ]]; then
        printf "%s" "$CONDA_PREFIX"
        return 0
    fi

    local base_list="${CONDA_BASE_DIRS:-}"
    if [[ -n "${CONDA_EXE:-}" ]]; then
        local conda_root
        conda_root="$(dirname "$(dirname "$CONDA_EXE")")"
        base_list="${conda_root}:${base_list}"
    fi

    if [[ -n "$env_name" && -n "$base_list" ]]; then
        IFS=':' read -r -a bases <<< "$base_list"
        for b in "${bases[@]}"; do
            [[ -n "$b" && -d "$b/envs/$env_name/bin" ]] && { printf "%s" "$b/envs/$env_name"; return 0; }
        done
    fi
    return 1
}

for k in QC ALIGN GATK QUALIMAP CALL SNPEFF HAPPY; do
    p=""
    p="$(resolve_env_prefix "$k" || true)"
    ENV_PREFIXES["$k"]="$p"
done

# Дополнительные директории вне conda (локальные tools/ + EXTRA_BIN_DIRS)
declare -a FALLBACK_DIRS=()
add_fallback_dir() {
    local d="$1"
    if [[ -n "$d" && -d "$d" ]]; then
        FALLBACK_DIRS+=("$d")
    fi
    return 0
}
add_fallback_dir "$PIPELINE_ROOT/tools/trimgalore"
add_fallback_dir "$PIPELINE_ROOT/tools/speedseq/bin"
add_fallback_dir "$PIPELINE_ROOT/tools/bin"
if [[ -n "${EXTRA_BIN_DIRS:-}" ]]; then
    IFS=':' read -r -a _extra <<< "$EXTRA_BIN_DIRS"
    for d in "${_extra[@]}"; do
        add_fallback_dir "$d"
    done
fi

write_wrapper() {
    local out_path="$1"
    local env_key="$2"
    local env_prefix="$3"
    local target_exe="$4"
    local extra_path="${5:-}"
    local unset_display="${6:-0}"
    local tmp="${out_path}.tmp.$$"

    {
        echo "#!/usr/bin/env bash"
        echo "# Auto-generated no-activate entrypoint: tool=$(basename "$out_path") env=$env_key"
        echo "ENV_PREFIX=\"$env_prefix\""
        if [[ -n "$extra_path" ]]; then
            echo "export PATH=\"$env_prefix/bin:$extra_path:\$PATH\""
        else
            echo "export PATH=\"$env_prefix/bin:\$PATH\""
        fi
        echo "export CONDA_PREFIX=\"$env_prefix\""
        echo "unset PYTHONHOME PYTHONPATH R_LIBS_USER"
        if [[ "$unset_display" == "1" ]]; then
            echo "unset DISPLAY"
        fi
        echo "exec \"$target_exe\" \"\$@\""
    } > "$tmp"
    chmod +x "$tmp"
    mv -f "$tmp" "$out_path"
}

get_version_snippet() {
    local exe="$1"
    local vflag="$2"
    if [[ "$vflag" == "none" ]]; then
        printf "ready"
        return 0
    fi
    local out=""
    out="$("$exe" $vflag 2>&1 | head -n 1 | tr '\t\r\n' '   ' | cut -c1-90 || true)"
    printf "%s" "${out:-unknown}"
}

MISSING_REQUIRED=0
READY_COUNT=0

# Формат: bin_name|env_key|candidates_csv|REQUIRED/OPTIONAL|override_var|version_flag
TOOLS_SPEC=(
    "fastqc|QC|fastqc|REQUIRED|TOOL_PATH_FASTQC|--version"
    "fastp|QC|fastp|REQUIRED|TOOL_PATH_FASTP|--version"
    "multiqc|QC|multiqc|REQUIRED|TOOL_PATH_MULTIQC|--version"
    "seqkit|QC|seqkit|REQUIRED|TOOL_PATH_SEQKIT|version"
    "plotCoverage|QC|plotCoverage|OPTIONAL|TOOL_PATH_PLOTCOVERAGE|--version"
    "python3|QC|python3,python|REQUIRED|TOOL_PATH_PYTHON3|--version"
    "dragen-os|ALIGN|dragen-os|REQUIRED|TOOL_PATH_DRAGEN_OS|--version"
    "bwa|ALIGN|bwa|REQUIRED|TOOL_PATH_BWA|none"
    "samtools|ALIGN|samtools|REQUIRED|TOOL_PATH_SAMTOOLS|--version"
    "bcftools|ALIGN|bcftools|REQUIRED|TOOL_PATH_BCFTOOLS|--version"
    "bgzip|ALIGN|bgzip|REQUIRED|TOOL_PATH_BGZIP|--version"
    "tabix|ALIGN|tabix|REQUIRED|TOOL_PATH_TABIX|--version"
    "sambamba|ALIGN|sambamba|REQUIRED|TOOL_PATH_SAMBAMBA|--version"
    "parallel|ALIGN|parallel|REQUIRED|TOOL_PATH_PARALLEL|--version"
    "gawk|ALIGN|gawk,awk|REQUIRED|TOOL_PATH_GAWK|--version"
    "bedtools|ALIGN|bedtools|OPTIONAL|TOOL_PATH_BEDTOOLS|--version"
    "gatk|GATK|gatk|REQUIRED|TOOL_PATH_GATK|--version"
    "qualimap|QUALIMAP|qualimap|REQUIRED|TOOL_PATH_QUALIMAP|--help"
    "freebayes|CALL|freebayes|REQUIRED|TOOL_PATH_FREEBAYES|--version"
    "rtg|CALL|rtg|OPTIONAL|TOOL_PATH_RTG|version"
    "snpEff|SNPEFF|snpEff,snpeff|OPTIONAL|TOOL_PATH_SNPEFF|-version"
    "hap.py|HAPPY|hap.py|OPTIONAL|TOOL_PATH_HAPPY|--version"
    "trim_galore|QC|trim_galore|REQUIRED|TOOL_PATH_TRIM_GALORE|--version"
    "speedseq|LOCAL|speedseq|REQUIRED|TOOL_PATH_SPEEDSEQ|none"
    "vawk|ALIGN|vawk|REQUIRED|TOOL_PATH_VAWK|--help"
)

for spec in "${TOOLS_SPEC[@]}"; do
    IFS='|' read -r bin_name env_key cands req_kind override_var vflag <<< "$spec"
    entry_path="$BIN_DIR/$bin_name"
    override_val="${!override_var:-}"
    env_pref="${ENV_PREFIXES[$env_key]:-}"
    target=""
    entry_mode=""
    used_env="$env_key"

    IFS=',' read -r -a cand_arr <<< "$cands"

    # 1. Явное переопределение TOOL_PATH_*
    if [[ -n "$override_val" && -x "$override_val" ]]; then
        target="$override_val"
        entry_mode="symlink_override"
    fi

    # 2. Поиск внутри назначенного изолированного conda-окружения -> создаём wrapper-вход
    if [[ -z "$target" && -n "$env_pref" ]]; then
        for cand in "${cand_arr[@]}"; do
            if [[ -x "$env_pref/bin/$cand" ]]; then
                target="$env_pref/bin/$cand"
                entry_mode="env_wrapper"
                break
            fi
        done
    fi

    # 3. Особый случай vawk (локальный скрипт из tools/speedseq/bin/vawk, требует gawk+python из ALIGN)
    if [[ -z "$target" && "$bin_name" == "vawk" && -x "$PIPELINE_ROOT/tools/speedseq/bin/vawk" ]]; then
        target="$PIPELINE_ROOT/tools/speedseq/bin/vawk"
        if [[ -n "$env_pref" ]]; then
            entry_mode="env_wrapper"
        else
            entry_mode="symlink_local"
        fi
    fi

    # 4. Локальные каталоги tools/ и EXTRA_BIN_DIRS
    if [[ -z "$target" ]]; then
        for d in "${FALLBACK_DIRS[@]}"; do
            for cand in "${cand_arr[@]}"; do
                if [[ -x "$d/$cand" ]]; then
                    target="$d/$cand"
                    entry_mode="symlink_local"
                    break 2
                fi
            done
        done
    fi

    # 5. Запасной поиск для python3 в ALIGN или системном PATH
    if [[ -z "$target" && "$bin_name" == "python3" && -n "${ENV_PREFIXES[ALIGN]:-}" ]]; then
        for cand in "${cand_arr[@]}"; do
            if [[ -x "${ENV_PREFIXES[ALIGN]}/bin/$cand" ]]; then
                target="${ENV_PREFIXES[ALIGN]}/bin/$cand"
                env_pref="${ENV_PREFIXES[ALIGN]}"
                used_env="ALIGN"
                entry_mode="env_wrapper"
                break
            fi
        done
    fi

    # 6. Системный PATH (исключая сам $BIN_DIR, чтобы не зациклиться)
    if [[ -z "$target" ]]; then
        for cand in "${cand_arr[@]}"; do
            found="$(command -v "$cand" 2>/dev/null || true)"
            if [[ -n "$found" && "$found" != "$BIN_DIR/$cand" && -x "$found" ]]; then
                target="$found"
                entry_mode="symlink_path"
                used_env="SYSTEM"
                break
            fi
        done
    fi

    if [[ -n "$target" ]]; then
        if [[ "$entry_mode" == "env_wrapper" ]]; then
            unset_disp=0
            [[ "$bin_name" == "qualimap" ]] && unset_disp=1
            extra_p=""
            [[ "$bin_name" == "vawk" ]] && extra_p="$BIN_DIR"
            if [[ "$MODE_FORCE" -eq 1 || ! -f "$entry_path" || -L "$entry_path" ]]; then
                rm -f "$entry_path"
                write_wrapper "$entry_path" "$used_env" "$env_pref" "$target" "$extra_p" "$unset_disp"
            fi
        else
            if [[ "$MODE_FORCE" -eq 1 || ! -L "$entry_path" || "$(readlink "$entry_path" 2>/dev/null || true)" != "$target" ]]; then
                rm -f "$entry_path"
                ln -sfn "$target" "$entry_path"
            fi
        fi

        vsnip="skipped"
        if [[ "$MODE_CHECK" -eq 1 || "$QUIET" -eq 0 ]]; then
            vsnip="$(get_version_snippet "$entry_path" "$vflag")"
        fi
        printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
            "$bin_name" "$used_env" "$entry_mode" "$req_kind" "$entry_path" "$target" "$vsnip" >> "$REPORT_TSV"
        READY_COUNT=$((READY_COUNT + 1))
    else
        printf "%s\t%s\tmissing\t%s\t%s\t-\t-\n" \
            "$bin_name" "$env_key" "$req_kind" "$entry_path" >> "$REPORT_TSV"
        if [[ "$req_kind" == "REQUIRED" ]]; then
            MISSING_REQUIRED=$((MISSING_REQUIRED + 1))
        fi
    fi
done

# Линковка общих кэшей референсов и FASTQ на aldan (если заданы в envs.conf)
if [[ -n "${SHARED_REF_CACHE_DIR:-}" && -d "$SHARED_REF_CACHE_DIR" ]]; then
    log_ep "Проверка кэша референсов: $SHARED_REF_CACHE_DIR"
    while IFS=$'\t' read -r ref_id cat relpath _rest; do
        [[ "$ref_id" == "id" || -z "$ref_id" ]] && continue
        [[ "$cat" == "tool" ]] && continue
        base="$(basename "$relpath")"
        dst="$PIPELINE_ROOT/$relpath"
        mkdir -p "$(dirname "$dst")"
        if [[ ! -e "$dst" ]]; then
            if [[ -e "$SHARED_REF_CACHE_DIR/$relpath" ]]; then
                ln -sfn "$SHARED_REF_CACHE_DIR/$relpath" "$dst"
            elif [[ -e "$SHARED_REF_CACHE_DIR/$base" ]]; then
                ln -sfn "$SHARED_REF_CACHE_DIR/$base" "$dst"
            fi
        fi
    done < "$PIPELINE_ROOT/${REFERENCES_MANIFEST:-config/references_urls.tsv}"
fi

if [[ -n "${SHARED_RAW_FASTQ_DIR:-}" && -d "$SHARED_RAW_FASTQ_DIR" && -f "$PIPELINE_ROOT/${LIBRARIES_MANIFEST:-config/libraries_urls.tsv}" ]]; then
    log_ep "Проверка кэша FASTQ: $SHARED_RAW_FASTQ_DIR"
    while IFS=$'\t' read -r lib _bc _lane _mate _part fname _url _md5 _sz enabled; do
        [[ "$lib" == "library" || "$enabled" != "1" ]] && continue
        dst="$PIPELINE_ROOT/data/raw/$lib/$fname"
        mkdir -p "$(dirname "$dst")"
        if [[ ! -e "$dst" ]]; then
            if [[ -e "$SHARED_RAW_FASTQ_DIR/$lib/$fname" ]]; then
                ln -sfn "$SHARED_RAW_FASTQ_DIR/$lib/$fname" "$dst"
            elif [[ -e "$SHARED_RAW_FASTQ_DIR/Sample_$lib/$fname" ]]; then
                ln -sfn "$SHARED_RAW_FASTQ_DIR/Sample_$lib/$fname" "$dst"
            elif [[ -e "$SHARED_RAW_FASTQ_DIR/$fname" ]]; then
                ln -sfn "$SHARED_RAW_FASTQ_DIR/$fname" "$dst"
            fi
        fi
    done < "$PIPELINE_ROOT/${LIBRARIES_MANIFEST:-config/libraries_urls.tsv}"
fi

# Логические мягкие ссылки на имеющиеся FASTQ в data/linked/<lib>/
for lib_dir in "$PIPELINE_ROOT"/data/raw/U*; do
    [[ -d "$lib_dir" ]] || continue
    lib_name="$(basename "$lib_dir")"
    mkdir -p "$PIPELINE_ROOT/data/linked/$lib_name"
    for fq in "$lib_dir"/*.fq.gz "$lib_dir"/*.fastq.gz; do
        [[ -e "$fq" ]] || continue
        ln -sfn "$fq" "$PIPELINE_ROOT/data/linked/$lib_name/$(basename "$fq")"
    done
done

log_ep "Входы настроены: готово=$READY_COUNT, отсутствует_обязательных=$MISSING_REQUIRED. Отчёт: $REPORT_TSV"

if [[ "$MODE_STRICT" -eq 1 && "$MISSING_REQUIRED" -gt 0 ]]; then
    echo "[ERROR] Отсутствуют обязательные инструменты ($MISSING_REQUIRED). См. $REPORT_TSV" >&2
    exit 1
fi
exit 0
