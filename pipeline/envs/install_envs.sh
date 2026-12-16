#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# Однократная установка 7 изолированных conda/mamba-окружений,
# Trim Galore v2.6.0 (Rust static binary), speedseq/vawk и базы snpEff GRCh37.75.
# Использует быстрый C++-солвер micromamba (автозагрузка 2.10.0-0 при отсутствии
# mamba/micromamba, чтобы избежать многочасового зависания старого conda).
# После установки активация (conda activate) НЕ требуется.
# ==============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
source "$PIPELINE_ROOT/config/pipeline.env"
source "$PIPELINE_ROOT/config/envs.conf"

ONLY_KEY=""
SKIP_CLEAN=0

while [[ $# -gt 0 ]]; do
    case "$1" in
        --only) ONLY_KEY="$2"; shift 2 ;;
        --skip-clean) SKIP_CLEAN=1; shift ;;
        -h|--help)
            cat <<'EOF'
Usage: ./envs/install_envs.sh [options]
  --only <qc|align|gatk|qualimap|call|snpeff|happy>  Установить только одно окружение
  --skip-clean                                       Не выполнять очистку кэша пакетов
EOF
            exit 0
            ;;
        *) echo "[ERROR] Неизвестный аргумент: $1" >&2; exit 2 ;;
    esac
done

MAMBA_ROOT="$PIPELINE_ROOT/tools/mamba_root"
MICROMAMBA_BIN="$PIPELINE_ROOT/tools/bin/micromamba"
MICROMAMBA_URL="https://github.com/mamba-org/micromamba-releases/releases/download/2.10.0-0/micromamba-linux-64"

SOLVER_KIND=""
SOLVER_BIN=""

if command -v micromamba >/dev/null 2>&1; then
    SOLVER_KIND="micromamba"
    SOLVER_BIN="$(command -v micromamba)"
elif [[ -x "$MICROMAMBA_BIN" ]]; then
    SOLVER_KIND="micromamba"
    SOLVER_BIN="$MICROMAMBA_BIN"
elif command -v mamba >/dev/null 2>&1; then
    SOLVER_KIND="mamba"
    SOLVER_BIN="$(command -v mamba)"
else
    echo "[INSTALL] Быстрый солвер mamba/micromamba не найден; скачиваем статический micromamba (2.10.0-0)..."
    mkdir -p "$(dirname "$MICROMAMBA_BIN")" "$MAMBA_ROOT"
    if command -v curl >/dev/null 2>&1 && curl -fL --retry 3 -o "${MICROMAMBA_BIN}.tmp" "$MICROMAMBA_URL"; then
        mv -f "${MICROMAMBA_BIN}.tmp" "$MICROMAMBA_BIN"
        chmod +x "$MICROMAMBA_BIN"
        SOLVER_KIND="micromamba"
        SOLVER_BIN="$MICROMAMBA_BIN"
    elif command -v wget >/dev/null 2>&1 && wget -O "${MICROMAMBA_BIN}.tmp" "$MICROMAMBA_URL"; then
        mv -f "${MICROMAMBA_BIN}.tmp" "$MICROMAMBA_BIN"
        chmod +x "$MICROMAMBA_BIN"
        SOLVER_KIND="micromamba"
        SOLVER_BIN="$MICROMAMBA_BIN"
    else
        rm -f "${MICROMAMBA_BIN}.tmp"
        echo "[WARN] Не удалось скачать micromamba; пробуем системный conda (может занять больше времени)."
        SOLVER_KIND="conda"
        SOLVER_BIN="$(command -v conda)"
    fi
fi

if [[ "$SOLVER_KIND" == "micromamba" ]]; then
    export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$MAMBA_ROOT}"
    mkdir -p "$MAMBA_ROOT_PREFIX"
fi

echo "[INSTALL] Используемый солвер: $SOLVER_KIND ($SOLVER_BIN)"

env_exists() {
    local env_name="$1"
    if [[ "$SOLVER_KIND" == "micromamba" ]]; then
        [[ -d "$MAMBA_ROOT_PREFIX/envs/$env_name/bin" ]]
    else
        conda env list | awk '{print $1}' | grep -qx "$env_name"
    fi
}

install_one_env() {
    local key="$1" yml="$2" env_name="$3" optional="${4:-0}"
    if [[ -n "$ONLY_KEY" && "$ONLY_KEY" != "$key" ]]; then
        return 0
    fi
    if env_exists "$env_name"; then
        echo "[INSTALL] Окружение $env_name ($key) уже существует — пропуск."
        return 0
    fi
    echo "[INSTALL] Создание окружения $env_name из $yml ($SOLVER_KIND)..."
    local rc=0
    if [[ "$SOLVER_KIND" == "micromamba" ]]; then
        "$SOLVER_BIN" create -y -n "$env_name" -f "$SCRIPT_DIR/$yml" --channel-priority flexible || rc=$?
    else
        "$SOLVER_BIN" env create -n "$env_name" -f "$SCRIPT_DIR/$yml" || rc=$?
    fi
    if [[ "$rc" -ne 0 ]]; then
        if [[ "$optional" == "1" ]]; then
            echo "[WARN] Не удалось создать опциональное окружение $env_name; для benchmark сработает fallback rtg vcfeval."
            return 0
        fi
        echo "[ERROR] Ошибка создания обязательного окружения $env_name." >&2
        exit 1
    fi
}

install_one_env "qc"       "01_qc.yml"       "${ENV_NAME_QC:-hg001_qc}"             0
install_one_env "align"    "02_align.yml"    "${ENV_NAME_ALIGN:-hg001_align}"       0
install_one_env "gatk"     "03_gatk.yml"     "${ENV_NAME_GATK:-hg001_gatk}"         0
install_one_env "qualimap" "04_qualimap.yml" "${ENV_NAME_QUALIMAP:-hg001_qualimap}" 0
install_one_env "call"     "05_call.yml"     "${ENV_NAME_CALL:-hg001_call}"         0
install_one_env "snpeff"   "06_snpeff.yml"   "${ENV_NAME_SNPEFF:-hg001_snpeff}"     1
install_one_env "happy"    "07_happy.yml"    "${ENV_NAME_HAPPY:-hg001_happy}"       1

if [[ -z "$ONLY_KEY" ]]; then
    mkdir -p "$PIPELINE_ROOT/tools/trimgalore" "$PIPELINE_ROOT/tools/speedseq/bin"
    if [[ ! -x "${MAMBA_ROOT_PREFIX:-$MAMBA_ROOT}/envs/${ENV_NAME_QC:-hg001_qc}/bin/trim_galore" && ! -x "$PIPELINE_ROOT/tools/trimgalore/trim_galore" ]]; then
        curl -fL -C - -o "$PIPELINE_ROOT/tools/trimgalore/trim_galore-linux-x86_64.tar.gz" \
            "https://github.com/FelixKrueger/TrimGalore/releases/download/v2.6.0/trim_galore-linux-x86_64.tar.gz"
        tar -xzf "$PIPELINE_ROOT/tools/trimgalore/trim_galore-linux-x86_64.tar.gz" -C "$PIPELINE_ROOT/tools/trimgalore"
        tg_found="$(find "$PIPELINE_ROOT/tools/trimgalore" -type f \( -name "trim_galore" -o -name "trim_galore-linux-*" -o -name "trim-galore*" \) ! -name "*.tar.gz" ! -name "*.sha256" | head -n 1 || true)"
        if [[ -n "$tg_found" ]]; then
            chmod +x "$tg_found"
            if [[ "$tg_found" != "$PIPELINE_ROOT/tools/trimgalore/trim_galore" ]]; then
                ln -sfn "$tg_found" "$PIPELINE_ROOT/tools/trimgalore/trim_galore"
            fi
        fi
    fi

    if [[ ! -x "$PIPELINE_ROOT/tools/speedseq/bin/speedseq" ]]; then
        curl -fL -o "$PIPELINE_ROOT/tools/speedseq/bin/speedseq" \
            "https://raw.githubusercontent.com/hall-lab/speedseq/master/bin/speedseq"
    fi
    if [[ ! -x "$PIPELINE_ROOT/tools/speedseq/bin/vawk" ]]; then
        curl -fL -o "$PIPELINE_ROOT/tools/speedseq/bin/vawk" \
            "https://raw.githubusercontent.com/cc2qe/vawk/master/vawk"
    fi
    chmod +x "$PIPELINE_ROOT/tools/speedseq/bin/speedseq" "$PIPELINE_ROOT/tools/speedseq/bin/vawk"

    bash "$PIPELINE_ROOT/scripts/setup_env_entrypoints.sh" --force --check

    if [[ -x "$PIPELINE_ROOT/bin/snpEff" ]]; then
        "$PIPELINE_ROOT/bin/snpEff" download -v "${SNPEFF_GENOME:-GRCh37.75}" || \
            echo "[WARN] Не удалось скачать базу snpEff ${SNPEFF_GENOME:-GRCh37.75}; проверьте вручную."
    fi
fi

if [[ "$SKIP_CLEAN" -eq 0 ]]; then
    if [[ "$SOLVER_KIND" == "micromamba" ]]; then
        "$SOLVER_BIN" clean -a -y || true
    else
        conda clean -a -y || true
    fi
fi

echo "[INSTALL] Готово! Проверьте входы: ./scripts/setup_env_entrypoints.sh --check"
