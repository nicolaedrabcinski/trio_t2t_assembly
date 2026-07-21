#!/bin/bash
# ONT-only assembly — Flye
# Образцы: Daughter (17.5x), Father (11.9x), Mother (11.0x)
#
# Flye — стандартный сборщик для ONT данных.
# Покрытие <20x субоптимально (рекомендуется 30x+), используем --nano-raw.
# Для Daughter (17.5x): --nano-hq (если Q20+ риды) или --nano-raw
# Для Father/Mother (~11x): --nano-raw с --asm-coverage для субсэмплинга

set -euo pipefail

eval "$(~/tools/miniconda3/bin/conda shell.bash hook)"
conda activate t2t_assembly

THREADS=${THREADS:-32}
GENOME_SIZE="3g"
WORKDIR=~/trio_t2t/02_assembly/ont_only
mkdir -p $WORKDIR/{Daughter,Father,Mother}

echo "=== ONT-only Assembly (Flye) ==="
echo "Запуск: $(date)"

# -------------------------------------------------------
# Функция сборки одного образца
# -------------------------------------------------------
assemble_flye() {
    local SAMPLE=$1
    local ONT_FQ=$2
    local COVERAGE=$3
    local HAPDIR=$WORKDIR/$SAMPLE

    echo ""
    echo "--- Flye: $SAMPLE (~${COVERAGE}x ONT) ---"

    # Выбор режима:
    # --nano-hq   = Q20+ (Nanopore R10.4.1 duplex/simplex super-accuracy)
    # --nano-raw  = Q7-15 (старые chemistry или uncorrected)
    # Наши данные: медиана Q17-22 → используем --nano-hq
    FLYE_MODE="--nano-hq"

    # Для низкого покрытия (<20x) не используем --asm-coverage (он для subsampling)
    EXTRA_FLAGS=""
    if (( $(echo "$COVERAGE > 40" | bc -l) )); then
        EXTRA_FLAGS="--asm-coverage 40"  # subsampling до 40x для скорости
    fi

    if [ ! -d "$HAPDIR/flye_output" ]; then
        flye \
            $FLYE_MODE $ONT_FQ \
            --genome-size $GENOME_SIZE \
            --out-dir $HAPDIR/flye_output \
            --threads $THREADS \
            $EXTRA_FLAGS \
            2>&1 | tee $HAPDIR/flye.log
        echo "  Flye для $SAMPLE завершён."
    else
        echo "  Уже существует, пропускаем."
    fi

    # Индексировать и показать статистику
    FA=$HAPDIR/flye_output/assembly.fasta
    if [ -f "$FA" ]; then
        samtools faidx "$FA"
        echo "  Статистика $SAMPLE:"
        seqkit stats -a "$FA" 2>/dev/null || true
    fi
}

# -------------------------------------------------------
# Daughter — 17.5x (самое высокое покрытие среди ONT)
# -------------------------------------------------------
assemble_flye "Daughter" \
    ~/Nanopore_Data/Daughter_ONT_nanopore.fastq.gz \
    17.5

# -------------------------------------------------------
# Father — 11.9x
# -------------------------------------------------------
assemble_flye "Father" \
    ~/Nanopore_Data/Father_ONT_nanopore.fastq.gz \
    11.9

# -------------------------------------------------------
# Mother — 11.0x
# -------------------------------------------------------
assemble_flye "Mother" \
    ~/Nanopore_Data/Mother_ONT_nanopore.fastq.gz \
    11.0

echo ""
echo "=== Flye ONT Summary ==="
for SAMPLE in Daughter Father Mother; do
    FA=$WORKDIR/$SAMPLE/flye_output/assembly.fasta
    if [ -f "$FA" ]; then
        echo "--- $SAMPLE ---"
        seqkit stats -a "$FA" 2>/dev/null || true
    fi
done

echo ""
echo "⚠️  Ожидаемое качество при низком покрытии:"
echo "   Daughter 17.5x: N50 ~1-5 Mb, много гэпов в повторах"
echo "   Father   11.9x: N50 ~500kb-1Mb, фрагментированная"
echo "   Mother   11.0x: N50 ~500kb-1Mb, фрагментированная"
echo "   Для T2T качества нужно ≥30x ultra-long ONT"
echo ""
echo "Готово: $(date)"
echo "Следующий шаг: 02_verkko_ont.sh"
