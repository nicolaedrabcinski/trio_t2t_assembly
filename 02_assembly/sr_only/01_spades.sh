#!/bin/bash
# Short-reads assembly — SPAdes
# Образцы: Daughter, Father, Mother (Illumina + BGI short reads)
#
# SPAdes — граф де Брёйна, лучший вариант для Illumina данных.
# Для генома человека (~3 Гб): требует ~400-800 GB RAM.
# При нехватке памяти используйте 02_megahit.sh (< 100 GB RAM).
#
# Daughter: Illumina AN00014167 + BGI E150016531 (150bp paired-end)
# Father:   Illumina AN00015226 + BGI BAM (извлекаем FASTQ)
# Mother:   Illumina Mother_Illumina + BGI BAM

set -euo pipefail

eval "$(~/tools/miniconda3/bin/conda shell.bash hook)"
conda activate t2t_assembly

THREADS=${THREADS:-32}
WORKDIR=~/trio_t2t/02_assembly/sr_only
mkdir -p $WORKDIR/{Daughter,Father,Mother}

echo "=== Short-reads Assembly (SPAdes) ==="
echo "Запуск: $(date)"
echo "ВНИМАНИЕ: требуется ~400-800 GB RAM для генома человека"

# -------------------------------------------------------
# Подготовка: конвертация BGI BAM → FASTQ для Father/Mother
# -------------------------------------------------------
extract_bgi_fastq() {
    local SAMPLE=$1
    local BAM=$2
    local OUTDIR=$WORKDIR/$SAMPLE

    local R1=$OUTDIR/bgi_R1.fastq.gz
    local R2=$OUTDIR/bgi_R2.fastq.gz

    if [ ! -f "$R1" ]; then
        echo "  Извлечение FASTQ из $BAM..."
        samtools sort -n -@ $THREADS "$BAM" | \
            samtools fastq -@ $THREADS \
                -1 "$R1" \
                -2 "$R2" \
                -0 /dev/null -s /dev/null \
                -N
        echo "  BGI FASTQ готов: $R1, $R2"
    else
        echo "  BGI FASTQ уже существует, пропускаем."
    fi
}

echo ""
echo "[Подготовка] Конвертация BGI BAM → FASTQ..."
extract_bgi_fastq "Father" ~/BGI_Data/Father_BGI/Father_BGI.bam
extract_bgi_fastq "Mother" ~/BGI_Data/Mother_BGI/Mother_BGI.bam

# -------------------------------------------------------
# Функция сборки SPAdes
# -------------------------------------------------------
assemble_spades() {
    local SAMPLE=$1
    local ILL_R1=$2
    local ILL_R2=$3
    local BGI_R1=$4
    local BGI_R2=$5
    local OUTDIR=$WORKDIR/$SAMPLE/spades

    echo ""
    echo "--- SPAdes: $SAMPLE ---"
    mkdir -p $OUTDIR

    if [ ! -f "$OUTDIR/scaffolds.fasta" ]; then
        # Флаги для нескольких библиотек: --pe1 и --pe2 для разных источников
        local LIB_FLAGS=""

        # Illumina reads (первичная библиотека)
        if [ -f "$ILL_R1" ] && [ -f "$ILL_R2" ]; then
            LIB_FLAGS="$LIB_FLAGS --pe1-1 $ILL_R1 --pe1-2 $ILL_R2"
            echo "  + Illumina: $ILL_R1"
        fi

        # BGI reads (вторая библиотека)
        if [ -f "$BGI_R1" ] && [ -f "$BGI_R2" ]; then
            LIB_FLAGS="$LIB_FLAGS --pe2-1 $BGI_R1 --pe2-2 $BGI_R2"
            echo "  + BGI: $BGI_R1"
        fi

        spades.py \
            $LIB_FLAGS \
            --careful \
            -k 21,33,55,77,99,127 \
            -o $OUTDIR \
            --threads $THREADS \
            --memory 700 \
            2>&1 | tee $OUTDIR/spades.log

        echo "  SPAdes для $SAMPLE завершён."
    else
        echo "  Уже существует, пропускаем."
    fi

    # Статистика
    FA=$OUTDIR/scaffolds.fasta
    if [ -f "$FA" ]; then
        samtools faidx "$FA"
        echo "  Статистика $SAMPLE:"
        seqkit stats -a "$FA" 2>/dev/null || true
    fi
}

# -------------------------------------------------------
# Daughter — Illumina AN00014167 + BGI E150016531
# -------------------------------------------------------
assemble_spades "Daughter" \
    ~/Illumina_Data/Daughter_Illumina/AN00014167/D-1P_R1.fastq.gz \
    ~/Illumina_Data/Daughter_Illumina/AN00014167/D-1P_R2.fastq.gz \
    ~/BGI_Data/Daughter_BGI/F23A480000314_HOMkproR/result/D_1BGI/clean_data/E150016531_L01_75_1.fq.gz \
    ~/BGI_Data/Daughter_BGI/F23A480000314_HOMkproR/result/D_1BGI/clean_data/E150016531_L01_75_2.fq.gz

# -------------------------------------------------------
# Father — Illumina AN00015226 + BGI (из BAM)
# -------------------------------------------------------
assemble_spades "Father" \
    ~/Illumina_Data/Father_Illumina/AN00015226/F-1P_R1.fastq.gz \
    ~/Illumina_Data/Father_Illumina/AN00015226/F-1P_R2.fastq.gz \
    $WORKDIR/Father/bgi_R1.fastq.gz \
    $WORKDIR/Father/bgi_R2.fastq.gz

# -------------------------------------------------------
# Mother — Illumina Mother_Illumina + BGI (из BAM)
# -------------------------------------------------------
assemble_spades "Mother" \
    ~/Illumina_Data/Mother_Illumina/Mother_Illumina_R1.fastq.gz \
    ~/Illumina_Data/Mother_Illumina/Mother_Illumina_R2.fastq.gz \
    $WORKDIR/Mother/bgi_R1.fastq.gz \
    $WORKDIR/Mother/bgi_R2.fastq.gz

# -------------------------------------------------------
# Итоговая статистика
# -------------------------------------------------------
echo ""
echo "=== SPAdes Summary ==="
for SAMPLE in Daughter Father Mother; do
    FA=$WORKDIR/$SAMPLE/spades/scaffolds.fasta
    if [ -f "$FA" ]; then
        echo "--- $SAMPLE ---"
        seqkit stats -a "$FA" 2>/dev/null || true
    fi
done

echo ""
echo "Ожидаемое качество (short-reads only для 3 Гб генома):"
echo "  N50 ~1-10 kb, фрагментированная (повторы не разрешаются)"
echo "  Покрытие повторяющихся регионов (<Illumina длина чтений 150bp)"
echo "  Центромеры, теломеры, спутниковые ДНК — не собираются"
echo ""
echo "Готово: $(date)"
echo "Следующий шаг: 02_megahit.sh (низкая RAM альтернатива)"
