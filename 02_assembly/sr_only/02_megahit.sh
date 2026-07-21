#!/bin/bash
# Short-reads assembly — MEGAHIT
# Образцы: Daughter, Father, Mother (Illumina + BGI short reads)
#
# MEGAHIT — быстрый сборщик с низким потреблением памяти (~50-100 GB RAM).
# Использует несколько размеров k-меров (мультиуровневый граф де Брёйна).
# Лучше масштабируется для больших геномов чем SPAdes при ограничении RAM.
# Ограничение: не разрешает повторы длиннее длины чтений (150bp).

set -euo pipefail

eval "$(~/tools/miniconda3/bin/conda shell.bash hook)"
conda activate t2t_assembly

THREADS=${THREADS:-32}
WORKDIR=~/trio_t2t/02_assembly/sr_only
mkdir -p $WORKDIR/{Daughter,Father,Mother}

echo "=== Short-reads Assembly (MEGAHIT) ==="
echo "Запуск: $(date)"

# -------------------------------------------------------
# Подготовка: конвертация BGI BAM → FASTQ (если ещё не сделано)
# -------------------------------------------------------
extract_bgi_fastq() {
    local SAMPLE=$1
    local BAM=$2
    local R1=$WORKDIR/$SAMPLE/bgi_R1.fastq.gz
    local R2=$WORKDIR/$SAMPLE/bgi_R2.fastq.gz

    if [ ! -f "$R1" ]; then
        echo "  Извлечение FASTQ из BAM для $SAMPLE..."
        samtools sort -n -@ $THREADS "$BAM" | \
            samtools fastq -@ $THREADS \
                -1 "$R1" \
                -2 "$R2" \
                -0 /dev/null -s /dev/null \
                -N
        echo "  Готово: $R1, $R2"
    fi
}

echo ""
echo "[Подготовка] BGI BAM → FASTQ..."
extract_bgi_fastq "Father" ~/BGI_Data/Father_BGI/Father_BGI.bam
extract_bgi_fastq "Mother" ~/BGI_Data/Mother_BGI/Mother_BGI.bam

# -------------------------------------------------------
# Функция сборки MEGAHIT
# -------------------------------------------------------
assemble_megahit() {
    local SAMPLE=$1
    local ILL_R1=$2
    local ILL_R2=$3
    local BGI_R1=$4
    local BGI_R2=$5
    local OUTDIR=$WORKDIR/$SAMPLE/megahit

    echo ""
    echo "--- MEGAHIT: $SAMPLE ---"

    # MEGAHIT не перезаписывает — удаляем если незавершён
    if [ -d "$OUTDIR" ] && [ ! -f "$OUTDIR/final.contigs.fa" ]; then
        echo "  Удаляем незавершённую сборку..."
        rm -rf "$OUTDIR"
    fi

    if [ ! -f "$OUTDIR/final.contigs.fa" ]; then
        # Собираем строки для reads (MEGAHIT принимает comma-separated списки)
        local R1_LIST=""
        local R2_LIST=""

        if [ -f "$ILL_R1" ]; then
            R1_LIST="$ILL_R1"
            R2_LIST="$ILL_R2"
            echo "  + Illumina: $ILL_R1"
        fi

        if [ -f "$BGI_R1" ]; then
            R1_LIST="${R1_LIST:+$R1_LIST,}$BGI_R1"
            R2_LIST="${R2_LIST:+$R2_LIST,}$BGI_R2"
            echo "  + BGI: $BGI_R1"
        fi

        megahit \
            -1 "$R1_LIST" \
            -2 "$R2_LIST" \
            --k-list 21,31,41,51,61,71,81,91,101,111,121,131,141 \
            --min-count 2 \
            --min-contig-len 500 \
            -o "$OUTDIR" \
            -t $THREADS \
            --memory 0.7 \
            2>&1 | tee $WORKDIR/$SAMPLE/megahit.log

        echo "  MEGAHIT для $SAMPLE завершён."
    else
        echo "  Уже существует, пропускаем."
    fi

    # Статистика
    FA=$OUTDIR/final.contigs.fa
    if [ -f "$FA" ]; then
        samtools faidx "$FA" 2>/dev/null || true
        echo "  Статистика $SAMPLE:"
        seqkit stats -a "$FA" 2>/dev/null || true
    fi
}

# -------------------------------------------------------
# Daughter — Illumina + BGI FASTQ
# -------------------------------------------------------
assemble_megahit "Daughter" \
    ~/Illumina_Data/Daughter_Illumina/AN00014167/D-1P_R1.fastq.gz \
    ~/Illumina_Data/Daughter_Illumina/AN00014167/D-1P_R2.fastq.gz \
    ~/BGI_Data/Daughter_BGI/F23A480000314_HOMkproR/result/D_1BGI/clean_data/E150016531_L01_75_1.fq.gz \
    ~/BGI_Data/Daughter_BGI/F23A480000314_HOMkproR/result/D_1BGI/clean_data/E150016531_L01_75_2.fq.gz

# -------------------------------------------------------
# Father — Illumina + BGI (из BAM)
# -------------------------------------------------------
assemble_megahit "Father" \
    ~/Illumina_Data/Father_Illumina/AN00015226/F-1P_R1.fastq.gz \
    ~/Illumina_Data/Father_Illumina/AN00015226/F-1P_R2.fastq.gz \
    $WORKDIR/Father/bgi_R1.fastq.gz \
    $WORKDIR/Father/bgi_R2.fastq.gz

# -------------------------------------------------------
# Mother — Illumina + BGI (из BAM)
# -------------------------------------------------------
assemble_megahit "Mother" \
    ~/Illumina_Data/Mother_Illumina/Mother_Illumina_R1.fastq.gz \
    ~/Illumina_Data/Mother_Illumina/Mother_Illumina_R2.fastq.gz \
    $WORKDIR/Mother/bgi_R1.fastq.gz \
    $WORKDIR/Mother/bgi_R2.fastq.gz

# -------------------------------------------------------
# Итоговая статистика
# -------------------------------------------------------
echo ""
echo "=== MEGAHIT Summary ==="
for SAMPLE in Daughter Father Mother; do
    FA=$WORKDIR/$SAMPLE/megahit/final.contigs.fa
    if [ -f "$FA" ]; then
        echo "--- $SAMPLE ---"
        seqkit stats -a "$FA" 2>/dev/null || true
    fi
done

echo ""
echo "Ожидаемое качество (MEGAHIT short-reads only):"
echo "  N50 ~1-5 kb, сильно фрагментированная"
echo "  Преимущество перед SPAdes: быстрее, <100 GB RAM"
echo "  Недостаток: хуже для диплоидных организмов"
echo "  Повторы, центромеры, теломеры не разрешаются"
echo ""
echo "Готово: $(date)"
