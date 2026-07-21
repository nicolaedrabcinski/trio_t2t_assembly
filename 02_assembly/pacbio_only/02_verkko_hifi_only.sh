#!/bin/bash
# PacBio HiFi-only assembly — Verkko (без ONT)
# Образец: Daughter (31.8x HiFi)
#
# Verkko в HiFi-only режиме (без --nano флага).
# Граф-ориентированный сборщик, T2T-дизайн.

set -euo pipefail

eval "$(~/tools/miniconda3/bin/conda shell.bash hook)"
conda activate t2t_assembly

THREADS=${THREADS:-32}
WORKDIR=~/trio_t2t/02_assembly/pacbio_only
KMERDIR=~/trio_t2t/02_assembly/combined/kmer_dbs
mkdir -p $WORKDIR/verkko_haploid $WORKDIR/verkko_trio

HIFI_FQ=~/PacBio_Data/Daughter_PB_extracted/Daughter_PB_HiFi.fastq.gz

echo "=== PacBio HiFi-only Assembly (Verkko) ==="
echo "Образец: Daughter | Покрытие: ~31.8x"
echo "Запуск: $(date)"

# -------------------------------------------------------
# Режим 1: Verkko haploid
# -------------------------------------------------------
echo ""
echo "[1/2] Verkko haploid..."
if [ ! -d "$WORKDIR/verkko_haploid/assembly" ]; then
    verkko \
        -d $WORKDIR/verkko_haploid/assembly \
        --hifi $HIFI_FQ \
        --threads $THREADS \
        2>&1 | tee $WORKDIR/verkko_haploid/verkko.log
fi

FA=$WORKDIR/verkko_haploid/assembly/assembly.fasta
if [ -f "$FA" ]; then
    samtools faidx "$FA"
    echo "  Статистика:"
    seqkit stats -a "$FA" 2>/dev/null || true
fi

# -------------------------------------------------------
# Режим 2: Verkko trio (с k-мерами родителей)
# -------------------------------------------------------
echo ""
echo "[2/2] Verkko trio (HiFi + k-меры родителей)..."
PAT_KMERS=$KMERDIR/pat_specific_k21.meryl
MAT_KMERS=$KMERDIR/mat_specific_k21.meryl

if [ -d "$PAT_KMERS" ] && [ -d "$MAT_KMERS" ]; then
    if [ ! -d "$WORKDIR/verkko_trio/assembly" ]; then
        verkko \
            -d $WORKDIR/verkko_trio/assembly \
            --hifi $HIFI_FQ \
            --trio-1 $PAT_KMERS \
            --trio-2 $MAT_KMERS \
            --threads $THREADS \
            2>&1 | tee $WORKDIR/verkko_trio/verkko.log
    fi

    for HAP in haplotype1 haplotype2; do
        FA=$WORKDIR/verkko_trio/assembly/assembly.${HAP}.fasta
        if [ -f "$FA" ]; then
            samtools faidx "$FA"
            echo "  ${HAP}:"
            seqkit stats -a "$FA" 2>/dev/null || true
        fi
    done
else
    echo "  k-мер БД не найдены. Запустите combined/01_kmer_db.sh сначала."
fi

echo ""
echo "Готово: $(date)"
