#!/bin/bash
# ONT-only assembly — Verkko
# Образцы: Daughter (17.5x), Father (11.9x), Mother (11.0x)
#
# Verkko в ONT-only режиме (без --hifi).
# Лучше справляется с повторными регионами чем Flye за счёт граф-подхода.
# Trio-режим: для Daughter можно использовать родительские k-меры.

set -euo pipefail

eval "$(~/tools/miniconda3/bin/conda shell.bash hook)"
conda activate t2t_assembly

THREADS=${THREADS:-32}
WORKDIR=~/trio_t2t/02_assembly/ont_only
KMERDIR=~/trio_t2t/02_assembly/combined/kmer_dbs
mkdir -p $WORKDIR/{Daughter,Father,Mother}

echo "=== ONT-only Assembly (Verkko) ==="
echo "Запуск: $(date)"

assemble_verkko() {
    local SAMPLE=$1
    local ONT_FQ=$2
    local USE_TRIO=${3:-false}
    local HAPDIR=$WORKDIR/$SAMPLE/verkko

    echo ""
    echo "--- Verkko ONT: $SAMPLE (trio=$USE_TRIO) ---"

    mkdir -p $HAPDIR

    if [ ! -d "$HAPDIR/assembly" ]; then
        TRIO_FLAGS=""
        if [ "$USE_TRIO" = "true" ]; then
            PAT_KMERS=$KMERDIR/pat_specific_k21.meryl
            MAT_KMERS=$KMERDIR/mat_specific_k21.meryl
            if [ -d "$PAT_KMERS" ] && [ -d "$MAT_KMERS" ]; then
                TRIO_FLAGS="--trio-1 $PAT_KMERS --trio-2 $MAT_KMERS"
                echo "  Trio-режим: используем k-меры родителей"
            fi
        fi

        verkko \
            -d $HAPDIR/assembly \
            --nano $ONT_FQ \
            --threads $THREADS \
            $TRIO_FLAGS \
            2>&1 | tee $HAPDIR/verkko.log

        echo "  Verkko для $SAMPLE завершён."
    else
        echo "  Уже существует, пропускаем."
    fi

    # Статистика
    if [ "$USE_TRIO" = "true" ]; then
        for HAP in haplotype1 haplotype2; do
            FA=$HAPDIR/assembly/assembly.${HAP}.fasta
            if [ -f "$FA" ]; then
                samtools faidx "$FA"
                echo "  $SAMPLE $HAP:"
                seqkit stats -a "$FA" 2>/dev/null || true
            fi
        done
    else
        FA=$HAPDIR/assembly/assembly.fasta
        if [ -f "$FA" ]; then
            samtools faidx "$FA"
            echo "  $SAMPLE:"
            seqkit stats -a "$FA" 2>/dev/null || true
        fi
    fi
}

# Daughter: с trio-фазированием (есть k-меры родителей)
assemble_verkko "Daughter" \
    ~/Nanopore_Data/Daughter_ONT_nanopore.fastq.gz \
    true

# Father: без trio (нет другого родителя с достаточным покрытием)
assemble_verkko "Father" \
    ~/Nanopore_Data/Father_ONT_nanopore.fastq.gz \
    false

# Mother: без trio
assemble_verkko "Mother" \
    ~/Nanopore_Data/Mother_ONT_nanopore.fastq.gz \
    false

echo ""
echo "Готово: $(date)"
