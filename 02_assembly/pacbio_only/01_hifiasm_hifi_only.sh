#!/bin/bash
# PacBio HiFi-only assembly — Hifiasm (без ONT ultra-long)
# Образец: Daughter (единственный с PacBio данными, 31.8x)
#
# Hifiasm в HiFi-only режиме без --ul флага.
# Для trio-фазирования используются k-меры родителей (Illumina).
# Ожидаемый результат: хорошая точность, но пропуски в центромерах и теломерах.
#
# Ref: Cheng et al. Nat Methods 2021 (hifiasm); Cheng et al. Nat Methods 2024

set -euo pipefail

eval "$(~/tools/miniconda3/bin/conda shell.bash hook)"
conda activate t2t_assembly

THREADS=${THREADS:-32}
WORKDIR=~/trio_t2t/02_assembly/pacbio_only
KMERDIR=~/trio_t2t/02_assembly/combined/kmer_dbs
mkdir -p $WORKDIR/{hifiasm_haploid,hifiasm_trio}

HIFI_FQ=~/PacBio_Data/Daughter_PB_extracted/Daughter_PB_HiFi.fastq.gz

echo "=== PacBio HiFi-only Assembly (Hifiasm) ==="
echo "Образец: Daughter | Покрытие: ~31.8x | Режим: HiFi-only"
echo "Запуск: $(date)"

# -------------------------------------------------------
# Режим 1: Haploid (без trio, без фазирования)
# -------------------------------------------------------
echo ""
echo "[1/2] Hifiasm haploid (без trio)..."
cd $WORKDIR/hifiasm_haploid

if [ ! -f "daughter_hifi.bp.p_ctg.gfa" ]; then
    hifiasm \
        -o daughter_hifi \
        -t $THREADS \
        $HIFI_FQ \
        2>&1 | tee hifiasm_haploid.log
fi

# Конвертировать GFA → FASTA
for SUFFIX in p_ctg a_ctg; do
    GFA="daughter_hifi.bp.${SUFFIX}.gfa"
    FA="daughter_hifi_${SUFFIX}.fa"
    if [ -f "$GFA" ] && [ ! -f "$FA" ]; then
        awk '/^S/{print ">"$2"\n"$3}' "$GFA" > "$FA"
        samtools faidx "$FA"
    fi
done

echo "  Статистика (primary contigs):"
seqkit stats -a daughter_hifi_p_ctg.fa 2>/dev/null || true

# -------------------------------------------------------
# Режим 2: Trio (с k-мерами родителей, HiFi-only)
# -------------------------------------------------------
echo ""
echo "[2/2] Hifiasm trio (с k-мерами родителей, без ONT)..."
cd $WORKDIR/hifiasm_trio

PAT_KMERS=$KMERDIR/pat_specific_k21.meryl
MAT_KMERS=$KMERDIR/mat_specific_k21.meryl

if [ -d "$PAT_KMERS" ] && [ -d "$MAT_KMERS" ]; then
    if [ ! -f "trio.hap1.p_ctg.gfa" ]; then
        hifiasm \
            -o trio \
            -t $THREADS \
            -1 $PAT_KMERS \
            -2 $MAT_KMERS \
            $HIFI_FQ \
            2>&1 | tee hifiasm_trio.log
    fi

    for HAP in hap1 hap2; do
        GFA="trio.${HAP}.p_ctg.gfa"
        FA="hifi_trio_${HAP}.fa"
        if [ -f "$GFA" ] && [ ! -f "$FA" ]; then
            awk '/^S/{print ">"$2"\n"$3}' "$GFA" > "$FA"
            samtools faidx "$FA"
        fi
    done

    echo "  Статистика hap1 (paternal):"
    seqkit stats -a hifi_trio_hap1.fa 2>/dev/null || true
    echo "  Статистика hap2 (maternal):"
    seqkit stats -a hifi_trio_hap2.fa 2>/dev/null || true
else
    echo "  k-мер БД не найдены. Запустите combined/01_kmer_db.sh сначала."
fi

echo ""
echo "Готово: $(date)"
echo "Следующий шаг: 02_verkko_hifi_only.sh"
