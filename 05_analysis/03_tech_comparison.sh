#!/bin/bash
# Сравнение сборок по технологиям
# Сравниваем все сборки: PacBio-only, ONT-only, Short-reads, Combined T2T
#
# Инструменты: QUAST (контиги/скаффолды), Merqury (QV, k-mers), seqkit (статистика)
# Референс: CHM13v2.0 для chromosome-level оценки

set -euo pipefail

eval "$(~/tools/miniconda3/bin/conda shell.bash hook)"
conda activate t2t_eval

THREADS=${THREADS:-32}
WORKDIR=~/trio_t2t
ASMDIR=$WORKDIR/02_assembly
OUTDIR=$WORKDIR/05_analysis/tech_comparison
KMERDIR=$ASMDIR/combined/kmer_dbs
CHM13_REF=~/refs/chm13v2.0.fa

mkdir -p $OUTDIR/{seqkit_stats,quast,merqury}

echo "=== Technology Comparison ==="
echo "Запуск: $(date)"

# -------------------------------------------------------
# Сбор всех сборок в единый реестр
# -------------------------------------------------------

declare -A ASSEMBLIES  # ключ: "label", значение: "path"

# --- PacBio-only (Daughter) ---
add_if_exists() {
    local LABEL=$1
    local FA=$2
    if [ -f "$FA" ]; then
        ASSEMBLIES["$LABEL"]="$FA"
        echo "  [+] $LABEL"
    else
        echo "  [-] $LABEL (не найдена: $FA)"
    fi
}

echo ""
echo "Индексация доступных сборок..."

# PacBio HiFi-only
add_if_exists "PB_Hifiasm_haploid" \
    "$ASMDIR/pacbio_only/hifiasm_haploid/daughter_hifi_p_ctg.fa"
add_if_exists "PB_Hifiasm_trio_hap1" \
    "$ASMDIR/pacbio_only/hifiasm_trio/hifi_trio_hap1.fa"
add_if_exists "PB_Hifiasm_trio_hap2" \
    "$ASMDIR/pacbio_only/hifiasm_trio/hifi_trio_hap2.fa"
add_if_exists "PB_Verkko_haploid" \
    "$ASMDIR/pacbio_only/verkko_haploid/assembly/assembly.fasta"
add_if_exists "PB_Verkko_trio_hap1" \
    "$ASMDIR/pacbio_only/verkko_trio/assembly/assembly.haplotype1.fasta"
add_if_exists "PB_Verkko_trio_hap2" \
    "$ASMDIR/pacbio_only/verkko_trio/assembly/assembly.haplotype2.fasta"

# ONT-only
for SAMPLE in Daughter Father Mother; do
    add_if_exists "ONT_Flye_${SAMPLE}" \
        "$ASMDIR/ont_only/$SAMPLE/flye_output/assembly.fasta"
    add_if_exists "ONT_Verkko_${SAMPLE}" \
        "$ASMDIR/ont_only/$SAMPLE/verkko/assembly/assembly.fasta"
done
# Daughter trio-phased ONT-Verkko
add_if_exists "ONT_Verkko_Daughter_hap1" \
    "$ASMDIR/ont_only/Daughter/verkko/assembly/assembly.haplotype1.fasta"
add_if_exists "ONT_Verkko_Daughter_hap2" \
    "$ASMDIR/ont_only/Daughter/verkko/assembly/assembly.haplotype2.fasta"

# Short-reads only
for SAMPLE in Daughter Father Mother; do
    add_if_exists "SR_SPAdes_${SAMPLE}" \
        "$ASMDIR/sr_only/$SAMPLE/spades/scaffolds.fasta"
    add_if_exists "SR_MEGAHIT_${SAMPLE}" \
        "$ASMDIR/sr_only/$SAMPLE/megahit/final.contigs.fa"
done

# Combined T2T (Daughter)
add_if_exists "Combined_Hifiasm_trio_hap1" \
    "$ASMDIR/combined/hifiasm_trio/hifiasm_hap1.fa"
add_if_exists "Combined_Hifiasm_trio_hap2" \
    "$ASMDIR/combined/hifiasm_trio/hifiasm_hap2.fa"
add_if_exists "Combined_Verkko_trio_hap1" \
    "$ASMDIR/combined/verkko_trio/assembly/assembly.haplotype1.fasta"
add_if_exists "Combined_Verkko_trio_hap2" \
    "$ASMDIR/combined/verkko_trio/assembly/assembly.haplotype2.fasta"
add_if_exists "Combined_T2T_pat" \
    "$WORKDIR/03_polishing/round2/pat/pat_polished_r2.fa"
add_if_exists "Combined_T2T_mat" \
    "$WORKDIR/03_polishing/round2/mat/mat_polished_r2.fa"

echo ""
echo "Найдено сборок: ${#ASSEMBLIES[@]}"

# -------------------------------------------------------
# 1. seqkit stats — базовая статистика всех сборок
# -------------------------------------------------------
echo ""
echo "[1/3] seqkit stats..."

STATS_TSV=$OUTDIR/seqkit_stats/all_assemblies_stats.tsv
> $STATS_TSV  # очищаем

HEADER_WRITTEN=false
for LABEL in "${!ASSEMBLIES[@]}"; do
    FA="${ASSEMBLIES[$LABEL]}"
    if [ -f "$FA" ]; then
        RESULT=$(seqkit stats -a -T "$FA" 2>/dev/null || true)
        if [ "$HEADER_WRITTEN" = false ]; then
            echo -e "label\t$(echo "$RESULT" | head -1)" >> $STATS_TSV
            HEADER_WRITTEN=true
        fi
        echo -e "$LABEL\t$(echo "$RESULT" | tail -1)" >> $STATS_TSV
    fi
done

echo "  Статистика сохранена: $STATS_TSV"
column -t $STATS_TSV 2>/dev/null | head -30 || true

# -------------------------------------------------------
# 2. QUAST — хромосомная оценка (если есть референс)
# -------------------------------------------------------
echo ""
echo "[2/3] QUAST comparison..."

if [ -f "$CHM13_REF" ]; then
    # Группируем по технологии для наглядного сравнения
    run_quast_group() {
        local GROUP=$1
        shift
        local FAS=("$@")

        local VALID_FAS=()
        local LABELS=()
        for FA in "${FAS[@]}"; do
            if [ -f "$FA" ]; then
                VALID_FAS+=("$FA")
            fi
        done

        if [ ${#VALID_FAS[@]} -gt 0 ]; then
            local QOUT=$OUTDIR/quast/${GROUP}
            mkdir -p $QOUT
            quast.py \
                --reference "$CHM13_REF" \
                --min-contig 10000 \
                --threads $THREADS \
                -o "$QOUT" \
                "${VALID_FAS[@]}" \
                2>&1 | tail -5
            echo "  $GROUP: $QOUT/report.tsv"
        fi
    }

    # PacBio vs ONT vs SR (Daughter, один гаплотип)
    run_quast_group "daughter_tech_comparison" \
        "$ASMDIR/pacbio_only/hifiasm_haploid/daughter_hifi_p_ctg.fa" \
        "$ASMDIR/pacbio_only/verkko_haploid/assembly/assembly.fasta" \
        "$ASMDIR/ont_only/Daughter/flye_output/assembly.fasta" \
        "$ASMDIR/ont_only/Daughter/verkko/assembly/assembly.fasta" \
        "$ASMDIR/sr_only/Daughter/spades/scaffolds.fasta" \
        "$ASMDIR/sr_only/Daughter/megahit/final.contigs.fa" \
        "$ASMDIR/combined/hifiasm_trio/hifiasm_hap1.fa"

    # ONT-only: Daughter vs Father vs Mother
    run_quast_group "ont_sample_comparison" \
        "$ASMDIR/ont_only/Daughter/flye_output/assembly.fasta" \
        "$ASMDIR/ont_only/Father/flye_output/assembly.fasta" \
        "$ASMDIR/ont_only/Mother/flye_output/assembly.fasta"

    # SR: Daughter vs Father vs Mother
    run_quast_group "sr_sample_comparison" \
        "$ASMDIR/sr_only/Daughter/megahit/final.contigs.fa" \
        "$ASMDIR/sr_only/Father/megahit/final.contigs.fa" \
        "$ASMDIR/sr_only/Mother/megahit/final.contigs.fa"

else
    echo "  Пропускаем QUAST: $CHM13_REF не найден"
    echo "  Скачайте: wget https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0.fa.gz"
fi

# -------------------------------------------------------
# 3. Merqury QV — качество сборки по k-мерам
# -------------------------------------------------------
echo ""
echo "[3/3] Merqury QV (Daughter assemblies)..."

DAUGHTER_K21=$KMERDIR/daughter_k21.meryl

if [ -d "$DAUGHTER_K21" ]; then
    merqury_eval() {
        local LABEL=$1
        local FA=$2
        local MOUT=$OUTDIR/merqury/$LABEL

        if [ -f "$FA" ]; then
            mkdir -p $MOUT
            cd $MOUT
            merqury.sh "$DAUGHTER_K21" "$FA" "$LABEL" \
                2>&1 | tail -3
            echo "  $LABEL QV: $(grep QV ${LABEL}.qv 2>/dev/null | awk '{print $NF}' || echo 'N/A')"
            cd - > /dev/null
        fi
    }

    merqury_eval "PB_hifiasm_haploid" \
        "$ASMDIR/pacbio_only/hifiasm_haploid/daughter_hifi_p_ctg.fa"
    merqury_eval "PB_verkko_haploid" \
        "$ASMDIR/pacbio_only/verkko_haploid/assembly/assembly.fasta"
    merqury_eval "ONT_flye_daughter" \
        "$ASMDIR/ont_only/Daughter/flye_output/assembly.fasta"
    merqury_eval "ONT_verkko_daughter" \
        "$ASMDIR/ont_only/Daughter/verkko/assembly/assembly.fasta"
    merqury_eval "SR_spades_daughter" \
        "$ASMDIR/sr_only/Daughter/spades/scaffolds.fasta"
    merqury_eval "SR_megahit_daughter" \
        "$ASMDIR/sr_only/Daughter/megahit/final.contigs.fa"
    merqury_eval "Combined_hifiasm_hap1" \
        "$ASMDIR/combined/hifiasm_trio/hifiasm_hap1.fa"
else
    echo "  Пропускаем Merqury: $DAUGHTER_K21 не найден"
    echo "  Запустите combined/01_kmer_db.sh сначала"
fi

# -------------------------------------------------------
# Итоговая таблица сравнения
# -------------------------------------------------------
echo ""
echo "=== Итоговое сравнение (seqkit stats) ==="
if [ -f "$STATS_TSV" ]; then
    column -t "$STATS_TSV" 2>/dev/null | \
        awk 'NR==1 || /N50/' | head -50 || cat "$STATS_TSV"
fi

echo ""
echo "Результаты:"
echo "  seqkit stats: $OUTDIR/seqkit_stats/all_assemblies_stats.tsv"
echo "  QUAST:        $OUTDIR/quast/"
echo "  Merqury:      $OUTDIR/merqury/"
echo ""
echo "Ожидаемый рейтинг N50 (Daughter):"
echo "  1. Combined (HiFi+ONT+trio): ~100-150 Mb (хромосомный уровень)"
echo "  2. PacBio HiFi-only:         ~50-100 Mb"
echo "  3. ONT-only (17.5x):         ~1-5 Mb (субоптимальное покрытие)"
echo "  4. Short-reads only:         ~1-10 kb (длина чтений ограничивает)"
echo ""
echo "Готово: $(date)"
