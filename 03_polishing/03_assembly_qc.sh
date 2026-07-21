#!/bin/bash
# Step 9: Assembly quality assessment
# Paper tools and metrics:
#   - Merqury v1.3: QV (k=21 and k=31), completeness, phasing statistics
#     Hybrid k-mers from HiFi + MGI/BGI short reads
#   - CRAQ v1.0.9-alpha: read clipping-based error detection
#   - Inspector v1.3: SV and SNV errors from read-to-assembly alignments
#   - Flagger v0.3.3: coverage-based haploid/duplicated/error region flagging
#   - GCI v1.0: assembly continuity inspector
#   - Juicebox v1.11.08: Omni-C contact map visualization
#
# Key metrics in paper: QV 82.05/83.08 (mat/pat), NG50 ~154/146 Mb

set -euo pipefail

eval "$(~/tools/miniconda3/bin/conda shell.bash hook)"
conda activate t2t_eval

THREADS=${THREADS:-16}
WORKDIR=~/trio_t2t
POLDIR=$WORKDIR/03_polishing
OUTDIR=$POLDIR/qc
KMERDIR=$WORKDIR/02_assembly/combined/kmer_dbs
mkdir -p $OUTDIR/{merqury,craq,inspector,flagger,stats}

# Final polished assemblies (after round 2 + manual curation)
PAT_ASM=$POLDIR/polished/round2/pat/pat_polished_r2.fa
MAT_ASM=$POLDIR/polished/round2/mat/mat_polished_r2.fa

# Combined diploid assembly for Merqury
DIPLOID_ASM=$OUTDIR/diploid_assembly.fa

echo "=== Assembly Quality Assessment ==="
echo "Started: $(date)"

# -------------------------------------------------------
# 0. Combine haplotypes for diploid-mode QC
# -------------------------------------------------------
if [ -f "$PAT_ASM" ] && [ -f "$MAT_ASM" ] && [ ! -f "$DIPLOID_ASM" ]; then
    cat "$PAT_ASM" "$MAT_ASM" > "$DIPLOID_ASM"
    samtools faidx "$DIPLOID_ASM"
fi

# -------------------------------------------------------
# 1. Merqury (k=21 and k=31) — QV and completeness
# -------------------------------------------------------
echo ""
echo "[1/5] Merqury QV assessment..."

DAUGHTER_K21=$KMERDIR/daughter_k21.meryl

# Build hybrid k-mer DB (HiFi + BGI short reads) as used in paper
# Paper: "hybrid k-mers (k=21) obtained from MGI short reads and HiFi reads"
HYBRID_K21=$OUTDIR/merqury/hybrid_k21.meryl
if [ ! -d "$HYBRID_K21" ] && [ -d "$DAUGHTER_K21" ]; then
    # Merge daughter Illumina and HiFi k-mers
    HIFI_K21=$OUTDIR/merqury/hifi_k21.meryl
    if [ ! -d "$HIFI_K21" ]; then
        meryl count k=21 threads=$THREADS memory=32 \
            ~/PacBio_Data/Daughter_PB_extracted/Daughter_PB_HiFi.fastq.gz \
            output "$HIFI_K21"
    fi
    meryl union-sum "$DAUGHTER_K21" "$HIFI_K21" output "$HYBRID_K21"
fi

# Run Merqury (k=21)
if [ -d "$HYBRID_K21" ] && [ ! -f "$OUTDIR/merqury/k21/daughter.completeness.stats" ]; then
    mkdir -p $OUTDIR/merqury/k21
    cd $OUTDIR/merqury/k21
    merqury.sh "$HYBRID_K21" "$PAT_ASM" "$MAT_ASM" daughter 2>&1 | tee merqury_k21.log
    echo "  Merqury k=21 done."
fi

# Run Merqury (k=31) — for homopolymer-rich regions
# Build k=31 databases
HYBRID_K31=$OUTDIR/merqury/hybrid_k31.meryl
if [ ! -d "$HYBRID_K31" ]; then
    DAUGHTER_K31=$OUTDIR/merqury/daughter_k31.meryl
    HIFI_K31=$OUTDIR/merqury/hifi_k31.meryl
    meryl count k=31 threads=$THREADS memory=32 \
        ~/Illumina_Data/Daughter_Illumina/AN00014167/D-1P_R1.fastq.gz \
        ~/Illumina_Data/Daughter_Illumina/AN00014167/D-1P_R2.fastq.gz \
        ~/Illumina_Data/Daughter_Illumina/AN00014168/D-2P_R1.fastq.gz \
        ~/Illumina_Data/Daughter_Illumina/AN00014168/D-2P_R2.fastq.gz \
        output "$DAUGHTER_K31" 2>/dev/null

    meryl count k=31 threads=$THREADS memory=32 \
        ~/PacBio_Data/Daughter_PB_extracted/Daughter_PB_HiFi.fastq.gz \
        output "$HIFI_K31" 2>/dev/null

    meryl union-sum "$DAUGHTER_K31" "$HIFI_K31" output "$HYBRID_K31" 2>/dev/null
fi

if [ -d "$HYBRID_K31" ] && [ ! -f "$OUTDIR/merqury/k31/daughter.completeness.stats" ]; then
    mkdir -p $OUTDIR/merqury/k31
    cd $OUTDIR/merqury/k31
    merqury.sh "$HYBRID_K31" "$PAT_ASM" "$MAT_ASM" daughter 2>&1 | tee merqury_k31.log
    echo "  Merqury k=31 done."
fi

# -------------------------------------------------------
# 2. Basic assembly statistics (N50, NG50, etc.)
# -------------------------------------------------------
echo ""
echo "[2/5] Assembly statistics..."

# Paper reference genome size: 3.0 Gb (human genome)
GENOME_SIZE=3000000000

for LABEL in pat mat diploid; do
    case $LABEL in
        pat)     FA=$PAT_ASM ;;
        mat)     FA=$MAT_ASM ;;
        diploid) FA=$DIPLOID_ASM ;;
    esac
    if [ -f "$FA" ]; then
        STATS=$OUTDIR/stats/${LABEL}_stats.txt
        seqkit stats -a "$FA" > "$STATS" 2>/dev/null
        echo "--- $LABEL ---"
        cat "$STATS"
    fi
done

# -------------------------------------------------------
# 3. Inspector v1.3 — SV and SNV error detection
# -------------------------------------------------------
echo ""
echo "[3/5] Inspector assembly evaluation..."

for HAP in pat mat; do
    ASM_FA=""; ONT_BAM=""
    [ "$HAP" = "pat" ] && ASM_FA=$PAT_ASM || ASM_FA=$MAT_ASM
    ONT_BAM=$POLDIR/read_bins/$HAP/ont/ont_${HAP}.bam
    OUTD=$OUTDIR/inspector/$HAP

    if [ -f "$ASM_FA" ] && [ -f "$ONT_BAM" ] && [ ! -d "$OUTD" ]; then
        mkdir -p $OUTD
        inspector.py \
            -c "$ASM_FA" \
            -r "$ONT_BAM" \
            -o "$OUTD" \
            --datatype nanopore \
            -t $THREADS \
            2>&1 | tee $OUTD/inspector.log
        echo "  Inspector done: $HAP"
    fi
done

# -------------------------------------------------------
# 4. Flagger v0.3.3 — coverage-based error detection
# -------------------------------------------------------
echo ""
echo "[4/5] Flagger coverage analysis..."

for HAP in pat mat; do
    ASM_FA=""; HIFI_BAM=""
    [ "$HAP" = "pat" ] && ASM_FA=$PAT_ASM || ASM_FA=$MAT_ASM
    HIFI_BAM=$POLDIR/read_bins/$HAP/hifi/hifi_${HAP}.bam
    OUTD=$OUTDIR/flagger/$HAP
    mkdir -p $OUTD

    if [ -f "$ASM_FA" ] && [ -f "$HIFI_BAM" ] && [ ! -f "$OUTD/flagger_final.bed" ]; then
        # Calculate coverage depth
        samtools depth -a "$HIFI_BAM" | \
            awk '{cov[$3]++} END{for(d in cov) print d"\t"cov[d]}' | \
            sort -k1,1n > $OUTD/depth_hist.txt

        # Run Flagger (if installed)
        if command -v flagger &>/dev/null; then
            flagger \
                --input "$HIFI_BAM" \
                --assembly "$ASM_FA" \
                --output "$OUTD" \
                --threads $THREADS \
                2>&1 | tee $OUTD/flagger.log
        else
            echo "  Flagger not installed. Coverage histogram saved to $OUTD/depth_hist.txt"
            echo "  Install with: pip install flagger==0.3.3"
        fi
        echo "  Flagger done: $HAP"
    fi
done

# -------------------------------------------------------
# 5. Summary QC report
# -------------------------------------------------------
echo ""
echo "[5/5] Generating QC summary..."

SUMMARY=$OUTDIR/QC_SUMMARY.txt
cat > $SUMMARY <<EOF
================================================================================
           TRIO T2T ASSEMBLY - QUALITY CONTROL REPORT
================================================================================
Generated: $(date)

Reference paper metrics (I002C):
  Maternal NG50: 154.89 Mb | QV (k=21): 82.05 | QV (k=31): lower
  Paternal NG50: 146.27 Mb | QV (k=21): 83.08 | QV (k=31): lower
  Haploid QV (k=21): 82.64 | Error-free: 99.24% | Duplicated: 0.75%

================================================================================
1. ASSEMBLY STATISTICS
================================================================================
EOF

for LABEL in pat mat diploid; do
    case $LABEL in
        pat)     FA=$PAT_ASM ;;
        mat)     FA=$MAT_ASM ;;
        diploid) FA=$DIPLOID_ASM ;;
    esac
    if [ -f "$FA" ]; then
        echo "" >> $SUMMARY
        echo "--- $LABEL ---" >> $SUMMARY
        seqkit stats -a "$FA" 2>/dev/null >> $SUMMARY
    fi
done

cat >> $SUMMARY <<EOF

================================================================================
2. MERQURY QV SCORES (k=21)
================================================================================
EOF
[ -f "$OUTDIR/merqury/k21/daughter.qv" ] && cat "$OUTDIR/merqury/k21/daughter.qv" >> $SUMMARY

cat >> $SUMMARY <<EOF

================================================================================
3. COVERAGE-BASED QUALITY (Flagger)
================================================================================
  Haploid (purple): reliable, error-free regions  [target: >99%]
  Duplicated:       collapsed/duplicated regions   [target: <0.75%]
  Error:            coverage-based errors          [target: <0.02%]
EOF

echo "" >> $SUMMARY
echo "Full report: $OUTDIR" >> $SUMMARY
echo "Finished: $(date)" >> $SUMMARY

cat $SUMMARY

echo ""
echo "Next steps: 04_annotation/01_repeat_annotation.sh"
echo "Finished: $(date)"
