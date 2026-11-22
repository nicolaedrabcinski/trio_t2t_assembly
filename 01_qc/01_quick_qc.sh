#!/bin/bash
set -euo pipefail

# Activate conda environment
eval "$(~/tools/miniconda3/bin/conda shell.bash hook)"
conda activate t2t_qc

WORKDIR=~/trio_t2t/01_qc
OUTDIR=$WORKDIR/reports
SAMTOOLS=/usr/bin/samtools
mkdir -p $OUTDIR/{pacbio,nanopore,illumina,bgi,kmer}

if [[ ! -x "$SAMTOOLS" ]]; then
    echo "ERROR: samtools executable not found: $SAMTOOLS" >&2
    exit 1
fi

echo "=== Trio T2T - Quick QC ==="
echo "Started: $(date)"

# ============================================
# 1. Extract PacBio Data
# ============================================
echo ""
echo "[1/4] Processing PacBio data..."
cd ~/PacBio_Data

if [[ ! -d Daughter_PB_extracted ]]; then
    echo "Extracting Daughter PacBio tar..."
    mkdir -p Daughter_PB_extracted
    tar -xf Daughter_PB_cell1.tar -C Daughter_PB_extracted/ 2>/dev/null || \
        echo "Warning: tar extraction may have warnings"
fi

# Find HiFi file
DAUGHTER_PB=$(find Daughter_PB_extracted/ -type f \( -name "*.bam" -o -name "*.fastq.gz" -o -name "*.fq.gz" \) 2>/dev/null | head -1)

if [[ -z "$DAUGHTER_PB" ]]; then
    echo "ERROR: No PacBio file found for Daughter"
    exit 1
fi

echo "Found: $DAUGHTER_PB"

# Convert BAM to FASTQ if needed
if [[ $DAUGHTER_PB == *.bam ]]; then
    echo "Converting BAM to FASTQ..."
    samtools fastq -@ 8 "$DAUGHTER_PB" 2>/dev/null | gzip > $OUTDIR/pacbio/daughter_hifi.fastq.gz
    HiFi_FQ=$OUTDIR/pacbio/daughter_hifi.fastq.gz
else
    HiFi_FQ="$DAUGHTER_PB"
fi

# PacBio stats
echo "Calculating PacBio statistics..."
seqkit stats -a "$HiFi_FQ" > $OUTDIR/pacbio/stats.txt

# Coverage calculation
BASES=$(seqkit stats "$HiFi_FQ" 2>/dev/null | tail -1 | awk '{gsub(/,/,"",$5); print $5}')
COV=$(awk "BEGIN {printf \"%.1f\", $BASES/3000000000}")
echo "Coverage: ${COV}x (${BASES} bp)" | tee $OUTDIR/pacbio/coverage.txt

# Read length N50
N50=$(seqkit stats -a -T "$HiFi_FQ" 2>/dev/null | awk -F '\t' 'NR==1 {for (i=1; i<=NF; i++) if ($i=="N50") col=i} NR==2 {gsub(/,/,"",$col); print $col}')
echo "N50: ${N50} bp" | tee $OUTDIR/pacbio/n50.txt

# ============================================
# 2. Nanopore QC
# ============================================
echo ""
echo "[2/4] Processing Nanopore data..."

for sample in Daughter Father Mother; do
    ONT=~/Nanopore_Data/${sample}_ONT_nanopore.fastq.gz
    
    if [[ -f "$ONT" ]]; then
        echo "  Processing ${sample} ONT..."
        
        # Basic stats
        seqkit stats -a "$ONT" > $OUTDIR/nanopore/${sample}_stats.txt
        
        # Quick NanoPlot (no plots, just stats)
        NanoPlot --fastq "$ONT" \
                 --outdir $OUTDIR/nanopore/${sample}_nanoplot \
                 --threads 4 \
                 --N50 \
                 --no_static 2>/dev/null || echo "    NanoPlot warning (non-critical)"
        
        # Ultra-long reads count (>100kb)
        ULTRALONG=$(zcat "$ONT" | seqkit seq -m 100000 2>/dev/null | seqkit stats 2>/dev/null | tail -1 | awk '{gsub(/,/,"",$4); print $4}')
        echo "    Ultra-long (>100kb): ${ULTRALONG} reads" | tee $OUTDIR/nanopore/${sample}_ultralong.txt
        
        # Coverage
        BASES=$(seqkit stats "$ONT" 2>/dev/null | tail -1 | awk '{gsub(/,/,"",$5); print $5}')
        COV=$(awk "BEGIN {printf \"%.1f\", $BASES/3000000000}")
        echo "    Coverage: ${COV}x" | tee $OUTDIR/nanopore/${sample}_coverage.txt
    fi
done

# ============================================
# 3. Illumina QC
# ============================================
echo ""
echo "[3/5] Processing Illumina data..."

mapfile -t ILLUMINA_READS < <(find "$HOME/Illumina_Data" -type f \( -name "*.fastq.gz" -o -name "*.fq.gz" \) | sort)
if ((${#ILLUMINA_READS[@]})); then
    fastqc --threads "${QC_THREADS:-20}" --outdir "$OUTDIR/illumina" "${ILLUMINA_READS[@]}"
else
    echo "WARNING: No Illumina FASTQ files found"
fi

# ============================================
# 4. BGI Short Reads
# ============================================
echo ""
echo "[4/5] Processing BGI data..."

for sample in Daughter Father Mother; do
    BAM=$(find ~/BGI_Data/${sample}_BGI -name "*.bam" 2>/dev/null | head -1)
    
    if [[ -f "$BAM" ]]; then
        echo "  Processing ${sample} BGI..."
        "$SAMTOOLS" stats "$BAM" > "$OUTDIR/bgi/${sample}_stats.txt"
        "$SAMTOOLS" flagstat "$BAM" > "$OUTDIR/bgi/${sample}_flagstat.txt"

        MAPPED_BASES=$(awk -F '\t' '$1 == "SN" && $2 == "bases mapped (cigar):" {print $3; exit}' "$OUTDIR/bgi/${sample}_stats.txt")
        COV=$(awk -v bases="$MAPPED_BASES" 'BEGIN {printf "%.1f", bases / 3000000000}')
        echo "    Coverage: ${COV}x" | tee "$OUTDIR/bgi/${sample}_coverage.txt"
    fi
done

# ============================================
# 5. K-mer Analysis
# ============================================
echo ""
echo "[5/5] K-mer analysis (this may take time)..."

if [[ -f "$HiFi_FQ" ]]; then
    echo "Counting k-mers (k=21)..."
    meryl count k=21 threads=8 memory=16 \
          "$HiFi_FQ" output $OUTDIR/kmer/daughter_k21.meryl 2>/dev/null
    
    meryl histogram $OUTDIR/kmer/daughter_k21.meryl > \
          $OUTDIR/kmer/daughter_k21_hist.txt 2>/dev/null
    
    echo "K-mer histogram saved: $OUTDIR/kmer/daughter_k21_hist.txt"
fi

# ============================================
# Summary Report
# ============================================
echo ""
echo "Generating summary..."

cat > $OUTDIR/SUMMARY.txt <<EOF
================================================================================
                    TRIO T2T ASSEMBLY - QC SUMMARY
================================================================================
Generated: $(date)

1. PACBIO HiFi (Daughter)
--------------------------------------------------------------------------------
$(cat $OUTDIR/pacbio/stats.txt 2>/dev/null)

Coverage: $(cat $OUTDIR/pacbio/coverage.txt 2>/dev/null)
Read N50: $(cat $OUTDIR/pacbio/n50.txt 2>/dev/null)


2. NANOPORE DATA
--------------------------------------------------------------------------------
EOF

for sample in Daughter Father Mother; do
    if [[ -f $OUTDIR/nanopore/${sample}_coverage.txt ]]; then
        cat >> $OUTDIR/SUMMARY.txt <<EOF
${sample}:
  Coverage: $(cat $OUTDIR/nanopore/${sample}_coverage.txt 2>/dev/null | awk '{print $2}')
  Ultra-long reads (>100kb): $(cat $OUTDIR/nanopore/${sample}_ultralong.txt 2>/dev/null | awk '{print $3}')

EOF
    fi
done

cat >> $OUTDIR/SUMMARY.txt <<EOF

3. BGI SHORT READS
--------------------------------------------------------------------------------
EOF

for sample in Daughter Father Mother; do
    if [[ -f $OUTDIR/bgi/${sample}_coverage.txt ]]; then
        echo "${sample}: $(cat $OUTDIR/bgi/${sample}_coverage.txt 2>/dev/null)" >> $OUTDIR/SUMMARY.txt
    fi
done

cat >> $OUTDIR/SUMMARY.txt <<EOF


4. DATA SUFFICIENCY FOR T2T ASSEMBLY
================================================================================
Minimum Requirements:
  - PacBio HiFi:        ≥80x   [Current: $(cat $OUTDIR/pacbio/coverage.txt 2>/dev/null | awk '{print $2}')]
  - ONT total:          ≥60x   [Current: $(cat $OUTDIR/nanopore/Daughter_coverage.txt 2>/dev/null | awk '{print $2}' || echo "N/A")]
  - ONT ultra-long:     ≥20x (>100kb reads)
  - Parental data:      ≥30x each (for trio phasing)

5. NEXT STEPS
================================================================================
[✓] Upload k-mer histogram to GenomeScope for genome size/heterozygosity:
    http://qb.cshl.edu/genomescope/
    File: $OUTDIR/kmer/daughter_k21_hist.txt

[✓] Review detailed reports:
    PacBio:   $OUTDIR/pacbio/
    Nanopore: $OUTDIR/nanopore/
    K-mers:   $OUTDIR/kmer/

[✓] If coverage is sufficient → Proceed to Phase 2 (Assembly)
    If insufficient → Request additional sequencing

================================================================================
EOF

echo ""
echo "=== QC COMPLETE ==="
echo ""
cat $OUTDIR/SUMMARY.txt
echo ""
echo "Full summary saved to: $OUTDIR/SUMMARY.txt"
echo "Finished: $(date)"
