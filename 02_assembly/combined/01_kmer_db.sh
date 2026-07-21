#!/bin/bash
# Step 1: Build parental Meryl k-mer databases for trio-mode assembly
# Paper method: parental k-mers used by Verkko and Hifiasm to assign reads to
#               maternal/paternal haplotypes (trio binning)
# Parental sources: Father + Mother Illumina WGS paired-end reads
# k-mer size: k=21 (standard for human genome; k=31 also used for QV in Merqury)

set -euo pipefail

eval "$(~/tools/miniconda3/bin/conda shell.bash hook)"
conda activate t2t_assembly

THREADS=${THREADS:-16}
MEMORY=${MEMORY:-64}   # GB
WORKDIR=~/trio_t2t/02_assembly/combined
OUTDIR=$WORKDIR/kmer_dbs
mkdir -p $OUTDIR

# Input: Illumina WGS for Father and Mother
FATHER_R1_L1=~/Illumina_Data/Father_Illumina/AN00015226/F-1P_R1.fastq.gz
FATHER_R2_L1=~/Illumina_Data/Father_Illumina/AN00015226/F-1P_R2.fastq.gz
FATHER_R1_L2=~/Illumina_Data/Father_Illumina/AN00015228/F-2P_R1.fastq.gz
FATHER_R2_L2=~/Illumina_Data/Father_Illumina/AN00015228/F-2P_R2.fastq.gz

MOTHER_R1=~/Illumina_Data/Mother_Illumina/Mother_Illumina_R1.fastq.gz
MOTHER_R2=~/Illumina_Data/Mother_Illumina/Mother_Illumina_R2.fastq.gz

# Also use daughter Illumina for hybrid Merqury QV k-mers (k=21)
DAUGHTER_R1_L1=~/Illumina_Data/Daughter_Illumina/AN00014167/D-1P_R1.fastq.gz
DAUGHTER_R2_L1=~/Illumina_Data/Daughter_Illumina/AN00014167/D-1P_R2.fastq.gz
DAUGHTER_R1_L2=~/Illumina_Data/Daughter_Illumina/AN00014168/D-2P_R1.fastq.gz
DAUGHTER_R2_L2=~/Illumina_Data/Daughter_Illumina/AN00014168/D-2P_R2.fastq.gz

echo "=== Building Parental K-mer Databases ==="
echo "Started: $(date)"

# -------------------------------------------------------
# 1. Father k-mer database (k=21)
# -------------------------------------------------------
echo ""
echo "[1/4] Father k-mers (k=21)..."
if [ ! -d "$OUTDIR/father_k21.meryl" ]; then
    meryl count k=21 threads=$THREADS memory=$MEMORY \
        $FATHER_R1_L1 $FATHER_R2_L1 \
        $FATHER_R1_L2 $FATHER_R2_L2 \
        output $OUTDIR/father_k21.meryl
    echo "  Father k-mer DB done."
else
    echo "  Father k-mer DB already exists, skipping."
fi

# -------------------------------------------------------
# 2. Mother k-mer database (k=21)
# -------------------------------------------------------
echo ""
echo "[2/4] Mother k-mers (k=21)..."
if [ ! -d "$OUTDIR/mother_k21.meryl" ]; then
    meryl count k=21 threads=$THREADS memory=$MEMORY \
        $MOTHER_R1 $MOTHER_R2 \
        output $OUTDIR/mother_k21.meryl
    echo "  Mother k-mer DB done."
else
    echo "  Mother k-mer DB already exists, skipping."
fi

# -------------------------------------------------------
# 3. Daughter k-mer database (k=21) — for Merqury QV
# -------------------------------------------------------
echo ""
echo "[3/4] Daughter k-mers (k=21, for Merqury QV)..."
if [ ! -d "$OUTDIR/daughter_k21.meryl" ]; then
    meryl count k=21 threads=$THREADS memory=$MEMORY \
        $DAUGHTER_R1_L1 $DAUGHTER_R2_L1 \
        $DAUGHTER_R1_L2 $DAUGHTER_R2_L2 \
        output $OUTDIR/daughter_k21.meryl
    echo "  Daughter k-mer DB done."
else
    echo "  Daughter k-mer DB already exists, skipping."
fi

# -------------------------------------------------------
# 4. Haplotype-specific k-mers for Verkko/Hifiasm trio mode
#    paternal-specific: in Father but NOT in Mother (≥1 copy)
#    maternal-specific: in Mother but NOT in Father (≥1 copy)
# -------------------------------------------------------
echo ""
echo "[4/4] Computing haplotype-specific k-mers..."

# Paternal-specific: present in Father, absent in Mother
if [ ! -d "$OUTDIR/pat_specific_k21.meryl" ]; then
    meryl difference \
        $OUTDIR/father_k21.meryl \
        $OUTDIR/mother_k21.meryl \
        output $OUTDIR/pat_specific_k21.meryl
    echo "  Paternal-specific k-mers done."
fi

# Maternal-specific: present in Mother, absent in Father
if [ ! -d "$OUTDIR/mat_specific_k21.meryl" ]; then
    meryl difference \
        $OUTDIR/mother_k21.meryl \
        $OUTDIR/father_k21.meryl \
        output $OUTDIR/mat_specific_k21.meryl
    echo "  Maternal-specific k-mers done."
fi

# Generate histograms for GenomeScope analysis
meryl histogram $OUTDIR/father_k21.meryl  > $OUTDIR/father_k21_hist.txt
meryl histogram $OUTDIR/mother_k21.meryl  > $OUTDIR/mother_k21_hist.txt
meryl histogram $OUTDIR/daughter_k21.meryl > $OUTDIR/daughter_k21_hist.txt

echo ""
echo "=== K-mer Database Summary ==="
echo "Output directory: $OUTDIR"
echo "  father_k21.meryl       - paternal k-mer counts"
echo "  mother_k21.meryl       - maternal k-mer counts"
echo "  daughter_k21.meryl     - proband k-mer counts (for Merqury QV)"
echo "  pat_specific_k21.meryl - paternal-specific k-mers (for trio assembly)"
echo "  mat_specific_k21.meryl - maternal-specific k-mers (for trio assembly)"
echo ""
echo "Histograms saved to *_k21_hist.txt"
echo "Upload to GenomeScope2: http://genomescope.org/genomescope2/"
echo ""
echo "Finished: $(date)"
