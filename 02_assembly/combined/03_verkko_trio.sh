#!/bin/bash
# Step 2b: Verkko trio assembly (v1.4.1)
# Paper method: initial assembly using Verkko in trio mode
#   - Input: Daughter PacBio HiFi + Daughter ONT ultra-long (uncorrected)
#   - Trio binning: paternal/maternal Meryl k-mer databases
#   - Output: haplotype 1 (paternal) and haplotype 2 (maternal)
#
# Verkko uses a graph-based approach with T2T-oriented design.
# Ref: Rautiainen et al. Nature Biotechnology 2023

set -euo pipefail

eval "$(~/tools/miniconda3/bin/conda shell.bash hook)"
conda activate t2t_assembly

THREADS=${THREADS:-32}
WORKDIR=~/trio_t2t/02_assembly/combined
OUTDIR=$WORKDIR/verkko_trio
KMERDIR=$WORKDIR/kmer_dbs
mkdir -p $OUTDIR

# Inputs
HIFI_FQ=~/PacBio_Data/Daughter_PB_extracted/Daughter_PB_HiFi.fastq.gz
ONT_FQ=~/Nanopore_Data/Daughter_ONT_nanopore.fastq.gz
PAT_KMERS=$KMERDIR/pat_specific_k21.meryl
MAT_KMERS=$KMERDIR/mat_specific_k21.meryl

echo "=== Verkko Trio Assembly ==="
echo "Started: $(date)"
echo "HiFi reads: $HIFI_FQ"
echo "ONT reads:  $ONT_FQ"
echo "Threads:    $THREADS"
echo ""

# Verify k-mer databases exist
if [ ! -d "$PAT_KMERS" ] || [ ! -d "$MAT_KMERS" ]; then
    echo "ERROR: Parental k-mer databases not found."
    echo "Run 01_kmer_db.sh first."
    exit 1
fi

# -------------------------------------------------------
# Run Verkko in trio mode
# --hifi: PacBio HiFi reads
# --nano: ONT ultra-long reads
# --trio-1/--trio-2: paternal/maternal k-mer databases
# --threads: parallelism
# -------------------------------------------------------
echo "[1/2] Running Verkko trio assembly..."

if [ ! -d "$OUTDIR/assembly" ] || [ ! -f "$OUTDIR/assembly/assembly.haplotype1.fasta" ]; then
    verkko \
        -d $OUTDIR/assembly \
        --hifi $HIFI_FQ \
        --nano $ONT_FQ \
        --trio-1 $PAT_KMERS \
        --trio-2 $MAT_KMERS \
        --threads $THREADS \
        2>&1 | tee $OUTDIR/verkko.log
    echo "  Verkko assembly complete."
else
    echo "  Verkko output already exists, skipping."
fi

# -------------------------------------------------------
# Copy and index output haplotype FASTAs
# haplotype1 = paternal (matched to --trio-1)
# haplotype2 = maternal (matched to --trio-2)
# -------------------------------------------------------
echo ""
echo "[2/2] Processing Verkko output..."

HAP1=$OUTDIR/assembly/assembly.haplotype1.fasta
HAP2=$OUTDIR/assembly/assembly.haplotype2.fasta

for FASTA in $HAP1 $HAP2; do
    if [ -f "$FASTA" ]; then
        samtools faidx "$FASTA"
        echo "  Indexed: $FASTA"
    fi
done

# -------------------------------------------------------
# Assembly statistics
# -------------------------------------------------------
echo ""
echo "=== Verkko Assembly Statistics ==="
for FASTA in $HAP1 $HAP2; do
    if [ -f "$FASTA" ]; then
        echo "--- $(basename $FASTA) ---"
        seqkit stats -a "$FASTA" 2>/dev/null
    fi
done

echo ""
echo "Output files in: $OUTDIR/assembly/"
echo "  assembly.haplotype1.fasta  - paternal haplotype contigs"
echo "  assembly.haplotype2.fasta  - maternal haplotype contigs"
echo ""
echo "Finished: $(date)"
