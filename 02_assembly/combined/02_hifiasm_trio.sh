#!/bin/bash
# Step 2a: Hifiasm trio assembly (v0.19.6-r595)
# Paper method: initial assembly using Hifiasm in trio mode
#   - Input: Daughter PacBio HiFi + Daughter ONT ultra-long (uncorrected)
#   - Trio binning: paternal/maternal k-mers from parental Illumina reads
#   - Output: hap1 (paternal) and hap2 (maternal) haplotype assemblies
#
# Hifiasm trio mode uses Hi-C-free haplotype phasing based on parental k-mers.
# Ref: Cheng et al. Nat Methods 2021; Cheng et al. Nat Methods 2024

set -euo pipefail

eval "$(~/tools/miniconda3/bin/conda shell.bash hook)"
conda activate t2t_assembly

THREADS=${THREADS:-32}
WORKDIR=~/trio_t2t/02_assembly/combined
OUTDIR=$WORKDIR/hifiasm_trio
KMERDIR=$WORKDIR/kmer_dbs
mkdir -p $OUTDIR

# Inputs
HIFI_FQ=~/PacBio_Data/Daughter_PB_extracted/Daughter_PB_HiFi.fastq.gz
ONT_FQ=~/Nanopore_Data/Daughter_ONT_nanopore.fastq.gz
PAT_KMERS=$KMERDIR/pat_specific_k21.meryl
MAT_KMERS=$KMERDIR/mat_specific_k21.meryl

# Also use parental ONT reads to improve haplotype binning
FATHER_ONT=~/Nanopore_Data/Father_ONT_nanopore.fastq.gz
MOTHER_ONT=~/Nanopore_Data/Mother_ONT_nanopore.fastq.gz

echo "=== Hifiasm Trio Assembly ==="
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
# Run Hifiasm in trio mode
# --ul: ultra-long ONT reads for T2T bridging of repetitive regions
# -1/-2: paternal/maternal k-mer databases for trio binning
# -t: threads
# --primary: output primary contigs alongside haplotype contigs
# -------------------------------------------------------
echo "[1/2] Running Hifiasm trio assembly..."
cd $OUTDIR

if [ ! -f "trio.hap1.p_ctg.gfa" ] && [ ! -f "trio.hap1.p_ctg.gfa.gz" ]; then
    hifiasm \
        -o trio \
        -t $THREADS \
        --ul $ONT_FQ \
        -1 $PAT_KMERS \
        -2 $MAT_KMERS \
        $HIFI_FQ \
        2>&1 | tee $OUTDIR/hifiasm.log
    echo "  Hifiasm assembly complete."
else
    echo "  Hifiasm output already exists, skipping."
fi

# -------------------------------------------------------
# Convert GFA to FASTA
# Hap1 = paternal, Hap2 = maternal (based on k-mer assignment)
# -------------------------------------------------------
echo ""
echo "[2/2] Converting GFA to FASTA..."

for HAP in hap1 hap2; do
    GFA="$OUTDIR/trio.${HAP}.p_ctg.gfa"
    FASTA="$OUTDIR/hifiasm_${HAP}.fa"

    if [ -f "$GFA" ] && [ ! -f "$FASTA" ]; then
        awk '/^S/{print ">"$2"\n"$3}' "$GFA" > "$FASTA"
        samtools faidx "$FASTA"
        echo "  Created: $FASTA"
    fi
done

# -------------------------------------------------------
# Assembly statistics
# -------------------------------------------------------
echo ""
echo "=== Hifiasm Assembly Statistics ==="
for HAP in hap1 hap2; do
    FASTA="$OUTDIR/hifiasm_${HAP}.fa"
    if [ -f "$FASTA" ]; then
        echo "--- ${HAP} ---"
        seqkit stats -a "$FASTA" 2>/dev/null
    fi
done

echo ""
echo "Output files in: $OUTDIR"
echo "  hifiasm_hap1.fa  - paternal haplotype contigs"
echo "  hifiasm_hap2.fa  - maternal haplotype contigs"
echo ""
echo "Finished: $(date)"
