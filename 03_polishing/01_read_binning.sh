#!/bin/bash
# Step 7: Read binning — assign long reads to maternal/paternal haplotypes
# Paper method: "haplotype-specific binned long reads (HiFi, duplex and ultra-long)
#   reads were mapped to their respective haplotypes using winnowmap2 (v2.03)"
#
# Binning uses parental k-mer databases to classify each read as maternal,
# paternal, or ambiguous before alignment, so only haplotype-specific reads
# are used for polishing each assembly.
#
# Tools: meryl (k-mer lookup), winnowmap2 v2.03 (repeat-aware aligner)

set -euo pipefail

eval "$(~/tools/miniconda3/bin/conda shell.bash hook)"
conda activate t2t_polish

THREADS=${THREADS:-32}
WORKDIR=~/trio_t2t
ASMDIR=$WORKDIR/02_assembly/combined
POLDIR=$WORKDIR/03_polishing
OUTDIR=$POLDIR/read_bins
KMERDIR=$ASMDIR/kmer_dbs
mkdir -p $OUTDIR/{pat,mat}/{hifi,ont,bgi}

# Assembly inputs (post telomere patching)
PAT_ASM=$ASMDIR/telomere_patching/pat/pat_telomere_patched.fa
MAT_ASM=$ASMDIR/telomere_patching/mat/mat_telomere_patched.fa

# Reads
HIFI_FQ=~/PacBio_Data/Daughter_PB_extracted/Daughter_PB_HiFi.fastq.gz
ONT_FQ=~/Nanopore_Data/Daughter_ONT_nanopore.fastq.gz

# BGI short reads (samtools fastq from BAM)
BGI_BAM=~/BGI_Data/Daughter_BGI/Daughter_BGI.bam

echo "=== Haplotype Read Binning ==="
echo "Started: $(date)"

# -------------------------------------------------------
# 1. Bin HiFi reads by haplotype using k-mer classification
#    Reads with predominantly paternal k-mers → paternal bin
#    Reads with predominantly maternal k-mers → maternal bin
# -------------------------------------------------------
echo "[1/4] Binning HiFi reads by haplotype k-mers..."

if [ ! -f "$OUTDIR/pat/hifi/hifi_pat.fastq.gz" ]; then
    # Use meryl to count k-mers per read and classify
    python3 - <<'PYEOF' "$HIFI_FQ" "$KMERDIR/pat_specific_k21.meryl" \
                         "$KMERDIR/mat_specific_k21.meryl" \
                         "$OUTDIR/pat/hifi/hifi_pat.fastq.gz" \
                         "$OUTDIR/mat/hifi/hifi_mat.fastq.gz"
import sys, gzip, subprocess, os

hifi_fq, pat_db, mat_db, pat_out, mat_out = sys.argv[1:]

# Extract k-mer sets from meryl DBs
def get_kmers_from_meryl(db):
    result = subprocess.run(['meryl', 'print', db], capture_output=True, text=True)
    return set(line.split()[0] for line in result.stdout.strip().split('\n') if line)

print("  Loading paternal k-mers...")
pat_kmers = get_kmers_from_meryl(pat_db)
print(f"  Paternal k-mers: {len(pat_kmers):,}")
print("  Loading maternal k-mers...")
mat_kmers = get_kmers_from_meryl(mat_db)
print(f"  Maternal k-mers: {len(mat_kmers):,}")

def revcomp(seq):
    comp = str.maketrans('ACGTacgtN', 'TGCAtgcaN')
    return seq.translate(comp)[::-1]

def count_kmers(seq, kmer_set, k=21):
    count = 0
    for i in range(len(seq) - k + 1):
        kmer = seq[i:i+k].upper()
        rc = revcomp(kmer)
        if kmer in kmer_set or rc in kmer_set:
            count += 1
    return count

os.makedirs(os.path.dirname(pat_out), exist_ok=True)
os.makedirs(os.path.dirname(mat_out), exist_ok=True)

pat_count = mat_count = ambig = 0
opener = gzip.open if hifi_fq.endswith('.gz') else open

with gzip.open(pat_out, 'wt') as pfh, gzip.open(mat_out, 'wt') as mfh:
    with opener(hifi_fq, 'rt') as fh:
        while True:
            header = fh.readline()
            if not header: break
            seq = fh.readline().strip()
            plus = fh.readline()
            qual = fh.readline()

            n_pat = count_kmers(seq, pat_kmers)
            n_mat = count_kmers(seq, mat_kmers)
            total = n_pat + n_mat
            if total == 0:
                # ambiguous: write to both
                pfh.write(f"{header}{seq}\n{plus}{qual}")
                mfh.write(f"{header}{seq}\n{plus}{qual}")
                ambig += 1
            elif n_pat / total > 0.65:
                pfh.write(f"{header}{seq}\n{plus}{qual}")
                pat_count += 1
            elif n_mat / total > 0.65:
                mfh.write(f"{header}{seq}\n{plus}{qual}")
                mat_count += 1
            else:
                # Weakly assigned: write to both
                pfh.write(f"{header}{seq}\n{plus}{qual}")
                mfh.write(f"{header}{seq}\n{plus}{qual}")
                ambig += 1

print(f"  Paternal reads: {pat_count:,}")
print(f"  Maternal reads: {mat_count:,}")
print(f"  Ambiguous reads (both): {ambig:,}")
PYEOF
fi

# -------------------------------------------------------
# 2. Align binned HiFi reads to respective haplotypes (winnowmap2)
# -------------------------------------------------------
echo ""
echo "[2/4] Aligning binned HiFi reads with winnowmap2..."

for HAP in pat mat; do
    ASM_FA=""
    [ "$HAP" = "pat" ] && ASM_FA=$PAT_ASM || ASM_FA=$MAT_ASM
    BINNED_READS=$OUTDIR/$HAP/hifi/hifi_${HAP}.fastq.gz
    OUT_BAM=$OUTDIR/$HAP/hifi/hifi_${HAP}.bam

    if [ -f "$ASM_FA" ] && [ -f "$BINNED_READS" ] && [ ! -f "$OUT_BAM" ]; then
        # Build meryl repetitive k-mer DB for winnowmap (required for repeat-aware mapping)
        MERYL_DB=$OUTDIR/$HAP/hifi/${HAP}_k15.meryl
        if [ ! -d "$MERYL_DB" ]; then
            meryl count k=15 threads=$THREADS memory=16 "$ASM_FA" output "$MERYL_DB"
        fi
        REPEAT_KMERS=$OUTDIR/$HAP/hifi/${HAP}_repetitive_k15.txt
        if [ ! -f "$REPEAT_KMERS" ]; then
            meryl print greater-than distinct=0.9998 "$MERYL_DB" > "$REPEAT_KMERS"
        fi

        # Align with winnowmap2 (HiFi mode)
        winnowmap \
            -W "$REPEAT_KMERS" \
            -ax map-pb \
            -t $THREADS \
            --cs \
            "$ASM_FA" "$BINNED_READS" \
        | samtools sort -@ 8 -o "$OUT_BAM"
        samtools index "$OUT_BAM"
        echo "  $HAP HiFi aligned."
    fi
done

# -------------------------------------------------------
# 3. Align ONT reads to respective haplotypes
# -------------------------------------------------------
echo ""
echo "[3/4] Aligning ONT reads with winnowmap2..."

for HAP in pat mat; do
    ASM_FA=""
    [ "$HAP" = "pat" ] && ASM_FA=$PAT_ASM || ASM_FA=$MAT_ASM
    OUT_BAM=$OUTDIR/$HAP/ont/ont_${HAP}.bam

    if [ -f "$ASM_FA" ] && [ ! -f "$OUT_BAM" ]; then
        MERYL_DB=$OUTDIR/$HAP/ont/${HAP}_k15.meryl
        if [ ! -d "$MERYL_DB" ]; then
            meryl count k=15 threads=$THREADS memory=16 "$ASM_FA" output "$MERYL_DB"
        fi
        REPEAT_KMERS=$OUTDIR/$HAP/ont/${HAP}_repetitive_k15.txt
        if [ ! -f "$REPEAT_KMERS" ]; then
            meryl print greater-than distinct=0.9998 "$MERYL_DB" > "$REPEAT_KMERS"
        fi

        # Align with winnowmap2 (ONT mode)
        winnowmap \
            -W "$REPEAT_KMERS" \
            -ax map-ont \
            -t $THREADS \
            --cs \
            "$ASM_FA" "$ONT_FQ" \
        | samtools sort -@ 8 -o "$OUT_BAM"
        samtools index "$OUT_BAM"
        echo "  $HAP ONT aligned."
    fi
done

# -------------------------------------------------------
# 4. Align BGI/short reads with BWA-MEM (paper: BWA MEM v0.7.17-r1188)
# -------------------------------------------------------
echo ""
echo "[4/4] Aligning BGI short reads with BWA-MEM..."

# Extract FASTQ from BGI BAM
BGI_R1=$OUTDIR/bgi_R1.fastq.gz
BGI_R2=$OUTDIR/bgi_R2.fastq.gz
if [ ! -f "$BGI_R1" ]; then
    samtools fastq -@ $THREADS -1 "$BGI_R1" -2 "$BGI_R2" -0 /dev/null -s /dev/null "$BGI_BAM"
fi

for HAP in pat mat; do
    ASM_FA=""
    [ "$HAP" = "pat" ] && ASM_FA=$PAT_ASM || ASM_FA=$MAT_ASM
    OUT_BAM=$OUTDIR/$HAP/bgi/bgi_${HAP}.bam

    if [ -f "$ASM_FA" ] && [ ! -f "$OUT_BAM" ]; then
        # Index assembly for BWA
        if [ ! -f "$ASM_FA.bwt" ]; then
            bwa-mem2 index "$ASM_FA"
        fi

        # Align BGI short reads
        bwa-mem2 mem -t $THREADS "$ASM_FA" "$BGI_R1" "$BGI_R2" \
        | samtools sort -@ 8 -o "$OUT_BAM"
        samtools index "$OUT_BAM"
        echo "  $HAP BGI aligned."
    fi
done

# -------------------------------------------------------
# Merge HiFi + BGI BAMs for polishing (per haplotype)
# -------------------------------------------------------
echo ""
echo "Merging HiFi and BGI BAMs for polishing..."
for HAP in pat mat; do
    HIFI_BAM=$OUTDIR/$HAP/hifi/hifi_${HAP}.bam
    BGI_BAM_HAP=$OUTDIR/$HAP/bgi/bgi_${HAP}.bam
    MERGED_BAM=$OUTDIR/$HAP/${HAP}_merged_for_polish.bam

    if [ -f "$HIFI_BAM" ] && [ -f "$BGI_BAM_HAP" ] && [ ! -f "$MERGED_BAM" ]; then
        samtools merge -@ $THREADS "$MERGED_BAM" "$HIFI_BAM" "$BGI_BAM_HAP"
        samtools sort -@ 8 -o "${MERGED_BAM%.bam}.sorted.bam" "$MERGED_BAM"
        samtools index "${MERGED_BAM%.bam}.sorted.bam"
        echo "  Merged BAM: $HAP"
    fi
done

echo ""
echo "=== Read Binning Complete ==="
echo "Outputs in: $OUTDIR/{pat,mat}/"
echo ""
echo "Next step: 02_polishing.sh"
echo "Finished: $(date)"
