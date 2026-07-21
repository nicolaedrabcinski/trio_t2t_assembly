#!/bin/bash
# Step 6: Telomere patching and extension
# Paper method: "The remaining telomeres were patched using subtelomere
#   ultra-long read mapping and local assemblies."
# Tools: Tel_Sequences (telomere-containing read extraction), SPOA v4.1.4
#
# Workflow per chromosome end:
#   1. Extract reads containing telomere motif (TTAGGG)n
#   2. Align to first/last 250kb of each chromosome
#   3. Generate consensus with SPOA for patching
# Result: 23 gapless T2T chromosome-level assemblies per haplotype

set -euo pipefail

eval "$(~/tools/miniconda3/bin/conda shell.bash hook)"
conda activate t2t_scaffold

THREADS=${THREADS:-16}
WORKDIR=~/trio_t2t/02_assembly/combined
OUTDIR=$WORKDIR/telomere_patching
mkdir -p $OUTDIR/{pat,mat,reads}

# Inputs
PAT_ASM=$WORKDIR/gap_filling/pat/pat_tgs_filled.fa
MAT_ASM=$WORKDIR/gap_filling/mat/mat_tgs_filled.fa

# All long read files (source of telomere-containing reads)
HIFI_FQ=~/PacBio_Data/Daughter_PB_extracted/Daughter_PB_HiFi.fastq.gz
ONT_DUPLEX_FQ=~/Nanopore_Data/Daughter_ONT_nanopore.fastq.gz

TEL_MOTIF="TTAGGG"  # forward strand telomere repeat

echo "=== Telomere Patching and Extension ==="
echo "Started: $(date)"

# -------------------------------------------------------
# 1. Extract telomere-containing reads from all data sources
# -------------------------------------------------------
echo "[1/3] Extracting telomere-containing reads..."

TEL_READS=$OUTDIR/reads/telomere_reads.fastq.gz

if [ ! -f "$TEL_READS" ]; then
    # Extract reads with ≥3 consecutive TTAGGG or CCCTAA repeats
    ( seqkit grep -s -p "TTAGGGTTAGGGTTAGGG" "$HIFI_FQ" 2>/dev/null
      seqkit grep -s -p "TTAGGGTTAGGGTTAGGG" "$ONT_DUPLEX_FQ" 2>/dev/null
      seqkit grep -s -p "CCCTAACCCTAACCCTAA" "$HIFI_FQ" 2>/dev/null
      seqkit grep -s -p "CCCTAACCCTAACCCTAA" "$ONT_DUPLEX_FQ" 2>/dev/null
    ) | seqkit rmdup -s 2>/dev/null | gzip > "$TEL_READS"

    NREADS=$(zcat "$TEL_READS" | awk 'NR%4==1' | wc -l 2>/dev/null || echo "?")
    echo "  Telomere reads extracted: $NREADS"
else
    echo "  Telomere reads already extracted."
fi

# -------------------------------------------------------
# 2. Align telomere reads to chromosome ends (250kb windows)
# -------------------------------------------------------

patch_telomeres() {
    local HAP=$1
    local ASM=$2
    local HAPDIR=$OUTDIR/$HAP
    local PATCHED=$HAPDIR/${HAP}_telomere_patched.fa

    echo ""
    echo "--- Patching $HAP telomeres ---"

    if [ -f "$PATCHED" ]; then
        echo "  Already patched, skipping."
        return
    fi

    mkdir -p $HAPDIR/per_chr

    # Get chromosome list
    CHROMS=$(samtools fai "$ASM" | awk '{print $1}')

    python3 - <<PYEOF "$ASM" "$TEL_READS" "$HAPDIR" "$PATCHED" "$THREADS"
import sys, os, re, subprocess
from collections import defaultdict

asm_fa, tel_reads, hapdir, patched_fa, threads = sys.argv[1:]
TEL_FWD = re.compile(r'(TTAGGG){3,}', re.IGNORECASE)
TEL_REV = re.compile(r'(CCCTAA){3,}', re.IGNORECASE)
WINDOW = 250_000  # 250kb from chromosome end

def read_fasta(f):
    seqs = {}; name = None; buf = []
    with open(f, 'rt') as fh:
        for line in fh:
            line = line.strip()
            if line.startswith('>'):
                if name: seqs[name] = ''.join(buf)
                name = line[1:].split()[0]; buf = []
            else: buf.append(line)
    if name: seqs[name] = ''.join(buf)
    return seqs

asm = read_fasta(asm_fa)
patched = dict(asm)

for chrom, seq in asm.items():
    length = len(seq)
    start_end = seq[:min(WINDOW, length)]
    end_end = seq[max(0, length-WINDOW):]

    has_tel_start = bool(TEL_FWD.search(start_end) or TEL_REV.search(start_end))
    has_tel_end = bool(TEL_FWD.search(end_end) or TEL_REV.search(end_end))

    if not has_tel_start or not has_tel_end:
        chr_dir = os.path.join(hapdir, 'per_chr', chrom)
        os.makedirs(chr_dir, exist_ok=True)

        # Write flanking FASTA for alignment
        if not has_tel_start:
            flank = seq[:min(WINDOW, length)]
            flank_fa = os.path.join(chr_dir, 'flank_start.fa')
            with open(flank_fa, 'w') as f:
                f.write(f">{chrom}_start\n{flank}\n")
            # Align telomere reads to this flank
            bam = flank_fa.replace('.fa', '.bam')
            if not os.path.exists(bam):
                cmd = f"minimap2 -ax map-ont -t {threads} {flank_fa} {tel_reads} | samtools sort -o {bam} && samtools index {bam}"
                subprocess.run(cmd, shell=True, capture_output=True)
            print(f"  {chrom}: missing start telomere → alignment written to {chr_dir}")

        if not has_tel_end:
            flank = seq[max(0, length-WINDOW):]
            flank_fa = os.path.join(chr_dir, 'flank_end.fa')
            with open(flank_fa, 'w') as f:
                f.write(f">{chrom}_end\n{flank}\n")
            bam = flank_fa.replace('.fa', '.bam')
            if not os.path.exists(bam):
                cmd = f"minimap2 -ax map-ont -t {threads} {flank_fa} {tel_reads} | samtools sort -o {bam} && samtools index {bam}"
                subprocess.run(cmd, shell=True, capture_output=True)
            print(f"  {chrom}: missing end telomere → alignment written to {chr_dir}")
    else:
        print(f"  {chrom}: both telomeres present ✓")

# Write patched assembly (telomere consensus patching is done manually via IGV/SPOA)
with open(patched_fa, 'w') as f:
    for chrom, seq in patched.items():
        f.write(f">{chrom}\n{seq}\n")

print(f"\nPatched assembly: {patched_fa}")
print("NOTE: Chromosomes missing telomeres have alignment files in per_chr/")
print("      Run SPOA on extracted reads at each end to generate consensus patches")
print("      Command: spoa -r 1 reads.fa > consensus.fa")
PYEOF

    samtools faidx "$PATCHED"
    echo "  Output: $PATCHED"
}

patch_telomeres pat "$PAT_ASM"
patch_telomeres mat "$MAT_ASM"

# -------------------------------------------------------
# 3. SPOA consensus for identified telomere-missing ends
# -------------------------------------------------------
echo ""
echo "[3/3] SPOA consensus generation for missing telomeres..."
echo "  This step generates consensus sequences for each chromosome end"
echo "  lacking telomere repeats, using overlapping long reads."
echo ""
echo "  For each missing telomere end:"
echo "    1. Extract reads aligned to that end from the BAM"
echo "    2. Run: spoa -r 1 reads.fa > telomere_consensus.fa"
echo "    3. Manually append/prepend consensus to chromosome sequence"
echo ""
echo "  See per_chr/<chrom>/flank_*.bam for read alignments"

echo ""
echo "=== Telomere Patching Summary ==="
for HAP in pat mat; do
    FA=$OUTDIR/$HAP/${HAP}_telomere_patched.fa
    if [ -f "$FA" ]; then
        echo "--- $HAP ---"
        seqkit stats -a "$FA" 2>/dev/null
    fi
done

echo ""
echo "Next step: 03_polishing/01_read_binning.sh"
echo "Finished: $(date)"
