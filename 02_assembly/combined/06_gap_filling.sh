#!/bin/bash
# Step 5: Gap filling
# Paper method: "Gaps were closed using combinatorial methods, including
#   TGS-GapCloser, contigs from local reassemblies of binned reads and
#   ultra-long read alignments."
#
# Pipeline:
#   1. TGS-GapCloser v1.2.1: automated gap closing with ultra-long reads
#   2. Manual gap filling: align corrected ONT, Hifiasm/LJA local assemblies
#      to 10kb flanking regions around remaining gaps
#   3. Remove false gaps (confirmed by long-read alignments showing continuity)

set -euo pipefail

eval "$(~/tools/miniconda3/bin/conda shell.bash hook)"
conda activate t2t_scaffold

THREADS=${THREADS:-16}
WORKDIR=~/trio_t2t/02_assembly/combined
OUTDIR=$WORKDIR/gap_filling
mkdir -p $OUTDIR/{pat,mat}

# Inputs
PAT_SCAFFOLDS=$WORKDIR/scaffolding/pat/pat_scaffolds.fa
MAT_SCAFFOLDS=$WORKDIR/scaffolding/mat/mat_scaffolds.fa
ONT_FQ=~/Nanopore_Data/Daughter_ONT_nanopore.fastq.gz

echo "=== Gap Filling ==="
echo "Started: $(date)"

# -------------------------------------------------------
# Round 1: TGS-GapCloser v1.2.1
# Uses ultra-long reads to span and fill gaps in scaffolds
# -------------------------------------------------------

run_tgs_gapcloser() {
    local HAP=$1
    local SCAFFOLDS=$2
    local HAPDIR=$OUTDIR/$HAP

    echo ""
    echo "--- TGS-GapCloser: $HAP haplotype ---"

    if [ ! -f "$HAPDIR/${HAP}_tgs_filled.fa" ]; then
        TGS-GapCloser.sh \
            --scaff "$SCAFFOLDS" \
            --reads "$ONT_FQ" \
            --output "$HAPDIR/${HAP}_tgs" \
            --minmap_size 1000 \
            --tgstype ont \
            --thread $THREADS \
            2>&1 | tee $HAPDIR/tgs_gapcloser.log

        # TGS-GapCloser output: <prefix>.scaff_seqs
        if [ -f "$HAPDIR/${HAP}_tgs.scaff_seqs" ]; then
            cp "$HAPDIR/${HAP}_tgs.scaff_seqs" "$HAPDIR/${HAP}_tgs_filled.fa"
            samtools faidx "$HAPDIR/${HAP}_tgs_filled.fa"
            echo "  TGS-GapCloser done."
        fi
    else
        echo "  TGS output already exists, skipping."
    fi
}

run_tgs_gapcloser pat "$PAT_SCAFFOLDS"
run_tgs_gapcloser mat "$MAT_SCAFFOLDS"

# -------------------------------------------------------
# Round 2: Identify remaining gaps
# -------------------------------------------------------
echo ""
echo "[2/2] Identifying remaining gaps..."

for HAP in pat mat; do
    FILLED=$OUTDIR/$HAP/${HAP}_tgs_filled.fa
    GAP_BED=$OUTDIR/$HAP/remaining_gaps.bed

    if [ -f "$FILLED" ] && [ ! -f "$GAP_BED" ]; then
        # Find N-runs (gaps) in assembly
        python3 - <<PYEOF "$FILLED" "$GAP_BED"
import sys, re
from gzip import open as gzopen

fasta_file, out_bed = sys.argv[1:]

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

seqs = read_fasta(fasta_file)
with open(out_bed, 'w') as fh:
    total_gaps = 0
    for chrom, seq in sorted(seqs.items()):
        for m in re.finditer(r'N{5,}', seq, re.IGNORECASE):
            fh.write(f"{chrom}\t{m.start()}\t{m.end()}\t{m.end()-m.start()}\n")
            total_gaps += 1
    print(f"  {HAP}: {total_gaps} gaps remaining after TGS-GapCloser")
PYEOF

        NGAPS=$(wc -l < $GAP_BED 2>/dev/null || echo 0)
        echo "  $HAP remaining gaps: $NGAPS"
        echo "  Gaps saved to: $GAP_BED"
        echo ""
        echo "  Manual gap filling steps (requires IGV v2.15.2):"
        echo "    1. Extract 10kb flanking regions around each gap"
        echo "    2. Align corrected ultra-long reads (HERRO-corrected)"
        echo "    3. Align Hifiasm/LJA local reassemblies"
        echo "    4. Inspect in IGV; select reciprocal best-hit alignments"
        echo "    5. Patch gaps with consensus sequences"
    fi
done

echo ""
echo "=== Gap Filling Summary ==="
for HAP in pat mat; do
    FA=$OUTDIR/$HAP/${HAP}_tgs_filled.fa
    if [ -f "$FA" ]; then
        echo "--- $HAP ---"
        seqkit stats -a "$FA" 2>/dev/null
    fi
done

echo ""
echo "Next step: 07_telomere_patching.sh"
echo "Finished: $(date)"
