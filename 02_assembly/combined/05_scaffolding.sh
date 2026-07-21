#!/bin/bash
# Step 4: Chromosome-level scaffolding
# Paper method: template-based scaffolding using CHM13 genome to determine
#   correct contig order for joining; 3D-DNA for Hi-C-based validation
#
# For chromosomes not assembled chromosome-scale, contigs are ordered and
# oriented using CHM13 as template and joined with gaps (N-filled).

set -euo pipefail

eval "$(~/tools/miniconda3/bin/conda shell.bash hook)"
conda activate t2t_scaffold

THREADS=${THREADS:-16}
WORKDIR=~/trio_t2t/02_assembly/combined
OUTDIR=$WORKDIR/scaffolding
mkdir -p $OUTDIR/{pat,mat}

# Inputs
PAT_CONTIGS=$WORKDIR/contig_selection/pat_selected_contigs.fa
MAT_CONTIGS=$WORKDIR/contig_selection/mat_selected_contigs.fa

# References and data
CHM13_REF=${CHM13_REF:-~/refs/chm13v2.0.fa}

echo "=== Template-Based Scaffolding ==="
echo "Started: $(date)"

# -------------------------------------------------------
# Template-based scaffolding using CHM13
# For each contig not yet chromosome-scale:
#   1. Align to CHM13 to determine orientation and chromosome assignment
#   2. Order multiple contigs by CHM13 coordinates
#   3. Join with 100N gaps (scaffold gaps)
# -------------------------------------------------------

scaffold_haplotype() {
    local HAP=$1
    local CONTIGS=$2
    local HAPDIR=$OUTDIR/$HAP

    echo ""
    echo "--- Scaffolding $HAP haplotype ---"

    # Align contigs to CHM13
    echo "  Aligning to CHM13..."
    minimap2 -cx asm5 -t $THREADS \
        --secondary=no \
        $CHM13_REF "$CONTIGS" \
        > $HAPDIR/contigs_vs_chm13.paf

    # Build chromosome-scale scaffolds using Python helper
    python3 - <<PYEOF "$CONTIGS" "$HAPDIR/contigs_vs_chm13.paf" \
                    "$HAPDIR/${HAP}_scaffolds.fa" "$CHM13_REF"
import sys
from collections import defaultdict
from gzip import open as gzopen

contigs_fa, paf_file, out_fa, ref_fa = sys.argv[1:]
GAP = 'N' * 100  # 100N scaffold gap

def read_fasta(f):
    seqs = {}; name = None; buf = []
    opener = gzopen if f.endswith('.gz') else open
    try:
        with opener(f, 'rt') as fh:
            for line in fh:
                line = line.strip()
                if line.startswith('>'):
                    if name: seqs[name] = ''.join(buf)
                    name = line[1:].split()[0]; buf = []
                else: buf.append(line)
    except: pass
    if name: seqs[name] = ''.join(buf)
    return seqs

contigs = read_fasta(contigs_fa)
ref_seqs = read_fasta(ref_fa)

# Parse PAF alignments
chr_assignments = defaultdict(list)
with open(paf_file) as f:
    for line in f:
        p = line.strip().split('\t')
        if len(p) < 12: continue
        qname, qlen, qstart, qend = p[0], int(p[1]), int(p[2]), int(p[3])
        strand = p[4]
        tname = p[5]
        tstart, tend = int(p[7]), int(p[8])
        mapq = int(p[11])
        if mapq < 20: continue
        chrom = tname if tname.startswith('chr') else f'chr{tname}'
        coverage = (qend - qstart) / qlen
        if coverage < 0.3: continue
        chr_assignments[chrom].append({
            'contig': qname, 'strand': strand,
            'tstart': tstart, 'tend': tend,
            'coverage': coverage, 'qlen': qlen
        })

written_contigs = set()
with open(out_fa, 'w') as out:
    for chrom in sorted(chr_assignments.keys(), key=lambda x: (len(x), x)):
        aln = chr_assignments[chrom]
        # If contig already placed in another chromosome, skip
        aln = [a for a in aln if a['contig'] not in written_contigs]
        if not aln: continue

        # Sort contigs by reference position
        aln.sort(key=lambda x: x['tstart'])
        # Deduplicate (keep best per contig)
        seen = {}
        for a in aln:
            c = a['contig']
            if c not in seen or a['coverage'] > seen[c]['coverage']:
                seen[c] = a
        aln = sorted(seen.values(), key=lambda x: x['tstart'])

        scaffold_parts = []
        for a in aln:
            seq = contigs.get(a['contig'], '')
            if a['strand'] == '-':
                comp = str.maketrans('ACGTacgt', 'TGCAtgca')
                seq = seq.translate(comp)[::-1]
            scaffold_parts.append(seq)
            written_contigs.add(a['contig'])

        scaffold_seq = GAP.join(scaffold_parts)
        out.write(f">{chrom}\n{scaffold_seq}\n")
        print(f"  {chrom}: {len(aln)} contig(s), scaffold size={len(scaffold_seq):,}")

    # Write unplaced contigs
    unplaced = [n for n in contigs if n not in written_contigs]
    if unplaced:
        for name in unplaced:
            out.write(f">unplaced_{name}\n{contigs[name]}\n")
        print(f"  Unplaced: {len(unplaced)} contigs written with 'unplaced_' prefix")
PYEOF

    samtools faidx $HAPDIR/${HAP}_scaffolds.fa
    seqkit stats -a $HAPDIR/${HAP}_scaffolds.fa

    echo "  Output: $HAPDIR/${HAP}_scaffolds.fa"
}

scaffold_haplotype pat "$PAT_CONTIGS"
scaffold_haplotype mat "$MAT_CONTIGS"

echo ""
echo "=== Scaffolding Complete ==="
echo "Outputs:"
echo "  $OUTDIR/pat/pat_scaffolds.fa"
echo "  $OUTDIR/mat/mat_scaffolds.fa"
echo ""
echo "Next step: 06_gap_filling.sh"
echo "Finished: $(date)"
