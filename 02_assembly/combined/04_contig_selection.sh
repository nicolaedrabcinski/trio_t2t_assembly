#!/bin/bash
# Step 3: Contig selection from Verkko and Hifiasm assemblies
# Paper method: "For each haplotype, we selected chromosome-scale sequences from
#   either assembler based on quality, contiguity and presence of telomere motif
#   on both ends."
#
# For each chromosome: choose the best contig from Verkko or Hifiasm based on:
#   1. Completeness: longest contig spanning the full chromosome
#   2. Telomere presence: (TTAGGG)n motif at both ends
#   3. Quality: higher N50, fewer gaps
#
# The paper: 20 maternal chromosomes from initial assembly (excl. p-arms of 13,15,22)
#            with 39 gaps; 19 paternal chromosomes (excl. p-arms of 4,13,14,15) with 14 gaps

set -euo pipefail

eval "$(~/tools/miniconda3/bin/conda shell.bash hook)"
conda activate t2t_assembly

THREADS=${THREADS:-16}
WORKDIR=~/trio_t2t/02_assembly/combined
OUTDIR=$WORKDIR/contig_selection
mkdir -p $OUTDIR

# Input assemblies
VERKKO_HAP1=$WORKDIR/verkko_trio/assembly/assembly.haplotype1.fasta  # paternal
VERKKO_HAP2=$WORKDIR/verkko_trio/assembly/assembly.haplotype2.fasta  # maternal
HIFIASM_HAP1=$WORKDIR/hifiasm_trio/hifiasm_hap1.fa                  # paternal
HIFIASM_HAP2=$WORKDIR/hifiasm_trio/hifiasm_hap2.fa                  # maternal

# Reference for alignment (CHM13 used as scaffold template)
CHM13_REF=${CHM13_REF:-~/refs/chm13v2.0.fa}

echo "=== Contig Selection ==="
echo "Started: $(date)"

# -------------------------------------------------------
# 1. Align all contigs to CHM13 to identify chromosome assignments
# -------------------------------------------------------
echo "[1/4] Aligning contigs to CHM13 for chromosome assignment..."

for ASMTYPE in verkko_pat verkko_mat hifiasm_pat hifiasm_mat; do
    case $ASMTYPE in
        verkko_pat)  FASTA=$VERKKO_HAP1 ;;
        verkko_mat)  FASTA=$VERKKO_HAP2 ;;
        hifiasm_pat) FASTA=$HIFIASM_HAP1 ;;
        hifiasm_mat) FASTA=$HIFIASM_HAP2 ;;
    esac

    PAF=$OUTDIR/${ASMTYPE}_vs_chm13.paf
    if [ -f "$FASTA" ] && [ ! -f "$PAF" ]; then
        minimap2 -cx asm5 -t $THREADS --secondary=no \
            $CHM13_REF "$FASTA" > "$PAF"
        echo "  Aligned: $ASMTYPE"
    fi
done

# -------------------------------------------------------
# 2. Telomere motif detection in all assemblies
# -------------------------------------------------------
echo ""
echo "[2/4] Detecting telomere motifs (TTAGGG)..."

for ASMTYPE in verkko_pat verkko_mat hifiasm_pat hifiasm_mat; do
    case $ASMTYPE in
        verkko_pat)  FASTA=$VERKKO_HAP1 ;;
        verkko_mat)  FASTA=$VERKKO_HAP2 ;;
        hifiasm_pat) FASTA=$HIFIASM_HAP1 ;;
        hifiasm_mat) FASTA=$HIFIASM_HAP2 ;;
    esac

    TEL_OUT=$OUTDIR/${ASMTYPE}_telomeres.txt
    if [ -f "$FASTA" ] && [ ! -f "$TEL_OUT" ]; then
        # Count telomere repeats at contig ends (first/last 10kb)
        python3 - <<'PYEOF' "$FASTA" "$TEL_OUT"
import sys, re
from gzip import open as gzopen

fasta_file = sys.argv[1]
out_file = sys.argv[2]
telomere_re = re.compile(r'(TTAGGG){3,}', re.IGNORECASE)
window = 10000  # check first/last 10 kb

def read_fasta(f):
    seqs = {}
    name = None
    buf = []
    opener = gzopen if f.endswith('.gz') else open
    with opener(f, 'rt') as fh:
        for line in fh:
            line = line.strip()
            if line.startswith('>'):
                if name:
                    seqs[name] = ''.join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
    if name:
        seqs[name] = ''.join(buf)
    return seqs

seqs = read_fasta(fasta_file)
with open(out_file, 'w') as fh:
    fh.write("contig\tlength\ttel_start\ttel_end\tboth_ends\n")
    for name, seq in seqs.items():
        length = len(seq)
        start_region = seq[:min(window, length)]
        end_region = seq[max(0, length-window):]
        tel_start = bool(telomere_re.search(start_region))
        tel_end = bool(telomere_re.search(end_region))
        fh.write(f"{name}\t{length}\t{tel_start}\t{tel_end}\t{tel_start and tel_end}\n")
PYEOF
        echo "  Telomeres detected: $ASMTYPE"
    fi
done

# -------------------------------------------------------
# 3. Select best contig per chromosome per haplotype
# -------------------------------------------------------
echo ""
echo "[3/4] Selecting best chromosome-scale contigs..."

python3 - <<'PYEOF' "$OUTDIR"
import sys, os
import csv
from collections import defaultdict

outdir = sys.argv[1]

# For each haplotype (pat/mat), compare Verkko vs Hifiasm contigs per chromosome
# Scoring: length (primary) + telomere completeness (bonus)
for hap in ['pat', 'mat']:
    print(f"\n--- {hap} haplotype ---")
    best_contigs = {}

    for source in ['verkko', 'hifiasm']:
        paf_file = os.path.join(outdir, f"{source}_{hap}_vs_chm13.paf")
        tel_file = os.path.join(outdir, f"{source}_{hap}_telomeres.txt")

        if not os.path.exists(paf_file):
            continue

        # Load telomere info
        tel_info = {}
        if os.path.exists(tel_file):
            with open(tel_file) as f:
                reader = csv.DictReader(f, delimiter='\t')
                for row in reader:
                    tel_info[row['contig']] = {
                        'length': int(row['length']),
                        'both_ends': row['both_ends'] == 'True'
                    }

        # Parse PAF: find best alignment per chromosome
        chr_contigs = defaultdict(list)
        with open(paf_file) as f:
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) < 12:
                    continue
                qname = parts[0]
                qlen = int(parts[1])
                tname = parts[5]  # reference chromosome
                mapq = int(parts[11])
                if mapq < 30:
                    continue
                # Normalize chr name
                chrom = tname if tname.startswith('chr') else f'chr{tname}'
                tel = tel_info.get(qname, {})
                both_tel = tel.get('both_ends', False)
                score = qlen + (5_000_000 if both_tel else 0)
                chr_contigs[chrom].append((score, qlen, both_tel, qname, source))

        for chrom, contigs in chr_contigs.items():
            contigs.sort(reverse=True)
            best = contigs[0]
            score, length, both_tel, qname, src = best
            if chrom not in best_contigs or best_contigs[chrom][0] < score:
                best_contigs[chrom] = (score, length, both_tel, qname, src)

    # Write selection table
    sel_file = os.path.join(outdir, f"{hap}_contig_selection.tsv")
    with open(sel_file, 'w') as f:
        f.write("chromosome\tcontig\tsource\tlength\tboth_telomeres\tscore\n")
        for chrom in sorted(best_contigs.keys(), key=lambda x: (len(x), x)):
            score, length, both_tel, qname, src = best_contigs[chrom]
            f.write(f"{chrom}\t{qname}\t{src}\t{length}\t{both_tel}\t{score}\n")
            print(f"  {chrom}: {qname} [{src}] len={length:,} tel={both_tel}")

    print(f"  Selection table: {sel_file}")
PYEOF

# -------------------------------------------------------
# 4. Extract selected contigs into per-haplotype FASTA files
# -------------------------------------------------------
echo ""
echo "[4/4] Extracting selected contigs..."

for HAP in pat mat; do
    SEL_FILE=$OUTDIR/${HAP}_contig_selection.tsv
    OUT_FA=$OUTDIR/${HAP}_selected_contigs.fa

    if [ -f "$SEL_FILE" ] && [ ! -f "$OUT_FA" ]; then
        # Extract contig sequences based on selection table
        python3 - <<PYEOF "$SEL_FILE" "$OUTDIR" "$OUT_FA" "$WORKDIR"
import sys
from gzip import open as gzopen

sel_file, outdir, out_fa, workdir = sys.argv[1:]

def read_fasta(f):
    seqs = {}
    name = None
    buf = []
    opener = gzopen if f.endswith('.gz') else open
    try:
        with opener(f, 'rt') as fh:
            for line in fh:
                line = line.strip()
                if line.startswith('>'):
                    if name: seqs[name] = ''.join(buf)
                    name = line[1:].split()[0]; buf = []
                else: buf.append(line)
        if name: seqs[name] = ''.join(buf)
    except: pass
    return seqs

# Load all sequences from both assemblers
all_seqs = {}
for asmfile in [
    f"{workdir}/verkko_trio/assembly/assembly.haplotype1.fasta",
    f"{workdir}/verkko_trio/assembly/assembly.haplotype2.fasta",
    f"{workdir}/hifiasm_trio/hifiasm_hap1.fa",
    f"{workdir}/hifiasm_trio/hifiasm_hap2.fa",
]:
    all_seqs.update(read_fasta(asmfile))

with open(sel_file) as sf, open(out_fa, 'w') as out:
    next(sf)  # skip header
    for line in sf:
        parts = line.strip().split('\t')
        chrom, contig = parts[0], parts[1]
        if contig in all_seqs:
            out.write(f">{chrom}  # {contig}\n{all_seqs[contig]}\n")
            print(f"  Extracted {chrom}: {contig}")
PYEOF
        samtools faidx "$OUT_FA"
        echo "  Created: $OUT_FA"
    fi
done

echo ""
echo "=== Contig Selection Summary ==="
for HAP in pat mat; do
    FA=$OUTDIR/${HAP}_selected_contigs.fa
    if [ -f "$FA" ]; then
        echo ""
        echo "--- $HAP haplotype ---"
        seqkit stats -a "$FA" 2>/dev/null
    fi
done

echo ""
echo "Next step: 05_scaffolding.sh"
echo "Finished: $(date)"
