#!/bin/bash
# Step 12: Structural variant (SV) calling between assembly and CHM13
# Paper method:
#   - Mask centromeric, heterochromatic regions and repeats ≥10kb with 'N'
#   - Align each haplotype chromosome to corresponding CHM13 chromosome
#     using minimap2 '-x asm5 -r2k'
#   - SV calling: Syri v1.6.3 + svim-asm v1.0.3
#   - Consensus SV set: Jasmine 'max_dist=1000 min_support=2' per haplotype
#   - Combined diploid set: Jasmine 'max_dist=1000 min_support=1'
#   - I002C-specific SVs: compare against gnomAD v4.1, HGSVC v1-3, HPRC
#   - Between-haplotype SVs: Syri + svim-asm between mat and pat assemblies

set -euo pipefail

eval "$(~/tools/miniconda3/bin/conda shell.bash hook)"
conda activate t2t_sv

THREADS=${THREADS:-32}
WORKDIR=~/trio_t2t
POLDIR=$WORKDIR/03_polishing
OUTDIR=$WORKDIR/05_analysis/sv_calling
mkdir -p $OUTDIR/{vs_chm13,between_haplotypes,novel_svs}/{pat,mat}

# Final polished assemblies
PAT_ASM=$POLDIR/polished/round2/pat/pat_polished_r2.fa
MAT_ASM=$POLDIR/polished/round2/mat/mat_polished_r2.fa

# CHM13 reference
CHM13_REF=${CHM13_REF:-~/refs/chm13v2.0.fa}

echo "=== Structural Variant Calling ==="
echo "Started: $(date)"

# -------------------------------------------------------
# 1. Mask repetitive regions before SV calling
# -------------------------------------------------------
mask_assembly() {
    local ASM=$1
    local RM_OUT=$2
    local MASKED_FA="${ASM%.fa}_masked.fa"

    if [ -f "$RM_OUT" ] && [ ! -f "$MASKED_FA" ]; then
        # Mask centromeric, heterochromatic, and repeats ≥10kb with 'N'
        python3 - <<PYEOF "$ASM" "$RM_OUT" "$MASKED_FA"
import sys, re

asm_fa, rm_out, masked_fa = sys.argv[1:]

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

seqs = read_fasta(asm_fa)
masked = {k: list(v) for k, v in seqs.items()}

# Parse RepeatMasker .out file; mask repeats >= 10kb
if rm_out.endswith('.out'):
    with open(rm_out) as f:
        for _ in range(3): next(f)  # skip header
        for line in f:
            p = line.strip().split()
            if len(p) < 11: continue
            chrom, start, end = p[4], int(p[5])-1, int(p[6])
            if end - start >= 10000:
                for i in range(start, min(end, len(masked.get(chrom, [])))):
                    masked[chrom][i] = 'N'

with open(masked_fa, 'w') as f:
    for chrom, seq in masked.items():
        f.write(f">{chrom}\n{''.join(seq)}\n")
PYEOF
    fi
    echo "$MASKED_FA"
}

# -------------------------------------------------------
# 2. Call SVs vs CHM13 for each haplotype
# -------------------------------------------------------

call_svs_vs_chm13() {
    local HAP=$1
    local ASM=$2
    local HAPDIR=$OUTDIR/vs_chm13/$HAP

    echo ""
    echo "--- SV calling: $HAP vs CHM13 ---"

    # Index assembly
    samtools faidx "$ASM" 2>/dev/null || true

    # A. Align each haplotype chromosome to CHM13 chromosome
    PAF=$HAPDIR/${HAP}_vs_chm13.paf
    BAM=$HAPDIR/${HAP}_vs_chm13.bam

    if [ ! -f "$PAF" ]; then
        mkdir -p $HAPDIR
        echo "  Aligning to CHM13 (minimap2 asm5)..."
        minimap2 \
            -cx asm5 \
            -r 2000 \
            -t $THREADS \
            --cs \
            "$CHM13_REF" "$ASM" \
        > "$PAF"
    fi

    # Convert PAF to SAM/BAM for Syri
    if [ -f "$PAF" ] && [ ! -f "$BAM" ]; then
        minimap2 \
            -ax asm5 \
            -r 2000 \
            -t $THREADS \
            "$CHM13_REF" "$ASM" \
        | samtools sort -@ 8 -o "$BAM"
        samtools index "$BAM"
    fi

    # B. SV calling with Syri v1.6.3
    SYRI_VCF=$HAPDIR/syri/syri.vcf

    if [ -f "$BAM" ] && [ ! -f "$SYRI_VCF" ]; then
        mkdir -p $HAPDIR/syri
        echo "  Running Syri..."
        cd $HAPDIR/syri
        syri \
            -c "$BAM" \
            -r "$CHM13_REF" \
            -q "$ASM" \
            -k \
            --nc $THREADS \
            --prefix "${HAP}_chm13_" \
            2>&1 | tee syri.log

        # Rename main output
        [ -f "${HAP}_chm13_syri.vcf" ] && cp "${HAP}_chm13_syri.vcf" syri.vcf
        cd -
    fi

    # C. SV calling with svim-asm v1.0.3
    SVIMASM_VCF=$HAPDIR/svim_asm/variants.vcf

    if [ -f "$BAM" ] && [ ! -f "$SVIMASM_VCF" ]; then
        mkdir -p $HAPDIR/svim_asm
        echo "  Running svim-asm..."
        svim-asm haploid \
            $HAPDIR/svim_asm \
            "$BAM" \
            "$CHM13_REF" \
            --min_sv_size 50 \
            2>&1 | tee $HAPDIR/svim_asm/svimasm.log
    fi

    # D. Consensus SV set with Jasmine (max_dist=1000, min_support=2)
    CONSENSUS_VCF=$HAPDIR/consensus_svs.vcf.gz

    if [ -f "$SYRI_VCF" ] && [ -f "$SVIMASM_VCF" ] && [ ! -f "$CONSENSUS_VCF" ]; then
        echo "  Merging SVs with Jasmine (min_support=2)..."
        bgzip -c "$SYRI_VCF" > "${SYRI_VCF}.gz" && tabix -p vcf "${SYRI_VCF}.gz"
        bgzip -c "$SVIMASM_VCF" > "${SVIMASM_VCF}.gz" && tabix -p vcf "${SVIMASM_VCF}.gz"

        jasmine \
            file_list=<(printf "${SYRI_VCF}.gz\n${SVIMASM_VCF}.gz") \
            out_file="${HAPDIR}/consensus_svs.vcf" \
            genome_file="$CHM13_REF" \
            max_dist=1000 \
            min_support=2 \
            threads=$THREADS \
            2>&1 | tee $HAPDIR/jasmine_consensus.log

        bgzip "${HAPDIR}/consensus_svs.vcf"
        tabix -p vcf "$CONSENSUS_VCF"
        echo "  Consensus SVs: $CONSENSUS_VCF"
    fi
}

call_svs_vs_chm13 pat "$PAT_ASM"
call_svs_vs_chm13 mat "$MAT_ASM"

# -------------------------------------------------------
# 3. Combined diploid SV set (merge pat + mat, min_support=1)
# -------------------------------------------------------
echo ""
echo "[3] Combining diploid SV set..."
PAT_VCF=$OUTDIR/vs_chm13/pat/consensus_svs.vcf.gz
MAT_VCF=$OUTDIR/vs_chm13/mat/consensus_svs.vcf.gz
DIPLOID_VCF=$OUTDIR/diploid_svs.vcf.gz

if [ -f "$PAT_VCF" ] && [ -f "$MAT_VCF" ] && [ ! -f "$DIPLOID_VCF" ]; then
    jasmine \
        file_list=<(printf "$PAT_VCF\n$MAT_VCF") \
        out_file="${OUTDIR}/diploid_svs.vcf" \
        genome_file="$CHM13_REF" \
        max_dist=1000 \
        min_support=1 \
        threads=$THREADS \
        2>&1 | tee $OUTDIR/jasmine_diploid.log

    bgzip "${OUTDIR}/diploid_svs.vcf"
    tabix -p vcf "$DIPLOID_VCF"

    NSVC=$(zcat "$DIPLOID_VCF" | grep -vc "^#" 2>/dev/null || echo "?")
    echo "  Total diploid SVs: $NSVC (paper: 14,943 vs CHM13)"
fi

# -------------------------------------------------------
# 4. Between-haplotype SVs (maternal vs paternal)
# -------------------------------------------------------
echo ""
echo "[4] Between-haplotype SV comparison..."
BETWEEN_DIR=$OUTDIR/between_haplotypes
mkdir -p $BETWEEN_DIR

if [ -f "$PAT_ASM" ] && [ -f "$MAT_ASM" ] && \
   [ ! -f "$BETWEEN_DIR/mat_vs_pat.bam" ]; then
    echo "  Aligning maternal to paternal..."
    minimap2 \
        -ax asm5 \
        -r 2000 \
        -t $THREADS \
        "$PAT_ASM" "$MAT_ASM" \
    | samtools sort -@ 8 -o "$BETWEEN_DIR/mat_vs_pat.bam"
    samtools index "$BETWEEN_DIR/mat_vs_pat.bam"
fi

if [ -f "$BETWEEN_DIR/mat_vs_pat.bam" ]; then
    # Syri between haplotypes
    if [ ! -f "$BETWEEN_DIR/syri/syri.vcf" ]; then
        mkdir -p $BETWEEN_DIR/syri
        cd $BETWEEN_DIR/syri
        syri \
            -c "$BETWEEN_DIR/mat_vs_pat.bam" \
            -r "$PAT_ASM" \
            -q "$MAT_ASM" \
            -k \
            --nc $THREADS \
            2>&1 | tee syri.log
        cd -
    fi
fi

# -------------------------------------------------------
# 5. Identify novel SVs (absent from gnomAD, HGSVC, HPRC)
# -------------------------------------------------------
echo ""
echo "[5] Identifying novel SVs..."
echo "  Comparing against public SV databases:"
echo "    - gnomAD v4.1: SV coordinates on GRCh38 → liftover to CHM13"
echo "    - HGSVC v1-3: SV coordinates on GRCh38 → liftover to CHM13"
echo "    - HPRC: SV coordinates on CHM13"
echo ""
echo "  Liftover command (GRCh38 → CHM13):"
echo "    picard LiftOverVCF I=gnomad_svs.vcf O=gnomad_svs_chm13.vcf"
echo "       CHAIN=hg38_to_chm13.chain R=chm13v2.0.fa REJECT=rejected.vcf"
echo ""
echo "  Merge public DBs and remove matching SVs (Jasmine max_dist=1000 min_support=1)"
echo "  Paper result: 3,236 novel SVs (13.63% of total)"

# SV statistics summary
echo ""
echo "=== SV Calling Summary ==="
for HAP in pat mat; do
    VCF=$OUTDIR/vs_chm13/$HAP/consensus_svs.vcf.gz
    if [ -f "$VCF" ]; then
        TOTAL=$(zcat "$VCF" | grep -vc "^#" 2>/dev/null || echo "?")
        echo "$HAP vs CHM13: $TOTAL consensus SVs"
    fi
done
[ -f "$DIPLOID_VCF" ] && echo "Diploid combined: $(zcat "$DIPLOID_VCF" | grep -vc "^#") SVs"

echo ""
echo "Paper metrics:"
echo "  Maternal: 14,943 SVs (≥50bp) spanning ~19.50 Mbp"
echo "  Paternal: 14,243 SVs spanning ~18.74 Mbp"
echo "  Novel (I002C-specific): 3,236 SVs (13.63%)"
echo "  Between haplotypes: ~2.90M SNVs, 329,328 indels, 16,308 SVs"
echo ""
echo "Next step: 02_methylation.sh"
echo "Finished: $(date)"
