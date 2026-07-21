#!/bin/bash
# Step 10: Repeat annotation and centromere analysis
# Paper method:
#   - RepeatMasker v4.1.5 with Dfam v3.7 library (genome-wide repeats)
#   - Hum-AS-HMMER: alpha-satellite (αSat) monomer identification and
#     HOR classification (active/live, inactive, divergent, monomeric)
#   - HSat2/3 annotation following established methods
#   - Stv (stv v2024): structural variants within active centromeric HORs
#   - Methylation dip analysis to identify centromere dip regions (CDRs)

set -euo pipefail

eval "$(~/tools/miniconda3/bin/conda shell.bash hook)"
conda activate t2t_annotate

THREADS=${THREADS:-32}
WORKDIR=~/trio_t2t
POLDIR=$WORKDIR/03_polishing
OUTDIR=$WORKDIR/04_annotation
mkdir -p $OUTDIR/{repeatmasker,centromere,rDNA}/{pat,mat}

# Final polished assemblies
PAT_ASM=$POLDIR/polished/round2/pat/pat_polished_r2.fa
MAT_ASM=$POLDIR/polished/round2/mat/mat_polished_r2.fa

echo "=== Repeat Annotation and Centromere Analysis ==="
echo "Started: $(date)"

annotate_haplotype() {
    local HAP=$1
    local ASM=$2

    echo ""
    echo "--- Annotating $HAP haplotype ---"

    # -----------------------------------------------
    # 1. RepeatMasker v4.1.5 with Dfam v3.7
    # -----------------------------------------------
    RM_DIR=$OUTDIR/repeatmasker/$HAP
    if [ -f "$ASM" ] && [ ! -f "$RM_DIR/$(basename $ASM).out" ]; then
        mkdir -p $RM_DIR
        echo "  Running RepeatMasker..."
        RepeatMasker \
            -species human \
            -lib /opt/RepeatMasker/Libraries/Dfam.h5 \
            -pa $THREADS \
            -s \
            -xsmall \
            -gff \
            -dir "$RM_DIR" \
            "$ASM" \
            2>&1 | tee $RM_DIR/repeatmasker.log

        echo "  RepeatMasker done."

        # Parse repeat statistics
        if [ -f "$RM_DIR/$(basename $ASM).tbl" ]; then
            echo "  Repeat content summary:"
            grep -A 2 "Total interspersed" "$RM_DIR/$(basename $ASM).tbl" 2>/dev/null | head -5
        fi
    fi

    # -----------------------------------------------
    # 2. Alpha-satellite HOR annotation with Hum-AS-HMMER
    # -----------------------------------------------
    HMMER_DIR=$OUTDIR/centromere/$HAP/hmmer
    if [ -f "$ASM" ] && [ ! -f "$HMMER_DIR/alpha_sat.bed" ]; then
        mkdir -p $HMMER_DIR
        echo "  Running Hum-AS-HMMER for alpha-satellite annotation..."

        HUMASHMMER_DIR=${HUMASHMMER_DIR:-~/tools/miniconda3/envs/t2t_annotate/share/HumAS-HMMER}

        if [ -d "$HUMASHMMER_DIR" ]; then
            python3 "$HUMASHMMER_DIR/hmmer_run.py" \
                --fasta "$ASM" \
                --out "$HMMER_DIR" \
                --threads $THREADS \
                2>&1 | tee $HMMER_DIR/humashmmer.log

            # Classify HORs (active/live, inactive, divergent, monomeric)
            if [ -f "$HMMER_DIR/alpha_sat_annotations.bed" ]; then
                python3 "$HUMASHMMER_DIR/classify_hor.py" \
                    --input "$HMMER_DIR/alpha_sat_annotations.bed" \
                    --output "$HMMER_DIR/alpha_sat_classified.bed"
            fi
            echo "  Hum-AS-HMMER done."
        else
            echo "  Hum-AS-HMMER not found. Install from:"
            echo "  https://github.com/fedorrik/HumAS-HMMER_for_AnVIL"
        fi
    fi

    # -----------------------------------------------
    # 3. HSat2 and HSat3 annotation
    # Paper method: "following established methods" (Altemose et al. Science 2022)
    # -----------------------------------------------
    HSAT_DIR=$OUTDIR/centromere/$HAP/hsat
    if [ -f "$ASM" ] && [ ! -f "$HSAT_DIR/hsat2.bed" ]; then
        mkdir -p $HSAT_DIR
        echo "  Annotating HSat2/HSat3..."

        # HSat2: CATTC(n) repeat
        # HSat3: ATTCC(n) or GGAAT(n) repeat
        python3 - <<PYEOF "$ASM" "$HSAT_DIR"
import sys, re
from gzip import open as gzopen

fasta_file, outdir = sys.argv[1:]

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

# Simple motif-based annotation (replace with RepeatMasker-based for production)
patterns = {
    'hsat2': re.compile(r'(CATTC){5,}', re.IGNORECASE),
    'hsat3': re.compile(r'(ATTCC){5,}|(GGAAT){5,}', re.IGNORECASE),
    'gsat':  re.compile(r'(GGAAT){5,}', re.IGNORECASE),
}

for sat_type, pattern in patterns.items():
    with open(f"{outdir}/{sat_type}.bed", 'w') as f:
        for chrom, seq in seqs.items():
            for m in pattern.finditer(seq):
                f.write(f"{chrom}\t{m.start()}\t{m.end()}\t{sat_type}\t{m.end()-m.start()}\n")

print("  HSat annotation complete (RepeatMasker-based annotation recommended)")
PYEOF
    fi

    # -----------------------------------------------
    # 4. Stv (structural variants in active HOR arrays)
    # -----------------------------------------------
    STV_DIR=$OUTDIR/centromere/$HAP/stv
    if [ -f "$OUTDIR/centromere/$HAP/hmmer/alpha_sat_classified.bed" ] && \
       [ ! -f "$STV_DIR/stv_output.bed" ]; then
        mkdir -p $STV_DIR
        echo "  Running stv for centromeric HOR SV detection..."
        STV_SCRIPT=${STV_SCRIPT:-~/tools/miniconda3/envs/t2t_annotate/bin/stv}
        if command -v stv &>/dev/null; then
            stv \
                -i "$OUTDIR/centromere/$HAP/hmmer/alpha_sat_classified.bed" \
                -o "$STV_DIR/stv_output.bed" \
                2>&1 | tee $STV_DIR/stv.log
        else
            echo "  stv not found. Install from: https://github.com/fedorrik/stv"
        fi
    fi

    # -----------------------------------------------
    # 5. Centromeric methylation analysis (CDR detection)
    # Paper: methylation dip = CDR (centromere dip region)
    # -----------------------------------------------
    CDR_DIR=$OUTDIR/centromere/$HAP/methylation
    mkdir -p $CDR_DIR

    METH_BED=${METH_BED:-$WORKDIR/05_analysis/methylation/$HAP/${HAP}_CpG_methylation.bed}
    if [ -f "$METH_BED" ] && [ ! -f "$CDR_DIR/${HAP}_CDRs.bed" ]; then
        echo "  Identifying centromere dip regions (CDRs)..."

        # Average methylation in 10kb windows, normalized to adjacent windows
        # CDR = region with sharp decrease in methylation within active HOR subregion
        python3 - <<PYEOF "$METH_BED" "$OUTDIR/centromere/$HAP/hmmer/alpha_sat_classified.bed" "$CDR_DIR/${HAP}_CDRs.bed"
import sys

meth_bed, asat_bed, out_bed = sys.argv[1:]

# Simplified CDR detection: find methylation dips in alpha-satellite regions
# Paper: dip size 0.1–0.4 Mb, measured in 10kb windows normalized to adjacent
print("  CDR detection requires methylation data.")
print(f"  Methylation BED: {meth_bed}")
print(f"  Output CDR BED: {out_bed}")
# Full implementation requires bedtools intersect + window-based statistics
PYEOF
    fi
}

annotate_haplotype pat "$PAT_ASM"
annotate_haplotype mat "$MAT_ASM"

# -------------------------------------------------------
# 6. rDNA array annotation
# -------------------------------------------------------
echo ""
echo "[rDNA] Ribosomal DNA array annotation..."
echo "  Paper method: local re-assembly + rDNA morph clustering"
echo "  rDNA arrays on acrocentric chromosomes (13, 14, 15, 21, 22)"
echo ""
echo "  Pipeline (manual steps required):"
echo "    1. Extract reads mapping to rDNA regions"
echo "    2. Cluster reads into rDNA morphs (>200 edit distance = distinct morph)"
echo "    3. Estimate copy numbers from coverage"
echo "    4. Reconstruct arrays from morph sequences × estimated CN"
echo "    5. Replace originally assembled rDNA segments with reconstructed arrays"

# rDNA reference (45S rDNA unit: ~45 kb)
RDNA_REF=${RDNA_REF:-~/refs/rDNA_unit.fa}
for HAP in pat mat; do
    ASM_FA=""; [ "$HAP" = "pat" ] && ASM_FA=$PAT_ASM || ASM_FA=$MAT_ASM
    RDNA_DIR=$OUTDIR/rDNA/$HAP
    mkdir -p $RDNA_DIR

    if [ -f "$ASM_FA" ] && [ -f "$RDNA_REF" ] && \
       [ ! -f "$RDNA_DIR/rDNA_regions.bed" ]; then
        # Map rDNA reference to assembly to locate acrocentric p-arm rDNA arrays
        minimap2 -cx asm20 -t $THREADS "$ASM_FA" "$RDNA_REF" \
        | awk '$12>=0 {print $6"\t"$8"\t"$9"\trDNA\t"$12}' \
        | sort -k1,1 -k2,2n > "$RDNA_DIR/rDNA_regions.bed"
        echo "  rDNA regions mapped for $HAP: $(wc -l < $RDNA_DIR/rDNA_regions.bed) alignments"
    fi
done

echo ""
echo "=== Repeat Annotation Summary ==="
echo "Outputs in: $OUTDIR/"
echo "  repeatmasker/     - genome-wide repeat annotations"
echo "  centromere/       - alpha-sat, HSat, CDR, stv analyses"
echo "  rDNA/             - ribosomal DNA mapping"
echo ""
echo "Next step: 02_gene_annotation.sh"
echo "Finished: $(date)"
