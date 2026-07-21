#!/bin/bash
# Step 13: Genome-wide methylation analysis
# Paper method:
#   - Single-base resolution CpG methylation from PacBio HiFi (pb-CpG-tools)
#     and ONT simplex reads (modkit)
#   - Haplotype-specific methylation: assign reads via parental k-mers
#   - DML (differentially methylated loci) identification:
#     ≥97.5% methylation difference between haplotypes, ≥5 informative reads/site
#   - DMR (differentially methylated regions): ≥5 DMLs per region,
#     majority of DMLs with consistent methylated allele
#   - CDR (centromere dip regions): methylation dip in active HOR subregions
#   - DMR intersection with promoters/first exons → candidate imprinting loci

set -euo pipefail

eval "$(~/tools/miniconda3/bin/conda shell.bash hook)"
conda activate t2t_methylation

THREADS=${THREADS:-16}
WORKDIR=~/trio_t2t
POLDIR=$WORKDIR/03_polishing
OUTDIR=$WORKDIR/05_analysis/methylation
mkdir -p $OUTDIR/{pacbio,nanopore,haplotype,dmr,cdr}/{pat,mat}

# Final polished assemblies
PAT_ASM=$POLDIR/polished/round2/pat/pat_polished_r2.fa
MAT_ASM=$POLDIR/polished/round2/mat/mat_polished_r2.fa

# PacBio HiFi with methylation tags (MM/ML tags, from CCS basecalling with --hifi-kinetics)
HIFI_BAM=~/PacBio_Data/Daughter_PB_extracted/Daughter_PB.hifi_reads.bam

# ONT data (methylation via modified base calling, --modified-bases 5mCG_5hmCG in Dorado)
ONT_FQ=~/Nanopore_Data/Daughter_ONT_nanopore.fastq.gz

# Reference genome for alignment (use diploid combined or each haplotype)
GRCH38=${GRCH38:-~/refs/GRCh38.fa}  # used for DML/DMR identification (paper method)

echo "=== Genome-wide Methylation Analysis ==="
echo "Started: $(date)"

# -------------------------------------------------------
# 1. PacBio methylation extraction (pb-CpG-tools)
# -------------------------------------------------------
echo "[1/5] PacBio CpG methylation..."

for HAP in pat mat; do
    ASM_FA=""; [ "$HAP" = "pat" ] && ASM_FA=$PAT_ASM || ASM_FA=$MAT_ASM
    PB_OUT=$OUTDIR/pacbio/$HAP

    if [ -f "$HIFI_BAM" ] && [ -f "$ASM_FA" ] && \
       [ ! -f "$PB_OUT/${HAP}_CpG.bed" ]; then
        mkdir -p $PB_OUT

        # Align HiFi reads to haplotype assembly (with kinetics/MM-ML tags preserved)
        HIFI_ASM_BAM=$PB_OUT/hifi_to_${HAP}.bam
        if [ ! -f "$HIFI_ASM_BAM" ]; then
            echo "  Aligning HiFi to $HAP..."
            minimap2 -ax map-hifi \
                -t $THREADS \
                --cs \
                -y \
                "$ASM_FA" "$HIFI_BAM" \
            | samtools sort -@ 8 -o "$HIFI_ASM_BAM"
            samtools index "$HIFI_ASM_BAM"
        fi

        # Extract CpG methylation with pb-CpG-tools
        echo "  Extracting CpG methylation (PacBio)..."
        if command -v aligned_bam_to_cpg_scores &>/dev/null; then
            aligned_bam_to_cpg_scores \
                --bam "$HIFI_ASM_BAM" \
                --output-prefix "$PB_OUT/${HAP}" \
                --genome "$ASM_FA" \
                --min-coverage 4 \
                --model "pileup_calling_model.v1.pb"
            echo "  PacBio CpG done: $HAP"
        else
            echo "  pb-CpG-tools not found. Install: pip install pb-cpg-tools"
        fi
    fi
done

# -------------------------------------------------------
# 2. ONT methylation extraction (modkit)
# -------------------------------------------------------
echo ""
echo "[2/5] ONT CpG methylation (modkit)..."

for HAP in pat mat; do
    ASM_FA=""; [ "$HAP" = "pat" ] && ASM_FA=$PAT_ASM || ASM_FA=$MAT_ASM
    ONT_OUT=$OUTDIR/nanopore/$HAP
    ONT_BAM=$POLDIR/read_bins/$HAP/ont/ont_${HAP}.bam

    if [ -f "$ONT_BAM" ] && [ -f "$ASM_FA" ] && \
       [ ! -f "$ONT_OUT/${HAP}_CpG_ont.bed" ]; then
        mkdir -p $ONT_OUT
        echo "  Extracting CpG methylation (ONT modkit) for $HAP..."

        if command -v modkit &>/dev/null; then
            modkit pileup \
                "$ONT_BAM" \
                "$ONT_OUT/${HAP}_CpG_ont.bed" \
                --ref "$ASM_FA" \
                --mod-thresholds m:0.2 \
                --filter-threshold 0.7 \
                --threads $THREADS \
                2>&1 | tee $ONT_OUT/modkit.log
            echo "  ONT CpG done: $HAP"
        else
            echo "  modkit not found. Install: conda install -c bioconda modkit"
        fi
    fi
done

# -------------------------------------------------------
# 3. Platform concordance assessment
# Paper: Pearson correlation 0.953 (PacBio vs ONT, 1kb windows, 100bp steps)
# -------------------------------------------------------
echo ""
echo "[3/5] Platform concordance (PacBio vs ONT)..."

for HAP in pat mat; do
    PB_BED=$OUTDIR/pacbio/$HAP/${HAP}_CpG.bed
    ONT_BED=$OUTDIR/nanopore/$HAP/${HAP}_CpG_ont.bed

    if [ -f "$PB_BED" ] && [ -f "$ONT_BED" ]; then
        python3 - <<PYEOF "$PB_BED" "$ONT_BED" "$OUTDIR/${HAP}_platform_concordance.txt"
import sys

pb_bed, ont_bed, out_file = sys.argv[1:]

# Load methylation values per CpG site
def load_meth(bed_file):
    meth = {}
    with open(bed_file) as f:
        for line in f:
            p = line.strip().split('\t')
            if len(p) < 5: continue
            pos = (p[0], int(p[1]))
            try:
                meth[pos] = float(p[4]) / 100.0  # normalize to 0-1
            except: pass
    return meth

pb_meth = load_meth(pb_bed)
ont_meth = load_meth(ont_bed)

# Find shared sites
shared = [(pb_meth[k], ont_meth[k]) for k in pb_meth if k in ont_meth]
if len(shared) > 100:
    pb_vals = [x[0] for x in shared]
    ont_vals = [x[1] for x in shared]
    n = len(shared)
    mean_pb = sum(pb_vals) / n
    mean_ont = sum(ont_vals) / n
    cov_xy = sum((pb_vals[i]-mean_pb)*(ont_vals[i]-mean_ont) for i in range(n)) / n
    std_pb = (sum((v-mean_pb)**2 for v in pb_vals)/n)**0.5
    std_ont = (sum((v-mean_ont)**2 for v in ont_vals)/n)**0.5
    if std_pb > 0 and std_ont > 0:
        pearson_r = cov_xy / (std_pb * std_ont)
        with open(out_file, 'w') as f:
            f.write(f"Shared CpG sites: {n}\n")
            f.write(f"Pearson R: {pearson_r:.4f} (paper target: 0.953)\n")
        print(f"  {ont_bed.split('/')[-2]} Pearson R: {pearson_r:.4f}")
PYEOF
    fi
done

# -------------------------------------------------------
# 4. Haplotype-specific DML/DMR identification
# Paper method: align parental reads (excl. homozygous) to GRCh38
#   DML threshold: ≥97.5% methylation difference, ≥5 reads per site
#   DMR: ≥5 DMLs, majority consistent methylated allele
# -------------------------------------------------------
echo ""
echo "[4/5] Haplotype-specific DML/DMR identification..."

# Map parent reads to GRCh38 for haplotype assignment
for PARENT in Father Mother; do
    PARENT_ONT=~/Nanopore_Data/${PARENT}_ONT_nanopore.fastq.gz
    PARENT_BAM=$OUTDIR/${PARENT}_GRCh38.bam

    if [ -f "$PARENT_ONT" ] && [ -f "$GRCH38" ] && [ ! -f "$PARENT_BAM" ]; then
        echo "  Aligning $PARENT reads to GRCh38..."
        minimap2 -ax map-ont -t $THREADS "$GRCH38" "$PARENT_ONT" \
        | samtools sort -@ 8 -o "$PARENT_BAM"
        samtools index "$PARENT_BAM"
    fi
done

# Extract methylation per parent from GRCh38-aligned reads
for PARENT in Father Mother; do
    PARENT_BAM=$OUTDIR/${PARENT}_GRCh38.bam
    PARENT_METH=$OUTDIR/${PARENT}_GRCh38_CpG.bed

    if [ -f "$PARENT_BAM" ] && [ ! -f "$PARENT_METH" ] && command -v modkit &>/dev/null; then
        modkit pileup "$PARENT_BAM" "$PARENT_METH" \
            --ref "$GRCH38" \
            --min-coverage 5 \
            --threads $THREADS \
            2>/dev/null &
    fi
done
wait

# Identify DMLs (differentially methylated loci)
FATHER_METH=$OUTDIR/Father_GRCh38_CpG.bed
MOTHER_METH=$OUTDIR/Mother_GRCh38_CpG.bed
DML_BED=$OUTDIR/dmr/DMLs.bed

if [ -f "$FATHER_METH" ] && [ -f "$MOTHER_METH" ] && [ ! -f "$DML_BED" ]; then
    python3 - <<PYEOF "$FATHER_METH" "$MOTHER_METH" "$DML_BED"
import sys

father_bed, mother_bed, out_bed = sys.argv[1:]
MIN_DIFF = 0.975  # 97.5% methylation difference threshold (paper)
MIN_READS = 5     # minimum informative reads per site

def load_meth(f):
    data = {}
    with open(f) as fh:
        for line in fh:
            p = line.strip().split('\t')
            if len(p) < 6: continue
            pos = (p[0], int(p[1]))
            try:
                coverage = int(p[4]) if p[4].isdigit() else 0
                meth_ratio = float(p[3]) / 100.0 if float(p[3]) > 1 else float(p[3])
                if coverage >= MIN_READS:
                    data[pos] = (meth_ratio, coverage)
            except: pass
    return data

father_data = load_meth(father_bed)
mother_data = load_meth(mother_bed)

dmls = []
for pos in father_data:
    if pos not in mother_data: continue
    f_meth, f_cov = father_data[pos]
    m_meth, m_cov = mother_data[pos]
    diff = abs(f_meth - m_meth)
    if diff >= MIN_DIFF:
        higher = 'father' if f_meth > m_meth else 'mother'
        dmls.append((*pos, diff, higher, f_meth, f_cov, m_meth, m_cov))

dmls.sort()
with open(out_bed, 'w') as f:
    f.write("chrom\tpos\tdiff\thigher_haplotype\tfather_meth\tfather_cov\tmother_meth\tmother_cov\n")
    for d in dmls:
        f.write('\t'.join(map(str, d)) + '\n')

print(f"  DMLs identified: {len(dmls)} (paper: 70,400)")
PYEOF
fi

# Cluster DMLs into DMRs
DMR_BED=$OUTDIR/dmr/DMRs.bed
if [ -f "$DML_BED" ] && [ ! -f "$DMR_BED" ]; then
    python3 - <<PYEOF "$DML_BED" "$DMR_BED"
import sys

dml_file, out_bed = sys.argv[1:]
MIN_DMLS = 5       # minimum DMLs per DMR
MAX_GAP = 1000     # max gap between DMLs within same DMR

with open(dml_file) as f:
    next(f)  # skip header
    dmls = []
    for line in f:
        p = line.strip().split('\t')
        if len(p) >= 4:
            dmls.append((p[0], int(p[1]), p[3]))  # chrom, pos, higher_haplotype

# Cluster nearby DMLs with consistent haplotype assignment
dmrs = []
if dmls:
    curr_chrom, curr_start, curr_end, curr_hap = dmls[0][0], dmls[0][1], dmls[0][1], dmls[0][2]
    curr_dmls = [dmls[0]]

    for chrom, pos, hap in dmls[1:]:
        if chrom == curr_chrom and pos - curr_end <= MAX_GAP and hap == curr_hap:
            curr_end = pos
            curr_dmls.append((chrom, pos, hap))
        else:
            if len(curr_dmls) >= MIN_DMLS:
                dmrs.append((curr_chrom, curr_start, curr_end, curr_hap, len(curr_dmls)))
            curr_chrom, curr_start, curr_end, curr_hap = chrom, pos, pos, hap
            curr_dmls = [(chrom, pos, hap)]

    if len(curr_dmls) >= MIN_DMLS:
        dmrs.append((curr_chrom, curr_start, curr_end, curr_hap, len(curr_dmls)))

with open(out_bed, 'w') as f:
    f.write("chrom\tstart\tend\thigher_methylation\tnum_DMLs\n")
    for dmr in dmrs:
        f.write('\t'.join(map(str, dmr)) + '\n')

print(f"  DMRs identified: {len(dmrs)} (paper: 968 autosomal DMRs)")
PYEOF
fi

# -------------------------------------------------------
# 5. Intersect DMRs with regulatory elements (promoters/first exons)
# Paper: 86.4% of DMRs overlapped promoters/enhancers
# -------------------------------------------------------
echo ""
echo "[5/5] DMR intersection with regulatory elements..."

PROMOTERS_BED=${PROMOTERS_BED:-~/refs/gencode_v48_promoters_first_exons.bed}
DMR_GENE_INTERSECT=$OUTDIR/dmr/DMRs_regulatory.bed

if [ -f "$DMR_BED" ] && [ -f "$PROMOTERS_BED" ] && \
   [ ! -f "$DMR_GENE_INTERSECT" ]; then
    bedtools intersect \
        -a "$DMR_BED" \
        -b "$PROMOTERS_BED" \
        -wa -wb \
        > "$DMR_GENE_INTERSECT"

    NDMRS=$(wc -l < "$DMR_BED")
    NDMRS_REG=$(cut -f1-5 "$DMR_GENE_INTERSECT" | sort -u | wc -l)
    PCT=$(awk "BEGIN {printf \"%.1f\", $NDMRS_REG * 100 / $NDMRS}")
    echo "  DMRs overlapping regulatory elements: $NDMRS_REG / $NDMRS (${PCT}%)"
    echo "  Paper: 86.4% of DMRs overlapped regulatory elements"
fi

echo ""
echo "=== Methylation Analysis Summary ==="
echo "Outputs in: $OUTDIR/"
echo ""
echo "Paper metrics:"
echo "  DMLs: 70,400 haplotype-specific differentially methylated loci"
echo "  DMRs: 968 autosomal differentially methylated regions"
echo "  86.4% of DMRs overlap regulatory elements"
echo "  53 candidate imprinting genes (known) in 596 DMR-regulated genes"
echo ""
echo "Pipeline complete."
echo "Finished: $(date)"
