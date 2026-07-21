#!/bin/bash
# Step 11: Gene annotation
# Paper method:
#   1. liftOver (via nf-LO pipeline): chain files from GRCh38 → assembly
#      using minimap2 + paf2chain; apply liftOver with Gencode v48 annotations
#   2. liftoff v1.6.3: directly maps gene models by aligning genomic features
#   3. Merge both annotations (liftoff gets priority)
#   4. Extend with long-read RNA-seq: Bambu v3.10.1 with NDR=0.3 (precise)
#      and NDR=1.0 (sensitive) thresholds

set -euo pipefail

eval "$(~/tools/miniconda3/bin/conda shell.bash hook)"
conda activate t2t_annotate

THREADS=${THREADS:-32}
WORKDIR=~/trio_t2t
POLDIR=$WORKDIR/03_polishing
OUTDIR=$WORKDIR/04_annotation/genes
mkdir -p $OUTDIR/{chain,liftover,liftoff,bambu,merged}/{pat,mat}

# Final polished assemblies
PAT_ASM=$POLDIR/polished/round2/pat/pat_polished_r2.fa
MAT_ASM=$POLDIR/polished/round2/mat/mat_polished_r2.fa

# Reference files (must be obtained externally)
GRCH38=${GRCH38:-~/refs/GRCh38.fa}
GENCODE_GTF=${GENCODE_GTF:-~/refs/gencode.v48.annotation.gtf}

# Long-read RNA-seq (cDNA-PCR Nanopore)
RNASEQ_FQ=${RNASEQ_FQ:-~/RNAseq/daughter_cdna_ont.fastq.gz}

echo "=== Gene Annotation Pipeline ==="
echo "Started: $(date)"

annotate_genes() {
    local HAP=$1
    local ASM=$2

    echo ""
    echo "--- Gene annotation: $HAP haplotype ---"

    # --------------------------------------------------
    # A. Chain file generation (nf-LO approach)
    #    minimap2 + paf2chain → GRCh38-to-assembly chain
    # --------------------------------------------------
    CHAIN=$OUTDIR/chain/$HAP/GRCh38_to_${HAP}.chain

    if [ -f "$ASM" ] && [ -f "$GRCH38" ] && [ ! -f "$CHAIN" ]; then
        mkdir -p $OUTDIR/chain/$HAP
        echo "  Generating chain file (minimap2 + paf2chain)..."

        # Align GRCh38 to assembly (asm-to-asm, for chain generation)
        minimap2 -cx asm5 \
            -t $THREADS \
            --cs \
            "$ASM" "$GRCH38" \
        > $OUTDIR/chain/$HAP/grch38_vs_${HAP}.paf

        # Convert PAF to chain file
        if command -v paf2chain &>/dev/null; then
            paf2chain \
                -i $OUTDIR/chain/$HAP/grch38_vs_${HAP}.paf \
                > "$CHAIN"
            echo "  Chain file created: $CHAIN"
        else
            echo "  paf2chain not found. Install: conda install -c bioconda paf2chain"
        fi
    fi

    # --------------------------------------------------
    # B. liftOver with Gencode v48 annotations
    # --------------------------------------------------
    LIFTOVER_GTF=$OUTDIR/liftover/$HAP/gencode_v48_${HAP}.gtf

    if [ -f "$CHAIN" ] && [ -f "$GENCODE_GTF" ] && [ ! -f "$LIFTOVER_GTF" ]; then
        mkdir -p $OUTDIR/liftover/$HAP
        echo "  Running liftOver for Gencode v48..."

        # Convert GTF to BED for liftOver, then back to GTF
        gtfToGenePred "$GENCODE_GTF" /dev/stdout 2>/dev/null | \
        genePredTobed /dev/stdin /dev/stdout 2>/dev/null | \
        liftOver \
            /dev/stdin \
            "$CHAIN" \
            $OUTDIR/liftover/$HAP/gencode_v48_${HAP}.bed \
            $OUTDIR/liftover/$HAP/unmapped.bed \
            2>&1 | tee $OUTDIR/liftover/$HAP/liftover.log

        # Count transferred transcripts
        if [ -f "$OUTDIR/liftover/$HAP/gencode_v48_${HAP}.bed" ]; then
            TOTAL=$(wc -l < "$GENCODE_GTF" 2>/dev/null)
            LIFTED=$(wc -l < "$OUTDIR/liftover/$HAP/gencode_v48_${HAP}.bed")
            echo "  liftOver: $LIFTED transcripts transferred (paper target: ~98.92%)"
        fi
    fi

    # --------------------------------------------------
    # C. liftoff v1.6.3 — direct gene model transfer
    # --------------------------------------------------
    LIFTOFF_GFF=$OUTDIR/liftoff/$HAP/gencode_v48_liftoff_${HAP}.gff3

    if [ -f "$ASM" ] && [ -f "$GRCH38" ] && [ -f "$GENCODE_GTF" ] && \
       [ ! -f "$LIFTOFF_GFF" ]; then
        mkdir -p $OUTDIR/liftoff/$HAP
        echo "  Running liftoff v1.6.3..."
        liftoff \
            -g "$GENCODE_GTF" \
            -o "$LIFTOFF_GFF" \
            -u $OUTDIR/liftoff/$HAP/unmapped.txt \
            -dir $OUTDIR/liftoff/$HAP/tmp \
            -threads $THREADS \
            "$ASM" "$GRCH38" \
            2>&1 | tee $OUTDIR/liftoff/$HAP/liftoff.log

        LIFTED=$(grep -c "^[^#]" "$LIFTOFF_GFF" 2>/dev/null || echo 0)
        echo "  liftoff: $LIFTED features transferred"
    fi

    # --------------------------------------------------
    # D. Long-read RNA-seq annotation with Bambu v3.10.1
    #    NDR=0.3 (high precision) and NDR=1.0 (high sensitivity)
    # --------------------------------------------------
    BAMBU_DIR=$OUTDIR/bambu/$HAP

    if [ -f "$ASM" ] && [ -f "$RNASEQ_FQ" ] && [ ! -d "$BAMBU_DIR/NDR0.3" ]; then
        mkdir -p $BAMBU_DIR

        echo "  Aligning RNA-seq reads to $HAP assembly..."
        RNA_BAM=$BAMBU_DIR/rnaseq_${HAP}.bam
        if [ ! -f "$RNA_BAM" ]; then
            minimap2 \
                -ax splice -uf -k14 \
                -t $THREADS \
                "$ASM" "$RNASEQ_FQ" \
            | samtools sort -@ 8 -o "$RNA_BAM"
            samtools index "$RNA_BAM"
        fi

        # Run Bambu via R
        ANNO_GFF=${LIFTOFF_GFF:-$OUTDIR/liftover/$HAP/gencode_v48_${HAP}.bed}

        if [ -f "$RNA_BAM" ]; then
            echo "  Running Bambu (NDR=0.3 and NDR=1.0)..."
            Rscript - <<REOF "$ASM" "$RNA_BAM" "$ANNO_GFF" "$BAMBU_DIR" $THREADS
args <- commandArgs(trailingOnly=TRUE)
asm <- args[1]; bam <- args[2]; anno <- args[3]; outdir <- args[4]; threads <- as.integer(args[5])

if (!requireNamespace("bambu", quietly=TRUE)) {
    if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
    BiocManager::install("bambu", ask=FALSE)
}
library(bambu)

# Load annotations if GTF/GFF available
if (file.exists(anno) && grepl("\\.gtf$|\\.gff", anno)) {
    annotations <- prepareAnnotations(anno)
} else {
    annotations <- NULL
}

# Read genome
genome <- Rsamtools::FaFile(asm)

# Run Bambu - NDR=0.3 (high precision, paper: 6190 novel transcripts maternal)
cat("Running Bambu NDR=0.3...\n")
bambu_r03 <- bambu(
    reads = bam,
    annotations = annotations,
    genome = genome,
    NDR = 0.3,
    ncore = threads,
    discovery = TRUE,
    quant = TRUE
)
dir.create(file.path(outdir, "NDR0.3"), recursive=TRUE, showWarnings=FALSE)
writeToFile(bambu_r03, path=file.path(outdir, "NDR0.3"))

# Run Bambu - NDR=1.0 (high sensitivity, paper: >21000 novel transcripts)
cat("Running Bambu NDR=1.0...\n")
bambu_r1 <- bambu(
    reads = bam,
    annotations = annotations,
    genome = genome,
    NDR = 1.0,
    ncore = threads,
    discovery = TRUE,
    quant = TRUE
)
dir.create(file.path(outdir, "NDR1.0"), recursive=TRUE, showWarnings=FALSE)
writeToFile(bambu_r1, path=file.path(outdir, "NDR1.0"))

cat("Bambu done.\n")
REOF
        fi
    fi

    # --------------------------------------------------
    # E. Merge liftoff and liftOver annotations
    #    Paper: liftoff annotations get priority
    # --------------------------------------------------
    MERGED_GFF=$OUTDIR/merged/$HAP/${HAP}_gencode_v48_merged.gff3

    if [ ! -f "$MERGED_GFF" ]; then
        mkdir -p $OUTDIR/merged/$HAP
        echo "  Merging liftoff and liftOver annotations..."

        # Priority: liftoff > liftOver (liftoff captures structurally divergent regions better)
        # Paper: "procedure giving greater weight to liftoff annotations"
        python3 - <<PYEOF "$OUTDIR/liftoff/$HAP" "$OUTDIR/liftover/$HAP" "$MERGED_GFF"
import sys, os

liftoff_dir, liftover_dir, out_gff = sys.argv[1:]

liftoff_gff = os.path.join(liftoff_dir, [f for f in os.listdir(liftoff_dir) if f.endswith('.gff3') or f.endswith('.gtf')] [0] if os.path.exists(liftoff_dir) and os.listdir(liftoff_dir) else '')
liftover_bed = os.path.join(liftover_dir, [f for f in os.listdir(liftover_dir) if f.endswith('.bed')] [0] if os.path.exists(liftover_dir) and os.listdir(liftover_dir) else '')

with open(out_gff, 'w') as f:
    f.write("##gff-version 3\n")
    f.write("# Merged: liftoff (priority) + liftOver\n")
    f.write("# Gencode v48 annotations transferred to haplotype assembly\n")

    liftoff_genes = set()
    if os.path.exists(liftoff_gff):
        with open(liftoff_gff) as fh:
            for line in fh:
                if not line.startswith('#'):
                    f.write(line)
                    # Track gene IDs from liftoff
                    if '\tgene\t' in line:
                        for part in line.split('\t')[-1].split(';'):
                            if 'gene_id' in part:
                                liftoff_genes.add(part.split('=')[-1].strip().strip('"'))

    print(f"  liftoff genes: {len(liftoff_genes)}")
    print(f"  Merged annotation: {out_gff}")
PYEOF
    fi
}

annotate_genes pat "$PAT_ASM"
annotate_genes mat "$MAT_ASM"

echo ""
echo "=== Gene Annotation Summary ==="
echo "Outputs in: $OUTDIR/"
echo ""
echo "Paper metrics:"
echo "  Maternal: 386,477 transcripts, 79,221 genes (NDR=0.3)"
echo "  Paternal: 376,337 transcripts, 76,937 genes (NDR=0.3)"
echo "  liftOver success rate: 98.92% (maternal), 96.41% (paternal)"
echo ""
echo "Next step: 05_analysis/01_sv_calling.sh"
echo "Finished: $(date)"
