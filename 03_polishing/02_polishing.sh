#!/bin/bash
# Step 8: Automated polishing (2 rounds)
# Paper method: "two rounds of automated polishing using the T2T polishing pipeline,
#   followed by one round of manual curation"
#
# Per round:
#   1. SNV+indel calling: DeepVariant v1.6.1 (HYBRID_PACBIO_ILLUMINA mode for
#      merged HiFi+short reads; ONT_R104 mode for duplex reads)
#      Ultra-long reads: PEPPER-Margin-DeepVariant v0.8
#   2. SV calling: Sniffles2 v2.2 → refined with Iris v1.0.5 → merged with Jasmine
#   3. Variant filtering: merfin v1.0 (k-mer-based filtering)
#   4. Apply variants: bcftools v1.10.2 consensus
#
# DeepVariant requires Docker/Singularity (GPU recommended)

set -euo pipefail

eval "$(~/tools/miniconda3/bin/conda shell.bash hook)"
conda activate t2t_polish

THREADS=${THREADS:-32}
WORKDIR=~/trio_t2t
POLDIR=$WORKDIR/03_polishing
BINDIR=$POLDIR/read_bins
OUTDIR=$POLDIR/polished
KMERDIR=$WORKDIR/02_assembly/combined/kmer_dbs
mkdir -p $OUTDIR/{round1,round2}/{pat,mat}

# Assembly inputs (post telomere patching)
PAT_ASM=$WORKDIR/02_assembly/combined/telomere_patching/pat/pat_telomere_patched.fa
MAT_ASM=$WORKDIR/02_assembly/combined/telomere_patching/mat/mat_telomere_patched.fa

# DeepVariant Singularity image (must be obtained separately)
DV_SIF=${DV_SIF:-~/tools/deepvariant_1.6.1.sif}
PMDV_SIF=${PMDV_SIF:-~/tools/pepper_deepvariant_r0.8.sif}

echo "=== Automated Polishing (2 Rounds) ==="
echo "Started: $(date)"

polish_haplotype() {
    local ROUND=$1
    local HAP=$2
    local ASM_IN=$3
    local ASM_OUT=$4
    local ROUNDDIR=$OUTDIR/round${ROUND}/$HAP

    mkdir -p $ROUNDDIR/{deepvariant,sniffles,merfin}

    echo ""
    echo "--- Round $ROUND: $HAP haplotype ---"

    # Input BAMs
    MERGED_BAM=$BINDIR/$HAP/${HAP}_merged_for_polish.sorted.bam
    ONT_BAM=$BINDIR/$HAP/ont/ont_${HAP}.bam

    # -------------------------------------------
    # A. SNV + small indel calling with DeepVariant
    # -------------------------------------------
    DV_VCF=$ROUNDDIR/deepvariant/variants.vcf.gz

    if [ ! -f "$DV_VCF" ]; then
        echo "  DeepVariant (HYBRID_PACBIO_ILLUMINA)..."
        if [ -f "$DV_SIF" ]; then
            singularity exec --bind /home \
                "$DV_SIF" \
                /opt/deepvariant/bin/run_deepvariant \
                --model_type=HYBRID_PACBIO_ILLUMINA \
                --ref="$ASM_IN" \
                --reads="$MERGED_BAM" \
                --output_vcf="$ROUNDDIR/deepvariant/variants.vcf" \
                --output_gvcf="$ROUNDDIR/deepvariant/variants.gvcf" \
                --num_shards=$THREADS \
                --regions_padding=0
            bgzip "$ROUNDDIR/deepvariant/variants.vcf"
            tabix -p vcf "$DV_VCF"
        else
            echo "  WARNING: DeepVariant SIF not found at $DV_SIF"
            echo "  Pull with: singularity pull $DV_SIF docker://google/deepvariant:1.6.1"
        fi
    fi

    # DeepVariant for ONT duplex reads (ONT_R104 mode)
    DV_ONT_VCF=$ROUNDDIR/deepvariant/variants_ont.vcf.gz
    if [ ! -f "$DV_ONT_VCF" ] && [ -f "$ONT_BAM" ] && [ -f "$DV_SIF" ]; then
        echo "  DeepVariant (ONT_R104)..."
        singularity exec --bind /home \
            "$DV_SIF" \
            /opt/deepvariant/bin/run_deepvariant \
            --model_type=ONT_R104 \
            --ref="$ASM_IN" \
            --reads="$ONT_BAM" \
            --output_vcf="$ROUNDDIR/deepvariant/variants_ont.vcf" \
            --num_shards=$THREADS
        bgzip "$ROUNDDIR/deepvariant/variants_ont.vcf"
        tabix -p vcf "$DV_ONT_VCF"
    fi

    # -------------------------------------------
    # B. SV calling with Sniffles2
    # -------------------------------------------
    SNIFFLES_VCF=$ROUNDDIR/sniffles/svs.vcf.gz

    if [ ! -f "$SNIFFLES_VCF" ] && [ -f "$ONT_BAM" ]; then
        echo "  Sniffles2 SV calling..."
        sniffles \
            --input "$ONT_BAM" \
            --reference "$ASM_IN" \
            --vcf "$ROUNDDIR/sniffles/svs.vcf" \
            --threads $THREADS \
            --minsvlen 50
        bgzip "$ROUNDDIR/sniffles/svs.vcf"
        tabix -p vcf "$SNIFFLES_VCF"
    fi

    # Refine SVs with Iris (fills in sequence for insertions)
    IRIS_VCF=$ROUNDDIR/sniffles/svs_iris.vcf.gz
    if [ ! -f "$IRIS_VCF" ] && [ -f "$SNIFFLES_VCF" ] && command -v iris &>/dev/null; then
        echo "  Iris SV refinement..."
        iris \
            genome_in="$ASM_IN" \
            reads_in="$ONT_BAM" \
            vcf_in="$SNIFFLES_VCF" \
            vcf_out="$ROUNDDIR/sniffles/svs_iris.vcf" \
            --threads $THREADS
        bgzip "$ROUNDDIR/sniffles/svs_iris.vcf"
        tabix -p vcf "$IRIS_VCF"
    fi

    # Merge SVs with Jasmine
    JASMINE_VCF=$ROUNDDIR/sniffles/svs_merged.vcf.gz
    if [ ! -f "$JASMINE_VCF" ]; then
        INPUT_VCF=${IRIS_VCF:-$SNIFFLES_VCF}
        if [ -f "$INPUT_VCF" ]; then
            echo "  Jasmine SV merging..."
            jasmine \
                file_list=<(echo "$INPUT_VCF") \
                out_file="$ROUNDDIR/sniffles/svs_merged.vcf" \
                genome_file="$ASM_IN" \
                max_dist=1000 \
                min_support=1 \
                --ignore_strand \
                threads=$THREADS
            bgzip "$ROUNDDIR/sniffles/svs_merged.vcf"
            tabix -p vcf "$JASMINE_VCF"
        fi
    fi

    # -------------------------------------------
    # C. Merge SNV/indel and SV VCFs
    # -------------------------------------------
    MERGED_VCF=$ROUNDDIR/variants_all.vcf.gz

    if [ ! -f "$MERGED_VCF" ]; then
        echo "  Merging variant VCFs..."
        INPUT_VCFS=()
        [ -f "$DV_VCF" ] && INPUT_VCFS+=("$DV_VCF")
        [ -f "$DV_ONT_VCF" ] && INPUT_VCFS+=("$DV_ONT_VCF")
        [ -f "$JASMINE_VCF" ] && INPUT_VCFS+=("$JASMINE_VCF")

        if [ ${#INPUT_VCFS[@]} -gt 0 ]; then
            bcftools concat -a -D "${INPUT_VCFS[@]}" \
            | bcftools sort \
            | bgzip > "$MERGED_VCF"
            tabix -p vcf "$MERGED_VCF"
        fi
    fi

    # -------------------------------------------
    # D. Filter variants with merfin (k-mer validation)
    # Paper: merfin v1.0 used to filter variants before applying to assembly
    # -------------------------------------------
    FILTERED_VCF=$ROUNDDIR/merfin/variants_filtered.vcf.gz
    DAUGHTER_KMERS=$KMERDIR/daughter_k21.meryl

    if [ ! -f "$FILTERED_VCF" ] && [ -f "$MERGED_VCF" ] && [ -d "$DAUGHTER_KMERS" ]; then
        echo "  Merfin variant filtering..."
        mkdir -p $ROUNDDIR/merfin
        merfin \
            -polish \
            -sequence "$ASM_IN" \
            -readmers "$DAUGHTER_KMERS" \
            -vcf "$MERGED_VCF" \
            -output "$ROUNDDIR/merfin/variants_filtered" \
            -threads $THREADS
        bgzip "$ROUNDDIR/merfin/variants_filtered.vcf" 2>/dev/null || true
        [ -f "$ROUNDDIR/merfin/variants_filtered.vcf.gz" ] && \
            tabix -p vcf "$ROUNDDIR/merfin/variants_filtered.vcf.gz"
    fi

    # -------------------------------------------
    # E. Apply variants to assembly with bcftools consensus
    # Paper: bcftools v1.10.2
    # -------------------------------------------
    APPLY_VCF=${FILTERED_VCF:-$MERGED_VCF}

    if [ -f "$APPLY_VCF" ] && [ ! -f "$ASM_OUT" ]; then
        echo "  Applying variants (bcftools consensus)..."
        samtools faidx "$ASM_IN"
        bcftools consensus \
            -f "$ASM_IN" \
            "$APPLY_VCF" \
            > "$ASM_OUT"
        samtools faidx "$ASM_OUT"
        echo "  Polished assembly: $ASM_OUT"
    fi
}

# -------------------------------------------------------
# Run 2 rounds of polishing for each haplotype
# -------------------------------------------------------
echo ""
echo "=== Round 1 Polishing ==="
polish_haplotype 1 pat "$PAT_ASM" "$OUTDIR/round1/pat/pat_polished_r1.fa"
polish_haplotype 1 mat "$MAT_ASM" "$OUTDIR/round1/mat/mat_polished_r1.fa"

echo ""
echo "=== Round 2 Polishing ==="
polish_haplotype 2 pat "$OUTDIR/round1/pat/pat_polished_r1.fa" "$OUTDIR/round2/pat/pat_polished_r2.fa"
polish_haplotype 2 mat "$OUTDIR/round1/mat/mat_polished_r1.fa" "$OUTDIR/round2/mat/mat_polished_r2.fa"

echo ""
echo "=== Polishing Summary ==="
for HAP in pat mat; do
    FA=$OUTDIR/round2/$HAP/${HAP}_polished_r2.fa
    if [ -f "$FA" ]; then
        echo "--- $HAP (round 2) ---"
        seqkit stats -a "$FA" 2>/dev/null
    fi
done

echo ""
echo "NOTE: After round 2, perform manual curation in IGV v2.15.2:"
echo "  - Review coverage-bias and clipped-read regions"
echo "  - Annotate and patch platform-specific errors"
echo "  - Then run round 3 polishing using ultra-long corrected assemblies"
echo ""
echo "Next step: 03_assembly_qc.sh"
echo "Finished: $(date)"
