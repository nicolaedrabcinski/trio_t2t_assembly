#!/bin/bash
# Install all tools required for the T2T diploid trio assembly pipeline
# Paper: "A Complete Telomere-to-Telomere Diploid Reference Genome for South Asian Population"
# Tool versions from paper: Verkko v1.4.1, Hifiasm v0.19.6-r595, winnowmap2 v2.03,
#   Merqury v1.3, TGS-GapCloser v1.2.1, SPOA v4.1.4, RepeatMasker v4.1.5, etc.

set -euo pipefail

CONDA=$(which conda 2>/dev/null || echo "$HOME/tools/miniconda3/bin/conda")
eval "$($CONDA shell.bash hook)"

echo "=== T2T Trio Assembly - Tool Installation ==="
echo "Started: $(date)"

# ============================================================
# 1. ASSEMBLY ENVIRONMENT: verkko, hifiasm, LJA
# ============================================================
echo "[1/7] Creating assembly environment..."
conda create -y -n t2t_assembly -c conda-forge -c bioconda -c defaults \
    python=3.10 \
    verkko=1.4.1 \
    "hifiasm>=0.19.6" \
    minimap2=2.28 \
    samtools=1.18 \
    seqkit \
    meryl=1.4.1 \
    jellyfish \
    snakemake \
    2>/dev/null || echo "  assembly env may already exist, updating..."

# LJA (La Jolla Assembler) - for local reassembly
conda run -n t2t_assembly bash -c "
    if ! command -v lja &>/dev/null; then
        git clone https://github.com/AntonBankevich/LJA.git /tmp/LJA 2>/dev/null
        cd /tmp/LJA && mkdir -p build && cd build && cmake .. -DCMAKE_BUILD_TYPE=Release && make -j4
        cp /tmp/LJA/build/bin/lja \$CONDA_PREFIX/bin/
        echo 'LJA installed'
    fi
" 2>/dev/null || echo "  LJA: manual install may be needed"

# ============================================================
# 2. SCAFFOLDING ENVIRONMENT: 3D-DNA, HERRO
# ============================================================
echo "[2/7] Creating scaffolding environment..."
conda create -y -n t2t_scaffold -c conda-forge -c bioconda -c defaults \
    python=3.9 \
    minimap2=2.28 \
    samtools=1.18 \
    bwa \
    bedtools \
    bcftools \
    parallel \
    2>/dev/null || echo "  scaffold env may already exist"

# 3D-DNA
conda run -n t2t_scaffold bash -c "
    if ! command -v 3d-dna &>/dev/null; then
        git clone https://github.com/aidenlab/3d-dna.git \$CONDA_PREFIX/share/3d-dna 2>/dev/null
        ln -sf \$CONDA_PREFIX/share/3d-dna/3d-dna.sh \$CONDA_PREFIX/bin/3d-dna
        echo '3D-DNA installed'
    fi
" 2>/dev/null || echo "  3D-DNA: manual install may be needed"

# TGS-GapCloser v1.2.1
conda run -n t2t_scaffold bash -c "
    if ! command -v TGS-GapCloser.sh &>/dev/null; then
        wget -q https://github.com/BGI-Qingdao/TGS-GapCloser/releases/download/v1.2.1/TGS-GapCloser_v1.2.1.tar.gz -O /tmp/tgsgapcloser.tar.gz
        tar -xzf /tmp/tgsgapcloser.tar.gz -C \$CONDA_PREFIX/share/
        ln -sf \$CONDA_PREFIX/share/TGS-GapCloser/TGS-GapCloser.sh \$CONDA_PREFIX/bin/TGS-GapCloser.sh
        echo 'TGS-GapCloser installed'
    fi
" 2>/dev/null || echo "  TGS-GapCloser: manual install may be needed"

# SPOA v4.1.4 (for telomere patching/consensus)
conda create -y -n t2t_scaffold --no-update-deps -c bioconda spoa 2>/dev/null || \
conda run -n t2t_scaffold bash -c "
    if ! command -v spoa &>/dev/null; then
        conda install -y -c bioconda spoa
    fi
" 2>/dev/null || echo "  SPOA: manual install may be needed"

# Tel_Sequences (telomere detection)
conda run -n t2t_scaffold bash -c "
    if ! command -v tidk &>/dev/null; then
        conda install -y -c bioconda tidk
    fi
" 2>/dev/null || echo "  tidk: install for telomere detection"

# ============================================================
# 3. POLISHING ENVIRONMENT: winnowmap2, BWA, DeepVariant tools
# ============================================================
echo "[3/7] Creating polishing environment..."
conda create -y -n t2t_polish -c conda-forge -c bioconda -c defaults \
    python=3.10 \
    winnowmap=2.03 \
    bwa-mem2 \
    samtools=1.18 \
    bcftools=1.18 \
    bedtools \
    sniffles=2.2 \
    minimap2=2.28 \
    merfin \
    2>/dev/null || echo "  polish env may already exist"

# Sniffles2 v2.2 (SV calling from long reads)
conda run -n t2t_polish bash -c "
    if ! command -v sniffles &>/dev/null; then
        pip install sniffles==2.2 2>/dev/null
    fi
" 2>/dev/null || echo "  Sniffles2: install separately"

# Jasmine + Iris for SV merging (v1.0.5 / v1.1.5)
conda run -n t2t_polish bash -c "
    if ! command -v jasmine &>/dev/null; then
        conda install -y -c bioconda jasmine
    fi
" 2>/dev/null || echo "  Jasmine: install separately"

# ============================================================
# 4. QC/EVALUATION ENVIRONMENT: Merqury, CRAQ, Inspector, Flagger
# ============================================================
echo "[4/7] Creating QC environment..."
conda create -y -n t2t_eval -c conda-forge -c bioconda -c defaults \
    python=3.10 \
    r-base \
    merqury \
    meryl=1.4.1 \
    samtools=1.18 \
    minimap2=2.28 \
    seqkit \
    inspector \
    2>/dev/null || echo "  eval env may already exist"

# Flagger v0.3.3 (coverage-based error detection)
conda run -n t2t_eval bash -c "
    if ! command -v flagger &>/dev/null; then
        pip install flagger==0.3.3 2>/dev/null || \
        git clone https://github.com/mobinasri/flagger.git /tmp/flagger 2>/dev/null
        echo 'Flagger: check /tmp/flagger'
    fi
" 2>/dev/null || echo "  Flagger: manual install may be needed"

# GCI v1.0 (continuity inspector)
conda run -n t2t_eval bash -c "
    if ! command -v gci &>/dev/null; then
        git clone https://github.com/bioinfomaticsCSU/GCI.git /tmp/GCI 2>/dev/null
        echo 'GCI: check /tmp/GCI'
    fi
" 2>/dev/null || echo "  GCI: manual install"

# ============================================================
# 5. ANNOTATION ENVIRONMENT: RepeatMasker, liftOver, liftoff, Bambu
# ============================================================
echo "[5/7] Creating annotation environment..."
conda create -y -n t2t_annotate -c conda-forge -c bioconda -c defaults \
    python=3.10 \
    r-base \
    repeatmasker=4.1.5 \
    liftoff=1.6.3 \
    minimap2=2.28 \
    samtools=1.18 \
    ucsc-liftover \
    paf2chain \
    2>/dev/null || echo "  annotate env may already exist"

# Bambu v3.10.1 (R package for long-read RNA-seq transcript discovery)
conda run -n t2t_annotate Rscript -e "
    if (!requireNamespace('bambu', quietly=TRUE)) {
        if (!requireNamespace('BiocManager', quietly=TRUE)) install.packages('BiocManager')
        BiocManager::install('bambu', ask=FALSE)
    }
" 2>/dev/null || echo "  Bambu: install in R separately"

# Hum-AS-HMMER (alpha-satellite HOR annotation)
conda run -n t2t_annotate bash -c "
    if ! command -v hmmer &>/dev/null; then
        conda install -y -c bioconda hmmer
    fi
    if [ ! -d \$CONDA_PREFIX/share/HumAS-HMMER ]; then
        git clone https://github.com/fedorrik/HumAS-HMMER_for_AnVIL.git \$CONDA_PREFIX/share/HumAS-HMMER 2>/dev/null
    fi
" 2>/dev/null || echo "  Hum-AS-HMMER: manual install"

# stv (centromeric SV prediction, ref 87 in paper)
conda run -n t2t_annotate bash -c "
    if ! command -v stv &>/dev/null; then
        git clone https://github.com/fedorrik/stv.git /tmp/stv 2>/dev/null
    fi
" 2>/dev/null || echo "  stv: manual install"

# ============================================================
# 6. SV ANALYSIS ENVIRONMENT: Syri, svim-asm, Jasmine
# ============================================================
echo "[6/7] Creating SV analysis environment..."
conda create -y -n t2t_sv -c conda-forge -c bioconda -c defaults \
    python=3.10 \
    syri=1.6.3 \
    svim-asm=1.0.3 \
    minimap2=2.28 \
    samtools=1.18 \
    jasmine \
    nucmer \
    2>/dev/null || echo "  SV env may already exist"

# ============================================================
# 7. METHYLATION ENVIRONMENT: modkit, pb-CpG-tools
# ============================================================
echo "[7/7] Creating methylation environment..."
conda create -y -n t2t_methylation -c conda-forge -c bioconda -c defaults \
    python=3.10 \
    minimap2=2.28 \
    samtools=1.18 \
    bedtools \
    modkit \
    2>/dev/null || echo "  methylation env may already exist"

# pb-CpG-tools (PacBio HiFi methylation)
conda run -n t2t_methylation bash -c "
    if ! command -v aligned_bam_to_cpg_scores &>/dev/null; then
        pip install pb-cpg-tools 2>/dev/null || \
        conda install -y -c bioconda pb-cpg-tools 2>/dev/null
    fi
" 2>/dev/null || echo "  pb-CpG-tools: manual install"

# HERRO (ONT ultra-long read correction)
conda run -n t2t_assembly bash -c "
    if ! command -v herro &>/dev/null; then
        pip install herro 2>/dev/null || echo 'HERRO: install from https://github.com/lbcb-sci/herro'
    fi
" 2>/dev/null || echo "  HERRO: install separately (needs GPU)"

echo ""
echo "=== Installation Complete ==="
echo "Environments created:"
echo "  t2t_assembly   - Verkko, Hifiasm, LJA, Meryl"
echo "  t2t_scaffold   - 3D-DNA, TGS-GapCloser, SPOA, BWA"
echo "  t2t_polish     - winnowmap2, BWA-MEM2, Sniffles2, Jasmine, merfin"
echo "  t2t_eval       - Merqury, Inspector, Flagger, GCI"
echo "  t2t_annotate   - RepeatMasker, liftoff, liftOver, Bambu, Hum-AS-HMMER"
echo "  t2t_sv         - Syri, svim-asm, nucmer, Jasmine"
echo "  t2t_methylation - modkit, pb-CpG-tools"
echo ""
echo "NOTE: DeepVariant must be installed separately via Docker/Singularity:"
echo "  singularity pull deepvariant_1.6.1.sif docker://google/deepvariant:1.6.1"
echo ""
echo "Finished: $(date)"
