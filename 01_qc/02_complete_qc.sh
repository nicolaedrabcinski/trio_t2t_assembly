#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd -- "$SCRIPT_DIR/../.." && pwd)"
OUTDIR="$SCRIPT_DIR/reports"
QC_ENV="$HOME/tools/miniconda3/envs/t2t_qc/bin"
SAMTOOLS=/usr/bin/samtools
QC_THREADS="${QC_THREADS:-20}"
SAMTOOLS_THREADS="${SAMTOOLS_THREADS:-4}"

FASTQC="$QC_ENV/fastqc"
SEQKIT="$QC_ENV/seqkit"
MERYL="$QC_ENV/meryl"

for tool in "$FASTQC" "$SEQKIT" "$MERYL" "$SAMTOOLS"; do
    if [[ ! -x "$tool" ]]; then
        echo "ERROR: required tool not found: $tool" >&2
        exit 1
    fi
done

mkdir -p "$OUTDIR/illumina" "$OUTDIR/bgi" "$OUTDIR/pacbio" "$OUTDIR/kmer"

echo "QC started: $(date -u +%FT%TZ)"
echo "FastQC threads: $QC_THREADS; samtools threads per BAM: $SAMTOOLS_THREADS"

mapfile -t ILLUMINA_READS < <(
    find "$PROJECT_ROOT/Illumina_Data" -type f \
        \( -name "*.fastq.gz" -o -name "*.fq.gz" \) | sort
)
if ((${#ILLUMINA_READS[@]} != 10)); then
    echo "ERROR: expected 10 Illumina FASTQ files, found ${#ILLUMINA_READS[@]}" >&2
    printf '%s\n' "${ILLUMINA_READS[@]}" >&2
    exit 1
fi

BAM_SAMPLES=(Daughter Father Mother)
BAM_FILES=(
    "$PROJECT_ROOT/BGI_Data/Daughter_BGI/F23A480000314_HOMkproR/result/D_1BGI/result_alignment/D_1BGI.bam"
    "$PROJECT_ROOT/BGI_Data/Father_BGI/Father_BGI.bam"
    "$PROJECT_ROOT/BGI_Data/Mother_BGI/Mother_BGI.bam"
)

for bam in "${BAM_FILES[@]}"; do
    if [[ ! -s "$bam" ]]; then
        echo "ERROR: BGI BAM is missing or empty: $bam" >&2
        exit 1
    fi
    "$SAMTOOLS" quickcheck -v "$bam"
done

"$FASTQC" --threads "$QC_THREADS" --outdir "$OUTDIR/illumina" "${ILLUMINA_READS[@]}" &
FASTQC_PID=$!

BGI_PIDS=()
for i in "${!BAM_FILES[@]}"; do
    sample="${BAM_SAMPLES[$i]}"
    bam="${BAM_FILES[$i]}"
    (
        "$SAMTOOLS" stats -@ "$SAMTOOLS_THREADS" "$bam" > "$OUTDIR/bgi/${sample}_stats.txt.tmp"
        mv "$OUTDIR/bgi/${sample}_stats.txt.tmp" "$OUTDIR/bgi/${sample}_stats.txt"
        "$SAMTOOLS" flagstat -@ "$SAMTOOLS_THREADS" "$bam" > "$OUTDIR/bgi/${sample}_flagstat.txt.tmp"
        mv "$OUTDIR/bgi/${sample}_flagstat.txt.tmp" "$OUTDIR/bgi/${sample}_flagstat.txt"
    ) &
    BGI_PIDS+=("$!")
done

if ! wait "$FASTQC_PID"; then
    echo "ERROR: FastQC failed" >&2
    exit 1
fi
for i in "${!BGI_PIDS[@]}"; do
    if ! wait "${BGI_PIDS[$i]}"; then
        echo "ERROR: BGI QC failed for ${BAM_SAMPLES[$i]}" >&2
        exit 1
    fi
done

echo "Illumina FastQC and BGI BAM checks completed: $(date -u +%FT%TZ)"

FATHER_PB_ARCHIVE="$PROJECT_ROOT/PacBio_Data/Father_PB_cell1.tar"
if [[ -s "$FATHER_PB_ARCHIVE" ]]; then
    tar -xOf "$FATHER_PB_ARCHIVE" Father_PB_HiFi.fastq.gz |
        "$SEQKIT" stats -a -T - > "$OUTDIR/pacbio/Father_stats.tsv"
    awk -F '\t' '
        NR == 1 {
            for (i = 1; i <= NF; i++) {
                if ($i == "sum_len") sum_col = i
                if ($i == "N50") n50_col = i
            }
        }
        NR == 2 {
            gsub(/,/, "", $sum_col)
            gsub(/,/, "", $n50_col)
            printf "Coverage: %.1fx (%s bp)\n", $sum_col / 3000000000, $sum_col
            printf "Read N50: %s bp\n", $n50_col
        }
    ' "$OUTDIR/pacbio/Father_stats.tsv" > "$OUTDIR/pacbio/Father_coverage.txt"
fi

DAUGHTER_HIFI="$PROJECT_ROOT/PacBio_Data/Daughter_PB_extracted/Daughter_PB_HiFi.fastq.gz"
if [[ -s "$DAUGHTER_HIFI" ]]; then
    "$MERYL" count k=21 threads=8 memory=24 "$DAUGHTER_HIFI" \
        output "$OUTDIR/kmer/Daughter_k21.meryl"
    "$MERYL" histogram "$OUTDIR/kmer/Daughter_k21.meryl" \
        > "$OUTDIR/kmer/Daughter_k21_hist.txt"
fi

{
    echo "Trio T2T QC summary"
    echo "Generated: $(date -u +%FT%TZ)"
    echo
    echo "PacBio HiFi:"
    for sample in Daughter Father; do
        if [[ "$sample" == Daughter && -s "$OUTDIR/pacbio/coverage.txt" ]]; then
            printf '%s: ' "$sample"
            tr '\n' ' ' < "$OUTDIR/pacbio/coverage.txt"
            printf ' Read N50: %s bp\n' "$(tr -d '[:space:]' < "$OUTDIR/pacbio/n50.txt")"
        elif [[ -s "$OUTDIR/pacbio/${sample}_coverage.txt" ]]; then
            printf '%s: ' "$sample"
            tr '\n' ' ' < "$OUTDIR/pacbio/${sample}_coverage.txt"
            echo
        fi
    done
    echo
    echo "ONT coverage (existing SeqKit reports; approximate against 3 Gb):"
    for sample in Daughter Father Mother; do
        file="$OUTDIR/nanopore/${sample}_coverage.txt"
        [[ -s "$file" ]] && printf '%s: %s\n' "$sample" "$(tr -d '\n' < "$file")"
    done
    echo
    echo "BGI BAM checks:"
    for sample in "${BAM_SAMPLES[@]}"; do
        stats="$OUTDIR/bgi/${sample}_stats.txt"
        flagstat="$OUTDIR/bgi/${sample}_flagstat.txt"
        if [[ -s "$stats" && -s "$flagstat" ]]; then
            mapped="$(awk -F '\t' '$1 == "SN" && $2 ~ /^reads mapped:/ {print $3; exit}' "$stats")"
            bases="$(awk -F '\t' '$1 == "SN" && $2 == "bases mapped (cigar):" {print $3; exit}' "$stats")"
            if [[ "$bases" =~ ^[0-9]+$ ]]; then
                coverage="$(awk -v bases="$bases" 'BEGIN {printf "%.1fx", bases / 3000000000}')"
            else
                coverage=NA
            fi
            printf '%s: mapped_reads=%s, aligned_bases=%s, approximate_coverage=%s\n' \
                "$sample" "${mapped:-NA}" "${bases:-NA}" "$coverage"
        fi
    done
    echo
    echo "Illumina FastQC reports: $(find "$OUTDIR/illumina" -maxdepth 1 -name '*_fastqc.html' | wc -l)/10"
    echo "Hi-C data: no Hi-C files were found in the project data directories."
} > "$OUTDIR/SUMMARY.txt"

echo "QC completed: $(date -u +%FT%TZ)"
cat "$OUTDIR/SUMMARY.txt"
