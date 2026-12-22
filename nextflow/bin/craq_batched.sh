#!/usr/bin/env bash
# CRAQ run in batches of whole contigs, one batch at a time, to bound disk use.
#
# CRAQ writes a per-base depth table for each read type (`samtools depth -a`, ~38 B/bp) plus a
# filtered copy of each BAM. On a 3.1 Gb haplotype that is ~490 GB at once. CRAQ has no
# genome-wide statistic (average coverages are fixed options), so contigs are scored
# independently and a batch of whole contigs gives the same per-contig results as the full run.
# Only the "Genome" row of out_final.Report depends on all contigs: it is recomputed here with
# CRAQ's own formulas (final_short_report_minlen.pl, intergrate_uncertain.pl).
#
# usage: craq_batched.sh <assembly.fa> <hifi.bam> <short.bam> <threads> <batch_bp> <outdir> [craq options]
# output: <outdir>/runAQI_out/{out_final.Report,out_regional.Report,out_regional.AQI.bdg,locER_out/,strER_out/}
#         <outdir>/batches/batch<N>.{list,final.Report,log}
set -euo pipefail

asm=$1 hifi=$2 short=$3 threads=$4 batch_bp=$5 out=$6
shift 6

[[ -s ${asm}.fai ]] || samtools faidx "$asm"
aqi=$out/runAQI_out
mkdir -p "$out/batches" "$aqi/locER_out" "$aqi/strER_out"
: > "$aqi/chroms.Report"

# Greedy batches in .fai order: a new batch starts when the next contig would exceed batch_bp
awk -v B="$batch_bp" -v d="$out/batches" '
    { if (n == 0 || (s > 0 && s + $2 > B)) { n++; s = 0 } s += $2; print $1 > (d "/batch" n ".list") }
' "${asm}.fai"

# BAM restricted to the batch contigs, header reduced to them; mates on other contigs become "*"
subset_bam() {
    local bam=$1 list=$2 dst=$3
    samtools view -h -@ 4 "$bam" $(cat "$list") \
    | awk -F'\t' -v OFS='\t' -v L="$list" '
        BEGIN { while ((getline c < L) > 0) keep[c] = 1 }
        /^@SQ/ { split($2, a, ":"); if (a[2] in keep) print; next }
        /^@/   { print; next }
        { if ($7 != "=" && $7 != "*" && !($7 in keep)) { $7 = "*"; $8 = 0 } print }' \
    | samtools view -b -@ 4 -o "$dst"
    samtools index "$dst"
}

for list in $(ls "$out"/batches/batch*.list | sort -V); do
    b=$(basename "$list" .list)
    w=$out/work_$b
    rm -rf "$w"; mkdir -p "$w"
    samtools faidx "$asm" -r "$list" -o "$w/asm.fa"
    subset_bam "$hifi"  "$list" "$w/hifi.bam"
    subset_bam "$short" "$list" "$w/short.bam"
    (cd "$w" && craq -g asm.fa -sms hifi.bam -ngs short.bam -t "$threads" -D craq_out "$@") > "$out/batches/$b.log" 2>&1
    r=$w/craq_out/runAQI_out
    [[ -s $r/out_final.Report ]] || { echo "CRAQ failed on $b, see $out/batches/$b.log" >&2; exit 1; }

    cp "$r/out_final.Report" "$out/batches/$b.final.Report"
    awk -F'\t' '$1 != "Genome" && $1 !~ /^#/ && $1 != "Short Report:"' "$r/out_final.Report" >> "$aqi/chroms.Report"
    if [[ ! -e $aqi/out_regional.Report ]]; then head -n 1 "$r/out_regional.Report" > "$aqi/out_regional.Report"; fi
    tail -n +2 "$r/out_regional.Report" >> "$aqi/out_regional.Report"
    cat "$r/out_regional.AQI.bdg" >> "$aqi/out_regional.AQI.bdg"
    for sub in locER_out strER_out; do
        for f in "$r/$sub"/*; do cat "$f" >> "$aqi/$sub/$(basename "$f")"; done
    done
    rm -rf "$w"
done

# Genome row. Per contig (size L): CRAQ prints Covered.Rate as eff / (L + 1) and rates per Mb
# as n / eff * 1e6; the Genome row divides the summed n by the summed L instead; contigs shorter than the cutoff from final_short_report_minlen.pl
# (N85 vs 1 Mb) are left out of the Covered/CRH/CSH/CRE/CSE sums, but not of Low-confident.Rate.
minlen=$(cut -f 2 "${asm}.fai" | sort -nr | awk -v minctg=1000000 '
    { l[NR] = $1; tot += $1 }
    END { for (i = 1; i <= NR; i++) { acc += l[i]; if (acc >= tot * 0.85) { nr = l[i]; break } }
          m = (nr >= minctg) ? minctg : 0.1 * minctg; if (nr <= minctg * 0.1) m = nr; print m }')
awk -F'\t' -v OFS='\t' -v minlen="$minlen" '
    NR == FNR { len[$1] = $2; tot += $2; next }
    {
        L = len[$1]; rows[++m] = $0
        lowc += $3 * (L + 1)
        if (L < minlen) next
        size += L; e = $2 * (L + 1); eff += e
        for (j = 4; j <= 7; j++) { v = $j; sub(/\(.*/, "", v); sum[j] += v * e / 1e6 }
    }
    END {
        print "Short Report:"
        print "#Chr", "Covered.Rate", "Low-confident.Rate", "Avg.CRH", "Avg.CSH", "Avg.CRE(R-AQI)", "Avg.CSE(S-AQI)"
        for (j = 4; j <= 7; j++) pm[j] = sum[j] / (size + 1) * 1e6
        printf "Genome\t%.15g\t%.15g\t%.15g\t%.15g\t%.15g(%.15g)\t%.15g(%.15g)\n", eff / (size + 1), lowc / (tot + 1),
            pm[4], pm[5], pm[6], exp(-pm[6] / 10) * 100, pm[7], exp(-pm[7]) * 100
        for (i = 1; i <= m; i++) print rows[i]
    }' "${asm}.fai" "$aqi/chroms.Report" > "$aqi/out_final.Report"
rm "$aqi/chroms.Report"
