#!/usr/bin/env bash
# TGS-GapCloser 1.2.1 without error correction (--ne), step by step, in the current directory.
#
# Same binaries, commands and step tags as the `tgsgapcloser` wrapper (steps 1, 4.1, 4.2, SeqGen),
# so a directory left by the wrapper continues from its last finished step. One step is added
# before 4.2, to fit the gap filler into memory: it holds the reads of --ont_reads_a and the whole
# PAF (trio1, 16.12.2026: peak RSS 129.5 GB on both haplotypes, hap1 aborted). It fills a gap from
# reads aligned to both scaftigs flanking it ("no common" in out.fill.log), so 4.2 gets only the
# reads aligned to both flanks of at least one gap: all PAF lines of those reads, and those reads
# as FASTA (--ont_reads_a takes FASTA; the wrapper passed FASTQ there unchanged).
# test_real (chr20 3 Mb): same result as the filler on all reads in FASTA (with 11% of the reads
# and 56% of the PAF lines).
# Then, per (scaftig, read), only the filler's own passing hits (--min_match, --min_idy) and of
# them the $max_hits with most matching bases: for each gap the filler stores every pair of a
# common read's hits on the two flanks, and reads in satellite arrays have up to ~10^5 hits on one
# scaftig (trio1 hap1, scaffold 2, gaps 193/194 and 194/195: ~7e9 pairs; aborted with bad_alloc at
# 125 GB RAM + 391 GB swap, 20.12.2026). With 50 the same gaps get <= 1e6 pairs. test_real:
# out.scaff_seqs byte-identical to the uncapped input with 50 and with 10, both haplotypes.
#
# usage: tgs_gapfill.sh SCAFFOLDS.fa ONT_READS THREADS 'MINIMAP2 ARGS'
#   output: out.scaff_seqs, out.name_map (and the wrapper's other out.* files)
#   peak memory of the gap filler: out.fill.time (/usr/bin/time -v)
set -euo pipefail

scaff=$1 reads=$2 threads=$3 minmap=$4
bin="$(dirname "$(readlink -f "$(command -v tgsgapcloser)")")/tgsgapcloserbin"
# the wrapper's defaults for --tgstype ont
min_match=300
min_idy=0.3
max_hits=50   # hits kept per (scaftig, read) for the filler

say() { echo "[tgs_gapfill $(date -u '+%F %T')] $*"; }

# step 1: scaffolds -> scaftigs (out.contig) + gap layout
if [[ ! -e done_step1_tag ]]; then
    say "step 1: split scaffolds"
    "$bin/tgsseqsplit" --input_scaff "$scaff" --prefix out 2> out.seq_split.log
    [[ -s out.contig ]]
    date >> done_step1_tag
else
    say "step 1: done before, skipped"
fi

# step 4.1: scaftigs vs reads (bin/tgs_mm2/minimap2 maps only the contig ends when it is on PATH)
if [[ ! -e done_step_4.1_tag ]]; then
    say "step 4.1: minimap2 $minmap"
    # shellcheck disable=SC2086  # minimap2 args are a word list
    minimap2 $minmap -t "$threads" "$reads" out.contig > out.fill.paf 2> out.minimap2.04.log
    date >> done_step_4.1_tag
else
    say "step 4.1: done before, skipped"
fi

if [[ ! -e done_step_4.2_tag ]]; then
    # the wrapper's pre-filter: hits starting within 1 Mb of a scaftig end
    if [[ ! -e done_step_4.2_input_tag ]]; then
        say "step 4.2: filter PAF"
        awk '{if(($3<1000000)||($2-$3<1000000)) print $0}' out.fill.paf > out.fill.filter.paf
        # reads aligned to both scaftigs of a gap; out.orignial_scaff_infos lists the scaftigs of
        # each scaffold in order (">scaffold N" header, then one scaftig per line), so a gap lies
        # between each scaftig and the next one in the same scaffold
        say "step 4.2: reads on both flanks of a gap"
        cut -f1,6 out.fill.filter.paf \
            | LC_ALL=C sort -u -t $'\t' -k2,2 -k1,1 -S 16G --parallel="$threads" -T . \
            | awk -F'\t' '
                function flush(   c) {
                    n_reads++
                    for (c in has) if ((c in nxt) && (nxt[c] in has)) { print rid; break }
                    split("", has)
                }
                NR == FNR { if ($0 ~ /^>/) prev = ""; else { if (prev != "") nxt[prev] = $1; prev = $1 }; next }
                $2 != rid { if (rid != "") flush(); rid = $2 }
                { has[$1] = 1 }
                END { if (rid != "") flush(); print n_reads + 0 > "out.fill.reads_all.count" }
            ' out.orignial_scaff_infos - > out.fill.read_ids
        awk -F'\t' 'NR == FNR { keep[$1]; next } { n++ } ($6 in keep) { m++; print }
                    END { printf "%d of %d PAF lines kept\n", m, n > "out.fill.gap_paf.count" }' \
            out.fill.read_ids out.fill.filter.paf > out.fill.gap.paf
        n_all=$(cat out.fill.reads_all.count)
        n_ids=$(wc -l < out.fill.read_ids)
        say "step 4.2: $(cat out.fill.gap_paf.count); $n_ids of $n_all reads kept"
        # FASTA: --ont_reads_a is "the ont reads in fasta format" (tgsgapcloser --help); the
        # wrapper passes --reads there as is, and with FASTQ the filler's overlap check failed
        # on every gap of the test_real data (chr20 3 Mb, hap1: 0 of 3 closed; FASTA: 1 of 3)
        if [[ "$(seqkit head -n 1 "$reads" | head -c 1)" == "@" ]]; then
            seqkit grep -j "$threads" -f out.fill.read_ids "$reads" | seqkit fq2fa -j "$threads" -o out.fill.reads.fa
        else
            seqkit grep -j "$threads" -f out.fill.read_ids "$reads" -o out.fill.reads.fa
        fi
        n_sub=$(grep -c '^>' out.fill.reads.fa || true)
        say "step 4.2: $n_sub reads extracted"
        [[ $n_sub -ge $n_ids ]] || { echo "read subset: $n_sub of $n_ids reads found in $reads" >&2; exit 1; }
        date >> done_step_4.2_input_tag
    fi
    if [[ ! -e done_step_4.2_cap_tag ]]; then
        say "step 4.2: at most $max_hits passing hits per (scaftig, read)"
        awk -F'\t' -v mm="$min_match" -v mi="$min_idy" '$11 >= mm && $10 / $11 >= mi' out.fill.gap.paf \
            | LC_ALL=C sort -t $'\t' -k1,1 -k6,6 -k10,10nr -S 16G --parallel="$threads" -T . \
            | awk -F'\t' -v n="$max_hits" '
                $1 FS $6 != key { key = $1 FS $6; k = 0 }
                ++k <= n { m++; print }
                END { printf "%d PAF lines kept\n", m > "out.fill.cap_paf.count" }
            ' > out.fill.cap.paf
        say "step 4.2: $(cat out.fill.cap_paf.count) (of $(cut -d' ' -f1 out.fill.gap_paf.count))"
        date >> done_step_4.2_cap_tag
    fi
    say "step 4.2: fill gaps"
    /usr/bin/time -v -o out.fill.time \
        "$bin/tgsgapcloser" --ont_reads_a out.fill.reads.fa --contig2ont_paf out.fill.cap.paf \
        --min_match="$min_match" --min_idy="$min_idy" --prefix out > out.fill.log 2>&1
    say "step 4.2: $(grep -E 'Maximum resident' out.fill.time | sed 's/^[[:space:]]*//')"
    rm -f out.fill.paf
    date >> done_step_4.2_tag
else
    say "step 4.2: done before, skipped"
fi

say "seqgen"
"$bin/tgsseqgen" --prefix out > out.i2s.log 2>&1
[[ -s out.scaff_seqs ]]
say "done"
