#!/usr/bin/env bash
# TGS-GapCloser 1.2.1 without error correction (--ne), step by step, in the current directory.
#
# Same binaries, commands and step tags as the `tgsgapcloser` wrapper (steps 1, 4.1, 4.2, SeqGen),
# so a directory left by the wrapper continues from its last finished step. One step is added
# before 4.2: the gap filler loads every read of --ont_reads_a into memory before it reads the PAF
# (trio1: LoadONTReads 822 s, then killed while filling, on both haplotypes, 13.12 and 15.12.2026),
# but it can only use reads named in the PAF. So 4.2 gets the reads of the filtered PAF only, as
# FASTA (the filler's --ont_reads_a takes FASTA; the wrapper passed FASTQ there unchanged).
# test_real (chr20 3 Mb): the subset gives the same result as all reads in the same format.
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
    if [[ ! -e done_step_4.2_reads_tag ]]; then
        say "step 4.2: filter PAF, collect its reads"
        awk '{if(($3<1000000)||($2-$3<1000000)) print $0}' out.fill.paf > out.fill.filter.paf
        cut -f6 out.fill.filter.paf | sort -u -S 4G -T . > out.fill.read_ids
        # FASTA: --ont_reads_a is "the ont reads in fasta format" (tgsgapcloser --help); the
        # wrapper passes --reads there as is, and with FASTQ the filler's overlap check failed
        # on every gap of the test_real data (chr20 3 Mb, hap1: 0 of 3 closed; FASTA: 1 of 3)
        if [[ "$(seqkit head -n 1 "$reads" | head -c 1)" == "@" ]]; then
            seqkit grep -j "$threads" -f out.fill.read_ids "$reads" | seqkit fq2fa -j "$threads" -o out.fill.reads.fa
        else
            seqkit grep -j "$threads" -f out.fill.read_ids "$reads" -o out.fill.reads.fa
        fi
        n_ids=$(wc -l < out.fill.read_ids)
        n_sub=$(grep -c '^>' out.fill.reads.fa || true)
        say "step 4.2: $n_ids read names in the PAF, $n_sub reads extracted"
        [[ $n_sub -ge $n_ids ]] || { echo "read subset: $n_sub of $n_ids PAF reads found in $reads" >&2; exit 1; }
        date >> done_step_4.2_reads_tag
    fi
    say "step 4.2: fill gaps"
    /usr/bin/time -v -o out.fill.time \
        "$bin/tgsgapcloser" --ont_reads_a out.fill.reads.fa --contig2ont_paf out.fill.filter.paf \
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
