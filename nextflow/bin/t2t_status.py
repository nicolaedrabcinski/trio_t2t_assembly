#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = []
# [tool.uv]
# exclude-newer = "2026-11-22T00:00:00Z"
# ///
"""Per-sequence T2T status of one haplotype assembly, plus contiguity.

A sequence is T2T when it has no gap (run of N) and a telomere at both ends (>= --min-repeats
TTAGGG/CCCTAA copies in the outer --edge bp). Reference lengths (template FASTA or .fai) are joined by name, or by the
reference chromosome at the end of a scaffold name (<sample>_<hap>_chr20 → chr20).

Writes <prefix>_t2t_status.tsv (one line per sequence) and <prefix>_t2t_summary.tsv (key/value):
sequences, total length, N50, NG50 (against --genome-size), gaps, T2T sequences.
"""
import argparse
import gzip
import re

MOTIF = re.compile(r"TTAGGG|CCCTAA", re.IGNORECASE)
GAP = re.compile(r"[Nn]+")


def read_fasta(path):
    opener = gzip.open if path.endswith(".gz") else open
    name, buf = None, []
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def nx(lengths, total):
    acc = 0
    for length in sorted(lengths, reverse=True):
        acc += length
        if acc >= total / 2:
            return length
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--ref", required=True, help="template FASTA (or its .fai) for reference lengths")
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--genome-size", type=float, default=None, help="default: total length of the reference")
    ap.add_argument("--edge", type=int, default=2000)
    ap.add_argument("--min-repeats", type=int, default=30)
    a = ap.parse_args()

    if a.ref.endswith(".fai"):
        with open(a.ref) as fh:
            ref = {l.split("\t")[0]: int(l.split("\t")[1]) for l in fh if l.strip()}
    else:
        ref = {n: len(s) for n, s in read_fasta(a.ref)}
    genome = a.genome_size or sum(ref.values())

    rows, lengths, n_gaps, n_t2t = [], [], 0, 0
    for name, seq in read_fasta(a.fasta):
        gaps = len(GAP.findall(seq))
        tel5 = len(MOTIF.findall(seq[: a.edge])) >= a.min_repeats
        tel3 = len(MOTIF.findall(seq[-a.edge:])) >= a.min_repeats
        t2t = gaps == 0 and tel5 and tel3
        # scaffolds are named <sample>_<hap>_<reference chromosome>
        rl = ref.get(name) or ref.get(name.rsplit("_", 1)[-1])
        rows.append([name, len(seq), rl if rl else "", f"{len(seq) / rl:.3f}" if rl else "", gaps,
                     "yes" if tel5 else "no", "yes" if tel3 else "no", "yes" if t2t else "no"])
        lengths.append(len(seq))
        n_gaps += gaps
        n_t2t += t2t
    with open(f"{a.prefix}_t2t_status.tsv", "w") as fo:
        fo.write("sequence\tlength\tref_length\tlength_vs_ref\tgaps\ttelomere_start\ttelomere_end\tt2t\n")
        for r in sorted(rows, key=lambda r: -r[1]):
            fo.write("\t".join(map(str, r)) + "\n")
    total = sum(lengths)
    with open(f"{a.prefix}_t2t_summary.tsv", "w") as fo:
        for k, v in [("sequences", len(lengths)), ("total_length", total), ("N50", nx(lengths, total)),
                     ("NG50", nx(lengths, genome)), ("gaps", n_gaps), ("t2t_sequences", n_t2t),
                     ("genome_size_for_NG50", int(genome))]:
            fo.write(f"{k}\t{v}\n")


if __name__ == "__main__":
    main()
