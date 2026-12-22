#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = []
# ///
"""Append the mitochondrial genome, taken from an assembler's contig, to a haplotype assembly.

The assemblers put the circular mitochondrion into a contig holding several copies in a row (trio1 hap2:
hifiasm h2tg000236c 49.7 kb, ~3 copies; Verkko mat-0000627 33 kb, 2 copies); scaffold_by_template.py places
chr1-22, X, Y only, so it stayed unplaced. Sarashetti et al. 2025 likewise found the mitochondrion among the
contigs by the reference, not by a separate assembly.

From the contigs' alignments to the reference (PAF of MINIMAP2_ASM_TO_REF) one copy is cut out:
  * blocks on the reference mitochondrion (--chrom) of at least --min-frac of its length;
  * the period of the contig = the distance between two consecutive blocks on the same strand, corrected by
    their reference starts (one full circle, whatever indels this sample carries against the reference);
  * the copy starts where the reference starts (query position of reference base 0), on the reference strand,
    and must lie inside the contig.
The contig with the most matching bases in such a block wins (a period is required: a single partial copy
cannot be closed without guessing). If none has one, the assembly is written unchanged and the report says so.

Writes the assembly + '<prefix>_chrM' and a one-line TSV report.
"""
import argparse
import sys

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def read_fasta(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line)
    if name is not None:
        yield name, "".join(seq)


def blocks(paf, chrom, min_frac):
    """contig -> list of (qs, qe, ts, te, matches) on the + strand of the reference, contig lengths."""
    out, qlen = {}, {}
    with open(paf) as fh:
        for line in fh:
            p = line.split("\t")
            if len(p) < 12 or p[5] != chrom:
                continue
            q, ql, qs, qe, strand, tl, ts, te, nm = p[0], int(p[1]), int(p[2]), int(p[3]), p[4], int(p[6]), int(p[7]), int(p[8]), int(p[9])
            if te - ts < min_frac * tl:
                continue
            if strand == "-":                     # coordinates on the reverse complement of the contig
                qs, qe = ql - qe, ql - qs
            out.setdefault((q, strand), []).append((qs, qe, ts, te, nm))
            qlen[q] = ql
    return out, qlen


def one_copy(blks, qlen, max_lead=100):
    """(start, period, matches) of one full copy, or None.

    period: distance between the reference origins of two consecutive blocks. The copy starts at the reference
    origin of a block b (qs - ts); the ts bases before qs must belong to the contig's previous copy, so b has
    ts <= max_lead or follows another block; the copy must end inside the contig.
    """
    blks = sorted(blks)
    periods = [(qs2 - ts2) - (qs - ts) for (qs, _, ts, _, _), (qs2, _, ts2, _, _) in zip(blks, blks[1:])]
    periods = sorted(p for p in periods if p > 0)
    if not periods:
        return None
    period = periods[len(periods) // 2]
    best = None
    for i, (qs, _, ts, _, nm) in enumerate(blks):
        start = qs - ts
        if start < 0 or start + period > qlen or (ts > max_lead and i == 0):
            continue
        if best is None or nm > best[2]:
            best = (start, period, nm)
    return best


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--assembly", required=True)
    ap.add_argument("--cand", action="append", required=True, help="name=contigs.fa:contigs_vs_ref.paf")
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--chrom", default="chrM")
    ap.add_argument("--min-frac", type=float, default=0.9, help="min block length as a fraction of the reference chrM")
    ap.add_argument("--out-fasta", required=True)
    ap.add_argument("--report", required=True)
    a = ap.parse_args()

    best = None                                   # (matches, asm, contig, strand, start, period, fa)
    for c in a.cand:
        asm, rest = c.split("=", 1)
        fa, paf = rest.rsplit(":", 1)
        blk, qlen = blocks(paf, a.chrom, a.min_frac)
        for (q, strand), bl in blk.items():
            cp = one_copy(bl, qlen[q])
            if cp and (best is None or cp[2] > best[0]):
                best = (cp[2], asm, q, strand, cp[0], cp[1], fa)

    with open(a.out_fasta, "w") as fo, open(a.report, "w") as rep:
        rep.write("status\tassembler\tcontig\tstrand\tstart\tlength\tmatches\n")
        for name, seq in read_fasta(a.assembly):
            if name == f"{a.prefix}_{a.chrom}":
                sys.exit(f"{a.assembly} already has {name}")
            fo.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                fo.write(seq[i:i + 80] + "\n")
        if best is None:
            rep.write("not_found\t-\t-\t-\t-\t-\t-\n")
            print(f"{a.prefix}: no contig with two {a.chrom} copies; assembly unchanged", file=sys.stderr)
            return
        nm, asm, q, strand, start, period, fa = best
        seq = next(s for n, s in read_fasta(fa) if n == q)
        if strand == "-":
            seq = seq.translate(COMP)[::-1]
        mt = seq[start:start + period]
        if len(mt) < period:
            sys.exit(f"{q}: copy {start}+{period} runs past the contig ({len(seq)} bp)")
        fo.write(f">{a.prefix}_{a.chrom}\n")
        for i in range(0, len(mt), 80):
            fo.write(mt[i:i + 80] + "\n")
        rep.write(f"added\t{asm}\t{q}\t{strand}\t{start}\t{period}\t{nm}\n")
        print(f"{a.prefix}: {a.chrom} from {asm} {q} ({strand}) {start}+{period}", file=sys.stderr)


if __name__ == "__main__":
    main()
