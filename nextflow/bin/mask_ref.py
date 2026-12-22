#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = []
# ///
"""Mask the reference before SV calling (Sarashetti et al. 2025, Methods "Genome Comparison": centromeric
regions, heterochromatin and repeats >= 10 kb masked with N, to avoid mapping-biased false SVs).

Masked with N:
  * every CHM13 centromere/satellite annotation (censat v2.1: hor, dhor, mon, hsat1A/1B/2/3, bsat, gsat,
    censat, rDNA) except the 'ct' centromeric transition intervals, which are flanking sequence of up to
    several Mb, not satellite;
  * every RepeatMasker element of at least --min-repeat bp.
Only the reference is masked: alignments of the assembly's satellite arrays find nothing to align to.

Writes the masked FASTA and a BED of the merged masked intervals.
"""
import argparse
import sys
from collections import defaultdict


def intervals(censat, rmsk, min_repeat):
    iv = defaultdict(list)
    with open(censat) as fh:
        for line in fh:
            p = line.split("\t")
            if len(p) >= 4 and not p[0].startswith(("#", "track")) and not p[3].startswith("ct_"):
                iv[p[0]].append((int(p[1]), int(p[2])))
    with open(rmsk) as fh:
        for line in fh:
            p = line.split("\t")
            if len(p) >= 3 and not p[0].startswith(("#", "track")) and int(p[2]) - int(p[1]) >= min_repeat:
                iv[p[0]].append((int(p[1]), int(p[2])))
    merged = {}
    for c, lst in iv.items():
        out = []
        for s, e in sorted(lst):
            if out and s <= out[-1][1]:
                out[-1][1] = max(out[-1][1], e)
            else:
                out.append([s, e])
        merged[c] = out
    return merged


def fasta(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, bytearray(b"".join(seq))
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip().encode())
    if name is not None:
        yield name, bytearray(b"".join(seq))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--censat", required=True)
    ap.add_argument("--rmsk", required=True)
    ap.add_argument("--min-repeat", type=int, default=10_000)
    ap.add_argument("--out-fasta", required=True)
    ap.add_argument("--out-bed", required=True)
    a = ap.parse_args()

    iv = intervals(a.censat, a.rmsk, a.min_repeat)
    total = 0
    with open(a.out_fasta, "w") as fo, open(a.out_bed, "w") as fb:
        for name, seq in fasta(a.ref):
            for s, e in iv.get(name, []):
                e = min(e, len(seq))
                if s >= e:
                    continue
                seq[s:e] = b"N" * (e - s)
                total += e - s
                fb.write(f"{name}\t{s}\t{e}\n")
            fo.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                fo.write(seq[i:i + 80].decode() + "\n")
    print(f"masked {total} bp", file=sys.stderr)


if __name__ == "__main__":
    main()
