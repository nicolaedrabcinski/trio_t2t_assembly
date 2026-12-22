#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = ["pysam==0.23.3"]
# [tool.uv]
# exclude-newer = "2026-11-22T00:00:00Z"
# ///
"""Patch missing telomeres at scaffold ends with a consensus of telomeric reads (paper: Tel_Sequences + SPOA).

Inputs: the assembly, a BAM of telomere-containing reads aligned to the assembly's terminal windows
(sequence names '<scaffold>__start' / '<scaffold>__end', each window read 5'->3' along the scaffold), and the spoa
binary on PATH.

For every scaffold end:
  * telomere present  - >= --min-repeats TTAGGG/CCCTAA copies in the outer --edge bp: left as is;
  * otherwise         - reads aligned up to the outer edge of the window (within --max-gap bp) whose soft clip
                        runs past it carry the missing sequence; the clipped parts are cut to the length that at
                        least --min-reads reads support, a consensus is built with spoa, trimmed after its last
                        telomeric repeat, and attached if its outer --edge bp hold >= --min-repeats repeats.

Writes the patched FASTA and a TSV report (one line per scaffold end).
"""
import argparse
import re
import subprocess
import tempfile

import pysam

MOTIF = re.compile(r"(?:TTAGGG|CCCTAA)", re.IGNORECASE)
# the same repeat read backwards (not complemented): start-side overhangs are reversed so that index 0 is the
# junction with the scaffold, which turns TTAGGG/CCCTAA into GGGATT/AATCCC (before 22.12.2026 the forward motif
# was searched there, so no start end was ever patched: trio1 8 ends patched, all of them 'end')
MOTIF_REV = re.compile(r"(?:GGGATT|AATCCC)", re.IGNORECASE)


def repeats(seq: str, motif: re.Pattern = MOTIF) -> int:
    return len(motif.findall(seq))


def consensus(seqs: list[str]) -> str:
    with tempfile.NamedTemporaryFile("w", suffix=".fa") as fa:
        for i, s in enumerate(seqs):
            fa.write(f">r{i}\n{s}\n")
        fa.flush()
        out = subprocess.run(["spoa", "-l", "2", "-r", "0", fa.name], check=True, capture_output=True, text=True).stdout
    return "".join(line.strip() for line in out.splitlines() if not line.startswith(">"))


def overhangs(bam: pysam.AlignmentFile, window: str, side: str, wlen: int, max_gap: int, min_clip: int) -> list[str]:
    """Clipped sequence beyond the outer edge, oriented so that index 0 is the junction with the scaffold."""
    out = []
    for aln in bam.fetch(window):
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.query_sequence is None:
            continue
        q = aln.query_sequence
        if side == "start" and aln.reference_start <= max_gap and aln.query_alignment_start >= min_clip:
            out.append(q[: aln.query_alignment_start][::-1])          # read outward from the junction
        elif side == "end" and aln.reference_end >= wlen - max_gap and len(q) - aln.query_alignment_end >= min_clip:
            out.append(q[aln.query_alignment_end:])
    return out


def last_repeat_end(seq: str, motif: re.Pattern = MOTIF) -> int:
    ends = [m.end() for m in motif.finditer(seq)]
    return ends[-1] if ends else 0


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--assembly", required=True)
    ap.add_argument("--bam", required=True, help="telomeric reads vs terminal windows, sorted + indexed")
    ap.add_argument("--out-fasta", required=True)
    ap.add_argument("--report", required=True)
    ap.add_argument("--edge", type=int, default=2000, help="outer bp checked for an existing telomere")
    ap.add_argument("--min-repeats", type=int, default=30, help="TTAGGG/CCCTAA copies that make a telomere")
    ap.add_argument("--min-reads", type=int, default=3)
    ap.add_argument("--min-clip", type=int, default=500)
    ap.add_argument("--max-gap", type=int, default=1000)
    a = ap.parse_args()

    asm = pysam.FastaFile(a.assembly)
    bam = pysam.AlignmentFile(a.bam)
    windows = dict(zip(bam.references, bam.lengths))
    with open(a.out_fasta, "w") as fo, open(a.report, "w") as rep:
        rep.write("scaffold\tend\tstatus\treads\tadded_bp\trepeats\n")
        for name in asm.references:
            seq = asm.fetch(name)
            parts = {"start": "", "end": ""}
            for side in ("start", "end"):
                edge = seq[: a.edge] if side == "start" else seq[-a.edge:]
                if repeats(edge) >= a.min_repeats:
                    rep.write(f"{name}\t{side}\tpresent\t0\t0\t{repeats(edge)}\n")
                    continue
                win = f"{name}__{side}"
                reads = overhangs(bam, win, side, windows[win], a.max_gap, a.min_clip) if win in windows else []
                if len(reads) < a.min_reads:
                    rep.write(f"{name}\t{side}\tmissing\t{len(reads)}\t0\t{repeats(edge)}\n")
                    continue
                keep = sorted((len(r) for r in reads), reverse=True)[a.min_reads - 1]
                motif = MOTIF_REV if side == "start" else MOTIF     # start overhangs are reversed
                cons = consensus([r[:keep] for r in reads])
                cons = cons[: last_repeat_end(cons, motif)]
                # the telomere must sit at the new tip, as for an existing one (--edge): repeats scattered along a
                # long overhang are not a telomere (trio1 hap2 chr18 start: 39 repeats over 12.7 kb, 1 in the tip)
                if repeats(cons[-a.edge:], motif) < a.min_repeats:
                    rep.write(f"{name}\t{side}\tno_telomere_in_reads\t{len(reads)}\t0\t{repeats(cons, motif)}\n")
                    continue
                parts[side] = cons[::-1] if side == "start" else cons
                rep.write(f"{name}\t{side}\tpatched\t{len(reads)}\t{len(cons)}\t{repeats(cons, motif)}\n")
            full = parts["start"] + seq + parts["end"]
            fo.write(f">{name}\n")
            for i in range(0, len(full), 80):
                fo.write(full[i:i + 80] + "\n")


if __name__ == "__main__":
    main()
