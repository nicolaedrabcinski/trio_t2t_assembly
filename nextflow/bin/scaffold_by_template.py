#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = []
# [tool.uv]
# exclude-newer = "2026-11-22T00:00:00Z"
# ///
"""Select chromosome-scale contigs from several assemblers and scaffold them on a template (CHM13).

Per haplotype, per template chromosome:
  1. every contig is assigned to the chromosome holding most of its aligned bases (union of
     alignment blocks, so repeats / low-MAPQ blocks still count);
  2. if one contig spans >= --min-span of the chromosome it is taken as is (best by telomeres,
     then span, then length);
  3. otherwise the contigs of the single assembler giving the best chromosome coverage are
     ordered/oriented by template coordinate and joined with --gap-size N.
Contigs of the other assemblers are not added (no duplicated sequence). Unassigned contigs
go to a separate FASTA.

Usage:
  scaffold_by_template.py --cand verkko=verkko_hap1.fa:verkko_vs_chm13.paf \
      --cand hifiasm=hifiasm_hap1.fa:hifiasm_vs_chm13.paf --prefix Daughter_hap1 --out-dir .
  scaffold_by_template.py --selftest
"""
import argparse
import re
import sys
from collections import defaultdict
from pathlib import Path

CHROM_RE = re.compile(r"^(chr)?([0-9]+|X|Y)$")
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
TEL_WINDOW = 10_000


def read_fasta(path):
    """Yield (name, sequence) one record at a time (assemblies are ~3 Gb)."""
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def telomere_ends(seq, min_repeats):
    """(left, right) telomere presence; 5' end of a chromosome reads CCCTAA.., 3' end ..TTAGGG."""
    left = re.search(f"(?:CCCTAA){{{min_repeats},}}", seq[:TEL_WINDOW].upper()) is not None
    right = re.search(f"(?:TTAGGG){{{min_repeats},}}", seq[-TEL_WINDOW:].upper()) is not None
    return left, right


def merge_len(intervals):
    total, end = 0, -1
    for s, e in sorted(intervals):
        if s > end:
            total += e - s
            end = e
        elif e > end:
            total += e - end
            end = e
    return total


def parse_paf(path, min_block):
    """Per query: {chrom: {'q': [(s,e)], 't': [(s,e)], 'plus': bases, 'minus': bases, 'mid': [(w, tmid)]}}."""
    aln, qlen, tlen = {}, {}, {}
    with open(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 12 or not CHROM_RE.match(p[5]):
                continue
            q, ql, qs, qe, strand, t, tl, ts, te = p[0], int(p[1]), int(p[2]), int(p[3]), p[4], p[5], int(p[6]), int(p[7]), int(p[8])
            if qe - qs < min_block:
                continue
            qlen[q], tlen[t] = ql, tl
            d = aln.setdefault(q, {}).setdefault(t, {"q": [], "t": [], "plus": 0, "minus": 0, "mid": []})
            d["q"].append((qs, qe))
            d["t"].append((ts, te))
            d["plus" if strand == "+" else "minus"] += qe - qs
            d["mid"].append((qe - qs, (ts + te) / 2))
    return aln, qlen, tlen


def assign(aln, qlen, min_frac):
    """contig -> dict(chrom, frac, second, strand, pos, tspan) for the best chromosome."""
    out = {}
    for q, per_chr in aln.items():
        scored = sorted(((merge_len(d["q"]), t) for t, d in per_chr.items()), reverse=True)
        best_bases, best = scored[0]
        frac = best_bases / qlen[q]
        if frac < min_frac:
            continue
        d = per_chr[best]
        w = sum(x for x, _ in d["mid"])
        out[q] = {
            "chrom": best, "frac": frac, "second": scored[1][0] / qlen[q] if len(scored) > 1 else 0.0,
            "strand": "+" if d["plus"] >= d["minus"] else "-",
            "pos": sum(x * m for x, m in d["mid"]) / w,
            "tspan": merge_len(d["t"]),
            "tblocks": d["t"],
        }
    return out


def union_cov(recs):
    """Template bases covered by the contigs together (overlapping contigs counted once)."""
    return merge_len([iv for r in recs for iv in r[1]["tblocks"]])


def choose(chrom, clen, per_asm, min_span, cov_tie=0.02):
    """per_asm: {assembler: [(contig, info, length, tel_left, tel_right)]} -> (assembler, [records], mode).

    Scaffold mode: the assembler whose contigs cover the most template bases together; assemblers
    within cov_tie (fraction of the chromosome) of the best are equivalent, and among them the one
    with fewer contigs (fewer gaps) wins, then coverage, then telomeres. Summing per-contig spans
    instead counted overlapping and redundant contigs twice and favoured fragmented assemblies."""
    singles = []
    for asm, recs in per_asm.items():
        for r in recs:
            span = r[1]["tspan"] / clen
            if span >= min_span:
                tel = (r[3] and r[4], r[3] + r[4])
                singles.append((tel, span, r[2], asm, r))
    if singles:
        singles.sort(key=lambda x: x[:3], reverse=True)
        return singles[0][3], [singles[0][4]], "single"
    scored = [(union_cov(recs), asm, recs) for asm, recs in per_asm.items()]
    top = max(c for c, _, _ in scored)
    close = [x for x in scored if x[0] >= top - cov_tie * clen]
    cov, asm, recs = max(close, key=lambda x: (-len(x[2]), x[0], sum(r[3] + r[4] for r in x[2])))
    return asm, sorted(recs, key=lambda r: r[1]["pos"]), "scaffold"


def revcomp(s):
    return s.translate(COMP)[::-1]


def run(args):
    cands = {}
    for c in args.cand:
        name, rest = c.split("=", 1)
        fa, paf = rest.rsplit(":", 1)
        cands[name] = (fa, paf)

    info, tlen_all, meta = {}, {}, {}
    for asm, (fa, paf) in cands.items():
        aln, qlen, tlen = parse_paf(paf, args.min_block)
        tlen_all.update(tlen)
        assigned = assign(aln, qlen, args.min_assign_frac)
        for name, seq in read_fasta(fa):          # pass 1: lengths and telomere windows only
            tl, tr = telomere_ends(seq, args.tel_repeats)
            meta[(asm, name)] = (len(seq), tl, tr)
        info[asm] = assigned

    per_chr = defaultdict(lambda: defaultdict(list))
    for asm, assigned in info.items():
        for name, a in assigned.items():
            ln, tl, tr = meta[(asm, name)]
            per_chr[a["chrom"]][asm].append((name, a, ln, tl, tr))

    chosen, picks = {}, []
    for chrom in sorted(per_chr, key=lambda c: (len(c), c)):
        asm, recs, mode = choose(chrom, tlen_all[chrom], per_chr[chrom], args.min_span, args.cov_tie)
        cov = union_cov(recs) / tlen_all[chrom]
        if cov < args.min_chrom_cov:               # spurious homology (e.g. chrY in a female): leave unplaced
            print(f"{args.prefix}: skip {chrom}: template coverage {cov:.3f} < {args.min_chrom_cov}", file=sys.stderr)
            continue
        chosen[chrom] = (asm, recs, mode)

    wanted = defaultdict(set)
    for asm, recs, _ in chosen.values():
        wanted[asm].update(r[0] for r in recs)
    seqs = {}
    for asm, names in wanted.items():             # pass 2: fetch only selected contigs
        for name, seq in read_fasta(cands[asm][0]):
            if name in names:
                seqs[(asm, name)] = seq

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    gap = "N" * args.gap_size
    with open(out / f"{args.prefix}_scaffolds.fa", "w") as fa_out, \
         open(out / f"{args.prefix}_selection.tsv", "w") as tsv, \
         open(out / f"{args.prefix}_gaps.bed", "w") as bed:
        tsv.write("chrom\tmode\tassembler\tcontigs\tlength\tn_gaps\ttel_left\ttel_right\tchrom_cov\n")
        for chrom, (asm, recs, mode) in chosen.items():
            parts, tel_l, tel_r = [], False, False
            for i, (name, a, ln, tl, tr) in enumerate(recs):
                s = seqs[(asm, name)]
                if a["strand"] == "-":
                    s, tl, tr = revcomp(s), tr, tl      # flipping swaps the telomere ends
                parts.append(s)
                tel_l = tel_l or (i == 0 and tl)
                tel_r = tel_r or (i == len(recs) - 1 and tr)
            sid = f"{args.prefix}_{chrom}"
            pos, seq = 0, []
            for i, s in enumerate(parts):
                if i:
                    bed.write(f"{sid}\t{pos}\t{pos + len(gap)}\n")
                    seq.append(gap)
                    pos += len(gap)
                seq.append(s)
                pos += len(s)
            full = "".join(seq)
            fa_out.write(f">{sid}\n{full}\n")
            cov = union_cov(recs) / tlen_all[chrom]
            tsv.write(f"{chrom}\t{mode}\t{asm}\t{','.join(r[0] for r in recs)}\t{len(full)}\t{len(parts) - 1}\t{tel_l}\t{tel_r}\t{cov:.3f}\n")

    used = {(asm, r[0]) for asm, recs, _ in chosen.values() for r in recs}
    with open(out / f"{args.prefix}_unplaced.tsv", "w") as un:
        un.write("assembler\tcontig\tlength\tassigned_chrom\n")
        for (asm, name), (ln, _, _) in sorted(meta.items()):
            if (asm, name) not in used:
                un.write(f"{asm}\t{name}\t{ln}\t{info[asm].get(name, {}).get('chrom', '-')}\n")
    print(f"{args.prefix}: {len(chosen)} chromosomes, "
          f"{sum(len(r) - 1 for _, r, _ in chosen.values())} gaps, "
          f"{sum(1 for _, _, m in chosen.values() if m == 'single')} single-contig", file=sys.stderr)


def selftest():
    import tempfile
    d = Path(tempfile.mkdtemp())
    left, right = "CCCTAA" * 12, "TTAGGG" * 12
    a = left + "A" * 900 + right                                 # spans chr1 (T2T-like, + strand)
    b = "C" * 450                                                 # half of chr2, reverse strand
    c = "G" * 450                                                 # other half of chr2
    (d / "v.fa").write_text(f">a\n{a}\n>b\n{b}\n>c\n{c}\n>junk\n{'T' * 300}\n")
    (d / "v.paf").write_text(
        f"a\t{len(a)}\t0\t{len(a)}\t+\tchr1\t1000\t0\t1000\t900\t1000\t60\n"
        "b\t450\t0\t450\t-\tchr2\t1000\t500\t950\t400\t450\t5\n"
        "c\t450\t0\t450\t+\tchr2\t1000\t0\t450\t400\t450\t5\n")
    (d / "v.fa").write_text((d / "v.fa").read_text() + f">y\n{'T' * 60}\n")   # tiny hit on chrY -> must stay unplaced
    (d / "v.paf").write_text((d / "v.paf").read_text() + "y\t60\t0\t60\t+\tchrY\t1000\t0\t60\t55\t60\t60\n")
    (d / "h.fa").write_text(f">x\n{'A' * 100}\n")
    (d / "h.paf").write_text("x\t100\t0\t100\t+\tchr2\t1000\t0\t100\t90\t100\t60\n")
    ns = argparse.Namespace(cand=[f"verkko={d}/v.fa:{d}/v.paf", f"hifiasm={d}/h.fa:{d}/h.paf"], prefix="T",
                            out_dir=str(d), gap_size=100, min_span=0.95, min_block=10, min_assign_frac=0.3, tel_repeats=8, min_chrom_cov=0.3, cov_tie=0.02)
    run(ns)
    sel = {r.split("\t")[0]: r.split("\t") for r in (d / "T_selection.tsv").read_text().splitlines()[1:]}
    assert sel["chr1"][1] == "single" and sel["chr1"][6] == "True" and sel["chr1"][7] == "True", sel["chr1"]
    assert sel["chr2"][1] == "scaffold" and sel["chr2"][2] == "verkko" and sel["chr2"][3] == "c,b", sel["chr2"]
    assert sel["chr2"][4] == str(450 + 100 + 450) and sel["chr2"][5] == "1", sel["chr2"]
    fa = dict(read_fasta(d / "T_scaffolds.fa"))
    assert fa["T_chr2"] == "G" * 450 + "N" * 100 + revcomp("C" * 450), "order/orientation"
    assert "chrY" not in sel and "\ty\t" in (d / "T_unplaced.tsv").read_text(), "low-coverage chromosome must be skipped"
    assert "junk" in (d / "T_unplaced.tsv").read_text() and "\tx\t" in (d / "T_unplaced.tsv").read_text()
    assert telomere_ends(left + "A" * 50, 8) == (True, False) and telomere_ends(right, 8) == (False, True)
    assert merge_len([(0, 10), (5, 15), (20, 25)]) == 20
    # overlapping fragments must not beat one long contig: union 600 vs 580, within tie -> fewer contigs
    rec = lambda n, ivs: (n, {"tspan": merge_len(ivs), "tblocks": ivs, "pos": ivs[0][0]}, 1, False, False)
    frag = [rec("f1", [(0, 400)]), rec("f2", [(200, 600)]), rec("f3", [(100, 500)])]   # spans sum 1200
    assert choose("chrZ", 1000, {"verkko": frag, "hifiasm": [rec("h1", [(10, 590)])]}, 0.95)[0] == "hifiasm"
    assert choose("chrZ", 1000, {"verkko": frag, "hifiasm": [rec("h1", [(10, 400)])]}, 0.95)[0] == "verkko"
    print("selftest OK", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cand", action="append", default=[], help="ASSEMBLER=contigs.fa:contigs_vs_template.paf (repeatable)")
    ap.add_argument("--prefix", default="asm")
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--gap-size", type=int, default=100)
    ap.add_argument("--min-span", type=float, default=0.95, help="fraction of the chromosome one contig must span to be used alone")
    ap.add_argument("--min-block", type=int, default=10_000, help="ignore alignment blocks shorter than this (query bp)")
    ap.add_argument("--min-assign-frac", type=float, default=0.3, help="min fraction of a contig aligned to one chromosome")
    ap.add_argument("--min-chrom-cov", type=float, default=0.3, help="skip a chromosome whose selected contigs cover less than this fraction of the template")
    ap.add_argument("--cov-tie", type=float, default=0.02, help="scaffold mode: assemblers within this fraction of the chromosome of the best union coverage tie; fewest contigs wins")
    ap.add_argument("--tel-repeats", type=int, default=8, help="min tandem telomeric repeats at a contig end")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        return selftest()
    if not args.cand:
        ap.error("at least one --cand is required")
    run(args)


if __name__ == "__main__":
    main()
