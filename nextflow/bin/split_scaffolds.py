#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = []
# [tool.uv]
# exclude-newer = "2026-11-22T00:00:00Z"
# ///
"""Split scaffolds into length-balanced groups for parallel TGS-GapCloser runs, and merge the results.

Scaffolds are independent for gap filling (each gap is closed from reads spanning its own flanks),
so running the tool per group and concatenating gives the same result as one run. Scaffolds without
any N are not sent to the tool at all: there is nothing to close.

  split_scaffolds.py split --fasta in.fa --groups 4 --prefix P     -> P.group{1..k}.fa, P.passthrough.fa
  split_scaffolds.py merge --expect in.fa --out out.fa --parts g1.fa g2.fa --passthrough P.passthrough.fa
                           [--name-maps g1.name_map g2.name_map]
  split_scaffolds.py --selftest
"""
import argparse
import heapq
import re
import sys
from pathlib import Path

HAS_GAP = re.compile("N", re.IGNORECASE)


def read_fasta(path):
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


def write(fh, name, seq):
    fh.write(f">{name}\n{seq}\n")


def split(args):
    gapped, n_pass = [], 0
    with open(f"{args.prefix}.passthrough.fa", "w") as pas:
        for name, seq in read_fasta(args.fasta):
            if HAS_GAP.search(seq):
                gapped.append((len(seq), name, seq))
            else:
                write(pas, name, seq)
                n_pass += 1
    k = max(1, min(args.groups, len(gapped)))
    heap = [(0, i) for i in range(k)]                # longest-first greedy balancing by total length
    groups = [[] for _ in range(k)]
    for ln, name, seq in sorted(gapped, reverse=True):
        load, i = heapq.heappop(heap)
        groups[i].append((name, seq))
        heapq.heappush(heap, (load + ln, i))
    n_groups = 0
    for i, g in enumerate(groups, 1):
        if not g:
            continue
        with open(f"{args.prefix}.group{i}.fa", "w") as fh:
            for name, seq in g:
                write(fh, name, seq)
        n_groups += 1
    print(f"{len(gapped)} scaffolds with gaps -> {n_groups} groups; {n_pass} gapless passed through", file=sys.stderr)


def merge(args):
    expect = {name: len(seq) for name, seq in read_fasta(args.expect)}
    maps = []
    for m in args.name_maps or []:
        maps.append({a: b for a, b in (l.rstrip("\n").split("\t")[:2] for l in open(m) if l.strip())})
    records, seen = [], set()
    for idx, part in enumerate(args.parts):
        for name, seq in read_fasta(part):
            if name not in expect and maps and name in maps[idx]:
                name = maps[idx][name]               # tool output used its internal numeric ids
            records.append((name, seq))
    if args.passthrough and Path(args.passthrough).exists():
        records.extend(read_fasta(args.passthrough))
    names = [n for n, _ in records]
    if set(names) != set(expect) or len(names) != len(expect):
        missing, extra = set(expect) - set(names), set(names) - set(expect)
        sys.exit(f"ERROR: merged names differ from input: {len(missing)} missing (e.g. {sorted(missing)[:3]}), "
                 f"{len(extra)} unexpected (e.g. {sorted(extra)[:3]}), {len(names)} vs {len(expect)} records")
    order = {n: i for i, n in enumerate(expect)}
    records.sort(key=lambda r: order[r[0]])
    grown = 0
    with open(args.out, "w") as fh:
        for name, seq in records:
            write(fh, name, seq)
            grown += len(seq) - expect[name]
    print(f"merged {len(records)} scaffolds; net length change {grown:+,d} bp", file=sys.stderr)


def selftest():
    import os
    import tempfile
    d = Path(tempfile.mkdtemp())
    os.chdir(d)
    seqs = {"c1": "A" * 50, "s1": "A" * 100 + "N" * 10 + "C" * 100, "s2": "G" * 40 + "N" * 5 + "G" * 40,
            "s3": "T" * 60 + "N" * 5 + "T" * 60, "s4": "A" * 30 + "N" + "A" * 30}
    with open("in.fa", "w") as fh:
        for n, s in seqs.items():
            write(fh, n, s)
    split(argparse.Namespace(fasta="in.fa", groups=2, prefix="P"))
    groups = sorted(Path(".").glob("P.group*.fa"))
    assert len(groups) == 2 and [n for n, _ in read_fasta("P.passthrough.fa")] == ["c1"]
    loads = [sum(len(s) for _, s in read_fasta(g)) for g in groups]
    assert max(loads) - min(loads) <= 120, loads
    for g in groups:                                   # emulate the tool: close gaps, use numeric ids for one part
        with open(f"{g.stem}.out.fa", "w") as fh:
            for i, (n, s) in enumerate(read_fasta(g), 1):
                write(fh, i if g == groups[0] else n, s.replace("N", "A"))
        with open(f"{g.stem}.name_map", "w") as fh:
            for i, (n, _) in enumerate(read_fasta(g), 1):
                fh.write(f"{i}\t{n}\n")
    merge(argparse.Namespace(expect="in.fa", out="out.fa", passthrough="P.passthrough.fa",
                             parts=[f"{g.stem}.out.fa" for g in groups], name_maps=[f"{g.stem}.name_map" for g in groups]))
    out = dict(read_fasta("out.fa"))
    assert list(out) == list(seqs) and "N" not in "".join(out.values()), list(out)
    try:                                               # a lost scaffold must fail loudly
        merge(argparse.Namespace(expect="in.fa", out="bad.fa", passthrough=None,
                                 parts=[f"{groups[0].stem}.out.fa"], name_maps=[f"{groups[0].stem}.name_map"]))
    except SystemExit as e:
        assert "differ" in str(e)
    else:
        raise AssertionError("merge accepted incomplete input")
    print("selftest OK", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--selftest", action="store_true")
    sub = ap.add_subparsers(dest="cmd")
    s = sub.add_parser("split")
    s.add_argument("--fasta", required=True)
    s.add_argument("--groups", type=int, default=4)
    s.add_argument("--prefix", required=True)
    m = sub.add_parser("merge")
    m.add_argument("--expect", required=True)
    m.add_argument("--out", required=True)
    m.add_argument("--parts", nargs="*", default=[])
    m.add_argument("--passthrough")
    m.add_argument("--name-maps", nargs="*")
    args = ap.parse_args()
    if args.selftest:
        return selftest()
    {"split": split, "merge": merge}.get(args.cmd, lambda _: ap.error("command required"))(args)


if __name__ == "__main__":
    main()
