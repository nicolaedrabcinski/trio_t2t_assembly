#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = []
# [tool.uv]
# exclude-newer = "2026-11-22T00:00:00Z"
# ///
"""Print the homozygous coverage peak of a meryl k-mer histogram ("<multiplicity>\\t<count>" lines).

The error k-mers form a falling curve at low multiplicity; the first local minimum ends it. Above it,
the highest point is the heterozygous or the homozygous peak; if a peak of at least 25% of that height
sits near twice its multiplicity, that one is the homozygous peak (diploid genome).
"""
import sys


def main(path: str) -> None:
    hist = {}
    with open(path) as fh:
        for line in fh:
            parts = line.split()
            if len(parts) >= 2:
                hist[int(parts[0])] = int(parts[1])
    xs = sorted(hist)
    if len(xs) < 5:
        sys.exit(f"{path}: histogram too short")
    # end of the error curve: first multiplicity where the count starts to rise
    start = next((x for x, nxt in zip(xs, xs[1:]) if hist[nxt] > hist[x]), None)
    if start is None:
        sys.exit(f"{path}: no peak above the error curve")
    tail = [x for x in xs if x >= start and x < 10000]
    top = max(tail, key=lambda x: hist[x])
    window = [x for x in tail if 1.6 * top <= x <= 2.4 * top]
    if window:
        top2 = max(window, key=lambda x: hist[x])
        if hist[top2] >= 0.25 * hist[top]:
            top = top2
    print(top)


if __name__ == "__main__":
    main(sys.argv[1])
