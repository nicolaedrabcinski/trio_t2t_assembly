#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = []
# [tool.uv]
# exclude-newer = "2026-11-22T00:00:00Z"
# ///
"""One summary of the final diploid assembly: contiguity and T2T status, base accuracy (Merqury), phasing
(yak trioeval), gene completeness (compleasm), telomere patching, Inspector, CRAQ and Flagger, next to the
targets of Sarashetti et al. 2025 (I002C).

Inputs are given as --<kind> <hap>=<path> (hap: hap1_paternal | hap2_maternal | diploid); missing kinds
are reported as "-". Writes <sample>_assembly_summary.md and <sample>_assembly_summary.tsv.
"""
import argparse
import pathlib
import re

HAPS = ["hap1_paternal", "hap2_maternal"]
TARGETS = {  # paper, I002C: maternal / paternal
    "NG50": {"hap1_paternal": "146.27 Mb", "hap2_maternal": "154.89 Mb"},
    "QV (Merqury)": {"hap1_paternal": "83.08", "hap2_maternal": "82.05"},
}


def kv(path):
    out = {}
    for line in pathlib.Path(path).read_text().splitlines():
        f = line.split("\t")
        if len(f) >= 2:
            out[f[0]] = f[1]
    return out


def mb(x):
    return f"{int(x) / 1e6:.2f} Mb" if str(x).isdigit() else x


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample", required=True)
    for kind in ["t2t_summary", "t2t_status", "trioeval", "compleasm", "telomeres", "inspector", "craq",
                 "flagger", "merqury_qv", "merqury_completeness"]:
        ap.add_argument(f"--{kind}", action="append", default=[], metavar="HAP=PATH")
    a = ap.parse_args()
    files = {}
    for kind, items in vars(a).items():
        if kind == "sample":
            continue
        for item in items:
            hap, path = item.split("=", 1)
            files.setdefault(kind, {})[hap] = path
    return a.sample, files


def main():
    sample, f = parse_args()
    m = {h: {} for h in HAPS}  # metric -> value per haplotype
    for h, p in f.get("t2t_summary", {}).items():
        s = kv(p)
        m[h].update({"Sequences": s.get("sequences", "-"), "Total length": mb(s.get("total_length", "-")),
                     "N50": mb(s.get("N50", "-")), "NG50": mb(s.get("NG50", "-")), "Gaps": s.get("gaps", "-"),
                     "T2T sequences": s.get("t2t_sequences", "-")})
    for h, p in f.get("trioeval", {}).items():
        for line in pathlib.Path(p).read_text().splitlines():
            parts = line.split("\t")
            if parts[0] == "W":
                m[h]["Switch error"] = parts[-1]
            elif parts[0] == "H":
                m[h]["Hamming error"] = parts[-1]
    for h, p in f.get("compleasm", {}).items():
        for line in pathlib.Path(p).read_text().splitlines():
            g = re.match(r"^([SDFIM]):([\d.]+%)", line)
            if g:
                m[h][f"compleasm {g.group(1)}"] = g.group(2)
    for h, p in f.get("telomeres", {}).items():
        rows = [l.split("\t") for l in pathlib.Path(p).read_text().splitlines()[1:]]
        m[h]["Telomeres present / patched / missing"] = "/".join(
            str(sum(r[2] == s for r in rows)) for s in ("present", "patched", "missing"))
    for h, p in f.get("inspector", {}).items():
        stats = pathlib.Path(p) / "summary_statistics"
        if stats.exists():
            for line in stats.read_text().splitlines():
                if re.search(r"structural error|small-scale|QV", line, re.I) and "\t" in line:
                    k, v = line.rsplit("\t", 1)
                    v = v.strip()
                    m[h][f"Inspector {k.strip()}"] = f"{float(v):.2f}" if "." in v else v
    for h, p in f.get("craq", {}).items():
        reports = list(pathlib.Path(p).rglob("out_final.Report"))
        if reports:
            # Short Report: "#Chr Covered.Rate ... Avg.CRE(R-AQI) Avg.CSE(S-AQI)", then a "Genome" row whose
            # CRE/CSE cells read "<mean>(<AQI>)"
            header, genome = None, None
            for line in reports[0].read_text().splitlines():
                cells = line.split("\t")
                if cells[0] == "#Chr":
                    header = cells
                elif cells[0] == "Genome" and header:
                    genome = dict(zip(header, cells))
            if genome:
                aqi = lambda cell: re.search(r"\(([\d.]+)\)", cell).group(1)
                m[h]["CRAQ R-AQI (regional)"] = f"{float(aqi(genome['Avg.CRE(R-AQI)'])):.2f}"
                m[h]["CRAQ S-AQI (structural)"] = f"{float(aqi(genome['Avg.CSE(S-AQI)'])):.2f}"
                m[h]["CRAQ covered rate"] = f"{100 * float(genome['Covered.Rate']):.2f}%"
    for p in f.get("merqury_qv", {}).values():
        for line in pathlib.Path(p).read_text().splitlines():
            parts = line.split("\t")
            for h in HAPS:
                if h in parts[0] and len(parts) >= 4:
                    m[h]["QV (Merqury)"] = f"{float(parts[3]):.2f}"
    for p in f.get("merqury_completeness", {}).values():
        for line in pathlib.Path(p).read_text().splitlines():
            parts = line.split("\t")
            for h in HAPS:
                if h in parts[0] and len(parts) >= 5:
                    m[h]["k-mer completeness"] = f"{float(parts[4]):.2f}%"

    metrics = list(dict.fromkeys(k for h in HAPS for k in m[h]))
    # metrics this pipeline adds on top of the paper's evaluation
    extra = lambda k: k in ("Switch error", "Hamming error") or k.startswith("compleasm")
    md = [f"# Assembly summary: {sample}", "",
          "| Metric | hap1 (paternal) | hap2 (maternal) | Target hap1 / hap2 (paper) |", "|---|---|---|---|"]
    tsv = ["metric\thap1_paternal\thap2_maternal"]
    for k in metrics:
        t = TARGETS.get(k)
        tgt = f"{t['hap1_paternal']} / {t['hap2_maternal']}" if t else ""
        label = f"{k} ¹" if extra(k) else k
        md.append(f"| {label} | {m[HAPS[0]].get(k, '-')} | {m[HAPS[1]].get(k, '-')} | {tgt} |")
        tsv.append(f"{k}\t{m[HAPS[0]].get(k, '-')}\t{m[HAPS[1]].get(k, '-')}")
    md += ["", "¹ Not in Sarashetti et al. 2025: added by this pipeline (yak trioeval, compleasm)."]
    for p in f.get("flagger", {}).values():
        md += ["", "## Flagger (diploid, HMM-Flagger)", "", "```", pathlib.Path(p).read_text().strip(), "```"]
    for h in HAPS:
        p = f.get("t2t_status", {}).get(h)
        if p:
            lines = pathlib.Path(p).read_text().splitlines()
            md += ["", f"## T2T status per sequence: {h}", "", "| " + " | ".join(lines[0].split("\t")) + " |",
                   "|" + "---|" * len(lines[0].split("\t"))]
            md += ["| " + " | ".join(l.split("\t")) + " |" for l in lines[1:] if l]
    pathlib.Path(f"{sample}_assembly_summary.md").write_text("\n".join(md) + "\n")
    pathlib.Path(f"{sample}_assembly_summary.tsv").write_text("\n".join(tsv) + "\n")


if __name__ == "__main__":
    main()
