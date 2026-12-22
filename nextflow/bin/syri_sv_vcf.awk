#!/usr/bin/env -S awk -F\t -f
# SyRI VCF -> SVs only, for Jasmine (usage: syri_sv_vcf.awk -v m=MIN_LEN in.vcf > out.vcf).
# SyRI's VCF also holds SNPs, short indels, syntenic/unaligned blocks and the alignments inside rearrangements
# (test_real: 1890 of 1911 records). Kept: INS/DEL changing the length by >= m bp and the rearrangements INV,
# DUP, INVDP, TRANS, INVTR (record ID = type + number); SVTYPE is added, SyRI does not write it.
BEGIN { OFS = "\t" }
/^##/ { print; next }
/^#CHROM/ { print "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">"; print; next }
{
    t = $3; sub(/[0-9]+$/, "", t)
    d = length($5) - length($4)
    if (t == "INS" && d >= m) sv = "INS"
    else if (t == "DEL" && -d >= m) sv = "DEL"
    else if (t == "INV") sv = "INV"
    else if (t == "DUP" || t == "INVDP") sv = "DUP"
    else if (t == "TRANS" || t == "INVTR") sv = "TRA"
    else next
    $8 = $8 ";SVTYPE=" sv
    print
}
