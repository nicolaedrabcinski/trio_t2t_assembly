process SYRI {
    tag "${sample_id}_${hap}"
    label 'process_medium'
    conda "${projectDir}/envs/syri.lock.txt"
    publishDir { "${params.outdir}/sv/${sample_id}/syri" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(assembly), path(ref)

    output:
    tuple val(sample_id), val(hap), path("${sample_id}_${hap}.syri.out"), emit: sv_calls
    tuple val(sample_id), val(hap), path("${sample_id}_${hap}.syri.sv.vcf"), emit: vcf
    tuple val(sample_id), val(hap), path("${sample_id}_${hap}.syri.vcf"), emit: vcf_all
    path "versions.yml", emit: versions

    script:
    """
    # SyRI needs the same chromosome set in both genomes ("Unequal number of chromosomes", trio1
    # 22.12.2026: chm13v2.0 has chrY and chrM, the daughter's haplotypes chr1-22 + X): the reference is
    # cut to the chromosomes of the assembly, whose names are <sample>_<hap>_<reference chromosome>
    grep '^>' ${assembly} | sed 's/^>//; s/[[:space:]].*//; s/^${sample_id}_${hap}_//' > query_chroms.txt
    samtools faidx ${ref} -r query_chroms.txt -o ref_chroms.fa

    # SyRI needs =/X CIGAR operations (--eqx); --prefix is prepended to its fixed names (syri.out, syri.vcf)
    minimap2 -t ${task.cpus} -ax asm5 --eqx -r2k ref_chroms.fa ${assembly} \\
        | samtools sort -@ 4 -o ${sample_id}_${hap}_vs_ref.bam
    samtools index ${sample_id}_${hap}_vs_ref.bam

    syri \\
        -c ${sample_id}_${hap}_vs_ref.bam \\
        -r ref_chroms.fa \\
        -q ${assembly} \\
        -F B \\
        --prefix ${sample_id}_${hap}.

    # SVs only, for Jasmine: SyRI's VCF also holds SNPs, short indels, syntenic/unaligned blocks and the
    # alignments inside rearrangements (test_real: 1890 of 1911 records). Kept: INS/DEL changing the length by
    # >= ${params.sv_min_len} bp and the rearrangements INV, DUP, INVDP, TRANS, INVTR; SVTYPE added for Jasmine.
    awk -F'\\t' -v OFS='\\t' -v m=${params.sv_min_len} '
        /^##/ { print; next }
        /^#CHROM/ { print "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\\\"Type of structural variant\\\">"; print; next }
        {
            t = \$3; sub(/[0-9]+\$/, "", t)
            d = length(\$5) - length(\$4)
            if (t == "INS" && d >= m) sv = "INS"
            else if (t == "DEL" && -d >= m) sv = "DEL"
            else if (t == "INV") sv = "INV"
            else if (t == "DUP" || t == "INVDP") sv = "DUP"
            else if (t == "TRANS" || t == "INVTR") sv = "TRA"
            else next
            \$8 = \$8 ";SVTYPE=" sv
            print
        }' ${sample_id}_${hap}.syri.vcf > ${sample_id}_${hap}.syri.sv.vcf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        syri: \$(syri --version 2>&1 | head -1)
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_${hap}.syri.out ${sample_id}_${hap}.syri.vcf ${sample_id}_${hap}.syri.sv.vcf
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
