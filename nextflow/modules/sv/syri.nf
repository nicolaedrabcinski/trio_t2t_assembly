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
    set -o pipefail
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
    # SyRI exits 0 on some fatal errors (e.g. the chromosome-count check, 22.12.2026)
    [ -s ${sample_id}_${hap}.syri.vcf ] && [ -s ${sample_id}_${hap}.syri.out ] || { echo "SyRI produced no output" >&2; exit 1; }

    # SVs only (>= ${params.sv_min_len} bp and rearrangements), with SVTYPE, for Jasmine
    syri_sv_vcf.awk -v m=${params.sv_min_len} ${sample_id}_${hap}.syri.vcf > ${sample_id}_${hap}.syri.sv.vcf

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
