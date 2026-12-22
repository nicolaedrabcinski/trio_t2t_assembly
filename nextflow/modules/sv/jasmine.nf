process JASMINE_MERGE {
    // Paper (Sarashetti et al. 2025, Methods "Genome Comparison"): a consensus set per haplotype from SVs found
    // by both SyRI and svim-asm (max_dist=1000 min_support=2), then the two haplotypes merged with
    // max_dist=1000 min_support=1. Called twice: label <hap> (one haplotype, 2 VCFs) and label 'merged'.
    // Before 22.12.2026 all 4 VCFs went into one merge with min_support=2, so an SV seen by one tool in both
    // haplotypes passed and an SV seen by both tools in one haplotype counted the same as any other pair.
    tag "${sample_id}_${label}"
    label 'process_medium'
    conda "${projectDir}/envs/jasmine.lock.txt"
    publishDir { "${params.outdir}/sv/${sample_id}/merged" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(label), path(vcfs, stageAs: 'vcf*/*'), val(min_support)   // input VCFs may share file names

    output:
    tuple val(sample_id), val(label), path("${sample_id}_${label}_sv.vcf"), emit: vcf
    path "versions.yml", emit: versions

    script:
    def vcf_list = vcfs.collect { it.toString() }.join('\n')
    """
    printf '${vcf_list}' | tr ' ' '\\n' > vcf_list.txt
    jasmine \\
        file_list=vcf_list.txt \\
        out_file=${sample_id}_${label}_sv.vcf \\
        max_dist=1000 \\
        min_support=${min_support} \\
        threads=${task.cpus}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        jasmine: \$(jasmine --version 2>&1 | head -1)
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_${label}_sv.vcf
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
