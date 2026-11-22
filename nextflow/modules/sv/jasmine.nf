process JASMINE_MERGE {
    tag "$sample_id"
    label 'process_medium'
    conda "${projectDir}/envs/jasmine.lock.txt"
    publishDir { "${params.outdir}/sv/${sample_id}/merged" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), path(vcfs, stageAs: 'vcf*/*')   // SyRI and SVIM-asm VCFs of both haplotypes share file names

    output:
    tuple val(sample_id), path("${sample_id}_merged_sv.vcf"), emit: vcf
    path "versions.yml", emit: versions

    script:
    def vcf_list = vcfs.collect { it.toString() }.join('\n')
    """
    printf '${vcf_list}' | tr ' ' '\\n' > vcf_list.txt
    jasmine \\
        file_list=vcf_list.txt \\
        out_file=${sample_id}_merged_sv.vcf \\
        max_dist=1000 \\
        min_support=2 \\
        threads=${task.cpus}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        jasmine: \$(jasmine --version 2>&1 | head -1)
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_merged_sv.vcf
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
