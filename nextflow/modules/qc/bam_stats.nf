// samtools stats + flagstat for delivered BAMs (BGI); quickcheck fails on a truncated BAM
process BAM_STATS {
    tag "${sample_id}"
    label 'process_medium'
    conda "${projectDir}/envs/samtools.lock.txt"
    publishDir { "${params.outdir}/qc/bam_stats" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), path(bam)

    output:
    tuple val(sample_id), path("${sample_id}.stats.txt"), path("${sample_id}.flagstat.txt"), emit: stats
    path "versions.yml", emit: versions

    script:
    """
    samtools quickcheck -v ${bam}
    samtools stats -@ ${task.cpus} ${bam} > ${sample_id}.stats.txt
    samtools flagstat -@ ${task.cpus} ${bam} > ${sample_id}.flagstat.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}.stats.txt ${sample_id}.flagstat.txt
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
