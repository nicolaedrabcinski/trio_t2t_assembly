process BAM_TO_FASTQ {
    tag "$sample_id"
    label 'process_medium'
    conda "${projectDir}/envs/samtools.lock.txt"
    publishDir "${params.outdir}/utils/bam2fastq", mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), path(bam)

    output:
    tuple val(sample_id), path("${sample_id}_R1.fastq.gz"), path("${sample_id}_R2.fastq.gz"), emit: reads
    path "versions.yml", emit: versions

    script:
    """
    samtools sort -n -@ ${task.cpus} -m 3G ${bam} | \\
        samtools fastq -@ ${task.cpus} \\
            -1 ${sample_id}_R1.fastq.gz \\
            -2 ${sample_id}_R2.fastq.gz \\
            -0 /dev/null -s /dev/null -N

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    """
    echo | gzip > ${sample_id}_R1.fastq.gz
    echo | gzip > ${sample_id}_R2.fastq.gz
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
