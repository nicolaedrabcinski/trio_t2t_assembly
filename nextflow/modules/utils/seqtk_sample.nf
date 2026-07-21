process SEQTK_SAMPLE {
    tag "${sample_id} ${fraction}"
    label 'process_medium'
    publishDir { "${params.outdir}/utils/subsampled/${sample_id}" }, mode: 'symlink'

    input:
    tuple val(sample_id), path(r1), path(r2), val(fraction)

    output:
    tuple val(sample_id), path("${sample_id}_sub_R1.fastq.gz"), path("${sample_id}_sub_R2.fastq.gz"), emit: reads
    path "versions.yml", emit: versions

    script:
    """
    seqtk sample -s 42 ${r1} ${fraction} | gzip -1 > ${sample_id}_sub_R1.fastq.gz
    seqtk sample -s 42 ${r2} ${fraction} | gzip -1 > ${sample_id}_sub_R2.fastq.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        seqtk: \$(seqtk 2>&1 | grep Version | sed 's/Version: //')
    END_VERSIONS
    """
}
