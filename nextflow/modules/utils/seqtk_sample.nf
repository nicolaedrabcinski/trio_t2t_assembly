process SEQTK_SAMPLE {
    tag "${sample_id} ${fraction}"
    label 'process_medium'
    conda "${projectDir}/envs/seqtk.lock.txt"
    publishDir { "${params.outdir}/utils/subsampled/${sample_id}" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), path(r1), path(r2), val(fraction)

    output:
    tuple val(sample_id), path("${sample_id}_sub_R1.fastq.gz"), path("${sample_id}_sub_R2.fastq.gz"), emit: reads
    path "versions.yml", emit: versions

    script:
    """
    cat ${r1} | seqtk sample -s 42 - ${fraction} | gzip -1 > ${sample_id}_sub_R1.fastq.gz
    cat ${r2} | seqtk sample -s 42 - ${fraction} | gzip -1 > ${sample_id}_sub_R2.fastq.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        seqtk: \$(seqtk 2>&1 | grep Version | sed 's/Version: //')
    END_VERSIONS
    """

    stub:
    """
    echo | gzip > ${sample_id}_sub_R1.fastq.gz
    echo | gzip > ${sample_id}_sub_R2.fastq.gz
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
