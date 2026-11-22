process SEQKIT_STATS {
    tag "$sample_id"
    label 'process_low'
    conda "${projectDir}/envs/seqkit.lock.txt"
    publishDir "${params.outdir}/qc/seqkit", mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(data_type), path(reads)

    output:
    tuple val(sample_id), val(data_type), path("${sample_id}_${data_type}_stats.tsv"), emit: stats
    path "versions.yml", emit: versions

    script:
    """
    seqkit stats -a -T ${reads} > ${sample_id}_${data_type}_stats.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        seqkit: \$(seqkit version | sed 's/seqkit v//')
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_${data_type}_stats.tsv
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
