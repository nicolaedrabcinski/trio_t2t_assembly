// CRAQ: regional and structural assembly errors from read clipping (HiFi + Illumina alignments)
process CRAQ {
    tag "${sample_id}_${hap}"
    label 'process_high'
    conda "${projectDir}/envs/craq.lock.txt"
    publishDir { "${params.outdir}/eval/${sample_id}/craq/${hap}" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(assembly), path(hifi_bam), path(hifi_bai), path(ngs_bam), path(ngs_bai)

    output:
    tuple val(sample_id), val(hap), path("craq_out"), emit: results
    path "versions.yml", emit: versions

    script:
    """
    craq -g ${assembly} -sms ${hifi_bam} -ngs ${ngs_bam} -t ${task.cpus} -D craq_out

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        craq: \$(craq --version 2>&1 | head -1 || echo 1.10)
    END_VERSIONS
    """

    stub:
    """
    mkdir -p craq_out
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
