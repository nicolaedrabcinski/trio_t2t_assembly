process SAMTOOLS_FAIDX {
    tag "$sample_id"
    label 'process_low'
    conda "${projectDir}/envs/samtools.lock.txt"
    publishDir { "${params.outdir}/assembly/${sample_id}" }, mode: params.publish_dir_mode, saveAs: { f -> f.endsWith('.fai') ? f : null }

    input:
    tuple val(sample_id), val(hap), path(fasta)

    output:
    tuple val(sample_id), val(hap), path(fasta), path("${fasta}.fai"), emit: fasta_fai
    path "versions.yml", emit: versions

    script:
    """
    samtools faidx ${fasta}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    """
    touch ${fasta}.fai
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
