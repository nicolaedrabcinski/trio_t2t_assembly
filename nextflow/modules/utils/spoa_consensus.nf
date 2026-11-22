// SPOA: generate consensus from multi-FASTA (telomere patching / local reassembly)
process SPOA_CONSENSUS {
    tag "$sample_id"
    label 'process_medium'
    conda "${projectDir}/envs/spoa.lock.txt"
    publishDir { "${params.outdir}/assembly/${sample_id}/telomere_patch" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(region), path(reads_fasta)

    output:
    tuple val(sample_id), val(region), path("${sample_id}_${region}_consensus.fa"), emit: consensus
    path "versions.yml", emit: versions

    script:
    """
    spoa ${reads_fasta} > ${sample_id}_${region}_consensus.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        spoa: \$(spoa --version 2>&1 | head -1)
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_${region}_consensus.fa
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
