process GFA_TO_FASTA {
    tag "$sample_id"
    label 'process_low'
    conda "${projectDir}/envs/gawk.lock.txt"
    publishDir { "${params.outdir}/assembly/${sample_id}" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(gfa)

    output:
    tuple val(sample_id), val(hap), path("${sample_id}_${hap}.fa"), emit: fasta
    path "versions.yml", emit: versions

    script:
    """
    awk '/^S/{print ">"\$2"\\n"\$3}' ${gfa} > ${sample_id}_${hap}.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        awk: \$(awk --version | head -1)
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_${hap}.fa
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
