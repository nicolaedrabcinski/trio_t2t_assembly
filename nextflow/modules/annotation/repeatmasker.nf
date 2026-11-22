process REPEATMASKER {
    tag "${sample_id}_${hap}"
    label 'process_very_high'
    conda "${projectDir}/envs/repeatmasker.lock.txt"
    publishDir { "${params.outdir}/annotation/${sample_id}/repeatmasker" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(assembly)

    output:
    tuple val(sample_id), val(hap), path("${assembly}.masked"),   emit: masked
    tuple val(sample_id), val(hap), path("${assembly}.out"),      emit: out
    tuple val(sample_id), val(hap), path("${assembly}.gff"),      emit: gff
    path "versions.yml", emit: versions

    script:
    """
    RepeatMasker \\
        -species human \\
        -pa ${task.cpus} \\
        -gff \\
        -xsmall \\
        ${assembly}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        repeatmasker: \$(RepeatMasker --version 2>&1 | head -1 | sed 's/RepeatMasker version //')
    END_VERSIONS
    """

    stub:
    """
    touch ${assembly}.masked
    touch ${assembly}.out
    touch ${assembly}.gff
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
