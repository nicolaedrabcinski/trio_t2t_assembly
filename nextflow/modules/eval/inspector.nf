process INSPECTOR {
    tag "${sample_id}_${hap}"
    label 'process_high'
    conda "${projectDir}/envs/inspector.lock.txt"
    publishDir { "${params.outdir}/eval/${sample_id}/inspector/${hap}" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(assembly), path(reads)
    val read_type   // "hifi" or "ont"

    output:
    tuple val(sample_id), val(hap), path("inspector_out/"), emit: results
    path "versions.yml", emit: versions

    script:
    def dtype = read_type == 'hifi' ? 'hifi' : 'ont'
    """
    inspector.py \\
        -c ${assembly} \\
        -r ${reads} \\
        -o inspector_out \\
        --datatype ${dtype} \\
        -t ${task.cpus}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        inspector: \$(inspector.py --version 2>&1 | head -1)
    END_VERSIONS
    """

    stub:
    """
    mkdir -p inspector_out
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
