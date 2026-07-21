process LIFTOFF {
    tag "${sample_id}_${hap}"
    label 'process_high'
    publishDir { "${params.outdir}/annotation/${sample_id}/liftoff" }, mode: 'copy'

    input:
    tuple val(sample_id), val(hap), path(assembly)
    path ref
    path gtf

    output:
    tuple val(sample_id), val(hap), path("${sample_id}_${hap}_liftoff.gff3"), emit: gff3
    tuple val(sample_id), val(hap), path("${sample_id}_${hap}_unmapped.txt"),  emit: unmapped
    path "versions.yml", emit: versions

    script:
    """
    liftoff \\
        -g ${gtf} \\
        -o ${sample_id}_${hap}_liftoff.gff3 \\
        -u ${sample_id}_${hap}_unmapped.txt \\
        -p ${task.cpus} \\
        -sc 0.95 \\
        ${assembly} ${ref}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        liftoff: \$(liftoff --version 2>&1 | head -1 | sed 's/Liftoff v//')
    END_VERSIONS
    """
}
