process MERFIN_POLISH {
    tag "$sample_id"
    label 'process_high'
    conda "${projectDir}/envs/merfin.lock.txt"
    publishDir { "${params.outdir}/polishing/${sample_id}/merfin" }, mode: params.publish_dir_mode

    input:
    tuple val(sample_id), val(hap), path(assembly), path(vcf), path(meryl_db)

    output:
    tuple val(sample_id), val(hap), path("${sample_id}_${hap}_merfin.polish.vcf"), emit: vcf
    path "versions.yml", emit: versions

    script:
    """
    merfin \\
        -polish \\
        -sequence ${assembly} \\
        -seqmers ${meryl_db} \\
        -readmers ${meryl_db} \\
        -vcf ${vcf} \\
        -output ${sample_id}_${hap}_merfin \\
        -threads ${task.cpus}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        merfin: \$(merfin --version 2>&1 | head -1 | sed 's/merfin //')
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_${hap}_merfin.polish.vcf
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
