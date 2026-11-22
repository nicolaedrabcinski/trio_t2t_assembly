process SNIFFLES {
    tag "$sample_id"
    label 'process_medium'
    conda "${projectDir}/envs/sniffles.lock.txt"
    publishDir { "${params.outdir}/polishing/${sample_id}/sniffles" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(bam), path(bai)

    output:
    tuple val(sample_id), val(hap), path("${sample_id}_${hap}_sniffles.vcf.gz"), emit: vcf
    path "versions.yml", emit: versions

    script:
    """
    sniffles \\
        --input ${bam} \\
        --vcf ${sample_id}_${hap}_sniffles.vcf.gz \\
        --threads ${task.cpus} \\
        --sample-id ${sample_id}_${hap}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        sniffles: \$(sniffles --version 2>&1 | head -1 | sed 's/Sniffles2, Version //')
    END_VERSIONS
    """

    stub:
    """
    echo | gzip > ${sample_id}_${hap}_sniffles.vcf.gz
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
