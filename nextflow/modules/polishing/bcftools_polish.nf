process BCFTOOLS_POLISH {
    tag "$sample_id"
    label 'process_medium'
    conda "${projectDir}/envs/bcftools.lock.txt"
    publishDir { "${params.outdir}/polishing/${sample_id}/polished" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(assembly), path(vcf)

    output:
    tuple val(sample_id), val(hap), path("${sample_id}_${hap}_polished.fa"), emit: assembly
    path "versions.yml", emit: versions

    script:
    """
    bcftools sort -Oz -o polishing.vcf.gz ${vcf}
    bcftools index -t polishing.vcf.gz
    bcftools consensus \\
        -f ${assembly} \\
        -H 1 \\
        polishing.vcf.gz \\
        > ${sample_id}_${hap}_polished.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -1 | sed 's/bcftools //')
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_${hap}_polished.fa
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
