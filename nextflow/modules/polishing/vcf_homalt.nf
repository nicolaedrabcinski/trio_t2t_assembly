// Keep PASS homozygous-ALT calls: reads binned to one haplotype that all disagree with it = assembly error
process VCF_HOMALT {
    tag "${sample_id}_${hap}"
    label 'process_low'
    conda "${projectDir}/envs/bcftools.lock.txt"

    input:
    tuple val(sample_id), val(hap), path(assembly), path(vcf)

    output:
    tuple val(sample_id), val(hap), path(assembly), path("${sample_id}_${hap}.homalt.vcf.gz"), emit: vcf
    path "versions.yml", emit: versions

    script:
    """
    bcftools view -f PASS -i 'GT="AA"' -Oz -o ${sample_id}_${hap}.homalt.vcf.gz ${vcf}
    bcftools index -t ${sample_id}_${hap}.homalt.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -1 | sed 's/bcftools //')
    END_VERSIONS
    """

    stub:
    """
    echo | gzip > ${sample_id}_${hap}.homalt.vcf.gz
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
