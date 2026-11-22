// DeepVariant 1.6.1 (version used by the paper), CPU, from its official container.
// Calls small variants of the haplotype-binned HiFi reads against one haplotype assembly.
process DEEPVARIANT {
    tag "${sample_id}_${hap}"
    label 'process_high'
    container 'google/deepvariant:1.6.1'
    publishDir { "${params.outdir}/polishing/${sample_id}/deepvariant" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(assembly), path(fai), path(bam), path(bai)

    output:
    tuple val(sample_id), val(hap), path(assembly), path("${sample_id}_${hap}.deepvariant.vcf.gz"), emit: vcf
    path "versions.yml", emit: versions

    script:
    """
    /opt/deepvariant/bin/run_deepvariant \\
        --model_type=PACBIO \\
        --ref=${assembly} \\
        --reads=${bam} \\
        --output_vcf=${sample_id}_${hap}.deepvariant.vcf.gz \\
        --num_shards=${task.cpus} \\
        --intermediate_results_dir=dv_tmp

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        deepvariant: 1.6.1
    END_VERSIONS
    """

    stub:
    """
    echo | gzip > ${sample_id}_${hap}.deepvariant.vcf.gz
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
