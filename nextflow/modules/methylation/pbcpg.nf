process PBCPG {
    tag "${sample_id}_${hap}"
    label 'process_high'
    conda "${projectDir}/envs/pbcpg.lock.txt"
    publishDir { "${params.outdir}/methylation/${sample_id}/pb_cpg" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(bam), path(bai), path(assembly)

    output:
    tuple val(sample_id), val(hap), path("${sample_id}_${hap}_cpg_combined.bed"), emit: cpg_bed
    path "versions.yml", emit: versions

    script:
    """
    aligned_bam_to_cpg_scores \\
        --bam ${bam} \\
        --ref ${assembly} \\
        --output-prefix ${sample_id}_${hap}_cpg \\
        --threads ${task.cpus} \\
        --model pileup_calling_model.v1.pb

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pb-cpg-tools: \$(aligned_bam_to_cpg_scores --version 2>&1 | head -1)
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_${hap}_cpg_combined.bed
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
