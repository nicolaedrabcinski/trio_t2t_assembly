// NextPolish2: HiFi-read-based polishing of long-read assemblies
// Replaces DeepVariant (which requires GPU/Singularity) for CPU-only polishing.
// Paper equivalent: Winnowmap2 → DeepVariant → merfin → bcftools
// Our approach:     Winnowmap2 → NextPolish2 (integrated HiFi k-mer correction)
process NEXTPOLISH2 {
    tag "${sample_id}_${hap}"
    label 'process_high'
    conda "${projectDir}/envs/nextpolish2.lock.txt"
    publishDir { "${params.outdir}/polishing/${sample_id}/${hap}" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(assembly), path(bam), path(bai), path(yak)

    output:
    tuple val(sample_id), val(hap), path("${sample_id}_${hap}_polished.fa"), emit: assembly
    path "versions.yml", emit: versions

    script:
    """
    nextPolish2 \\
        -t ${task.cpus} \\
        ${bam} \\
        ${assembly} \\
        ${yak} \\
        > ${sample_id}_${hap}_polished.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        nextpolish2: \$(nextPolish2 --version 2>&1 | head -1)
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_${hap}_polished.fa
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
