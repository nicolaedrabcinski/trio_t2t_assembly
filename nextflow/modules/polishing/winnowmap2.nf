process WINNOWMAP2 {
    tag "${sample_id}_${hap}_${read_type}"
    label 'process_high'
    conda "${projectDir}/envs/winnowmap2.lock.txt"
    publishDir { "${params.outdir}/polishing/${sample_id}/${hap}" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(assembly), path(reads)
    val read_type   // 'hifi' | 'ont' | 'short'

    output:
    tuple val(sample_id), val(hap), val(read_type),
        path("${sample_id}_${hap}_${read_type}.bam"),
        path("${sample_id}_${hap}_${read_type}.bam.bai"),
        emit: bam_bai
    path "versions.yml", emit: versions

    script:
    def preset = read_type == 'hifi' ? 'map-pb' : (read_type == 'ont' ? 'map-ont' : 'sr')
    """
    # Build repetitive k-mer list for repeat-aware alignment
    meryl k=15 count output rep_k15.meryl ${assembly}
    meryl print greater-than distinct=0.9998 rep_k15.meryl > repetitive_k15.txt

    winnowmap \\
        -W repetitive_k15.txt \\
        -ax ${preset} \\
        -t ${task.cpus} \\
        ${assembly} ${reads} | \\
    samtools sort -@ ${task.cpus} -o ${sample_id}_${hap}_${read_type}.bam

    samtools index ${sample_id}_${hap}_${read_type}.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        winnowmap: \$(winnowmap --version 2>&1 | head -1)
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_${hap}_${read_type}.bam
    touch ${sample_id}_${hap}_${read_type}.bam.bai
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
