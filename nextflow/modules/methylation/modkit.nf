process MODKIT {
    tag "${sample_id}_${hap}"
    label 'process_high'
    conda "${projectDir}/envs/modkit.lock.txt"
    publishDir { "${params.outdir}/methylation/${sample_id}/modkit" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(bam), path(bai), path(assembly), path(fai)

    output:
    tuple val(sample_id), val(hap), path("${sample_id}_${hap}_cpg.bed"), emit: cpg_bed
    path "versions.yml", emit: versions

    script:
    // modkit 0.6 dropped --preset; "traditional" was --cpg --combine-strands with 5hmC ignored
    """
    modkit pileup \\
        ${bam} \\
        ${sample_id}_${hap}_cpg.bed \\
        --ref ${assembly} \\
        --modified-bases 5mC \\
        --cpg \\
        --combine-strands \\
        --threads ${task.cpus} \\
        --filter-threshold 0.66

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        modkit: \$(modkit --version 2>&1 | head -1 | sed 's/mod_kit //')
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_${hap}_cpg.bed
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
