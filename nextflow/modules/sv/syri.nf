process SYRI {
    tag "${sample_id}_${hap}"
    label 'process_medium'
    conda "${projectDir}/envs/syri.lock.txt"
    publishDir { "${params.outdir}/sv/${sample_id}/syri" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(assembly), path(ref)

    output:
    tuple val(sample_id), val(hap), path("syri.out"), emit: sv_calls
    tuple val(sample_id), val(hap), path("syri.vcf"), emit: vcf
    path "versions.yml", emit: versions

    script:
    """
    # SyRI needs =/X CIGAR operations (--eqx)
    minimap2 -t ${task.cpus} -ax asm5 --eqx -r2k ${ref} ${assembly} \\
        | samtools sort -@ 4 -o ${sample_id}_${hap}_vs_ref.bam
    samtools index ${sample_id}_${hap}_vs_ref.bam

    syri \\
        -c ${sample_id}_${hap}_vs_ref.bam \\
        -r ${ref} \\
        -q ${assembly} \\
        -F B \\
        --prefix syri

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        syri: \$(syri --version 2>&1 | head -1)
    END_VERSIONS
    """

    stub:
    """
    touch syri.out
    touch syri.vcf
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
