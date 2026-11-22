// Compute haplotype-specific k-mers: difference(A, B) = k-mers in A but not B
process MERYL_DIFFERENCE {
    tag "${label_a}_minus_${label_b}"
    label 'process_high'
    conda "${projectDir}/envs/meryl.lock.txt"
    publishDir "${params.outdir}/kmer", mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(label_a), path(meryl_a)
    tuple val(label_b), path(meryl_b)
    val out_name

    output:
    path "${out_name}.meryl", emit: meryl_db
    path "versions.yml"     , emit: versions

    script:
    """
    meryl threads=${task.cpus} \\
        difference ${meryl_a} ${meryl_b} \\
        output ${out_name}.meryl

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        meryl: \$(meryl --version 2>&1 | head -1)
    END_VERSIONS
    """

    stub:
    """
    mkdir -p ${out_name}.meryl
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}

// Union of multiple meryl databases (for hybrid Merqury QV)
process MERYL_UNION {
    tag "$out_name"
    label 'process_medium'
    conda "${projectDir}/envs/meryl.lock.txt"
    publishDir "${params.outdir}/kmer", mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    path meryl_dbs
    val out_name

    output:
    path "${out_name}.meryl", emit: meryl_db
    path "versions.yml"     , emit: versions

    script:
    """
    meryl threads=${task.cpus} \\
        union-sum ${meryl_dbs} \\
        output ${out_name}.meryl

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        meryl: \$(meryl --version 2>&1 | head -1)
    END_VERSIONS
    """

    stub:
    """
    mkdir -p ${out_name}.meryl
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
