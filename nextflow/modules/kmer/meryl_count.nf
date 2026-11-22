process MERYL_COUNT {
    tag "$sample_id"
    label 'process_high'
    conda "${projectDir}/envs/meryl.lock.txt"
    publishDir "${params.outdir}/kmer", mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), path(reads_r1), path(reads_r2)
    val kmer_size

    output:
    tuple val(sample_id), path("${sample_id}_k${kmer_size}.meryl"), emit: meryl_db
    path "versions.yml", emit: versions

    script:
    """
    meryl k=${kmer_size} threads=${task.cpus} memory=${task.memory.toGiga()} \\
        count output ${sample_id}_k${kmer_size}.meryl \\
        ${reads_r1} ${reads_r2}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        meryl: \$(meryl --version 2>&1 | head -1)
    END_VERSIONS
    """

    stub:
    """
    mkdir -p ${sample_id}_k${kmer_size}.meryl
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
