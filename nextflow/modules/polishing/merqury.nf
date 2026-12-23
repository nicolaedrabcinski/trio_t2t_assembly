process MERQURY {
    tag "${sample_id}_k${kmer_size}"
    label 'process_high'
    conda "${projectDir}/envs/merqury.lock.txt"
    publishDir { "${params.outdir}/qc/merqury/${sample_id}_k${kmer_size}" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), path(hybrid_meryl)
    tuple val(sample_id2), path(pat_asm), path(mat_asm)
    val kmer_size

    output:
    path "${sample_id}.*"  , emit: merqury_out
    path "versions.yml"    , emit: versions

    script:
    """
    export MERQURY=\$(which merqury.sh | xargs dirname)/../share/merqury
    merqury.sh ${hybrid_meryl} ${pat_asm} ${mat_asm} ${sample_id}
    # merqury.sh exits 0 even when a step fails: require its main outputs
    for f in ${sample_id}.qv ${sample_id}.completeness.stats; do
        [ -s "\$f" ] || { echo "merqury: \$f missing or empty" >&2; exit 1; }
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        merqury: \$(merqury.sh 2>&1 | grep version | head -1 || echo 'N/A')
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}.qv ${sample_id}.completeness.stats
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
