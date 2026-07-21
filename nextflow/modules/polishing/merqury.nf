process MERQURY {
    tag "${sample_id}_k${kmer_size}"
    label 'process_high'
    publishDir { "${params.outdir}/qc/merqury/${sample_id}_k${kmer_size}" }, mode: 'copy'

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

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        merqury: \$(merqury.sh 2>&1 | grep version | head -1 || echo 'N/A')
    END_VERSIONS
    """
}
