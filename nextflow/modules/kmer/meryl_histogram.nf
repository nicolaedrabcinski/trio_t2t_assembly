// k-mer histogram of a meryl DB and its homozygous coverage peak (merfin -peak, QC)
process MERYL_HISTOGRAM {
    tag "${sample_id}_${label}"
    label 'process_low'
    conda "${projectDir}/envs/uv_meryl.lock.txt"
    publishDir "${params.outdir}/kmer", mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), path(meryl_db)
    val label

    output:
    tuple val(sample_id), path("${sample_id}_${label}.hist"), env('PEAK'), emit: hist_peak
    path "versions.yml", emit: versions

    script:
    """
    meryl histogram ${meryl_db} > ${sample_id}_${label}.hist
    PEAK=\$(kmer_peak.py ${sample_id}_${label}.hist)

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        meryl: \$(meryl --version 2>&1 | head -1)
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_${label}.hist
    PEAK=30
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
