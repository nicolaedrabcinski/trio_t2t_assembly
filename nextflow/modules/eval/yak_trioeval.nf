// Not in Sarashetti et al. 2025: extra phasing metric added by this pipeline.
// Phasing accuracy of one haplotype with the parental yak dumps: switch (W) and hamming (H) error rates
process YAK_TRIOEVAL {
    tag "${sample_id}_${hap}"
    label 'process_medium'
    conda "${projectDir}/envs/yak.lock.txt"
    publishDir { "${params.outdir}/eval/${sample_id}/yak_trioeval" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(assembly), path(pat_yak), path(mat_yak)

    output:
    tuple val(sample_id), val(hap), path("${sample_id}_${hap}.trioeval.txt"), emit: trioeval
    path "versions.yml", emit: versions

    script:
    """
    yak trioeval -t ${task.cpus} ${pat_yak} ${mat_yak} ${assembly} > ${sample_id}_${hap}.trioeval.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        yak: \$(yak version 2>&1 | head -1)
    END_VERSIONS
    """

    stub:
    """
    printf 'W\\t0\\t1\\t0.0\\nH\\t0\\t1\\t0.0\\n' > ${sample_id}_${hap}.trioeval.txt
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
