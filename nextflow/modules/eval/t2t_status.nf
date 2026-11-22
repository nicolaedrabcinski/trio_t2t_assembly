// Per-chromosome T2T status (gapless + telomere at both ends), length vs CHM13, N50/NG50
process T2T_STATUS {
    tag "${sample_id}_${hap}"
    label 'process_low'
    conda "${projectDir}/envs/uv.lock.txt"
    publishDir { "${params.outdir}/eval/${sample_id}/t2t_status" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(assembly)
    path ref   // template (CHM13) FASTA, for the per-chromosome reference length

    output:
    tuple val(sample_id), val(hap), path("${sample_id}_${hap}_t2t_status.tsv"), path("${sample_id}_${hap}_t2t_summary.tsv"), emit: status
    path "versions.yml", emit: versions

    script:
    """
    t2t_status.py --fasta ${assembly} --ref ${ref} --prefix ${sample_id}_${hap}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_${hap}_t2t_status.tsv ${sample_id}_${hap}_t2t_summary.tsv
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
