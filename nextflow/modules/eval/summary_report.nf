// One summary of the final assembly (bin/summary_report.py): every metric per haplotype next to the paper's targets
process SUMMARY_REPORT {
    tag "${sample_id}"
    label 'process_low'
    conda "${projectDir}/envs/uv.lock.txt"
    publishDir { "${params.outdir}/summary" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    // entries: [kind, hap] for every staged file, in the same order
    tuple val(sample_id), val(entries), path(files, stageAs: 'in/*/*')

    output:
    tuple val(sample_id), path("${sample_id}_assembly_summary.md"), path("${sample_id}_assembly_summary.tsv"), emit: report
    path "versions.yml", emit: versions

    script:
    def fl = files instanceof List ? files : [files]
    def args = [entries, fl].transpose().collect { e, f -> "--${e[0]} ${e[1]}=${f}" }.join(' ')
    """
    summary_report.py --sample ${sample_id} ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_assembly_summary.md ${sample_id}_assembly_summary.tsv
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
