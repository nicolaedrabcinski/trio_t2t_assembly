process NANOPLOT {
    tag "$sample_id"
    label 'process_medium'
    conda "${projectDir}/envs/nanoplot.lock.txt"
    publishDir { "${params.outdir}/qc/nanoplot/${sample_id}" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), path(ont_reads)

    output:
    tuple val(sample_id), path("NanoStats.txt"), emit: stats
    path "*.html"                               , emit: html
    path "versions.yml"                         , emit: versions

    script:
    """
    NanoPlot \
        --fastq ${ont_reads} \
        --threads ${task.cpus} \
        --outdir . \
        --N50 \
        --loglength

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        nanoplot: \$(NanoPlot --version | sed 's/NanoPlot //')
    END_VERSIONS
    """

    stub:
    """
    touch NanoStats.txt
    touch NanoPlot-report.html
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
