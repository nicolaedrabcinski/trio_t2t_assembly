// One QC report from FastQC, samtools and seqkit outputs
process MULTIQC {
    label 'process_low'
    conda "${projectDir}/envs/multiqc.lock.txt"
    publishDir "${params.outdir}/qc/multiqc", mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    path qc_files, stageAs: 'qc/*'

    output:
    path "multiqc_report.html", emit: report
    path "multiqc_data"       , emit: data
    path "versions.yml"       , emit: versions

    script:
    """
    multiqc --force qc

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        multiqc: \$(multiqc --version | sed 's/.*version //')
    END_VERSIONS
    """

    stub:
    """
    touch multiqc_report.html
    mkdir -p multiqc_data
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
