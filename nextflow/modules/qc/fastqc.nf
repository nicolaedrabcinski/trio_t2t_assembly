// FastQC on one read file (Illumina / BGI lanes)
process FASTQC {
    tag "${sample_id}_${data_type}"
    label 'process_low'
    conda "${projectDir}/envs/fastqc.lock.txt"
    publishDir { "${params.outdir}/qc/fastqc/${sample_id}" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(data_type), path(reads)

    output:
    tuple val(sample_id), path("*_fastqc.zip") , emit: zip
    tuple val(sample_id), path("*_fastqc.html"), emit: html
    path "versions.yml"                        , emit: versions

    script:
    """
    fastqc --threads ${task.cpus} --memory 4096 ${reads}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastqc: \$(fastqc --version | sed 's/FastQC v//')
    END_VERSIONS
    """

    stub:
    def name = reads.toString().replaceAll(/\.(fastq|fq)(\.gz)?$/, '')
    """
    touch ${name}_fastqc.zip ${name}_fastqc.html
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
