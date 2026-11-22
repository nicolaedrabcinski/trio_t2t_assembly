process MEGAHIT {
    tag "$sample_id"
    label 'process_medium'
    conda "${projectDir}/envs/megahit.lock.txt"
    publishDir { "${params.outdir}/assembly/sr_only/${sample_id}/megahit" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), path(r1_files), path(r2_files)

    output:
    tuple val(sample_id), path("${sample_id}_megahit_contigs.fa"), emit: contigs
    path "megahit_log.txt"                                        , emit: log
    path "versions.yml"                                           , emit: versions

    script:
    def r1_list = r1_files instanceof List ? r1_files.join(',') : r1_files
    def r2_list = r2_files instanceof List ? r2_files.join(',') : r2_files
    """
    set -o pipefail

    megahit \\
        -1 ${r1_list} \\
        -2 ${r2_list} \\
        --k-list 21,31,41,51,61,71,81,91,101,111,121,131,141 \\
        --min-count 2 \\
        --min-contig-len 500 \\
        -o megahit_out \\
        -t ${task.cpus} \\
        --memory 0.85 \\
        2>&1 | tee megahit_log.txt

    cp megahit_out/final.contigs.fa ${sample_id}_megahit_contigs.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        megahit: \$(megahit --version 2>&1 | head -1 | sed 's/MEGAHIT v//')
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_megahit_contigs.fa
    touch megahit_log.txt
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
