process FLYE {
    tag "$sample_id"
    label 'process_high'
    conda "${projectDir}/envs/flye.lock.txt"
    publishDir { "${params.outdir}/assembly/ont_only/${sample_id}/flye" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), path(ont_reads), val(coverage)

    output:
    tuple val(sample_id), path("${sample_id}_flye_assembly.fasta"), emit: assembly
    tuple val(sample_id), path("${sample_id}_flye_assembly_info.txt"), emit: info
    path "flye.log"   , emit: log
    path "versions.yml", emit: versions

    script:
    // Use --nano-hq for Q17+ reads (R10.4.1 chemistry), --nano-raw for older
    // Coverage-based subsampling only if >40x
    def asm_cov = coverage.toFloat() > 40 ? "--asm-coverage 40" : ""
    """
    set -o pipefail

    flye \\
        --nano-hq ${ont_reads} \\
        --genome-size 3g \\
        --out-dir flye_out \\
        --threads ${task.cpus} \\
        ${asm_cov} \\
        2>&1 | tee flye.log

    cp flye_out/assembly.fasta        ${sample_id}_flye_assembly.fasta
    cp flye_out/assembly_info.txt     ${sample_id}_flye_assembly_info.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        flye: \$(flye --version 2>&1 | head -1)
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_flye_assembly.fasta
    touch ${sample_id}_flye_assembly_info.txt
    touch flye.log
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
