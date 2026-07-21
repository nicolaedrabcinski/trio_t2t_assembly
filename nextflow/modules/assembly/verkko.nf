// Verkko — flexible mode (HiFi, ONT, or combined; with/without trio)
process VERKKO {
    tag "${sample_id}_${mode}"
    label 'process_high'
    publishDir { "${params.outdir}/assembly/${mode}/${sample_id}/verkko" }, mode: 'copy'

    input:
    tuple val(sample_id), val(mode), path(hifi_reads), path(ont_reads), path(pat_kmers), path(mat_kmers)

    output:
    tuple val(sample_id), val(mode), path("assembly/"), emit: assembly_dir
    path "verkko.log"              , emit: log
    path "versions.yml"            , emit: versions

    script:
    def hifi_flag  = hifi_reads.name != 'NO_FILE' ? "--hifi ${hifi_reads}" : ""
    def ont_flag   = ont_reads.name  != 'NO_FILE' ? "--nano ${ont_reads}"  : ""
    def trio_flags = (pat_kmers.name != 'NO_FILE' && mat_kmers.name != 'NO_FILE') \
                     ? "--hap-kmers ${pat_kmers} ${mat_kmers} trio" : ""
    """
    verkko \\
        -d assembly \\
        ${hifi_flag} \\
        ${ont_flag} \\
        --threads ${task.cpus} \\
        ${trio_flags} \\
        2>&1 | tee verkko.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        verkko: \$(verkko --version 2>&1 | head -1)
    END_VERSIONS
    """
}
