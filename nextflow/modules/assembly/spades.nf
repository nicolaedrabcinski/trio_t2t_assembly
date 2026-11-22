process SPADES {
    tag "$sample_id"
    label 'process_very_high'
    conda "${projectDir}/envs/spades.lock.txt"
    publishDir { "${params.outdir}/assembly/sr_only/${sample_id}/spades" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), path(r1_lib1), path(r2_lib1), path(r1_lib2, arity: '0..*'), path(r2_lib2, arity: '0..*')   // second library: [] when absent

    output:
    tuple val(sample_id), path("${sample_id}_spades_scaffolds.fa"), emit: scaffolds
    tuple val(sample_id), path("${sample_id}_spades_contigs.fa")  , emit: contigs
    path "spades_log.txt"                                          , emit: log
    path "versions.yml"                                            , emit: versions

    script:
    def lib2_flags = r1_lib2 ? "--pe2-1 ${r1_lib2} --pe2-2 ${r2_lib2}" : ""
    """
    set -o pipefail

    spades.py \\
        --pe1-1 ${r1_lib1} --pe1-2 ${r2_lib1} \\
        ${lib2_flags} \\
        --careful \\
        -k 21,33,55,77,99,127 \\
        -o spades_out \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toGiga()} \\
        2>&1 | tee spades_log.txt

    cp spades_out/scaffolds.fasta ${sample_id}_spades_scaffolds.fa
    cp spades_out/contigs.fasta   ${sample_id}_spades_contigs.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        spades: \$(spades.py --version 2>&1 | sed 's/SPAdes v//')
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_spades_scaffolds.fa
    touch ${sample_id}_spades_contigs.fa
    touch spades_log.txt
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
