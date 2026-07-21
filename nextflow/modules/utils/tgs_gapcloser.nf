process TGS_GAPCLOSER {
    tag "$sample_id"
    label 'process_high'
    publishDir { "${params.outdir}/assembly/${sample_id}/gap_filling" }, mode: 'copy'

    input:
    tuple val(sample_id), val(hap), path(assembly), path(ont_reads)

    output:
    tuple val(sample_id), val(hap), path("${sample_id}_${hap}_gapclosed.fa"), emit: assembly
    path "tgsgapcloser.log", emit: log
    path "versions.yml"    , emit: versions

    script:
    def tgs_bin = System.getenv("HOME") + "/tools/tgs-gapcloser/tgsgapcloserbin/tgsgapcloser"
    """
    ${tgs_bin} \\
        --scaff ${assembly} \\
        --reads ${ont_reads} \\
        --output ${sample_id}_${hap}_gapclosed \\
        --thread ${task.cpus} \\
        --tgstype ont \\
        2>&1 | tee tgsgapcloser.log

    mv ${sample_id}_${hap}_gapclosed.scaff_seqs ${sample_id}_${hap}_gapclosed.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        tgs-gapcloser: "1.2.1"
    END_VERSIONS
    """
}
