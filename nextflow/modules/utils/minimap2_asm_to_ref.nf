// Chain-level alignment of assembly contigs to the template (CHM13) for chromosome assignment.
// No -c: base-level alignment is not needed to assign/order/orient contigs.
process MINIMAP2_ASM_TO_REF {
    tag "${sample_id}_${hap}_${assembler}"
    label 'process_high'
    conda "${projectDir}/envs/minimap2.lock.txt"

    input:
    tuple val(sample_id), val(hap), val(assembler), path(contigs), path(ref)

    output:
    tuple val(sample_id), val(hap), val(assembler), path(contigs), path("${sample_id}_${hap}_${assembler}_vs_ref.paf"), emit: paf
    path "versions.yml", emit: versions

    script:
    """
    set -o pipefail

    minimap2 -x asm5 -t ${task.cpus} --secondary=no ${ref} ${contigs} \\
        > ${sample_id}_${hap}_${assembler}_vs_ref.paf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: \$(minimap2 --version)
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_${hap}_${assembler}_vs_ref.paf
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
