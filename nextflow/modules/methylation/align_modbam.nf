// Reads with base-modification tags (MM/ML) aligned to a final haplotype for CpG calling.
// The tags ride in the FASTQ comment (samtools fastq -T) and minimap2 -y copies them into the alignment;
// -Y soft-clips supplementary alignments, since MM/ML describe the whole read sequence.
process ALIGN_MODBAM {
    tag "${sample_id}_${hap}_${read_type}"
    label 'process_high'
    conda "${projectDir}/envs/minimap2_samtools.lock.txt"

    input:
    tuple val(sample_id), val(hap), path(assembly), path(modbams, stageAs: 'modbam/*')
    val read_type   // 'hifi' | 'ont'

    output:
    tuple val(sample_id), val(hap),
        path("${sample_id}_${hap}_${read_type}_mod.bam"),
        path("${sample_id}_${hap}_${read_type}_mod.bam.bai"),
        emit: bam_bai
    path "versions.yml", emit: versions

    script:
    def preset = read_type == 'hifi' ? 'map-hifi' : 'map-ont'
    """
    set -o pipefail
    for b in modbam/*; do samtools fastq -@ 4 -T MM,ML "\$b"; done \\
        | minimap2 -t ${task.cpus} -ax ${preset} -y -Y ${assembly} - \\
        | samtools sort -@ 8 -m 2G -o ${sample_id}_${hap}_${read_type}_mod.bam
    samtools index ${sample_id}_${hap}_${read_type}_mod.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: \$(minimap2 --version)
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_${hap}_${read_type}_mod.bam ${sample_id}_${hap}_${read_type}_mod.bam.bai
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
