// Reads of one sample/type that map to the test region (minimap2 against the region only).
// Long reads: every mapped read. Illumina: all lanes as one pair, pairs with at least one mapped mate.
process REGION_READS {
    tag "${sample}_${type}"
    label 'process_medium'
    conda "${projectDir}/envs/minimap2_samtools.lock.txt"
    publishDir "${params.outdir}/reads", mode: 'copy', saveAs: { f -> f == 'versions.yml' ? null : f }

    input:
    tuple val(sample), val(role), val(type), path(reads), path(reads2), val(coverage)
    path region

    output:
    tuple val(sample), val(role), val(type), path("${sample}_${type}*.fastq.gz"), val(coverage), emit: reads
    path "versions.yml", emit: versions

    script:
    def preset = [hifi: 'map-hifi', ont: 'map-ont'][type] ?: 'sr'
    if (type in ['hifi', 'ont'])
        """
        set -o pipefail
        minimap2 -t ${task.cpus} -ax ${preset} ${region} ${reads} | samtools fastq -F 0x904 - | gzip -1 > ${sample}_${type}.fastq.gz

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            minimap2: \$(minimap2 --version)
        END_VERSIONS
        """
    else
        """
        set -o pipefail
        minimap2 -t ${task.cpus} -ax sr ${region} <(cat ${reads}) <(cat ${reads2}) \\
            | samtools fastq -F 0x900 -G 12 -1 ${sample}_${type}_R1.fastq.gz -2 ${sample}_${type}_R2.fastq.gz -0 /dev/null -s /dev/null -

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            minimap2: \$(minimap2 --version)
        END_VERSIONS
        """

    stub:
    def outs = type in ['hifi', 'ont'] ? "${sample}_${type}.fastq.gz" : "${sample}_${type}_R1.fastq.gz ${sample}_${type}_R2.fastq.gz"
    """
    for f in ${outs}; do echo | gzip > \$f; done
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
