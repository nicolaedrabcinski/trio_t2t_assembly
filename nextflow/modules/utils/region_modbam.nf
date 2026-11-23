// Reads BAM with base-modification tags (hifi_modbam / ont_modbam) cut down to the test region, by the same
// two stages as REGION_READS. The kept reads stay a BAM, so MM/ML survive.
process REGION_MODBAM {
    tag "${sample}_${type}"
    label 'process_medium'
    conda "${projectDir}/envs/minimap2_samtools.lock.txt"
    publishDir "${params.outdir}/reads", mode: 'copy', saveAs: { f -> f == 'versions.yml' ? null : f }

    input:
    tuple val(sample), val(role), val(type), path(bam)
    path region
    path genome

    output:
    tuple val(sample), val(role), val(type), path("${sample}_${type}.bam"), emit: reads
    path "versions.yml", emit: versions

    script:
    def (chrom, span) = params.test_region_chm13.tokenize(':')
    def (rstart, rend) = span.tokenize('-')
    def preset = type == 'hifi_modbam' ? 'map-hifi' : 'map-ont'
    """
    set -o pipefail
    samtools fastq -@ 4 ${bam} | minimap2 -t ${task.cpus} -ax ${preset} ${region} - \\
        | samtools view -u -F 0x904 -e '(qlen-sclen)/qlen >= 0.5' - | samtools fastq - > cand.fq
    minimap2 -t ${task.cpus} -ax ${preset} ${genome} cand.fq | samtools view -F 0x904 - \\
        | awk -v c=${chrom} -v s=${rstart} -v e=${rend} '\$3 == c && \$4 >= s && \$4 <= e { print \$1 }' | sort -u > keep.ids
    samtools view -@ 4 -b -N keep.ids -o ${sample}_${type}.bam ${bam}
    echo "candidates: \$(awk 'NR % 4 == 1' cand.fq | wc -l), kept: \$(wc -l < keep.ids)" >&2

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: \$(minimap2 --version)
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    """
    touch ${sample}_${type}.bam
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
