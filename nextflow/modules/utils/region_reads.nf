// Reads of one sample/type that belong to the test region. Two stages, because a small reference alone
// also attracts reads from paralogous copies elsewhere (repeats, subtelomeric duplications):
//   1. fast candidate filter against the region only (>= 50% of the read aligned / proper pairs);
//   2. candidates re-mapped to the whole genome; kept only if their primary alignment starts in the region.
// Long reads: single FASTQ. Illumina: all lanes as one pair, pairs kept whole. Reads BAMs with
// base-modification tags (hifi_modbam / ont_modbam): the kept reads stay a BAM, so MM/ML survive.
process REGION_READS {
    tag "${sample}_${type}"
    label 'process_medium'
    conda "${projectDir}/envs/minimap2_samtools.lock.txt"
    publishDir "${params.outdir}/reads", mode: 'copy', saveAs: { f -> f == 'versions.yml' ? null : f }

    input:
    tuple val(sample), val(role), val(type), path(reads), path(reads2), val(coverage)
    path region
    path genome

    output:
    tuple val(sample), val(role), val(type), path("${sample}_${type}*.{fastq.gz,bam}"), val(coverage), emit: reads
    path "versions.yml", emit: versions

    script:
    def (chrom, span) = params.test_region_chm13.tokenize(':')
    def (rstart, rend) = span.tokenize('-')
    def keep = "awk -v c=${chrom} -v s=${rstart} -v e=${rend} '\$3 == c && \$4 >= s && \$4 <= e { print \$1 }' | sort -u"
    if (type in ['hifi_modbam', 'ont_modbam'])
        """
        set -o pipefail
        P=${type == 'hifi_modbam' ? 'map-hifi' : 'map-ont'}
        samtools fastq -@ 4 ${reads} | minimap2 -t ${task.cpus} -ax \$P ${region} - \\
            | samtools view -u -F 0x904 -e '(qlen-sclen)/qlen >= 0.5' - | samtools fastq - > cand.fq
        minimap2 -t ${task.cpus} -ax \$P ${genome} cand.fq | samtools view -F 0x904 - | ${keep} > keep.ids
        samtools view -@ 4 -b -N keep.ids -o ${sample}_${type}.bam ${reads}
        echo "candidates: \$(awk 'NR % 4 == 1' cand.fq | wc -l), kept: \$(wc -l < keep.ids)" >&2

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            minimap2: \$(minimap2 --version)
        END_VERSIONS
        """
    else if (type in ['hifi', 'ont'])
        """
        set -o pipefail
        P=${type == 'hifi' ? 'map-hifi' : 'map-ont'}
        minimap2 -t ${task.cpus} -ax \$P ${region} ${reads} \\
            | samtools view -u -F 0x904 -e '(qlen-sclen)/qlen >= 0.5' - | samtools fastq - > cand.fq
        minimap2 -t ${task.cpus} -ax \$P ${genome} cand.fq | samtools view -F 0x904 - | ${keep} > keep.ids
        seqkit grep -f keep.ids cand.fq -o ${sample}_${type}.fastq.gz
        echo "candidates: \$(awk 'NR % 4 == 1' cand.fq | wc -l), kept: \$(wc -l < keep.ids)" >&2

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            minimap2: \$(minimap2 --version)
        END_VERSIONS
        """
    else
        """
        set -o pipefail
        minimap2 -t ${task.cpus} -ax sr ${region} <(cat ${reads}) <(cat ${reads2}) \\
            | samtools view -u -f 2 -F 0x900 - \\
            | samtools fastq -1 cand_R1.fq -2 cand_R2.fq -0 /dev/null -s /dev/null -
        minimap2 -t ${task.cpus} -ax sr ${genome} cand_R1.fq cand_R2.fq | samtools view -F 0x904 - | ${keep} > keep.ids
        seqkit grep -f keep.ids cand_R1.fq -o ${sample}_${type}_R1.fastq.gz
        seqkit grep -f keep.ids cand_R2.fq -o ${sample}_${type}_R2.fastq.gz
        echo "candidate pairs: \$(awk 'NR % 4 == 1' cand_R1.fq | wc -l), kept: \$(wc -l < keep.ids)" >&2

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            minimap2: \$(minimap2 --version)
        END_VERSIONS
        """

    stub:
    def outs = type in ['hifi', 'ont'] ? "${sample}_${type}.fastq.gz" : "${sample}_${type}_R1.fastq.gz ${sample}_${type}_R2.fastq.gz"
    """
    ${type.endsWith('_modbam') ? "touch ${sample}_${type}.bam" : "for f in ${outs}; do echo | gzip > \$f; done"}
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
