// All HiFi reads against the diploid assembly (both haplotypes), as Flagger expects:
// minimap2 map-hifi, k=19, --eqx --cs -Y -L -y -I8g (settings of the Flagger WDL; -I8g is required for diploid,
// bam2cov needs the cs (or MD) tag).
process ALIGN_DIPLOID {
    tag "${sample_id}"
    label 'process_high'
    conda "${projectDir}/envs/minimap2_samtools.lock.txt"

    input:
    tuple val(sample_id), path(hap1), path(hap2), path(hifi_reads)

    output:
    tuple val(sample_id), path("${sample_id}_diploid.fa"), path("${sample_id}_diploid.fa.fai"), path("${sample_id}_diploid_hifi.bam"), path("${sample_id}_diploid_hifi.bam.bai"), emit: bam
    path "versions.yml", emit: versions

    script:
    """
    set -o pipefail
    seqkit replace -p '^' -r 'hap1#' ${hap1} >  ${sample_id}_diploid.fa
    seqkit replace -p '^' -r 'hap2#' ${hap2} >> ${sample_id}_diploid.fa
    samtools faidx ${sample_id}_diploid.fa
    minimap2 -t ${task.cpus} -ax map-hifi -k 19 --eqx --cs -Y -L -y -I8g ${sample_id}_diploid.fa ${hifi_reads} \\
        | samtools sort -@ 8 -m 2G -o ${sample_id}_diploid_hifi.bam
    samtools index ${sample_id}_diploid_hifi.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: \$(minimap2 --version)
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_diploid.fa ${sample_id}_diploid.fa.fai ${sample_id}_diploid_hifi.bam ${sample_id}_diploid_hifi.bam.bai
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
