process BWA_MEM {
    tag "$sample_id"
    label 'process_high'
    conda "${projectDir}/envs/bwa_mem.lock.txt"
    publishDir { "${params.outdir}/polishing/${sample_id}/bwa" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(assembly), path(r1), path(r2)

    output:
    tuple val(sample_id), val(hap), path("${sample_id}_${hap}_short.bam"), path("${sample_id}_${hap}_short.bam.bai"), emit: bam
    path "versions.yml", emit: versions

    script:
    // r1 / r2: all lanes of the sample (sorted so they pair up), streamed as one pair.
    // params.craq_sr_fraction subsamples pairs (same seed and one rand() per record in both files,
    // so mates stay together): the BAM, and CRAQ's filtered copy of it, shrink in proportion.
    def frac = params.craq_sr_fraction
    def pick = frac ? " | awk -v f=${frac} 'BEGIN { srand(11) } NR % 4 == 1 { k = (rand() < f) } k'" : ''
    def in1 = frac ? "<(zcat -f ${r1}${pick})" : "<(cat ${r1})"
    def in2 = frac ? "<(zcat -f ${r2}${pick})" : "<(cat ${r2})"
    """
    set -o pipefail
    bwa index ${assembly}
    bwa mem \\
        -t ${task.cpus} \\
        ${assembly} ${in1} ${in2} \\
    | samtools sort -@ 8 -m 2G \\
    > ${sample_id}_${hap}_short.bam
    samtools index ${sample_id}_${hap}_short.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bwa: \$(bwa 2>&1 | grep Version | sed 's/Version: //')
        samtools: \$(samtools --version 2>&1 | head -1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_${hap}_short.bam
    touch ${sample_id}_${hap}_short.bam.bai
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
