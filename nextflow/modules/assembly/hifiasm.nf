// Hifiasm — PacBio HiFi-only (no ONT)
process HIFIASM {
    tag "$sample_id"
    label 'process_high'
    conda "${projectDir}/envs/hifiasm.lock.txt"
    publishDir { "${params.outdir}/assembly/pacbio_only/${sample_id}/hifiasm" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), path(hifi_reads)

    output:
    tuple val(sample_id), path("${sample_id}.bp.p_ctg.gfa"), emit: primary_gfa
    tuple val(sample_id), path("${sample_id}.bp.a_ctg.gfa"), emit: alt_gfa
    path "hifiasm.log"  , emit: log
    path "versions.yml" , emit: versions

    script:
    """
    set -o pipefail

    hifiasm \\
        -o ${sample_id} \\
        -t ${task.cpus} \\
        ${hifi_reads} \\
        2>&1 | tee hifiasm.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        hifiasm: \$(hifiasm --version 2>&1 | head -1)
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}.bp.p_ctg.gfa
    touch ${sample_id}.bp.a_ctg.gfa
    touch hifiasm.log
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}

// Hifiasm trio-mode: PacBio HiFi + parental yak k-mers (+ optional ONT --ul)
process HIFIASM_TRIO {
    tag "$sample_id"
    label 'process_high'
    conda "${projectDir}/envs/hifiasm.lock.txt"
    publishDir { "${params.outdir}/assembly/combined/${sample_id}/hifiasm_trio" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), path(hifi_reads), path(ont_reads, arity: '0..*'), path(pat_kmers), path(mat_kmers)   // ont_reads: [] when absent
    val hom_cov

    output:
    tuple val(sample_id), path("${sample_id}.dip.hap1.p_ctg.gfa"), emit: hap1_gfa
    tuple val(sample_id), path("${sample_id}.dip.hap2.p_ctg.gfa"), emit: hap2_gfa
    path "hifiasm_trio.log", emit: log
    path "versions.yml"    , emit: versions

    script:
    def ul_flag = ont_reads ? "--ul ${ont_reads}" : ""
    """
    set -o pipefail

    hifiasm \\
        -o ${sample_id} \\
        -t ${task.cpus} \\
        --hom-cov ${hom_cov} \\
        -1 ${pat_kmers} \\
        -2 ${mat_kmers} \\
        ${ul_flag} \\
        ${hifi_reads} \\
        2>&1 | tee hifiasm_trio.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        hifiasm: \$(hifiasm --version 2>&1 | head -1)
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}.dip.hap1.p_ctg.gfa
    touch ${sample_id}.dip.hap2.p_ctg.gfa
    touch hifiasm_trio.log
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
