// Not in Sarashetti et al. 2025: extra gene-completeness metric added by this pipeline.
// compleasm lineage data (BUSCO odb10), downloaded once into params.db_dir and kept there (storeDir)
process COMPLEASM_DB {
    label 'process_low'
    conda "${projectDir}/envs/compleasm.lock.txt"
    storeDir "${params.db_dir}/compleasm"

    input:
    val lineage

    output:
    path "mb_downloads", emit: db

    script:
    """
    compleasm download ${lineage} -L mb_downloads
    """

    stub:
    """
    mkdir -p mb_downloads
    """
}

// Gene completeness of one haplotype (compleasm = BUSCO genes via miniprot, much faster than BUSCO)
process COMPLEASM {
    tag "${sample_id}_${hap}"
    label 'process_medium'
    conda "${projectDir}/envs/compleasm.lock.txt"
    publishDir { "${params.outdir}/eval/${sample_id}/compleasm/${hap}" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(assembly)
    path db

    output:
    tuple val(sample_id), val(hap), path("compleasm_out/summary.txt"), emit: summary
    path "versions.yml", emit: versions

    script:
    """
    compleasm run -a ${assembly} -o compleasm_out -l ${params.compleasm_lineage} -L ${db} -t ${task.cpus}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        compleasm: \$(compleasm --version 2>&1 | awk '{ print \$NF }')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p compleasm_out
    printf 'S:0.00%%, 0\\nD:0.00%%, 0\\nF:0.00%%, 0\\nM:0.00%%, 0\\nN:0\\n' > compleasm_out/summary.txt
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
