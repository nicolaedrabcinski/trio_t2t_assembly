process REPEATMASKER {
    tag "${sample_id}_${hap}"
    label 'process_high'
    conda "${projectDir}/envs/repeatmasker.lock.txt"
    publishDir { "${params.outdir}/annotation/${sample_id}/repeatmasker" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(assembly)
    path libdir   // Libraries dir with the human Dfam partition (REPEATMASKER_DB)

    output:
    tuple val(sample_id), val(hap), path("${assembly}.masked"),   emit: masked
    tuple val(sample_id), val(hap), path("${assembly}.out"),      emit: out
    tuple val(sample_id), val(hap), path("${assembly}.out.gff"),  emit: gff
    tuple val(sample_id), val(hap), path("${assembly}.tbl"),      emit: tbl
    path "versions.yml", emit: versions

    script:
    // -pa = parallel rmblast jobs, each uses 4 threads
    """
    RepeatMasker \\
        -libdir ${libdir} \\
        -species human \\
        -pa ${Math.max(1, (task.cpus / 4) as int)} \\
        -gff \\
        -xsmall \\
        ${assembly}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        repeatmasker: \$(RepeatMasker --version 2>&1 | head -1 | sed 's/RepeatMasker version //')
    END_VERSIONS
    """

    stub:
    """
    touch ${assembly}.masked
    touch ${assembly}.out
    touch ${assembly}.out.gff ${assembly}.tbl
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
