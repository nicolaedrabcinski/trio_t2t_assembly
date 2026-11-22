process QUAST {
    tag "$group_name"
    label 'process_medium'
    conda "${projectDir}/envs/quast.lock.txt"
    publishDir { "${params.outdir}/analysis/tech_comparison/quast/${group_name}" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    val group_name
    path assemblies
    path reference, arity: '0..*'   // [] when there is no reference

    output:
    path "report.tsv"  , emit: report
    path "report.html" , emit: html
    path "versions.yml", emit: versions

    script:
    def ref_flag = reference ? "--reference ${reference}" : ""
    """
    quast.py \\
        ${ref_flag} \\
        --min-contig 10000 \\
        --threads ${task.cpus} \\
        -o . \\
        ${assemblies}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        quast: \$(quast.py --version 2>&1 | head -1)
    END_VERSIONS
    """

    stub:
    """
    touch report.tsv
    touch report.html
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
