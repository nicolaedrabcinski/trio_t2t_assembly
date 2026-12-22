// Reference from its pinned source URL (gzip, or plain: gzip -f passes it through), decompressed and checked against the pinned md5
process FETCH_REFERENCE {
    tag "${name}"
    label 'process_low'
    conda "${projectDir}/envs/coreutils.lock.txt"
    publishDir "${params.outdir}", mode: 'copy'

    input:
    tuple val(name), path(gz), val(md5)

    output:
    path name, emit: file

    script:
    """
    gzip -dcf ${gz} > ${name}
    echo "${md5}  ${name}" | md5sum -c -
    """

    stub:
    """
    touch ${name}
    """
}
