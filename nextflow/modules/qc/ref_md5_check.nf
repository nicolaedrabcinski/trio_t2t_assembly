// The configured reference file must be byte-identical to the pinned one; otherwise the run stops
process REF_MD5_CHECK {
    tag "${name}"
    label 'process_low'
    conda "${projectDir}/envs/coreutils.lock.txt"
    errorStrategy 'terminate'

    input:
    tuple val(name), path(ref), val(md5)

    output:
    tuple val(name), env('RESULT'), emit: result

    script:
    """
    echo "${md5}  ${ref}" | md5sum -c -
    RESULT=OK
    """

    stub:
    """
    RESULT=OK
    """
}
