// Verify delivered read files against the provider's md5 lists (samplesheet type 'md5').
// Lines are matched to staged files by file name; a mismatch stops the whole run.
process MD5_CHECK {
    tag "${sample_id}"
    label 'process_low'
    conda "${projectDir}/envs/coreutils.lock.txt"
    errorStrategy 'terminate'
    publishDir "${params.outdir}/qc/md5", mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), path(data_files, stageAs: 'data/*'), path(md5_lists, stageAs: 'md5/*')

    output:
    path "${sample_id}_md5_check.txt", emit: report

    script:
    """
    set -o pipefail
    # provider lists hold 'hash  [dir/]name'; keep the name only
    cat md5/* | awk 'NF >= 2 { n = \$2; sub(/^.*\\//, "", n); print \$1 "  data/" n }' | sort -u > expected.md5
    ls data | sed 's#^#data/#' > present.txt
    awk 'NR == FNR { p[\$1]; next } (\$2 in p)' present.txt expected.md5 > to_check.md5
    if [ ! -s to_check.md5 ]; then
        echo "ERROR: none of the md5 lists of ${sample_id} names a staged read file" >&2
        exit 1
    fi
    md5sum -c to_check.md5 | tee ${sample_id}_md5_check.txt
    awk 'NR == FNR { c[\$2]; next } !(\$1 in c) { print "not in any md5 list: " \$1 }' to_check.md5 present.txt >> ${sample_id}_md5_check.txt
    """

    stub:
    """
    touch ${sample_id}_md5_check.txt
    """
}
