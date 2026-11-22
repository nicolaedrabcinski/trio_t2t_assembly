// Yak k-mer dump — required by Hifiasm's -1/-2 trio-binning flags.
// NOT compatible with meryl databases: hifiasm parses these as "yak count" output only.
process YAK_COUNT {
    tag "$sample_id"
    label 'process_high'
    publishDir "${params.outdir}/kmer", mode: 'copy'

    input:
    tuple val(sample_id), path(reads_r1), path(reads_r2)

    output:
    tuple val(sample_id), path("${sample_id}.yak"), emit: yak_db
    path "versions.yml", emit: versions

    script:
    """
    set -o pipefail

    yak count -k31 -b37 -t ${task.cpus} -o ${sample_id}.yak ${reads_r1} ${reads_r2}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        yak: \$(yak version 2>&1 | head -1)
    END_VERSIONS
    """
}
