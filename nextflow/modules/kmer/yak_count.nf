// Yak k-mer dump — required by Hifiasm's -1/-2 trio-binning flags.
// Inputs: all FASTQ files of the sample (R1 and R2 of every lane). With -b37 yak reads its input twice
// (Bloom-filter pass, then counting), so the same stream is given twice, as in the hifiasm docs.
// pigz decompresses in parallel: gzip parsing in yak's single reader thread was the bottleneck (~11 of 16 cores busy).
// NOT compatible with meryl databases: hifiasm parses these as "yak count" output only.
process YAK_COUNT {
    tag "$sample_id"
    label 'process_high'
    conda "${projectDir}/envs/yak.lock.txt"
    publishDir "${params.outdir}/kmer", mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), path(reads_r1), path(reads_r2)

    output:
    tuple val(sample_id), path("${sample_id}.yak"), emit: yak_db
    path "versions.yml", emit: versions

    script:
    """
    set -o pipefail

    yak count -k31 -b37 -t ${task.cpus} -o ${sample_id}.yak \\
        <(pigz -dc -p 4 ${reads_r1} ${reads_r2}) <(pigz -dc -p 4 ${reads_r1} ${reads_r2})

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        yak: \$(yak version 2>&1 | head -1)
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}.yak
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
