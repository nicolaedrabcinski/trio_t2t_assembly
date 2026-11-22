// Haplotype-bin reads with the parental yak k-mer dumps (yak triobin).
// Column 2 of the triobin table: p = paternal, m = maternal, a = ambiguous, 0 = no informative k-mers.
// Ambiguous and uninformative reads go to both haplotypes (they carry no evidence against either).
process YAK_TRIOBIN {
    tag "${sample_id}_${read_type}"
    label 'process_high'
    conda "${projectDir}/envs/yak_triobin.lock.txt"
    publishDir { "${params.outdir}/read_bins/${sample_id}" }, mode: params.publish_dir_mode, pattern: '*.triobin.txt.gz'

    input:
    tuple val(sample_id), val(read_type), path(reads), path(pat_yak), path(mat_yak)

    output:
    tuple val(sample_id), val(read_type), path("${sample_id}_${read_type}_hap1_paternal.fastq.gz"), path("${sample_id}_${read_type}_hap2_maternal.fastq.gz"), emit: reads
    path "${sample_id}_${read_type}.triobin.txt.gz", emit: table
    path "versions.yml"                           , emit: versions

    script:
    """
    set -o pipefail
    yak triobin -t ${task.cpus} ${pat_yak} ${mat_yak} ${reads} > triobin.txt
    awk '\$2 != "m" { print \$1 }' triobin.txt > hap1_paternal.ids
    awk '\$2 != "p" { print \$1 }' triobin.txt > hap2_maternal.ids
    seqkit grep -j ${task.cpus} -f hap1_paternal.ids ${reads} -o ${sample_id}_${read_type}_hap1_paternal.fastq.gz
    seqkit grep -j ${task.cpus} -f hap2_maternal.ids ${reads} -o ${sample_id}_${read_type}_hap2_maternal.fastq.gz
    awk '{ n[\$2]++ } END { for (k in n) print "class " k ": " n[k] " reads" }' triobin.txt >&2
    gzip -c triobin.txt > ${sample_id}_${read_type}.triobin.txt.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        yak: \$(yak version 2>&1 | head -1)
        seqkit: \$(seqkit version | sed 's/seqkit v//')
    END_VERSIONS
    """

    stub:
    """
    echo | gzip > ${sample_id}_${read_type}_hap1_paternal.fastq.gz
    echo | gzip > ${sample_id}_${read_type}_hap2_maternal.fastq.gz
    echo | gzip > ${sample_id}_${read_type}.triobin.txt.gz
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
