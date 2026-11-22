// HumAS-HMMER: alpha-satellite HOR annotation of centromeres (nhmmer with the AS-HOR profile, then the
// project's own filters: hmmertblout2bed.awk th=0.7, bedmap overlap, overlap_filter.py).
// The tool is staged from a pinned archive (params.humas_archive); one sequence at a time, as recommended.
process HUMAS_HMMER {
    tag "${sample_id}_${hap}"
    label 'process_high'
    conda "${projectDir}/envs/hmmer.lock.txt"
    publishDir { "${params.outdir}/annotation/${sample_id}/humas_hmmer/${hap}" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(assembly)
    path humas_archive

    output:
    tuple val(sample_id), val(hap), path("${sample_id}_${hap}_AS-HOR+SF.bed"), path("${sample_id}_${hap}_AS-HOR.bed"), emit: bed
    path "versions.yml", emit: versions

    script:
    def hmm = params.humas_hmm
    """
    set -o pipefail
    mkdir humas && tar -xzf ${humas_archive} -C humas --strip-components 1
    seqkit split --by-id --by-id-prefix '' -O seqs ${assembly}
    : > all.bed
    for fa in seqs/*; do
        nhmmer --cpu ${task.cpus} --notextw --noali --tblout tbl.out -o /dev/null humas/${hmm} \$fa
        awk -v th=0.7 -f humas/hmmertblout2bed.awk tbl.out > tbl.bed
        sort -k 1.4,1 -k 2,2n tbl.bed > t0.bed
        bedmap --max-element --fraction-either 0.1 t0.bed > t1.bed
        awk '{ if (!(\$0 in a)) { a[\$0]; print } }' t1.bed > t0.bed
        python3 humas/overlap_filter.py t0.bed >> all.bed
    done
    cp all.bed ${sample_id}_${hap}_AS-HOR+SF.bed
    awk '{ if (length(\$4) == 2) { next } print }' all.bed > ${sample_id}_${hap}_AS-HOR.bed

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        hmmer: \$(nhmmer -h | grep -m1 HMMER | awk '{ print \$3 }')
        humas_hmmer: ${params.humas_archive.tokenize('/')[-1].replace('.tar.gz', '')}
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_${hap}_AS-HOR+SF.bed ${sample_id}_${hap}_AS-HOR.bed
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
