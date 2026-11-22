// Telomere patching (paper: Tel_Sequences + SPOA on the outer 250 kb). Reads with telomeric repeats are
// aligned to the terminal windows of every scaffold; ends without a telomere get a consensus of the reads'
// overhangs (bin/patch_telomeres.py).
process TELOMERE_PATCH {
    tag "${sample_id}_${hap}"
    label 'process_medium'
    conda "${projectDir}/envs/telomere.lock.txt"
    publishDir { "${params.outdir}/assembly/${sample_id}/telomere_patch" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(assembly), path(hifi_reads), path(ont_reads)

    output:
    tuple val(sample_id), val(hap), path("${sample_id}_${hap}_telpatched.fa"), emit: assembly
    tuple val(sample_id), val(hap), path("${sample_id}_${hap}_telomeres.tsv"), emit: report
    path "versions.yml"                                                      , emit: versions

    script:
    def w = params.telomere_window
    """
    set -o pipefail
    # reads carrying >= 4 consecutive telomere repeats (either strand)
    seqkit grep -j ${task.cpus} -s -r -p '(TTAGGG){4}' -p '(CCCTAA){4}' ${hifi_reads} -o tel_hifi.fq.gz
    seqkit grep -j ${task.cpus} -s -r -p '(TTAGGG){4}' -p '(CCCTAA){4}' ${ont_reads}  -o tel_ont.fq.gz

    # terminal windows, named <scaffold>__start / <scaffold>__end, both read along the scaffold
    samtools faidx ${assembly}
    awk -v w=${w} 'BEGIN { OFS = "\\t" } { e = (\$2 < w ? \$2 : w); print \$1 ":1-" e, \$1 "__start"; print \$1 ":" (\$2 - e + 1) "-" \$2, \$1 "__end" }' ${assembly}.fai > windows.tsv
    cut -f1 windows.tsv | xargs samtools faidx ${assembly} > windows_raw.fa
    awk 'NR == FNR { name[">" \$1] = ">" \$2; next } /^>/ { \$0 = name[\$1] } { print }' windows.tsv windows_raw.fa > windows.fa

    minimap2 -t ${task.cpus} -ax map-hifi windows.fa tel_hifi.fq.gz | samtools view -b -F 4 -o tel_hifi.bam -
    minimap2 -t ${task.cpus} -ax map-ont  windows.fa tel_ont.fq.gz  | samtools view -b -F 4 -o tel_ont.bam -
    samtools merge -f -@ ${task.cpus} - tel_hifi.bam tel_ont.bam | samtools sort -@ ${task.cpus} -o tel.bam
    samtools index tel.bam

    patch_telomeres.py --assembly ${assembly} --bam tel.bam \\
        --out-fasta ${sample_id}_${hap}_telpatched.fa --report ${sample_id}_${hap}_telomeres.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        seqkit: \$(seqkit version | sed 's/seqkit v//')
        minimap2: \$(minimap2 --version)
        spoa: \$(spoa --version 2>&1 | head -1)
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_${hap}_telpatched.fa ${sample_id}_${hap}_telomeres.tsv
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
