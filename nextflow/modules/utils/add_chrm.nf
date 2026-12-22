// Mitochondrial genome from the assemblers' contigs (bin/add_chrm.py), appended to the haplotype that carries
// it (params.chrm_hap: the mitochondrion is inherited from the mother). Sarashetti et al. 2025 also took it
// from the contigs by the reference. Runs after gap filling, so the TGS-GapCloser input stays the same.
process ADD_CHRM {
    tag "${sample_id}_${hap}"
    label 'process_low'
    conda "${projectDir}/envs/uv.lock.txt"
    publishDir { "${params.outdir}/assembly/${sample_id}/chrM" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(assembly), val(assemblers), path(contigs), path(pafs)

    output:
    tuple val(sample_id), val(hap), path("${sample_id}_${hap}_with_chrM.fa"), emit: assembly
    path "${sample_id}_${hap}_chrM.tsv"                                     , emit: report

    script:
    def cands = [assemblers, contigs, pafs].transpose().collect { a, f, p -> "--cand ${a}=${f}:${p}" }.join(' ')
    """
    add_chrm.py --assembly ${assembly} ${cands} --prefix ${sample_id}_${hap} \\
        --out-fasta ${sample_id}_${hap}_with_chrM.fa --report ${sample_id}_${hap}_chrM.tsv
    """

    stub:
    """
    cp ${assembly} ${sample_id}_${hap}_with_chrM.fa
    touch ${sample_id}_${hap}_chrM.tsv
    """
}
