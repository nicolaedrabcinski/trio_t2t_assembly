// Select chromosome-scale contigs from several assemblers and scaffold them on CHM13
// (Sarashetti et al. 2025: selection by contiguity + telomeres, template-based scaffolding).
process SCAFFOLD_BY_TEMPLATE {
    tag "${sample_id}_${hap}"
    label 'process_low'
    conda "${projectDir}/envs/uv.lock.txt"
    publishDir { "${params.outdir}/assembly/${sample_id}/scaffolding/${hap}" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), val(assemblers), path(contigs), path(pafs)

    output:
    tuple val(sample_id), val(hap), path("${sample_id}_${hap}_scaffolds.fa"), emit: assembly
    path "${sample_id}_${hap}_selection.tsv", emit: selection
    path "${sample_id}_${hap}_unplaced.tsv" , emit: unplaced
    path "${sample_id}_${hap}_gaps.bed"     , emit: gaps

    script:
    def cands = [assemblers, contigs, pafs].transpose().collect { a, f, p -> "--cand ${a}=${f}:${p}" }.join(' ')
    """
    set -o pipefail

    scaffold_by_template.py ${cands} \\
        --prefix ${sample_id}_${hap} \\
        --min-span ${params.scaffold_min_span} \\
        --min-chrom-cov ${params.scaffold_min_chrom_cov} \\
        --cov-tie ${params.scaffold_cov_tie}
    """

    stub:
    """
    touch ${sample_id}_${hap}_scaffolds.fa
    touch ${sample_id}_${hap}_selection.tsv
    touch ${sample_id}_${hap}_unplaced.tsv
    touch ${sample_id}_${hap}_gaps.bed
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
