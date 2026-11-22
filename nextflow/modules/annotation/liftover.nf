// liftOver of the GENCODE annotation from GRCh38 to the assembly through a whole-genome chain
// (minimap2 asm5 --cs -> transanno minimap2chain -> transanno liftgene). Complements Liftoff, which
// re-aligns gene sequences instead of following the chain.
process LIFTOVER {
    tag "${sample_id}_${hap}"
    label 'process_high'
    conda "${projectDir}/envs/transanno.lock.txt"
    publishDir { "${params.outdir}/annotation/${sample_id}/liftover/${hap}" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(assembly)
    path ref     // GRCh38: the coordinates of the annotation
    path gtf     // GENCODE GTF

    output:
    tuple val(sample_id), val(hap), path("${sample_id}_${hap}_liftover.gtf.gz"), path("${sample_id}_${hap}_liftover_failed.gtf.gz"), emit: gtf
    path "${sample_id}_${hap}_GRCh38_to_asm.chain", emit: chain
    path "versions.yml", emit: versions

    script:
    """
    set -o pipefail
    # minimap2 <new assembly> <old reference>: chain from GRCh38 coordinates to the assembly
    minimap2 -t ${task.cpus} -cx asm5 --cs ${assembly} ${ref} > grch38_vs_asm.paf
    transanno minimap2chain grch38_vs_asm.paf --output ${sample_id}_${hap}_GRCh38_to_asm.chain
    transanno liftgene ${gtf} --chain ${sample_id}_${hap}_GRCh38_to_asm.chain \\
        --output ${sample_id}_${hap}_liftover.gtf.gz --failed ${sample_id}_${hap}_liftover_failed.gtf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: \$(minimap2 --version)
        transanno: \$(transanno --version 2>&1 | awk '{ print \$NF }')
    END_VERSIONS
    """

    stub:
    """
    echo | gzip > ${sample_id}_${hap}_liftover.gtf.gz
    echo | gzip > ${sample_id}_${hap}_liftover_failed.gtf.gz
    touch ${sample_id}_${hap}_GRCh38_to_asm.chain
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
