process SVIM_ASM {
    tag "${sample_id}_${hap}"
    label 'process_medium'
    conda "${projectDir}/envs/svim_asm.lock.txt"
    publishDir { "${params.outdir}/sv/${sample_id}/svim_asm/${hap}" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(assembly), path(ref)

    output:
    tuple val(sample_id), val(hap), path("svim_asm/variants.vcf"), emit: vcf
    path "versions.yml", emit: versions

    script:
    """
    set -o pipefail
    minimap2 -t ${task.cpus} -ax asm5 --cs -r2k ${ref} ${assembly} \\
        | samtools sort > ${sample_id}_${hap}_aln.bam
    samtools index ${sample_id}_${hap}_aln.bam

    svim-asm haploid \\
        svim_asm \\
        ${sample_id}_${hap}_aln.bam \\
        ${ref}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        svim-asm: \$(svim-asm --version 2>&1 | head -1)
    END_VERSIONS
    """

    stub:
    """
    mkdir -p svim_asm
    touch svim_asm/variants.vcf
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
