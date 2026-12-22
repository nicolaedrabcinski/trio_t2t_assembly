// Reference for SV calling with centromeres, satellites and repeats >= 10 kb masked (bin/mask_ref.py)
process MASK_REF {
    tag "${ref.baseName}"
    label 'process_low'
    conda "${projectDir}/envs/uv.lock.txt"
    publishDir { "${params.outdir}/sv/reference" }, mode: params.publish_dir_mode

    input:
    path(ref)
    path(censat)
    path(rmsk)

    output:
    path("${ref.baseName}.sv_masked.fa"), emit: fasta
    path("${ref.baseName}.sv_masked.bed"), emit: bed

    script:
    """
    mask_ref.py --ref ${ref} --censat ${censat} --rmsk ${rmsk} --min-repeat ${params.sv_mask_min_repeat} \\
        --out-fasta ${ref.baseName}.sv_masked.fa --out-bed ${ref.baseName}.sv_masked.bed
    """

    stub:
    """
    cp ${ref} ${ref.baseName}.sv_masked.fa
    touch ${ref.baseName}.sv_masked.bed
    """
}
