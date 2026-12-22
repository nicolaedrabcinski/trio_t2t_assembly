process MERFIN_POLISH {
    tag "$sample_id"
    label 'process_high'
    conda "${projectDir}/envs/merfin.lock.txt"
    publishDir { "${params.outdir}/polishing/${sample_id}/merfin" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(assembly), path(vcf), path(readmers), val(peak)

    output:
    tuple val(sample_id), val(hap), path(assembly), path("${sample_id}_${hap}_merfin.polish.vcf"), emit: vcf
    path "versions.yml", emit: versions

    script:
    // -polish keeps only variants whose k-mers are supported by the reads (k-mer DB of the child's Illumina
    // reads); -peak = homozygous k-mer coverage of that DB (MERYL_HISTOGRAM)
    """
    merfin \\
        -polish \\
        -sequence ${assembly} \\
        -readmers ${readmers} \\
        -peak ${peak} \\
        -vcf ${vcf} \\
        -output ${sample_id}_${hap}_merfin \\
        -threads ${task.cpus} \\
        -memory ${params.merfin_memory}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        merfin: \$(merfin --version 2>&1 | head -1 | sed 's/merfin //')
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_${hap}_merfin.polish.vcf
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
