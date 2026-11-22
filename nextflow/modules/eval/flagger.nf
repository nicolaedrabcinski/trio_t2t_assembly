// Flagger v1.2.1 (HMM-Flagger): labels the diploid assembly Err / Dup / Hap / Col from HiFi read coverage.
process FLAGGER {
    tag "${sample_id}"
    label 'process_medium'
    container 'mobinasri/flagger:v1.2.1'
    publishDir { "${params.outdir}/eval/${sample_id}/flagger" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), path(diploid), path(fai), path(bam), path(bai)

    output:
    tuple val(sample_id), path("hmm_flagger_outputs/final_flagger_prediction.bed"), path("hmm_flagger_outputs/prediction_summary_final.tsv"), emit: results
    path "versions.yml", emit: versions

    script:
    """
    awk 'BEGIN { OFS = "\\t" } { print \$1, 0, \$2 }' ${fai} > whole_genome.bed
    printf '{\\n  "whole_genome" : "%s"\\n}\\n' "\$PWD/whole_genome.bed" > annotations_path.json
    bam2cov --bam ${bam} --output coverage_file.cov.gz --annotationJson annotations_path.json \\
        --threads ${task.cpus} --baselineAnnotation whole_genome
    mkdir -p hmm_flagger_outputs
    hmm_flagger --input coverage_file.cov.gz --outputDir hmm_flagger_outputs --preset hifi \\
        --labelNames Err,Dup,Hap,Col --threads ${task.cpus}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        flagger: 1.2.1
    END_VERSIONS
    """

    stub:
    """
    mkdir -p hmm_flagger_outputs
    touch hmm_flagger_outputs/final_flagger_prediction.bed hmm_flagger_outputs/prediction_summary_final.tsv
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
