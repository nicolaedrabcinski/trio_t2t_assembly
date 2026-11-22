// Reference slices for the real-data mini test: a CHM13 region (template + read capture) and the matching
// GRCh38 region with the GENCODE genes inside it (Liftoff / liftOver)
process REGION_REFS {
    label 'process_low'
    conda "${projectDir}/envs/samtools.lock.txt"
    publishDir "${params.outdir}", mode: 'copy', saveAs: { f -> f == 'versions.yml' ? null : f }

    input:
    path chm13 , stageAs: 'chm13/*'
    path grch38, stageAs: 'grch38/*'
    path gtf

    output:
    path "chm13_region.fa"  , emit: chm13
    path "grch38_region.fa" , emit: grch38
    path "gencode_region.gtf", emit: gtf
    path "versions.yml"     , emit: versions

    script:
    def (c38, r38) = params.test_region_grch38.tokenize(':')
    def (s38, e38) = r38.tokenize('-')
    """
    samtools faidx ${chm13} ${params.test_region_chm13} | sed 's/^>.*/>${params.test_region_chm13.tokenize(':')[0]}/' > chm13_region.fa
    samtools faidx ${grch38} ${params.test_region_grch38} | sed 's/^>.*/>${c38}/' > grch38_region.fa
    awk -F '\\t' -v c=${c38} -v s=${s38} -v e=${e38} '/^#/ || (\$1 == c && \$4 >= s && \$5 <= e)' ${gtf} > gencode_region.gtf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    """
    touch chm13_region.fa grch38_region.fa gencode_region.gtf
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
