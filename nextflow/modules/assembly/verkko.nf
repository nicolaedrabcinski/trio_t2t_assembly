// Verkko — flexible mode (HiFi, ONT, or combined; with/without trio)
//
// Verkko is itself a snakemake workflow, so it runs in a PERSISTENT directory outside the task dir
// (params.verkko_dir, default <outdir>/verkko_run/<sample>_<mode>): snakemake's own resume then works
// across Nextflow retries/re-launches. bin/run_verkko.sh decides success from the snakemake log and
// the expected FASTAs (Verkko 1.4.1's launcher always exits 0), prints progress heartbeats into the
// task log and writes verkko_summary.tsv. The task output is a small dir of symlinks, not the whole
// (hundreds of GB) assembly tree.
process VERKKO {
    tag "${sample_id}_${mode}"
    label 'process_high'
    errorStrategy 'finish'      // a failed Verkko must stop the run, never be marked as done
    publishDir { "${params.outdir}/assembly/${mode}/${sample_id}/verkko" }, mode: 'copy'

    input:
    tuple val(sample_id), val(mode), path(hifi_reads), path(ont_reads), path(pat_kmers), path(mat_kmers)

    output:
    tuple val(sample_id), val(mode), path("verkko_out"), emit: assembly_dir
    path "verkko_out/verkko.log"        , emit: log
    path "verkko_out/verkko_summary.tsv", emit: summary
    path "versions.yml"                 , emit: versions

    script:
    def hifi_flag  = hifi_reads.name != 'NO_FILE' ? "--hifi ${hifi_reads}" : ""
    def ont_flag   = ont_reads.name  != 'NO_FILE' ? "--nano ${ont_reads}"  : ""
    def trio_flags = (pat_kmers.name != 'NO_FILE' && mat_kmers.name != 'NO_FILE') \
                     ? "--hap-kmers ${pat_kmers} ${mat_kmers} trio" : ""
    // verkko defaults to 64 GB, which caps overlap jobs at 2 in parallel; leave ~10 GB headroom
    def local_mem  = task.memory ? task.memory.toGiga() - 10 : 64
    def workdir    = params.verkko_dir ?: "${params.outdir}/verkko_run/${sample_id}_${mode}"
    """
    run_verkko.sh ${workdir} verkko_out -- \\
        ${hifi_flag} \\
        ${ont_flag} \\
        --threads ${task.cpus} \\
        --local-memory ${local_mem} \\
        --ali-run ${params.verkko_ali_cpus} ${params.verkko_ali_mem_gb} 24 \\
        --snakeopts "--latency-wait 120" \\
        ${trio_flags}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        verkko: \$(verkko --version 2>&1 | head -1)
    END_VERSIONS
    """
}
