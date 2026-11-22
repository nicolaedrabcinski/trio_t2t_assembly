// Verkko — flexible mode (HiFi, ONT, or combined; with/without trio).
// Runs entirely inside the task directory like any other process; the launcher returns
// snakemake's exit status, so a failed assembly fails the task.
// Trio mode: haplotype1 = first --hap-kmers set (paternal), haplotype2 = second (maternal).
process VERKKO {
    tag "${sample_id}_${mode}"
    label 'process_high'
    conda "${projectDir}/envs/verkko.lock.txt"
    publishDir { "${params.outdir}/assembly/${mode}/${sample_id}/verkko" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    // optional inputs: pass [] when absent (no HiFi / no ONT / no trio k-mers)
    tuple val(sample_id), val(mode), path(hifi_reads, arity: '0..*'), path(ont_reads, arity: '0..*'), path(pat_kmers, arity: '0..*'), path(mat_kmers, arity: '0..*')

    output:
    tuple val(sample_id), val(mode), path("asm/assembly*.fasta"), emit: fasta   // assembly.fasta (+ haplotype1/2 in trio mode)
    path "verkko.log"                                         , emit: log
    path "versions.yml"                                       , emit: versions

    script:
    def hifi_flag  = hifi_reads ? "--hifi ${hifi_reads}" : ""
    def ont_flag   = ont_reads  ? "--nano ${ont_reads}"  : ""
    def trio_flags = (pat_kmers && mat_kmers) \
                     ? "--hap-kmers ${pat_kmers} ${mat_kmers} trio" : ""
    // leave ~10 GB of the task memory to the OS and verkko's own launcher
    def local_mem  = task.memory.toGiga() - 10
    """
    set -o pipefail
    verkko -d asm \\
        ${hifi_flag} \\
        ${ont_flag} \\
        --local-cpus ${task.cpus} \\
        --local-memory ${local_mem} \\
        --ali-run ${params.verkko_ali_cpus} ${params.verkko_ali_mem_gb} 24 \\
        ${trio_flags} \\
        2>&1 | tee verkko.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        verkko: \$(verkko --version 2>&1 | head -1)
    END_VERSIONS
    """

    stub:
    """
    mkdir -p asm
    touch asm/assembly.fasta asm/assembly.haplotype1.fasta asm/assembly.haplotype2.fasta
    touch verkko.log
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
