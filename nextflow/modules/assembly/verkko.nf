// Verkko — flexible mode (HiFi, ONT, or combined; with/without trio).
// Verkko runs for days, so its snakemake directory lives outside the task directory, in
// params.verkko_workdir/<sample>_<mode>_<signature>: a task that is stopped (SIGTERM, OOM, reboot)
// and started again by -resume continues from the last finished snakemake step instead of from zero.
// The signature is a hash of the Verkko version and the resolved input paths, so a different input set
// gets a fresh directory; resources (cpus, memory, --ali-run) are not part of it.
// Inputs are passed by their real paths: verkko's snakemake uses --rerun-triggers mtime, and the
// symlinks Nextflow stages anew in every task directory would look newer than the finished outputs.
// The launcher returns snakemake's exit status, so a failed assembly fails the task.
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
    def trio = pat_kmers && mat_kmers
    def hifi = hifi_reads ? hifi_reads.join(' ') : ''
    def ont  = ont_reads  ? ont_reads.join(' ')  : ''
    def pat  = trio ? pat_kmers.join(' ') : ''
    def mat  = trio ? mat_kmers.join(' ') : ''
    // leave ~10 GB of the task memory to the OS and verkko's own launcher
    def local_mem = task.memory.toGiga() - 10
    """
    set -o pipefail
    real() { for f in "\$@"; do readlink -f "\$f"; done | tr '\\n' ' '; }
    HIFI=\$(real ${hifi})
    ONT=\$(real ${ont})
    PAT=\$(real ${pat})
    MAT=\$(real ${mat})
    VERSION=\$(verkko --version 2>&1 | head -1)
    SIG=\$(printf '%s\\n' "\$VERSION" "${mode}" "hifi:\$HIFI" "ont:\$ONT" "pat:\$PAT" "mat:\$MAT" | sha1sum | cut -c1-12)
    RUN="${params.verkko_workdir}/${sample_id}_${mode}_\$SIG"
    mkdir -p "\$RUN"
    echo "verkko run directory: \$RUN" | tee verkko.log

    verkko -d "\$RUN/asm" \\
        \${HIFI:+--hifi \$HIFI} \\
        \${ONT:+--nano \$ONT} \\
        --local-cpus ${task.cpus} \\
        --local-memory ${local_mem} \\
        --ali-run ${params.verkko_ali_cpus} ${params.verkko_ali_mem_gb} 24 \\
        ${trio ? '--hap-kmers $PAT $MAT trio' : ''} \\
        2>&1 | tee -a verkko.log

    # hard links (same filesystem) into the task directory, for publishDir and downstream steps
    ls "\$RUN"/asm/assembly*.fasta > /dev/null || { echo "no assembly*.fasta in \$RUN/asm" >&2; exit 1; }
    mkdir asm
    for f in "\$RUN"/asm/assembly*.fasta; do ln "\$f" asm/ || cp "\$f" asm/; done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        verkko: \$VERSION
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
