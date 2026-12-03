// Hifiasm — PacBio HiFi-only (no ONT)
process HIFIASM {
    tag "$sample_id"
    label 'process_high'
    conda "${projectDir}/envs/hifiasm.lock.txt"
    publishDir { "${params.outdir}/assembly/pacbio_only/${sample_id}/hifiasm" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), path(hifi_reads)

    output:
    tuple val(sample_id), path("${sample_id}.bp.p_ctg.gfa"), emit: primary_gfa
    tuple val(sample_id), path("${sample_id}.bp.a_ctg.gfa"), emit: alt_gfa
    path "hifiasm.log"  , emit: log
    path "versions.yml" , emit: versions

    script:
    """
    set -o pipefail

    hifiasm \\
        -o ${sample_id} \\
        -t ${task.cpus} \\
        ${hifi_reads} \\
        2>&1 | tee hifiasm.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        hifiasm: \$(hifiasm --version 2>&1 | head -1)
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}.bp.p_ctg.gfa
    touch ${sample_id}.bp.a_ctg.gfa
    touch hifiasm.log
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}

// Hifiasm trio-mode: PacBio HiFi + parental yak k-mers (+ optional ONT --ul)
// Runs in a persistent directory under params.hifiasm_workdir: hifiasm saves error-corrected reads and
// overlaps as <prefix>.*.bin and reuses them on the next run, so a task that dies later (e.g. OOM while
// building the graph) restarts without the ~4 h of correction and overlapping. The directory name is a hash
// of the hifiasm version, --hom-cov and the real input paths, so other inputs never pick up stale .bin files.
process HIFIASM_TRIO {
    tag "$sample_id"
    label 'process_high'
    conda "${projectDir}/envs/hifiasm.lock.txt"
    publishDir { "${params.outdir}/assembly/combined/${sample_id}/hifiasm_trio" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), path(hifi_reads), path(ont_reads, arity: '0..*'), path(pat_kmers), path(mat_kmers)   // ont_reads: [] when absent
    val hom_cov

    output:
    tuple val(sample_id), path("${sample_id}.dip.hap1.p_ctg.gfa"), emit: hap1_gfa
    tuple val(sample_id), path("${sample_id}.dip.hap2.p_ctg.gfa"), emit: hap2_gfa
    path "hifiasm_trio.log", emit: log
    path "versions.yml"    , emit: versions

    script:
    def hifi = [hifi_reads].flatten().join(' ')
    def ont  = ont_reads ? [ont_reads].flatten().join(' ') : ''
    """
    set -o pipefail
    real() { for f in "\$@"; do readlink -f "\$f"; done | tr '\\n' ' '; }
    HIFI=\$(real ${hifi})
    ONT=\$(real ${ont} | xargs | tr ' ' ',')   # --ul takes a comma-separated list
    PAT=\$(readlink -f ${pat_kmers})
    MAT=\$(readlink -f ${mat_kmers})
    VERSION=\$(hifiasm --version 2>&1 | head -1)
    SIG=\$(printf '%s\\n' "\$VERSION" "hom_cov:${hom_cov}" "hifi:\$HIFI" "ont:\$ONT" "pat:\$PAT" "mat:\$MAT" | sha1sum | cut -c1-12)
    RUN="${params.hifiasm_workdir}/${sample_id}_\$SIG"
    mkdir -p "\$RUN"
    echo "hifiasm run directory: \$RUN" | tee hifiasm_trio.log

    hifiasm \\
        -o "\$RUN/${sample_id}" \\
        -t ${task.cpus} \\
        --hom-cov ${hom_cov} \\
        -1 "\$PAT" \\
        -2 "\$MAT" \\
        \${ONT:+--ul \$ONT} \\
        \$HIFI \\
        2>&1 | tee -a hifiasm_trio.log

    # hard links (same filesystem) into the task directory, for publishDir and downstream steps
    for h in hap1 hap2; do
        f="\$RUN/${sample_id}.dip.\$h.p_ctg.gfa"
        test -s "\$f" || { echo "missing \$f" >&2; exit 1; }
        ln "\$f" . || cp "\$f" .
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        hifiasm: \$VERSION
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}.dip.hap1.p_ctg.gfa
    touch ${sample_id}.dip.hap2.p_ctg.gfa
    touch hifiasm_trio.log
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
