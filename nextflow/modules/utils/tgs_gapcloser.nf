// TGS-GapCloser with ONT reads. Scaffolds are independent, so gapped scaffolds are split into
// length-balanced groups that run one after another (one subdirectory each: the tool writes
// its step tags into the CWD). Not in parallel: each group's minimap2 indexes all ONT reads
// (~59 GB RSS on trio1); 4 groups at once were OOM-killed (05.12.2026).
// Gapless scaffolds skip the tool; results are merged and checked.
// The groups run in a persistent directory, params.gapcloser_workdir/<sample>_<hap>_<signature>:
// step 4.1 (minimap2) takes ~40 h per haplotype on trio1, and a task that fails later (the gap
// filler was killed on both haplotypes, 13.12 and 15.12.2026) restarts from the last finished
// step instead of from zero. The signature is a hash of the real input paths and of the
// parameters that change the alignments, as in VERKKO and HIFIASM_TRIO.
// bin/tgs_gapfill.sh runs the steps: the wrapper's commands and tags, plus a read subset for 4.2.
process TGS_GAPCLOSER {
    tag "$sample_id"
    label 'process_high'
    conda "${projectDir}/envs/tgsgapcloser.lock.txt"
    publishDir { "${params.outdir}/assembly/${sample_id}/gap_filling" }, mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(sample_id), val(hap), path(assembly), path(ont_reads)

    output:
    tuple val(sample_id), val(hap), path("${sample_id}_${hap}_gapclosed.fa"), emit: assembly
    path "tgsgapcloser.log", emit: log
    path "versions.yml"    , emit: versions

    script:
    def prefix  = "${sample_id}_${hap}"
    """
    set -o pipefail

    split_scaffolds.py split --fasta ${assembly} --groups ${params.gapcloser_groups} --prefix ${prefix}

    groups=(\$(ls ${prefix}.group*.fa 2>/dev/null || true))
    reads=\$(readlink -f ${ont_reads})
    SIG=\$(printf '%s\\n' "tgsgapcloser:1.2.1" "scaff:\$(readlink -f ${assembly})" "ont:\$reads" \\
        "groups:${params.gapcloser_groups}" "minmap:${params.gapcloser_minmap}" \\
        "endwin:${params.gapcloser_endwin}" "endwin_k:${params.gapcloser_endwin_k}" | sha1sum | cut -c1-12)
    RUN="${params.gapcloser_workdir}/${prefix}_\$SIG"
    mkdir -p "\$RUN"
    echo "TGS-GapCloser run directory: \$RUN" | tee tgsgapcloser.log

    # Step 4.1 maps whole contigs, but TGS-GapCloser keeps only hits starting within 1 Mb of a
    # contig end; with long contigs minimap2 ran on ~1 thread (~11 days per haplotype, trio1).
    # The shim maps only the ends, many pieces per batch, and restores full-contig coordinates.
    if [ ${params.gapcloser_endwin} -gt 0 ]; then
        export TGS_MM2_WIN=${params.gapcloser_endwin} TGS_MM2_K=${params.gapcloser_endwin_k}
        export PATH="${projectDir}/bin/tgs_mm2:\$PATH"
    fi

    fail=0
    for g in "\${groups[@]}"; do
        d=\${g%.fa}
        gfa=\$(readlink -f \$g)
        mkdir -p "\$RUN/\$d"
        ( cd "\$RUN/\$d" && tgs_gapfill.sh "\$gfa" "\$reads" ${task.cpus} ' ${params.gapcloser_minmap} ' > tgs.log 2>&1 ) || { fail=1; }
        echo "== \$d" >> tgsgapcloser.log
        cat "\$RUN/\$d/tgs.log" >> tgsgapcloser.log 2>/dev/null || true
        [ \$fail -eq 0 ] || break
        # hard links (same filesystem) into the task directory, for the merge
        mkdir -p \$d
        for f in out.scaff_seqs out.name_map; do ln -f "\$RUN/\$d/\$f" \$d/ || cp "\$RUN/\$d/\$f" \$d/; done
        mv \$d/out.scaff_seqs \$d/out.fa
    done
    if [ \$fail -ne 0 ]; then echo "ERROR: a TGS-GapCloser group failed, see tgsgapcloser.log" >&2; exit 1; fi

    parts=(); maps=()
    for g in "\${groups[@]}"; do d=\${g%.fa}; parts+=(\$d/out.fa); maps+=(\$d/out.name_map); done
    split_scaffolds.py merge --expect ${assembly} --out ${prefix}_gapclosed.fa \\
        --passthrough ${prefix}.passthrough.fa --parts "\${parts[@]}" --name-maps "\${maps[@]}"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        tgs-gapcloser: "1.2.1"
        seqkit: "\$(seqkit version | sed 's/seqkit v//')"
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_${hap}_gapclosed.fa
    touch tgsgapcloser.log
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
