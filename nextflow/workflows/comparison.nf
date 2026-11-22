include { SEQKIT_STATS } from '../modules/qc/seqkit_stats'
include { QUAST        } from '../modules/analysis/quast'

workflow TECH_COMPARISON {
    take:
    ch_assemblies   // channel: [ sample_id, assembler_label, path(fasta) ]

    main:
    // seqkit stats on every assembly
    SEQKIT_STATS(ch_assemblies)

    // QUAST against CHM13 when a reference is configured
    def ref = params.chm13_ref ? file(params.chm13_ref, checkIfExists: true) : []

    // Group all assemblies for a combined QUAST report
    ch_quast_input = ch_assemblies
        .map { sample, label, fa -> fa }
        .collect()

    QUAST('all_technologies', ch_quast_input, ref)

    emit:
    stats    = SEQKIT_STATS.out.stats
    versions = SEQKIT_STATS.out.versions.mix(QUAST.out.versions)
}
