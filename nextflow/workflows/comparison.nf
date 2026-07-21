include { SEQKIT_STATS } from '../modules/qc/seqkit_stats'
include { QUAST        } from '../modules/analysis/quast'

workflow TECH_COMPARISON {
    take:
    ch_assemblies   // channel: [ sample_id, assembler_label, path(fasta) ]

    main:
    no_file = file('NO_FILE')

    // seqkit stats on every assembly
    SEQKIT_STATS(ch_assemblies)

    // QUAST — if reference exists
    ch_ref = params.chm13_ref != '' && file(params.chm13_ref).exists()
           ? Channel.value(file(params.chm13_ref))
           : Channel.value(no_file)

    // Group all assemblies for a combined QUAST report
    ch_quast_input = ch_assemblies
        .map { sample, label, fa -> fa }
        .collect()

    QUAST('all_technologies', ch_quast_input, ch_ref.first())

    emit:
    stats    = SEQKIT_STATS.out.stats
    versions = SEQKIT_STATS.out.versions.mix(QUAST.out.versions)
}
