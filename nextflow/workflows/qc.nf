include { SEQKIT_STATS } from '../modules/qc/seqkit_stats'
include { NANOPLOT     } from '../modules/qc/nanoplot'

workflow QC {
    take:
    ch_all_reads    // channel: [ sample_id, data_type, path ]
    ch_ont_reads    // channel: [ sample_id, path ]

    main:
    SEQKIT_STATS(ch_all_reads)
    NANOPLOT(ch_ont_reads)

    emit:
    stats    = SEQKIT_STATS.out.stats
    versions = SEQKIT_STATS.out.versions.mix(NANOPLOT.out.versions)
}
