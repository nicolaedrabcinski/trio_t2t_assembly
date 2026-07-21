include { FLYE          } from '../modules/assembly/flye'
include { VERKKO        } from '../modules/assembly/verkko'
include { SEQKIT_STATS  } from '../modules/qc/seqkit_stats'
include { SAMTOOLS_FAIDX } from '../modules/utils/samtools_faidx'

workflow ONT_ASSEMBLY {
    take:
    ch_pat_kmers    // path: paternal-specific k-mers meryl DB (optional)
    ch_mat_kmers    // path: maternal-specific k-mers meryl DB (optional)

    main:
    no_file = file('NO_FILE')

    // ONT samples: [sample_id, reads, coverage]
    ch_ont_samples = Channel.from([
        ['Daughter', file(params.daughter_ont), 17.5],
        ['Father',   file(params.father_ont),   11.9],
        ['Mother',   file(params.mother_ont),   11.0]
    ])

    // --- Flye: all three samples ---
    FLYE(ch_ont_samples)

    // --- Verkko ONT-only ---
    // Daughter: with trio k-mers (if available); Father/Mother: without
    ch_verkko_daughter = Channel.value(['Daughter', 'ont_only',
        no_file,                    // no HiFi
        file(params.daughter_ont),  // ONT
        ch_pat_kmers,
        ch_mat_kmers
    ])

    ch_verkko_parents = Channel.from([
        ['Father', 'ont_only', no_file, file(params.father_ont), no_file, no_file],
        ['Mother', 'ont_only', no_file, file(params.mother_ont), no_file, no_file]
    ])

    VERKKO(ch_verkko_daughter.mix(ch_verkko_parents))

    // --- Stats ---
    SEQKIT_STATS(
        FLYE.out.assembly.map { s, fa -> [s, 'flye_ont', fa] }
    )

    emit:
    flye_assemblies  = FLYE.out.assembly
    verkko_dirs      = VERKKO.out.assembly_dir
    stats            = SEQKIT_STATS.out.stats
    versions         = FLYE.out.versions.mix(VERKKO.out.versions, SEQKIT_STATS.out.versions)
}
