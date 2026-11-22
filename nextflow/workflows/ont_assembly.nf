include { samplesheetRows; sampleName; readFile } from '../functions/samplesheet'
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
    ch_ont_samples = Channel.of('child', 'father', 'mother').map { role ->
        def row = samplesheetRows().find { r -> r.role == role && r.type == 'ont' }
        [sampleName(role), readFile(role, 'ont'), row.coverage as Float]
    }

    // --- Flye: all three samples ---
    FLYE(ch_ont_samples)

    // --- Verkko ONT-only ---
    // child: with trio k-mers (if available); parents: without
    ch_verkko_daughter = Channel.value([sampleName('child'), 'ont_only',
        no_file,                       // no HiFi
        readFile('child', 'ont'),      // ONT
        ch_pat_kmers,
        ch_mat_kmers
    ])

    ch_verkko_parents = Channel.of('father', 'mother').map { role ->
        [sampleName(role), 'ont_only', no_file, readFile(role, 'ont'), no_file, no_file]
    }

    VERKKO(ch_verkko_daughter.mix(ch_verkko_parents))

    // --- Stats ---
    SEQKIT_STATS(
        FLYE.out.assembly.map { s, fa -> [s, 'flye_ont', fa] }
    )

    emit:
    flye_assemblies  = FLYE.out.assembly
    verkko_fasta      = VERKKO.out.fasta
    stats            = SEQKIT_STATS.out.stats
    versions         = FLYE.out.versions.mix(VERKKO.out.versions, SEQKIT_STATS.out.versions)
}
