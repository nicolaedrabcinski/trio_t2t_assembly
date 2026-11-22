include { sampleName; readFile } from '../functions/samplesheet'
include { HIFIASM       } from '../modules/assembly/hifiasm'
include { VERKKO        } from '../modules/assembly/verkko'
include { GFA_TO_FASTA  } from '../modules/utils/gfa_to_fasta'
include { SAMTOOLS_FAIDX } from '../modules/utils/samtools_faidx'
include { SEQKIT_STATS  } from '../modules/qc/seqkit_stats'

workflow PACBIO_ASSEMBLY {
    take:
    ch_pat_kmers    // path to paternal meryl DB
    ch_mat_kmers    // path to maternal meryl DB

    main:
    no_file = file('NO_FILE')
    ch_hifi = Channel.value([sampleName('child'), readFile('child', 'hifi')])

    // --- Hifiasm haploid ---
    HIFIASM(ch_hifi)

    // Convert primary GFA → FASTA
    GFA_TO_FASTA(
        HIFIASM.out.primary_gfa.map { s, gfa -> [s, 'haploid_primary', gfa] }
    )

    // --- Verkko HiFi-only haploid ---
    ch_verkko_haploid = Channel.value([
        sampleName('child'), 'pacbio_only',
        readFile('child', 'hifi'),
        no_file, no_file, no_file
    ])
    VERKKO(ch_verkko_haploid)

    // --- Stats ---
    SEQKIT_STATS(
        GFA_TO_FASTA.out.fasta.map { s, hap, fa -> [s, "hifiasm_${hap}", fa] }
    )

    emit:
    hifiasm_gfa    = HIFIASM.out.primary_gfa
    hifiasm_fasta  = GFA_TO_FASTA.out.fasta
    verkko_fasta    = VERKKO.out.fasta
    stats          = SEQKIT_STATS.out.stats
    versions       = HIFIASM.out.versions.mix(VERKKO.out.versions, GFA_TO_FASTA.out.versions)
}
