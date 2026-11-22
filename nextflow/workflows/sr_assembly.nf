include { sampleName; readFiles; readFile } from '../functions/samplesheet'
include { BAM_TO_FASTQ   } from '../modules/utils/bam_to_fastq'
include { SEQTK_SAMPLE   } from '../modules/utils/seqtk_sample'
include { MEGAHIT        } from '../modules/assembly/megahit'
include { SEQKIT_STATS   } from '../modules/qc/seqkit_stats'
include { SAMTOOLS_FAIDX } from '../modules/utils/samtools_faidx'

// Illumina is subsampled per role to params.sr_fraction (set in the dataset params file, e.g. params/trio1.yaml)
// so that together with BGI each sample reaches ~50x.

workflow SR_ASSEMBLY {

    main:

    // ── Шаг 1: BAM → FASTQ для BGI родителей ──
    ch_bgi_bams = Channel.of('father', 'mother').map { role -> [sampleName(role), readFile(role, 'bgi_bam')] }
    BAM_TO_FASTQ(ch_bgi_bams)

    ch_bgi_by_sample = BAM_TO_FASTQ.out.reads
        .map { sample, r1, r2 -> [sample, r1, r2] }

    // ── Шаг 2: субсэмплинг Illumina до нужной фракции ──
    ch_ill_to_sample = Channel.of('child', 'father', 'mother').map { role ->
        [sampleName(role), readFiles(role, 'illumina_r1'), readFiles(role, 'illumina_r2'), params.sr_fraction[role]]
    }
    SEQTK_SAMPLE(ch_ill_to_sample)

    ch_ill_sub = SEQTK_SAMPLE.out.reads
        .map { sample, r1, r2 -> [sample, r1, r2] }

    // ── Шаг 3: объединяем субсэмплированную Illumina + (все) BGI → MEGAHIT ──
    // Daughter: BGI уже в FASTQ, добавляем напрямую
    def child = sampleName('child')
    ch_daughter_bgi = Channel.value([child, readFile('child', 'bgi_r1'), readFile('child', 'bgi_r2')])

    ch_daughter_megahit = ch_ill_sub
        .filter { r -> r[0] == child }
        .combine(ch_daughter_bgi.map { _s, r1, r2 -> [r1, r2] })
        .map { sample, ill_r1, ill_r2, bgi_r1, bgi_r2 ->
            [sample, [ill_r1, bgi_r1], [ill_r2, bgi_r2]]
        }

    // Father/Mother: BGI из BAM_TO_FASTQ
    ch_parents_megahit = ch_ill_sub
        .filter { r -> r[0] != child }
        .join(ch_bgi_by_sample)
        .map { sample, ill_r1, ill_r2, bgi_r1, bgi_r2 ->
            [sample, [ill_r1, bgi_r1], [ill_r2, bgi_r2]]
        }

    ch_megahit_input = ch_daughter_megahit.mix(ch_parents_megahit)

    // ── Шаг 4: MEGAHIT — один образец за раз (queueSize 1) ──
    MEGAHIT(ch_megahit_input)

    // ── Шаг 5: статистика ──
    SEQKIT_STATS(
        MEGAHIT.out.contigs.map { sample, fa -> [sample, 'megahit_sr', fa] }
    )

    SAMTOOLS_FAIDX(
        MEGAHIT.out.contigs.map { sample, fa -> [sample, 'megahit', fa] }
    )

    emit:
    megahit_contigs = MEGAHIT.out.contigs
    stats           = SEQKIT_STATS.out.stats
    versions        = MEGAHIT.out.versions.mix(
                        BAM_TO_FASTQ.out.versions,
                        SEQTK_SAMPLE.out.versions,
                        SEQKIT_STATS.out.versions
                      )
}
