include { BAM_TO_FASTQ   } from '../modules/utils/bam_to_fastq'
include { SEQTK_SAMPLE   } from '../modules/utils/seqtk_sample'
include { MEGAHIT        } from '../modules/assembly/megahit'
include { SEQKIT_STATS   } from '../modules/qc/seqkit_stats'
include { SAMTOOLS_FAIDX } from '../modules/utils/samtools_faidx'

// Субсэмплинг до 50x покрытия (геном 3 Gb):
//   Daughter Illumina: 2192M ридов (110x) → фракция 0.129 → итого 50x с BGI
//   Father   Illumina: 1525M ридов (77x)  → фракция 0.212 → итого 50x с BGI
//   Mother BGI: BAM не посчитан, используем 0.250 как оценку

workflow SR_ASSEMBLY {

    main:

    // ── Шаг 1: BAM → FASTQ для Father и Mother BGI (последовательно) ──
    ch_bgi_bams = Channel.from([
        ['Father', file(params.father_bgi_bam)],
        ['Mother', file(params.mother_bgi_bam)]
    ])
    BAM_TO_FASTQ(ch_bgi_bams)

    ch_bgi_by_sample = BAM_TO_FASTQ.out.reads
        .map { sample, r1, r2 -> [sample, r1, r2] }

    // ── Шаг 2: субсэмплинг Illumina до нужной фракции ──
    ch_ill_to_sample = Channel.from([
        ['Daughter', files(params.daughter_ill_r1, checkIfExists: true).sort(), files(params.daughter_ill_r2, checkIfExists: true).sort(), 0.129],
        ['Father',   files(params.father_ill_r1,   checkIfExists: true).sort(), files(params.father_ill_r2,   checkIfExists: true).sort(), 0.212],
        ['Mother',   files(params.mother_ill_r1,   checkIfExists: true).sort(), files(params.mother_ill_r2,   checkIfExists: true).sort(), 0.250],
    ])
    SEQTK_SAMPLE(ch_ill_to_sample)

    ch_ill_sub = SEQTK_SAMPLE.out.reads
        .map { sample, r1, r2 -> [sample, r1, r2] }

    // ── Шаг 3: объединяем субсэмплированную Illumina + (все) BGI → MEGAHIT ──
    // Daughter: BGI уже в FASTQ, добавляем напрямую
    ch_daughter_bgi = Channel.value(
        ['Daughter',
         file(params.daughter_bgi_r1),
         file(params.daughter_bgi_r2)]
    )

    ch_daughter_megahit = ch_ill_sub
        .filter { it[0] == 'Daughter' }
        .combine(ch_daughter_bgi.map { s, r1, r2 -> [r1, r2] })
        .map { sample, ill_r1, ill_r2, bgi_r1, bgi_r2 ->
            [sample, [ill_r1, bgi_r1], [ill_r2, bgi_r2]]
        }

    // Father/Mother: BGI из BAM_TO_FASTQ
    ch_parents_megahit = ch_ill_sub
        .filter { it[0] != 'Daughter' }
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
