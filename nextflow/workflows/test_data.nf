include { REGION_REFS  } from '../modules/utils/region_refs'
include { REGION_READS } from '../modules/utils/region_reads'
include { REGION_MODBAM } from '../modules/utils/region_modbam'
include { samplesheetRows; rowPath } from '../functions/samplesheet'

// Builds the real-data mini test: the reads of every sample that map to a small CHM13 region
// (params.test_region_chm13, default the start of chr20 with its p-arm telomere), the matching reference
// slices, and a samplesheet for them. Then: nextflow run main.nf -profile test_real --mode combined
workflow TEST_DATA {
    main:
    REGION_REFS(file(params.chm13_ref, checkIfExists: true), file(params.grch38_ref, checkIfExists: true),
                file(params.gencode_gtf, checkIfExists: true))

    def rows = samplesheetRows()
    ch_long = channel.fromList(rows.findAll { r -> r.type in ['hifi', 'ont'] })
        .map { r -> [r.sample, r.role, r.type, file(rowPath(r), checkIfExists: true), [], r.coverage] }
    ch_short = channel.fromList(rows.findAll { r -> r.type == 'illumina_r1' })
        .map { r ->
            def r2 = rows.find { x -> x.sample == r.sample && x.type == 'illumina_r2' }
            [r.sample, r.role, 'illumina', files(rowPath(r), checkIfExists: true).sort(), files(rowPath(r2), checkIfExists: true).sort(), '']
        }
    REGION_READS(ch_long.mix(ch_short), REGION_REFS.out.chm13, file(params.chm13_ref, checkIfExists: true))
    ch_modbam = channel.fromList(rows.findAll { r -> r.type in ['hifi_modbam', 'ont_modbam'] })
        .flatMap { r -> files(rowPath(r), checkIfExists: true).collect { f -> [r.sample, r.role, r.type, f] } }
    REGION_MODBAM(ch_modbam, REGION_REFS.out.chm13, file(params.chm13_ref, checkIfExists: true))

    // samplesheet of the extracted reads (paths relative to it)
    REGION_READS.out.reads
        .mix(REGION_MODBAM.out.reads.map { s, role, type, bam -> [s, role, type, bam, ''] })
        .flatMap { s, role, type, fqs, cov ->
            def fs = fqs instanceof List ? fqs.sort() : [fqs]
            type == 'illumina'
                ? [[s, role, 'illumina_r1', "reads/${fs[0].name}", ''], [s, role, 'illumina_r2', "reads/${fs[1].name}", '']]
                : [[s, role, type, "reads/${fs[0].name}", cov]]
        }
        .map { row -> row.join(',') }
        .collectFile(name: 'samplesheet.csv', storeDir: params.outdir, seed: 'sample,role,type,path,coverage', newLine: true, sort: true)

    emit:
    versions = REGION_REFS.out.versions.mix(REGION_READS.out.versions, REGION_MODBAM.out.versions)
}
