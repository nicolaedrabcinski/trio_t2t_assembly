include { SEQKIT_STATS } from '../modules/qc/seqkit_stats'
include { NANOPLOT     } from '../modules/qc/nanoplot'
include { FASTQC       } from '../modules/qc/fastqc'
include { BAM_STATS    } from '../modules/qc/bam_stats'
include { MULTIQC      } from '../modules/qc/multiqc'
include { samplesheetRows; rowPath } from '../functions/samplesheet'

// Read QC of every input in the samplesheet: seqkit stats (all reads), NanoPlot (ONT),
// FastQC (Illumina and BGI lanes), samtools stats (BGI BAMs), one MultiQC report.
workflow QC {
    main:
    def rows = samplesheetRows()
    // [sample, label, file] for every read file (globs expanded to lanes)
    ch_files = channel.fromList(rows.findAll { r -> r.type in ['hifi', 'ont', 'illumina_r1', 'illumina_r2', 'bgi_r1', 'bgi_r2'] })
        .flatMap { r -> files(rowPath(r), checkIfExists: true).sort().collect { f -> [r.sample, r.type, f] } }

    SEQKIT_STATS(ch_files.map { s, t, f -> [s, t in ['hifi', 'ont'] ? t : "${t}_${f.simpleName}", f] })
    NANOPLOT(ch_files.filter { _s, t, _f -> t == 'ont' }.map { s, _t, f -> [s, f] })
    FASTQC(ch_files.filter { _s, t, _f -> t.startsWith('illumina') || t.startsWith('bgi_r') }
                   .map { s, t, f -> [s, "${t}_${f.simpleName}", f] })
    BAM_STATS(channel.fromList(rows.findAll { r -> r.type == 'bgi_bam' })
                     .map { r -> [r.sample, file(rowPath(r), checkIfExists: true)] })

    MULTIQC(
        FASTQC.out.zip.map { _s, z -> z }
            .mix(BAM_STATS.out.stats.flatMap { _s, st, fl -> [st, fl] })
            .mix(SEQKIT_STATS.out.stats.map { _s, _t, tsv -> tsv })
            .collect()
    )

    emit:
    stats    = SEQKIT_STATS.out.stats
    report   = MULTIQC.out.report
    versions = SEQKIT_STATS.out.versions.mix(NANOPLOT.out.versions, FASTQC.out.versions,
                                             BAM_STATS.out.versions, MULTIQC.out.versions)
}
