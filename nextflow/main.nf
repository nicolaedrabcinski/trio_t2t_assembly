#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * Trio T2T Diploid Assembly Pipeline
 * Sarashetti et al. 2025 (bioRxiv 2025.07.12.664550)
 *
 * Modes:
 *   --mode qc          QC only (seqkit, NanoPlot)
 *   --mode sr_only     Short-reads assembly: SPAdes + MEGAHIT (child/father/mother)
 *   --mode ont_only    ONT assembly: Flye + Verkko (child/father/mother)
 *   --mode pacbio_only PacBio HiFi assembly: Hifiasm + Verkko (child)
 *   --mode combined    Full T2T: HiFi + ONT + trio k-mers + scaffolding + polishing
 *   --mode all         All modes + cross-technology comparison
 */

include { QC               } from './workflows/qc'
include { SR_ASSEMBLY      } from './workflows/sr_assembly'
include { ONT_ASSEMBLY     } from './workflows/ont_assembly'
include { PACBIO_ASSEMBLY  } from './workflows/pacbio_assembly'
include { COMBINED_ASSEMBLY } from './workflows/combined_assembly'
include { TECH_COMPARISON  } from './workflows/comparison'
include { samplesheetRows; rowPath } from './functions/samplesheet'

workflow {

    log.info """
╔══════════════════════════════════════════════════════╗
║         Trio T2T Diploid Assembly Pipeline           ║
║         Sarashetti et al. 2025                       ║
╚══════════════════════════════════════════════════════╝
  Mode     : ${params.mode}
  Samples  : ${params.samplesheet}
  Output   : ${params.outdir}
""".stripIndent()

    def valid_modes = ['qc', 'sr_only', 'ont_only', 'pacbio_only', 'combined', 'all']
    if (!valid_modes.contains(params.mode)) {
        error "Invalid --mode '${params.mode}'. Valid: ${valid_modes.join(', ')}"
    }

    // -------------------------------------------------------
    // Shared input channels
    // -------------------------------------------------------
    def rows = samplesheetRows()
    ch_long_reads = Channel.fromList(rows.findAll { r -> r.type in ['hifi', 'ont'] })
        .map { r -> [r.sample, r.type, file(rowPath(r), checkIfExists: true)] }
    // Illumina: stats per lane file (R1 and R2)
    ch_illumina_files = Channel.fromList(rows.findAll { r -> r.type in ['illumina_r1', 'illumina_r2'] })
        .flatMap { r -> files(rowPath(r), checkIfExists: true).sort().collect { f -> [r.sample, "illumina_${f.simpleName}", f] } }
    ch_all_reads = ch_long_reads.mix(ch_illumina_files)

    ch_ont_reads = ch_long_reads.filter { _s, dtype, _f -> dtype == 'ont' }.map { s, _dtype, f -> [s, f] }

    no_file = file('NO_FILE')

    // -------------------------------------------------------
    // Mode routing
    // -------------------------------------------------------

    def ch_versions = channel.empty()

    if (params.mode == 'qc' || params.mode == 'all') {
        QC(ch_all_reads, ch_ont_reads)
        ch_versions = ch_versions.mix(QC.out.versions)
    }

    if (params.mode == 'sr_only' || params.mode == 'all') {
        SR_ASSEMBLY()
        ch_versions = ch_versions.mix(SR_ASSEMBLY.out.versions)
    }

    if (params.mode == 'ont_only' || params.mode == 'all') {
        ONT_ASSEMBLY(no_file, no_file)
        ch_versions = ch_versions.mix(ONT_ASSEMBLY.out.versions)
    }

    if (params.mode == 'pacbio_only' || params.mode == 'all') {
        PACBIO_ASSEMBLY(no_file, no_file)
        ch_versions = ch_versions.mix(PACBIO_ASSEMBLY.out.versions)
    }

    if (params.mode == 'combined' || params.mode == 'all') {
        COMBINED_ASSEMBLY()
        ch_versions = ch_versions.mix(COMBINED_ASSEMBLY.out.versions)
    }

    if (params.mode == 'all') {
        // cross-technology comparison of the short-read assemblies
        TECH_COMPARISON(SR_ASSEMBLY.out.megahit_contigs.map { s, fa -> [s, 'megahit', fa] })
        ch_versions = ch_versions.mix(TECH_COMPARISON.out.versions)
    }

    // One report of every tool version actually used: results/pipeline_info/software_versions.yml
    ch_versions
        .map { f -> f.text.trim() }
        .unique()
        .collectFile(name: 'software_versions.yml', storeDir: "${params.outdir}/pipeline_info", newLine: true, sort: true)
}

