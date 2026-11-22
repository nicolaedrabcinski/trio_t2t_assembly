#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * Trio T2T Diploid Assembly Pipeline
 * Sarashetti et al. 2025 (bioRxiv 2025.07.12.664550)
 *
 * Modes:
 *   --mode qc          QC only (seqkit, NanoPlot)
 *   --mode sr_only     Short-reads assembly: SPAdes + MEGAHIT (Daughter/Father/Mother)
 *   --mode ont_only    ONT assembly: Flye + Verkko (Daughter/Father/Mother)
 *   --mode pacbio_only PacBio HiFi assembly: Hifiasm + Verkko (Daughter)
 *   --mode combined    Full T2T: HiFi + ONT + trio k-mers + scaffolding + polishing
 *   --mode all         All modes + cross-technology comparison
 */

include { QC               } from './workflows/qc'
include { SR_ASSEMBLY      } from './workflows/sr_assembly'
include { ONT_ASSEMBLY     } from './workflows/ont_assembly'
include { PACBIO_ASSEMBLY  } from './workflows/pacbio_assembly'
include { COMBINED_ASSEMBLY } from './workflows/combined_assembly'
include { TECH_COMPARISON  } from './workflows/comparison'

workflow {

    log.info """
╔══════════════════════════════════════════════════════╗
║         Trio T2T Diploid Assembly Pipeline           ║
║         Sarashetti et al. 2025                       ║
╚══════════════════════════════════════════════════════╝
  Mode     : ${params.mode}
  Threads  : ${params.threads}
  Output   : ${params.outdir}
""".stripIndent()

    def valid_modes = ['qc', 'sr_only', 'ont_only', 'pacbio_only', 'combined', 'all']
    if (!valid_modes.contains(params.mode)) {
        error "Invalid --mode '${params.mode}'. Valid: ${valid_modes.join(', ')}"
    }

    // -------------------------------------------------------
    // Shared input channels
    // -------------------------------------------------------
    ch_long_reads = Channel.of(
        ['Daughter', 'hifi', file(params.daughter_hifi, checkIfExists: true)],
        ['Daughter', 'ont',  file(params.daughter_ont,  checkIfExists: true)],
        ['Father',   'ont',  file(params.father_ont,    checkIfExists: true)],
        ['Mother',   'ont',  file(params.mother_ont,    checkIfExists: true)]
    )
    // Illumina: stats per lane file (R1 and R2)
    ch_illumina_files = Channel.of('Daughter', 'Father', 'Mother').flatMap { s ->
        def key = s.toLowerCase()
        (files(params["${key}_ill_r1"], checkIfExists: true) + files(params["${key}_ill_r2"], checkIfExists: true))
            .sort().collect { f -> [s, "illumina_${f.simpleName}", f] }
    }
    ch_all_reads = ch_long_reads.mix(ch_illumina_files)

    ch_ont_reads = ch_long_reads.filter { s, dtype, f -> dtype == 'ont' }.map { s, dtype, f -> [s, f] }

    no_file = file('NO_FILE')

    // -------------------------------------------------------
    // Mode routing
    // -------------------------------------------------------

    if (params.mode == 'qc' || params.mode == 'all') {
        QC(ch_all_reads, ch_ont_reads)
    }

    if (params.mode == 'sr_only' || params.mode == 'all') {
        SR_ASSEMBLY()
    }

    if (params.mode == 'ont_only' || params.mode == 'all') {
        // k-mers from combined if already built, otherwise pass no_file
        ONT_ASSEMBLY(no_file, no_file)
    }

    if (params.mode == 'pacbio_only' || params.mode == 'all') {
        PACBIO_ASSEMBLY(no_file, no_file)
    }

    if (params.mode == 'combined' || params.mode == 'all') {
        COMBINED_ASSEMBLY()
    }

    if (params.mode == 'all') {
        // Collect assemblies from all modes for comparison
        def ch_comparison = Channel.empty()

        if (params.mode == 'all') {
            ch_comparison = ch_comparison.mix(
                SR_ASSEMBLY.out.megahit_contigs.map { s, fa -> [s, 'megahit', fa] }
            )
        }

        TECH_COMPARISON(ch_comparison)
    }
}

