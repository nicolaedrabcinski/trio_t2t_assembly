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
    ch_all_reads = Channel.from([
        ['Daughter', 'hifi',        file(params.daughter_hifi)],
        ['Daughter', 'ont',         file(params.daughter_ont)],
        ['Father',   'ont',         file(params.father_ont)],
        ['Mother',   'ont',         file(params.mother_ont)],
        ['Daughter', 'illumina_r1', file(params.daughter_ill_r1)],
        ['Father',   'illumina_r1', file(params.father_ill_r1)],
        ['Mother',   'illumina_r1', file(params.mother_ill_r1)]
    ]).filter { sample, dtype, f -> f.exists() }

    ch_ont_reads = Channel.from([
        ['Daughter', file(params.daughter_ont)],
        ['Father',   file(params.father_ont)],
        ['Mother',   file(params.mother_ont)]
    ]).filter { sample, f -> f.exists() }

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

