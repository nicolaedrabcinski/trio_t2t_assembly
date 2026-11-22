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
 *   --mode test_data   Build the real-data mini test (reads of a small CHM13 region) into --outdir
 *   --mode refs        Download the pinned references (CHM13, GRCh38, GENCODE) into --outdir and verify their md5
 */

include { QC               } from './workflows/qc'
include { SR_ASSEMBLY      } from './workflows/sr_assembly'
include { ONT_ASSEMBLY     } from './workflows/ont_assembly'
include { PACBIO_ASSEMBLY  } from './workflows/pacbio_assembly'
include { COMBINED_ASSEMBLY } from './workflows/combined_assembly'
include { TECH_COMPARISON  } from './workflows/comparison'
include { CHECK_INPUTS     } from './workflows/check_inputs'
include { TEST_DATA        } from './workflows/test_data'
include { FETCH_REFERENCES; CHECK_REFERENCES } from './workflows/references'
include { notifyRunEnd     } from './functions/notify'

workflow {
    main:
    log.info """
╔══════════════════════════════════════════════════════╗
║         Trio T2T Diploid Assembly Pipeline           ║
║         Sarashetti et al. 2025                       ║
╚══════════════════════════════════════════════════════╝
  Mode     : ${params.mode}
  Samples  : ${params.samplesheet}
  Output   : ${params.outdir}
""".stripIndent()

    def valid_modes = ['qc', 'sr_only', 'ont_only', 'pacbio_only', 'combined', 'all', 'test_data', 'refs']
    if (!valid_modes.contains(params.mode)) {
        error "Invalid --mode '${params.mode}'. Valid: ${valid_modes.join(', ')}"
    }

    // -------------------------------------------------------
    // Mode routing
    // -------------------------------------------------------

    def ch_versions = channel.empty()

    if (params.mode == 'refs') {
        // download the pinned references into --outdir (then point chm13_ref / grch38_ref / gencode_gtf at them)
        FETCH_REFERENCES()
    } else {
        // checksums of the delivered reads and of the configured references, in every mode (cached after the first run)
        CHECK_INPUTS()
        CHECK_REFERENCES()
    }

    if (params.mode == 'test_data') {
        TEST_DATA()
        ch_versions = ch_versions.mix(TEST_DATA.out.versions)
    }

    if (params.mode == 'qc' || params.mode == 'all') {
        QC()
        ch_versions = ch_versions.mix(QC.out.versions)
    }

    if (params.mode == 'sr_only' || params.mode == 'all') {
        SR_ASSEMBLY()
        ch_versions = ch_versions.mix(SR_ASSEMBLY.out.versions)
    }

    if (params.mode == 'ont_only' || params.mode == 'all') {
        ONT_ASSEMBLY([], [])
        ch_versions = ch_versions.mix(ONT_ASSEMBLY.out.versions)
    }

    if (params.mode == 'pacbio_only' || params.mode == 'all') {
        PACBIO_ASSEMBLY([], [])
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

    onComplete:
    notifyRunEnd()
}
